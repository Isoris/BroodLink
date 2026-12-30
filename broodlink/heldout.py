"""Folder heldout/, written by every run: tests of the families and of the links on markers that did not build them.

Model, everywhere: latent diploid parents with Hardy-Weinberg priors, Mendelian transmission with a genotype error, markers
independent given the parents. One marker table holds every audit class and the structural-haplotype genotypes.

1. Families. Both halves of a split family against one parental pair (H1) or two pairs (H0), and each fish against the rest of
   its family; log(H1 / H0) per marker. Controls: halves of two families; a fish of another family.
2. Two-edge paths x - y - z. One parent of y reused in both links (M_same: x = P x A, y = P x Q, z = P x B) or its two parents,
   one per link (M_chain: z = Q x B). Each fish is withheld and its genotypes predicted. Null: pseudo-chains of unlinked families.
3. Links. Gain of the edge over isolated families for the withheld fish; null: wrong edges, one end replaced by a family of the
   same size. Leave one family out: joint prediction of a whole family of the path.

Every prediction has the form  P(g) ~ sum_pq K[p, q] C[p, q] T[p, q, g]:  C = likelihood of the family without the fish,
K = prior of its two parents given the other families of the model (function `context`).
Linked markers are not independent: intervals come from a bootstrap over chromosomes. The tests are conditional on the families
and links found from relatedness."""
from __future__ import annotations

import itertools
import os

import numpy as np
import pandas as pd

from . import __version__, maturity
from .audit import SV_LIKE, hwe, transmission_tensor
from .io import STRICT, detail, warn_draws_each, write_tsv
from .network import _fkey

FOLDER = "heldout"
MODELS = ("isolated", "direct_xy", "direct_yz", "M_same", "M_chain")
CONTRASTS = (("M_same", "M_chain"), ("M_same", "isolated"), ("M_chain", "isolated"), ("M_same", "direct"), ("M_chain", "direct"), ("direct", "isolated"))
TINY = 1e-300


def _log(v):
    return np.log(np.maximum(v, TINY))


def tail_p(null, obs, side="ge"):
    null = np.asarray(null, float)
    return (1 + int((null >= obs).sum() if side == "ge" else (null <= obs).sum())) / (1 + len(null))


class Loci:
    """genotypes of the fish in families at the held-out markers; members = {family: column indexes}"""

    def __init__(self, sets, members, error, af_min=.02, af_max=.98, min_called=20):
        self.fish = sorted(s for v in members.values() for s in v)
        ix = {s: i for i, s in enumerate(self.fish)}
        self.members = {f: np.array(sorted(ix[s] for s in members[f])) for f in sorted(members, key=_fkey)}
        G, chrom, klass, self.used = [], [], [], []
        for name, ms in sets:
            col = {s: i for i, s in enumerate(ms.samples)}
            have = [k for k, s in enumerate(self.fish) if s in col]
            g = np.full((ms.n, len(self.fish)), -1, np.int8)
            g[:, have] = ms.G[:, [col[self.fish[k]] for k in have]]
            n = (g >= 0).sum(1)
            af = np.where(g >= 0, g, 0).sum(1) / (2 * np.maximum(n, 1))
            ok = (af > af_min) & (af < af_max) & (n >= min_called)
            self.used.append((name, ms.n, int(ok.sum())))
            G.append(g[ok]); chrom.append(np.asarray(ms.chrom)[ok].astype(str)); klass.append(np.full(int(ok.sum()), name, object))
        self.G = np.concatenate(G) if G else np.zeros((0, len(self.fish)), np.int8)
        self.chrom = np.concatenate(chrom) if G else np.zeros(0, str)
        self.klass = np.concatenate(klass) if G else np.zeros(0, object)
        self.classes = [k for k, _, n in self.used if n]
        self.n = len(self.G)
        self.T = transmission_tensor(error)
        self.logT = np.log(np.concatenate([self.T, np.ones((3, 3, 1))], 2))      # a missing genotype carries no information
        self.code = np.where(self.G < 0, 3, self.G).astype(np.intp)
        self.blocks = [np.flatnonzero(self.chrom == c) for c in sorted(set(self.chrom))]

    def C(self, idx):
        """markers x 3 x 3: likelihood of the genotypes of these fish for each parental pair"""
        return np.exp(self.logT[:, :, self.code[:, idx]].sum(3).transpose(2, 0, 1)) if len(idx) else np.ones((self.n, 3, 3))

    def prior(self, exclude):
        """Hardy-Weinberg prior from the fish outside the tested families -> (prior, loci with no genotype outside: frequency set to 0.5)"""
        g = np.delete(self.G, exclude, 1)
        n = (g >= 0).sum(1)
        af = np.where(n > 0, np.where(g >= 0, g, 0).sum(1) / (2 * np.maximum(n, 1)), .5)
        return hwe(af.clip(.02, .98)), int((n == 0).sum())

    def outside(self, fams):
        return len(self.fish) - sum(len(self.members[f]) for f in fams)


# ------------------------------------------------------------------ 1. families
def compatibility(L, c, rng):
    """-> (families, control draws, fish, summary per class). A split is every division into two parts of at least two fish, or a sample of them."""
    af = np.where(L.G >= 0, L.G, 0).sum(1) / (2 * np.maximum((L.G >= 0).sum(1), 1))
    pp = np.einsum("mp,mq->mpq", hwe(af), hwe(af))
    lc = L.logT.transpose(2, 0, 1)
    at = {k: L.klass == k for k in L.classes}
    M, fams = L.members, list(L.members)

    def total(S):
        return (pp * np.exp(S)).sum((1, 2))

    def summed(idx):
        return lc[L.code[:, idx]].sum(1)

    def llr(a, b, together=None):
        A, B = summed(a), summed(b)
        l1, l0 = total(A + B) if together is None else together, total(A) * total(B)
        ok = (l1 > 0) & (l0 > 0)
        d = np.log(np.where(ok, l1, 1) / np.where(ok, l0, 1))
        r = {k: float(d[at[k] & ok].mean()) if (at[k] & ok).any() else np.nan for k in L.classes}
        r["all_classes"] = float(np.mean(list(r.values())))
        return r
    cols = L.classes + ["all_classes"]
    rows, ctrl, fish = [], [], []
    for f in fams:
        mem, n = M[f], len(M[f])
        if n < c["split_min_family_size"]:
            rows.append(dict(family=f, n=n, n_splits=0, state=f"NOT_ASSESSED {{fewer than {c['split_min_family_size']} fish}}"))
            continue
        if n <= c["split_exhaustive_max_n"]:
            splits = [(list(a), [x for x in mem if x not in a]) for r in range(2, n // 2 + 1) for a in itertools.combinations(mem, r) if not (2 * r == n and mem[0] not in a)]
        else:
            splits = []
            for _ in range(int(c["n_splits"])):
                p = rng.permutation(mem)
                r = rng.integers(2, n // 2 + 1)
                splits.append((p[:r], p[r:]))
        whole = total(summed(mem))
        R = pd.DataFrame([llr(a, b, whole) for a, b in splits])
        others = [g for g in fams if g != f and len(M[g]) >= n // 2]
        mine = []
        for _ in range(int(c["n_split_controls"]) if others else 0):
            h = n // 2
            a = rng.choice(mem, h, replace=False)
            g = M[others[rng.integers(len(others))]]
            mine.append({"test": "split", "family": f, **llr(a, rng.choice(g, min(n - h, len(g)), replace=False))})
        ctrl += mine
        obs = R["all_classes"].mean()
        rows.append(dict(family=f, n=n, n_splits=len(splits), **{f"mean_LLR_{k}": R[k].mean() for k in cols}, **{f"share_splits_positive_{k}": (R[k] > 0).mean() for k in cols},
                         n_controls=len(mine), P_control=tail_p([x["all_classes"] for x in mine], obs) if mine else np.nan, state="COMPUTED" if mine else "COMPUTED; control NOT_ASSESSED {no other family of this size}"))
    for f in fams:
        mem = M[f]
        for i in mem if len(mem) >= c["loo_min_family_size"] else []:
            fish.append({"individual": L.fish[i], "family": f, "n": len(mem), "loci_called": int((L.G[:, i] >= 0).sum()), **{f"LLR_{k}": v for k, v in llr([i], [x for x in mem if x != i]).items()}})
    for f in fams:
        if len(M[f]) < c["split_min_family_size"] or len(fams) < 2:
            continue
        for _ in range(int(c["n_loo_controls"])):
            g = M[[x for x in fams if x != f][rng.integers(len(fams) - 1)]]
            ctrl.append({"test": "leave one out", "family": f, **llr([g[rng.integers(len(g))]], M[f])})
    X, F = pd.DataFrame(ctrl, columns=["test", "family"] + cols), pd.DataFrame(fish)
    S = []
    T = pd.DataFrame(rows)
    if "P_control" in T:
        warn_draws_each(T, T.n_controls[T.P_control.notna()], "split families against halves of two families")
    for k in cols:
        s, o = X[X.test == "split"][k], X[X.test == "leave one out"][k]
        m = T[f"mean_LLR_{k}"].dropna() if f"mean_LLR_{k}" in T else pd.Series(dtype=float)
        v = F[f"LLR_{k}"] if len(F) else pd.Series(dtype=float)
        lr = v.corr(F.loci_called, method="spearman") if len(F) > 5 and F.loci_called.nunique() > 1 else np.nan
        S.append(dict(marker_class=k, markers=L.n if k == "all_classes" else int(at[k].sum()), families_tested=len(m), families_not_assessed=len(T) - len(m), families_mean_LLR_positive=int((m > 0).sum()),
                      split_controls=len(s), split_controls_positive_share=(s > 0).mean() if len(s) else np.nan, split_controls_median=s.median(),
                      fish_tested=len(v), LLR_median=v.median(), LLR_min=v.min(), LLR_max=v.max(), fish_LLR_negative=int((v < 0).sum()), leave_one_out_controls=len(o),
                      controls_LLR_negative=int((o < 0).sum()), controls_LLR_negative_share=(o < 0).mean() if len(o) else np.nan, spearman_LLR_loci_called=lr,
                      state="COMPUTED" if len(v) else "NOT_ASSESSED {no family of enough fish}"))
    return T, X, F, pd.DataFrame(S)


# ------------------------------------------------------------------ predictions
def context(pri, m, C, model, target):
    """prior of the two parents of the target family (0 x, 1 y, 2 z) given the other families: markers x 3 x 3, not normalised.
    The first axis is the shared parent. m = marginals over the second parent, C[1] = the full likelihood of the central family."""
    pp = pri[:, :, None] * pri[:, None, :]
    if model == "M_same":
        a, b = [m[i] for i in range(3) if i != target]
        return pp * (a * b)[:, :, None]
    if model == "M_chain":
        if target == 1:
            return pp * m[0][:, :, None] * m[2][:, None, :]
        w = np.einsum("mq,mpq,mq->mp", pri, C[1], m[2]) if target == 0 else np.einsum("mp,mpq,mp->mq", pri, C[1], m[0])
        return pp * w[:, :, None]
    other = {("direct_xy", 0): 1, ("direct_xy", 1): 0, ("direct_yz", 1): 2, ("direct_yz", 2): 1}.get((model, target))
    return pp if other is None else pp * m[other][:, :, None]


def leave_fish_out(L, chain, models):
    """each fish of the chain (or pair) of families withheld in turn -> rows with the log score per locus and model"""
    mem = [L.members[f] for f in chain]
    pri, _ = L.prior(np.concatenate(mem))
    C = [L.C(i) for i in mem]
    m = [(pri[:, None, :] * c).sum(2) for c in C]
    at, rows = np.arange(L.n), []
    for t, idx in enumerate(mem):
        K = {k: context(pri, m, C, k, t) * C[t] for k in models}
        for h in idx:
            obs = L.G[:, h]
            called, o = obs >= 0, np.where(obs < 0, 0, obs)
            gone = np.exp(-self_log(L, h))
            r = {"family": chain[t], "individual": L.fish[h], "called": called}
            for k in models:
                P = np.einsum("mpq,pqg->mg", K[k] * gone, L.T)
                P /= np.maximum(P.sum(1, keepdims=True), TINY)
                r[k] = np.where(called, _log(P[at, o]), np.nan)
                r[k + "_hit"] = np.where(called, P.argmax(1) == o, np.nan)
                r[k + "_brier"] = np.where(called, ((P - np.eye(3)[o]) ** 2).sum(1), np.nan)
            rows.append(r)
    return rows


def self_log(L, h):
    return L.logT[:, :, L.code[:, h]].transpose(2, 0, 1)


def leave_family_out(L, chain):
    """joint log score of a whole withheld family per fish and locus -> {target: {model: per locus}}"""
    mem = [L.members[f] for f in chain]
    pri, _ = L.prior(np.concatenate(mem))
    C = [L.C(i) for i in mem]
    m = [(pri[:, None, :] * c).sum(2) for c in C]

    def joint(model, t):
        K = context(pri, m, C, model, t)
        return (_log((K * C[t]).sum((1, 2))) - _log(K.sum((1, 2)))) / len(mem[t])
    out = {}
    for t in (0, 2, 1):
        d = joint("direct_xy", t) if t == 0 else joint("direct_yz", t) if t == 2 else .5 * (joint("direct_xy", 1) + joint("direct_yz", 1))
        out[t] = {"isolated": joint("isolated", t), "direct": d, "M_same": joint("M_same", t), "M_chain": joint("M_chain", t)}
    return out


def nanmean0(rows, k):
    x = np.stack([r[k] for r in rows])
    n = (~np.isnan(x)).sum(0)
    return np.where(n > 0, np.nansum(x, 0) / np.maximum(n, 1), np.nan)


def block_ci(L, v, c, rng):
    """mean per locus, 95 % interval from a bootstrap over chromosomes, chromosomes above zero"""
    s = np.array([np.nansum(v[b]) for b in L.blocks])
    n = np.array([(~np.isnan(v[b])).sum() for b in L.blocks])
    r = dict(mean=float(np.nansum(v) / max(n.sum(), 1)), ci_low=np.nan, ci_high=np.nan, chromosomes_positive=int((s > 0).sum()), chromosomes=int((n > 0).sum()))
    if r["chromosomes"] >= c["min_chromosomes"]:
        ix = rng.integers(0, len(s), (int(c["n_bootstrap"]), len(s)))
        r["ci_low"], r["ci_high"] = (float(x) for x in np.percentile(s[ix].sum(1) / np.maximum(n[ix].sum(1), 1), [2.5, 97.5]))
    return r


# ------------------------------------------------------------------ 2. two-edge paths
def two_edge_paths(links, min_size, supported=("supported",), passed=("supported", "Gate-1 only")):
    """every path of two links that passed the audit between families of the audit size. Only a path of two supported links is tested."""
    ok = links[links.status.isin(passed) & (links.min_n.astype(int) >= min_size)]
    st = {frozenset((str(a), str(b))): s for a, b, s in zip(ok.unit_a, ok.unit_b, ok.status)}
    adj = {}
    for e in st:
        for f in e:
            adj.setdefault(f, set()).update(e - {f})
    rows = []
    for y in sorted(adj, key=_fkey):
        for a, b in itertools.combinations(sorted(adj[y], key=_fkey), 2):
            s = [st[frozenset((a, y))], st[frozenset((y, b))]]
            both = all(x in supported for x in s)
            rows.append(dict(end_a=a, center=y, end_b=b, edge_a=s[0], edge_b=s[1], link_between_ends=st.get(frozenset((a, b)), "none"), eligible=both,
                             slot_status="competing slots: one parent of the central family in both links (M_same) or one in each (M_chain)" if both else "NOT_ELIGIBLE {a link without structural-variant support}"))
    T = pd.DataFrame(rows, columns=["end_a", "center", "end_b", "edge_a", "edge_b", "link_between_ends", "eligible", "slot_status"])
    return T.sort_values("eligible", ascending=False, kind="stable").reset_index(drop=True)


def pseudo_chains(L, linked, center, c, rng):
    """x - y - z of families without a nominated link among them; y not the tested centre"""
    M, out = L.members, []
    ends = [f for f in M if len(M[f]) >= c["chain_min_end"]]
    for y in M:
        if len(M[y]) < c["chain_min_center"] or y == center:
            continue
        free = [f for f in ends if f != y and frozenset((f, y)) not in linked]
        out += [(x, y, z) for x in free for z in free if x < z and frozenset((x, z)) not in linked]
    return [out[i] for i in rng.permutation(len(out))[:int(c["n_pseudo_chains"])]], len(out)


def null_columns(null, obs, c):
    v = np.asarray(null, float)
    if len(v) < c["min_null"]:
        return dict(null_n=len(v), null_state=f"NOT_ASSESSED {{{len(v)} null draws, at least {c['min_null']} needed}}")
    return dict(null_n=len(v), null_mean=v.mean(), null_sd=v.std(ddof=1), null_min=v.min(), null_max=v.max(), P_null_ge=tail_p(v, obs), P_null_le=tail_p(v, obs, "le"), P_smallest_attainable=1 / (1 + len(v)), null_state="COMPUTED")


def few_null(T, what, limit):
    """warning for the rows of T whose null is too small for P < 0.05; a null under the set limit holds every item there is"""
    if "P_null_ge" in T:
        warn_draws_each(T, T.null_n[T.P_null_ge.notna()], what, 0.05 * STRICT, limit=limit)


def topology(L, path, chains, c, rng):
    """leave-one-fish-out scores of the five models -> (per fish, contrasts, null draws)"""
    x, y, z = path
    R = leave_fish_out(L, path, MODELS)
    name = "-".join(path)
    fish = pd.DataFrame([dict(path=name, family=r["family"], individual=r["individual"], loci_called=int(r["called"].sum()), **{f"score_{k}": np.nanmean(r[k]) for k in MODELS},
                              **{f"accuracy_{k}": np.nanmean(r[k + "_hit"]) for k in MODELS}) for r in R])
    lp = {k: nanmean0(R, k) for k in MODELS}
    null = [dict(path=name, pseudo_chain="-".join(q), n_fish=len(r), M_same_minus_M_chain=float(np.mean([np.nanmean(s["M_same"]) - np.nanmean(s["M_chain"]) for s in r]))) for q in chains for r in [leave_fish_out(L, q, ("M_same", "M_chain"))]]
    rows = []
    for a, b in (("M_same", "M_chain"), ("M_same", "isolated"), ("M_chain", "isolated"), ("M_same", "direct_xy"), ("M_same", "direct_yz"), ("M_chain", "direct_xy"), ("M_chain", "direct_yz")):
        d = fish[f"score_{a}"] - fish[f"score_{b}"]
        r = dict(path=name, contrast=f"{a} - {b}", n_fish=len(fish), mean_over_fish=d.mean(), **{("mean_per_locus" if k == "mean" else k): v for k, v in block_ci(L, lp[a] - lp[b], c, rng).items()})
        r.update({f"mean_over_fish_{e}": d[fish.family == f].mean() for e, f in (("end_a", x), ("center", y), ("end_b", z))})
        r.update({f"mean_per_locus_{k}": float(np.nanmean((lp[a] - lp[b])[L.klass == k])) for k in L.classes})
        if (a, b) == ("M_same", "M_chain"):
            r.update(null_columns([n["M_same_minus_M_chain"] for n in null], r["mean_over_fish"], c))
            p = r.get("P_null_ge", np.nan), r.get("P_null_le", np.nan)
            r["slot_call"] = "NOT_ASSESSED" if np.isnan(p[0]) or np.isnan(r["ci_low"]) else "M_same favoured" if r["ci_low"] > 0 and p[0] < .05 else "M_chain favoured" if r["ci_high"] < 0 and p[1] < .05 else "unresolved"
        rows.append(r)
    return fish, pd.DataFrame(rows), pd.DataFrame(null)


def one_family_out(L, path, chains, c, rng):
    """-> (contrasts per withheld family, null draws)"""
    R, rows = leave_family_out(L, path), []
    null = []
    name = "-".join(path)
    for t in (0, 2, 1):
        head = dict(path=name, withheld_family=path[t], position=("end_a", "center", "end_b")[t], n_fish=len(L.members[path[t]]))
        for k, v in R[t].items():
            rows.append({**head, "quantity": k, "kind": "score", **block_ci(L, v, c, rng)})
        for a, b in CONTRASTS:
            rows.append({**head, "quantity": f"{a} - {b}", "kind": "contrast", **block_ci(L, R[t][a] - R[t][b], c, rng)})
    for q in chains() if callable(chains) else chains:
        r = leave_family_out(L, q)
        null += [dict(path=name, pseudo_chain="-".join(q), position=("end_a", "center", "end_b")[t], quantity=f"{a} - {b}", value=float(np.mean(r[t][a] - r[t][b]))) for t in (0, 2, 1) for a, b in CONTRASTS]
    N = pd.DataFrame(null, columns=["path", "pseudo_chain", "position", "quantity", "value"])
    for r in rows:
        if r["kind"] == "contrast":
            r.update(null_columns(N[(N.position == r["position"]) & (N.quantity == r["quantity"])].value, r["mean"], c))
    return pd.DataFrame(rows), N


# ------------------------------------------------------------------ 3. links
def edge_gain(L, a, b):
    R = leave_fish_out(L, (a, b), ("direct_xy", "isolated"))
    return nanmean0([{"d": r["direct_xy"] - r["isolated"]} for r in R], "d"), R


def one_edge_out(L, links, linked, c, rng):
    """links: (family, family, status). -> (one row per link, wrong edges)"""
    M, size, rows, wrong = L.members, {f: len(v) for f, v in L.members.items()}, [], []
    for a, b, status in links:
        head = dict(family_a=a, family_b=b, link_status=status, n_fish=size[a] + size[b])
        if L.outside((a, b)) < c["min_fish_outside"]:
            rows.append({**head, "state": f"NOT_ASSESSED {{{L.outside((a, b))} fish outside the two families for the allele frequencies}}"})
            continue
        g, R = edge_gain(L, a, b)
        r = {**head, **{("gain" if k == "mean" else k): v for k, v in block_ci(L, g, c, rng).items()}, **{f"gain_{k}": float(np.nanmean(g[L.klass == k])) for k in L.classes},
             "brier_edge": np.mean([np.nanmean(x["direct_xy_brier"]) for x in R]), "brier_removed": np.mean([np.nanmean(x["isolated_brier"]) for x in R])}
        mine = []
        for keep, other in ((a, b), (b, a)):
            pool = [f for f in M if f not in (a, b) and abs(size[f] - size[other]) <= c["wrong_edge_size_difference"] and size[f] >= 2 and frozenset((keep, f)) not in linked]
            for i in rng.permutation(len(pool))[:int(c["n_wrong_edges"])]:
                mine.append(dict(family_a=a, family_b=b, kept=keep, wrong=pool[i], gain=float(np.nanmean(edge_gain(L, keep, pool[i])[0]))))
        wrong += mine
        rows.append({**r, **null_columns([x["gain"] for x in mine], r["gain"], c), "state": "COMPUTED"})
    return pd.DataFrame(rows), pd.DataFrame(wrong, columns=["family_a", "family_b", "kept", "wrong", "gain"])


# ------------------------------------------------------------------ the run
def held_out_sets(run):
    """markers that did not build the families: the audit classes and the structural haplotypes -> ([(class, MarkerSet)], note per class)"""
    cap = int(run.cfg["heldout"]["max_markers_per_class"])
    if run.single_input:
        from . import nomination
        if not hasattr(run, "split"):
            run.split = nomination.split_markers(run.primary, run.cfg)
        plan = [run.primary.subset_markers(run.split[1], "audit half")]
    else:
        plan = list(run.audit_plan)
    gate1 = sorted(plan, key=lambda m: (m.klass != "DEL", -m.n))[:1]
    out, info = [], {}
    for i, m in enumerate(plan):
        k = m.klass if sum(x.klass == m.klass for x in plan) == 1 else f"{m.klass}_{i + 1}"
        used = [g for g, u in (("Gate 1", m is gate1[0]), ("Gate 2", m.klass in SV_LIKE)) if u]
        note = "audit half of the only input; same calls as the relatedness" if run.single_input else ""
        if m.n > cap:
            m = m.subset_markers(np.sort(np.random.default_rng([run.seed, i, 41]).choice(m.n, cap, replace=False)))
            note += f"{'; ' if note else ''}seeded sample of {cap} markers"
        out.append((k, m))
        info[k] = dict(source=m.name, used_in_link_audit=", ".join(used) or "no", note=note)
    H, _ = run.hap_set()
    if H is not None:
        out.append(("HAPLOTYPE", H))
        info["HAPLOTYPE"] = dict(source=H.source, used_in_link_audit="no", note="genotypes supplied, or inferred from the markers of the interval (see barcode_interval_sources.tsv)")
    return out, info


def write_heldout(run):
    c = run.cfg["heldout"]
    if not c["run"] or "families" not in run.t:
        return []
    d = os.path.join(run.out, FOLDER)
    os.makedirs(d, exist_ok=True)
    made, layers = [], []
    par = "parameters: " + ", ".join(f"{k} = {v}" for k, v in c.items()) + f"; genotype_error = {run.cfg['audit']['genotype_error']}; seed = {run.seed}"

    def put(df, name, desc, part):
        lab, why = maturity.PARTS[part]
        write_tsv(df, os.path.join(d, name), run.header(desc) + [f"maturity: {lab} {why}", par, "sampling: every family of the run that has the stated size; the tests are conditional on the families and links found from relatedness; confounders not declared"])
        made.append((name, desc, len(df)))

    def close():
        write_tsv(pd.DataFrame(layers, columns=["layer", "state", "note"]), os.path.join(d, "layers.tsv"), run.header("Layers of this folder; a layer that did not run names the reason."))
        with open(os.path.join(d, "README.txt"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(f"BroodLink {__version__} - held-out tests of families and links\n\n" + "".join(f"{n}\n  {t}\n  rows: {k}\n\n" for n, t, k in made))
        detail(f"heldout/ ({len(made)} tables)")
        return made
    names = ("family compatibility", "two-edge paths", "topology of paths", "leave one edge out", "leave one family out")
    unit_of, fam_of, members = run.units()
    fams = {f: v for f, v in members.items() if fam_of.get(v[0]) == f}
    sets, info = held_out_sets(run)
    L = Loci(sets, fams, run.cfg["audit"]["genotype_error"], run.cfg["audit"]["af_min"], run.cfg["audit"]["af_max"], c["min_called"]) if sets and fams else None
    if L is None or not L.n:
        why = "no family" if not fams else "no marker class that was not used for the relatedness" if not sets else f"no held-out marker with {c['min_called']} fish called and a frequency inside the limits"
        layers += [(n, "NOT_RUN", why) for n in names]
        return close()
    put(pd.DataFrame([dict(marker_class=k, markers=n, markers_used=u, **info[k]) for k, n, u in L.used]), "marker_classes.tsv",
        "Marker classes of the held-out tests. A class used in the link audit is not independent evidence for a link; none was used to build the families unless the note says so.", "heldout.compatibility")
    F, X, W, S = compatibility(L, c, np.random.default_rng(run.seed))
    put(F, "family_split_compatibility.tsv", "Per family: mean log-likelihood ratio per marker of one parental pair for both parts of a split family against two pairs (all_classes = mean of the classes), and the share of splits above zero.", "heldout.compatibility")
    put(W, "fish_leave_one_out.tsv", "Each fish against the rest of its family: log-likelihood ratio per marker, positive = the same parental pair. Below zero = the fish does not fit its family.", "heldout.compatibility")
    put(S, "compatibility_summary.tsv", "Per marker class: families, fish and control draws. Controls: halves of two families; a fish of another family against a whole family. A control family may share a parent with the tested one. spearman_LLR_loci_called: association with the genotypes called in the fish.", "heldout.compatibility")
    put(X, "compatibility_controls.tsv", "Every control draw.", "heldout.compatibility")
    layers.append((names[0], "RUN" if S.families_tested.iloc[-1] or S.fish_tested.iloc[-1] else "NOT_ASSESSED", f"{S.families_tested.iloc[-1]} families, {S.fish_tested.iloc[-1]} fish"))
    links = run.t.get("network", {}).get("links")
    if links is None or not len(links):
        layers += [(n, "NOT_RUN", "no nominated link between families") for n in names[1:]]
        return close()
    linked = {frozenset((str(a), str(b))) for a, b in zip(links.unit_a, links.unit_b)}
    P = two_edge_paths(links, run.cfg["audit"]["min_family_size"])
    P["tested"] = ""
    todo = []
    for i, r in P[P.eligible.astype(bool)].iterrows():
        path = (r.end_a, r.center, r.end_b)
        why = "" if L.outside(path) >= c["min_fish_outside"] else f"NOT_ASSESSED {{{L.outside(path)} fish outside the three families for the allele frequencies}}"
        why = why or ("" if len(todo) < c["max_paths"] else f"NOT_ASSESSED {{more than {c['max_paths']} paths}}")
        P.loc[i, "tested"] = why or "yes"
        todo += [] if why else [path]
    put(P, "two_edge_paths.tsv", "Paths of two links that passed the audit, with the state of the parental slots of the central family. link_between_ends: the third side, when the ends are linked too.", "heldout.topology")
    layers.append((names[1], "RUN", f"{len(P)} paths, {int(P.eligible.sum())} of two supported links"))
    out = [[] for _ in range(5)]
    for i, path in enumerate(todo):
        ch, n = pseudo_chains(L, linked, path[1], c, np.random.default_rng([run.seed, i, 5]))
        rng = np.random.default_rng([run.seed, i, 11])
        for o, t in zip(out, (*topology(L, path, ch, c, rng), *one_family_out(L, path, ch, c, rng))):
            o.append(t)
    if todo:
        A, B, C, D, E = (pd.concat(o, ignore_index=True) for o in out)
        few_null(B, "contrasts of a path against pseudo-chains", c["n_pseudo_chains"])
        few_null(D, "withheld family against pseudo-chains", c["n_pseudo_chains"])
        put(A, "topology_scores_per_fish.tsv", "Each fish of a path withheld in turn: mean natural-log probability of its genotypes per locus, and accuracy of the most probable genotype, under isolated families, one direct edge, M_same and M_chain.", "heldout.topology")
        put(B, "topology_contrasts.tsv", "Differences of the scores (positive = the first model predicts better), 95 % interval from a bootstrap over chromosomes, beside matched pseudo-chains of unlinked families. slot_call needs the interval on one side of zero and P < 0.05 against the pseudo-chains (rule new in BroodLink).", "heldout.topology")
        put(C, "topology_pseudo_chains.tsv", "Every pseudo-chain of the null.", "heldout.topology")
        put(D, "leave_one_family_out.tsv", "A whole family withheld and predicted jointly from the other two: scores per fish and locus, their contrasts, and the same contrasts in the pseudo-chains. direct = the edge to the neighbour (central family: mean of its two edges).", "heldout.links")
        put(E, "leave_one_family_out_null.tsv", "Every pseudo-chain of the null, per withheld position and contrast.", "heldout.links")
    lay = ("RUN", f"{len(todo)} paths") if todo else ("NOT_RUN", "no path of two supported links that can be tested")
    layers += [(names[2], *lay)]
    k = links[links.status.isin(c["edge_status"]) & (links.min_n.astype(int) >= c["edge_min_family_size"])]
    E, N = one_edge_out(L, [(str(a), str(b), s) for a, b, s in zip(k.unit_a, k.unit_b, k.status)], linked, c, np.random.default_rng([run.seed, 21]))
    if len(E):
        few_null(E, "links against wrong edges", 2 * c["n_wrong_edges"])
        put(E, "leave_one_edge_out.tsv", "Per link: gain in the prediction of the withheld fish of its two families when the families share one parent, against isolated families (natural log per locus, positive = the link helps); wrong edges = one family replaced by an unlinked family of the same size. Brier score: lower is better.", "heldout.links")
        put(N, "leave_one_edge_out_wrong_edges.tsv", "Every wrong edge of the null.", "heldout.links")
    layers += [(names[3], "RUN" if len(E) else "NOT_RUN", f"{len(E)} links" if len(E) else "no link of the configured status and size"), (names[4], *lay)]
    return close()
