"""Crossing tables (`broodlink crossing`): what would each pair, each pair of groups and each pairing rule give?

Port of three analyses of the hatchery manuscript (WL56 component x component matrix, WL97 breeding map with a layer of
intervals whose heterokaryotypes are to be avoided, WL113 the same map for gene clusters carried by intervals).

Mendelian expectations only: a parent with karyotype 0 / 1 / 2 passes on the class-2 arrangement with probability 0 / 0.5 / 1.
No recombination inside an interval, no selection, no gamete loss. Focal intervals are taken as independent; two of them on one
chromosome are reported (they are not independent). The plans are planning aids, not breeding recommendations."""
from __future__ import annotations

import math
import os
from collections import Counter

import networkx as nx
import numpy as np
import pandas as pd

from . import drawcheck
from .io import read_text_table

NO_GROUP = "no group"


def _pairs(path, fish):
    """long table (id1/id2, ida/idb or fish_a/fish_b + theta or kinship) or a square matrix -> i, j, theta of every pair"""
    t = read_text_table(path)
    fish = [str(f) for f in fish]
    for a, b in (("id1", "id2"), ("ida", "idb"), ("fish_a", "fish_b")):
        if a in t and b in t:
            k = next((c for c in ("theta", "kinship", "kinship_theta") if c in t), None)
            if k is None:
                raise SystemExit("kinship table: a column theta or kinship is needed")
            ix = {f: n for n, f in enumerate(fish)}
            t = t[t[a].isin(ix) & t[b].isin(ix)]
            if not len(t) and len(fish) > 1:
                raise SystemExit("kinship table: none of its pairs is a pair of these individuals; the names must be written the same way in both files")
            i, j = t[a].astype(str).map(ix).to_numpy(), t[b].astype(str).map(ix).to_numpy()
            if (i == j).any() or pd.Series(np.minimum(i, j) * len(fish) + np.maximum(i, j)).duplicated().any():
                raise SystemExit("kinship table: a self pair or a repeated pair")
            return i, j, pd.to_numeric(t[k], errors="coerce").to_numpy(float)
    m = t.set_index(t.columns[0])
    m.index, m.columns = m.index.astype(str), m.columns.astype(str)
    if set(fish) - set(m.index) or set(fish) - set(m.columns):
        raise SystemExit("kinship matrix: individuals of the karyotype table are missing")
    i, j = np.triu_indices(len(fish), 1)
    return i, j, m.loc[fish, fish].apply(pd.to_numeric, errors="coerce").to_numpy(float)[i, j]


def number_distribution(q):
    """q: pairs x intervals, P(offspring heterokaryotypic) -> pairs x (n + 1), exact distribution of the number of such intervals"""
    pb = np.ones((len(q), 1))
    for k in range(q.shape[1]):
        nb = np.zeros((len(q), pb.shape[1] + 1))
        nb[:, :-1] += pb * (1 - q[:, k:k + 1])
        nb[:, 1:] += pb * q[:, k:k + 1]
        pb = nb
    return pb


def pair_table(fish, K, i, j, theta, focal, family, component, kin_max, sex=None):
    """K: fish x intervals (0 / 1 / 2, NaN = not called), focal: column numbers"""
    P = K / 2.0
    H = P[i] * (1 - P[j]) + (1 - P[i]) * P[j]
    called = np.isfinite(H)
    other = [k for k in range(K.shape[1]) if k not in set(focal)]

    def mean(cols):
        n = called[:, cols].sum(1)
        return np.where(n > 0, np.nansum(H[:, cols], 1) / np.maximum(n, 1), np.nan), n
    allm, n = mean(list(range(K.shape[1])))
    T = pd.DataFrame(dict(id1=np.array(fish)[i], id2=np.array(fish)[j], family1=family[i], family2=family[j], group1=component[i], group2=component[j], theta=theta,
                          kinship_rule=np.where(np.isfinite(theta), np.where(theta < kin_max, "yes", "no"), "NOT_ASSESSED"), expected_het_share=allm, intervals_called_in_both=n))
    T["same_family"] = np.where((family[i] == "") | (family[j] == ""), "family not declared", np.where(family[i] == family[j], "yes", "no"))
    if sex is not None:
        T["sexes"] = [a + "x" + b for a, b in zip(sex[i], sex[j])]
    if focal:
        full = called[:, focal].all(1)
        nh = np.where(np.isfinite(K[:, focal]).all(1), (K[:, focal] == 1).sum(1), np.nan)
        T["n_het_focal1"], T["n_het_focal2"] = nh[i], nh[j]
        T["parental_het_load"], T["max_het_focal"] = nh[i] + nh[j], np.maximum(nh[i], nh[j])
        T["expected_n_het_focal"] = np.where(full, H[:, focal].sum(1), np.nan)
        T["expected_het_share_others"] = mean(other)[0] if other else np.nan
        D = np.where(full[:, None], number_distribution(np.nan_to_num(H[:, focal])), np.nan)
        for k in range(D.shape[1]):
            T[f"P_offspring_{k}_het_focal"] = D[:, k]
        T["focal_state"] = np.where(full, "COMPUTED", "NOT_ASSESSED {focal karyotype missing}")
    return T


def allowed(T, kin_max, max_load=None, sexes=False):
    m = (T.theta < kin_max).to_numpy()
    if max_load is not None:
        m &= (T.max_het_focal <= max_load).to_numpy()
    if sexes:
        m &= T.sexes.isin(["MxF", "FxM"]).to_numpy()
    return m


def group_matrix(T, groups):
    """every group x group cell; the diagonal holds the pairs inside the group (no self pair)"""
    rows = []
    for a, x in enumerate(groups):
        for y in groups[a:]:
            m = ((T.group1 == x) & (T.group2 == y)) | ((T.group1 == y) & (T.group2 == x))
            d = T[m]
            r = dict(group1=x, group2=y, cell="within" if x == y else "between", pairs=len(d), individuals=len(set(d.id1) | set(d.id2)), pairs_same_family=int((d.same_family == "yes").sum()),
                     pairs_under_kinship_rule=int((d.kinship_rule == "yes").sum()))
            for c, lab in (("expected_het_share", "het"), ("theta", "theta"), ("expected_n_het_focal", "n_het_focal")):
                if c in d:
                    v = d[c].dropna()
                    r.update({f"{lab}_mean": v.mean(), f"{lab}_median": v.median(), f"{lab}_sd": v.std(ddof=1), f"{lab}_q25": v.quantile(.25), f"{lab}_q75": v.quantile(.75)})
            r["note"] = "fewer than 3 pairs" if len(d) < 3 else ""
            rows.append(r)
    return pd.DataFrame(rows)


def distinct_groupings(lab):
    """number of different ways to give the group labels to the families; groups of the same size are interchangeable"""
    n = list(Counter(lab).values())
    k = math.factorial(sum(n))
    for x in n + list(Counter(n).values()):
        k //= math.factorial(x)
    return k


def matrix_null(T, family, component, i, j, n_perm, seed):
    """NEG-: group labels permuted over whole families. Statistic: mean expected heterokaryotypy between groups minus within groups,
    pairs of one family left out (relatives share karyotypes whatever the group)."""
    use = ((component[i] != NO_GROUP) & (component[j] != NO_GROUP) & (T.same_family == "no") & T.expected_het_share.notna()).to_numpy()
    fams = sorted({f for f, c in zip(family, component) if f and c != NO_GROUP})
    lab = {f: component[np.flatnonzero(family == f)[0]] for f in fams}
    if len(fams) < 4 or len(set(lab.values())) < 2 or not use.any():
        return pd.DataFrame([dict(statistic="between minus within", state="NOT_ASSESSED {fewer than 4 families or 2 groups}")])
    if any(len(set(component[family == f])) > 1 for f in fams):
        return pd.DataFrame([dict(statistic="between minus within", state="NOT_ASSESSED {a family lies in two groups}")])
    fx = {f: k for k, f in enumerate(fams)}
    fi, fj = np.array([fx.get(f, -1) for f in family])[i], np.array([fx.get(f, -1) for f in family])[j]
    use &= (fi >= 0) & (fj >= 0)
    v = T.expected_het_share.to_numpy()[use]
    fi, fj = fi[use], fj[use]
    g = np.array([lab[f] for f in fams], object)

    def stat(x):
        w = x[fi] == x[fj]
        return v[~w].mean() - v[w].mean() if w.any() and (~w).any() else np.nan
    obs = stat(g)
    rng = np.random.default_rng(seed)
    nul = np.array([stat(rng.permutation(g)) for _ in range(n_perm)])
    nul = nul[np.isfinite(nul)]
    if not np.isfinite(obs) or not len(nul):
        return pd.DataFrame([dict(statistic="between minus within", state="NOT_ASSESSED {no within- or no between-group pair of different families}")])
    return pd.DataFrame([dict(statistic="between minus within, expected heterokaryotypy, pairs of different families", observed=obs, null_mean=nul.mean(), null_2_5=np.percentile(nul, 2.5),
                              null_97_5=np.percentile(nul, 97.5), P_greater=(1 + (nul >= obs - 1e-12).sum()) / (len(nul) + 1), permutations=len(nul), families=len(fams), seed=seed, state="COMPUTED")])


def rule_cost(T, K, family, component, i, j, kin_max, focal, sexes=False):
    """what every rule keeps: pairs, individuals, families, groups, status number and arrangement diversity"""
    n = K.shape[0]
    TH = np.full((n, n), np.nan)
    TH[i, j] = TH[j, i] = T.theta
    np.fill_diagonal(TH, 0.5)
    base = allowed(T, kin_max, sexes=sexes)
    P = K / 2.0
    rules = [("all pairs", np.ones(len(T), bool)), (f"kinship < {kin_max:g}" + (", male x female" if sexes else ""), base)]
    if focal:
        rules += [(f"as above, both parents with at most {t} heterokaryotypic focal intervals", allowed(T, kin_max, t, sexes)) for t in range(len(focal) + 1)]
    rows = []
    for name, m in rules:
        ix = np.unique(np.r_[i[m], j[m]])
        r = dict(rule=name, pairs=int(m.sum()), share_of_pairs_under_kinship_rule=m.sum() / base.sum() if base.any() else np.nan, individuals_with_a_partner=len(ix), share_of_individuals=len(ix) / n,
                 families=len(set(family[ix]) - {""}), individuals_without_family=int((family[ix] == "").sum()), groups=len(set(component[ix]) - {NO_GROUP}))
        if len(ix):
            th = TH[np.ix_(ix, ix)]
            with np.errstate(all="ignore"):
                p = np.nanmean(P[ix], 0)
            h = 2 * p * (1 - p)
            r.update(status_number=1 / (2 * th.mean()) if np.isfinite(th).all() else np.nan, mean_theta=T.theta[m].mean(), arrangement_2pq=np.nanmean(h), intervals_with_both_arrangements=int(((p > 0) & (p < 1)).sum()))
            if focal:
                r.update(mean_parental_het_load=T.parental_het_load[m].mean(), mean_expected_n_het_focal=T.expected_n_het_focal[m].mean(), arrangement_2pq_focal=np.nanmean(h[focal]))
        rows.append(r)
    return pd.DataFrame(rows)


def match(i, j, w, m):
    """exact minimum-weight pairing with as many pairs as possible, each individual once -> pair rows"""
    ok = np.flatnonzero(m & np.isfinite(w))
    if not len(ok):
        return np.zeros(0, int)
    big = w[ok].max() + 1.0
    G = nx.Graph()
    G.add_weighted_edges_from((int(i[k]), int(j[k]), float(big - w[k])) for k in ok)
    key = {(min(a, b), max(a, b)) for a, b in nx.max_weight_matching(G, maxcardinality=True)}
    return np.array([k for k in ok if (min(i[k], j[k]), max(i[k], j[k])) in key], int)


def plans(T, i, j, m, focal, n_random, seed):
    """one partner per individual. Reference: `n_random` pairings with random weights under the same rule (same number of pairs)."""
    th = T.theta.to_numpy()
    obj = {"minimum kinship": th}
    if focal:
        e = T.expected_n_het_focal.to_numpy()
        obj["fewest heterokaryotypic focal intervals"] = e + 1e-3 * th
        if T.expected_het_share_others.notna().any():
            obj["fewest heterokaryotypic focal intervals, then diversity at the others"] = e - 0.5 * T.expected_het_share_others.to_numpy() + 1e-3 * th
    rows, out = [], []

    def line(name, s, rep=""):
        d = T.iloc[s]
        r = dict(plan=name, replicate=rep, pairs=len(s), individuals=2 * len(s), mean_theta=d.theta.mean(), max_theta=d.theta.max(), mean_expected_het_share=d.expected_het_share.mean(), pairs_same_family=int((d.same_family == "yes").sum()))
        if focal:
            r.update(mean_parental_het_load=d.parental_het_load.mean(), mean_expected_n_het_focal=d.expected_n_het_focal.mean(), mean_P_offspring_0_het_focal=d.P_offspring_0_het_focal.mean(), mean_expected_het_share_others=d.expected_het_share_others.mean())
        return r
    for name, w in obj.items():
        s = match(i, j, w, m)
        rows.append(line(name, s))
        out.append(T.iloc[s].assign(plan=name))
    rng = np.random.default_rng(seed)
    use = m & np.all([np.isfinite(w) for w in obj.values()], 0)
    rows += [line("reference: random pairing under the same rule", match(i, j, rng.random(len(T)), use), r + 1) for r in range(n_random)]
    return pd.DataFrame(rows), pd.concat(out)


def compute(k, fish, family, comp, i, j, th, focal, kin_max, max_het=None, sex=None, permutations=1000, random_plans=20, seed=20261208, plan_limit=600):
    """every crossing table from arrays -> (tables, allowed pairs, notes)"""
    notes = []
    T = pair_table(fish, k, i, j, th, focal, family, comp, kin_max, sex)
    m = allowed(T, kin_max, max_het if focal else None, sex is not None)
    groups = sorted(set(comp) - {NO_GROUP}) + ([NO_GROUP] if (comp == NO_GROUP).any() else [])
    out = {"CROSSING_PAIRS": T, "CROSSING_GROUP_MATRIX": group_matrix(T, groups), "CROSSING_GROUP_NULL": matrix_null(T, family, comp, i, j, permutations, seed),
           "CROSSING_RULE_COST": rule_cost(T, k, family, comp, i, j, kin_max, focal, sex is not None)}
    N = out["CROSSING_GROUP_NULL"].iloc[0]
    if N.state == "COMPUTED":
        fam = {f: c for f, c in zip(family, comp) if f and c != NO_GROUP}
        drawcheck.warn(N.permutations, 1, distinct=min(distinct_groupings(fam.values()), 10 ** 18), corrected=False, what="between minus within components", out=notes.append)
    if not m.any():
        notes.append("no pair is allowed by the rule: no pairing plan")
    elif len(fish) > plan_limit:
        notes.append(f"pairing plans NOT_RUN: {len(fish)} individuals, limit {plan_limit} (exact matching is slow above it)")
    else:
        out["CROSSING_PLANS"], out["CROSSING_PLAN_PAIRS"] = plans(T, i, j, m, focal, random_plans, seed)
    return out, m, notes


def run(a):
    K = read_text_table(a.karyotypes, True).replace("", np.nan)
    K.index, K.columns = K.index.astype(str), K.columns.astype(str)
    if K.index.duplicated().any() or K.columns.duplicated().any():
        raise SystemExit("--karyotypes: an individual or an interval occurs twice")
    K = K.apply(pd.to_numeric, errors="coerce")
    bad = K.notna() & ~K.isin([0, 1, 2])
    if bad.any().any():
        raise SystemExit("--karyotypes: values must be 0, 1, 2 or empty")
    fish = list(K.index)
    family, comp, sex = np.array([""] * len(fish), object), np.array([NO_GROUP] * len(fish), object), None
    if a.groups:
        g = read_text_table(a.groups)
        g = g.drop_duplicates(g.columns[0]).set_index(g.columns[0]).reindex(fish)
        none = {"", "none", "na", "nan", "unassigned", "not in network", NO_GROUP}
        clean = lambda c, e: np.array([e if pd.isna(v) or str(v).strip().lower() in none else str(v).strip() for v in g[c]], object)
        if a.family_col in g:
            family = clean(a.family_col, "")
        if a.group_col in g:
            comp = clean(a.group_col, NO_GROUP)
        if a.use_sex:
            if "sex" not in g:
                raise SystemExit("--use-sex: no column sex in --groups")
            sex = np.array([str(v).strip().upper()[:1] if str(v).strip().upper()[:1] in ("M", "F") else "?" for v in g["sex"].fillna("")], object)
    elif a.use_sex:
        raise SystemExit("--use-sex needs --groups with a column sex")
    focal, notes = [], []
    if a.focal:
        f = pd.read_csv(a.focal, sep="\t", comment="#", dtype=str, keep_default_na=False)
        if "interval" not in f:
            raise SystemExit("--focal: a column interval is needed")
        miss = [x for x in f.interval if x not in K.columns]
        if miss:
            raise SystemExit(f"--focal: {len(miss)} interval(s) not in --karyotypes, first {miss[0]}")
        f = f.drop_duplicates("interval")
        focal = [list(K.columns).index(x) for x in f.interval]
        if "chrom" in f and (f.chrom != "").all():
            two = f.chrom[f.chrom.duplicated()].unique()
            notes.append("focal intervals on different chromosomes" if not len(two) else "NOT INDEPENDENT: more than one focal interval on " + ", ".join(two) + "; P_offspring columns assume independence")
        else:
            notes.append("independence of the focal intervals not checked (no column chrom)")
    i, j, th = _pairs(a.kinship, fish)
    want = len(fish) * (len(fish) - 1) // 2
    if len(i) < want:
        notes.append(f"{want - len(i)} of {want} pairs have no kinship value and are left out")
    k = K.to_numpy(float)
    out, m, more = compute(k, fish, family, comp, i, j, th, focal, a.kin_max, a.max_het, sex, a.permutations, a.random_plans, a.seed)
    notes += more
    os.makedirs(a.out, exist_ok=True)
    from . import __version__
    from .maturity import EXPERIMENTAL
    import hashlib
    md = "; ".join(f"{n}={os.path.basename(p)} md5 {hashlib.md5(open(p, 'rb').read()).hexdigest()}" for n, p in (("karyotypes", a.karyotypes), ("kinship", a.kinship), ("groups", a.groups), ("focal", a.focal)) if p)
    head = [f"# broodlink {__version__} crossing {EXPERIMENTAL}", f"# inputs: {md}", f"# kin_max {a.kin_max:g}; max_het {a.max_het}; use_sex {a.use_sex}; permutations {a.permutations}; random plans {a.random_plans}; seed {a.seed}",
            "# Mendelian expectations; planning aid, not a breeding recommendation" + ("" if a.use_sex else "; sex not used")] + ["# note: " + n for n in notes]
    for n, t in out.items():
        with open(os.path.join(a.out, n + ".tsv"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(head) + "\n")
            t.to_csv(fh, sep="\t", index=False, float_format="%.6g")
    print(f"{len(m)} pairs, {int(m.sum())} allowed; {len(focal)} focal intervals; {len(out['CROSSING_GROUP_MATRIX'])} group cells")
    for n in notes:
        print("note: " + n)
    return out


def add_parser(sub):
    p = sub.add_parser("crossing", help="[EXPERIMENTAL] expected offspring karyotypes of every pair, group x group matrix, cost of a pairing rule, exact pairing plans")
    p.add_argument("--karyotypes", required=True, metavar="TSV", help="individual x interval, copies of the class-2 arrangement (0, 1, 2; empty = not called); for a gene cluster: the karyotype of the interval that carries it")
    p.add_argument("--kinship", required=True, metavar="TSV", help="pairs (id1, id2, theta; NGSrelate .res accepted) or a square matrix (exports/kinship_theta_matrix.tsv)")
    p.add_argument("--groups", metavar="TSV", help="individual (first column), family, group [, sex]")
    p.add_argument("--family-col", default="family")
    p.add_argument("--group-col", default="group", help="column of the pedigree component or stock")
    p.add_argument("--focal", metavar="TSV", help="column interval [, chrom]: intervals whose heterokaryotypes are to be avoided (e.g. pericentric)")
    p.add_argument("--kin-max", type=float, default=0.0884, help="pairs at or above this kinship are not allowed (default 0.0884, second degree)")
    p.add_argument("--max-het", type=int, help="plans: only parents with at most this number of heterokaryotypic focal intervals")
    p.add_argument("--use-sex", action="store_true", help="only male x female pairs (column sex of --groups; declared, not checked)")
    p.add_argument("--permutations", type=int, default=1000)
    p.add_argument("--random-plans", type=int, default=20)
    p.add_argument("--seed", type=int, default=20261208)
    p.add_argument("--out", default="broodlink_crossing", metavar="DIR")
