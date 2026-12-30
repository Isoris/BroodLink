"""Folder structural_variants/: the variant calls themselves (port of Tables S3, S3b, S3c, LD-BLOCKS and S-H9 of the hatchery manuscript).

catalogue          calls per input and class: number, length, size classes
per_fish           calls and sequence carried by each fish, share of missing genotypes
linkage_decay      |r| between two calls by distance, outside the intervals, beside calls on other chromosomes and shuffled fish
shared_per_link    rare deletions that fit a cross in both families of a link, per allele-frequency class and per chromosome, beside pairs of
                   families that are not linked. Common deletions are shared by any two families: only the rare classes say something.
linkage_blocks, caller_agreement, cross_misfit, sharing_settings, sibling_concordance, missing_cutoffs: see sv_checks.py

Counts describe the calls given, not the true number of variants."""
from __future__ import annotations

import itertools
import os

import numpy as np
import pandas as pd

from . import __version__, maturity
from .io import detail, has_reference_genotypes, warn_draws_each, write_tsv
from .audit import SV_LIKE

FOLDER = "structural_variants"
SIZES = [0, 50, 100, 500, 1000, 5000, 10000, 50000, 100000, 1000000, np.inf]
CROSS = [(a, b) for a in range(3) for b in range(a, 3)]


def size_label(a, b):
    return f">={a:,}" if b == np.inf else f"{a:,}-{b:,}"


def lengths(ms):
    """bp of each call: span of a deletion or duplication, inserted bases of an insertion; NaN unknown"""
    if ms.klass == "INS":
        v = [ms.ins.get((c, p, i)) for c, p, i in zip(ms.chrom, ms.pos, ms.ids)]
        return np.array([x["length"] if x and x["length"] else np.nan for x in v], float)
    n = (ms.end - ms.pos).astype(float)
    return np.where(n > 0, n, np.nan)


def catalogue(sets):
    rows, size = [], []
    for ms in sets:
        n = lengths(ms)
        k = n[np.isfinite(n)]
        c = (ms.G > 0).sum(1)
        rows.append(dict(marker_set=ms.name, marker_class=ms.klass, calls=ms.n, calls_with_length=len(k), total_bp=k.sum() if len(k) else np.nan, **dict(zip(("length_q1", "length_median", "length_q3"), np.percentile(k, [25, 50, 75]) if len(k) else [np.nan] * 3)),
                         carried_by_none=int((c == 0).sum()), carried_by_one=int((c == 1).sum()), genotypes_missing=float((ms.G < 0).mean()) if ms.n else np.nan,
                         reference_genotypes="yes" if has_reference_genotypes(ms) else "no: a fish without the call is not known to lack the variant"))
        for a, b in zip(SIZES[:-1], SIZES[1:]):
            m = (n >= a) & (n < b)
            size.append(dict(marker_set=ms.name, marker_class=ms.klass, size_bp=size_label(a, b), calls=int(m.sum()), share=m.sum() / max(len(k), 1), median_carriers=np.median(c[m]) if m.any() else np.nan))
    return pd.DataFrame(rows), pd.DataFrame(size)


def per_fish(sets):
    out = []
    for ms in sets:
        n = np.nan_to_num(lengths(ms))
        out.append(pd.DataFrame(dict(individual=ms.samples, marker_set=ms.name, marker_class=ms.klass, calls_carried=(ms.G > 0).sum(0), carried_without_length=np.isnan(lengths(ms)) @ (ms.G > 0), heterozygous=(ms.G == 1).sum(0), homozygous=(ms.G == 2).sum(0),
                                     sequence_bp=np.where((np.isfinite(lengths(ms)) @ (ms.G > 0) > 0) | ((ms.G > 0).sum(0) == 0), n @ (ms.G > 0), np.nan), genotypes_missing=(ms.G < 0).mean(0))))
    return pd.concat(out, ignore_index=True)


def _z(ms, rows, cols, min_called):
    X = ms.dosage()[rows][:, cols].astype(float)
    ok = np.isfinite(X)
    n = ok.sum(1)
    m = np.where(ok, X, 0).sum(1) / np.maximum(n, 1)
    X = np.where(ok, X - m[:, None], 0)
    p = m / 2
    v = (X ** 2).sum(1)
    return X, ok, (n >= min_called * len(cols)) & (np.minimum(p, 1 - p) >= .05) & (v > 0)


def _r(X, ok, i, j):
    """correlation over the fish called in both"""
    w = ok[i] & ok[j]
    a, b = np.where(w, X[i], 0), np.where(w, X[j], 0)
    n = np.maximum(w.sum(1), 1)
    a, b = np.where(w, a - (a.sum(1) / n)[:, None], 0), np.where(w, b - (b.sum(1) / n)[:, None], 0)
    s = np.sqrt((a ** 2).sum(1) * (b ** 2).sum(1))
    return np.where(s > 0, np.abs((a * b).sum(1)) / np.where(s > 0, s, 1), np.nan)


def linkage_decay(ms, inside, fish, c, seed):
    """inside: bool per marker (inside an interval) -> |r| per distance class"""
    rng = np.random.default_rng([seed, 13])
    ix = {s: k for k, s in enumerate(ms.samples)}
    cols = [ix[f] for f in fish if f in ix]
    k = np.flatnonzero(~inside)
    if len(k) > c["decay_max_markers"]:
        k = np.sort(rng.choice(k, c["decay_max_markers"], replace=False))
    X, ok, good = _z(ms, k, cols, c["min_called"])
    X, ok, k = X[good], ok[good], k[good]
    o = np.lexsort((ms.pos[k], ms.chrom[k].astype(str)))
    X, ok, k = X[o], ok[o], k[o]
    if len(k) < 20:
        return pd.DataFrame([dict(state="NOT_ASSESSED {fewer than 20 usable calls}")])
    pos, ch = ms.pos[k].astype(np.int64), np.unique(ms.chrom[k].astype(str), return_inverse=True)[1]
    rows = []

    def add(label, i, j):
        if len(i) > c["decay_max_pairs"]:
            s = rng.choice(len(i), c["decay_max_pairs"], replace=False)
            i, j = i[s], j[s]
        r = np.concatenate([_r(X, ok, i[a:a + 5000], j[a:a + 5000]) for a in range(0, len(i), 5000)]) if len(i) else np.zeros(0)
        r = r[np.isfinite(r)]
        rows.append(dict(distance=label, pairs=len(r), median_abs_r=np.median(r) if len(r) else np.nan, share_abs_r_ge_0_8=(r >= .8).mean() if len(r) else np.nan, state="COMPUTED" if len(r) else "NOT_ASSESSED {no pair}"))
    D = c["decay_distances_bp"]
    pair = [], []
    for step in range(1, len(k)):
        near = (ch[step:] == ch[:-step]) & (pos[step:] - pos[:-step] <= D[-1])
        if not near.any():
            break
        pair[0].append(np.flatnonzero(near)); pair[1].append(np.flatnonzero(near) + step)
    i, j = (np.concatenate(x) if x else np.zeros(0, int) for x in pair)
    gap = pos[j] - pos[i]
    for a, b in zip([-1] + D[:-1], D):
        m = (gap > a) & (gap <= b)
        add(f"{max(a, 0):,}-{b:,} bp", i[m], j[m])
    i, j = rng.integers(0, len(k), (2, 4 * c["decay_max_pairs"]))
    far = (ch[i] == ch[j]) & (np.abs(pos[i] - pos[j]) >= c["decay_far_bp"])
    add(f"same chromosome, at least {c['decay_far_bp'] / 1e6:g} Mb", i[far], j[far])
    m = ch[i] != ch[j]
    add("different chromosomes", i[m], j[m])
    if not m.any():                                               # one chromosome: any two calls
        m = i != j
    for x in range(len(X)):                                       # NEG-: every call gets its own order of the fish
        p = rng.permutation(X.shape[1])
        X[x], ok[x] = X[x, p], ok[x, p]
    add("NEG-: fish shuffled within each call", i[m], j[m])
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ deletions shared by the two families of a link
def fit_probability(n0, n1, n2, err, rule="published"):
    """P that a family of the best-fitting cross gives a genotype count that fits no better. rule published: fit = likelihood of the genotypes one by one, as in the original
    study (a 1:1 cross then never misfits by its ratio, only by an impossible genotype); exact: probability of the count (exact multinomial test)"""
    P = []
    for a, b in CROSS:
        x, y = a / 2, b / 2
        P.append(np.array([(1 - x) * (1 - y), x * (1 - y) + y * (1 - x), x * y]) * (1 - err) + err / 3)
    L = np.log(np.array(P))
    n = n0 + n1 + n2
    best = L[np.argmax(L @ np.array([n0, n1, n2]))]
    f = np.concatenate([[0], np.cumsum(np.log(np.arange(1, n + 1)))])
    i, j = np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing="ij")
    i, j = i[i + j <= n], j[i + j <= n]
    k = n - i - j
    ll = i * best[0] + j * best[1] + k * best[2]
    full = f[n] - f[i] - f[j] - f[k] + ll
    fit = full if rule == "exact" else ll
    return float(np.exp(full)[fit <= fit[(i == n0) & (j == n1)][0] + 1e-9].sum())


def coherent(G, chrom, members, used, c):
    """{family: bool per call}: variant, carried, called in at least 3 usable fish, offspring genotypes fit a cross"""
    n = (G[:, used] >= 0).sum(1)
    af = np.where(G[:, used] > 0, G[:, used], 0).sum(1) / np.maximum(2 * n, 1)
    ok = (n > 0) & (af > c["link_af_min"]) & (af < 1 - c["link_af_min"])
    miss = {ch: (G[chrom == ch] < 0).mean(0) for ch in pd.unique(chrom)}
    seen, out = {}, {}
    for f, v in members.items():
        r = np.zeros(len(G), bool)
        for ch, m in miss.items():
            w = v[m[v] <= c["link_max_missing"]]
            if len(w) < 3:
                continue
            k = np.flatnonzero((chrom == ch) & ok)
            s = G[k][:, w]
            N = np.stack([(s == g).sum(1) for g in range(3)], 1)
            for x, t in zip(k, map(tuple, N)):
                if t[1] + t[2] and sum(t) >= 3:
                    if t not in seen:
                        seen[t] = fit_probability(*t, c["link_genotype_error"], c["link_fit_rule"]) >= .05
                    r[x] = seen[t]
        out[f] = r
    return out, af


def shared_per_link(ms, members, links, scores, c, linked, min_n):
    """links: (family, family, status); scores: audit table with LLR_one, or None. -> (per link x class, per link x chromosome)"""
    ix = {s: k for k, s in enumerate(ms.samples)}
    mem = {f: np.array([ix[s] for s in v if s in ix], int) for f, v in members.items()}
    used = np.unique(np.concatenate(list(mem.values())))               # allele frequency: every fish in a family
    mem = {f: v for f, v in mem.items() if len(v) >= 3}
    C, af = coherent(ms.G, ms.chrom, mem, used, c)
    score = {} if scores is None else {frozenset((a, b)): x for a, b, x in zip(scores.unit_a, scores.unit_b, scores.LLR_one) if np.isfinite(x)}
    free = [p for p in itertools.combinations(sorted(f for f in mem if len(mem[f]) >= min_n), 2) if frozenset(p) not in linked]
    klass = [("all", 1.0)] + [(f"<= {x:g}", x) for x in c["link_af_classes"]]
    enough = lambda f: C[f].sum() >= c["link_min_coherent_share"] * max(1, np.median([v.sum() for v in C.values()]))
    rows, chro = [], []
    chroms = pd.unique(ms.chrom)
    middle = c["link_af_drawn"]
    for a, b, status in links:
        if a not in C or b not in C:
            continue
        s = score.get(frozenset((a, b)))
        near = sorted(free, key=lambda p: abs(score.get(frozenset(p), np.inf) - s))[:c["link_null_pairs"]] if s is not None else free[:]
        if s is None:                                             # no score: pairs of families of the most similar sizes
            z = np.log(sorted((len(mem[a]), len(mem[b]))))
            near = sorted(free, key=lambda p: np.abs(np.log(sorted((len(mem[p[0]]), len(mem[p[1]])))) - z).sum())[:c["link_null_pairs"]]
        both = C[a] & C[b]
        scored = enough(a) and enough(b)
        why = "COMPUTED" if scored and len(near) >= 5 else "NOT_ASSESSED {" + ("too few unlinked pairs" if scored else "a family has too few usable fish") + "}"
        for name, t in klass:
            m = af <= t
            n = np.array([(C[x] & C[y] & m).sum() for x, y in near])
            med = np.median(n) if len(n) else np.nan
            o = int((both & m).sum())
            rows.append(dict(family_a=a, family_b=b, link_status=status, allele_frequency=name, shared=o, null_median=med, null_95=np.percentile(n, 95) if len(n) else np.nan, ratio_to_null=o / med if why == "COMPUTED" and med else np.nan,
                             above_null_95=(o > np.percentile(n, 95)) if why == "COMPUTED" and len(n) >= 19 else "", share_of_null_at_least=(1 + (n >= o).sum()) / (1 + len(n)) if why == "COMPUTED" else np.nan, null_pairs=len(near), null_is="nearest in LLR_one" if s is not None else "nearest in family sizes", coherent_a=int(C[a].sum()), coherent_b=int(C[b].sum()), state=why))
        m = af <= middle
        for ch in chroms:
            h = m & (ms.chrom == ch)
            n = np.array([(C[x] & C[y] & h).sum() for x, y in near])
            o = int((both & h).sum())
            chro.append(dict(family_a=a, family_b=b, link_status=status, chrom=ch, shared=o, null_median=np.median(n) if len(n) else np.nan, null_95=np.percentile(n, 95) if len(n) else np.nan, state=why))
    T = pd.DataFrame(rows)
    if len(T):
        warn_draws_each(T, T.null_pairs[T.share_of_null_at_least.notna()], "share_of_null_at_least, read as a P", limit=c["link_null_pairs"])
    return T, pd.DataFrame(chro)


def write_structural(run):
    c = run.cfg["structural_variants"]
    d = os.path.join(run.out, FOLDER)
    if not c["run"] or "families" not in run.t:
        return []
    os.makedirs(d, exist_ok=True)
    made, layers = [], []
    keep = run.t.setdefault("structural_variants", {})             # read by the figures

    def put(df, name, desc, part):
        keep[name] = df
        lab, why = maturity.PARTS[part]
        write_tsv(df, os.path.join(d, name + ".tsv"), run.header(desc) + [f"maturity: {lab} {why}"])
        made.append((name, desc, len(df)))
    sets = [m for m in run.sets if m.klass in SV_LIKE and m.n]
    if not sets:
        layers.append(("all", "NOT_RUN", "no structural-variant input"))
    else:
        A, B = catalogue(sets)
        put(A, "catalogue", "Calls per input and class. Lengths: span of a deletion, duplication or inversion; inserted bases of an insertion. Overlapping calls are counted separately.", "structural.catalogue")
        put(B, "size_classes", "Calls per size class.", "structural.catalogue")
        put(per_fish(sets), "per_fish", "Calls and sequence carried by every individual (1 or 2 copies of the variant; each call counted once).", "structural.catalogue")
        layers.append(("catalogue", "RUN", ""))
        fish = [str(x) for x in run.t["families"]["membership"].individual]
        co = run.interval_coords()
        out = []
        for ms in sets:
            if ms.klass not in ("DEL", "DUP") or not has_reference_genotypes(ms):
                continue
            inside = np.zeros(ms.n, bool)
            for ch, s, e in co.values():
                inside |= (ms.chrom == ch) & (ms.pos <= e) & (np.maximum(ms.end, ms.pos) > s)
            T = linkage_decay(ms, inside, fish, c, run.seed)
            T.insert(0, "marker_set", ms.name)
            out.append(T)
        if out:
            from . import sv_checks as X
            use = [m for m in sets if m.klass in ("DEL", "DUP") and has_reference_genotypes(m)]
            inside = np.concatenate([np.any([(m.chrom == ch) & (m.pos <= e) & (np.maximum(m.end, m.pos) > s) for ch, s, e in co.values()] or [np.zeros(m.n, bool)], axis=0) for m in use])
            fam = run.t["families"]["membership"].family.astype(str).tolist()
            real = set(run.t["families"]["families"].family.astype(str)) if len(run.t["families"]["families"]) else set()
            P, Q = X.blocks(use, inside, fish, [f if f in real else "" for f in fam], c, run.seed)
            put(P, "linkage_blocks_by_threshold", "Blocks of co-varying calls outside the intervals at several thresholds, beside the count with the fish shuffled within each call. The number follows the threshold: it is not a count of events.", "structural.blocks")
            put(Q, "linkage_blocks", f"The blocks at |r| >= {c['block_threshold']:g}: at least 3 calls at 2 loci, starts within {c['block_reach_bp']:,} bp of another call of the block.", "structural.blocks")
            put(pd.concat(out, ignore_index=True), "linkage_decay", "Absolute correlation of dosages between two calls by distance, calls outside the intervals, minor allele frequency at least 0.05.", "structural.linkage_decay")
        layers.append(("linkage decay", "RUN" if out else "NOT_RUN", "" if out else "no deletion or duplication input with reference genotypes"))
        from . import sv_checks as X
        F = run.t["families"]["families"]
        M = run.t["families"]["membership"]
        mem = {f: M.individual[M.family.astype(str) == f].astype(str).tolist() for f in (sorted(set(F.family.astype(str))) if len(F) else [])}
        put(X.missing_cutoffs(sets, {s for v in mem.values() for s in v}), "missing_cutoffs", "Individuals whose share of missing genotypes is above each limit.", "structural.checks")
        other = getattr(run, "compare_sets", [])
        if other:
            P, Q = X.caller_agreement(sets, other, c)
            if len(P):
                put(P, "caller_agreement", "Calls matched by the best call of the same class in --compare-vcf. Overlap = shared bases / longer call; insertions: shorter / longer inserted length, starts close together. Both callers read the same reads: agreement is not proof.", "structural.callers")
                put(Q, "caller_agreement_per_fish", "Carriers of the matched calls in both files, per individual.", "structural.callers")
            layers.append(("caller agreement", "RUN" if len(P) else "NOT_RUN", "" if len(P) else "no variant class in both files"))
        else:
            layers.append(("caller agreement", "NOT_RUN", "no second caller (--compare-vcf)"))
        full = [m for m in sets if m.klass == "DEL" and has_reference_genotypes(m)]
        if full and mem:
            big = min(full, key=lambda m: (-m.n, str(m.name)))
            P, V, Z = X.cross_misfit(big, mem, c, run.cfg["audit"]["min_family_size"])
            put(P, "cross_misfit_per_family", "Deletions whose offspring genotypes fit no parental cross (exact P < 0.05 at the set genotype error; about 5 % or less are expected by chance).", "structural.checks")
            put(V, "cross_misfit_in_several_families", "Deletions that misfit in at least two families: likely wrong genotypes, not good markers.", "structural.checks")
            put(Z, "cross_misfit_distribution", "Families in which a deletion misfits, beside the count expected if families misfit independently.", "structural.checks")
            put(X.sibling_concordance(big, mem, c, run.seed), "sibling_concordance", "Same genotype among full sibs, per family and chromosome, beside random sets with one fish per other family.", "structural.checks")
            layers.append(("fit to a cross, sibling concordance", "RUN", ""))
        else:
            layers.append(("fit to a cross, sibling concordance", "NOT_RUN", "no family" if full else "no deletion input with reference genotypes"))
        N = run.t.get("network", {}).get("links")
        dl = [m for m in sets if m.klass == "DEL" and has_reference_genotypes(m)]
        if N is None or not len(N) or not dl:
            layers.append(("deletions shared per link", "NOT_RUN", "no link between families" if dl else "no deletion input with reference genotypes"))
        else:
            a, b = ("family_a", "family_b") if "family_a" in N else ("unit_a", "unit_b")
            st = "link_status" if "link_status" in N else "status"
            links = list(zip(N[a].astype(str), N[b].astype(str), N[st].astype(str) if st in N else [""] * len(N)))
            E = run.t.get("audit", {}).get("edges")
            E = E if E is not None and "LLR_one" in E and pd.to_numeric(E.LLR_one, errors="coerce").notna().any() else None
            L, H = shared_per_link(min(dl, key=lambda m: (-m.n, str(m.name))), mem, links, E, c, {frozenset(x[:2]) for x in links}, run.cfg["audit"]["min_family_size"])
            put(L, "shared_deletions_per_link", "Deletions whose genotypes fit a cross in both families of a link, by allele frequency, beside pairs of families without a link. Not evidence of its own: the links were found in the same fish.", "structural.shared_per_link")
            put(H, "shared_deletions_per_link_and_chromosome", f"The same per chromosome, allele frequency at most {c['link_af_drawn']:g}.", "structural.shared_per_link")
            put(X.sharing_settings(min(dl, key=lambda m: (-m.n, str(m.name))), mem, [x for x in links if x[2] != "rejected"], E, c, {frozenset(x[:2]) for x in links}, run.cfg["audit"]["min_family_size"]), "sharing_settings",
                "Link x chromosome cells whose sharing of deletions is above unlinked pairs, under every combination of settings.", "structural.checks")
            layers.append(("deletions shared per link", "RUN", ""))
    write_tsv(pd.DataFrame(layers, columns=["layer", "state", "note"]), os.path.join(d, "layers.tsv"), run.header("Layers of this folder; a layer that did not run names the missing input."))
    with open(os.path.join(d, "README.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"BroodLink {__version__} - structural variants\n\n{__doc__}\n\n" + "".join(f"{n}.tsv\n  {t}\n  rows: {k}\n\n" for n, t, k in made))
    keep["layers"] = pd.DataFrame(layers, columns=["layer", "state", "note"])
    detail(f"structural_variants/ ({len(made)} tables)")
    return made
