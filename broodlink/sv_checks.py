"""More tables of folder structural_variants/ (port of LD-BLOCKS, NEW-H20 and S-H8 of the hatchery manuscript).

linkage_blocks              calls that vary together outside the intervals. Units of linkage in a cohort with few parents, not events and not
                            haplotypes: their number depends on the threshold, so every threshold is given beside the same count with fish shuffled.
caller_agreement            --compare-vcf: calls of the same class found by a second caller, by size and reciprocal overlap; carriers per fish.
                            The second file is used here only: it is not independent of the first (same reads) and never enters a pedigree step.
cross_misfit                genotypes that fit no parental cross, per family, and calls that misfit in several families (likely miscalls)
sharing_settings            how the sharing of deletions per link and chromosome depends on the settings
sibling_concordance         identical genotypes among full sibs per chromosome, beside sets with one fish per family
missing_cutoffs             fish lost at each limit of missing genotypes"""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd

from .io import warn_draws, warn_draws_each
from .nomination import bh
from .structural import SIZES, _r, _z, fit_probability, lengths, size_label


# ------------------------------------------------------------------ blocks of linked calls
def stack(sets, fish):
    """dosage input of several classes on one list of fish -> (list of (set, rows)) merged into plain arrays"""
    from .io import MarkerSet
    use = [f for f in fish if all(f in set(m.samples) for m in sets)]
    p = [m.subset_samples(use) for m in sets]
    D = np.vstack([np.where(m.D == 255, np.nan, m.D / 100) if m.D is not None else np.where(m.G < 0, np.nan, m.G) for m in p]).astype(np.float32)
    q = MarkerSet("+".join(dict.fromkeys(m.klass for m in sets)), "SV", "", "", use, *(np.concatenate([getattr(m, k) for m in p]) for k in ("chrom", "pos", "end", "ids", "G")))
    q.dosage = lambda: D
    return q, np.concatenate([[m.klass] * m.n for m in p])


def near_pairs(ch, pos, reach):
    """index pairs i < j on one chromosome, starts at most `reach` apart; input sorted"""
    out = [], []
    for step in range(1, len(pos)):
        near = (ch[step:] == ch[:-step]) & (pos[step:] - pos[:-step] <= reach)
        if not near.any():
            break
        k = np.flatnonzero(near)
        out[0].append(k); out[1].append(k + step)
    return tuple(np.concatenate(x) if x else np.zeros(0, int) for x in out)


def sign_flip_p(X, ok, i, j, unit, flips, rng):
    """does the correlation hold over families? the sign of each family's share of the covariance is flipped at random"""
    u = np.unique(unit, return_inverse=True)[1]
    U = np.eye(u.max() + 1, dtype=np.float32)[u]
    S = rng.choice(np.array([-1, 1], np.float32), (U.shape[1], flips))
    P = np.empty(len(i))
    for a in range(0, len(i), 4000):
        s = slice(a, a + 4000)
        w = ok[i[s]] & ok[j[s]]
        c = (np.where(w, X[i[s]] * X[j[s]], 0).astype(np.float32)) @ U
        P[s] = (1 + (np.abs(c @ S) >= np.abs(c.sum(1))[:, None] * (1 - 1e-6)).sum(1)) / (flips + 1)
    return P


def groups(n, i, j):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    return connected_components(coo_matrix((np.ones(len(i)), (i, j)), (n, n)), directed=False)[1]


def linked_blocks(X, ok, ch, pos, end, i, j, r, good, t, locus_r, cut_r):
    """calls joined by |r| >= t, then cut by average linkage at |r| cut_r -> list of (rows, number of loci, median |r|)"""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    m = good & (r >= t)
    lab = groups(len(pos), i[m], j[m])
    over = good & (r >= locus_r) & (pos[j] <= end[i])            # overlapping and co-varying calls: one locus
    locus = groups(len(pos), i[over], j[over])
    out = []
    n = np.bincount(lab)
    order = np.argsort(lab, kind="stable")
    for rows in np.split(order, np.cumsum(n)[:-1]):
        if len(rows) < 3:
            continue
        a, b = np.triu_indices(len(rows), 1)
        d = 1 - np.nan_to_num(np.concatenate([_r(X, ok, rows[a[s:s + 20000]], rows[b[s:s + 20000]]) for s in range(0, len(a), 20000)]))
        cut = fcluster(linkage(np.maximum(d, 0), "average"), 1 - min(t, cut_r), "distance")
        D = squareform(d)
        for c in np.unique(cut):
            k = np.flatnonzero(cut == c)
            loci = len(set(locus[rows[k]]))
            if len(k) >= 3 and loci >= 2:
                out.append((rows[k], loci, float(np.median(1 - D[np.ix_(k, k)][np.triu_indices(len(k), 1)]))))
    return out


def blocks(sets, inside, fish, family, c, seed):
    """-> (counts per threshold, one row per block at the main threshold)"""
    ms, klass = stack(sets, fish)
    rng = np.random.default_rng([seed, 21])
    k = np.flatnonzero(~inside)
    X, ok, good = _z(ms, k, np.arange(len(ms.samples)), c["min_called"])
    X, ok, k = X[good], ok[good], k[good]
    o = np.lexsort((ms.pos[k], ms.chrom[k].astype(str)))
    X, ok, k = X[o], ok[o], k[o]
    state = lambda w: pd.DataFrame([dict(state=f"NOT_ASSESSED {{{w}}}")])
    if len(k) < 10 or len(ms.samples) < 10:
        return state("fewer than 10 usable calls or fish"), state("no block search")
    ch, pos, end = np.unique(ms.chrom[k].astype(str), return_inverse=True)[1], ms.pos[k].astype(np.int64), np.maximum(ms.end[k], ms.pos[k]).astype(np.int64)
    i, j = near_pairs(ch, pos, c["block_reach_bp"])
    if not len(i):
        return state("no two calls within the reach"), state("no block search")
    fam = dict(zip(fish, family))
    unit = np.array([fam.get(f) or "one_" + f for f in ms.samples])
    corr = lambda X, ok: np.nan_to_num(np.concatenate([_r(X, ok, i[a:a + 5000], j[a:a + 5000]) for a in range(0, len(i), 5000)]))
    r = corr(X, ok)
    P = sign_flip_p(X, ok, i, j, unit, c["block_sign_flips"], rng)
    keep = bh(P) <= .05
    warned = []                                                  # one sign per family or single fish; all signs changed = the same |sum|
    warn_draws(warned, c["block_sign_flips"], len(P), 2 ** (len(set(unit)) - 1), what="linkage blocks, sign flips of the pairs of calls")
    Y, w = X.copy(), ok.copy()
    for x in range(len(Y)):                                       # NEG-: every call gets its own order of the fish
        p = rng.permutation(Y.shape[1])
        Y[x], w[x] = Y[x, p], w[x, p]
    r0 = corr(Y, w)
    half = lambda x: (ms.G[k[x]] > 0).mean(0) >= .5               # fish that carry at least half of the calls
    rows, main = [], []
    for t in c["block_thresholds"]:
        B = linked_blocks(X, ok, ch, pos, end, i, j, r, keep, t, c["block_locus_r"], c["block_cut_r"])
        N = linked_blocks(Y, w, ch, pos, end, i, j, r0, np.ones(len(i), bool), t, c["block_locus_r"], c["block_cut_r"])
        span = np.array([end[x[0]].max() - pos[x[0]].min() for x in B], float)
        rows.append(dict(abs_r_at_least=t, blocks=len(B), calls_in_blocks=sum(len(x[0]) for x in B), blocks_fish_shuffled=len(N), median_span_bp=np.median(span) if len(B) else np.nan, longest_span_bp=span.max() if len(B) else np.nan,
                         blocks_over_1Mb=int((span > 1e6).sum()), blocks_with_5_loci=sum(x[1] >= 5 for x in B), blocks_carried_by_one_family=sum(len(set(unit[half(x[0])])) == 1 for x in B), pairs_tested=len(i), usable_calls=len(k), state="COMPUTED"))
        if t == c["block_threshold"]:
            main = B
    one = []
    for x, loci, med in sorted(main, key=lambda b: (ch[b[0][0]], pos[b[0]].min())):
        car = half(x)
        one.append(dict(block=f"B{len(one) + 1}", chrom=ms.chrom[k[x[0]]], start=int(pos[x].min()) - 1, end=int(end[x].max()), calls=len(x), loci=loci, classes=";".join(f"{a}:{n}" for a, n in sorted(pd.Series(klass[k[x]]).value_counts().items())),
                        median_abs_r=med, carriers_of_half=int(car.sum()), families_of_carriers=len({unit[f] for f in np.flatnonzero(car) if not unit[f].startswith("one_")}), variant_ids=";".join(map(str, ms.ids[k[np.sort(x)]][:50])), state="COMPUTED"))
    return pd.DataFrame(rows), pd.DataFrame(one) if one else state("no block at this threshold")


# ------------------------------------------------------------------ a second caller
def best_match(A, B, ins_bp):
    """for each call of A the call of B with the largest reciprocal overlap -> (index or -1, overlap). Insertions: starts at most ins_bp apart; overlap = shorter / longer inserted length"""
    idx, ro = np.full(A.n, -1), np.zeros(A.n)
    la, lb = lengths(A), lengths(B)
    for ch in set(A.chrom) & set(B.chrom):
        a, b = np.flatnonzero(A.chrom == ch), np.flatnonzero(B.chrom == ch)
        b = b[np.argsort(B.pos[b], kind="stable")]
        s = B.pos[b].astype(np.int64)
        if A.klass == "INS":
            lo, hi = np.searchsorted(s, A.pos[a] - ins_bp), np.searchsorted(s, A.pos[a] + ins_bp, "right")
        else:
            e = np.maximum.accumulate(B.end[b].astype(np.int64))
            lo, hi = np.searchsorted(e, A.pos[a], "right"), np.searchsorted(s, A.end[a])
        for x, l, h in zip(a, lo, hi):
            if h <= l:
                continue
            y = b[l:h]
            if A.klass == "INS":
                v = np.minimum(la[x], lb[y]) / np.maximum(la[x], lb[y])
            else:
                v = (np.minimum(A.end[x], B.end[y]) - np.maximum(A.pos[x], B.pos[y])) / np.maximum(np.maximum(A.end[x] - A.pos[x], B.end[y] - B.pos[y]), 1)
            v = np.nan_to_num(v)
            k = int(v.argmax())
            if v[k] > 0:
                idx[x], ro[x] = y[k], v[k]
    return idx, ro


def caller_agreement(sets, others, c):
    """-> (by class and size, carriers per fish over matched calls)"""
    rows, fish = [], []
    limits = c["compare_overlap"]
    for A in sets:
        for B in [o for o in others if o.klass == A.klass]:
            base = dict(marker_set=A.name, compared_with=B.name, marker_class=A.klass)
            idx, ro = best_match(A, B, c["compare_insertion_bp"])
            back = best_match(B, A, c["compare_insertion_bp"])[1]
            n = lengths(A)
            for name, m in [(size_label(a, b), (n >= a) & (n < b)) for a, b in zip(SIZES[:-1], SIZES[1:])] + [("all", np.ones(A.n, bool))]:
                if m.any():
                    rows.append(base | dict(size_bp=name, calls=int(m.sum())) | {f"matched_overlap_{t:g}": int((m & (ro >= t)).sum()) for t in limits} | {f"share_overlap_{t:g}": (ro[m] >= t).mean() for t in limits}
                                | ({f"calls_of_second_file_matched_{t:g}": int((back >= t).sum()) for t in limits} | dict(calls_of_second_file=B.n) if name == "all" else {}))
            both = [s for s in A.samples if s in set(B.samples)]
            k = np.flatnonzero(ro >= limits[0])
            if not both or not len(k):
                fish.append(base | dict(state="NOT_ASSESSED {" + ("no matched call" if both else "no fish in both files") + "}"))
                continue
            a, b = A.subset_samples(both).G[k], B.subset_samples(both).G[idx[k]]
            for x, s in enumerate(both):
                ca, cb = a[:, x] > 0, b[:, x] > 0
                n = int((ca & cb).sum())
                fish.append(base | dict(individual=s, matched_calls=len(k), carried_in_both=n, only_first=int((ca & ~cb).sum()), only_first_and_second_has_no_genotype=int((ca & (b[:, x] < 0)).sum()), only_second=int((cb & ~ca).sum()),
                                        same_copies=(a[ca & cb, x] == b[ca & cb, x]).mean() if n else np.nan, share_of_second_confirmed=n / cb.sum() if cb.any() else np.nan, state="COMPUTED"))
    return pd.DataFrame(rows), pd.DataFrame(fish)


# ------------------------------------------------------------------ genotypes against a cross
def cross_misfit(ms, members, c, min_n):
    """-> (per family, per call that misfits in at least two families, distribution of the number of misfits)"""
    ix = {s: k for k, s in enumerate(ms.samples)}
    mem = {f: np.array([ix[s] for s in v if s in ix], int) for f, v in members.items()}
    used = np.unique(np.concatenate([v for v in mem.values()] or [np.zeros(0, int)])).astype(int)
    fams = [f for f, v in mem.items() if len(v) >= min_n]
    if not fams:
        w = pd.DataFrame([dict(state=f"NOT_ASSESSED {{no family of at least {min_n} fish}}")])
        return w, w, w
    n = (ms.G[:, used] >= 0).sum(1)
    af = np.where(ms.G[:, used] > 0, ms.G[:, used], 0).sum(1) / np.maximum(2 * n, 1)
    ok = (n > 0) & (af > c["link_af_min"]) & (af < 1 - c["link_af_min"])
    T, B, F = (np.zeros((len(fams), ms.n), bool) for _ in range(3))
    seen = {}
    for ch in pd.unique(ms.chrom):
        m = np.flatnonzero(ms.chrom == ch)
        miss = (ms.G[m] < 0).mean(0)
        for x, f in enumerate(fams):
            w = mem[f][miss[mem[f]] <= c["link_max_missing"]]
            if len(w) < 3:
                continue
            k = m[ok[m]]
            s = ms.G[k][:, w]
            for y, t in zip(k, zip(*[(s == g).sum(1) for g in range(3)])):
                if t[1] + t[2] and sum(t) >= 3:
                    if t not in seen:
                        seen[t] = fit_probability(*t, c["link_genotype_error"], c["link_fit_rule"]) < .05
                    T[x, y], B[x, y] = True, seen[t]
    rate = np.where(T.sum(1), B.sum(1) / np.maximum(T.sum(1), 1), 0)
    per = pd.DataFrame(dict(family=fams, individuals=[len(mem[f]) for f in fams], calls_tested=T.sum(1), calls_not_fitting=B.sum(1), share_not_fitting=np.where(T.sum(1), rate, np.nan), state=np.where(T.sum(1) > 0, "COMPUTED", "NOT_ASSESSED {fewer than 3 usable fish}")))
    k = B.sum(0)
    q = np.zeros((4, ms.n))                                       # chance of 0, 1, 2, 3+ misfits if families misfit independently at their own rate
    q[0] = 1
    for x in range(len(fams)):
        p = rate[x] * T[x]
        q = np.stack([q[0] * (1 - p), q[1] * (1 - p) + q[0] * p, q[2] * (1 - p) + q[1] * p, q[3] + q[2] * p])
    t = T.any(0)
    dist = pd.DataFrame([dict(families_not_fitting=("0", "1", "2", "3 or more")[z], calls=int((t & (k == z if z < 3 else k >= 3)).sum()), expected_if_independent=q[z][t].sum()) for z in range(4)])
    bad = np.flatnonzero(k >= 2)
    bad = bad[np.argsort(-k[bad], kind="stable")]
    V = pd.DataFrame(dict(variant_id=ms.ids[bad], chrom=ms.chrom[bad], start=ms.pos[bad], end=ms.end[bad], allele_frequency=af[bad], families_tested=T[:, bad].sum(0), families_not_fitting=k[bad],
                          families=[";".join(fams[x] for x in np.flatnonzero(B[:, y])) for y in bad]))
    return per, V if len(V) else pd.DataFrame([dict(state="no call misfits in two families")]), dist


# ------------------------------------------------------------------ settings of the sharing score
def sharing_settings(ms, members, links, scores, c, linked, min_n):
    """share of deletions carried in both families of a link, per chromosome, against unlinked pairs, under every combination of settings"""
    ix = {s: k for k, s in enumerate(ms.samples)}
    mem = {f: np.array([ix[s] for s in v if s in ix], int) for f, v in members.items()}
    mem = {f: v for f, v in mem.items() if len(v) >= min_n}
    links = [x for x in links if x[0] in mem and x[1] in mem]
    free = [p for p in itertools.combinations(sorted(mem), 2) if frozenset(p) not in linked]
    if not links or len(free) < 5:
        return pd.DataFrame([dict(state="NOT_ASSESSED {" + (f"no link between two families of at least {min_n} fish" if not links else "fewer than 5 pairs of families without a link") + "}")])
    score = {} if scores is None else {frozenset((a, b)): x for a, b, x in zip(scores.unit_a, scores.unit_b, scores.LLR_one) if np.isfinite(x)}
    used = np.unique(np.concatenate(list(mem.values())))
    n = (ms.G[:, used] >= 0).sum(1)
    af = np.where(ms.G[:, used] > 0, ms.G[:, used], 0).sum(1) / np.maximum(2 * n, 1)
    called = {f: (ms.G[:, v] >= 0).any(1) for f, v in mem.items()}
    count = {f: (ms.G[:, v] > 0).sum(1) for f, v in mem.items()}
    chrom, names = pd.factorize(ms.chrom)
    rows = []
    for lo in c["sharing_af_floors"]:
        keep = (n > 0) & (af > lo) & (af < 1 - lo)
        for least in c["sharing_min_carriers"]:
            def share(p):
                a, b, k = count[p[0]] >= least, count[p[1]] >= least, keep & called[p[0]] & called[p[1]]
                with np.errstate(invalid="ignore", divide="ignore"):
                    return np.bincount(chrom[k & a & b], minlength=len(names)) / np.bincount(chrom[k & (a | b)], minlength=len(names))
            S = np.array([share(p) for p in free])
            for how in ("LLR_one", "family size"):
                cells = np.zeros(4, int)
                whole = np.zeros(len(names), int)
                tested = 0
                for a, b, _s in links:
                    if how == "LLR_one":
                        s = score.get(frozenset((a, b)))
                        if s is None:
                            continue
                        d = np.array([abs(score.get(frozenset(p), np.inf) - s) for p in free])
                    else:
                        d = np.array([abs(len(mem[p[0]]) + len(mem[p[1]]) - len(mem[a]) - len(mem[b])) for p in free], float)
                    N = S[np.argsort(d, kind="stable")[:c["link_null_pairs"]]]
                    o = share((a, b))
                    good = np.isfinite(o) & (np.isfinite(N).sum(0) >= 5)
                    N = np.where(good, N, 0)
                    up = good & (o > np.nanmedian(N, 0))
                    cells += [good.sum(), up.sum(), (good & (o > np.nanpercentile(N, 95, axis=0))).sum(), (good & (o > np.nanmax(N, 0))).sum()]
                    whole += up
                    tested += 1
                if tested:
                    rows.append(dict(allele_frequency_floor=lo, min_carriers_per_family=least, null_matched_on=how, links=tested, null_pairs=min(len(free), c["link_null_pairs"]), cells=cells[0], above_null_median=cells[1], above_null_95=cells[2],
                                     above_null_maximum=cells[3], chromosomes_with_all_links_above_median=int((whole == tested).sum()), state="COMPUTED"))
    return pd.DataFrame(rows)


def sibling_concordance(ms, members, c, seed):
    """share of calls with the same genotype, among calls that at least one fish of the pair carries, per family and chromosome, beside random sets of as many fish from other families, one per family"""
    ix = {s: k for k, s in enumerate(ms.samples)}
    mem = {f: np.array([ix[s] for s in v if s in ix], int) for f, v in members.items()}
    mem = {f: v for f, v in mem.items() if len(v)}
    big = [f for f, v in mem.items() if len(v) >= c["concordance_min_family"]]
    rng = np.random.default_rng([seed, 22])
    rows = []
    if not big:
        return pd.DataFrame([dict(state=f"NOT_ASSESSED {{no family of at least {c['concordance_min_family']} fish}}")])
    used = np.unique(np.concatenate(list(mem.values())))
    n = (ms.G[:, used] >= 0).sum(1)
    af = np.where(ms.G[:, used] > 0, ms.G[:, used], 0).sum(1) / np.maximum(2 * n, 1)
    ok = (n > 0) & (af > c["link_af_min"]) & (af < 1 - c["link_af_min"])
    draws, made = {}, 0
    for f in big:
        other = [v for g, v in mem.items() if g != f]
        n = len(mem[f])
        draws[f] = np.array([[rng.choice(other[x]) for x in rng.permutation(len(other))[:n]] for _ in range(c["concordance_draws"])]) if len(other) >= n else None
    for ch in pd.unique(ms.chrom):
        G = ms.G[(ms.chrom == ch) & ok]
        k = (G >= 0).astype(np.float32)
        S = [((G == g).astype(np.float32)).T @ (G == g).astype(np.float32) for g in range(3)]
        both = k.T @ k - S[0]                                     # called in both fish and carried by at least one of them
        same = S[1] + S[2]
        with np.errstate(invalid="ignore", divide="ignore"):
            C = np.where(both >= 5, same / both, np.nan)
        for f in big:
            v = mem[f]
            a, b = np.triu_indices(len(v), 1)
            x = C[v[a], v[b]]
            x = x[np.isfinite(x)]
            row = dict(family=f, chrom=ch, individuals=len(v), pairs=len(x), calls=len(G), mean_concordance=x.mean() if len(x) else np.nan)
            D = draws[f]
            if not len(x):
                rows.append(row | dict(state="NOT_ASSESSED {fewer than 5 calls shared}"))
            elif D is None:
                rows.append(row | dict(state="NOT_ASSESSED {fewer other families than fish in the family: no random set}"))
            else:
                y = C[D[:, a], D[:, b]]
                w = np.isfinite(y)
                y = np.where(w, y, 0).sum(1) / np.maximum(w.sum(1), 1)
                made += 1
                rows.append(row | dict(random_mean=y.mean(), random_5=np.percentile(y, 5), random_95=np.percentile(y, 95), random_max=y.max(), P=(1 + (y >= x.mean()).sum()) / (1 + len(y)), random_sets=len(y), state="COMPUTED"))
    T = pd.DataFrame(rows)
    warn_draws_each(T, [c["concordance_draws"]] * made, "concordance of full sibs against random sets")
    return T


def missing_cutoffs(sets, family_fish, depth=None):
    """fish above each limit of the share of missing genotypes"""
    rows = []
    for ms in sets:
        m = (ms.G < 0).mean(0)
        f = np.isin(ms.samples, list(family_fish))
        for t in (.05, .1, .15, .2, .25, .3, .35, .4, .5):
            rows.append(dict(marker_set=ms.name, marker_class=ms.klass, missing_above=t, individuals_above=int((m > t).sum()), individuals=ms.G.shape[1], in_families_above=int((m[f] > t).sum()), in_families=int(f.sum()), highest_missing_kept=m[m <= t].max() if (m <= t).any() else np.nan))
    return pd.DataFrame(rows)
