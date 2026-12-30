"""Folder roh/: runs of homozygosity given with --roh (ngsF-HMM, PLINK, bcftools ...). BroodLink does not call them.

F_ROH of a fish, tracts of at least the minimum length:
  span      bases inside tracts / length of the chromosomes
  callable  callable bases inside tracts / callable bases of the chromosomes (needs --mask)
Regions of --mask-exclude leave numerator and denominator of both; the length rule is applied to the tract as called.
Intervals: share of each structural-haplotype interval inside ROH, by genotype, beside windows of the same length (1) on the same
chromosome and (2) at the same distance from a chromosome end on the other chromosomes. Windows never overlap an interval.
A fish without a row in the file is NOT_ASSESSED, not 0: the file cannot tell "no tract" from "not analysed"."""
from __future__ import annotations

import math
import os

import numpy as np
import pandas as pd
from scipy import stats

from . import __version__, maturity
from .io import InputError, detail, warn_draws, warn_draws_each, write_tsv
from .mask import Mask, _merge, read_bed

FOLDER = "roh"
NAMES = {"fish": ("fish", "individual", "sample", "id", "iid"), "chrom": ("chrom", "chr", "chromosome"), "start": ("start", "pos1", "from_bp"), "end": ("end", "pos2", "to_bp")}


def read_roh(path, one_based=False):
    """TSV with a header (fish, chrom, start, end), or without one: BED (chrom, start, end, fish) or fish, chrom, start, end -> 0-based half-open"""
    if not os.path.exists(path):
        raise InputError(f"--roh: file not found: {path}")
    d = pd.read_csv(path, sep="\t", header=None, comment="#", dtype=str)
    head = {str(x).strip().lower(): i for i, x in enumerate(d.iloc[0])} if len(d) else {}
    col = {k: next((head[n] for n in v if n in head), None) for k, v in NAMES.items()}
    if all(v is not None for v in col.values()):
        d = d.iloc[1:]
    elif len(d) and d.shape[1] >= 4:
        num = [bool(pd.to_numeric(d[i].head(50), errors="coerce").notna().all()) for i in range(4)]
        if num[1] and num[2] and num[3]:
            raise InputError("--roh: without a header, numeric fish IDs or chromosome names cannot be told from coordinates: add the header fish, chrom, start, end")
        col = dict(chrom=0, start=1, end=2, fish=3) if num[1] and num[2] else dict(fish=0, chrom=1, start=2, end=3) if num[2] and num[3] else None
    else:
        col = None
    if col is None:
        raise InputError("--roh: columns fish, chrom, start, end are needed (header), or a BED with the fish ID in column 4")
    T = pd.DataFrame({k: d[col[k]].to_numpy() for k in NAMES})
    for k in ("start", "end"):
        T[k] = pd.to_numeric(T[k], errors="coerce")
    if T.isna().any().any():
        raise InputError(f"--roh: {int(T.isna().any(axis=1).sum())} rows without a fish, chromosome or coordinate")
    T["start"], T["end"] = T.start.astype(np.int64) - int(one_based), T.end.astype(np.int64)
    if (T.end <= T.start).any() or (T.start < 0).any():
        raise InputError("--roh: a tract with end <= start or a negative start" + (" (--roh-one-based is set)" if one_based else ""))
    return T


def join_overlaps(T):
    """tracts of one fish that share bases become one (they would count twice); touching tracts stay apart -> (table, rows joined)"""
    T = T.sort_values(["fish", "chrom", "start", "end"], kind="stable").reset_index(drop=True)
    key = (T.fish + "\t" + T.chrom).to_numpy()
    new = np.r_[True, key[1:] != key[:-1]] if len(T) else np.zeros(0, bool)
    top = T.groupby(["fish", "chrom"], sort=False).end.cummax().to_numpy()
    if len(T):
        new[1:] |= T.start.to_numpy()[1:] >= top[:-1]
    g = np.cumsum(new)
    return T.groupby(g).agg(fish=("fish", "first"), chrom=("chrom", "first"), start=("start", "min"), end=("end", "max")).reset_index(drop=True), int((~new).sum())


def bases(M, chrom, start, end):
    return M.covered(np.asarray(chrom), np.asarray(start) + 1, np.asarray(end))


def prepare(T, sizes, callable_mask=None, excluded=None):
    """tract table with span (excluded regions removed) and callable bases; denominators per chromosome"""
    T = T.assign(length=T.end - T.start)
    X = Mask({c: v for c, v in (excluded or {}).items() if c in sizes})
    gone = bases(X, T.chrom, T.start, T.end) if X.keep else np.zeros(len(T), np.int64)
    T["span"] = T.length - gone
    D = pd.DataFrame({"chrom": list(sizes), "length_bp": list(sizes.values())})
    D["excluded_bp"] = bases(X, D.chrom, np.zeros(len(D), int), D.length_bp) if X.keep else 0
    D["denominator_span_bp"] = D.length_bp - D.excluded_bp
    if callable_mask is not None:
        T["callable"] = bases(callable_mask, T.chrom, T.start, T.end)
        D["denominator_callable_bp"] = bases(callable_mask, D.chrom, np.zeros(len(D), int), D.length_bp)
    return T, D


def classes(breaks):
    b = [int(x) for x in breaks] + [None]
    say = lambda x: f"{x / 1e6:g}Mb"
    return [(lo, hi, f"{say(lo)}_to_{say(hi)}" if hi else f"from_{say(lo)}") for lo, hi in zip(b, b[1:])]


def per_fish(T, D, fish, breaks):
    """-> (fish table, long table fish x chromosome). Fish without a row in the file: NOT_ASSESSED"""
    have = set(T.fish)
    est = [("span", "span", "denominator_span_bp")] + ([("callable", "callable", "denominator_callable_bp")] if "callable" in T else [])
    keep = T[(T.length >= breaks[0]) & (T.span > 0)]
    W = pd.DataFrame({"individual": fish})
    ix = pd.Index(fish)

    def total(t, col):
        return t.groupby("fish")[col].sum().reindex(ix).fillna(0).to_numpy(float)
    W["tracts"] = keep.groupby("fish").size().reindex(ix).fillna(0).to_numpy(float)
    W["roh_bp"] = total(keep, "span")
    W["longest_tract_bp"] = keep.groupby("fish").span.max().reindex(ix).fillna(0).to_numpy(float)
    for name, col, den in est:
        W[f"F_ROH_{name}"] = total(keep, col) / D[den].sum() if D[den].sum() else np.nan
        W[f"F_ROH_{name}_all_tracts"] = total(T, col) / D[den].sum() if D[den].sum() else np.nan
        for lo, hi, lab in classes(breaks):
            W[f"F_ROH_{name}_{lab}"] = total(keep[(keep.length >= lo) & (keep.length < (hi or np.inf))], col) / D[den].sum() if D[den].sum() else np.nan
    no = ~W.individual.isin(have)
    W.loc[no, [c for c in W if c != "individual"]] = np.nan
    W["state"] = np.where(no, "NOT_ASSESSED {fish without a row in the --roh file}", "COMPUTED")
    known = [f for f in fish if f in have]
    C = pd.MultiIndex.from_product([known, D.chrom], names=["individual", "chrom"]).to_frame(index=False)
    d = D.set_index("chrom")
    for name, col, den in est:
        s = keep.groupby(["fish", "chrom"])[col].sum()
        C[f"roh_{name}_bp"] = s.reindex(pd.MultiIndex.from_frame(C[["individual", "chrom"]])).fillna(0).to_numpy(float)
        v = C.chrom.map(d[den]).to_numpy(float)
        C[f"F_ROH_{name}"] = np.where(v > 0, C[f"roh_{name}_bp"] / np.where(v > 0, v, 1), np.nan)
    return W, C


def per_chromosome(C, D):
    R = D.copy()
    for k in ("span", "callable"):
        if f"F_ROH_{k}" in C:
            g = C.groupby("chrom")[f"F_ROH_{k}"]
            R[f"median_F_ROH_{k}"], R[f"mean_F_ROH_{k}"] = R.chrom.map(g.median()), R.chrom.map(g.mean())
    return R


def icc1(groups):
    v = np.concatenate(groups)
    k, n = len(groups), len(v)
    msb = sum(len(x) * (x.mean() - v.mean()) ** 2 for x in groups) / (k - 1)
    msw = sum(((x - x.mean()) ** 2).sum() for x in groups) / (n - k)
    n0 = (n - sum(len(x) ** 2 for x in groups) / n) / (k - 1)
    return (msb - msw) / (msb + (n0 - 1) * msw) if msb + (n0 - 1) * msw > 0 else np.nan


def summary(W, T, breaks, family, unrelated, depth, n_perm, rng):
    """cohort statistics of every estimator: spread, length classes, families, unrelated subset, association with depth"""
    rows, warned = [], []
    ok = (W.state == "COMPUTED").to_numpy()
    w, fam = W[ok], np.asarray(family, object)[ok]
    un = w.individual.isin(set(unrelated)).to_numpy()
    for e in ("span", "callable"):
        if f"F_ROH_{e}" not in w or not len(w):
            continue
        f = w[f"F_ROH_{e}"].to_numpy(float)

        def add(q, v, n=len(f), note=""):
            rows.append(dict(estimator=e, quantity=q, value=v, n=n, state=f"NOT_ASSESSED {{{note}}}" if note else "COMPUTED"))
        for q, v in (("median", np.median(f)), ("mean", f.mean()), ("SD", f.std(ddof=1) if len(f) > 1 else np.nan), ("quartile 1", np.percentile(f, 25)), ("quartile 3", np.percentile(f, 75)), ("minimum", f.min()), ("maximum", f.max()),
                     ("median, all tracts", w[f"F_ROH_{e}_all_tracts"].median()), ("tracts per fish, mean", w.tracts.mean()), ("longest tract, bp", w.longest_tract_bp.max())):
            add(q, v)
        for *_, lab in classes(breaks):
            c = w[f"F_ROH_{e}_{lab}"]
            add(f"median F_ROH, class {lab}", c.median())
            add(f"share of ROH bases, class {lab}", c.sum() / f.sum() if f.sum() else np.nan)
        top = w[f"F_ROH_{e}_{classes(breaks)[-1][2]}"].to_numpy(float) / np.where(f > 0, f, np.nan)
        for q, x in (("rank correlation with the share of the longest class", top), ("rank correlation with sequencing depth", depth[ok] if depth is not None else None)):
            m = np.isfinite(x) if x is not None else np.zeros(len(f), bool)
            if m.sum() < 10 or np.ptp(x[m]) == 0 or np.ptp(f[m]) == 0:
                add(q, np.nan, int(m.sum()), "depth not declared" if x is None else "fewer than 10 fish, or one value in all")
                continue
            r = stats.spearmanr(x[m], f[m])
            add(q, r[0], int(m.sum())); add(q + ", P", r[1], int(m.sum()))
        g = [f[fam == x] for x in sorted(set(fam) - {""})]
        g = [x for x in g if len(x)]
        if len(g) > 1 and any(len(x) > 1 for x in g) and np.ptp(np.concatenate(g)) > 0:
            h = stats.kruskal(*g)
            n = sum(map(len, g))
            add("families, Kruskal-Wallis H", h[0], n); add("families, Kruskal-Wallis P", h[1], n); add("families, intraclass correlation ICC(1)", icc1(g), n)
        else:
            add("families, Kruskal-Wallis H", np.nan, len(f), "fewer than two families with ROH data")
        if 5 <= un.sum() < len(f):
            o, k = np.median(f[un]), int(un.sum())
            med = np.concatenate([np.median(f[np.argsort(rng.random((min(1000, n_perm - b), len(f))), 1)[:, :k]], 1) for b in range(0, n_perm, 1000)])
            add("median, unrelated subset", o, k)
            add(f"unrelated subset against random subsets of the same size, two-sided P ({n_perm} draws)", min(1, 2 * min((med <= o).sum() + 1, (med >= o).sum() + 1) / (n_perm + 1)), k)
            warn_draws(warned, n_perm, 1, math.comb(len(f), k), tail_count=2, corrected=False, what=f"F_ROH, unrelated subset against random subsets, {e} estimator")
        else:
            add("median, unrelated subset", np.nan, int(un.sum()), "unrelated subset under 5 fish, or every fish")
    Q = pd.DataFrame(rows)
    Q.attrs = {"warnings": warned} if warned else {}
    return Q


# ------------------------------------------------------------------ intervals
class Cover:
    """bases of any window inside the tracts of each fish"""

    def __init__(self, T, fish):
        self.fish, self.m = fish, {c: {} for c in set(T.chrom)}
        for (f, c), g in T.groupby(["fish", "chrom"]):
            s, e = _merge(g.start.to_numpy(np.int64), g.end.to_numpy(np.int64))
            self.m[c][f] = (s, e, np.r_[0, np.cumsum(e - s)])

    def share(self, chrom, start, end):
        """fish x windows of one chromosome"""
        start, end = np.atleast_1d(start), np.atleast_1d(end)
        out = np.zeros((len(self.fish), len(start)))

        def upto(t, x):
            i = np.searchsorted(t[0], x, side="right") - 1
            k = np.clip(i, 0, None)
            return np.where(i >= 0, t[2][k] + np.minimum(x, t[1][k]) - t[0][k], 0)
        for i, f in enumerate(self.fish):
            t = self.m.get(chrom, {}).get(f)
            if t is not None:
                out[i] = (upto(t, end) - upto(t, start)) / (end - start)
        return out


def free_starts(size, length, taken):
    """start positions of windows of this length that overlap no taken interval: (first, last) ranges, inclusive"""
    out, cur = [], 0
    for s, e in sorted(taken) + [(size, size)]:
        if s - length >= cur:
            out.append((cur, s - length))
        cur = max(cur, e)
    return out


def interval_shares(K, names, co, T, sizes, fish, n_windows, rng):
    """K: fish x intervals (0 / 1 / 2, NaN missing). -> (one row per interval, control windows, shares fish x interval)"""
    cov = Cover(T, fish)
    taken = {}
    for x in names:
        if x in co:
            taken.setdefault(co[x][0], []).append(co[x][1:])
    rows, win, S = [], [], np.full((len(fish), len(names)), np.nan)
    kinds = (("class_0", 0), ("heterokaryotype", 1), ("class_2", 2))
    for j, x in enumerate(names):
        c, s, e = co.get(x, (None, 0, 0))
        r = dict(interval=x, chrom=c, start=s, end=e, length_bp=e - s)
        if c not in sizes or e > sizes.get(c, 0):
            rows.append({**r, "state": "NOT_ASSESSED {coordinates not known or outside --genome}"})
            continue
        v = S[:, j] = cov.share(c, s, e)[:, 0]
        sel = {k: K[:, j] == g for k, g in kinds} | {"homokaryotypes": np.isin(K[:, j], (0, 2)), "all": np.ones(len(fish), bool)}
        for k, m in sel.items():
            r.update({f"n_{k}": int(m.sum()), f"median_{k}": np.median(v[m]) if m.any() else np.nan, f"mean_{k}": v[m].mean() if m.any() else np.nan})
        L, d = e - s, min(s, sizes[c] - e)
        R = free_starts(sizes[c], L, taken[c])
        n = np.array([b - a + 1 for a, b in R], float)
        ctl = {"same_chromosome": [], "same_position": []}
        if len(R):
            pick = rng.choice(len(R), n_windows, p=n / n.sum())
            ctl["same_chromosome"] = [(c, int(rng.integers(R[i][0], R[i][1] + 1))) for i in pick]
        for q, z in sizes.items():
            if q != c:
                ctl["same_position"] += [(q, a) for a in dict.fromkeys((d, z - d - L)) if a >= 0 and a + L <= z and not any(p < a + L and u > a for p, u in taken.get(q, []))]
        for k, w in ctl.items():
            r[f"{k}_windows"] = len(w)
            if not w:
                r[f"{k}_state"] = "NOT_ASSESSED {no window of this length without an interval}"
                continue
            H = np.empty((len(fish), len(w)))
            for q in dict.fromkeys(a for a, _ in w):
                at = [i for i, a in enumerate(w) if a[0] == q]
                p = np.array([w[i][1] for i in at])
                H[:, at] = cov.share(q, p, p + L)
            m, own = H.mean(0), H.mean(1)
            r.update({f"{k}_median_of_windows": np.median(m), f"{k}_mean_of_windows": m.mean(), f"{k}_min": m.min(), f"{k}_max": m.max(), f"{k}_share_below_interval": (m < v.mean()).mean(),
                      f"{k}_P_ge": (1 + (m >= v.mean()).sum()) / (1 + len(m)), f"{k}_P_le": (1 + (m <= v.mean()).sum()) / (1 + len(m)), f"{k}_state": "COMPUTED"})
            r.update({f"{k}_mean_same_fish_{g}": own[u].mean() if u.any() else np.nan for g, u in sel.items() if g != "all"})
            win += [dict(interval=x, control=k, chrom=q, start=a, end=a + L, mean_roh_share=y) for (q, a), y in zip(w, m)]
        rows.append({**r, "state": "COMPUTED"})
    I = pd.DataFrame(rows)
    for k, t in (("same_chromosome", "random windows of the same chromosome"), ("same_position", "windows of the other chromosomes")):
        if f"{k}_P_ge" in I:                                       # the windows of the other chromosomes are all there are
            n = I[f"{k}_windows"][I[f"{k}_P_ge"].notna()]
            warn_draws_each(I, n, f"ROH in intervals against {t}", limit=np.inf if k == "same_position" else None)
    return I, pd.DataFrame(win), S


def inside_outside(T, D, co, names, fish, unrelated):
    """F_ROH inside the union of the intervals and in the rest of the genome, per fish; Wilcoxon signed-rank test"""
    u = {}
    for x in names:
        if x in co and co[x][0] in set(D.chrom):
            u.setdefault(co[x][0], []).append(co[x][1:])
    M = Mask({c: _merge(*np.array(v, np.int64).T) for c, v in u.items()})
    inn, G = M.span() or 0, int(D.length_bp.sum())
    a = pd.Series(bases(M, T.chrom, T.start, T.end), T.index).groupby(T.fish).sum().reindex(fish).fillna(0).to_numpy(float) if inn else np.zeros(len(fish))
    b = T.groupby("fish").length.sum().reindex(fish).fillna(0).to_numpy(float)
    P = pd.DataFrame(dict(individual=fish, roh_bp_inside=a, F_ROH_inside=a / inn if inn else np.nan, F_ROH_outside=(b - a) / (G - inn) if G > inn else np.nan))
    rows = []
    for lab, m in (("all fish", np.ones(len(fish), bool)), ("unrelated subset", np.isin(fish, list(unrelated)))):
        x, y = P.F_ROH_inside[m], P.F_ROH_outside[m]
        ok = m.sum() >= 6 and inn and (x != y).any()
        w = stats.wilcoxon(x, y) if ok else (np.nan, np.nan)
        rows.append(dict(fish=lab, n=int(m.sum()), interval_bp=inn, median_inside=x.median(), median_outside=y.median(), wilcoxon_W=w[0], P=w[1], state="COMPUTED" if ok else "NOT_ASSESSED {fewer than 6 fish or no interval}"))
    return P, pd.DataFrame(rows)


def write_roh(run):
    c = run.cfg["roh"]
    d = os.path.join(run.out, FOLDER)
    os.makedirs(d, exist_ok=True)
    made, layers = [], []
    path = getattr(run.a, "roh", None)
    lab, why = maturity.PARTS["roh"]

    def put(df, name, desc):
        write_tsv(df, os.path.join(d, name), run.header(desc) + [f"maturity: {lab} {why}"] + notes)
        made.append((name, desc, len(df)))
    run.froh = None
    if path and not run.genome:
        raise InputError("--roh needs --genome (FASTA index): chromosome lengths are the denominator of F_ROH")
    if not path:
        layers = [(x, "NOT_RUN", "{no --roh input}") for x in ("F_ROH", "ROH in intervals")]
    else:
        T0 = read_roh(path, bool(getattr(run.a, "roh_one_based", False)))
        fish = [str(x) for x in run.analysis]
        T = T0[T0.fish.isin(set(fish))]
        if not len(T):
            raise InputError(f"--roh: none of its {T0.fish.nunique()} fish IDs is in the analysis set (first: {', '.join(sorted(set(T0.fish))[:5])})")
        breaks = [int(x) for x in c["class_breaks_bp"]]
        sizes = {k: int(v) for k, v in run.genome.items() if v >= breaks[0]}
        lost = sorted(set(T.chrom) - set(sizes))
        if lost:
            raise InputError(f"--roh: chromosome {lost[0]} is not in --genome, or is shorter than {breaks[0]:,} bp")
        if (T.end > T.chrom.map(sizes)).any():
            raise InputError("--roh: a tract ends after the end of its chromosome (other assembly?)")
        T, joined = join_overlaps(T)
        ex = {}
        for p in getattr(run.a, "mask_exclude", None) or []:
            for k, v in read_bed(p).items():
                ex[k] = _merge(*(np.r_[a, b] for a, b in zip(ex[k], v))) if k in ex else v
        ex = {k: (np.minimum(s, sizes[k]), np.minimum(e, sizes[k])) for k, (s, e) in ex.items() if k in sizes}
        given = bool(getattr(run.a, "mask", None))
        T, D = prepare(T, sizes, run.mask if given else None, ex)
        empty = len(set(sizes) - set(T.chrom))
        notes = [f"parameters: class_breaks_bp = {breaks}, control_windows = {c['control_windows']}, permutations = {c['permutations']}; seed = {run.seed}",
                 f"tracts of {os.path.basename(path)}: {len(T)} in {T.fish.nunique()} fish of the analysis set; {T0.fish[~T0.fish.isin(set(fish))].nunique()} fish of the file not in the set; {joined} rows joined to an overlapping tract; input read as {'1-based inclusive' if getattr(run.a, 'roh_one_based', False) else '0-based half-open'}",
                 f"denominator: {len(sizes)} sequences of at least {breaks[0]:,} bp, {int(D.denominator_span_bp.sum()):,} bp" + (f", callable {int(D.denominator_callable_bp.sum()):,} bp" if given else "; callable estimator NOT_ASSESSED {no --mask}") + (f"; {empty} sequences hold no tract of any fish: check that they were analysed" if empty else "")]
        W, C = per_fish(T, D, fish, breaks)
        U = run.t.get("relatedness", {}).get("unrelated")
        un = set(U.individual.astype(str)) if U is not None else set()
        M = run.t.get("families", {}).get("membership")
        F = run.t.get("families", {}).get("families")
        fams = set(F.family.astype(str)) if F is not None and len(F) else set()
        fo = dict(zip(M.individual.astype(str), M.family.astype(str))) if M is not None else {}
        family = [fo.get(f, "") if fo.get(f, "") in fams else "" for f in fish]
        W.insert(1, "family", family)
        dep = pd.Series(run.depth.depth_mask.to_numpy(float), run.depth.id.astype(str)).groupby(level=0).first().reindex(fish).to_numpy(float) if run.depth is not None and len(run.depth) else None
        run.froh = dict(zip(W.individual, W.F_ROH_span))
        put(W, "froh_per_fish.tsv", "F_ROH per fish: span and callable estimators, by tract length, and with every tract of the file.")
        put(C, "froh_per_fish_chromosome.tsv", "F_ROH per fish and chromosome, tracts of at least the minimum length.")
        put(per_chromosome(C, D), "froh_per_chromosome.tsv", "Per chromosome: length, excluded and callable bases, median and mean F_ROH of the fish.")
        put(summary(W, T, breaks, family, un, dep, int(c["permutations"]), np.random.default_rng([run.seed, 51])), "froh_summary.tsv", "Cohort statistics of F_ROH for each estimator. Fish of one family are not independent.")
        layers.append(("F_ROH", "RUN", "" if given else "callable estimator NOT_ASSESSED {no --mask}"))
        G = run.t.get("haplotypes", {}).get("genotypes")
        names = [x for x in G.columns if x != "individual"] if G is not None else []
        co = run.interval_coords() if names else {}
        if not any(x in co for x in names):
            layers.append(("ROH in intervals", "NOT_RUN", "{no structural-haplotype interval with coordinates}"))
        else:
            use = [f for f in fish if f in set(T.fish)]
            K = G.set_index(G.individual.astype(str))[names].reindex(use).apply(pd.to_numeric, errors="coerce").to_numpy(float)
            K[K < 0] = np.nan
            t = T[T.length >= breaks[0]]
            I, V, S = interval_shares(K, names, co, t, sizes, use, int(c["control_windows"]), np.random.default_rng([run.seed, 52]))
            put(I, "roh_intervals.tsv", "Share of each interval inside ROH, by genotype, beside windows of the same length on the same chromosome (random, may overlap each other) and at the same distance from a chromosome end on the other chromosomes. P against the window means, all fish.")
            put(V, "roh_interval_control_windows.tsv", "Every control window (0-based half-open) with the mean share over the fish.")
            put(pd.DataFrame(dict(individual=np.repeat(use, len(names)), interval=np.tile(names, len(use)), genotype=K.ravel(), roh_share=S.ravel())), "roh_fish_interval.tsv", "Share of each interval inside ROH, per fish; genotype empty = missing.")
            P, Q = inside_outside(t, D, co, names, use, un)
            put(P, "froh_inside_outside_intervals.tsv", "Per fish: F_ROH (span) inside the union of the intervals and in the rest of the genome.")
            put(Q, "froh_inside_outside_test.tsv", "Wilcoxon signed-rank test of inside against outside, one value per fish; fish of one family are not independent, see the unrelated subset.")
            layers.append(("ROH in intervals", "RUN", f"{int((I.state == 'COMPUTED').sum())} of {len(names)} intervals"))
    write_tsv(pd.DataFrame(layers, columns=["layer", "state", "note"]), os.path.join(d, "layers.tsv"), run.header("Layers of this folder; a layer that did not run names the missing input."))
    with open(os.path.join(d, "README.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"BroodLink {__version__} - runs of homozygosity\n\n" + ("".join(f"{n}\n  {t}\n  rows: {k}\n\n" for n, t, k in made) or "NOT_RUN {no --roh input}\n"))
    if made:
        detail(f"roh/ ({len(made)} tables)")
    return made
