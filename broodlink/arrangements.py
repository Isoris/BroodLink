"""Folder arrangements/: what the two arrangements of every interval look like (port of the per-arrangement tables of the hatchery manuscript).

diversity          per interval: nucleotide diversity, Watterson theta and Tajima's D inside each homokaryotype class, dXY, dA and FST between them,
                   beside (1) the same fish on the other chromosomes, (2) the flanks, (3) class labels permuted, (4) one fish per family and equal
                   class sizes, (5) classes called on one half of the SNPs and values taken from the other half.
windows            NEG-: the same calling and the same values in windows of equal length outside the intervals. Local PCA splits fish anywhere in a
                   cohort of families; an interval that is not above its windows shows no more than that.
frequency_classes  SNPs fixed, nearly fixed, polymorphic in both, ... between the classes
profile            FST and dXY along the interval and its flanks; edge against interior
subclusters        merge distance swept; combinations of sub-clusters found in heterokaryotypes
sample_columns     karyotype against the columns of --samples (sex, batch, ...): all, unrelated and within-family permutations

The allele frequency of a class is the maximum-likelihood value from genotype likelihoods, or the frequency among the genotypes. A fish without reads is left out of a SNP. A SNP segregates in a
class when a likelihood-ratio test rejects frequency 0 and 1 (genotype likelihoods, 1 %) or, with genotypes, when both alleles are called. Values describe the SNPs read: with a minor-allele-frequency filter upstream, Tajima's D is
shifted upwards and is compared between classes only. Classes 0 and 2 carry no ancestral meaning."""
from __future__ import annotations

import math
import os

import numpy as np
import pandas as pd

from . import __version__, inversions, maturity
from .io import detail, warn_draws, warn_draws_each, write_tsv
from .nomination import bh

FOLDER = "arrangements"
GRID = np.sin(np.arange(33) * np.pi / 64) ** 2                            # allele frequencies tried, even on the arcsine scale


def _levels(e=.0003):
    """log-likelihood of every expected dosage (0-200, 255 = no reads) at every allele frequency of GRID. The likelihoods come back from the expected dosage d:
    (1 - d, d, 0) below 1 and (0, 2 - d, d - 1) above; the opposite homozygote is negligible once a fish has reads. e: the dosage is rounded to 0.01"""
    d = np.arange(256) / 100
    g0, g1, g2 = np.maximum(1 - d, 0) + e, np.where(d < 1, d, np.maximum(2 - d, 0)) + e, np.maximum(d - 1, 0) + e
    T = np.stack([np.log(g0 * (1 - p) ** 2 + g1 * 2 * p * (1 - p) + g2 * p * p) for p in GRID]).astype(np.float32)
    T[:, 201:] = 0
    return T


LEVELS = _levels()
LRT = 6.635                                                              # chi-square, 1 df, P = 0.01
KEYS = ("used", "pi0", "pi2", "seg0", "seg2", "tpi0", "tpi2", "c0", "c2", "dxy", "num", "ratio", "n_ratio")


class Block:
    """dosages of some SNPs, ready for sums over sets of fish"""
    def __init__(self, ms, rows, cols):
        D = ms.D[rows][:, cols] if ms.D is not None else None
        G = ms.G[rows][:, cols]
        self.M = (D != 255 if D is not None else G >= 0).astype(np.float32)
        self.X = np.where(self.M > 0, D / np.float32(100) if D is not None else G, 0).astype(np.float32)
        self.A = np.maximum(G, 0).astype(np.float32)                    # called copies of each allele
        self.R = np.where(G >= 0, 2 - G, 0).astype(np.float32)
        self.pos = ms.pos[rows]
        self.L = None
        if D is not None:
            self.L = [t[D] for t in LEVELS]


def _side(b, L, frac, least):
    n = b.M @ L
    if b.L is None:
        p = b.X @ L / np.maximum(2 * n, 1)
        seg = (b.A @ L > .5) & (b.R @ L > .5)
    else:
        Y = np.stack([x @ L for x in b.L])
        k = Y.argmax(0)[None]
        at = lambda i: np.take_along_axis(Y, i, 0)[0]
        top, lo, hi = at(k), at(np.abs(k - 1)), at(32 - np.abs(31 - k))      # the likelihood is symmetric at 0 and 1
        bend = lo - 2 * top + hi
        step = np.where(bend < 0, .5 * (lo - hi) / np.where(bend < 0, bend, 1), 0)
        p = np.sin((k[0] + np.clip(step, -.5, .5)) * np.pi / 64) ** 2
        seg = 2 * (top - np.maximum(Y[0], Y[-1])) > LRT
    return n, p, seg, n >= np.maximum(least, frac * L.sum(0))


def per_snp(b, L0, L2, frac, least):
    """L0, L2: fish x k (1 = in the class) -> dict of SNP x k arrays"""
    n0, p0, s0, k0 = _side(b, L0, frac, least)
    n2, p2, s2, k2 = _side(b, L2, frac, least)
    ok = k0 & k2
    c0, c2 = 2 * n0, 2 * n2
    h0, h2 = 2 * p0 * (1 - p0) * c0 / np.maximum(c0 - 1, 1), 2 * p2 * (1 - p2) * c2 / np.maximum(c2 - 1, 1)
    dxy = p0 * (1 - p2) + p2 * (1 - p0)
    return dict(ok=ok, p0=p0, p2=p2, pi0=h0, pi2=h2, seg0=s0, seg2=s2, c0=c0, c2=c2, dxy=dxy, num=dxy - (h0 + h2) / 2)        # Hudson FST = num / dxy (Bhatia et al. 2013)


def sums(ms, rows, cols, L0, L2, frac, least, chunk=8000):
    """sums over SNPs, one value per column of L0 / L2"""
    S = {k: np.zeros(L0.shape[1]) for k in KEYS}
    L0, L2 = L0.astype(np.float32), L2.astype(np.float32)
    chunk = chunk if ms.D is None else max(500, chunk // 4)          # one value per frequency tried
    for a in range(0, len(rows), chunk):
        q = per_snp(Block(ms, rows[a:a + chunk], cols), L0, L2, frac, least)
        ok = q["ok"]
        S["used"] += ok.sum(0)
        for k in ("pi0", "pi2", "c0", "c2", "dxy", "num"):
            S[k] += np.where(ok, q[k], 0).sum(0, dtype=float)
        for c in "02":
            g = ok & q["seg" + c]
            S["seg" + c] += g.sum(0)
            S["tpi" + c] += np.where(g, q["pi" + c], 0).sum(0, dtype=float)
        v = ok & (q["dxy"] > 1e-6)
        S["n_ratio"] += v.sum(0)
        S["ratio"] += np.where(v, q["num"] / np.where(v, q["dxy"], 1), 0).sum(0, dtype=float)
    return S


def tajima(S, pi, n):
    """S segregating sites, pi summed over them, n chromosomes"""
    n = int(round(n))
    if n < 4:
        return np.nan, np.nan
    if S < 1:
        return 0., np.nan
    i = np.arange(1, n)
    a1, a2 = (1 / i).sum(), (1 / i ** 2).sum()
    b1, b2 = (n + 1) / (3 * (n - 1)), 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1, c2 = b1 - 1 / a1, b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    v = c1 / a1 * S + c2 / (a1 ** 2 + a2) * S * (S - 1)
    return S / a1, (pi - S / a1) / np.sqrt(v)


def values(S, k):
    """one column of sums() -> values per SNP"""
    u = S["used"][k]
    if not u:
        return dict.fromkeys(("snps", "pi_0", "pi_2", "theta_w_0", "theta_w_2", "tajima_d_0", "tajima_d_2", "segregating_0", "segregating_2", "dxy", "da", "fst", "fst_mean_of_snps"), np.nan) | {"snps": 0}
    w0, d0 = tajima(S["seg0"][k], S["tpi0"][k], S["c0"][k] / u)
    w2, d2 = tajima(S["seg2"][k], S["tpi2"][k], S["c2"][k] / u)
    return dict(snps=int(u), pi_0=S["pi0"][k] / u, pi_2=S["pi2"][k] / u, theta_w_0=w0 / u, theta_w_2=w2 / u, tajima_d_0=d0, tajima_d_2=d2, segregating_0=S["seg0"][k] / u, segregating_2=S["seg2"][k] / u,
                dxy=S["dxy"][k] / u, da=S["num"][k] / u, fst=S["num"][k] / S["dxy"][k] if S["dxy"][k] > 0 else np.nan, fst_mean_of_snps=S["ratio"][k] / max(S["n_ratio"][k], 1))


def spread_fst(num, den, pos, block):
    """jackknife over blocks of the interval: how even FST is along it. No standard error: the blocks of an arrangement do not recombine and are not independent"""
    b = np.unique(pos // block, return_inverse=True)[1]
    a, d = np.bincount(b, num), np.bincount(b, den)
    m = len(a)
    if m < 5:
        return np.nan, m
    t = (a.sum() - a) / (d.sum() - d)
    return float(np.sqrt((m - 1) / m * ((t - t.mean()) ** 2).sum())), m


def balanced_draws(g, family, k, rng):
    """fish x k: one fish per family in each class (a fish without family counts as its own), then equal numbers in both"""
    unit = np.where(family == "", np.char.add("one_", np.arange(len(g)).astype(str)), family.astype(str))
    L = np.zeros((2, len(g), k), np.float32)
    pools = [[np.flatnonzero((g == c) & (unit == u)) for u in sorted(set(unit[g == c]))] for c in (0, 2)]
    n = min(map(len, pools))
    for j in range(k):
        for c in (0, 1):
            L[c, [rng.choice(pools[c][x]) for x in rng.permutation(len(pools[c]))[:n]], j] = 1
    return L[0], L[1], n


def one_hot(g):
    return (g == 0).astype(np.float32)[:, None], (g == 2).astype(np.float32)[:, None]


def call(ms, rows, cols, cfg):
    """karyotype classes of these SNPs, all fish: 0 = the more diverse homokaryotype is not implied, only 0 / 1 / 2 along PC1"""
    r = inversions.local_pca(ms.subset_markers(rows).dosage()[:, cols], np.arange(len(cols)))
    return None if r is None else inversions.assign(r[0], np.arange(len(cols)), cfg)[1]


def split_half(ms, rows, cols, cfg, c, rng, least):
    """classes called on one half of the SNPs, values on the other -> dict"""
    rows = rows[:: max(1, len(rows) // c["max_snps_calling"])]
    half = {"alternate_blocks": (np.arange(len(rows)) // c["split_block_snps"]) % 2 == 0, "interval_halves": np.arange(len(rows)) < len(rows) / 2}
    out = {}
    for name, m in half.items():
        fst, ratio, nul = [], [], []
        for use, test in ((rows[m], rows[~m]), (rows[~m], rows[m])):
            if min(len(use), len(test)) < cfg["inversions"]["min_snps"]:
                continue
            g = call(ms, use, cols, cfg)
            if g is None or min((g == 0).sum(), (g == 2).sum()) < least:
                continue
            h = np.flatnonzero(g != 1)
            p = np.repeat(g[:, None], 6, 1)
            for k in range(1, 6):
                p[h, k] = rng.permutation(g[h])
            S = sums(ms, test, cols, p == 0, p == 2, c["min_share_called"], least)
            v = values(S, 0)
            fst.append(v["fst"]); ratio.append(low_over_high(v["pi_0"], v["pi_2"])); nul.append(np.mean([values(S, k)["fst"] for k in range(1, 6)]))
        out |= {f"fst_split_{name}": np.mean(fst) if fst else np.nan, f"fst_split_{name}_permuted": np.mean(nul) if nul else np.nan, f"pi_low_over_high_split_{name}": np.mean(ratio) if ratio else np.nan}
    return out


def free_windows(size, taken, length):
    """starts between which a window of this length overlaps no taken interval (sorted or not)"""
    out, at = [], 0
    for s, e in sorted(taken) + [(size, size)]:
        if s - at >= length:
            out.append((at, s - length))
        at = max(at, e)
    return out


def low_over_high(a, b):
    return min(a, b) / max(a, b) if max(a, b) > 0 else np.nan


def certain_share(ms, rows, cols):
    """share of the genotypes with reads whose expected dosage is within 0.02 of 0, 1 or 2 (about 0.3 at 4x, 0.5 at 6x, 0.8 at 10x); 1 for called genotypes"""
    if ms.D is None:
        return 1.0
    d = ms.D[rows][:, cols]
    m = d != 255
    return float((np.minimum(d % 100, 100 - d % 100)[m] <= 2).mean()) if m.any() else np.nan


def control_windows(ms, co, taken, sizes, cols, cfg, c, rng, least):
    """windows of the length of each interval, away from every interval: same calling, same values"""
    rows = []
    for name, (ch, s, e) in co.items():
        L = e - s
        places = [(q, a, b) for q, n in sizes.items() for a, b in free_windows(n, [(max(0, x - c["window_distance_bp"]), y + c["window_distance_bp"]) for z, x, y in taken if z == q], L)]
        w = np.array([b - a + 1 for _q, a, b in places], float)
        for _ in range(c["windows_per_interval"] if len(w) else 0):
            q, a, b = places[rng.choice(len(w), p=w / w.sum())]
            t = int(rng.integers(a, b + 1))
            r = np.flatnonzero((ms.chrom == q) & (ms.pos > t) & (ms.pos <= t + L))
            r = r[:: max(1, len(r) // c["max_snps_calling"])]
            row = dict(matched_to=name, chrom=q, start=t, end=t + L, snps_read=len(r))
            g = call(ms, r, cols, cfg) if len(r) >= cfg["inversions"]["min_snps"] else None
            if g is None or min((g == 0).sum(), (g == 2).sum()) < least:
                rows.append(row | dict(state="NOT_ASSESSED {too few SNPs or fish per class}"))
                continue
            v = values(sums(ms, r, cols, *one_hot(g), c["min_share_called"], least), 0)
            rows.append(row | dict(individuals_0=int((g == 0).sum()), individuals_1=int((g == 1).sum()), individuals_2=int((g == 2).sum()), fst=v["fst"], dxy=v["dxy"], pi_low_over_high=low_over_high(v["pi_0"], v["pi_2"]), state="COMPUTED"))
    return pd.DataFrame(rows, columns=["matched_to", "chrom", "start", "end", "snps_read", "state", "individuals_0", "individuals_1", "individuals_2", "fst", "dxy", "pi_low_over_high"])


def frequency_classes(q, name):
    """q: per_snp of the observed classes, one column"""
    ok = q["ok"][:, 0]
    a, b = q["p0"][ok, 0], q["p2"][ok, 0]
    lo, hi, d = np.minimum(a, b), np.maximum(a, b), np.abs(a - b)
    pa, pb = (a > .05) & (a < .95), (b > .05) & (b < .95)
    first = np.select([(hi >= .95) & (lo <= .05), (hi >= .8) & (lo <= .2), pa & pb, pa, pb], np.arange(5), 5)
    lab = ["fixed_0.95_0.05", "nearly_fixed_0.80_0.20", "polymorphic_in_both", "polymorphic_in_class_0_only", "polymorphic_in_class_2_only", "same_allele_in_both"]
    n = max(len(a), 1)
    return [dict(interval=name, snps=len(a)) | {f"n_{x}": int((first == k).sum()) for k, x in enumerate(lab)} | {f"share_{x}": (first == k).sum() / n for k, x in enumerate(lab)}
            | {f"n_difference_{t}": int((d >= t - 1e-6).sum()) for t in (.5, .8, .9, .95)}]


def profile(ms, name, co, chrom_rows, cols, L, frac, least, bins, flank, flank_bins, size):
    ch, s, e = co
    edges = np.concatenate([s - flank + np.arange(flank_bins) * flank / flank_bins, np.linspace(s, e, bins + 1), e + np.arange(1, flank_bins + 1) * flank / flank_bins])
    r = chrom_rows[(ms.pos[chrom_rows] > edges[0]) & (ms.pos[chrom_rows] <= edges[-1])]
    q = per_snp(Block(ms, r, cols), *L, frac, least)
    b = np.searchsorted(edges, ms.pos[r], side="left") - 1
    ok = q["ok"][:, 0]
    add = lambda v: np.bincount(b[ok], v[ok, 0], len(edges) - 1)
    n, num, dxy, p0, p2 = add(np.ones_like(q["num"])), add(q["num"]), add(q["dxy"]), add(q["pi0"]), add(q["pi2"])
    with np.errstate(invalid="ignore", divide="ignore"):
        T = pd.DataFrame(dict(interval=name, chrom=ch, start=edges[:-1].round().astype(int), end=edges[1:].round().astype(int), place=["left flank"] * flank_bins + ["inside"] * bins + ["right flank"] * flank_bins,
                              snps=n.astype(int), fst=num / dxy, dxy=dxy / n, pi_0=p0 / n, pi_2=p2 / n))
    T = T[(T.end > 0) & (T.start < size)]
    T["start"], T["end"] = T.start.clip(lower=0), T.end.clip(upper=size)
    x = (ms.pos[r] - s) / (e - s)
    part = {"edge": ok & (((x > 0) & (x <= .1)) | ((x > .9) & (x <= 1))), "interior": ok & (x > .25) & (x <= .75)}
    E = {}
    for k, m in part.items():
        E |= {f"snps_{k}": int(m.sum()), f"dxy_{k}": q["dxy"][m, 0].mean() if m.any() else np.nan, f"fst_{k}": q["num"][m, 0].sum() / q["dxy"][m, 0].sum() if m.any() and q["dxy"][m, 0].sum() > 0 else np.nan}
    return T, dict(interval=name, **E, dxy_edge_over_interior=E["dxy_edge"] / E["dxy_interior"] if E["dxy_interior"] else np.nan)


def diversity(ms, K, fish, family, co, sizes, mask, cfg, seed, whole, others=()):
    """K: {interval: genotype per fish (0 1 2, -1)}; co: {interval: (chrom, start, end)}, 0-based half-open; others: more regions kept out of windows and background -> tables"""
    c = cfg["arrangements"]
    least, frac = c["min_fish"], c["min_share_called"]
    ix = {s: k for k, s in enumerate(ms.samples)}
    have = np.array([k for k, f in enumerate(fish) if f in ix], int)
    cols = np.array([ix[fish[k]] for k in have], int)
    fam = np.asarray(family, object)[have]
    G = {n: np.asarray(g)[have] for n, g in K.items() if n in co}
    by = {ch: np.flatnonzero(ms.chrom == ch) for ch in pd.unique(ms.chrom)}
    good = {n: g for n, g in G.items() if min((g == 0).sum(), (g == 2).sum()) >= least}
    rng = np.random.default_rng([seed, 11])
    outside = np.ones(ms.n, bool)
    taken = list(dict.fromkeys([*co.values(), *others]))
    for ch, s, e in taken:
        outside &= ~((ms.chrom == ch) & (ms.pos > s) & (ms.pos <= e))
    back = np.flatnonzero(outside)
    if len(back) > c["background_snps"]:
        back = np.sort(rng.choice(back, c["background_snps"], replace=False))
    names = list(good)
    if names:
        L0, L2 = (np.stack([(good[n] == k) for n in names], 1) for k in (0, 2))
        per = {ch: sums(ms, back[ms.chrom[back] == ch], cols, L0, L2, frac, least) for ch in by}
        total = {k: sum(p[k] for p in per.values()) for k in KEYS}
    rows, freq, prof, edge = [], [], [], []
    for n, g in G.items():
        ch, s, e = co[n]
        base = dict(interval=n, chrom=ch, start=s, end=e, individuals_0=int((g == 0).sum()), individuals_1=int((g == 1).sum()), individuals_2=int((g == 2).sum()))
        r = by.get(ch, np.zeros(0, int))
        inside = r[(ms.pos[r] > s) & (ms.pos[r] <= e)]
        if n not in good or len(inside) < c["min_snps"]:
            rows.append(base | dict(state=f"NOT_ASSESSED {{fewer than {least} fish in a class}}" if n not in good else f"NOT_ASSESSED {{fewer than {c['min_snps']} SNPs}}"))
            continue
        L = one_hot(g)
        usable = int(sums(ms, inside, cols, *L, frac, least)["used"][0])
        if usable < c["min_snps"]:
            rows.append(base | dict(snps=usable, state=f"NOT_ASSESSED {{{usable} of {len(inside)} SNPs have reads in enough fish}}"))
            continue
        certain = certain_share(ms, inside, cols)
        hom = np.flatnonzero((g == 0) | (g == 2))
        P = np.repeat(g[:, None], c["permutations"], 1)
        for k in range(P.shape[1]):
            P[hom, k] = rng.permutation(g[hom])
        B0, B2, nb = balanced_draws(g, fam, c["balanced_draws"], rng)
        S = sums(ms, inside, cols, np.hstack([L[0], P == 0]), np.hstack([L[1], P == 2]), frac, least)
        v = values(S, 0)
        nul = np.array([values(S, k)["fst"] for k in range(1, 1 + P.shape[1])])
        T = sums(ms, inside, cols, B0, B2, frac, 2) if nb >= 3 else None
        w = pd.DataFrame([values(T, k) for k in range(B0.shape[1])]) if T else None
        k = names.index(n)
        o = values({x: total[x] - per[ch][x] for x in KEYS}, k) if len(per) > 1 else values({x: np.zeros(len(names)) for x in KEYS}, k)
        fl = r[(((ms.pos[r] > s - c["flank_bp"]) & (ms.pos[r] <= s)) | ((ms.pos[r] > e) & (ms.pos[r] <= e + c["flank_bp"]))) & outside[r]]
        f = values(sums(ms, fl, cols, *L, frac, least), 0) if len(fl) else {"fst": np.nan, "dxy": np.nan, "snps": 0}
        se = [per_snp(Block(ms, inside[a:a + 20000], cols), *L, frac, least) for a in range(0, len(inside), 20000)]
        q = {x: np.concatenate([y[x] for y in se]) for x in se[0]}
        m = q["ok"][:, 0]
        jk, nblock = spread_fst(q["num"][m, 0], q["dxy"][m, 0], ms.pos[inside][m], c["jackknife_block_bp"])
        bases = int(mask.covered(np.array([ch]), np.array([s + 1]), np.array([e]))[0]) if mask is not None else e - s
        row = base | v | dict(fst_spread_along_interval=jk, spread_blocks=nblock, less_diverse_class="0" if v["pi_0"] < v["pi_2"] else "2" if v["pi_2"] < v["pi_0"] else "", pi_low_over_high=low_over_high(v["pi_0"], v["pi_2"]), snps_in_interval=len(inside), share_certain_genotypes=certain)
        row |= dict(fst_permuted_median=np.nanmedian(nul), fst_permuted_max=np.nanmax(nul), permutations=len(nul)) if len(nul) else {}
        row |= dict(balanced_fish_per_class=nb, **({f"balanced_{x}": w[x].median() for x in ("pi_0", "pi_2", "tajima_d_0", "tajima_d_2", "fst", "dxy", "da")} if w is not None else {}))
        row |= {"flank_snps": f["snps"], "flank_fst": f["fst"], "flank_dxy": f["dxy"]}
        row |= {"background_snps": o["snps"], "background_fst": o["fst"], "pi_0_over_background": v["pi_0"] / o["pi_0"] if o["snps"] else np.nan, "pi_2_over_background": v["pi_2"] / o["pi_2"] if o["snps"] else np.nan, "dxy_over_background": v["dxy"] / o["dxy"] if o["snps"] else np.nan}
        row |= split_half(ms, inside, cols, cfg, c, rng, least)
        row |= {"bases": bases, "bases_are": "callable (--mask)" if mask is not None and mask.active else "interval length (no --mask)"}
        full = whole and v["snps"] >= .8 * len(inside)
        row |= {f"{x}_per_base": v[x] * v["snps"] / bases if full and bases else np.nan for x in ("pi_0", "pi_2", "dxy")}
        row["per_base_state"] = "COMPUTED" if full else "NOT_ASSESSED {only part of the SNPs was read}" if not whole else "NOT_ASSESSED {more than a fifth of the SNPs have too few fish with reads}"
        sure = certain >= c["min_certain_genotypes"]
        row["tajima_d_state"] = "COMPUTED" if sure else "NOT_ASSESSED {coverage too low: rare alleles are missed}"
        if not sure:
            row |= {x: np.nan for x in row if "tajima_d_" in x and x != "tajima_d_state" or x.startswith(("theta_w", "segregating"))}
        rows.append(row | dict(state="COMPUTED"))
        freq += frequency_classes(q, n)
        a, b = profile(ms, n, co[n], r, cols, L, frac, least, c["profile_bins"], c["flank_bp"], c["flank_bins"], sizes.get(ch, np.inf))
        prof.append(a); edge.append(b)
    D = pd.DataFrame(rows)
    W = control_windows(ms, {n: co[n] for n in good}, taken, sizes, cols, cfg, c, rng, least)
    if len(W) and "fst" in W and "fst" in D:
        w = W[W.state == "COMPUTED"].fst.to_numpy()
        D["share_of_windows_with_fst_at_least"] = [(1 + (w >= x).sum()) / (1 + len(w)) if len(w) and np.isfinite(x) else np.nan for x in D.fst]
        D["windows_compared"] = len(w)                              # the share cannot be below 1 / (windows + 1)
        n = D.share_of_windows_with_fst_at_least.notna().sum()
        warn_draws_each(D, [len(w)] * n, "share_of_windows_with_fst_at_least, read as a P")
    return D, W, pd.DataFrame(freq), pd.concat(prof, ignore_index=True) if prof else pd.DataFrame(), pd.DataFrame(edge)


def merged(X, lab, sd):
    return inversions.merge_close(X, lab, sd)


def subcluster_tables(I, S, dels, cfg, seed):
    """-> (sub-clusters per merge distance, combinations in heterokaryotypes, fish x combination)"""
    sc, c = cfg["inversions"]["subclusters"], cfg["arrangements"]
    sweep, comb, who = [], [], []
    six = {s: k for k, s in enumerate(dels.samples)} if dels is not None else {}
    for r in S.itertuples():
        a = I[I.interval == r.interval]
        if not len(a):
            continue
        a = a[a.markers == a.markers.iloc[-1]]
        lab = {}
        for g in (0, 2):
            q = a[a.genotype == g]
            X = q[["pc1", "pc2"]].to_numpy(float)
            raw = inversions.mixture_labels(X, sc)
            lab[g] = (q.individual.astype(str).to_numpy(), merged(X, raw, sc["merge_sd"]))
            big = len(q) >= sc["min_class"]                           # a smaller class is not searched
            sweep.append(dict(interval=r.interval, genotype=g, individuals=len(q), before_merging=len(set(raw)) if big else np.nan, **{f"merge_{x:g}_sd": len(set(merged(X, raw, x))) if big else np.nan for x in c["merge_sd_sweep"]}, state="COMPUTED" if big else f"NOT_ASSESSED {{fewer than {sc['min_class']} fish}}"))
        n0, n2 = (len(set(lab[g][1])) for g in (0, 2))
        het = a[a.genotype == 1].individual.astype(str).to_numpy()
        row = dict(interval=r.interval, subclusters_0=n0, subclusters_2=n2, possible=n0 * n2, heterokaryotypes=len(het))
        m = (dels.chrom == r.chrom) & (dels.pos > r.start) & (dels.pos <= r.end) if dels is not None else np.zeros(0, bool)
        het = [s for s in het if s in six]
        if not m.any() or n0 * n2 < 2 or not het:
            comb.append(row | dict(state="NOT_ASSESSED {" + (f"a class has fewer than {sc['min_class']} fish" if n0 * n2 < 2 and min(len(lab[g][1]) for g in (0, 2)) < sc["min_class"] else "one possible combination" if n0 * n2 < 2 else "no deletion inside or no heterokaryotype") + "}"))
            continue
        G = dels.G[m].astype(float)
        G[G < 0] = np.nan

        def mean(g):
            f, l = lab[g]
            M = np.full((len(G), len(set(l))), np.nan)
            for k in range(M.shape[1]):
                x = G[:, [six[s] for s, v in zip(f, l) if v == k and s in six]]
                n = (~np.isnan(x)).sum(1)
                M[:, k] = np.where(n >= 3, np.nansum(x, 1) / np.maximum(n, 1), np.nan)
            return M
        A, B = mean(0), mean(2)
        E = ((A[:, :, None] + B[:, None, :]) / 2).reshape(len(G), -1)      # expected dosage of a fish with one chromosome of each
        k = np.isfinite(E).all(1) & (np.ptp(E, axis=1) >= c["combination_min_contrast"])
        apart = min(((np.abs(E[k][:, a] - E[k][:, b]) >= c["combination_min_contrast"]).sum() for a in range(E.shape[1]) for b in range(a)), default=0)      # every pair of combinations must be told apart
        if apart < c["combination_min_deletions"]:
            comb.append(row | dict(deletions_used=int(k.sum()), deletions_between_closest_pair=int(apart), state="NOT_ASSESSED {too few deletions tell some combinations apart}"))
            continue
        H = G[k][:, [six[s] for s in het]]
        err = np.stack([np.nanmean((H - E[k][:, [j]]) ** 2, 0) if len(H) else np.zeros(len(het)) for j in range(E.shape[1])])
        fine = np.isfinite(err).all(0)
        best, o = err.argmin(0), np.sort(err, 0)
        n = np.bincount(best[fine], minlength=E.shape[1])
        row |= dict(deletions_used=int(k.sum()), deletions_between_closest_pair=int(apart), assigned=int(fine.sum()), realised=int(((n >= 3) & (n >= .1 * fine.sum())).sum()), seen_at_all=int((n > 0).sum()), counts=";".join(f"{j // n2 + 1}x{j % n2 + 1}:{x}" for j, x in enumerate(n)), state="COMPUTED")
        comb.append(row)
        who += [dict(interval=r.interval, individual=s, subcluster_0=int(best[j] // n2 + 1), subcluster_2=int(best[j] % n2 + 1), error_best=o[0, j], error_second=o[1, j]) for j, s in enumerate(het) if fine[j]]
    return pd.DataFrame(sweep), pd.DataFrame(comb), pd.DataFrame(who)


def chi2(tab):
    """tab: ... x rows x columns counts -> statistic"""
    N = tab.sum((-1, -2), keepdims=True)
    E = tab.sum(-1, keepdims=True) * tab.sum(-2, keepdims=True) / np.maximum(N, 1)
    return np.where(E > 0, (tab - E) ** 2 / np.where(E > 0, E, 1), 0).sum((-1, -2))


NO_VALUE = ["", "na", "n/a", "nan", "none", "null", "unknown", "missing", "-", "--", "?", ".", "-9", "-99", "-999", "#n/a"]


def orders(lab):
    """number of different orders of the labels"""
    n = np.unique(lab, return_counts=True)[1]
    return math.factorial(int(n.sum())) // math.prod(math.factorial(int(x)) for x in n)


def sample_columns(K, names, meta, family, unrelated, c, seed):
    """karyotype against every usable column of --samples. K fish x interval, NaN missing; meta aligned to the fish"""
    rows, left, warned = [], [], []
    fam = np.asarray(family, object)
    for col in meta.columns:
        v = meta[col].fillna("").astype(str).str.strip().to_numpy(object)
        v[np.isin(np.char.lower(v.astype(str)), NO_VALUE + (["0", "u"] if str(col).lower() == "sex" else []))] = ""
        n = pd.Series(v[v != ""]).value_counts()
        big = n[n >= c["min_fish_per_level"]].index.tolist()
        if len(big) < 2 or len(big) > c["max_levels"]:
            left.append(dict(column=col, state=f"NOT_TESTED {{{len(big)} levels with at least {c['min_fish_per_level']} fish}}"))
            continue
        lab = np.array([-1 if x == "" else big.index(x) if x in big else len(big) for x in v])
        level = big + (["other"] if (lab == len(big)).any() else [])
        rng = np.random.default_rng([seed, 12, len(rows)])
        here, ways = [], {}
        for k, name in enumerate(names):
            row = dict(column=col, interval=name)
            for kind in ("all", "unrelated", "within_family"):
                use = np.isfinite(K[:, k]) & (lab >= 0) & (unrelated if kind == "unrelated" else True)
                g, l, f = K[use, k].astype(int), lab[use], fam[use]
                if kind == "within_family":                      # labels move only among fish of one family
                    keep = np.array([x != "" and len(set(l[f == x])) > 1 and len(set(g[f == x])) > 1 for x in f], bool) if len(f) else np.zeros(0, bool)
                    g, l, f = g[keep], l[keep], f[keep]
                row[f"individuals_{kind}"] = len(g)
                if len(g) < 10 or len(set(g)) < 2 or len(set(l)) < 2:
                    row |= {f"cramers_v_{kind}": np.nan, f"P_{kind}": np.nan}
                    continue
                w = math.prod(orders(l[f == x]) for x in set(f)) if kind == "within_family" else orders(l)
                ways[kind] = max(ways.get(kind, 0), w)            # the interval with the most arrangements
                one, two = np.eye(3)[g], np.eye(len(level))
                obs = one.T @ two[l]
                R = np.empty((c["column_permutations"], len(l)), int)
                if kind == "within_family":
                    order = np.argsort(np.unique(f, return_inverse=True)[1] + rng.random(R.shape), axis=1)
                    R[:, np.argsort(np.unique(f, return_inverse=True)[1], kind="stable")] = l[order]
                    centre = sum(np.outer(one[f == x].sum(0), two[l[f == x]].sum(0)) / (f == x).sum() for x in set(f))      # expectation inside families
                    stat = lambda t: ((t - centre) ** 2 / np.maximum(centre, .5)).sum((-1, -2))
                else:
                    R[:] = l[np.argsort(rng.random(R.shape), axis=1)]
                    stat = chi2
                nul = stat(np.einsum("ng,pnl->pgl", one, two[R]))
                s = float(stat(obs))
                d = min((obs.sum(1) > 0).sum(), (obs.sum(0) > 0).sum()) - 1
                row |= {f"cramers_v_{kind}": np.sqrt((s if kind == "within_family" else chi2(obs)) / len(g) / d) if d else np.nan, f"P_{kind}": (1 + (nul >= s - 1e-9).sum()) / (1 + len(nul))}
                if kind == "all":
                    row |= {f"frequency_class_2_in_{x}": (obs[1, j] + 2 * obs[2, j]) / (2 * obs[:, j].sum()) if obs[:, j].sum() else np.nan for j, x in enumerate(level)}
            here.append(row)
        for kind in ("all", "unrelated", "within_family"):
            p = np.array([r[f"P_{kind}"] for r in here])
            q = np.full(len(p), np.nan)
            q[np.isfinite(p)] = bh(p[np.isfinite(p)])
            warn_draws(warned, c["column_permutations"], np.isfinite(p).sum(), ways.get(kind), what=f"sample column {col}, {kind.replace('_', ' ')} fish")
            for r, x in zip(here, q):
                r[f"q_{kind}"] = x
        rows += [r | dict(permutations=c["column_permutations"], state="COMPUTED" if any(np.isfinite(r[f"P_{x}"]) for x in ("all", "unrelated", "within_family")) else "NOT_ASSESSED {one karyotype or one level among the fish with both}") for r in here]
    T = pd.DataFrame(rows + left)
    T.attrs = {"warnings": warned} if warned else {}
    return T


def write_arrangements(run):
    c = run.cfg["arrangements"]
    W = run.t.get("haplotypes", {}).get("genotypes")
    d = os.path.join(run.out, FOLDER)
    if not c["run"] or "families" not in run.t:
        return []
    os.makedirs(d, exist_ok=True)
    made, layers = [], []
    keep = run.t.setdefault("arrangements", {})                    # read by the figures

    def put(df, name, desc, part):
        if not len(df.columns):
            df = pd.DataFrame([dict(state="NOT_ASSESSED {no interval qualified}")])
        keep[name] = df
        lab, why = maturity.PARTS[part]
        write_tsv(df, os.path.join(d, name + ".tsv"), run.header(desc) + [f"maturity: {lab} {why}"])
        made.append((name, desc, len(df)))
    if W is None or W.shape[1] < 2:
        layers.append(("all", "NOT_RUN", getattr(run, "no_interval_reason", "") or "no structural-haplotype genotypes (--inversions or --haplotypes)"))
    else:
        M = run.t["families"]["membership"]
        F = run.t["families"]["families"]
        fish = M.individual.astype(str).tolist()
        real = set(F.family.astype(str)) if len(F) else set()
        family = np.array([f if f in real else "" for f in M.family.astype(str)], object)
        names = [x for x in W.columns if x != "individual"]
        K = W.set_index(W.individual.astype(str))[names].reindex(fish).apply(pd.to_numeric, errors="coerce").to_numpy(float)
        K[K < 0] = np.nan
        co = {n: x for n, x in run.interval_coords().items() if n in names}
        snps = [m for m in run.sets if m.klass == "SNP" and m.n] or [m for m in run.sets if m.klass == "SNP_INDEL" and m.n]
        S = run.t["haplotypes"].get("summary")
        if snps and co:
            ms = min(snps, key=lambda m: (m.flag != "bisnp", -m.n, str(m.name)))
            whole = not ((ms.flag == "bisnp" or "beagle" in str(ms.source).lower()) and ms.D is not None and run.cfg["genotypes"]["bisnp_step"] > 1) and not any(f[0] == "marker cap" for f in ms.filters)
            sizes = {ch: max(int(run.genome.get(ch, 0)), int(ms.pos[ms.chrom == ch].max())) for ch in pd.unique(ms.chrom)}
            g = {n: np.where(np.isnan(K[:, k]), -1, K[:, k]).astype(int) for k, n in enumerate(names)}
            D, Q, Z, P, E = diversity(ms, g, fish, family, co, sizes, run.mask, run.cfg, run.seed, whole, list(run.interval_coords().values()))
            sel = run.t["haplotypes"].get("selection")
            left = {str(a): b for a, u, b in zip(sel.interval, sel.used_in_tests, sel.why) if u == "no" and b != "no karyotypes"} if sel is not None and len(sel) else {}
            lost = [x for x in run.intervals.itertuples() if str(x.interval) not in co] if getattr(run, "intervals", None) is not None else []
            if lost:
                D = pd.concat([D, pd.DataFrame([dict(interval=str(x.interval), chrom=x.chrom, start=x.start, end=x.end, state="NOT_ASSESSED {no karyotypes: see 06_structural_haplotypes}" if str(x.interval) not in left else "NOT_ASSESSED {left out by inversions.use_tier: %s}" % left[str(x.interval)]) for x in lost])], ignore_index=True)
            put(D, "diversity", f"Per interval: diversity inside the two homokaryotype classes and divergence between them, per SNP of {ms.name}, beside background, flanks, permuted labels, family-balanced draws and split SNP halves. Permuted labels ignore families: when relatives share a karyotype, read balanced_fst (one fish per family) and the control windows instead. share_certain_genotypes: genotypes the reads leave no doubt about; below the set limit theta_W and Tajima's D are withheld. When the arrangement called INV was named because it is the less variable one, its lower diversity follows from the name and is not a result.", "arrangements.diversity")
            put(Q, "control_windows", "NEG-: windows of the same length outside the intervals; classes called there by the same local PCA. Compare fst of diversity.tsv with these.", "arrangements.diversity")
            put(Z, "frequency_classes", "SNPs per interval by allele frequency in the two classes; n_difference_x: SNPs whose frequencies differ by at least x.", "arrangements.diversity")
            put(P, "profile", "FST, dXY and diversity along every interval and its flanks.", "arrangements.diversity")
            put(E, "edge_interior", "Outer 10 % at each end against the central half.", "arrangements.diversity")
            layers.append(("diversity, windows, frequency classes, profile", "RUN" if (D.state == "COMPUTED").any() else "NOT_ASSESSED", f"{int((D.state == 'COMPUTED').sum())} of {len(D)} intervals"))
        else:
            layers.append(("diversity, windows, frequency classes, profile", "NOT_RUN", "no SNP input" if co else "no interval with coordinates"))
        I = run.t["haplotypes"].get("per_individual")
        if S is not None and len(S) and I is not None and len(I) and "pc1" in I:
            dl = [m for m in run.sets if m.klass == "DEL"]
            A, B, C = subcluster_tables(I, S[(S.tier != "not genotyped") & ((S.used_in_tests == "yes") if "used_in_tests" in S and not inversions.describes_all(getattr(run, "interval_rule", "")) else True)], min(dl, key=lambda m: (-m.n, str(m.name))) if dl else None, run.cfg, run.seed)
            put(A, "subcluster_merge_sweep", "Sub-clusters per homokaryotype class when clusters closer than x within-cluster SD are merged. The number depends on x: report it with x.", "arrangements.subclusters")
            put(B, "subcluster_combinations", "Pairs of a class-0 and a class-2 sub-cluster found in heterokaryotypes (deletion dosages, closest pair); realised: at least 3 fish and 10 %.", "arrangements.subclusters")
            put(C, "subcluster_combination_per_fish", "The closest pair of every heterokaryotype, with the error of the best and second-best pair.", "arrangements.subclusters")
            layers.append(("sub-clusters", "RUN", "" if dl else "combinations NOT_ASSESSED: no deletion input"))
        else:
            layers.append(("sub-clusters", "NOT_RUN", "karyotypes were supplied, not called: no principal components"))
        meta = getattr(run, "samples_meta", None)
        if meta is not None and meta.shape[1] > 1:
            U = run.t["relatedness"].get("unrelated")
            un = np.isin(fish, U.individual.astype(str)) if U is not None else np.zeros(len(fish), bool)
            T = sample_columns(K, names, meta.drop_duplicates("id").set_index("id").reindex(fish), family, un, c, run.seed)
            put(T, "sample_columns", "Karyotype against each column of --samples: Cramer's V, permutation P and Benjamini-Hochberg q over the intervals of a column; all fish, unrelated fish, and labels permuted inside families. P_all and q_all are too small when both follow the family: read the unrelated and within-family columns.", "arrangements.sample_columns")
            layers.append(("sample columns", "RUN", ""))
        else:
            layers.append(("sample columns", "NOT_RUN", "--samples not given or without a second column"))
    write_tsv(pd.DataFrame(layers, columns=["layer", "state", "note"]), os.path.join(d, "layers.tsv"), run.header("Layers of this folder; a layer that did not run names the missing input."))
    with open(os.path.join(d, "README.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"BroodLink {__version__} - the two arrangements of every interval\n\n{__doc__}\n\n" + "".join(f"{n}.tsv\n  {t}\n  rows: {k}\n\n" for n, t, k in made))
    detail(f"arrangements/ ({len(made)} tables)")
    return made
