"""Figures of the folders arrangements/ and structural_variants/ (ports of figures of the hatchery manuscript).

  fig_diversity    one row per interval: nucleotide diversity of the two arrangements, divergence between them
                   beside control windows, classes of allele frequency
  fig_profile      FST in windows along every interval and its flanks
  fig_subclusters  number of sub-clusters per homokaryotype class against the merging distance; combinations seen
  fig_genome_map   chromosomes with the density of SV calls and the intervals
  fig_shared       families joined by the number of deletions they share, and the excess over unlinked pairs
  fig_variants     sizes, sequence per fish, linkage by distance, blocks, fit to a cross, a second caller

The tables are read from the output folder, so the figures are the same after `run`, `report` or a single step.
Every figure works with one interval, with any interval or chromosome name, and says which panel has no data.
"""
from __future__ import annotations
import math
import os

import numpy as np
import pandas as pd

from . import style as S
from .style import LED, NAVY

GREY, C0, C2 = "#A7AEB3", S.STATE0, S.STATE2
FREQ = [("fixed_0.95_0.05", "fixed apart", "#17252D"), ("nearly_fixed_0.80_0.20", "nearly fixed apart", "#5E7391"), ("polymorphic_in_both", "polymorphic in both", "#C9D6E3"),
        ("polymorphic_in_class_0_only", "only in class 0", C0), ("polymorphic_in_class_2_only", "only in class 2", C2), ("same_allele_in_both", "same allele in both", "#EEF1F4")]
ROWS_PER_PAGE, PROFILES_PER_PAGE = 36, 24


def table(run, folder, name, need=()):
    """a table of the output folder, rows with a value only; None when the file or a needed column is absent"""
    p = os.path.join(run.out, folder, name + ".tsv")
    if not os.path.exists(p):
        return None
    try:
        T = pd.read_csv(p, sep="\t", comment="#", dtype={k: str for k in ("individual", "interval", "chrom", "family", "family_a", "family_b", "matched_to")})
    except pd.errors.EmptyDataError:
        return None
    if not set(need) <= set(T.columns):
        return None
    if len(need):
        T = T.dropna(subset=list(need))
    return T.reset_index(drop=True) if len(T) else None


def short(x, n=24):
    x = str(x)
    return x if len(x) <= n else x[:n // 2 - 1] + "…" + x[-(n // 2):]


def pages(items, n):
    k = math.ceil(len(items) / n)
    return [("" if k == 1 else f"p{i + 1}", items[i * n:(i + 1) * n]) for i in range(k)]


def empty(ax, why):
    ax.axis("off")
    ax.text(.5, .5, why, transform=ax.transAxes, ha="center", va="center", fontsize=6, color=S.NOTE_GREY, wrap=True)


# ------------------------------------------------------------------ arrangements/
def fig_diversity(run, plt):
    D = table(run, "arrangements", "diversity", ("pi_0", "pi_2", "dxy", "fst"))
    if D is None:
        return "no interval with SNPs and enough fish of both homokaryotype classes (arrangements/diversity.tsv)"
    F = table(run, "arrangements", "frequency_classes")
    W = table(run, "arrangements", "control_windows", ("fst",))
    F = None if F is None else F.set_index("interval")
    top_v = max(D.pi_0.max(), D.pi_2.max(), D.dxy.max()) * 1.05
    out = []
    for suffix, idx in pages(list(range(len(D))), ROWS_PER_PAGE):
        d = D.iloc[idx]
        n, t = len(d), 13.0
        h = max(4.6 * n, 9.0)
        c = S.canvas(plt, S.WIDTH_FULL, t + h + 22, S.SZ_ED)
        left = 34.0
        axes = [c.ax(left + x, t, w, h) for x, w in ((0, 43), (49, 43), (98, 46))]
        y = np.arange(n)
        a = axes[0]
        a.hlines(y, d[["pi_0", "pi_2"]].min(axis=1), d.dxy, color="#D5DBE1", lw=.8, zorder=1)
        a.scatter(d.pi_0, y, s=15, color=C0, zorder=3, lw=.4, ec="white")
        a.scatter(d.pi_2, y, s=15, color=C2, zorder=3, lw=.4, ec="white")
        a.scatter(d.dxy, y, s=15, color=NAVY, marker="D", zorder=3, lw=.4, ec="white")
        a.set_xlim(0, top_v); a.set_xlabel("differences per SNP")
        a.set_yticks(y); a.set_yticklabels([short(x) for x in d.interval], fontsize=min(6.0, 6.0 if n < 30 else 5.5))
        a = axes[1]
        for k, r in enumerate(d.itertuples()):
            if W is not None:
                w = W[W.matched_to == r.interval].fst
                a.scatter(w, np.full(len(w), k), s=7, color=GREY, zorder=2, lw=0)
            LED("B", f"{r.interval}: FST", float(r.fst), "arrangements/diversity.tsv: fst")
            LED("A", f"{r.interval}: pi class 0; pi class 2; dXY", f"{r.pi_0:.4g}; {r.pi_2:.4g}; {r.dxy:.4g}", "arrangements/diversity.tsv: pi_0, pi_2, dxy")
        a.scatter(d.fst, y, s=15, color=NAVY, marker="D", zorder=3, lw=.4, ec="white")
        a.axvline(0, color="#D5DBE1", lw=.5, zorder=0); a.set_xlim(min(-.05, d.fst.min() - .03, *(W.fst.min() - .03,) if W is not None else ()), 1); a.set_xlabel("$\\mathit{F}$$_{ST}$ between the classes"); a.set_yticks([])
        a = axes[2]
        if F is None:
            empty(a, "no table of frequency classes")
        else:
            f = F.reindex(d.interval)
            base = np.zeros(n)
            for key, _lab, col in FREQ:
                v = f["share_" + key].fillna(0).to_numpy(float)
                a.barh(y, v, left=base, height=.72, color=col, ec="white", lw=.4)
                base += v
            a.set_xlim(0, 1); a.set_xlabel("share of the SNPs"); a.set_yticks([])
        for a in axes:
            a.set_ylim(n - .5, -.5)
            a.tick_params(axis="y", length=0)
        for let, txt, x in (("A", "Diversity and divergence", 0), ("B", "Differentiation", 49), ("C", "Allele-frequency classes", 98)):
            c.title(let, txt, 3.5, left + x, 4.0)
        for x, col, lab in ((0, C0, "within class 0"), (17, C2, "within class 2"), (34, NAVY, "between")):
            c.swatch(left + x, 8.8, col, lab, w=1.8, h=1.8, fs=5.5)
        c.swatch(left + 49, 8.8, NAVY, "interval", w=1.8, h=1.8, fs=5.5); c.swatch(left + 65, 8.8, GREY, "control window", w=1.8, h=1.8, fs=5.5)
        for k, (_key, lab, col) in enumerate(FREQ):
            c.swatch(left + 98 + 25 * (k % 2), t + h + 11.5 + 3.2 * (k // 2), col, lab, fs=5.5, ec="#A7AEB3")
        out.append((suffix, c.fig, "Diversity of the two arrangements of every interval",
                    "A, Mean number of differences between two chromosomes per SNP, within fish homokaryotypic for class 0, within class 2, and between the classes. B, FST between the classes in the interval (diamond) and in control windows "
                    "of the same size on chromosomes without an interval, matched for the number of SNPs (dots). C, SNPs of the interval by allele frequency in the two classes. Class 0 and class 2 are labels: neither is stated to be ancestral.",
                    "" if W is not None else "No control window: no chromosome without an interval has a region of the same size with enough SNPs."))
    return out


def fig_profile(run, plt):
    P = table(run, "arrangements", "profile", ("fst",))
    if P is None:
        return "no window along an interval has enough SNPs (arrangements/profile.tsv)"
    out = []
    names = list(dict.fromkeys(P.interval))
    for suffix, part in pages(names, PROFILES_PER_PAGE):
        ncol = min(4, len(part)); nrow = math.ceil(len(part) / ncol)
        w, h = (S.WIDTH_FULL - 14) / 4 - 6, 24.0
        c = S.canvas(plt, S.WIDTH_FULL, 12 + nrow * (h + 14), S.SZ_ED)
        for k, name in enumerate(part):
            d = P[P.interval == name].sort_values("start")
            a = c.ax(12 + (k % 4) * (w + 7), 10 + (k // 4) * (h + 14), w, h)
            inside = ~d.place.astype(str).str.contains("flank")
            if inside.any():
                a.axvspan(d.start[inside].min() / 1e6, d.end[inside].max() / 1e6, color="#EEF1F4", lw=0, zorder=0)
            x = (d.start + d.end) / 2e6
            a.plot(x, d.fst, color=NAVY, lw=.9, marker="o", ms=2.2, zorder=3)
            a.axhline(0, color="#D5DBE1", lw=.5, zorder=1)
            a.set_ylim(min(-.08, d.fst.min() - .03), 1); a.set_yticks([0, .5, 1])
            a.locator_params(axis="x", nbins=4)
            a.set_title(short(name, 30), fontsize=6.5, pad=2)
            if k % 4 == 0:
                a.set_ylabel("$\\mathit{F}$$_{ST}$")
            if k + ncol >= len(part):
                a.set_xlabel(f"Mb on {short(d.chrom.iloc[0], 14)}")
        c.title("", "Differentiation between the two homokaryotype classes along each interval and its flanks", 3.5, 2)
        out.append((suffix, c.fig, "Differentiation along the intervals", "FST between fish homokaryotypic for class 0 and for class 2 in windows along each interval (shaded) and its flanks. Windows with too few SNPs are left out. A step at both ends of the shaded "
                    "region is expected of an arrangement with suppressed recombination; a value that stays high in a flank means that the differentiated region is longer than the interval.", ""))
    return out


def fig_subclusters(run, plt):
    A = table(run, "arrangements", "subcluster_merge_sweep", ("individuals",))
    if A is None:
        return "no homokaryotype class was searched for sub-clusters (arrangements/subcluster_merge_sweep.tsv)"
    B = table(run, "arrangements", "subcluster_combinations", ("possible",))
    cols = ["before_merging"] + [c for c in A if c.startswith("merge_")]
    A = A[A[cols].notna().any(axis=1)]
    A = A[A.genotype.astype(str).isin(["0", "2", "0.0", "2.0"])]
    if not len(A):
        return "no homokaryotype class was searched for sub-clusters"
    if np.nanmax(A[cols].to_numpy(float)) < 2:
        return "every homokaryotype class is one cluster at every merging distance (arrangements/subcluster_merge_sweep.tsv)"
    names = list(dict.fromkeys(A.interval))
    out = []
    lab = ["none"] + [c.replace("merge_", "").replace("_sd", "") for c in cols[1:]]
    top = max(2, int(np.nanmax(A[cols].to_numpy(float))))
    cmap = S.nomination_cmap()
    for suffix, part in pages(names, ROWS_PER_PAGE):
        n, t = len(part), 15.0
        h = max(4.6 * n, 9.0)
        c = S.canvas(plt, S.WIDTH_FULL, t + h + 14, S.SZ_ED)
        for g, x0, let in ((0, 34, "A"), (2, 86, "B")):
            a = c.ax(x0, t, 46, h)
            M = A[A.genotype.astype(float) == g].set_index("interval").reindex(part)[cols].to_numpy(float)
            a.imshow(np.where(np.isfinite(M), (M - 1) / (top - 1) * .8, np.nan), cmap=cmap, vmin=0, vmax=1, aspect="auto")
            for i in range(n):
                for j in range(len(cols)):
                    a.text(j, i, "–" if M[i, j] != M[i, j] else str(int(M[i, j])), ha="center", va="center", fontsize=5.5, color="white" if M[i, j] == M[i, j] and (M[i, j] - 1) / (top - 1) > .75 else NAVY)
            a.set_xticks(range(len(cols))); a.set_xticklabels(lab); a.set_xlabel("merging distance (within-cluster SD)")
            a.set_yticks(range(n)); a.set_yticklabels([short(x) for x in part] if g == 0 else [])
            a.tick_params(length=0); S.frame(a)
            c.title(let, f"Sub-clusters of class {g}", 4, x0, 4.0)
            c.swatch(x0, 10, C0 if g == 0 else C2, f"homokaryotypes of class {g}", fs=5.5)
        a = c.ax(142, t, 36, h)
        c.title("C", "Combinations seen", 4, 138, 4.0)
        seen = next((x for x in ("realised", "observed", "seen", "combinations_seen") if B is not None and x in B), None)
        if B is None or seen is None or not B[seen].notna().any():
            empty(a, "every class has one sub-cluster,\nor too few heterokaryotypes")
        else:
            b = B.drop_duplicates("interval").set_index("interval").reindex(part)
            a.barh(range(n), b.possible, color="#DDE3EB", height=.72); a.barh(range(n), b[seen], color=S.ROH_BASE["navy"], height=.45)
            a.set_ylim(n - .5, -.5); a.set_yticks([]); a.set_xlabel("number of combinations")
            c.swatch(142, 10, "#DDE3EB", "possible", fs=5.5); c.swatch(157, 10, S.ROH_BASE["navy"], "seen", fs=5.5)
        out.append((suffix, c.fig, "Sub-clusters inside the arrangement classes", "A, B, Number of sub-clusters among the homokaryotypes of each class when clusters closer than the given distance are merged. The number depends on the distance and is reported with it. "
                    "A dash: too few fish. C, Combinations of one sub-cluster of each class: possible, and seen in heterokaryotypic fish.", ""))
    return out


# ------------------------------------------------------------------ structural_variants/
def fig_genome_map(run, plt):
    sets = [m for m in (getattr(run, "sets", None) or []) if m.klass in ("DEL", "DUP", "INS", "INV", "SV") and m.n]
    if not sets:
        return "no structural-variant input in this command (drawn by `broodlink run`)"
    genome = {str(k): int(v) for k, v in (run.genome or {}).items()}
    size = {}
    for m in sets:
        for ch in pd.unique(m.chrom):
            size[str(ch)] = max(genome.get(str(ch), 0), size.get(str(ch), 0), int(m.end[m.chrom == ch].max()))
    n_calls = {ch: sum(int((m.chrom == ch).sum()) for m in sets) for ch in size}
    order = list(dict.fromkeys([c for c in genome if c in size] + list(size)))
    keep = sorted(order, key=lambda c: -size[c])[:40]                # unplaced sequences beyond the 40 longest are counted in the note
    left_out = [c for c in order if c not in keep]
    order = [c for c in order if c in keep]
    big = max(size[c] for c in order)
    step = next(s for s in (10_000, 20_000, 50_000, 100_000, 200_000, 500_000, 1_000_000, 2_000_000, 5_000_000, 10_000_000) if big / s <= 120 or s == 10_000_000)
    klass = list(dict.fromkeys(m.klass for m in sets))[:4]
    H = {}
    for ch in order:
        e = np.arange(0, size[ch] + step, step)
        H[ch] = {k: sum(np.histogram(m.pos[m.chrom == ch], e)[0] for m in sets if m.klass == k) for k in klass}
    hi = max(1, max(sum(H[c].values()).max() for c in order))
    row, t = min(9.0, 250.0 / len(order)), 12.0
    c = S.canvas(plt, S.WIDTH_FULL, t + row * len(order) + 12, S.SZ_ED)
    a = c.ax(24, t, 152, row * len(order))
    co = run.interval_coords()
    for y, ch in enumerate(order):
        a.barh(y + .36, size[ch] / 1e6, height=.16, color="#DDE3EB", lw=0)
        for name, (cc, s, e) in co.items():
            if cc == ch:
                a.barh(y + .36, max((e - s) / 1e6, big / 1e6 / 400), left=s / 1e6, height=.24, color=S.ROH_BASE["brick"], lw=0, zorder=4)
        base = np.zeros(len(H[ch][klass[0]]))
        for k in klass:
            v = H[ch][k] / hi * .68
            a.bar((np.arange(len(v)) + .5) * step / 1e6, -v, bottom=y + .26 - base, width=step / 1e6, color=S.class_colour(k) if k not in ("INS", "INV") else {"INS": S.ROH_BASE["sky"], "INV": S.EXTRA["lav"]}[k], lw=0)
            base = base + v
        LED("A", f"{ch}: calls", n_calls[ch], "structural-variant input")
    a.set_ylim(len(order) - .4, -.6); a.set_yticks(np.arange(len(order)) + .2); a.set_yticklabels([short(x, 18) for x in order], fontsize=min(6, row * 2.2)); a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False)
    a.set_xlim(0, big / 1e6 * 1.01); a.set_xlabel("position (Mb)")
    c.title("", f"Structural-variant calls in windows of {step / 1e6:g} Mb (tallest bar: {hi:,} calls) and the intervals", 3.5, 2)
    x = 24
    for lab, col in [(k, S.class_colour(k) if k not in ("INS", "INV") else {"INS": S.ROH_BASE["sky"], "INV": S.EXTRA["lav"]}[k]) for k in klass] + ([("interval", S.ROH_BASE["brick"])] if co else []):
        c.swatch(x, 8.3, col, lab, fs=5.5); x += c.text_width(lab, 5.5) + 8
    note = f"{len(left_out)} shorter sequences with {sum(n_calls[x] for x in left_out):,} calls are not drawn." if left_out else ""
    return c.fig, "Map of the structural variants and the intervals", "Number of calls per window on every chromosome, stacked by class, above the chromosome (grey) with the structural-haplotype intervals (red).", note


def fig_shared(run, plt):
    T = table(run, "structural_variants", "shared_deletions_per_link", ("shared", "null_median"))
    if T is None:
        return "no link between two families with enough deletions that fit a cross (structural_variants/shared_deletions_per_link.tsv)"
    T = T[T.state == "COMPUTED"] if "state" in T else T
    if not len(T):
        return "no link could be compared with unlinked pairs"
    classes = list(dict.fromkeys(T.allele_frequency.astype(str)))
    L = T.drop_duplicates(["family_a", "family_b"])[["family_a", "family_b", "link_status"]]
    pick = next((k for k in classes if "0.1" in k and "0.15" not in k), classes[-1])
    one = T[T.allele_frequency.astype(str) == pick].set_index(["family_a", "family_b"])
    L = L[[(r.family_a, r.family_b) in one.index for r in L.itertuples()]].head(44)
    n = len(L)
    if not n:
        return "no link could be compared with unlinked pairs"
    t, h = 14.0, max(4.6 * n, 60.0)
    c = S.canvas(plt, S.WIDTH_FULL, t + h + 12, S.SZ_ED)
    fams = sorted(set(L.family_a) | set(L.family_b), key=S.fam_key)
    # families on a circle, the members of one connected group side by side
    group = {f: f for f in fams}
    def root(f):
        while group[f] != f:
            f = group[f]
        return f
    for r in L.itertuples():
        group[root(r.family_a)] = root(r.family_b)
    fams = sorted(fams, key=lambda f: (S.fam_key(root(f)), S.fam_key(f)))
    ang = {f: 2 * np.pi * k / len(fams) + np.pi / 2 for k, f in enumerate(fams)}
    a = c.ax(4, t, 74, 74 if h >= 74 else h); a.set_aspect("equal"); a.axis("off"); a.set_xlim(-1.35, 1.35); a.set_ylim(-1.35, 1.35)
    top = max(float(one.shared.max()), 1)
    for r in L.itertuples():
        q = one.loc[(r.family_a, r.family_b)]
        p = [np.array([np.cos(ang[f]), np.sin(ang[f])]) for f in (r.family_a, r.family_b)]
        m = (p[0] + p[1]) * .25                                    # curved towards the centre
        z = np.linspace(0, 1, 40)[:, None]
        w = (1 - z) ** 2 * p[0] + 2 * z * (1 - z) * m + z ** 2 * p[1]
        a.plot(w[:, 0], w[:, 1], color=S.ROH_BASE["navy"] if str(q.above_null_95) in ("True", "1.0") else GREY, lw=.5 + 4.5 * q.shared / top, solid_capstyle="round", zorder=1)
        LED("A", f"{r.family_a} x {r.family_b}: shared deletions, allele frequency {pick}", float(q.shared), "structural_variants/shared_deletions_per_link.tsv: shared")
    colour = S.family_colours(fams)
    for f in fams:
        x, y = np.cos(ang[f]), np.sin(ang[f])
        a.scatter([x], [y], s=70, color=colour[f], ec="white", lw=.8, zorder=3)
        a.text(1.19 * x, 1.19 * y, short(f, 12), ha="center", va="center", fontsize=6)
    a = c.ax(112, t, 64, h)
    y = np.arange(n)
    ramp = ["#B9C7D8", "#8CA9C9", "#5E7391", "#283B7C", "#17252D"][-len(classes):] if len(classes) <= 5 else [NAVY] * len(classes)
    for k, col in zip(classes, ramp):
        q = T[T.allele_frequency.astype(str) == k].set_index(["family_a", "family_b"])
        v = np.array([q.ratio_to_null.get((r.family_a, r.family_b), np.nan) for r in L.itertuples()], float)
        v[~np.isfinite(v)] = np.nan
        a.scatter(v, y, s=16, color=col, lw=.4, ec="white", zorder=3)
    a.axvline(1, color=S.RED, lw=.7, zorder=1)
    a.hlines(y, 0, 1, color="#EEF1F4", lw=.5, transform=a.get_yaxis_transform(), zorder=0)
    a.set_xlim(left=0); a.set_ylim(n - .5, -.5); a.set_yticks(y); a.set_yticklabels([f"{short(r.family_a, 12)} × {short(r.family_b, 12)}" for r in L.itertuples()]); a.tick_params(axis="y", length=0)
    a.set_xlabel("shared deletions / median of unlinked pairs")
    c.title("A", f"Deletions shared by linked families (frequency {pick.replace('<=', '≤')})", 3.5, 2, 4.0); c.title("B", "Excess over unlinked pairs", 3.5, 96, 4.0)
    c.swatch(6, 9, S.ROH_BASE["navy"], "above 95 % of unlinked pairs", fs=5.5); c.swatch(44, 9, GREY, "not above", fs=5.5)
    x = 100
    c.text(x, 9, "allele frequency:", 5.5); x += 18
    for k, col in zip(classes, ramp):
        c.swatch(x, 9, col, k.replace("<=", "≤"), w=1.8, h=1.8, fs=5.5); x += c.text_width(k, 5.5) + 5.5
    return c.fig, "Deletions shared by linked families", ("A, Families joined by a candidate shared-parent link; line width = number of deletions carried in both families that fit a parental cross. B, The same number divided by its median among unlinked pairs of families "
            "of similar relatedness, for deletions of decreasing allele frequency. Rare deletions carry the signal, since common ones are shared by unlinked families too."), f"Only the first {n} links are drawn." if n == 44 else ""


def fig_variants(run, plt):
    Z = table(run, "structural_variants", "size_classes", ("calls",))
    if Z is None:
        return "no structural-variant input (structural_variants/size_classes.tsv)"
    F = table(run, "structural_variants", "per_fish", ("sequence_bp",))
    L = table(run, "structural_variants", "linkage_decay", ("median_abs_r",))
    B = table(run, "structural_variants", "linkage_blocks_by_threshold", ("blocks",))
    M = table(run, "structural_variants", "cross_misfit_per_family", ("share_not_fitting",))
    Q = table(run, "structural_variants", "caller_agreement", ("calls",))
    c = S.canvas(plt, S.WIDTH_FULL, 168, S.SZ_ED)
    kl = list(dict.fromkeys(Z.marker_class))
    col = {k: {"INS": S.ROH_BASE["sky"], "INV": S.EXTRA["lav"]}.get(k, S.class_colour(k)) for k in kl}
    pos = [(14, 13), (107, 13), (14, 68), (107, 68), (14, 123), (107, 123)]
    ax = [c.ax(x, y, 70, 32) for x, y in pos]
    for (x, y), let, txt in zip(pos, "ABCDEF", ("Size of the calls", "Sequence carried by each fish", "Linkage between calls by distance", "Blocks of linked calls", "Genotypes that fit no cross", "Calls found by a second caller")):
        c.title(let, txt, y - 8.5, x - 10, 4.0)
    a = ax[0]
    s = [x for x in dict.fromkeys(Z.size_bp) if Z.calls[Z.size_bp == x].sum() > 0]
    w = .8 / len(kl)
    for i, k in enumerate(kl):
        v = Z[Z.marker_class == k].groupby("size_bp").calls.sum().reindex(s).fillna(0)
        a.bar(np.arange(len(s)) - .4 + w * (i + .5), v, width=w * .92, color=col[k])
        LED("A", f"{k}: calls", int(Z.calls[Z.marker_class == k].sum()), "structural_variants/size_classes.tsv: calls")
    a.set_xticks(range(len(s))); a.set_xticklabels([x.replace(",000,000", " M").replace(",000", " k") for x in s], fontsize=5.5, rotation=25, ha="right", rotation_mode="anchor"); a.set_ylabel("calls"); a.set_xlabel("size (bp)")
    x = 40
    for k in kl:
        c.swatch(x, 9.5, col[k], S.class_label(k), fs=5.5); x += c.text_width(S.class_label(k), 5.5) + 7
    a = ax[1]
    if F is None:
        empty(a, "no call carries a length")
    else:
        for k in kl:
            v = np.sort(F[F.marker_class == k].groupby("individual").sequence_bp.sum().to_numpy(float))[::-1] / 1e6
            if len(v) and v.max() > 0:
                a.plot(np.arange(1, len(v) + 1), v, color=col[k], lw=1.4)
                LED("B", f"{k}: median Mb per fish", float(np.median(v)), "structural_variants/per_fish.tsv: sequence_bp")
        a.set_ylim(bottom=0); a.set_xlabel("fish, in decreasing order"); a.set_ylabel("Mb")
    a = ax[2]
    if L is None:
        empty(a, "no deletion or duplication input with reference genotypes")
    else:
        names = list(dict.fromkeys(L.distance))
        for m, d in L.groupby("marker_set", sort=False):
            k = next((z for z in kl if str(m).startswith(z)), kl[0])
            v = d.set_index("distance").median_abs_r.reindex(names)
            near = np.array([str(x)[0].isdigit() for x in names])     # distance classes joined by a line; references as open marks
            a.plot(np.arange(len(names))[near], v[near], color=col[k], lw=1.2, marker="o", ms=2.8)
            a.plot(np.arange(len(names))[~near], v[~near], color=col[k], lw=0, marker="o", ms=3.4, mfc="white", mew=.8)
        a.set_ylim(0, max(.3, L.median_abs_r.max() * 1.1)); a.set_xticks(range(len(names))); a.set_xticklabels(["same chrom., far" if str(x).startswith("same") else "other chrom." if str(x).startswith("different") else "fish shuffled" if str(x).startswith("NEG") else str(x).replace(",000,000", " M").replace(",000", " k").replace(" bp", "") for x in names], rotation=25, ha="right", rotation_mode="anchor", fontsize=5.5); a.set_ylabel("median |$\\mathit{r}$|")
    a = ax[3]
    if B is None:
        empty(a, "too few usable calls or fish")
    elif not B.blocks.max() and not B.blocks_fish_shuffled.max():
        empty(a, "no group of three linked calls\nat any threshold")
    else:
        x = np.arange(len(B))
        a.bar(x - .19, B.blocks, width=.35, color=S.ROH_BASE["navy"]); a.bar(x + .19, B.blocks_fish_shuffled, width=.35, color=GREY)
        for i, r in enumerate(B.itertuples()):
            for dx, v in ((-.19, r.blocks), (.19, r.blocks_fish_shuffled)):
                a.annotate(f"{int(v)}", (i + dx, v), (0, 1.5), textcoords="offset points", ha="center", fontsize=5.5)
            LED("D", f"blocks at |r| >= {r.abs_r_at_least:g}; fish shuffled", f"{int(r.blocks)}; {int(r.blocks_fish_shuffled)}", "structural_variants/linkage_blocks_by_threshold.tsv")
        a.set_ylim(0, max(1, B.blocks.max()) * 1.18); a.set_xticks(x); a.set_xticklabels([f"≥ {v:g}" for v in B.abs_r_at_least]); a.set_xlabel("|$\\mathit{r}$| between linked calls"); a.set_ylabel("blocks")
        c.swatch(146, 64.5, S.ROH_BASE["navy"], "data", fs=5.5); c.swatch(158, 64.5, GREY, "fish shuffled", fs=5.5)
    a = ax[4]
    if M is None:
        empty(a, "no family large enough to test a cross")
    else:
        m = M.sort_values("individuals", ascending=False)
        a.scatter(m.individuals, 100 * m.share_not_fitting, s=16, color=S.ROH_BASE["navy"], ec="white", lw=.4)
        a.axhline(5, color=S.RED, lw=.7, ls="--"); a.text(.99, 5, "test level", transform=a.get_yaxis_transform(), color=S.RED, fontsize=5.5, ha="right", va="bottom")
        a.set_ylim(0, max(6.5, 108 * m.share_not_fitting.max())); a.set_xlabel("fish in the family"); a.set_ylabel("calls not fitting (%)"); a.xaxis.get_major_locator().set_params(integer=True)
    a = ax[5]
    Q = None if Q is None else Q[Q.size_bp != "all"]
    share = [] if Q is None else [k for k in Q if k.startswith("share_overlap_")]
    if Q is None or not len(Q) or not share:
        empty(a, "no second caller given (--compare-vcf)")
    else:
        names = [x for x in s if x in set(Q.size_bp)]
        for m, d in Q.groupby("marker_class", sort=False):
            v = d.drop_duplicates("size_bp").set_index("size_bp")[share[0]].reindex(names)
            a.plot(range(len(names)), 100 * v, color=col.get(m, GREY), lw=1.2, marker="o", ms=2.8)
        a.set_ylim(0, 104); a.set_xticks(range(len(names))); a.set_xticklabels([x.replace(",000,000", " M").replace(",000", " k") for x in names], rotation=25, ha="right", rotation_mode="anchor", fontsize=5.5); a.set_ylabel("matched (%)"); a.set_xlabel("size (bp)")
    return c.fig, "Structural variants of the cohort", ("A, Calls by size. B, Total length of the calls carried by each fish. C, Median absolute correlation of the genotypes of two calls outside the intervals, by distance (line) and for the references (open marks: calls far apart on one chromosome, on different chromosomes, and with the fish shuffled within each call). D, Groups of at least three linked calls at two loci; "
            "the number follows the threshold and is not a count of events. E, Share of the calls of each family whose genotypes fit no pair of parents. F, Calls matched by a second caller with the smaller of the two overlap limits; the two callers read the same data, "
            "so agreement is not independent proof."), ""
