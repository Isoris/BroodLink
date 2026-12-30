"""Folder breeding/, written by every run: what a hatchery needs to plan crosses and to order markers.

1. Crossing tables (crossing.py): every pair, component x component matrix, cost of each pairing rule, exact pairing plans.
2. Component markers: variants of every class (SNP, indel, DEL, DUP, INS, INV) whose frequency differs between one pedigree
   component and the rest, a small panel, and how well the panel assigns families that were left out when it was chosen.
   With --reference: flanking sequence for primer design and the microsatellite repeat at the marker, when there is one.

A component marker describes the sampled fish. It is not proven to be private to a stock. Families in no component are not
used to choose markers. Biallelic calls undercount the alleles of a microsatellite: genotype length on a gel or sequencer."""
from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd

from . import __version__, crossing, diversity, maturity, pcr, pcr_insertions
from .exports import components, kinship_matrix, settings
from .io import InputError, detail, log, warn_draws, warn_draws_each, write_tsv

FOLDER = "breeding"


def microsatellite(seq, min_units):
    """longest perfect tandem repeat (unit 2 to 6 bases, not a homopolymer) -> (unit, units, start, end) or None"""
    best = None
    for k, n in sorted((int(a), int(b)) for a, b in min_units.items()):
        for m in re.finditer(r"(?=(([ACGT]{%d})\2{%d,}))" % (k, n - 1), seq):
            u = m.group(2)
            if any(k % d == 0 and u == u[:d] * (k // d) for d in range(1, k)):
                continue                                         # a shorter unit written twice (or a homopolymer)
            L = len(m.group(1))
            if best is None or L > best[3] - best[2]:
                best = (u, L // k, m.start(), m.start() + L)
    return best


def group_counts(G, labels, groups):
    """G: markers x individuals (0, 1, 2; < 0 missing) -> alternative-allele count and called individuals per marker x group"""
    ok = G >= 0
    M = np.stack([labels == g for g in groups], 1).astype(np.float32)
    return np.where(ok, G, 0).astype(np.float32) @ M, ok.astype(np.float32) @ M


def contrast(a, n):
    """per marker x group: frequency inside, frequency in the other groups, fish outside"""
    A, N = a.sum(1, keepdims=True) - a, n.sum(1, keepdims=True) - n
    with np.errstate(invalid="ignore", divide="ignore"):
        return a / (2 * n), A / (2 * N), N


def pick(delta, chrom, pos, k, spacing):
    """k markers per group with the largest |difference|, at least `spacing` apart on a chromosome -> {group column: marker rows}"""
    out = {}
    for g in range(delta.shape[1]):
        d = np.abs(np.nan_to_num(delta[:, g]))
        sel = []
        for r in np.lexsort((np.asarray(pos), np.asarray(chrom).astype(str), -d)):       # equal differences: chromosome, then position
            if d[r] <= 0 or len(sel) == k:
                break
            if all(chrom[r] != chrom[s] or abs(int(pos[r]) - int(pos[s])) >= spacing for s in sel):
                sel.append(int(r))
        out[g] = sel
    return out


def assign(G, a, n):
    """naive Bayes over the markers (Hardy-Weinberg, one pseudo-observation of each allele) -> log likelihood, individuals x groups"""
    p = (a + 1) / (2 * n + 2)
    L = np.stack([2 * np.log(1 - p), np.log(2 * p * (1 - p)), 2 * np.log(p)])
    S = np.zeros((G.shape[1], a.shape[1]))
    for v in range(3):
        S += (G == v).T.astype(float) @ L[v]
    return S


def leave_family_out(G, chrom, pos, family, comp, k, spacing, min_called):
    """each family is assigned with a panel chosen, and frequencies estimated, without it. Only families whose component keeps
    another family can be tested. -> rows of individuals"""
    rows = []
    for f in sorted(set(family)):
        test = family == f
        c = comp[test][0]
        if not (comp[~test] == c).any():
            rows += [dict(individual=int(x), family=f, component=c, assigned="", state="NOT_ASSESSED {only family of its component}") for x in np.flatnonzero(test)]
            continue
        groups = sorted(set(comp[~test]))
        a, n = group_counts(G[:, ~test], comp[~test], groups)
        pin, pout, N = contrast(a, n)
        d = np.where((n >= min_called) & (N >= min_called), pin - pout, 0)
        rowsel = sorted({r for s in pick(d, chrom, pos, k, spacing).values() for r in s})
        S = assign(G[rowsel][:, test], a[rowsel], n[rowsel])
        called = (G[rowsel][:, test] >= 0).sum(0)
        for x, s, m in zip(np.flatnonzero(test), S, called):
            o = np.sort(s)[::-1]
            rows.append(dict(individual=int(x), family=f, component=c, assigned=groups[int(s.argmax())] if m else "", log_ratio_first_second=o[0] - o[1] if len(o) > 1 and m else np.nan,
                             markers_called=int(m), state="ASSIGNED" if m else "NOT_ASSESSED {no marker called}"))
    return pd.DataFrame(rows)


def balanced(R):
    """share assigned to the right component, every family with the same weight"""
    r = R[R.state == "ASSIGNED"]
    return (r.assigned == r.component).groupby(r.family).mean().mean() if len(r) else np.nan


PRIMER_COLS = ["forward_primer", "reverse_primer", "tm_forward", "tm_reverse", "product_reference_bp", "product_alternative_bp", "primer_state"]


def primers(r, w0, ssr, ins, reference, cfg):
    """one Primer3 pair for a panel marker. SNP, indel: around the variant and its microsatellite; DEL, INS: outside the breakpoints, two product
    sizes. DUP, INV and unresolved SV classes have no flanking assay on the reference."""
    s0, e0, fl = r.pos_1based - 1, max(r.end, r.pos_1based), int(cfg["pcr"]["reference_flank_bp"])
    lost = 0                                                     # reference bases absent from the alternative allele
    if r.marker_class == "DEL":
        lost = r.end - r.pos_1based
        seq, bp = pcr.junction_from_reference(reference, r.chrom, r.pos_1based, r.end, fl)
        res = pcr.design(seq, bp, lost, "primer3", cfg) if seq else {"status": "no sequence"}
    elif r.marker_class == "INS" or (ins and ins["length"]):
        T = pcr_insertions.templates(reference, r.chrom, r.pos_1based, ins, fl) if ins and ins["length"] else []
        res = pcr.design(T[0][1], T[0][2], 0, "primer3", cfg) if T else {"status": "NOT_ASSESSED {inserted length not known}"}
    elif r.marker_class in ("SNP", "INDEL", "SNP_INDEL"):
        a, b = (min(s0, w0 + ssr[2]), max(e0, w0 + ssr[3])) if ssr else (s0, e0)
        lo = max(0, a - fl)
        res = pcr.design_target(reference.fetch(r.chrom, lo, b + fl), a - lo, b - a, cfg)
    else:
        res = {"status": "NOT_ASSESSED {no flanking assay for this class}"}
    if res["status"] != "ok":
        return dict(primer_state=res["status"])
    n = res["band_deleted"]
    ref, alt = (n + lost, n) if lost else (n, np.nan)
    if ins and ins["length"]:
        ref, alt = n + ins["replaced"], n + ins["length"]
    return dict(forward_primer=res["fwd"], reverse_primer=res["rev"], tm_forward=res["Tm_F"], tm_reverse=res["Tm_R"], product_reference_bp=ref, product_alternative_bp=alt, primer_state="COMPUTED")


def component_markers(sets, fish, family, comp, c, seed, reference=None, cfg=None):
    """-> (panel table, assignment per individual, summary per class)"""
    use = np.flatnonzero((comp != crossing.NO_GROUP) & (family != ""))
    fam, cc, ids = family[use], comp[use], np.array(fish, object)[use]
    groups = sorted(set(cc))
    panel, who, summ = [], [], []
    for ms in sets:
        if ms.klass == "HAPLOTYPE":
            continue
        ix = {s: n for n, s in enumerate(ms.samples)}
        G = np.full((ms.n, len(ids)), -1, np.int8)
        have = [k for k, s in enumerate(ids) if s in ix]
        G[:, have] = ms.G[:, [ix[ids[k]] for k in have]]
        row = dict(marker_set=ms.name, marker_class=ms.klass, markers_in_class=ms.n)
        keep = np.arange(ms.n)
        rng = np.random.default_rng([seed, len(summ)])
        if ms.n > c["max_markers_per_class"]:
            keep = np.sort(rng.choice(ms.n, int(c["max_markers_per_class"]), replace=False))
        G, chrom, pos = G[keep], ms.chrom[keep], ms.pos[keep]
        a, n = group_counts(G, cc, groups)
        var = (a.sum(1) > 0) & (a.sum(1) < 2 * n.sum(1))
        G, chrom, pos, keep, a, n = G[var], chrom[var], pos[var], keep[var], a[var], n[var]
        row["markers_screened"] = len(keep)
        if not len(keep):
            summ.append({**row, "state": "NOT_ASSESSED {no variable marker}"})
            continue
        pin, pout, N = contrast(a, n)
        ok = (n >= c["marker_min_called"]) & (N >= c["marker_min_called"])
        delta = np.where(ok, pin - pout, np.nan)
        for g, rows in pick(delta, chrom, pos, c["markers_per_group"], c["marker_spacing_bp"]).items():
            for rank, r in enumerate(rows, 1):
                k = keep[r]
                nf = [f for f in sorted(set(fam[cc == groups[g]])) if (G[r][(fam == f)] > 0).any()]
                fi, fo = pin[r, g], pout[r, g]
                st = "alternative allele seen only in this component" if fo == 0 else ("reference allele seen only in this component" if fo == 1 else "frequency difference")
                if (fi in (0, 1)) and (fo in (0, 1)):
                    st = "fixed difference in the sampled fish"
                panel.append(dict(component=groups[g], marker_set=ms.name, marker_class=ms.klass, rank=rank, variant_id=ms.ids[k], chrom=ms.chrom[k], pos_1based=int(ms.pos[k]), end=int(ms.end[k]),
                                  frequency_in=fi, frequency_out=fo, difference=fi - fo, individuals_in=int(n[r, g]), individuals_out=int(N[r, g]), families_of_component_with_allele=len(nf), allele_state=st))
        def test(lab):
            return leave_family_out(G, chrom, pos, fam, lab, c["markers_per_group"], c["marker_spacing_bp"], c["marker_min_called"])
        R = test(cc)
        obs = balanced(R)
        fams = sorted(set(fam))
        flab = np.array([cc[fam == f][0] for f in fams], object)
        fx = np.searchsorted(fams, fam)
        nul = np.array([balanced(test(rng.permutation(flab)[fx])) for _ in range(int(c["panel_permutations"]))]) if np.isfinite(obs) else np.zeros(0)
        nul = nul[np.isfinite(nul)]
        R["individual"] = ids[R.individual.to_numpy(int)]
        R.insert(1, "marker_set", ms.name)
        who.append(R)
        t = R[R.state == "ASSIGNED"]
        summ.append({**row, "individuals_tested": len(t), "families_tested": t.family.nunique(), "share_right_component": obs, "share_right_permuted_mean": nul.mean() if len(nul) else np.nan,
                     "share_right_permuted_max": nul.max() if len(nul) else np.nan, "P": (1 + (nul >= obs).sum()) / (len(nul) + 1) if len(nul) else np.nan, "permutations": len(nul),
                     "state": "COMPUTED" if np.isfinite(obs) else "NOT_ASSESSED {no family can be left out}"})
    summ = pd.DataFrame(summ)
    if "P" in summ:
        n = summ.permutations[summ.P.notna()]
        warn_draws_each(summ, n, "component markers", distinct=[crossing.distinct_groupings({f: x for f, x in zip(fam, cc)}.values())] * len(n))
    P = pd.DataFrame(panel)
    if len(P) and reference is not None:
        fl, half = int(c["flank_bp"]), []
        inserted = {ms.name: ms.ins for ms in sets}
        for r in P.itertuples():
            if r.chrom not in reference.index:
                half.append(dict(sequence_state="NOT_ASSESSED {chromosome not in --reference}"))
                continue
            s0, e0 = r.pos_1based - 1, max(r.end, r.pos_1based)      # reference bases of the variant, 0-based half-open
            left, right = reference.fetch(r.chrom, s0 - fl, s0), reference.fetch(r.chrom, e0, e0 + fl)
            w0 = max(0, s0 - 60)
            near = reference.fetch(r.chrom, w0, min(e0, s0 + 1000) + 60)
            ssr = microsatellite(near, c["ssr_min_units"])
            half.append(dict(flank_left=left, flank_right=right, microsatellite=f"({ssr[0]}){ssr[1]}" if ssr else "none within 60 bp", microsatellite_start0=w0 + ssr[2] if ssr else np.nan,
                             microsatellite_end=w0 + ssr[3] if ssr else np.nan, sequence_state="COMPUTED"))
            if cfg is not None:
                q = inserted[r.marker_set].get((r.chrom, r.pos_1based, r.variant_id))
                half[-1].update(dict.fromkeys(PRIMER_COLS, np.nan) | (primers(r, w0, ssr, q, reference, cfg) if pcr.HAVE_PRIMER3 else dict(primer_state="NOT_ASSESSED {primer3-py not installed}")))
        P = pd.concat([P, pd.DataFrame(half)], axis=1)
    elif len(P):
        P["sequence_state"] = "NOT_ASSESSED {--reference not given}"
    return P, (pd.concat(who, ignore_index=True) if who else pd.DataFrame()), summ


def _focal(run, names):
    """-> (interval names, note)"""
    a, co = getattr(run, "a", None), run.interval_coords()
    if a is not None and getattr(a, "focal", None):
        t = pd.read_csv(a.focal, sep="\t", comment="#", dtype=str)
        if "interval" not in t:
            raise InputError("--focal: a column interval is needed")
        miss = [x for x in t.interval if x not in names]
        if miss:
            raise InputError(f"--focal: interval {miss[0]} is not among the genotyped intervals")
        f, src = list(dict.fromkeys(t.interval)), "--focal"
    elif a is not None and getattr(a, "centromeres", None):
        b = pd.read_csv(a.centromeres, sep="\t", comment="#", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
        f = [x for x in names if x in co and ((b.c.astype(str) == co[x][0]) & (b.s < co[x][2]) & (b.e > co[x][1])).any()]
        src = "overlap with --centromeres"
    else:
        return [], "no focal interval: give --focal or --centromeres to rank pairs by the heterokaryotypes to avoid"
    ch = pd.Series([co[x][0] if x in co else "?" + x for x in f], dtype=object)
    two = sorted(set(ch[ch.duplicated()]))
    return f, f"{len(f)} focal intervals ({src})" + (f"; NOT INDEPENDENT: more than one on {', '.join(two)}, the P_offspring columns assume independence" if two else "")


def write_breeding(run):
    c = run.cfg["breeding"]
    if not c["run"] or "families" not in run.t:
        return []
    d = os.path.join(run.out, FOLDER)
    os.makedirs(d, exist_ok=True)
    M = run.t["families"]["membership"]
    F = run.t["families"]["families"]
    fish = M.individual.astype(str).tolist()
    sizes = dict(zip(F.family.astype(str), F.n.astype(int))) if len(F) else {}
    CC = components(run.t.get("network", {}).get("links"), sizes, settings(run.cfg)["cc_min_family_size"])
    of = dict(zip(CC.family.astype(str), CC.cc.astype(str)))
    family = np.array([f if f in sizes else "" for f in M.family.astype(str)], object)
    comp = np.array([of.get(f, crossing.NO_GROUP) for f in family], object)
    made, notes, layers = [], [], []

    def put(df, name, desc, part):
        lab, why = maturity.PARTS[part]
        write_tsv(df, os.path.join(d, name), run.header(desc) + [f"maturity: {lab} {why}"] + ["note: " + n for n in notes])
        made.append((name, desc, len(df)))
    W, R = run.t.get("haplotypes", {}).get("genotypes"), run.t.get("relatedness", {}).get("pairs")
    if W is None or W.shape[1] < 2 or R is None or not len(R):
        layers.append(("crossing plan", "NOT_RUN", "see crossing"))
        layers.append(("crossing", "NOT_RUN", (getattr(run, "no_interval_reason", "") or "no structural-haplotype genotypes (--inversions or --haplotypes)") if R is not None and len(R) else "no relatedness table"))
    else:
        names = [x for x in W.columns if x != "individual"]
        K = W.set_index(W.individual.astype(str))[names].reindex(fish).apply(pd.to_numeric, errors="coerce").to_numpy(float)
        K[K < 0] = np.nan
        focal, note = _focal(run, names)
        notes.append(note)
        i, j = np.triu_indices(len(fish), 1)
        th = kinship_matrix(R, fish).to_numpy(float)[i, j]
        kin = c["kin_max"] if c["kin_max"] is not None else run.cfg["nomination"]["theta_min"]
        T, m, more = crossing.compute(K, fish, family, comp, i, j, th, [names.index(x) for x in focal], kin, c["max_het_focal"], None, c["permutations"], c["random_plans"], run.seed)
        notes += more
        for x in more:
            if "WARNING" in x:
                run.note(x)
        text = {"CROSSING_PAIRS": f"Every pair of individuals: kinship, rule (kinship < {kin:g}), expected share of heterokaryotypic intervals of an offspring; with focal intervals the exact distribution of their number.",
                "CROSSING_GROUP_MATRIX": "Every pedigree component x component cell: pairs, kinship and expected heterokaryotypy (diagonal: pairs inside the component).",
                "CROSSING_GROUP_NULL": "Between minus within components, against component labels permuted over whole families.",
                "CROSSING_RULE_COST": "What each pairing rule keeps: pairs, individuals, families, components, status number, arrangement diversity.",
                "CROSSING_PLANS": "Pairing plans, one partner per individual (exact matching), beside random pairings under the same rule. Planning aid; sex not used.",
                "CROSSING_PLAN_PAIRS": "The pairs of every plan."}
        froh = getattr(run, "froh", None)
        for k in ("CROSSING_PAIRS", "CROSSING_PLAN_PAIRS") if froh else ():
            for n in "12":
                if f"id{n}" in T[k]:
                    T[k][f"F_ROH_{n}"] = T[k][f"id{n}"].map(froh)
        if froh:                                                 # without --roh: roh/layers.tsv says NOT_RUN
            layers.append(("F_ROH of the parents", "RUN", "columns F_ROH_1, F_ROH_2 (span estimator)"))
        for k, t in T.items():
            put(t, k.lower() + ".tsv", text[k], "crossing")
        layers.append(("crossing", "RUN", "; ".join(notes)))
        from . import plan
        full = np.full((len(fish),) * 2, np.nan)
        full[i, j] = full[j, i] = th
        plan.from_run(run, fish, family, full, focal)
        layers.append(("crossing plan", "RUN", "START_HERE.html in the run folder"))
        notes = []
        part = "breeding.component_diversity"
        put(diversity.component_diversity(K, names, family, comp, c["permutations"], run.seed), "component_diversity.tsv", "Per interval: genotype diversity and heterokaryotypes inside and between the pedigree components, beside component labels permuted over whole families.", part)
        net = np.flatnonzero((comp != crossing.NO_GROUP) & (family != ""))
        if len(net) >= 10:
            sub = [fish[x] for x in net]
            A, B = diversity.sampling(diversity.variant_states(K[net], names, getattr(run, "sets", []) or [], sub, c["sampling_max_missing"], c["sampling_rare"], 20000, run.seed), family[net], comp[net], c["sampling_orders"], run.seed)
            text = f"{len(net)} individuals of the pedigree components; {c['sampling_orders']} orders per scheme. States are those present in these individuals; variant calls are not validated."
            put(A, "sampling_schemes.tsv", "Variant states recovered as individuals are added under four schemes. " + text, part)
            put(B, "sampling_individuals_needed.tsv", "Individuals needed for 50, 90 and 99 % of the states (mean curve). " + text, part)
        U = run.t["relatedness"].get("unrelated")
        un = np.array([x for x, f in enumerate(fish) if U is not None and f in set(U.individual.astype(str))], int)
        have, best = {}, {"main": 0, "relaxed": 1, "insertion": 2, "no product at the locus": 3}
        for key in ("insertion_primers", "primers"):
            t = run.t.get("pcr", {}).get(key)
            if t is not None and len(t):
                for r in t.itertuples():
                    lost = getattr(run, "reference", None) is not None and getattr(r, "in_silico_products_at_locus", 1) == 0
                    v = "no product at the locus" if lost else "insertion" if key == "insertion_primers" else "main" if r.marker_tier == "picked" else r.marker_tier
                    have[r.interval] = min(have.get(r.interval, v), v, key=best.get)
        put(diversity.priority(K, names, un, have), "marker_priority.tsv", "Order in which to genotype the inversions: rare arrangement and departure from Hardy-Weinberg proportions, against the markers of this run. A planning order, not a breeding value.", part)
        layers.append(("diversity, sampling, marker priority", "RUN", "" if len(net) >= 10 else "sampling schemes NOT_RUN {fewer than 10 individuals in components}"))
    notes = []
    n_cc = len(set(comp) - {crossing.NO_GROUP})
    sets = [s for s in getattr(run, "sets", []) if s.n]
    if n_cc < 2 or not sets:
        layers.append(("component markers", "NOT_RUN", f"{n_cc} pedigree component(s), at least 2 needed" if n_cc < 2 else "no genotypes"))
    else:
        P, who, S = component_markers(sets, fish, family, comp, c, run.seed, getattr(run, "reference", None), run.cfg)
        put(P, "component_markers.tsv", "Markers that tell one pedigree component from the others, per variant class, with flanking sequence and microsatellite repeat when --reference is given. In-silico candidates.", "breeding.component_markers")
        put(who, "component_assignment.tsv", "Component given to each individual by a panel chosen without its family.", "breeding.component_markers")
        put(S, "component_marker_summary.tsv", "Per variant class: share of left-out individuals assigned to their component (families weigh the same) beside the share under permuted component labels.", "breeding.component_markers")
        layers.append(("component markers", "RUN", "" if getattr(run, "reference", None) is not None else "no flanking sequence: --reference not given"))
    write_tsv(pd.DataFrame(layers, columns=["layer", "state", "note"]), os.path.join(d, "layers.tsv"), run.header("Layers of this folder; a layer that did not run names the missing input."))
    with open(os.path.join(d, "README.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"BroodLink {__version__} - crosses and component markers\n\n" + "".join(f"{n}\n  {t}\n  rows: {k}\n\n" for n, t, k in made))
    detail(f"breeding/ ({len(made)} tables: crossing pairs, component matrix, rule cost, pairing plans, component markers)")
    return made
