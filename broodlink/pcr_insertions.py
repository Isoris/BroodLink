"""Step 10, insertions: PCR markers of the structural haplotypes on inserted sequence.

Same frequency rules as the deletions (pcr.selection). Two assays:

flanking   the inserted length is known. Both primers lie on the reference flanks, so one reaction gives a short band
           (allele without the insertion) and a long band (allele with it): codominant, like the deletion markers.
presence   the caller assembled only one end of the insertion (Manta: LEFT_SVINSSEQ or RIGHT_SVINSSEQ). One primer lies on the
           reference flank, the other inside the inserted sequence: a band means that the insertion is present. It cannot tell
           one copy from two, and a failed reaction looks like absence: run a control pair in the same tube.

Two kinds of evidence. `genotypes`: the caller writes 0/0, so a frequency can be compared between the arrangements. `detection only`: the file
has no reference genotype (Manta merged over individuals), so an individual without a call is NOT KNOWN to lack the insertion. Then the share
of individuals in which the insertion was detected is compared, neighbouring records of one insertion are merged, and the row is a candidate,
never diagnostic: genotype the site before using it. A caller filter applied over all individuals can remove most common insertions: give the
unfiltered file.

Flanks come from --reference. An insertion shorter than pcr.selection.min_deletion_bp gives two bands too close for an agarose gel; column `sizing`
says so. In-silico design only: no primer was tested in a laboratory."""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import pcr
from .io import has_reference_genotypes, log

COLS = ["interval", "rank_in_interval", "variant_id", "marker_set", "chrom", "pos_1based", "inserted_bp", "reference_bases_replaced", "inserted_sequence_state", "sizing",
        "arrangement_with_insertion", "insertion_frequency_class_0", "insertion_frequency_heterokaryotypes", "insertion_frequency_class_2", "frequency_difference",
        "n_called_class_0", "n_called_heterokaryotypes", "n_called_class_2", "evidence", "detected_share_class_0", "detected_share_heterokaryotypes", "detected_share_class_2", "detected_share_difference",
        "shuffled_max_difference", "records_merged", "diagnostic", "candidate", "size_in_range", "assay", "design_status", "selected"]
PCOLS = ["marker", "interval", "variant_id", "marker_set", "chrom", "pos_1based", "inserted_bp", "arrangement_with_insertion", "evidence", "frequency_difference", "detected_share_class_0", "detected_share_heterokaryotypes",
         "detected_share_class_2", "detected_share_difference", "assay", "sizing", "forward_primer", "reverse_primer", "tm_forward", "tm_reverse", "gc_forward_percent", "gc_reverse_percent", "product_without_insertion_bp", "product_with_insertion_bp",
         "check_primers_flank_breakpoint", "check_primers_absent_from_inserted_sequence", "in_silico_products_at_locus", "in_silico_product_at_locus_bp",
         "in_silico_products_off_target", "in_silico_off_target_products", "check_in_silico_product_equals_design", "engine", "design_sequence", "breakpoint_index", "inserted_sequence"]


def templates(fa, chrom, pos, q, flank):
    """design templates of one insertion -> list of (assay, sequence, breakpoint index). pos: 1-based VCF POS."""
    if fa is None or chrom not in fa:
        return []
    b = pos - 1 + q["anchor"]                                    # 0-based first base after the anchor: the insertion point
    left, right = fa.fetch(chrom, b - flank, b), fa.fetch(chrom, b + q["replaced"], b + q["replaced"] + flank)
    if min(len(left), len(right)) < 30:
        return []
    if q["length"]:
        return [("flanking", left + right, len(left))]
    out = []
    if len(q["left"]) >= 30:
        out.append(("presence", left + q["left"], len(left)))
    if len(q["right"]) >= 30:
        out.append(("presence", q["right"] + right, len(q["right"])))
    return out


def short_id(x):
    """a merged VCF can carry the ids of all its source records in one field: first id and the number left out; the position names the record"""
    p = str(x).split(";")
    return x if len(p) <= 3 else f"{p[0]};(+{len(p) - 1} more)"


def has_site(primer, seq):
    return bool(seq) and (primer in seq or pcr.revcomp(primer) in seq)


def merge_records(pos, length, bp):
    """records of one insertion called a few bases apart in different individuals: sorted by position, each joins the last group whose last record
    is within bp and whose first length differs by at most max(5, 10 %); unknown lengths join unknown lengths only -> list of index lists"""
    out = []
    for i in np.lexsort((np.nan_to_num(length, nan=-1), pos)):
        for g in reversed(out[-30:]):
            a, b = length[g[0]], length[i]
            if pos[i] - pos[g[-1]] <= bp and (np.isnan(a) and np.isnan(b) or abs(a - b) <= max(5, .1 * a)):
                g.append(int(i))
                break
        else:
            out.append([int(i)])
    return out


def detected(iv, geno, samples, m, q, c, seed):
    """detection-only screen of one marker set -> rows with the columns of pcr.screen that apply"""
    six = {x: i for i, x in enumerate(samples)}
    m = m.subset_samples(samples)
    ix = np.array([six[x] for x in m.samples], int)
    length = np.array([x["length"] or np.nan for x in q], float)
    rows = []
    for r in iv.itertuples():
        w = np.flatnonzero((m.chrom == r.chrom) & (m.pos >= r.start) & (m.end <= r.end))
        if not len(w):
            continue
        g = np.asarray(geno[r.interval])[ix]
        n = np.array([(g == k).sum() for k in (0, 1, 2)])
        if min(n[0], n[2]) < 5:
            continue
        groups = [w[x] for x in merge_records(m.pos[w], length[w], c["merge_bp"])]
        D = np.stack([(m.G[x] > 0).any(0) for x in groups]).astype(np.float32)
        I = np.stack([g == k for k in (0, 1, 2)], 1).astype(np.float32)
        s = D @ I / np.maximum(n, 1)
        rng, known, null = np.random.default_rng([seed, len(rows)]), np.flatnonzero(g >= 0), 0.0
        for _ in range(int(c["shuffles"])):
            J = I.copy()
            J[known] = I[rng.permutation(known)]
            t = D @ J / np.maximum(n, 1)
            null = max(null, float(np.abs(t[:, 2] - t[:, 0]).max()))
        for x, v in zip(groups, s):
            k = x[np.argmax((m.G[x] > 0).sum(1))]                 # the record seen in most individuals stands for the group
            d = abs(float(v[2] - v[0]))
            rows.append(dict(interval=r.interval, chrom=r.chrom, start=int(m.pos[k]), variant_id=str(m.ids[k]), arrangement_with_insertion="class 2" if v[2] > v[0] else "class 0",
                             n_called_class_0=int(n[0]), n_called_heterokaryotypes=int(n[1]), n_called_class_2=int(n[2]), detected_share_class_0=v[0], detected_share_heterokaryotypes=v[1] if n[1] else np.nan,
                             detected_share_class_2=v[2], detected_share_difference=d, shuffled_max_difference=null if c["shuffles"] else np.nan, records_merged=len(x), diagnostic=False,
                             candidate=bool(d >= c["detection_min_difference"] and d > null), _d=d, evidence="detection only {no reference genotype in the file}"))
    return pd.DataFrame(rows)


def screen(iv, geno, samples, sets, extra, cfg, seed=1):
    """every insertion inside an interval, with the frequencies of pcr.screen"""
    out, info = [], {}
    c, s = cfg["pcr"]["insertions"], cfg["pcr"]["selection"]
    for ms in sets:
        q = [ms.ins.get(k) or extra.get(k) for k in zip(ms.chrom.tolist(), ms.pos.tolist(), ms.ids.tolist())]
        keep = [i for i, x in enumerate(q) if x and (x["length"] is None or x["length"] >= c["min_insertion_bp"])]
        if not keep:
            continue
        m = ms.subset_markers(keep)
        if has_reference_genotypes(ms):
            t = pcr.screen(iv, geno, samples, m, cfg).assign(evidence="genotypes", records_merged=1)
            t["candidate"] = t["diagnostic"]
        else:
            t = detected(iv, geno, samples, m, [q[i] for i in keep], c, seed)
        if not len(t):
            continue
        t = t.rename(columns={"start": "pos_1based", **{x: x.replace("deletion", "insertion") for x in t.columns if x.startswith(("deletion_freq", "arrangement"))}})
        info.update({(ms.name, *k): q[i] for i, k in zip(keep, zip(m.chrom.tolist(), m.pos.tolist(), m.ids.tolist()))})
        t["marker_set"] = ms.name
        x = [info[(ms.name, r.chrom, r.pos_1based, r.variant_id)] for r in t.itertuples()]
        t["inserted_bp"] = [v["length"] if v["length"] else np.nan for v in x]
        t["reference_bases_replaced"] = [v["replaced"] for v in x]
        t["inserted_sequence_state"] = ["complete" if v["sequence"] else ("length only" if v["length"] else "ends only {partly assembled}") for v in x]
        t["sizing"] = np.where(t.inserted_bp.isna(), "band present or absent", np.where(t.inserted_bp - t.reference_bases_replaced >= s["min_deletion_bp"], "agarose gel", "sequencer or high-resolution gel"))
        t["size_in_range"] = t.inserted_bp.isna() | (t.inserted_bp <= c["max_insertion_bp"])
        out.append(t)
    if not out:
        return pd.DataFrame(columns=COLS), info
    T = pd.concat(out, ignore_index=True)
    order = T.sizing.map({"agarose gel": 0, "sequencer or high-resolution gel": 1, "band present or absent": 2})     # easiest assay first
    T = T.assign(_o=order).sort_values(["interval", "_o", "_d", "pos_1based"], ascending=[True, True, False, True], kind="stable").reset_index(drop=True)
    T["rank_in_interval"] = T.groupby("interval", sort=False).cumcount() + 1
    T["assay"], T["design_status"], T["selected"] = "", "", False
    return T.reindex(columns=COLS), info


def run_step(run):
    """-> (tables like pcr.run_step, summary)"""
    cfg, c = run.cfg, run.cfg["pcr"]["insertions"]
    W = run.t.get("haplotypes", {}).get("genotypes")
    extra = getattr(run, "insertions_extra", None) or {}
    sets = [m for m in run.sets if m.klass in ("INS", "INDEL", "SNP_INDEL") and (m.ins or extra)]
    why = ("switched off (pcr.insertions.run)" if not c["run"] else "no structural-haplotype genotypes" if W is None or W.shape[1] < 2
           else "no genotyped insertion with an inserted sequence or length (give an SV or small-variant VCF with --gt)" if not sets else "")
    if why:
        return {}, {"ran": False, "reason": why}
    names = [x for x in W.columns if x != "individual"]
    co = run.interval_coords()
    iv = pd.DataFrame([{"interval": n, "chrom": p[0], "start": p[1], "end": p[2]} for n in names for p in [co.get(n) or pcr.parse_interval(n)] if p is not None and p[2] > 0])
    if not len(iv):
        return {}, {"ran": False, "reason": "the intervals have no coordinates"}
    S, info = screen(iv, {n: W[n].to_numpy(np.int8) for n in names}, W.individual.astype(str).tolist(), sets, extra, cfg, getattr(run, "seed", 1))
    fa, flank = getattr(run, "reference", None), int(cfg["pcr"]["reference_flank_bp"])
    engine, _ = pcr.resolve_engine(cfg, getattr(run.a, "primer_engine", None))
    P = []
    for _, g in S.groupby("interval", sort=False):
        made = 0
        for k, r in g[g.candidate.astype(bool) & g.size_in_range.astype(bool)].iterrows():
            if made >= int(c["markers_per_interval"]):
                break
            q = info[(r.marker_set, r.chrom, r.pos_1based, r.variant_id)]
            T = templates(fa, r.chrom, int(r.pos_1based), q, flank)
            S.at[k, "design_status"] = "NOT_ASSESSED {--reference not given}" if fa is None else "no sequence"
            for assay, seq, bp in T:
                res = pcr.design(seq, bp, 0, engine, cfg)
                S.at[k, "assay"], S.at[k, "design_status"] = assay, res["status"]
                if res["status"] != "ok":
                    continue
                f, v = res["fwd"], res["rev"]
                a, b = res["fpos"] + len(f), res["rpos"] - len(v) + 1
                n = res["band_deleted"]
                full = assay == "flanking"
                S.at[k, "selected"] = True
                made += 1
                P.append(dict(marker=f"I{len(P) + 1:02d}", interval=r.interval, variant_id=r.variant_id, marker_set=r.marker_set, chrom=r.chrom, pos_1based=int(r.pos_1based), inserted_bp=r.inserted_bp,
                              arrangement_with_insertion=r.arrangement_with_insertion,
                              **{x: r[x] for x in PCOLS if x.startswith(("evidence", "frequency_d", "detected_share"))}, assay=assay, sizing=r.sizing, forward_primer=f, reverse_primer=v,
                              tm_forward=res["Tm_F"], tm_reverse=res["Tm_R"], gc_forward_percent=res["GC_F"], gc_reverse_percent=res["GC_R"],
                              product_without_insertion_bp=n + q["replaced"] if full else 0, product_with_insertion_bp=n + q["length"] if full else n,
                              check_primers_flank_breakpoint=a <= bp <= b, engine=res["engine"], design_sequence=seq, breakpoint_index=bp, inserted_sequence=q["sequence"] or q["left"] or q["right"],
                              check_primers_absent_from_inserted_sequence=(not (has_site(f, q["sequence"]) or has_site(v, q["sequence"])) if q["sequence"] else "NOT_ASSESSED {sequence not known}") if full
                              else "not applicable"))
                break
    P = pd.DataFrame(P, columns=PCOLS)
    fl = P[P.assay == "flanking"]
    if fa is not None and len(fl) and cfg["pcr"]["in_silico"]["run"]:
        log(f"  in-silico PCR of {len(fl)} insertion primer pairs against --reference")
        R = pd.DataFrame(pcr.in_silico_pcr(fa, [{"pair": q.marker, "chrom": q.chrom, "start": q.pos_1based, "end": q.pos_1based, "fwd": q.forward_primer, "rev": q.reverse_primer,
                                                 "expected": int(q.product_without_insertion_bp)} for q in fl.itertuples()], cfg["pcr"]["in_silico"])).set_index("pair")
        for a, b in (("in_silico_products_at_locus", "products_at_locus"), ("in_silico_product_at_locus_bp", "product_at_locus_bp"), ("in_silico_products_off_target", "products_off_target"),
                     ("in_silico_off_target_products", "off_target_products")):
            P[a] = P.marker.map(R[b])
        P["check_in_silico_product_equals_design"] = np.where(P.assay == "flanking", P.in_silico_product_at_locus_bp == P.product_without_insertion_bp, None)
    P["variant_id_full"] = P.variant_id
    for t in (S, P):
        if len(t):
            t["variant_id"] = t.variant_id.map(short_id)
    s = cfg["pcr"]["selection"]
    dg = S[S.diagnostic.astype(bool)] if len(S) else S
    cd = S[S.candidate.astype(bool) & ~S.diagnostic.astype(bool)] if len(S) else S
    tables = {
        "insertion_candidates": (S, "pcr_candidate_insertions.tsv", f"Screened insertions: one row per interval and insertion of at least {c['min_insertion_bp']} bp inside it, genotyped in at least "
                                 f"{s['min_called_per_class']} individuals of each homokaryotype class. diagnostic: same rule as the deletions (difference >= {s['min_frequency_difference']}, heterokaryotypes at "
                                 f"{s['het_frequency_min']}-{s['het_frequency_max']}). Short reads miss insertions: a frequency is that of the calls. candidate: diagnostic, or, with detection only, detected share different by >= {c['detection_min_difference']} between the arrangements and above every label shuffle; an individual without a call is not known to lack the insertion, n_called is then the number of individuals looked at."),
        "insertion_primers": (P, "pcr_insertion_primers.tsv", f"Primer pairs on insertions ({'Primer3' if engine == 'primer3' else 'built-in routine'}), {pcr.tm_conditions(cfg['pcr']['tm'])}. assay flanking: both primers on "
                              "the reference flanks, short band without and long band with the insertion. assay presence: one primer inside the inserted sequence, a band shows the insertion, one copy or two; a "
                              "control pair is needed. evidence detection only: genotype the site before use. In-silico design only: no laboratory test."),
    }
    summ = {"ran": True, "n_screened": len(S), "n_diagnostic": len(dg), "n_intervals_with_diagnostic": int(dg.interval.nunique()), "n_detection_candidates": len(cd), "n_intervals_with_detection_candidate": int(cd.interval.nunique()), "n_primer_pairs": len(P), "n_flanking": len(fl), "n_presence": len(P) - len(fl),
            "n_intervals_with_marker": int(P.interval.nunique()), "n_intervals": len(iv), "reference_given": fa is not None}
    run.note(f"PCR markers on insertions: {len(S)} screened, {len(dg)} diagnostic, {len(cd)} candidates from detection only, {len(P)} primer pairs in {summ['n_intervals_with_marker']} of {len(iv)} intervals"
             + ("" if fa is not None else " (no design without --reference)") + ". In-silico design only.")
    return tables, summ
