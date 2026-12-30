"""Exports for association, QTL and breeding programs (folder `exports/`).

The tables of a run are rewritten in formats that other programs read directly:

  broodlink.fam                     PLINK .fam: family ID, fish ID, the two parent IDs, sex, phenotype
  pedigree_parents.tsv              every parent ID of the .fam file: what it stands for and its state
  pedigree_links.tsv                every supported link and whether it is written into the .fam file
  covariates.tsv                    one row per fish: family, pedigree component (CC), population, sex,
                                    batch, depth, call rates, QC flags
  components.tsv                    one row per family: pedigree component (CC) and network component
  kinship_theta_matrix.tsv          fish x fish kinship (theta) of the relatedness step
  grm_<class>.grm.gz + .grm.id      GRM of each marker class (GCTA text format), from step 09
  inversion_karyotypes.vcf          one record per structural-haplotype interval, GT per fish
  arrangement_tag_variants.vcf      the arrangement-tag deletions / duplications, GT per fish
  features_long.tsv                 fish_id, feature_id, feature_level, value, value_type, quality,
                                    state, reason, estimator (karyotypes and tag variants)
  feature_annotation.tsv            feature_id -> coordinates (0-based, half-open), level, interval
  frequencies_by_group.tsv          frequency and fixed state of every feature per cohort / population /
                                    pedigree component / family
  fixed_differences.tsv             features fixed for opposite classes in two groups of one level

Identifiers are the ones of the run: fish IDs as in the inputs (the sample names), family IDs
of step 02, interval names of step 06, variant IDs of the SV input. Nothing is renamed.

Maturity (module maturity.py; column `maturity` of EXPORT_MANIFEST.tsv; a comment line in the
files): the pedigree files (broodlink.fam, pedigree_parents.tsv, pedigree_links.tsv, the
parent columns of covariates.tsv and components.tsv) and the sex columns are
[METHOD NOT YET CORRECT]. The parent IDs are placeholders derived from the families and the
supported links, not a reconstructed pedigree; the sex of a fish is copied from --samples and
the sex of a parent is not inferred.

A missing value is never written as 0. Every missing genotype carries a state (LOW_SIGNAL:
the call was ambiguous; NOT_TESTABLE: no genotype exists for this fish) and a reason.
Karyotype values are copies of the class-2 arrangement (0, 1, 2), a dosage of the arrangement,
not a copy number. The parents in the .fam file are unsampled, inferred individuals; their
sex is unknown, so the father and mother columns are two parental slots, not sexes.
"""
from __future__ import annotations
import gzip
import os
import re

import networkx as nx
import numpy as np
import pandas as pd

from . import __version__, families, maturity
from .io import detail, log, write_tsv

FOLDER = "exports"
RECORD_COLUMNS = ("tag", "sire", "dam", "father", "mother")        # optional columns of --samples carried into covariates.tsv as record_<column>
DEFAULTS = {"fam_parents": "none", "fam_comment_line": True, "junction_model": "unresolved", "cc_min_family_size": None, "min_called_per_group": 3,
            "class_0_label": "class_0", "class_2_label": "class_2", "population_columns": ["population", "pop", "group"]}
LONG_COLS = ["fish_id", "feature_id", "feature_level", "value", "value_type", "quality", "state", "reason", "estimator"]
ANN_COLS = ["feature_id", "feature_level", "chrom", "start", "end", "length_bp", "inversion", "svtype", "source", "tier", "used_in_tests", "used_why",
            "tagged_arrangement", "tag_strength", "fully_private", "allele_counted", "coordinate_note"]
FREQ_COLS = ["feature_id", "feature_level", "group_level", "group", "n_fish", "n_called", "n_0", "n_1", "n_2", "frequency", "state"]
FIX_COLS = ["feature_id", "feature_level", "group_level", "group_a", "group_b", "n_called_a", "n_called_b", "fixed_in_a", "fixed_in_b"]


def settings(cfg):
    c = dict(DEFAULTS); c.update(cfg.get("exports", {}) or {})
    if c["cc_min_family_size"] is None:
        c["cc_min_family_size"] = int(cfg["network"]["figure_min_family_size"])
    return c


def _nat(x):
    return [(0, int(t), "") if t.isdigit() else (1, 0, t) for t in re.split(r"(\d+)", str(x)) if t != ""]


# --------------------------------------------------------------------------- components
def components(links, sizes, min_family_size):
    """Pedigree components (CC). A component is a connected set of families joined by links that
    were nominated and not rejected, between families of at least `min_family_size` individuals.
    Numbering: most families first; ties by the sorted list of the family names of the
    component, compared as text (F10 before F2), which is the numbering used for the cohort the
    code was extracted from. Returns a frame family, cc, cc_n_families, cc_n_fish."""
    cols = ["family", "cc", "cc_n_families", "cc_n_fish"]
    if links is None or not len(links):
        return pd.DataFrame(columns=cols)
    L = links[(links.status.astype(str) != "rejected") & (links.min_n.astype(int) >= int(min_family_size))]
    G = nx.Graph(); G.add_edges_from(zip(L.unit_a.astype(str), L.unit_b.astype(str)))
    comps = sorted((sorted(c, key=_nat) for c in nx.connected_components(G)), key=lambda c: (-len(c), sorted(c)))
    rows = [{"family": f, "cc": f"CC{i + 1}", "cc_n_families": len(c), "cc_n_fish": int(sum(sizes.get(x, 0) for x in c))}
            for i, c in enumerate(comps) for f in c]
    return pd.DataFrame(rows, columns=cols)


# --------------------------------------------------------------------------- pedigree
def pedigree(membership, links, junction_model="unresolved"):
    """Parent IDs for the .fam file.

    Every family gets two parents. A parent shared through a supported link is written with one
    ID in both families. Where a family lies on two or more supported links (a junction), the
    run does not tell whether the links go through one parent or through both: with
    junction_model = "unresolved" (default) those links are left out of the .fam file and
    listed with the reason; with "same" one parent is shared by the junction family and all
    its partners, as the barcode step assumes (candidate, not tested).
    Returns (parents of each family: {family: (slot 1, slot 2)}, parent table, link table)."""
    M = membership
    fams = sorted({f for f in M.family.astype(str) if f != "unassigned"}, key=_nat)
    n_of = M[M.family.astype(str) != "unassigned"].groupby("family").size().to_dict()
    sup = links[links.status.astype(str) == "supported"] if links is not None and len(links) else pd.DataFrame(columns=["unit_a", "unit_b"])
    edges = [tuple(sorted((str(a), str(b)), key=_nat)) for a, b in zip(sup.unit_a, sup.unit_b)]
    edges = [e for e in dict.fromkeys(edges) if e[0] in n_of and e[1] in n_of]
    deg = {}
    for a, b in edges:
        deg[a] = deg.get(a, 0) + 1; deg[b] = deg.get(b, 0) + 1
    junction = {f for f, d in deg.items() if d >= 2}
    groups, lrows = [], []                         # groups: (parent id, kind, families, note)
    pending = []
    for a, b in edges:
        if a in junction or b in junction:
            pending.append((a, b))
        else:
            groups.append((f"SP_{a}x{b}", "shared parent of one supported link", [a, b], ""))
            lrows.append({"link": f"{a}x{b}", "family_a": a, "family_b": b, "as_shared_parent": True, "parent_id": f"SP_{a}x{b}", "reason": ""})
    if pending and junction_model == "same":
        H = nx.Graph(); H.add_edges_from(pending)
        for comp in nx.connected_components(H):
            ce = [e for e in pending if e[0] in comp]
            # links that meet at a junction family go through one parent
            uf = {e: e for e in ce}

            def find(x):
                while uf[x] != x:
                    uf[x] = uf[uf[x]]; x = uf[x]
                return x
            for j in comp & junction:
                at = [e for e in ce if j in e]
                for e in at[1:]:
                    uf[find(e)] = find(at[0])
            sets = {}
            for e in ce:
                sets.setdefault(find(e), []).append(e)
            cand = []
            for es in sets.values():
                fs = sorted({f for e in es for f in e}, key=_nat)
                js = [f for f in fs if f in junction]
                cand.append(("J_" + js[0] if js else f"SP_{es[0][0]}x{es[0][1]}", fs, es))
            n_par = {}
            for _id, fs, _es in cand:
                for f in fs:
                    n_par[f] = n_par.get(f, 0) + 1
            if max(n_par.values()) > 2:
                for a, b in ce:
                    lrows.append({"link": f"{a}x{b}", "family_a": a, "family_b": b, "as_shared_parent": False, "parent_id": "",
                                  "reason": "junction_model 'same' would give a family more than two parents; left out"})
                continue
            for pid, fs, es in cand:
                groups.append((pid, "parent assumed shared by a junction family and its partners (candidate, not tested)", fs, "same parent assumed on every supported link of the junction family"))
                for a, b in es:
                    lrows.append({"link": f"{a}x{b}", "family_a": a, "family_b": b, "as_shared_parent": True, "parent_id": pid,
                                  "reason": "same parent assumed on every supported link of the junction family (candidate, not tested)"})
    else:
        for a, b in pending:
            j = [f for f in (a, b) if f in junction]
            lrows.append({"link": f"{a}x{b}", "family_a": a, "family_b": b, "as_shared_parent": False, "parent_id": "",
                          "reason": f"junction ({', '.join(j)} on two or more supported links): one shared parent or two is not resolved (exports.junction_model: same writes one)"})
    # two parental slots per family: shared parents first, then private placeholders.
    # A shared parent must sit in the same slot in all its families (one individual, one sex).
    slot = {}
    Gs = nx.Graph(); Gs.add_nodes_from(g[0] for g in groups)
    fam_groups = {}
    for pid, _k, fs, _n in groups:
        for f in fs:
            fam_groups.setdefault(f, []).append(pid)
    for f, ps in fam_groups.items():
        if len(ps) == 2:
            Gs.add_edge(ps[0], ps[1])
    dropped = set()
    for comp in nx.connected_components(Gs):
        sub = Gs.subgraph(comp)
        if nx.is_bipartite(sub):
            col = nx.bipartite.color(sub)
            if set(col.values()) == {1}:
                col = {k: 0 for k in col}
            slot.update(col)
        else:
            dropped |= set(comp)
    if dropped:
        groups = [g for g in groups if g[0] not in dropped]
        for r in lrows:
            if r["parent_id"] in dropped:
                r.update({"as_shared_parent": False, "parent_id": "", "reason": "the shared parents of this component cannot be placed in two slots per family; left out"})
    parents, prow = {}, []
    for f in fams:
        p = [None, None]
        for pid, _k, fs, _n in groups:
            if f in fs:
                p[slot[pid]] = pid
        for i in (0, 1):
            if p[i] is None:
                p[i] = f"{f}_P{i + 1}"
                prow.append({"parent_id": p[i], "kind": "parent of one family", "slot": i + 1, "families": f, "n_families": 1, "n_offspring_fish": int(n_of[f]),
                             "sampled": False, "sex": "unknown", "note": ""})
        parents[f] = tuple(p)
    for pid, kind, fs, note in groups:
        prow.append({"parent_id": pid, "kind": kind, "slot": slot[pid] + 1, "families": ",".join(fs), "n_families": len(fs),
                     "n_offspring_fish": int(sum(n_of[f] for f in fs)), "sampled": False, "sex": "unknown", "note": note})
    P = pd.DataFrame(prow, columns=["parent_id", "kind", "slot", "families", "n_families", "n_offspring_fish", "sampled", "sex", "note"])
    if len(P):
        P = P.iloc[sorted(range(len(P)), key=lambda i: _nat(P.parent_id.iloc[i]))].reset_index(drop=True)
    Lk = pd.DataFrame(lrows, columns=["link", "family_a", "family_b", "as_shared_parent", "parent_id", "reason"])
    return parents, P, Lk


def sex_code(v):
    v = str(v).strip().lower()
    return 1 if v in ("m", "male", "1") else 2 if v in ("f", "female", "2") else 0


def fam_table(membership, parents, sex=None, write_parents=False):
    """PLINK .fam rows: FID (unit of step 02), IID (fish ID), father column, mother column, sex
    (1 male, 2 female, 0 unknown), phenotype (-9 = missing).

    write_parents = False (default): both parent columns are 0 for every fish. No parent is
    sampled, and PLINK treats a fish whose parents are named but absent from the file as a
    non-founder: frequency and Hardy-Weinberg commands would then use only the fish in no
    family. The parent IDs stay in pedigree_parents.tsv and in the parent_slot columns.
    write_parents = True (exports.fam_parents: ids): the two parent IDs of the family are
    written; PLINK commands then need --nonfounders."""
    rows = []
    for r in membership.itertuples():
        f = str(r.family)
        p = parents.get(f, ("0", "0")) if (write_parents and f != "unassigned") else ("0", "0")
        rows.append((str(r.unit), str(r.individual), p[0], p[1], sex_code((sex or {}).get(str(r.individual), "")), -9))
    return pd.DataFrame(rows, columns=["FID", "IID", "PAT", "MAT", "SEX", "PHENO"])


# --------------------------------------------------------------------------- kinship
def kinship_matrix(R, ids):
    """Square fish x fish matrix of theta. Diagonal 0.5 (kinship of a non-inbred individual with
    itself; inbreeding is not estimated here). A pair absent from the table is NaN."""
    ix = {s: i for i, s in enumerate(ids)}
    K = np.full((len(ids), len(ids)), np.nan)
    np.fill_diagonal(K, 0.5)
    ok = R.id1.astype(str).isin(ix) & R.id2.astype(str).isin(ix)
    i = R.id1[ok].astype(str).map(ix).to_numpy(); j = R.id2[ok].astype(str).map(ix).to_numpy()
    t = R.theta[ok].to_numpy(float)
    K[i, j] = t; K[j, i] = t
    return pd.DataFrame(K, index=ids, columns=ids)


def write_gcta(K, ids, fid, n_markers, prefix):
    """GCTA text GRM (<prefix>.grm.gz: i, j, markers, value for the lower triangle with the
    diagonal; <prefix>.grm.id: FID, IID). Individuals absent from the marker class are left out.
    n_markers = None (count not known) is written as NA, never as 0."""
    ok = ~np.isnan(np.diag(K))
    keep = np.flatnonzero(ok); K = K[np.ix_(keep, keep)]
    with open(prefix + ".grm.id", "w", encoding="utf-8", newline="\n") as fh:
        for k in keep:
            fh.write(f"{fid.get(ids[k], ids[k])}\t{ids[k]}\n")
    with gzip.open(prefix + ".grm.gz", "wt", encoding="utf-8", newline="\n") as fh:
        for a in range(len(keep)):
            for b in range(a + 1):
                v = K[a, b]
                fh.write(f"{a + 1}\t{b + 1}\t{'NA' if n_markers is None else int(n_markers)}\t{'nan' if np.isnan(v) else format(v, '.6g')}\n")
    return int(len(keep))


# --------------------------------------------------------------------------- features
def karyotype_features(W, calls_long, info, coords, c):
    """Long rows and annotation of the structural-haplotype karyotypes."""
    names = [x for x in W.columns if x != "individual"]
    fish = W.individual.astype(str).tolist()
    post, seen = {}, set()
    if calls_long is not None and len(calls_long) and "posterior" in calls_long:
        # the call of an interval comes from the SNP rows when both marker types were used
        C = calls_long.assign(_o=(calls_long.markers.astype(str) != "SNPs").astype(int)).sort_values("_o", kind="stable").drop_duplicates(["interval", "individual"])
        post = {(str(a), str(b)): p for a, b, p in zip(C.interval, C.individual, C.posterior)}
        seen = set(post)
    rows, ann = [], []
    for n in names:
        ii = info.get(n, {})
        src = str(ii.get("source", ""))
        est = "supplied genotype table (--haplotypes)" if src.startswith("supplied genotypes") else f"local PCA clusters ({ii.get('markers', '')})"
        g = W[n].to_numpy(int)
        for s, v in zip(fish, g):
            if v >= 0:
                q = post.get((n, s), np.nan) if not src.startswith("supplied genotypes") else np.nan
                rows.append((s, n, "inversion", int(v), "copies_of_class_2_arrangement", q, "CALLED", "", est))
            elif (n, s) in seen and not src.startswith("supplied genotypes"):
                rows.append((s, n, "inversion", np.nan, "copies_of_class_2_arrangement", post.get((n, s), np.nan), "LOW_SIGNAL", "ambiguous cluster assignment (posterior below the configured cut)", est))
            else:
                rows.append((s, n, "inversion", np.nan, "copies_of_class_2_arrangement", np.nan, "NOT_TESTABLE", "no genotype for this fish at this interval", est))
        co = coords.get(n)
        ann.append({"feature_id": n, "feature_level": "inversion", "chrom": co[0] if co else "", "start": co[1] if co else np.nan, "end": co[2] if co else np.nan,
                    "length_bp": (co[2] - co[1]) if co else np.nan, "inversion": n, "svtype": "structural_haplotype", "source": src, "tier": ii.get("tier", ""), "used_in_tests": ii.get("used", ("", ""))[0], "used_why": ii.get("used", ("", ""))[1],
                    "tagged_arrangement": "", "tag_strength": np.nan, "fully_private": "", "allele_counted": c["class_2_label"],
                    "coordinate_note": "as supplied for the interval (BED: 0-based start, end exclusive)" if co else "no coordinates known for this interval"})
    return pd.DataFrame(rows, columns=LONG_COLS), pd.DataFrame(ann, columns=ANN_COLS)


def tag_features(tags, sv_sets, fish, c):
    """Long rows, annotation and genotype matrix of the arrangement-tag variants (GT of the SV input)."""
    empty = (pd.DataFrame(columns=LONG_COLS), pd.DataFrame(columns=ANN_COLS), [], np.zeros((0, len(fish)), np.int8))
    if tags is None or not len(tags) or not sv_sets:
        return empty
    lab = {"class 0": c["class_0_label"], "class 2": c["class_2_label"]}
    rows, ann, ids, Gs = [], [], [], []
    T = tags.drop_duplicates(["svtype", "chrom", "start", "variant_id"])
    multi = T.variant_id.astype(str).duplicated(keep=False).to_numpy()
    for ms in sv_sets:
        tg = T[T.svtype.astype(str) == ms.klass]
        if not len(tg):
            continue
        key = {(str(a), int(p), str(i)): r for r, (a, p, i) in enumerate(zip(ms.chrom, ms.pos, ms.ids))}
        six = {s: i for i, s in enumerate(ms.samples)}
        col = np.array([six.get(s, -1) for s in fish])
        tm = multi[T.svtype.astype(str).to_numpy() == ms.klass]
        for t, dup in zip(tg.itertuples(), tm):
            r = key.get((str(t.chrom), int(t.start), str(t.variant_id)))
            if r is None:
                continue
            g = np.where(col >= 0, ms.G[r][np.clip(col, 0, None)], -2)
            fid = str(t.variant_id) if not dup else f"{t.variant_id}@{t.chrom}:{int(t.start)}"      # a variant ID used twice is made unique with its position
            ids.append(fid); Gs.append(np.where(g < 0, -1, g).astype(np.int8))
            for s, v in zip(fish, g):
                if v >= 0:
                    rows.append((s, fid, "variant", int(v), "alt_allele_copies", np.nan, "CALLED", "", "genotype call of the SV input (GT)"))
                else:
                    rows.append((s, fid, "variant", np.nan, "alt_allele_copies", np.nan, "NOT_TESTABLE",
                                 "no genotype call in the SV input" if v == -1 else "fish absent from the SV input", "genotype call of the SV input (GT)"))
            ann.append({"feature_id": fid, "feature_level": "variant", "chrom": str(t.chrom), "start": int(t.start) - 1, "end": int(max(t.end, t.start)),
                        "length_bp": int(t.length_bp), "inversion": str(t.interval), "svtype": str(t.svtype), "source": ms.source, "tier": "", "used_in_tests": "", "used_why": "",
                        "tagged_arrangement": lab.get(str(t.tagged_arrangement), str(t.tagged_arrangement)), "tag_strength": float(t.difference),
                        "fully_private": bool(t.fully_private), "allele_counted": "ALT (the deletion / duplication allele)",
                        "coordinate_note": "from the VCF record: start = POS - 1, end = END"})
    G = np.vstack(Gs) if Gs else np.zeros((0, len(fish)), np.int8)
    return pd.DataFrame(rows, columns=LONG_COLS), pd.DataFrame(ann, columns=ANN_COLS), ids, G


def _vcf_header(fish, what, extra=(), name="", contigs=(), genome=None):
    """contigs: sequence names of the records, in file order; genome: {name: length} when --genome was given."""
    mat = maturity.of_export(name)
    ctg = [f"##contig=<ID={x},length={int(genome[x])}>" if genome and x in genome else f"##contig=<ID={x}>" for x in dict.fromkeys(map(str, contigs))]
    extra = list(extra) + ctg
    h = ["##fileformat=VCFv4.2", f"##source=BroodLink {__version__}", f"##broodlink_note={families.HEADER}", f"##broodlink_content={what}",
         f"##broodlink_maturity={mat[0]} {mat[1]}",
         '##INFO=<ID=END,Number=1,Type=Integer,Description="End position (1-based, inclusive)">',
         '##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of fish with a genotype">',
         '##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency of the ALT allele among the fish with a genotype">',
         *extra,
         '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    return "\n".join(h) + "\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(fish) + "\n"


_GT = np.array(["0/0", "0/1", "1/1", "./."])


def _safe(v):
    return re.sub(r"[;=\s,]+", "_", str(v))


def write_karyotype_vcf(path, W, ann, long, c, genome=None):
    """One record per interval with coordinates: POS = start (the padding base before the interval), END = end, REF = N,
    ALT = <CLASS2> (the class-2 arrangement; a label, no orientation or ancestral state),
    FORMAT GT:PP (PP = posterior of the assigned class, '.' when not estimated)."""
    fish = W.individual.astype(str).tolist()
    A = ann[(ann.feature_level == "inversion") & (ann.chrom.astype(str) != "")]
    A = A.iloc[sorted(range(len(A)), key=lambda i: (_nat(A.chrom.iloc[i]), int(A.start.iloc[i])))] if len(A) else A
    q = {(a, b): v for a, b, v in zip(long.feature_id, long.fish_id, long.quality)} if len(long) else {}
    extra = [f'##ALT=<ID=CLASS2,Description="Arrangement {c["class_2_label"]} of the karyotype calls; REF stands for arrangement {c["class_0_label"]}. Labels of the two homokaryotype classes: no orientation and no ancestral state is implied">',
             '##INFO=<ID=FEATURE,Number=1,Type=String,Description="Type of feature: STRUCTURAL_HAPLOTYPE (an interval genotyped as a whole). Not a structural-variant record: SVTYPE is not used">',
             '##broodlink_coordinates=POS is the base before the interval (the padding base of a symbolic allele; POS = BED start, or 1 when the interval starts at the first base). REF is N because no reference sequence is read. END is the last base of the interval',
             '##INFO=<ID=TIER,Number=1,Type=String,Description="Confidence tier of the interval in the run">',
             '##INFO=<ID=SOURCE,Number=1,Type=String,Description="Where the genotypes of the interval come from">',
             '##FORMAT=<ID=PP,Number=1,Type=Float,Description="Posterior of the assigned karyotype class (local-PCA calls only)">']
    n = 0
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(_vcf_header(fish, "karyotypes of the structural-haplotype intervals (GT = copies of the class-2 arrangement)", extra, "inversion_karyotypes.vcf", A.chrom.tolist(), genome))
        for r in A.itertuples():
            g = W[r.feature_id].to_numpy(int)
            called = g >= 0
            af = g[called].sum() / (2.0 * called.sum()) if called.any() else np.nan
            info = f"END={int(r.end)};FEATURE=STRUCTURAL_HAPLOTYPE;NS={int(called.sum())}" + ("" if np.isnan(af) else f";AF={af:.4g}") + \
                   (f";TIER={_safe(r.tier)}" if str(r.tier) not in ("", "nan") else "") + (f";SOURCE={_safe(r.source)}" if str(r.source) else "")
            cells = []
            for s, v in zip(fish, g):
                p = q.get((r.feature_id, s), np.nan)
                cells.append(_GT[v if v >= 0 else 3] + ":" + ("." if p is None or (isinstance(p, float) and np.isnan(p)) else format(float(p), ".3g")))
            fh.write(f"{r.chrom}\t{max(int(r.start), 1)}\t{r.feature_id}\tN\t<CLASS2>\t.\tPASS\t{info}\tGT:PP\t" + "\t".join(cells) + "\n")
            n += 1
    return n


def write_tag_vcf(path, fish, ann, ids, G, genome=None):
    """The arrangement-tag variants with the genotypes of the SV input: POS and END as in the
    record of the SV input (callers such as DELLY and Manta already give the padding base)."""
    A = ann.set_index("feature_id")
    order = sorted(range(len(ids)), key=lambda i: (_nat(A.chrom[ids[i]]), int(A.start[ids[i]])))
    extra = ['##ALT=<ID=DEL,Description="Deletion">', '##ALT=<ID=DUP,Description="Duplication">',
             '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
             '##INFO=<ID=INTERVAL,Number=1,Type=String,Description="Structural-haplotype interval that holds the variant">',
             '##INFO=<ID=TAGGED,Number=1,Type=String,Description="Arrangement class with the higher carrier frequency">',
             '##INFO=<ID=TAGSTRENGTH,Number=1,Type=Float,Description="Absolute difference of the carrier frequency between the two homokaryotype classes">']
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(_vcf_header(fish, "arrangement-tag variants (deletions / duplications inside the intervals), GT of the SV input", extra + ['##broodlink_coordinates=POS and END as in the record of the SV input. REF is N because no reference sequence is read'], "arrangement_tag_variants.vcf", [A.chrom[ids[i]] for i in order], genome))
        for i in order:
            r = A.loc[ids[i]]; g = G[i].astype(int); called = g >= 0
            af = g[called].sum() / (2.0 * called.sum()) if called.any() else np.nan
            info = f"END={int(r.end)};SVTYPE={r.svtype};NS={int(called.sum())}" + ("" if np.isnan(af) else f";AF={af:.4g}") + \
                   f";INTERVAL={_safe(r.inversion)};TAGGED={_safe(r.tagged_arrangement)};TAGSTRENGTH={float(r.tag_strength):.4g}"
            fh.write(f"{r.chrom}\t{int(r.start) + 1}\t{ids[i]}\tN\t<{r.svtype}>\t.\tPASS\t{info}\tGT\t" + "\t".join(_GT[np.where(g >= 0, g, 3)]) + "\n")
    return len(order)


# --------------------------------------------------------------------------- frequencies
def group_frequencies(G, feature_ids, level_of, groups, min_called):
    """G: features x fish (0/1/2, -1 missing). groups: {group level: array of group labels per
    fish, '' = in no group of that level}. One row per feature and group: counts, frequency of the
    counted allele (class-2 arrangement / ALT) and the state: fixed_0, fixed_2, segregating, or
    NOT_TESTABLE when fewer than `min_called` fish of the group have a genotype."""
    parts, state = [], {}
    if not len(feature_ids):
        return pd.DataFrame(columns=FREQ_COLS), state
    fid = np.asarray(feature_ids, object); lev = np.asarray([level_of[f] for f in feature_ids], object)
    for gl, lab in groups.items():
        lab = np.asarray(lab, object)
        names = sorted({x for x in lab if x != ""}, key=_nat)
        S = np.empty((len(names), len(fid)), object); NC = np.zeros((len(names), len(fid)), int)
        for gi, g in enumerate(names):
            sub = G[:, lab == g]
            n0, n1, n2 = (sub == 0).sum(1), (sub == 1).sum(1), (sub == 2).sum(1)
            nc = n0 + n1 + n2
            fr = np.where(nc > 0, (n1 + 2 * n2) / (2.0 * np.maximum(nc, 1)), np.nan)
            st = np.where(nc < min_called, "NOT_TESTABLE", np.where(n0 == nc, "fixed_0", np.where(n2 == nc, "fixed_2", "segregating")))
            fr = np.where(nc < min_called, np.nan, fr)            # no frequency from fewer fish than the group needs
            S[gi] = st; NC[gi] = nc
            parts.append(pd.DataFrame({"feature_id": fid, "feature_level": lev, "group_level": gl, "group": g, "n_fish": int((lab == g).sum()),
                                       "n_called": nc, "n_0": n0, "n_1": n1, "n_2": n2, "frequency": fr, "state": st}))
        state[gl] = (names, S, NC)
    F = pd.concat(parts, ignore_index=True)[FREQ_COLS] if parts else pd.DataFrame(columns=FREQ_COLS)
    return F, state


def fixed_differences(state, feature_ids, level_of):
    """Features fixed for class 0 in one group and for class 2 in another group of the same level."""
    rows = []
    fid = np.asarray(feature_ids, object)
    for gl, (names, S, NC) in state.items():
        if gl == "cohort":
            continue
        for a in range(len(names)):
            for b in range(a + 1, len(names)):
                hit = np.flatnonzero(((S[a] == "fixed_0") & (S[b] == "fixed_2")) | ((S[a] == "fixed_2") & (S[b] == "fixed_0")))
                for k in hit:
                    rows.append((fid[k], level_of[fid[k]], gl, names[a], names[b], int(NC[a, k]), int(NC[b, k]), S[a, k], S[b, k]))
    return pd.DataFrame(rows, columns=FIX_COLS)


# --------------------------------------------------------------------------- covariates
def covariates(run, CC, parents, c):
    M = run.t["families"]["membership"]
    fish = M.individual.astype(str).tolist()
    D = pd.DataFrame({"fish_id": fish, "FID": M.unit.astype(str).tolist(), "family": M.family.astype(str).tolist(),
                      "family_size": M.family_size.astype(int).tolist(), "membership": M.membership.astype(str).tolist()})
    cc = dict(zip(CC.family, CC.cc)) if len(CC) else {}
    D["cc"] = [cc.get(f, "none") for f in D.family]
    nodes = run.t.get("network", {}).get("nodes")
    nc = dict(zip(nodes.family.astype(str), nodes.component.astype(int))) if nodes is not None and len(nodes) else {}
    D["network_component"] = [f"N{nc[f]}" if f in nc else "none" for f in D.family]
    D["parent_slot_1"] = [parents.get(f, ("0", "0"))[0] if f != "unassigned" else "0" for f in D.family]
    D["parent_slot_2"] = [parents.get(f, ("0", "0"))[1] if f != "unassigned" else "0" for f in D.family]
    sm = getattr(run, "samples_meta", None)
    meta = sm.set_index(sm.id.astype(str)) if sm is not None and len(sm) else None
    pop_col = next((x for x in c["population_columns"] if meta is not None and x in meta.columns), None)
    D["population"] = [str(meta[pop_col].get(s, "not_supplied")) for s in fish] if pop_col else "not_supplied"
    for col in ("sex", "batch"):
        D[col] = [str(meta[col].get(s, "not_supplied")) for s in fish] if meta is not None and col in meta.columns else "not_supplied"
    # tags and records of the hatchery, when the sample table holds them: carried as they are, used by no step
    for col in RECORD_COLUMNS:
        if meta is not None and col in meta.columns:
            D[f"record_{col}"] = [str(meta[col].get(s, "not_supplied")) for s in fish]
    dp = getattr(run, "depth", None)
    if dp is not None and len(dp):
        d = dp.drop_duplicates("id").set_index(dp.drop_duplicates("id").id.astype(str))
        D["depth_mask"] = [d.depth_mask.get(s, np.nan) for s in fish]; D["depth_assembly"] = [d.depth_assembly.get(s, np.nan) for s in fish]
    PS = run.t.get("qc", {}).get("per_sample")
    if PS is not None and len(PS):
        for k, g in PS.groupby("marker_class", sort=False):
            cr = g.drop_duplicates("sample").set_index("sample").call_rate
            D[f"call_rate_{k}"] = [cr.get(s, np.nan) for s in fish]
    X = run.t.get("qc", {}).get("flags")
    fl = X.groupby("sample").reason.agg(lambda v: "; ".join(dict.fromkeys(map(str, v)))).to_dict() if X is not None and len(X) else {}
    D["qc_flags"] = [fl.get(s, "") for s in fish]
    U = run.t.get("relatedness", {}).get("unrelated")
    un = set(U.individual.astype(str)) if U is not None else set()
    D["in_unrelated_subset"] = [int(s in un) for s in fish]
    return D, pop_col


# --------------------------------------------------------------------------- driver
def write_exports(run):
    """Write the folder exports/ from the tables of the run. Returns the manifest (list of rows)."""
    if "membership" not in run.t.get("families", {}):
        return []
    c = settings(run.cfg)
    d = os.path.join(run.out, FOLDER); os.makedirs(d, exist_ok=True)
    made = []

    def add(name, rows, desc):
        lab, note = maturity.of_export(name)
        made.append({"file": name, "maturity": lab, "maturity_note": note, "rows": rows, "description": desc})

    def put(df, name, desc):
        lab, note = maturity.of_export(name)
        write_tsv(df, os.path.join(d, name), run.header(desc) + [f"maturity: {lab} {note}"])
        add(name, len(df), desc)

    M = run.t["families"]["membership"]
    F = run.t["families"]["families"]
    fish = M.individual.astype(str).tolist()
    sizes = dict(zip(F.family.astype(str), F.n.astype(int))) if len(F) else {}
    links = run.t.get("network", {}).get("links")
    CC = components(links, sizes, c["cc_min_family_size"])
    parents, P, Lk = pedigree(M, links, c["junction_model"])
    COV, pop_col = covariates(run, CC, parents, c)
    sex = dict(zip(COV.fish_id, COV.sex))
    with_par = str(c["fam_parents"]) == "ids"
    FAM = fam_table(M, parents, sex, with_par)
    with open(os.path.join(d, "broodlink.fam"), "w", encoding="utf-8", newline="\n") as fh:
        # one comment line: the caution travels with the file. Programs that do not skip '#' lines need it removed (grep -v '^#').
        if c["fam_comment_line"]:                              # exports.fam_comment_line: false leaves it out (programs that do not skip '#' lines, such as PLINK 1.9)
            fh.write(f"# {maturity.NOT_CORRECT} BroodLink {__version__}: parent columns (3, 4: " + ("placeholder parent IDs, exports.fam_parents: ids" if with_par else "0 for every fish, exports.fam_parents: none") +
                     f") and sex (column 5). {maturity.of_export('broodlink.fam')[1]}\n")
        FAM.to_csv(fh, sep=" ", header=False, index=False, lineterminator="\n")
    add("broodlink.fam", len(FAM), ("PLINK .fam with one comment line (starting with #) before the rows (exports.fam_comment_line: false leaves it out); " if c["fam_comment_line"] else
                                    f"PLINK .fam without the caution line (exports.fam_comment_line: false); the caution still applies: {maturity.NOT_CORRECT}; ") + "no column header: FID (family, or S_<fish ID> for a fish in no family), IID (fish ID), two parent columns, sex (1 male, 2 female, 0 unknown), phenotype (-9 = missing). " +
        ("Parent columns: the placeholder parent IDs of pedigree_parents.tsv (exports.fam_parents: ids). The parents are not rows of the file, so PLINK counts only the fish in no family as founders: add --nonfounders to frequency and Hardy-Weinberg commands. The two columns are slots, not sexes." if with_par else
         "Parent columns: 0 for every fish (exports.fam_parents: none), so that every fish is a founder for PLINK; the placeholder parent IDs are in pedigree_parents.tsv and in the parent_slot columns of covariates.tsv (exports.fam_parents: ids writes them here). A parent shared by two families cannot be seen by PLINK in any case, because PLINK looks for a parent inside the family ID (FID)."))
    put(P, "pedigree_parents.tsv", "Every placeholder parent ID (the parent_slot columns of covariates.tsv and components.tsv; the parent columns of broodlink.fam with exports.fam_parents: ids): kind, parental slot, families, offspring fish. All parents are unsampled and inferred from the families and the supported links; their sex is unknown.")
    put(Lk, "pedigree_links.tsv", f"Every supported link between two families and whether it is written as one shared parent in pedigree_parents.tsv and the parent_slot columns (as_shared_parent; exports.junction_model: {c['junction_model']}).")
    nodes = run.t.get("network", {}).get("nodes")
    nmap = dict(zip(nodes.family.astype(str), nodes.component.astype(int))) if nodes is not None and len(nodes) else {}
    ccm = CC.set_index("family") if len(CC) else None
    FT = pd.DataFrame({"family": list(sizes), "n_fish": [sizes[f] for f in sizes],
                       "cc": [ccm.cc.get(f, "none") if ccm is not None else "none" for f in sizes],
                       "cc_n_families": [int(ccm.cc_n_families.get(f, 0)) if ccm is not None else 0 for f in sizes],
                       "cc_n_fish": [int(ccm.cc_n_fish.get(f, 0)) if ccm is not None else 0 for f in sizes],
                       "network_component": [f"N{nmap[f]}" if f in nmap else "none" for f in sizes],
                       "parent_slot_1": [parents[f][0] for f in sizes], "parent_slot_2": [parents[f][1] for f in sizes]})
    put(FT, "components.tsv", f"One row per family: pedigree component (cc: families joined by nominated links that were not rejected, between families of at least {c['cc_min_family_size']} fish; CC1 holds the most families, ties by the sorted family names compared as text), the network component of step 05 (N<number>: every kept link, any family size) and the two parent IDs.")
    put(COV, "covariates.tsv", "One row per fish of the analysis set: FID, family, family size, membership class, pedigree component (cc), network component, parent IDs, population"
        + (f" (column '{pop_col}' of --samples)" if pop_col else " (not supplied: add a column population to --samples)") + ", sex, batch, record_<column> (columns tag, sire, dam, father, mother of --samples when present: records carried as they are, [EXPERIMENTAL], used by no step), depth, call rate per marker class, QC flags, membership of the unrelated subset.")
    R = run.t.get("relatedness", {}).get("pairs")
    if R is not None and len(R):
        K = kinship_matrix(R, fish)
        K.insert(0, "fish_id", fish)
        put(K, "kinship_theta_matrix.tsv", "Fish x fish kinship (theta) of step 01, rows and columns in the order of covariates.tsv. Diagonal 0.5 (a non-inbred individual with itself; inbreeding is not estimated). A pair absent from the relatedness table is empty. A relationship matrix on the scale of a GRM is 2 x theta.")
    grm = run.get_grm() if hasattr(run, "get_grm") else {}
    order = run.t.get("concordance", {}).get("grm_order")
    T9 = run.t.get("concordance", {}).get("summary")
    if grm and order is not None and len(order):
        oid = order.individual.astype(str).tolist(); fidm = dict(zip(FAM.IID, FAM.FID))
        nm = dict(zip(T9.grm_key.astype(str), T9.n_markers)) if T9 is not None and "grm_key" in T9 else {}
        for k, Kc in grm.items():
            if Kc.shape[0] != len(oid):
                continue
            cnt = nm.get(k)
            cnt = None if cnt is None or pd.isna(cnt) else int(cnt)
            if cnt is None:
                run.note(f"exports: the number of markers of the GRM of class {k} is not in the table of step 09: the marker column of grm_{_safe(k)}.grm.gz is NA (not 0)")
            n = write_gcta(np.asarray(Kc, float), oid, fidm, cnt, os.path.join(d, f"grm_{_safe(k)}"))
            add(f"grm_{_safe(k)}.grm.gz", n * (n + 1) // 2, f"GRM of marker class {k} (VanRaden; step 09) in the text format of GCTA: row index, column index, number of markers of the class" + ("" if cnt is not None else " (NA: the count is not in the table of step 09)") + f", value; lower triangle with the diagonal; indices follow grm_{_safe(k)}.grm.id (FID, IID).")
    # ---- features: karyotypes and arrangement-tag variants
    W = run.t.get("haplotypes", {}).get("genotypes_all")            # every interval; used_in_tests says which ones the comparisons use
    W = run.t.get("haplotypes", {}).get("genotypes") if W is None else W
    feat_long, feat_ann, ids_all, G_all = [], [], [], []
    if W is not None and W.shape[1] >= 2:
        W = W.set_index(W.individual.astype(str)).reindex(fish).fillna(-1)
        W["individual"] = fish
        II = run.t["haplotypes"].get("interval_info_all"); II = run.t["haplotypes"].get("interval_info") if II is None else II
        SEL = run.t["haplotypes"].get("selection")
        sel = {str(a): (u, y) for a, u, y in zip(SEL.interval, SEL.used_in_tests, SEL.why)} if SEL is not None and len(SEL) else {}
        info = {str(r.interval): {"source": r.source, "tier": r.tier, "markers": r.markers, "used": sel.get(str(r.interval), ("", ""))} for r in II.itertuples()} if II is not None else {}
        KL, KA = karyotype_features(W, run.t["haplotypes"].get("per_individual"), info, run.interval_coords(), c)
        feat_long.append(KL); feat_ann.append(KA)
        names = [x for x in W.columns if x != "individual"]
        ids_all += names; G_all.append(W[names].to_numpy(int).T.astype(np.int8))
        n = write_karyotype_vcf(os.path.join(d, "inversion_karyotypes.vcf"), W, KA, KL, c, getattr(run, "genome", None))
        add("inversion_karyotypes.vcf", n, f"VCF 4.2, one record per structural-haplotype interval with coordinates ({len(names) - n} without coordinates left out): POS = the base before the interval (BED start), END, REF N, ALT <CLASS2>, INFO FEATURE=STRUCTURAL_HAPLOTYPE, ##contig lines (with lengths when --genome is given), GT = copies of the class-2 arrangement ({c['class_2_label']}), PP = posterior of the assigned class. The class labels imply no orientation and no ancestral state.")
    tags = run.t.get("haplotypes", {}).get("tags")
    sv = [m for m in getattr(run, "sets", []) if m.klass in ("DEL", "DUP")]
    TL, TA, tids, TG = tag_features(tags, sv, fish, c)
    if len(tids):
        feat_long.append(TL); feat_ann.append(TA); ids_all += tids; G_all.append(TG)
        n = write_tag_vcf(os.path.join(d, "arrangement_tag_variants.vcf"), fish, TA, tids, TG, getattr(run, "genome", None))
        add("arrangement_tag_variants.vcf", n, "VCF 4.2 of the arrangement-tag deletions / duplications with the genotypes of the SV input; INFO INTERVAL, TAGGED (arrangement class with the higher carrier frequency), TAGSTRENGTH.")
    elif tags is not None and len(tags) and not sv:
        run.note("exports: the arrangement-tag variants have no genotypes in this call (no SV input was read): arrangement_tag_variants.vcf was not written")
    if feat_long:
        LONG = pd.concat(feat_long, ignore_index=True); ANN = pd.concat(feat_ann, ignore_index=True)
        put(LONG, "features_long.tsv", "One row per fish and feature (structural-haplotype karyotypes, level inversion; arrangement-tag variants, level variant): value (copies of the counted allele: 0, 1, 2; empty when missing), value_type, quality (posterior of the karyotype class when estimated), state (CALLED, LOW_SIGNAL, NOT_TESTABLE), reason for a missing value, estimator. A missing value is never 0. The value is a dosage of an allele, not a copy number.")
        put(ANN, "feature_annotation.tsv", f"One row per feature: coordinates (start 0-based, end exclusive), the interval that holds it, type, source, tier, tagged arrangement and tag strength, and the allele counted by the value. Arrangement labels: class 0 = {c['class_0_label']}, class 2 = {c['class_2_label']} (labels of the two homokaryotype classes; no orientation or ancestral state).")
        G = np.vstack(G_all); level_of = dict(zip(ANN.feature_id, ANN.feature_level))
        fam = np.array([f if f != "unassigned" else "" for f in COV.family], object)
        groups = {"cohort": np.array(["cohort"] * len(fish), object)}
        if pop_col:
            groups["population"] = np.array([x if x != "not_supplied" else "" for x in COV.population], object)
        groups["cc"] = np.array([x if x != "none" else "" for x in COV.cc], object)
        groups["family"] = fam
        FR, st = group_frequencies(G, ids_all, level_of, groups, int(c["min_called_per_group"]))
        put(FR, "frequencies_by_group.tsv", f"Per feature and group (cohort, population when supplied, pedigree component cc, family): fish in the group, fish with a genotype, genotype counts, frequency of the counted allele (class-2 arrangement or ALT) and state: fixed_0, fixed_2, segregating, or NOT_TESTABLE when fewer than {c['min_called_per_group']} fish of the group have a genotype (the frequency is then empty). 'Fixed' describes the sampled fish of the group only.")
        FX = fixed_differences(st, ids_all, level_of)
        put(FX, "fixed_differences.tsv", "Features fixed for class 0 (or REF) in one group and for class 2 (or ALT) in another group of the same level, both groups testable. Groups are families, pedigree components or populations of sampled fish; a difference may reflect the parents represented in them.")
    add("EXPORT_MANIFEST.tsv", len(made) + 1, "Files of this folder with their maturity label: [TESTED] = unit tests and a known-answer or control pass; [EXPERIMENTAL] = runs, not validated against an independent answer; [METHOD NOT YET CORRECT] = known or suspected wrong method.")
    write_tsv(pd.DataFrame(made, columns=["file", "maturity", "maturity_note", "rows", "description"]), os.path.join(d, "EXPORT_MANIFEST.tsv"), run.header(made[-1]["description"]))
    for w in maturity.warnings():                              # printed at run time and repeated in the run report
        run.notes.append("WARNING: " + w); log("WARNING: " + w)
    with open(os.path.join(d, "README.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"BroodLink {__version__} - exports for association, QTL and breeding programs\n{families.HEADER}\n\n"
                 "Identifiers are those of the run: fish IDs as in the inputs, family IDs of step 02 (F<number>; S_<fish ID> for a fish in no family),\n"
                 "pedigree components CC<number>, interval names of step 06, variant IDs of the SV input.\n"
                 "Coordinates: feature_annotation.tsv is 0-based, half-open; the VCF files are 1-based with END inclusive.\n"
                 "Missing values are never 0: see the columns state and reason of features_long.tsv.\n"
                 "The parents of broodlink.fam are unsampled, inferred individuals; the father and mother columns are two parental slots, not sexes.\n\n")
        fh.write("Maturity labels: [TESTED] = unit tests and a known-answer or control pass; [EXPERIMENTAL] = runs, not validated against an independent answer;\n"
                 "[METHOD NOT YET CORRECT] = known or suspected wrong method.\n" + "".join(f"CAUTION {w}\n" for w in maturity.warnings()) + "\n")
        for m in made:
            fh.write(f"{m['file']}\n  {m['maturity']} {m['maturity_note']}\n  {m['description']}\n  rows: {m['rows']}\n\n")
    detail(f"exports/ ({len(made)} files: .fam, covariates, kinship, karyotype VCF, long feature table, frequencies per group)")
    return made
