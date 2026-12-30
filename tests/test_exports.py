"""Exports for association / QTL / breeding programs (folder exports/), and intervals that carry a
name instead of chrom:start-end. Unit tests on small hand-made tables, then one run of the
synthetic cohort with named intervals (A1 to A4)."""
import gzip
import os

import numpy as np
import pandas as pd
import pytest

from conftest import DATA, main, read, summary
from broodlink import exports, maturity


def _links(rows):
    return pd.DataFrame(rows, columns=["unit_a", "unit_b", "min_n", "status"])


def _members(sizes):
    rows = [{"individual": f"{f}_{i}", "unit": f, "family": f, "membership": "core", "family_size": n} for f, n in sizes.items() for i in range(n)]
    rows.append({"individual": "LONE", "unit": "S_LONE", "family": "unassigned", "membership": "unassigned", "family_size": 1})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- components
def test_components_numbering_and_filters():
    sizes = {"F1": 5, "F2": 4, "F3": 4, "F10": 4, "F12": 3, "F5": 4, "F6": 2, "F7": 4, "F8": 4}
    L = _links([("F1", "F2", 4, "supported"), ("F2", "F3", 4, "Gate-1 only"),      # three families
                ("F10", "F12", 3, "provisional"),                                  # two families, name F10
                ("F5", "F7", 4, "supported"),                                      # two families, name F5
                ("F6", "F8", 2, "provisional"),                                    # below the minimum size
                ("F7", "F8", 4, "rejected")])                                      # rejected: no edge
    C = exports.components(L, sizes, 3).set_index("family")
    assert C.cc.to_dict() == {"F1": "CC1", "F2": "CC1", "F3": "CC1", "F10": "CC2", "F12": "CC2", "F5": "CC3", "F7": "CC3"}
    assert C.cc_n_fish["F1"] == 13 and C.cc_n_families["F10"] == 2
    assert "F6" not in C.index and "F8" not in C.index
    # with the minimum size 2 the small link joins, and F8 is still not tied to F7 through the rejected link
    C2 = exports.components(L, sizes, 2).set_index("family")
    assert C2.cc["F6"] == C2.cc["F8"] != C2.cc["F7"]
    assert len(exports.components(L.iloc[:0], sizes, 3)) == 0


# --------------------------------------------------------------------------- pedigree
def test_pedigree_unresolved_and_same():
    M = _members({"F1": 4, "F2": 4, "F3": 4, "F4": 4, "F5": 4, "F6": 3})
    L = _links([("F1", "F2", 4, "supported"), ("F2", "F3", 4, "supported"),        # F2 is a junction
                ("F4", "F5", 4, "supported"),                                      # a single link
                ("F5", "F6", 3, "Gate-1 only")])                                   # not supported: never a shared parent
    par, P, Lk = exports.pedigree(M, L, "unresolved")
    assert par["F4"][0] == par["F5"][0] == "SP_F4xF5" and par["F4"][1] == "F4_P2" and par["F5"][1] == "F5_P2"
    assert par["F2"] == ("F2_P1", "F2_P2") and par["F1"] == ("F1_P1", "F1_P2") and par["F6"] == ("F6_P1", "F6_P2")
    k = Lk.set_index("link")
    assert bool(k.as_shared_parent["F4xF5"]) and not k.as_shared_parent["F1xF2"] and not k.as_shared_parent["F2xF3"]
    assert "F2" in k.reason["F1xF2"] and "not resolved" in k.reason["F1xF2"]
    assert set(P.parent_id) == {x for p in par.values() for x in p}
    assert (P.sex == "unknown").all() and not P.sampled.any()
    par, P, Lk = exports.pedigree(M, L, "same")
    assert par["F1"][0] == par["F2"][0] == par["F3"][0] == "J_F2"
    assert Lk.as_shared_parent.all() and "candidate, not tested" in Lk.set_index("link").reason["F1xF2"]
    assert int(P.set_index("parent_id").n_offspring_fish["J_F2"]) == 12
    F = exports.fam_table(M, par, {"F1_0": "M", "F1_1": "female"})
    assert list(F.columns) == ["FID", "IID", "PAT", "MAT", "SEX", "PHENO"] and len(F) == len(M)
    assert (F.PAT == "0").all() and (F.MAT == "0").all()                    # default: no parent column, every fish a founder for PLINK
    F2 = exports.fam_table(M, par, {}, write_parents=True).set_index("IID")
    assert (F2.PAT["F1_0"], F2.MAT["F1_0"]) == par["F1"] and (F2.PAT["LONE"], F2.MAT["LONE"]) == ("0", "0")
    r = F.set_index("IID")
    assert tuple(r.loc["LONE"]) == ("S_LONE", "0", "0", 0, -9)
    assert r.SEX["F1_0"] == 1 and r.SEX["F1_1"] == 2 and r.SEX["F1_2"] == 0


def test_pedigree_shared_parent_keeps_one_slot_and_two_parents_at_most():
    # chain of two junctions: F1-F2, F2-F3, F3-F4. With 'same', links meeting at a junction merge: one parent for all four.
    M = _members({"F1": 4, "F2": 4, "F3": 4, "F4": 4, "F5": 4, "F6": 4, "F7": 4, "F8": 4})
    L = _links([("F1", "F2", 4, "supported"), ("F2", "F3", 4, "supported"), ("F3", "F4", 4, "supported")])
    par, P, Lk = exports.pedigree(M, L, "same")
    assert len({par[f][0] for f in ("F1", "F2", "F3", "F4")}) == 1
    # every shared parent sits in the same column in all of its families, and no family has more than two parents
    for pid, fams in zip(P.parent_id, P.families):
        cols = {par[f].index(pid) for f in fams.split(",")}
        assert len(cols) == 1
    assert all(len(set(p)) == 2 for p in par.values())


# --------------------------------------------------------------------------- features
def test_missing_karyotypes_are_never_zero():
    W = pd.DataFrame({"individual": ["a", "b", "c", "d"], "A1": [0, 2, -1, -1], "A2": [1, -1, 2, 0]})
    calls = pd.DataFrame({"interval": ["A1"] * 3, "markers": ["SNPs"] * 3, "individual": ["a", "b", "c"], "genotype": [0, 2, -1], "posterior": [0.99, 1.0, 0.6]})
    info = {"A1": {"source": "supplied interval, genotyped by local PCA", "tier": "candidate", "markers": "SNPs"},
            "A2": {"source": "supplied genotypes (--haplotypes)", "tier": "", "markers": "supplied"}}
    c = exports.settings({"network": {"figure_min_family_size": 3}, "exports": {"class_2_label": "INV", "class_0_label": "STD"}})
    L, A = exports.karyotype_features(W, calls, info, {"A1": ("chr1", 100, 900)}, c)
    k = L.set_index(["feature_id", "fish_id"])
    assert k.state[("A1", "c")] == "LOW_SIGNAL" and np.isnan(k.value[("A1", "c")]) and k.quality[("A1", "c")] == 0.6
    assert k.state[("A1", "d")] == "NOT_TESTABLE" and np.isnan(k.value[("A1", "d")])
    assert k.state[("A2", "b")] == "NOT_TESTABLE" and k.reason[("A2", "b")] != ""
    assert k.value[("A2", "d")] == 0 and k.state[("A2", "d")] == "CALLED"
    assert (L.state == "CALLED").sum() == 5 and L.value.notna().sum() == 5
    a = A.set_index("feature_id")
    assert (a.start["A1"], a.end["A1"], a.allele_counted["A1"]) == (100, 900, "INV") and a.chrom["A2"] == ""


def test_group_frequencies_and_fixed_differences():
    #            g1 g1 g1 g2 g2 g2 g3 g3
    G = np.array([[0, 0, 0, 2, 2, 2, 1, -1],        # fixed difference g1 / g2
                  [0, 0, -1, 2, 2, -1, 0, 0],       # two called per group only: not testable at 3
                  [0, 1, 2, 2, 2, 2, 0, 0]], np.int8)
    lab = np.array(["g1"] * 3 + ["g2"] * 3 + ["", ""], object)
    lv = {"x": "inversion", "y": "variant", "z": "variant"}
    F, st = exports.group_frequencies(G, ["x", "y", "z"], lv, {"cohort": np.array(["cohort"] * 8, object), "family": lab}, 3)
    f = F.set_index(["feature_id", "group_level", "group"])
    assert f.state[("x", "family", "g1")] == "fixed_0" and f.state[("x", "family", "g2")] == "fixed_2"
    assert f.state[("y", "family", "g1")] == "NOT_TESTABLE" and f.n_called[("y", "family", "g1")] == 2
    assert np.isnan(f.frequency[("y", "family", "g1")])                      # no frequency from fewer fish than the group needs
    assert (F.frequency.isna() == (F.state == "NOT_TESTABLE")).all()
    assert f.state[("z", "family", "g1")] == "segregating" and f.frequency[("z", "family", "g1")] == 0.5
    assert f.n_fish[("x", "cohort", "cohort")] == 8 and f.n_called[("x", "cohort", "cohort")] == 7
    assert np.isclose(f.frequency[("x", "cohort", "cohort")], 7 / 14)
    X = exports.fixed_differences(st, ["x", "y", "z"], lv)
    assert len(X) == 1 and tuple(X.iloc[0][["feature_id", "group_a", "group_b", "fixed_in_a", "fixed_in_b"]]) == ("x", "g1", "g2", "fixed_0", "fixed_2")
    F2, st2 = exports.group_frequencies(G, ["x", "y", "z"], lv, {"family": lab}, 2)       # at 2 called fish the second feature counts
    assert set(exports.fixed_differences(st2, ["x", "y", "z"], lv).feature_id) == {"x", "y"}


def test_kinship_matrix_and_gcta_files(tmp_path):
    R = pd.DataFrame({"id1": ["a", "a"], "id2": ["b", "c"], "theta": [0.25, 0.0]})
    K = exports.kinship_matrix(R, ["a", "b", "c"])
    assert K.loc["a", "b"] == K.loc["b", "a"] == 0.25 and K.loc["a", "a"] == 0.5 and np.isnan(K.loc["b", "c"])
    M = np.array([[1.0, 0.5, np.nan], [0.5, 0.9, np.nan], [np.nan, np.nan, np.nan]])
    n = exports.write_gcta(M, ["a", "b", "c"], {"a": "F1", "b": "F1"}, 77, str(tmp_path / "g"))
    assert n == 2
    assert open(tmp_path / "g.grm.id").read().split() == ["F1", "a", "F1", "b"]
    rows = [l.split("\t") for l in gzip.open(tmp_path / "g.grm.gz", "rt").read().strip().split("\n")]
    assert [r[:3] for r in rows] == [["1", "1", "77"], ["2", "1", "77"], ["2", "2", "77"]] and float(rows[1][3]) == 0.5
    exports.write_gcta(M, ["a", "b", "c"], {}, None, str(tmp_path / "h"))    # marker count not known: NA, never 0
    assert {l.split("\t")[2] for l in gzip.open(tmp_path / "h.grm.gz", "rt").read().strip().split("\n")} == {"NA"}


# --------------------------------------------------------------------------- one run with named intervals
@pytest.fixture(scope="module")
def named_run(tmp_path_factory, quick_cfg):
    """Relatedness table, SNPs, SV calls, gene models and four intervals named A1 to A4 (not chrom:start-end)."""
    d = tmp_path_factory.mktemp("named")
    bed = d / "named.bed"
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(DATA, "inversions.bed")) if l.strip()]
    bed.write_text("".join(f"{r[0]}\t{r[1]}\t{r[2]}\tA{i + 1}\n" for i, r in enumerate(rows)), encoding="utf-8")
    args = ["--relatedness", os.path.join(DATA, "relatedness.tsv"), "--bisnp", os.path.join(DATA, "snps.beagle.gz"), "--gt", os.path.join(DATA, "sv.vcf.gz"),
            "--inversions", str(bed), "--samples", os.path.join(DATA, "samples.tsv"), "--depth", os.path.join(DATA, "depth.tsv"),
            "--genes", os.path.join(DATA, "genes.gff3"), "--config", quick_cfg, "--no-inversion-scan", "--quiet", "--use-tier", "all"]
    out = str(d / "out")
    main(["run", *args, "--out", out, "--no-figures"])
    return out, args, rows


def test_named_intervals_keep_their_coordinates(named_run):
    """An interval named A1 is used by the PCR-marker step and the gene table as the interval
    named chrom:start-end is (both read the coordinates of step 06, not the name)."""
    out, _a, rows = named_run
    W = read(out, "06_structural_haplotypes/structural_haplotype_genotypes.tsv")
    assert list(W.columns[1:]) == ["A1", "A2", "A3", "A4"]
    s = summary(out, "10_pcr_markers")["summary"]
    assert s["ran"] and s["n_intervals"] == 4 and s["n_intervals_with_marker"] == 4, s
    P = read(out, "10_pcr_markers/pcr_markers_per_interval.tsv").set_index("interval")
    assert int(P.interval_start["A1"]) == int(rows[0][1]) and int(P.interval_end["A1"]) == int(rows[0][2])
    Gn = read(out, "07_barcode/barcode_interval_genes.tsv")
    assert len(Gn) > 0 and set(Gn.interval) <= {"A1", "A2", "A3", "A4"}


def test_exports_of_a_run(named_run, truth):
    out, _a, rows = named_run
    d = os.path.join(out, "exports")
    man = read(out, "exports/EXPORT_MANIFEST.tsv")
    for f in man.file:
        assert os.path.getsize(os.path.join(d, f)) > 0, f
    need = {"broodlink.fam", "pedigree_parents.tsv", "pedigree_links.tsv", "components.tsv", "covariates.tsv", "kinship_theta_matrix.tsv",
            "inversion_karyotypes.vcf", "arrangement_tag_variants.vcf", "features_long.tsv", "feature_annotation.tsv", "frequencies_by_group.tsv",
            "fixed_differences.tsv", "grm_DEL.grm.gz"}
    assert need <= set(man.file), need - set(man.file)
    M = read(out, "02_families/family_membership.tsv")
    # .fam: one row per fish, six columns, the family of step 02, the fish IDs of the inputs
    fam = pd.read_csv(os.path.join(d, "broodlink.fam"), sep=" ", header=None, dtype=str, comment="#")
    assert fam.shape == (len(M), 6) and set(fam[1]) == set(M.individual) and dict(zip(fam[1], fam[0])) == dict(zip(M.individual, M.unit))
    lone = fam[fam[0].str.startswith("S_")]
    assert len(lone) and (lone[2] == "0").all() and (lone[3] == "0").all()
    assert set(fam[4]) <= {"0", "1", "2"} and (fam[5] == "-9").all()
    assert (fam[2] == "0").all() and (fam[3] == "0").all()                  # default exports.fam_parents: none
    sex = dict(zip(pd.read_csv(os.path.join(DATA, "samples.tsv"), sep="\t", dtype=str).id, pd.read_csv(os.path.join(DATA, "samples.tsv"), sep="\t", dtype=str).sex))
    assert all({"M": "1", "F": "2"}.get(sex[i], "0") == s for i, s in zip(fam[1], fam[4]))
    # the placeholder pedigree is in the tables: full sibs share both parents, every parent ID is described,
    # a shared parent links exactly the families of its link
    C0 = read(out, "exports/covariates.tsv")
    infam = C0[C0.family != "unassigned"]
    assert infam.groupby("family").apply(lambda g: g[["parent_slot_1", "parent_slot_2"]].drop_duplicates().shape[0]).eq(1).all()
    assert (C0[C0.family == "unassigned"][["parent_slot_1", "parent_slot_2"]].astype(str) == "0").all().all()
    P = read(out, "exports/pedigree_parents.tsv")
    assert set(infam.parent_slot_1) | set(infam.parent_slot_2) <= set(P.parent_id)
    Lk = read(out, "exports/pedigree_links.tsv")
    net = read(out, "05_network/network_links.tsv")
    assert len(Lk) == int((net.status == "supported").sum())
    for r in Lk[Lk.as_shared_parent].itertuples():
        kids = set(infam[(infam.parent_slot_1 == r.parent_id) | (infam.parent_slot_2 == r.parent_id)].family)
        assert kids == {r.family_a, r.family_b}
    # covariates: one row per fish, in the order of the kinship matrix; components agree with components.tsv
    C = read(out, "exports/covariates.tsv").rename(columns={"fish_id": "individual"})
    assert len(C) == len(M) and {"FID", "family", "cc", "network_component", "population", "sex", "batch", "depth_mask", "qc_flags", "in_unrelated_subset"} <= set(C.columns)
    assert (C.population == "cohort").all()                                 # column 'group' of the sample table
    K = pd.read_csv(os.path.join(d, "kinship_theta_matrix.tsv"), sep="\t", comment="#", index_col=0)
    assert list(K.index) == list(K.columns) == list(C.individual.astype(str)) and np.allclose(np.diag(K), 0.5)
    R = read(out, "01_relatedness/relatedness_pairs.tsv").iloc[5]
    assert np.isclose(K.loc[str(R.id1), str(R.id2)], R.theta) and np.isclose(K.loc[str(R.id2), str(R.id1)], R.theta)
    CT = read(out, "exports/components.tsv")
    assert dict(zip(C.family, C.cc)).items() >= {(f, c) for f, c in zip(CT.family, CT.cc)}
    assert (C[C.family == "unassigned"].cc == "none").all()
    # karyotype VCF: POS is the base before the interval (the BED start), genotypes equal the matrix of step 06
    from broodlink.io import read_vcf
    ms = read_vcf(os.path.join(d, "inversion_karyotypes.vcf"), "vcf")[0]
    W = read(out, "06_structural_haplotypes/structural_haplotype_genotypes.tsv").set_index("individual")
    assert list(ms.ids) == ["A1", "A2", "A3", "A4"] and list(ms.pos) == [int(r[1]) for r in rows] and list(ms.end) == [int(r[2]) for r in rows]
    assert ms.samples == [str(x) for x in W.index]
    for vcf in ("inversion_karyotypes.vcf", "arrangement_tag_variants.vcf"):
        txt = open(os.path.join(d, vcf), encoding="utf-8").read()
        recs = [l.split("\t") for l in txt.split("\n") if l and not l.startswith("#")]
        assert {f"##contig=<ID={x[0]}>" for x in recs} <= set(txt.split("\n")), vcf      # no --genome in this run: names without lengths
        assert "SVTYPE=STRUCTURAL_HAPLOTYPE" not in txt and all(x[3] == "N" for x in recs)
    assert "FEATURE=STRUCTURAL_HAPLOTYPE" in open(os.path.join(d, "inversion_karyotypes.vcf"), encoding="utf-8").read()
    assert (ms.G == W[["A1", "A2", "A3", "A4"]].to_numpy().T).all()
    # tag-variant VCF: the variants of step 06, with the genotypes of the SV input
    T = read(out, "06_structural_haplotypes/arrangement_tag_variants.tsv")
    tv = read_vcf(os.path.join(d, "arrangement_tag_variants.vcf"), "vcf")
    assert sum(m.n for m in tv) == len(T.drop_duplicates(["svtype", "chrom", "start", "variant_id"]))
    src = {m.klass: m for m in read_vcf(os.path.join(DATA, "sv.vcf.gz"), "gt")}
    m = tv[0]; s0 = src[m.klass]
    j = int(np.flatnonzero(s0.ids == m.ids[0])[0])
    assert s0.pos[j] == m.pos[0] and s0.end[j] == m.end[0] and (s0.G[j][[s0.samples.index(x) for x in m.samples]] == m.G[0]).all()
    # long table and annotation: every fish x feature once, missing never 0, coordinates 0-based half-open
    L = read(out, "exports/features_long.tsv"); A = read(out, "exports/feature_annotation.tsv")
    assert list(L.columns) == exports.LONG_COLS and len(L) == len(M) * len(A) and not L.duplicated(["fish_id", "feature_id"]).any()
    assert set(L.state) <= {"CALLED", "LOW_SIGNAL", "NOT_TESTABLE"}
    assert L[L.state != "CALLED"].value.isna().all() and L[L.state == "CALLED"].value.isin([0, 1, 2]).all()
    assert (L[L.state != "CALLED"].reason.fillna("") != "").all()
    a = A.set_index("feature_id")
    assert (int(a.start["A1"]), int(a.end["A1"])) == (int(rows[0][1]), int(rows[0][2]))
    v = a[a.feature_level == "variant"].iloc[0]
    t = T[T.variant_id == v.name].iloc[0]
    assert int(v.start) == int(t.start) - 1 and int(v.end) == int(t.end) and v.inversion == t.interval
    # frequencies per group: cohort row equals a direct count; fixed differences are consistent with it
    FR = read(out, "exports/frequencies_by_group.tsv")
    assert {"cohort", "population", "cc", "family"} == set(FR.group_level)
    r = FR[(FR.feature_id == "A1") & (FR.group_level == "cohort")].iloc[0]
    g = W["A1"].to_numpy()
    assert (r.n_0, r.n_1, r.n_2) == ((g == 0).sum(), (g == 1).sum(), (g == 2).sum()) and np.isclose(r.frequency, g[g >= 0].sum() / (2 * (g >= 0).sum()))
    FX = read(out, "exports/fixed_differences.tsv")
    st = FR.set_index(["feature_id", "group_level", "group"]).state
    for x in FX.head(20).itertuples():
        assert {st[(x.feature_id, x.group_level, x.group_a)], st[(x.feature_id, x.group_level, x.group_b)]} == {"fixed_0", "fixed_2"}


def test_export_command_rewrites_the_same_files(named_run):
    out, args, _r = named_run
    d = os.path.join(out, "exports")
    keep = ["broodlink.fam", "covariates.tsv", "features_long.tsv", "frequencies_by_group.tsv", "inversion_karyotypes.vcf", "arrangement_tag_variants.vcf", "components.tsv"]
    before = {f: open(os.path.join(d, f), encoding="utf-8").read() for f in keep}
    for f in os.listdir(d):
        os.remove(os.path.join(d, f))
    main(["export", *args, "--out", out])
    for f in keep:
        assert open(os.path.join(d, f), encoding="utf-8").read() == before[f], f


# --------------------------------------------------------------------------- maturity labels
def test_maturity_table_is_complete_and_machine_readable(capsys):
    from broodlink.pipeline import STEPS
    T = maturity.table()
    assert set(T.maturity) <= set(maturity.LABELS) and (T.note != "").all()
    assert set(STEPS) <= set(T[T.kind == "step"].component)
    lab = dict(zip(T.component, T.maturity))
    for f in ("exports/broodlink.fam", "exports/pedigree_parents.tsv", "exports/pedigree_links.tsv", "exports/covariates.tsv", "exports/components.tsv", "exports.pedigree", "exports.sex"):
        assert lab[f] == "[METHOD NOT YET CORRECT]", f
    assert lab["families"] == "[EXPERIMENTAL]" and lab["haplotypes.scan"] == "[EXPERIMENTAL]" and lab["nomination"] == "[TESTED]"
    # author, 8 December: [METHOD NOT YET CORRECT] only on the pedigree inference and the sex attribution
    assert set(T.component[T.maturity == "[METHOD NOT YET CORRECT]"]) == {"exports", "exports.pedigree", "exports.sex", "exports/broodlink.fam", "exports/pedigree_parents.tsv",
                                                                         "exports/pedigree_links.tsv", "exports/covariates.tsv", "exports/components.tsv"}
    assert lab["barcode.junction"] == lab["network.latent_parents"] == lab["exports.records"] == "[EXPERIMENTAL]"
    note = dict(zip(T.component, T.note))
    assert all("breeder reuse; parentage not confirmed" in note[k] for k in ("barcode.junction", "network.latent_parents"))
    assert all("not used in the manuscript" in note[k] and "genetic only" in note[k] for k in ("exports.pedigree", "exports.sex", "exports/broodlink.fam", "exports/pedigree_parents.tsv"))
    assert maturity.of_table("barcode", "barcode").startswith("maturity: [EXPERIMENTAL] breeder reuse") and maturity.of_table("families", "families") is None
    assert not maturity.step_warnings("barcode") and not maturity.step_warnings("network")
    assert main(["maturity"]) == 0
    out = capsys.readouterr().out.strip().splitlines()
    assert out[0].split("\t") == ["component", "kind", "maturity", "note"] and len(out) == len(T) + 1
    from broodlink.cli import build_parser
    h = build_parser().format_help()
    assert "[METHOD NOT YET CORRECT]" in h and "sex attribution" in h and "[TESTED]" in h


def test_caution_travels_with_the_pedigree_and_sex_files(named_run, capsys):
    out, args, _r = named_run
    d = os.path.join(out, "exports")
    man = read(out, "exports/EXPORT_MANIFEST.tsv").set_index("file")
    assert set(man.maturity) <= set(maturity.LABELS) and man.maturity.notna().all() and (man.maturity_note.fillna("") != "").all()
    bad = ["broodlink.fam", "pedigree_parents.tsv", "pedigree_links.tsv", "covariates.tsv", "components.tsv"]
    assert set(man.index[man.maturity == "[METHOD NOT YET CORRECT]"]) == set(bad)
    for f in bad:
        head = [l for l in open(os.path.join(d, f), encoding="utf-8") if l.startswith("#")]
        assert any("[METHOD NOT YET CORRECT]" in l for l in head), f
    first = open(os.path.join(d, "broodlink.fam"), encoding="utf-8").readline()
    assert first.startswith("# [METHOD NOT YET CORRECT]") and "sex" in first and "parent" in first
    assert "sex" in man.maturity_note["covariates.tsv"]
    for f in ("features_long.tsv", "kinship_theta_matrix.tsv"):
        assert man.maturity[f] == "[TESTED]" and any("maturity: [TESTED]" in l for l in open(os.path.join(d, f), encoding="utf-8").read(3000).splitlines())
    assert "##broodlink_maturity=[EXPERIMENTAL]" in open(os.path.join(d, "inversion_karyotypes.vcf"), encoding="utf-8").read(2000)
    # every step records its label; the run lists all labels; the run report repeats the caution
    import json
    for folder in ("02_families", "05_network", "07_barcode"):
        j = json.load(open(os.path.join(out, folder, "summary.json"), encoding="utf-8"))
        assert j["maturity"] in maturity.LABELS and j["maturity_note"]
    M = read(out, "maturity.tsv")
    assert list(M.columns) == ["component", "kind", "maturity", "note"] and (M.maturity == "[METHOD NOT YET CORRECT]").sum() >= 7
    rep = open(os.path.join(out, "run_report.md"), encoding="utf-8").read()
    assert "[METHOD NOT YET CORRECT]" in rep and "sex attribution" in rep and "parent assignment" in rep
    # the junction rows of the barcode and the latent-parent labels carry the caution in their tables
    for f in ("07_barcode/shared_parent_barcode.tsv", "05_network/latent_parents.tsv", "tables/T06_latent_parents.tsv", "tables/T10_barcode.tsv"):
        head = [l for l in open(os.path.join(out, f), encoding="utf-8") if l.startswith("#")]
        assert any("maturity: [EXPERIMENTAL] breeder reuse; parentage not confirmed" in l for l in head), f
    assert "not used in the manuscript" in rep and "genetic only" in rep
    # tags and records in the sample table are carried into the covariates (and used by no step)
    S = pd.read_csv(os.path.join(DATA, "samples.tsv"), sep="\t", dtype=str)
    S["tag"] = ["PIT" + x[-3:] for x in S.id]; S["sire"] = "unknown"; S["dam"] = ["D" + x[-1] for x in S.id]
    smp = os.path.join(os.path.dirname(out), "samples_with_records.tsv"); S.to_csv(smp, sep="\t", index=False)
    a3 = list(args); a3[a3.index("--samples") + 1] = smp
    fam_before = open(os.path.join(d, "broodlink.fam"), encoding="utf-8").read()
    main(["export", *a3, "--out", out])
    C = read(out, "exports/covariates.tsv").set_index("fish_id")
    assert C.record_tag["IND007"] == "PIT007" and C.record_dam["IND012"] == "D2" and (C.record_sire == "unknown").all()
    assert open(os.path.join(d, "broodlink.fam"), encoding="utf-8").read() == fam_before
    assert json.load(open(os.path.join(out, "02_families", "summary.json"), encoding="utf-8"))["maturity"] == "[EXPERIMENTAL]"
    # the caution line of the .fam file can be left out (programs that do not skip comment lines)
    cfg = os.path.join(os.path.dirname(out), "no_comment.yaml")
    open(cfg, "w", encoding="utf-8").write(open(args[args.index("--config") + 1], encoding="utf-8").read() + "exports: {fam_comment_line: false}\n")
    a2 = list(args); a2[a2.index("--config") + 1] = cfg
    main(["export", *a2, "--out", out])
    lines = open(os.path.join(d, "broodlink.fam"), encoding="utf-8").read().splitlines()
    assert not any(l.startswith("#") for l in lines) and len(lines) == 80 and all(len(l.split(" ")) == 6 for l in lines)
    assert "without the caution line" in read(out, "exports/EXPORT_MANIFEST.tsv").set_index("file").description["broodlink.fam"]
    # a warning is printed whenever the files are written
    capsys.readouterr()
    main(["export", *args, "--out", out])
    printed = capsys.readouterr().out
    assert printed.count("WARNING: [METHOD NOT YET CORRECT]") == 2 and "sex attribution" in printed and "founders" in printed
