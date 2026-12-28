"""PCR markers on insertions: every way a VCF writes an insertion, the screen, the two assays, and the controls."""
import random
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from broodlink import pcr, pcr_insertions as pi
from broodlink.config import load_config
from broodlink.io import inserted_sequence, read_gt_matrix, read_insertions, read_vcf

needs_primer3 = pytest.mark.skipif(not pcr.HAVE_PRIMER3, reason="primer3-py not installed")
K = [0] * 10 + [1] * 12 + [2] * 10                               # arrangement classes of 32 individuals
GT = {0: "0/0", 1: "0/1", 2: "1/1"}


def rseq(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    d = tmp_path_factory.mktemp("ins")
    ref = rseq(40000, 5)
    with open(d / "r.fa", "w", newline="\n") as fh:
        fh.write(">c1\n" + "\n".join(ref[i:i + 60] for i in range(0, len(ref), 60)) + "\n")
    seqs = {k: rseq(n, 50 + n) for k, n in dict(alt=300, info=120, short=30, repl=90, unknown=150, unlinked=200, tiny=6, out=100).items()}

    def b(p):
        return ref[p - 1]
    rec = {}                                                     # id -> (pos, REF, ALT, INFO, genotypes)
    rec["alt"] = (3000, b(3000), b(3000) + seqs["alt"], "SVTYPE=INS;END=3000;SVLEN=300", K)
    rec["info"] = (6000, b(6000), "<INS>", f"SVTYPE=INS;END=6000;SVLEN=120;SVINSSEQ={seqs['info']}", [2 - x for x in K])     # on the other arrangement
    rec["short"] = (9000, b(9000), b(9000) + seqs["short"], ".", K)                                                       # small-variant record, no SVTYPE
    rec["repl"] = (12000, ref[11999:12007], b(12000) + seqs["repl"], "SVTYPE=INS;END=12007", K)                           # 7 reference bases replaced
    rec["unknown"] = (15000, b(15000), "<INS>", f"SVTYPE=INS;END=15000;LEFT_SVINSSEQ={seqs['unknown']};RIGHT_SVINSSEQ={rseq(140, 9)}", K)
    r = random.Random(1)
    rec["unlinked"] = (18000, b(18000), b(18000) + seqs["unlinked"], "SVTYPE=INS;END=18000", [r.choice((0, 1, 2)) for _ in K])    # NEG: unrelated to the arrangement
    rec["tiny"] = (21000, b(21000), b(21000) + seqs["tiny"], ".", K)                                                     # NEG: below the kept size
    rec["out"] = (36000, b(36000), b(36000) + seqs["out"], "SVTYPE=INS;END=36000", K)                                    # NEG: outside the interval
    s = [f"f{i}" for i in range(len(K))]
    lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(s)]
    lines += ["\t".join(["c1", str(p), k, a, x, ".", "PASS", q, "GT", *[GT[g] for g in G]]) for k, (p, a, x, q, G) in rec.items()]
    (d / "x.vcf").write_text("\n".join(lines) + "\n")
    return SimpleNamespace(d=d, ref=ref, seqs=seqs, rec=rec, samples=s)


def fake(world, reference=True, extra=None, sets=None):
    n = []
    W = pd.DataFrame({"individual": world.samples, "inv1": K})
    return SimpleNamespace(cfg=load_config(), sets=sets or read_vcf(str(world.d / "x.vcf"), "gt"), t={"haplotypes": {"genotypes": W}}, a=SimpleNamespace(primer_engine=None), insertions_extra=extra or {},
                           reference=pcr.Fasta(str(world.d / "r.fa")) if reference else None, note=n.append, interval_coords=lambda: {"inv1": ("c1", 1000, 30000)}, notes=n)


def test_every_vcf_form(world):
    q = {k[2]: v for k, v in read_insertions(str(world.d / "x.vcf")).items()}
    assert set(q) == set(world.rec) - {"tiny"}
    for k in ("alt", "info", "short", "repl"):
        assert q[k]["sequence"] == world.seqs[k] and q[k]["length"] == len(world.seqs[k])
    assert q["repl"]["replaced"] == 7 and q["alt"]["replaced"] == 0
    assert q["unknown"]["length"] is None and q["unknown"]["left"] == world.seqs["unknown"]
    assert inserted_sequence("A", "<DEL>", "SVTYPE=DEL;SVLEN=-500") is None and inserted_sequence("ACGTACGTACGTACG", "A", ".") is None
    s = {m.klass: m for m in read_vcf(str(world.d / "x.vcf"), "gt")}
    assert s["INS"].end[s["INS"].ids == "alt"][0] == 3000


def test_ins_without_END_spans_no_reference(tmp_path):
    p = tmp_path / "a.vcf"
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\nc\t100\ti\tA\t<INS>\t.\t.\tSVTYPE=INS;SVLEN=500\tGT\t0/1\n"
                 "c\t900\td\tA\t<DEL>\t.\t.\tSVTYPE=DEL;SVLEN=-500\tGT\t0/1\n")
    m = {x.klass: x for x in read_vcf(str(p), "gt")}
    assert m["INS"].end[0] == 100 and m["DEL"].end[0] == 1400


@needs_primer3
def test_POS_products_and_NEG_controls(world):
    run = fake(world)
    run.cfg["pcr"]["insertions"]["markers_per_interval"] = 9
    T, _ = pi.run_step(run)
    S, P = T["insertion_candidates"][0].set_index("variant_id"), T["insertion_primers"][0].set_index("variant_id")
    assert set(S.index) == {"alt", "info", "short", "repl", "unknown", "unlinked"}
    assert not S.loc["unlinked", "diagnostic"] and "unlinked" not in P.index
    assert S.loc["alt", "arrangement_with_insertion"] == "class 2" and S.loc["info", "arrangement_with_insertion"] == "class 0"
    assert {"alt", "info", "repl"} <= set(P.index), S.design_status.to_dict()
    for k in set(P.index) - {"unknown"}:                          # build both alleles and amplify them
        p, a = world.rec[k][:2]
        alt = world.ref[:p] + world.seqs[k] + world.ref[p - 1 + len(a):]
        r = P.loc[k]
        for allele, size in ((world.ref, r.product_without_insertion_bp), (alt, r.product_with_insertion_bp)):
            i, j = allele.find(r.forward_primer), allele.find(pcr.revcomp(r.reverse_primer))
            assert i >= 0 and j >= 0 and j + len(r.reverse_primer) - i == size, k
        assert r.check_in_silico_product_equals_design and r.check_primers_flank_breakpoint and r.check_primers_absent_from_inserted_sequence is True
    assert S.loc["short", "sizing"].startswith("sequencer") and S.loc["alt", "sizing"] == "agarose gel"


@needs_primer3
def test_partly_assembled_insertion_is_a_presence_assay(world):
    run = fake(world)
    run.cfg["pcr"]["insertions"]["markers_per_interval"] = 9
    P = pi.run_step(run)[0]["insertion_primers"][0].set_index("variant_id")
    r = P.loc["unknown"]
    assert r.assay == "presence" and r.product_without_insertion_bp == 0 and np.isnan(r.inserted_bp)
    a, b = r.forward_primer, pcr.revcomp(r.reverse_primer)
    left, right = world.ref[:15000] + world.seqs["unknown"], rseq(140, 9) + world.ref[15000:]
    allele = left if a in left and b in left else right
    assert (a in world.ref) != (b in world.ref) and allele.find(b) + len(b) - allele.find(a) == r.product_with_insertion_bp


def test_no_reference_no_primer_and_matrix_with_extra_vcf(world):
    T, s = pi.run_step(fake(world, reference=False))
    S = T["insertion_candidates"][0]
    assert not s["n_primer_pairs"] and s["n_diagnostic"] == 5 and S[S.diagnostic.astype(bool)].design_status.str.startswith("NOT_ASSESSED").all()
    p = world.d / "m.INS.tsv"                                     # genotypes as a matrix: sequence from another VCF
    pd.DataFrame([dict(CHROM="c1", POS=v[0], ID=k, SVTYPE="INS", **dict(zip(world.samples, v[4]))) for k, v in world.rec.items() if "SVTYPE" in v[3]]).to_csv(p, sep="\t", index=False)
    m = read_gt_matrix(str(p), "gt")
    assert not pi.run_step(fake(world, sets=m))[1]["ran"]
    S = pi.run_step(fake(world, sets=m, extra=read_insertions(str(world.d / "x.vcf"))))[0]["insertion_candidates"][0]
    assert set(S.variant_id) == {"alt", "info", "repl", "unknown", "unlinked"}


@needs_primer3
def test_component_panel_primers(world):
    from broodlink import breeding
    ref = world.ref[:20000] + "CA" * 15 + world.ref[20000:]
    (world.d / "s.fa").write_text(">c1\n" + ref + "\n")
    fa, cfg = pcr.Fasta(str(world.d / "s.fa")), load_config()
    ssr = breeding.microsatellite(ref[19950:20090], cfg["breeding"]["ssr_min_units"])

    def m(klass, pos, end):
        return SimpleNamespace(chrom="c1", pos_1based=pos, end=end, marker_class=klass)
    x = breeding.primers(m("SNP_INDEL", 20001, 20001), 19950, ssr, None, fa, cfg)
    assert x["primer_state"] == "COMPUTED"
    i, j = ref.find(x["forward_primer"]) + len(x["forward_primer"]), ref.find(pcr.revcomp(x["reverse_primer"]))
    assert i <= 20000 and j >= 20030                              # both primers outside the whole repeat
    d = breeding.primers(m("DEL", 5000, 5400), 0, None, None, fa, cfg)
    assert d["product_reference_bp"] - d["product_alternative_bp"] == 400
    q = read_insertions(str(world.d / "x.vcf"))[("c1", 3000, "alt")]
    n = breeding.primers(m("INS", 3000, 3000), 0, None, q, fa, cfg)
    assert n["product_alternative_bp"] - n["product_reference_bp"] == 300
    assert breeding.primers(m("DUP", 5000, 5400), 0, None, None, fa, cfg)["primer_state"].startswith("NOT_ASSESSED")


@needs_primer3
def test_detection_only_file_gives_candidates_not_markers(world):
    """Manta merged over individuals: ./. everywhere except in carriers, and one insertion split over two nearby records."""
    seq, r = world.seqs["alt"], random.Random(3)
    miss = [r.random() < .15 for _ in K]                          # carriers missed by the caller
    one = ["0/1" if k and i % 2 and not miss[i] else "./." for i, k in enumerate(K)]
    two = ["0/1" if k and not i % 2 and not miss[i] else "./." for i, k in enumerate(K)]
    noise = ["0/1" if r.random() < .3 else "./." for _ in K]      # NEG: detected without regard to the arrangement
    b = world.ref
    L = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(world.samples)]
    for i, p, q, g in (("a", 3000, seq, one), ("a2", 3004, seq[:-3], two), ("n", 8000, world.seqs["info"], noise)):
        L.append("\t".join(["c1", str(p), i, b[p - 1], b[p - 1] + q, ".", "MaxDepth", f"SVTYPE=INS;END={p}", "GT", *g]))
    f = world.d / "manta.vcf"
    f.write_text("\n".join(L) + "\n")
    T, s = pi.run_step(fake(world, sets=read_vcf(str(f), "gt")))
    S = T["insertion_candidates"][0].set_index("variant_id")
    assert len(S) == 2 and s["n_diagnostic"] == 0 and s["n_detection_candidates"] == 1 and not S.diagnostic.any()
    a = S.drop("n").iloc[0]
    want = np.mean([not m for m, k in zip(miss, K) if k == 2])
    assert a.records_merged == 2 and a.candidate and abs(a.detected_share_class_2 - want) < 1e-6 and a.detected_share_class_0 == 0 and np.isnan(a.frequency_difference)
    assert a.shuffled_max_difference < a.detected_share_difference and not S.loc["n", "candidate"]
    assert T["insertion_primers"][0].evidence.str.startswith("detection only").all() and len(T["insertion_primers"][0]) == 1


def test_merge_keeps_different_insertions_apart():
    g = pi.merge_records(np.array([100, 105, 112, 112, 500]), np.array([60., 62., 200., np.nan, 60.]), 20)
    assert sorted(map(tuple, g)) == [(0, 1), (2,), (3,), (4,)]


@needs_primer3
def test_relaxed_tier_only_when_the_main_threshold_gives_nothing(world):
    from broodlink.io import MarkerSet
    k = np.array(K)
    weak = np.where(k == 2, 2, np.where(k == 1, 1, 0)).astype(np.int8)
    weak[np.flatnonzero(k == 2)[:2]] = 1                          # 0.90 of the alleles in class 2 ...
    weak[np.flatnonzero(k == 0)[:1]] = 1                          # ... and 0.05 in class 0: difference 0.85
    W = pd.DataFrame({"individual": world.samples, "i1": K, "i2": K})

    def go(**sel):
        G = np.stack([k.astype(np.int8), weak, weak])
        ms = MarkerSet("DEL (gt)", "DEL", "gt", "x", world.samples, np.array(["c1"] * 3), np.array([3000, 5000, 15000]), np.array([3400, 5400, 15400]), np.array(["main1", "weak1", "weak2"]), G)
        run = SimpleNamespace(cfg=load_config(), sets=[ms], t={"haplotypes": {"genotypes": W}}, a=SimpleNamespace(primer_engine=None, pcr_picks=None), reference=pcr.Fasta(str(world.d / "r.fa")), note=lambda x: None,
                              interval_coords=lambda: {"i1": ("c1", 1000, 10000), "i2": ("c1", 12000, 20000)})
        run.cfg["pcr"]["selection"].update(sel)
        return pcr.run_step(run)[0]["primers"][0].set_index("interval")
    P = go()
    assert P.loc["i1", ["variant_id", "marker_tier"]].tolist() == ["main1", "main"] and P.loc["i2", ["variant_id", "marker_tier"]].tolist() == ["weak2", "relaxed"]
    assert not P.loc["i2", "check_frequency_difference"] and list(go(relaxed_frequency_difference=None).index) == ["i1"]


def test_joined_ids_are_shortened_in_the_tables():
    assert pi.short_id("a;b;c") == "a;b;c" and pi.short_id("a;b;c;d") == "a;(+3 more)"
