"""regressions of the independent check of 28 December 2026: names, options and allele direction must not change a cross silently"""
import numpy as np
import pandas as pd
import pytest

from broodlink import diversity, plan
from broodlink.cli import build_parser, main, make_cfg
from broodlink.io import InputError, MarkerSet, has_reference_genotypes, read_text_table
from conftest import read
from test_plan import child, page_data

HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def tsv(p, rows):
    p.write_text("\n".join("\t".join(map(str, r)) for r in rows) + "\n", encoding="utf-8")
    return str(p)


def crosses(out, goal="both"):
    c = pd.read_csv(out / "suggested_crosses.tsv", sep="\t", comment="#", dtype=str)
    return {frozenset(x) for x in c[c.goal == goal][["fish_1", "fish_2"]].to_numpy()}


def small(argv):
    a = build_parser().parse_args(["plan", *argv])
    a.cfg = make_cfg(a)
    return plan.main(a)


def test_names_with_leading_zeros_keep_their_kinship_family_and_sex(tmp_path):
    k = tsv(tmp_path / "k.tsv", [("fish", "inv"), ("001", 0), ("002", 2), ("003", 0), ("004", 2)])
    kin = tsv(tmp_path / "kin.tsv", [("id1", "id2", "theta"), ("001", "002", .25), ("003", "004", .25), ("001", "003", 0), ("001", "004", 0), ("002", "003", 0), ("002", "004", 0)])
    want = {frozenset(("001", "004")), frozenset(("002", "003"))}
    main(["plan", "--karyotypes", k, "--kinship", kin, "--out", str(tmp_path / "a")])
    assert crosses(tmp_path / "a") == want
    s = tsv(tmp_path / "s.tsv", [("fish", "family", "sex"), ("001", "a", "M"), ("002", "a", "F"), ("003", "b", "M"), ("004", "b", "F")])
    main(["plan", "--karyotypes", k, "--samples", s, "--out", str(tmp_path / "b")])
    assert crosses(tmp_path / "b") == want and page_data(tmp_path / "b" / "START_HERE.html")["sex"] == ["M", "F", "M", "F"]
    bad = tsv(tmp_path / "bad.tsv", [("id1", "id2", "theta"), ("1", "2", .25)])
    with pytest.raises(SystemExit):
        main(["plan", "--karyotypes", k, "--kinship", bad, "--out", str(tmp_path / "c")])


def test_hash_inside_a_name(tmp_path):
    p = tsv(tmp_path / "x.tsv", [("# note",), ("fish", "m"), ("T#3", "short")])
    assert read_text_table(p, True).m["T#3"] == "short"


def test_only_focal_inversions_are_kept_unmixed():
    c = plan.build(list("abcd"), np.array([[0], [2], [0], [2.]]), ["i"], np.zeros((4, 4)), focal=["i"])["crosses"]
    assert {frozenset(x) for x in c[c.goal == "both"][["fish_1", "fish_2"]].to_numpy()} == {frozenset("ac"), frozenset("bd")}


def test_unknown_focal_name_is_refused(tmp_path):
    k = tsv(tmp_path / "k.tsv", [("fish", "inv"), ("a", 0), ("b", 2)])
    with pytest.raises(InputError):
        main(["plan", "--karyotypes", k, "--focal", tsv(tmp_path / "f.tsv", [("interval",), ("invv",)]), "--out", str(tmp_path / "o")])


@pytest.mark.parametrize("svtype,alt,end,kinds", [("INS", "A" + "C" * 60, 1000, ("short", "both", "long")), ("DEL", "<DEL>", 1400, ("long", "both", "short"))])
def test_short_band_table_with_a_vcf_does_not_swap_the_types(tmp_path, svtype, alt, end, kinds):
    """the short band marks STD = type 0; copies of ALT 0 1 2 2. Longer ALT: type = copies of ALT; shorter ALT: type = 2 - copies"""
    n = [0, 1, 2, 2]
    v = tmp_path / "v.vcf"
    v.write_text(HEAD + "f0\tf1\tf2\tf3\n" + f"c1\t1000\tm\tA\t{alt}\t.\tPASS\tSVTYPE={svtype};END={end}\tGT\t" + "\t".join(("0/0", "0/1", "1/1")[g] for g in n) + "\n")
    m = tsv(tmp_path / "m.tsv", [("marker", "interval", "chrom", "start", "variant_id", "short_band_on", "short_bp", "long_bp"), ("P", "inv", "c1", 1000, "m", "STD", 100, 160)])
    b = tsv(tmp_path / "b.tsv", [("fish", "P")] + [(f"f{i}", kinds[g]) for i, g in enumerate(n)])
    want = (1, 1, 2) if svtype == "INS" else (2, 1, 1)
    for argv in ([str(v)], ["--bands", b]):
        i = small([*argv, "--markers", m, "--out", str(tmp_path / "o")])["inversions"].iloc[0]
        assert (i.fish_00, i.fish_01, i.fish_11) == want, argv


def test_vcf_beside_a_karyotype_table_gives_the_kinship(tmp_path):
    rng = np.random.default_rng(1)
    p = rng.uniform(.2, .8, 3000)
    a, b, u, w = (rng.binomial(2, p) for _ in range(4))
    G = np.stack([child(a, b, rng), child(a, b, rng), u, w], 1)
    v = tmp_path / "v.vcf"
    v.write_text(HEAD + "s1\ts2\tu\tw\n" + "".join(f"c1\t{i * 100 + 1}\t.\tA\tC\t.\tPASS\t.\tGT\t" + "\t".join(("0/0", "0/1", "1/1")[g] for g in r) + "\n" for i, r in enumerate(G)))
    k = tsv(tmp_path / "k.tsv", [("fish", "inv"), ("s1", 0), ("s2", 2), ("u", 0), ("w", 2)])
    main(["plan", str(v), "--karyotypes", k, "--out", str(tmp_path / "o")])
    assert frozenset(("s1", "s2")) not in crosses(tmp_path / "o") and page_data(tmp_path / "o" / "START_HERE.html")["measured"]


def test_one_reference_genotype_does_not_make_a_carrier_list_a_genotype_file():
    def m(G):
        return MarkerSet("x", "INS", "gt", "x", ["a"] * 10, np.zeros(20), np.zeros(20), np.zeros(20), np.zeros(20), np.array(G, np.int8))
    G = np.full((20, 10), -1)
    G[:, :3], G[0, 5] = 1, 0
    assert not has_reference_genotypes(m(G)) and has_reference_genotypes(m(np.zeros((20, 10)))) and not has_reference_genotypes(m(np.full((20, 10), -1)))


def test_page_survives_any_name_and_negative_kinship():
    r = plan.build(["<!--<script>", "b"], np.array([[0], [2.]]), ["i"], np.array([[0, -.2], [-.2, 0]]))
    assert "<!--<script>" not in plan.page(r, None, ("a", "b"), "t", "").split("const D=")[1].split("$=q")[0] and r["pairs"].expected_heterozygosity[0] == 1


def test_any_usable_marker_gives_the_first_priority():
    assert diversity.priority(np.array([[0] * 18 + [1, 2]], float).T, ["a"], np.arange(20), {"a": "insertion"}).priority[0].startswith("P1")


def test_plan_without_a_usable_interval_says_why(tmp_path):
    with pytest.raises(SystemExit, match="no crossing page was written.*concordance needs at least 30 unrelated.*--use-tier all"):
        main(["plan", "--gt", "tests/data/sv.vcf.gz", "--inversions", "tests/data/inversions.bed", "--kinship", "tests/data/relatedness.tsv", "--permutations", "200", "--no-figures", "-q", "--out", str(tmp_path / "o")])


def test_options_reach_the_full_run(tmp_path):
    main(["plan", "--gt", "tests/data/sv.vcf.gz", "--inversions", "tests/data/inversions.bed", "--kinship", "tests/data/relatedness.tsv", "--kin-max", "0.02", "--title", "My fish", "--type-names", "old", "new",
          "--permutations", "200", "--no-figures", "-q", "--out", str(tmp_path / "o"), "--use-tier", "all"])      # deletions only: concordance cannot be calculated
    p, d = read(str(tmp_path / "o"), "breeding/all_pairs.tsv"), page_data(tmp_path / "o" / "START_HERE.html")
    assert p[p.allowed].expected_inbreeding.max() < .02 and (d["kin"], d["title"], d["labels"]) == (.02, "My fish", ["old", "new"])
