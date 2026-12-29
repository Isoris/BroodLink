"""broodlink plan: known answers of the expected values, the three ways in, the pairing rules, and the page."""
import json
import os
import re

import numpy as np
import pandas as pd
import pytest

from broodlink import plan
from broodlink.cli import main
from broodlink.io import InputError
from conftest import read
from test_exports import named_run  # noqa: F401


def child(a, b, rng):
    return rng.binomial(1, a / 2) + rng.binomial(1, b / 2)


def page_data(path):
    s = open(path, encoding="utf-8").read()
    assert "http://" not in s and "https://" not in s             # opens without internet
    return json.loads(re.search(r"const D=(\{.*?\}),\$=q", s, re.S)[1])


def test_king_known_relationships():
    rng = np.random.default_rng(1)
    p = rng.uniform(.1, .9, 20000)
    a, b, c, u = (rng.binomial(2, p) for _ in range(4))
    G = np.stack([a, child(a, b, rng), child(a, b, rng), child(a, c, rng), u], 1)
    k, n = plan.king(G)
    assert abs(k[1, 2] - .25) < .02 and abs(k[0, 1] - .25) < .02 and abs(k[1, 3] - .125) < .02 and abs(k[1, 4]) < .02 and (n == 20000).all()


def test_expected_heterozygosity_equals_simulated_offspring():
    rng = np.random.default_rng(2)
    D = rng.integers(0, 3, (4000, 2)).astype(float)
    H, n = plan.offspring_heterozygosity(D)
    kids = np.mean([(child(D[:, 0].astype(int), D[:, 1].astype(int), rng) == 1).mean() for _ in range(40)])
    assert abs(H[0, 1] - kids) < .01
    D[:1000, 0] = np.nan
    H, n = plan.offspring_heterozygosity(D)
    q = D[1000:] / 2
    assert n[0, 1] == 3000 and H[0, 1] == pytest.approx((q[:, 0] + q[:, 1] - 2 * q[:, 0] * q[:, 1]).mean(), abs=1e-5)       # missing is not 0


def test_band_reading():
    assert [plan.band(x, 114, 1734) for x in ("short", "L", "both", "114", "1700", "114/1734", " 120 + 1730 ")] == [2, 0, 1, 2, 0, 1, 1]
    assert np.isnan(plan.band("", 114, 1734)) and np.isnan(plan.band("failed", 114, 1734))
    for bad in ("600", "maybe"):
        with pytest.raises(InputError):
            plan.band(bad, 114, 1734)


def test_pairing_is_the_best_possible_and_respects_the_rules():
    rng = np.random.default_rng(3)
    n = 8
    K = rng.integers(0, 3, (n, 12)).astype(float)
    th = np.zeros((n, n))
    th[0, 1] = th[1, 0] = .25
    fam = np.array(["", "", "F1", "F1", "", "", "", ""], object)
    r = plan.build([f"f{x}" for x in range(n)], K, [f"i{x}" for x in range(12)], th, None, fam)
    T = r["pairs"].set_index(["fish_1", "fish_2"])
    assert not T.allowed["f0", "f1"] and T.state["f0", "f1"] == "related" and not T.allowed["f2", "f3"] and T.state["f2", "f3"] == "same family"
    c = r["crosses"][r["crosses"].goal == "mix"]
    v = {k: x for k, x in T.inversion_mix.items() if T.allowed[k]}

    def matchings(s):
        if not s:
            yield []
            return
        for b in s[1:]:
            for m in matchings([x for x in s[1:] if x != b]):
                yield [(s[0], b)] + m
    best = max(sum(v[(f"f{a}", f"f{b}")] for a, b in m) for m in matchings(list(range(n))) if all((f"f{a}", f"f{b}") in v for a, b in m))
    assert len(c) == 4 and c.inversion_mix.sum() == pytest.approx(best, abs=1e-4)


def test_sexes_and_male_uses():
    rng = np.random.default_rng(4)
    K = rng.integers(0, 3, (7, 9)).astype(float)
    sex = np.array(list("MMFFFF?"), object)
    names = [f"i{x}" for x in range(9)]
    one = plan.build(list("abcdefg"), K, names, np.zeros((7, 7)), sex=sex)["crosses"]
    two = plan.build(list("abcdefg"), K, names, np.zeros((7, 7)), sex=sex, male_uses=2)["crosses"]
    for c, k in ((one, 2), (two, 4)):
        for _, g in c.groupby("goal"):
            assert len(g) == k and g.fish_1.is_unique and set(g.fish_1) <= set("cdef") and set(g.fish_2) <= set("ab") and g.fish_2.value_counts().max() == k // 2


def test_focal_inversions_are_kept_unmixed():
    K = np.array([[0, 0], [2, 0], [0, 2], [2, 2]], float)          # mixing i0 is bad, mixing i1 is good
    r = plan.build(list("abcd"), K, ["i0", "i1"], np.zeros((4, 4)), focal=["i0"])
    c = r["crosses"][r["crosses"].goal == "both"]
    assert {tuple(x) for x in c[["fish_1", "fish_2"]].to_numpy()} == {("a", "c"), ("b", "d")}


@pytest.fixture()
def lab(tmp_path):
    """a small hatchery: 6 fish, 2 inversions, one marker with the deletion on class 2, one on class 0"""
    pd.DataFrame(dict(marker=["M1", "M2"], interval=["A", "B"], short_band_on=["INV", "STD"], short_bp=[100, 150], long_bp=[500, 900], forward_primer=["ACGT", "TTTT"], reverse_primer=["GGGG", "CCCC"])).to_csv(tmp_path / "m.tsv", sep="\t", index=False)
    pd.DataFrame(dict(fish=[f"T{i}" for i in range(6)], M1=["short", "long", "both", "100", "500/100", ""], M2=["short", "long", "both", "900", "150", "long"])).to_csv(tmp_path / "b.tsv", sep="\t", index=False)
    return tmp_path


def test_from_pcr_bands_only(lab):
    main(["plan", "--bands", str(lab / "b.tsv"), "--markers", str(lab / "m.tsv"), "--out", str(lab / "o"), "--type-names", "STD", "INV"])
    d = page_data(lab / "o" / "START_HERE.html")
    inv = {r[0]: r[1:5] for r in d["inv"]}
    assert inv["A"] == [1, 2, 2, 1] and inv["B"] == [2, 1, 3, 0]   # B: short band = class 0
    assert not d["known"] and any("KINSHIP IS NOT KNOWN" in x for x in d["notes"]) and len(d["primers"]) == 2
    assert d["primers"][0][4:] == [500, 100] and d["primers"][1][4:] == [150, 900]
    c = read(str(lab / "o"), "suggested_crosses.tsv")
    assert (c.groupby("goal").size() == 3).all() and c.expected_inbreeding.isna().all() and set(c.state) == {"kinship not known"}


def test_disagreeing_markers_give_no_call():
    M = pd.DataFrame(dict(interval=["A", "A"]))
    _, K, bad = plan.karyotypes(M, np.array([[2, 1, np.nan], [2, 0, 1.]]))
    assert K[0, 0] == 2 and np.isnan(K[1, 0]) and K[2, 0] == 1 and bad == [(1, "A")]


def test_from_a_vcf_and_known_markers(tmp_path):
    rng = np.random.default_rng(6)
    p = rng.uniform(.2, .8, 3000)
    dam, sire = rng.binomial(2, p), rng.binomial(2, p)
    G = np.stack([child(dam, sire, rng), child(dam, sire, rng)] + [rng.binomial(2, p) for _ in range(4)], 1)
    fish = [f"x{k}" for k in range(6)]
    L = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(fish)]
    gt = ("0/0", "0/1", "1/1")
    L += [f"c1\t{100 + 10 * k}\t.\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(gt[g] for g in r) for k, r in enumerate(G)]
    L.append("c1\t50000\tD1\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=50400\tGT\t" + "\t".join(gt[g] for g in (0, 0, 2, 1, 2, 0)))
    (tmp_path / "f.vcf").write_text("\n".join(L) + "\n")
    pd.DataFrame(dict(marker=["M1"], interval=["A"], variant_id=["D1"], chrom=["c1"], start=[50000], arrangement_with_deletion=["class 0"])).to_csv(tmp_path / "m.tsv", sep="\t", index=False)
    main(["plan", str(tmp_path / "f.vcf"), "--markers", str(tmp_path / "m.tsv"), "--out", str(tmp_path / "o"), "--quiet"])
    d = page_data(tmp_path / "o" / "START_HERE.html")
    assert d["inv"][0][1:4] == [2, 1, 3] and d["known"] and d["measured"]         # deletion on class 0: 0/0 = two copies of class 2
    T = read(str(tmp_path / "o"), "all_pairs.tsv")
    assert list(T[~T.allowed][["fish_1", "fish_2"]].to_numpy()[0]) == ["x0", "x1"] and (~T.allowed).sum() == 1


def test_every_run_writes_the_page(named_run):  # noqa: F811
    out = named_run[0]
    d = page_data(os.path.join(out, "START_HERE.html"))
    assert d["measured"] and d["known"] and len(d["inv"]) == 4 and len(d["primers"]) >= 4 and set(d["crosses"]) == {"both", "mix", "het"}
    c, R = read(out, "breeding/suggested_crosses.tsv"), read(out, "01_relatedness/relatedness_pairs.tsv")
    th = {frozenset(x): t for *x, t in R[["id1", "id2", "theta"]].astype({"id1": str, "id2": str}).itertuples(index=False)}
    assert len(c) and max(th[frozenset((a, b))] for a, b in zip(c.fish_1.astype(str), c.fish_2.astype(str))) < .0884
    s = dict(read(out, "breeding/suggested_crosses_summary.tsv").set_index("goal").inversion_mix)
    assert s["mix"] >= s["both"] - 1e-9 and s["mix"] > s["average allowed cross"]
    if d["sex"]:
        x = dict(zip(d["fish"], d["sex"]))
        assert all(x[a] == "F" and x[b] == "M" for a, b in zip(c.fish_1.astype(str), c.fish_2.astype(str)))


def test_missing_inputs_say_what_to_give():
    with pytest.raises(SystemExit, match="give a VCF"):
        main(["plan"])
    with pytest.raises(SystemExit, match="needs --markers"):
        main(["plan", "--bands", "x.tsv"])


def test_equal_partners_are_counted_and_do_not_depend_on_the_order():
    """three fish of one karyotype: every partner is equally good; the table says so and is the same for any order of the fish"""
    got = []
    for ids in ("abcd", "dcba"):
        P = plan.build(list(ids), np.array([[0], [0], [0], [0]]), ["i0"], np.zeros((4, 4)))["partners"]
        assert (P.partners_with_this_score == 3).all()
        got.append({f: list(x.partner) for f, x in P.groupby("fish")})
    assert got[0] == got[1] and got[0]["a"] == ["b", "c", "d"]
