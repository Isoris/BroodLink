"""One rule says which inversions the comparisons use (inversions.use_tier); nothing disappears from the tables and exports."""
import os

import numpy as np
import pandas as pd
import pytest

from broodlink import inversions as I
from broodlink.cli import main
from broodlink.config import load_config
from conftest import DATA, QUICK_CFG, read

BASE = ["run", "--relatedness", os.path.join(DATA, "relatedness.tsv"), "--bisnp", os.path.join(DATA, "snps.beagle.gz"), "--gt", os.path.join(DATA, "sv.vcf.gz"),
        "--inversions", os.path.join(DATA, "inversions.bed"), "--genome", os.path.join(DATA, "genome.fai"), "--no-inversion-scan", "--no-figures", "-q"]


def table(tiers, source="supplied (--inversions)"):
    """tiers: name -> failed criteria ('' = none, 'na:x' = not evaluated)"""
    R = []
    for n, bad in tiers.items():
        p = {"pass_" + k: "not evaluated" if "na:" + k in bad else "fail" if k in bad.split(",") else "pass" for k in I.CRITERIA}
        R.append({"interval": n, "source": source, "tier": "all_criteria" if set(p.values()) == {"pass"} else "candidate", **p})
    return pd.DataFrame(R)


def used(T):
    return T.loc[T.used_in_tests == "yes", "interval"].tolist()


def cfg(**k):
    c = load_config(); c["inversions"].update(k); return c


def test_default_takes_the_intervals_that_meet_all_five_and_says_why_for_the_others():
    left = ["A1", "A3", "A23", "A32", "A35", "A40", "A41"]        # seven of 41, as in the published catalogue
    S = table({f"A{i}": "concordance" if f"A{i}" in left else "" for i in range(1, 42)})
    T, rule = I.select_intervals(S, [], cfg())
    assert rule == "all_criteria" and len(T) == 41 and len(used(T)) == 34 and [x for x in T.interval if x not in used(T)] == left
    assert set(T.loc[T.used_in_tests == "no", "why"]) == {"fails: concordance"}


def test_old_setting_gives_the_old_choice():
    S = table({"a": "", "b": "family_eta2"})
    assert used(I.select_intervals(S, [], cfg(barcode_min_tier="all"))[0]) == ["a", "b"]
    assert used(I.select_intervals(S, [], cfg(barcode_min_tier="high_confidence"))[0]) == ["a"]
    N = table({"a": "", "b": "family_eta2", "c": "separation"}, "scan")   # scan intervals: the two criteria of the older versions
    assert used(I.select_intervals(N, [], cfg(barcode_min_tier="all"))[0]) == ["a", "b"] == used(I.select_intervals(N, [], cfg(barcode_min_tier="high_confidence"))[0])
    assert used(I.select_intervals(N, [], cfg())[0]) == ["a"] and used(I.select_intervals(N, [], cfg(use_tier="all"))[0]) == ["a", "b"]


def test_list_and_wrong_settings(tmp_path):
    S = table({"a": "", "b": "family_eta2", "c": ""}); f = tmp_path / "l.tsv"; f.write_text("interval\tnote\nb\tx\n# no\nc\ty\n")
    assert used(I.select_intervals(S, [], cfg(use_tier="list", use_list=str(f)))[0]) == ["b", "c"]
    assert used(I.select_intervals(S, [], cfg(use_tier="list", use_list=["b"]))[0]) == ["b"]
    for bad in (dict(use_tier="list"), dict(use_tier="best"), dict(use_tier="list", use_list=["zz"]), dict(use_list=["a"]), dict(barcode_min_tier="some"), dict(use_tier="list", use_list="no_such_file")):
        with pytest.raises(SystemExit):
            I.select_intervals(S, [], cfg(**bad))


def test_supplied_karyotypes_follow_the_criteria_when_these_are_known():
    S = table({"a": "", "b": "concordance"})
    T, _ = I.select_intervals(S, ["a", "b", "x"], cfg())
    assert used(T) == ["a", "x"] and "cannot be calculated" in T.set_index("interval").why["x"]
    assert used(I.select_intervals(S, ["a", "b", "x"], cfg(barcode_min_tier="high_confidence"))[0]) == ["a", "b", "x"]


def test_nothing_left_gives_the_reason_and_the_way_out():
    T, rule = I.select_intervals(table({"a": "na:concordance", "b": "na:concordance,separation"}), [], cfg())
    m = I.none_used_message(T, rule, cfg())
    assert not used(T) and "concordance in 2" in m and "separation in 1" in m and "at least 30 unrelated" in m and "use_tier: all" in m


def test_planted_inversion_meets_the_criteria_and_noise_does_not():
    rng = np.random.default_rng(3); n = 120; fam = np.repeat(np.arange(30), 4); names = [f"s{i}" for i in range(n)]
    pa = rng.integers(0, 2, (30, 2, 2)); k = np.array([pa[f, 0, rng.integers(2)] + pa[f, 1, rng.integers(2)] for f in fam])
    p0, p1 = rng.uniform(.05, .3, 300), rng.uniform(.7, .95, 300)
    X = rng.binomial(1, np.where(k[None] >= 1, p1[:, None], p0[:, None])) + rng.binomial(1, np.where(k[None] == 2, p1[:, None], p0[:, None]))
    Y = rng.binomial(2, rng.uniform(.2, .8, 300)[:, None], (300, n)); c = cfg(); un = [names[i] for i in range(0, n, 2)]; fo = dict(zip(names, fam.astype(str)))
    tier = [I.genotype_matrix(Z.astype(float), (Z == 1).mean(0), names, un, fo, c, 1)[1]["tier"] for Z in (X, Y)]
    assert tier == ["all_criteria", "candidate"]


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    d = tmp_path_factory.mktemp("tier"); q = d / "q.yaml"; out = {}
    for name, extra, args in (("default", "", []), ("old", ", barcode_min_tier: all", []), ("all", "", ["--use-tier", "all"]), ("none", ", min_unrelated: 60", [])):
        q.write_text(QUICK_CFG.replace("min_unrelated: 20", "min_unrelated: 20" if "min_unrelated" not in extra else "min_unrelated: 60").replace("subclusters:", (extra[2:] + ", " if extra.startswith(", bar") else "") + "subclusters:"))
        out[name] = str(d / name); assert main(BASE + ["--config", str(q), "--out", out[name]] + args) in (None, 0)
    return out


def test_whole_run_uses_one_set_everywhere(runs):
    H = "06_structural_haplotypes/"
    D, A = read(runs["default"], H + "interval_selection.tsv"), read(runs["all"], H + "interval_selection.tsv")
    u = set(D.loc[D.used_in_tests == "yes", "interval"]); assert 0 < len(u) < len(D) == len(A) and (A.used_in_tests == "yes").all()
    assert set(read(runs["default"], H + "structural_haplotype_genotypes.tsv").columns) - {"individual"} == u
    assert set(read(runs["default"], H + "structural_haplotype_genotypes_all.tsv").columns) - {"individual"} == set(D.interval)
    B, B1 = read(runs["default"], "07_barcode/shared_parent_barcode.tsv"), read(runs["all"], "07_barcode/shared_parent_barcode.tsv")
    assert set(B.interval) == u
    pd.testing.assert_frame_equal(B.reset_index(drop=True), B1[B1.interval.isin(u)].reset_index(drop=True))      # a state does not depend on the other intervals
    V = read(runs["default"], "arrangements/diversity.tsv").set_index("interval"); assert set(V.index) == set(D.interval)
    assert all("left out by inversions.use_tier" in V.state[x] for x in set(D.interval) - u)
    N = read(runs["default"], "exports/feature_annotation.tsv"); N = N[N.feature_level == "inversion"].set_index("feature_id")
    assert set(N.index) == set(D.interval) and (N.used_in_tests == D.set_index("interval").used_in_tests.reindex(N.index)).all()


def test_old_config_equals_all(runs):
    for f in ("07_barcode/shared_parent_barcode.tsv", "06_structural_haplotypes/structural_haplotype_genotypes.tsv", "06_structural_haplotypes/arrangement_tag_variants.tsv", "arrangements/diversity.tsv"):
        pd.testing.assert_frame_equal(read(runs["old"], f), read(runs["all"], f))


def test_no_interval_left_stops_the_step_with_the_reason(runs):
    t = open(os.path.join(runs["none"], "run_report.md"), encoding="utf-8").read()
    assert "none of the" in t and "at least 60 unrelated" in t and not os.path.exists(os.path.join(runs["none"], "07_barcode", "shared_parent_barcode.tsv"))
    assert len(read(runs["none"], "06_structural_haplotypes/structural_haplotype_genotypes_all.tsv").columns) > 1
