"""Folder roh/: known answers, planted intervals and the files of a run with and without --roh."""
import os

import numpy as np
import pandas as pd
import pytest

from broodlink import roh as R
from broodlink.cli import main
from broodlink.io import InputError
from broodlink.mask import Mask
from conftest import DATA, read

SIZES = {"c1": 1000, "c2": 500}


def tracts(rows):
    return pd.DataFrame(rows, columns=["fish", "chrom", "start", "end"])


def iv(*x):
    return np.array([a for a, _ in x], np.int64), np.array([b for _, b in x], np.int64)


def test_known_answer_span_callable_and_excluded():
    T, n = R.join_overlaps(tracts([("a", "c1", 0, 200), ("a", "c1", 150, 300), ("a", "c1", 300, 340), ("a", "c2", 0, 100), ("b", "c1", 0, 50)]))
    assert n == 1 and list(T.end - T.start) == [300, 40, 100, 50]     # overlapping joined, touching not
    M = Mask({"c1": iv((0, 100), (250, 1000))})
    P, D = R.prepare(T, SIZES, M, {"c1": iv((0, 100))})
    assert list(P.span) == [200, 40, 100, 0] and list(P.callable) == [150, 40, 0, 50]
    assert list(D.denominator_span_bp) == [900, 500] and list(D.denominator_callable_bp) == [850, 0]
    W, C = R.per_fish(P, D, ["a", "b", "z"], [60, 250])
    w = W.set_index("individual")
    assert w.F_ROH_span["a"] == pytest.approx(300 / 1400) and w.F_ROH_callable["a"] == pytest.approx(150 / 850)
    assert w["F_ROH_span_from_0.00025Mb"]["a"] == pytest.approx(200 / 1400) and w.F_ROH_span_all_tracts["a"] == pytest.approx(340 / 1400)
    assert w.F_ROH_span["b"] == 0 and w.state["b"] == "COMPUTED"      # tracts, none long enough
    assert np.isnan(w.F_ROH_span["z"]) and w.state["z"].startswith("NOT_ASSESSED")
    c = C.set_index(["individual", "chrom"])
    assert c.F_ROH_span["a", "c2"] == pytest.approx(.2) and np.isnan(c.F_ROH_callable["a", "c2"]) and "z" not in set(C.individual)


@pytest.mark.parametrize("text,one", [("chrom\tstart\tend\tsample\tkb\nc1\t10\t20\tf1\t1\n", False), ("c1\t10\t20\tf1\t10\n", False), ("f1\tc1\t10\t20\n", False), ("#x\nIID\tCHR\tPOS1\tPOS2\nf1\tc1\t11\t20\n", True)])
def test_input_forms(tmp_path, text, one):
    p = tmp_path / "r.tsv"
    p.write_text(text)
    assert R.read_roh(str(p), one).values.tolist() == [["f1", "c1", 10, 20]]


@pytest.mark.parametrize("text", ["c1\t10\t20\n", "17\t1\t100\t200\n", "c1\t20\t10\tf1\n", "fish\tchrom\tstart\tend\nf1\tc1\t\t20\n"])
def test_bad_input_is_refused(tmp_path, text):
    p = tmp_path / "r.tsv"
    p.write_text(text)
    with pytest.raises(InputError):
        R.read_roh(str(p))


def planted(inside, seed=1):
    """30 fish, 4 chromosomes of 10 Mb, random tracts; the homokaryotypes of the interval c1:2-3 Mb carry a tract over it when inside"""
    rng = np.random.default_rng(seed)
    K = np.repeat([0., 1., 2.], 10)[:, None]
    rows = []
    for i in range(30):
        for c in ("c1", "c2", "c3", "c4"):
            for s in rng.integers(0, 9_600_000, 3):
                rows.append((f"f{i:02d}", c, s, s + 300_000))
        if inside and K[i, 0] != 1:
            rows.append((f"f{i:02d}", "c1", 1_900_000, 3_100_000))
    return R.join_overlaps(tracts(rows))[0], K, {c: 10_000_000 for c in ("c1", "c2", "c3", "c4")}


def test_POS_NEG_interval_against_windows():
    co, fish = {"iv": ("c1", 2_000_000, 3_000_000), "lost": ("cX", 0, 5)}, [f"f{i:02d}" for i in range(30)]
    for inside in (True, False):
        T, K, z = planted(inside)
        I, V, S = R.interval_shares(np.hstack([K, K]), ["iv", "lost"], co, T, z, fish, 200, np.random.default_rng(1))
        r = I.iloc[0]
        assert r.same_position_windows == 6 and r.same_chromosome_windows == 200 and r.n_homokaryotypes == 20
        w = V[V.chrom == "c1"]
        assert not ((w.start < 3_000_000) & (w.end > 2_000_000)).any() and (w.end <= 10_000_000).all()
        if inside:
            assert r.mean_homokaryotypes == 1 and r.mean_heterokaryotype < .5 and r.same_chromosome_P_ge == pytest.approx(1 / 201) and r.same_position_P_ge == pytest.approx(1 / 7)
        else:
            assert r.same_chromosome_P_ge > .05 and r.same_chromosome_P_le > .05
        assert I.iloc[1].state.startswith("NOT_ASSESSED") and np.isnan(S[:, 1]).all()


def test_window_share_equals_a_base_count():
    rng = np.random.default_rng(4)
    T = R.join_overlaps(tracts([("a", "c1", s, s + int(rng.integers(5, 90))) for s in rng.integers(0, 900, 12)]))[0]
    x = np.zeros(1000, bool)
    for r in T.itertuples():
        x[r.start:r.end] = True
    s = rng.integers(0, 900, 50)
    assert np.allclose(R.Cover(T, ["a", "b"]).share("c1", s, s + 73), [[x[i:i + 73].mean() for i in s], np.zeros(50)])


def test_free_starts_and_no_room():
    assert R.free_starts(100, 20, [(30, 40), (90, 95)]) == [(0, 10), (40, 70)]
    assert R.free_starts(100, 60, [(50, 55)]) == []


def test_inside_outside_and_summary():
    T, K, z = planted(True)
    P, D = R.prepare(T, z)
    fish = [f"f{i:02d}" for i in range(30)]
    a, q = R.inside_outside(P, D, {"iv": ("c1", 2_000_000, 3_000_000)}, ["iv"], fish, set(fish[:3]))
    assert q.P[0] < .05 and q.state[1].startswith("NOT_ASSESSED")
    W, _ = R.per_fish(P, D, fish, [100_000, 1_000_000])
    S = R.summary(W, P, [100_000, 1_000_000], ["F1"] * 10 + ["F2"] * 10 + [""] * 10, fish[:12], None, 500, np.random.default_rng(1)).set_index("quantity")
    assert S.state["rank correlation with sequencing depth"] == "NOT_ASSESSED {depth not declared}" and S.value["families, Kruskal-Wallis P"] < .05
    assert S.value["share of ROH bases, class 0.1Mb_to_1Mb"] + S.value["share of ROH bases, class from_1Mb"] == pytest.approx(1)


def test_a_run_with_and_without_roh(tmp_path, quick_cfg, run_with_haplotypes):
    assert set(read(run_with_haplotypes, "roh/layers.tsv").note) == {"{no --roh input}"}
    assert "F_ROH_1" not in read(run_with_haplotypes, "breeding/crossing_pairs.tsv")
    fish = read(run_with_haplotypes, "00_qc/analysis_set.tsv").individual.tolist()
    size = pd.read_csv(os.path.join(DATA, "genome.fai"), sep="\t", header=None)
    c, n = str(size[0][0]), int(size[1][0])
    p, out = tmp_path / "roh.bed", str(tmp_path / "out")
    p.write_text("".join(f"{c}\t{1000 * i}\t{1000 * i + 200_000}\t{f}\n" for i, f in enumerate(fish[1:])))
    base = ["--relatedness", os.path.join(DATA, "relatedness.tsv"), "--gt", os.path.join(DATA, "sv.vcf.gz"), "--haplotypes", os.path.join(DATA, "haplotypes.tsv"), "--config", quick_cfg, "--no-figures", "--no-inversion-scan"]
    with pytest.raises(InputError):
        main(["roh", *base, "--out", run_with_haplotypes, "--roh", str(p)])          # no --genome: no denominator
    main(["run", *base, "--genome", os.path.join(DATA, "genome.fai"), "--roh", str(p), "--out", out])
    w = read(out, "roh/froh_per_fish.tsv").set_index("individual")
    assert n > 300_000 and w.F_ROH_span[fish[1]] == pytest.approx(200_000 / size[1].sum(), rel=1e-4) and np.isnan(w.F_ROH_span[fish[0]])
    b = read(out, "breeding/crossing_pairs.tsv")
    assert {"F_ROH_1", "F_ROH_2"} <= set(b) and b.F_ROH_1[b.id1 == fish[0]].isna().all()
    assert "F_ROH" in set(read(out, "roh/layers.tsv").layer)
    with open(os.path.join(out, "roh", "froh_per_fish.tsv"), encoding="utf-8") as fh:
        head = [x for x in fh if x.startswith("#")]
    assert any("callable estimator NOT_ASSESSED {no --mask}" in x for x in head) and any("[EXPERIMENTAL]" in x for x in head) and any("seed = 1" in x for x in head)
