"""Folders arrangements/ and structural_variants/: planted answers, negative controls, files of a run"""
import copy
import math

import numpy as np
import pandas as pd
import pytest

from broodlink import arrangements as A, config, inversions, structural as V
from broodlink.io import MarkerSet
from conftest import read
from test_exports import named_run  # noqa: F401


def snps(G, chrom, pos, D=None, klass="SNP"):
    n = len(G)
    return MarkerSet("s", klass, "gt", "x", [f"f{i}" for i in range(G.shape[1])], np.array(chrom, object), np.array(pos), np.array(pos), np.array([f"v{i}" for i in range(n)], object), G.astype(np.int8), D)


@pytest.fixture(scope="module")
def cfg():
    c = copy.deepcopy(config.DEFAULTS)
    c["arrangements"] |= dict(balanced_draws=20, permutations=10, windows_per_interval=3, min_snps=20)
    return c


@pytest.fixture(scope="module")
def planted(cfg):
    """60 fish, 3 chromosomes of 3 Mb. chr1 0.5-1.5 Mb: class 0 frequencies uniform, class 2 with half the SNPs swept, 30 % of the SNPs fixed apart"""
    rng = np.random.default_rng(3)
    g = np.repeat([0, 1, 2], 20)
    G, ch, pos = [], [], []
    for c in ("c1", "c2", "c3"):
        for p in np.sort(rng.choice(3_000_000, 1500, replace=False)) + 1:
            f0 = f2 = rng.uniform(.1, .9)
            if c == "c1" and 500_000 < p <= 1_500_000:
                u = rng.random()
                f0, f2 = (0, 1) if u < .3 else (f0, 0) if u < .7 else (f0, f0)
            hap = np.stack([rng.random(60) < np.where(g == 2, f2, f0), rng.random(60) < np.where(g == 0, f0, f2)])
            G.append(hap.sum(0)); ch.append(c); pos.append(p)
    ms = snps(np.array(G), ch, pos)
    fam = np.array([f"F{i % 15}" for i in range(60)], object)
    K = {"inv": g, "none": rng.permutation(g), "rare": np.where(np.arange(60) < 2, 2, 0)}
    co = {"inv": ("c1", 500_000, 1_500_000), "none": ("c2", 500_000, 1_500_000), "rare": ("c3", 500_000, 1_500_000)}
    return ms, K, A.diversity(ms, K, ms.samples, fam, co, {c: 3_000_000 for c in ("c1", "c2", "c3")}, None, cfg, 1, True)


def test_known_values_of_the_estimators():
    G = np.array([[0, 0, 1, 1, 2, 2], [0, 0, 0, 2, 2, 2], [0, 1, 2, 0, 1, 2]])
    S = A.sums(snps(G, ["c"] * 3, [1, 2, 3]), np.arange(3), np.arange(6), np.array([1, 1, 1, 0, 0, 0.])[:, None], np.array([0, 0, 0, 1, 1, 1.])[:, None], .5, 1)
    v = A.values(S, 0)
    f0, f2 = np.array([1, 0, 3]) / 6, np.array([5, 6, 3]) / 6
    h0, h2 = 2 * f0 * (1 - f0) * 6 / 5, 2 * f2 * (1 - f2) * 6 / 5
    d = f0 * (1 - f2) + f2 * (1 - f0)
    assert v["snps"] == 3 and math.isclose(v["pi_0"], h0.mean(), rel_tol=1e-6) and math.isclose(v["dxy"], d.mean(), rel_tol=1e-6)
    assert math.isclose(v["fst"], (d - (h0 + h2) / 2).sum() / d.sum(), rel_tol=1e-6) and math.isclose(v["segregating_0"], 2 / 3)
    # Tajima 1989, worked example: n = 10, S = 16, pi = 3.888889 -> D = -1.446172
    w, D = A.tajima(16, 3.888889, 10)
    assert math.isclose(D, -1.446172, abs_tol=1e-4) and math.isclose(w, 16 / 2.828968, rel_tol=1e-5)


def test_missing_reads_are_left_out_not_counted_as_reference():
    G = np.array([[2, 2, -1, -1, 0, 0, 0, 0]])
    D = np.where(G < 0, 255, G * 100).astype(np.uint8)
    q = A.per_snp(A.Block(snps(G, ["c"], [1], D), np.arange(1), np.arange(8)), *(x.astype(np.float32) for x in (np.r_[np.ones(4), np.zeros(4)][:, None], np.r_[np.zeros(4), np.ones(4)][:, None])), .5, 1)
    assert q["p0"][0, 0] == 1 and q["c0"][0, 0] == 4 and q["ok"][0, 0]


def test_POS_and_NEG_intervals(planted):
    _ms, _K, (D, W, F, P, E) = planted
    d = D.set_index("interval")
    i, n = d.loc["inv"], d.loc["none"]
    assert i.fst > .3 and str(i.less_diverse_class) == "2" and i.fst_permuted_max < .05 and abs(i.flank_fst) < .05 and abs(i.background_fst) < .05
    assert i.balanced_fst > .25 and i.balanced_fish_per_class == 15 and i.dxy_over_background > 1 and i.pi_2_over_background < .7
    assert abs(n.fst) < .05 and d.loc["rare"].state.startswith("NOT_ASSESSED")
    assert i.fst_split_alternate_blocks > .3 and abs(i.fst_split_alternate_blocks_permuted) < .1
    f = F.set_index("interval").loc["inv"]
    assert abs(f["share_fixed_0.95_0.05"] - .3) < .06 and F.set_index("interval").loc["none"]["n_fixed_0.95_0.05"] == 0
    assert f[[c for c in F if c.startswith("n_") and "difference" not in c]].sum() == f.snps
    p = P[P.interval == "inv"]
    assert (p.place == "inside").sum() == 40 and p[p.place == "inside"].fst.mean() > .3 and abs(p[p.place != "inside"].fst.mean()) < .05
    assert p[p.place == "inside"].snps.sum() == i.snps and 0 < i.fst_spread_along_interval < .1
    away = W[(W.chrom == "c1")]
    assert ((away.end <= 500_000 - 0) | (away.start >= 1_500_000)).all()


def test_values_do_not_depend_on_the_chunk(planted):
    ms, K, _ = planted
    r, L = np.arange(700), A.one_hot(K["inv"])
    a, b = A.sums(ms, r, np.arange(60), *L, .5, 5), A.sums(ms, r, np.arange(60), *L, .5, 5, chunk=37)
    assert all(np.allclose(a[k], b[k], rtol=1e-5) for k in A.KEYS)


def test_balanced_draw_takes_one_fish_per_family():
    g, fam = np.array([0, 0, 0, 0, 2, 2, 2, 1]), np.array(["a", "a", "b", "", "a", "a", "c", "b"], object)
    B0, B2, n = A.balanced_draws(g, fam, 50, np.random.default_rng(1))
    assert n == 2 and (B0.sum(0) == 2).all() and (B2.sum(0) == 2).all() and (B0[:2].sum(0) <= 1).all() and (B2[4:6].sum(0) == 1).all() and not B0[g != 0].any()


def test_splitting_the_cluster_function_kept_its_result():
    rng = np.random.default_rng(5)
    X = np.vstack([rng.normal(0, 1, (30, 2)), rng.normal(9, 1, (20, 2))])
    sc = config.DEFAULTS["inversions"]["subclusters"]
    lab = inversions._cluster_class(X, sc)
    assert len(set(lab)) == 2 and len(set(lab[:30])) == 1 and len(set(inversions.merge_close(X, lab, 100))) == 1
    assert (inversions._cluster_class(X[:5], sc) == 0).all()


def test_planted_combinations_of_subclusters(cfg):
    """class 0 has two sub-clusters (deletion set P in one), class 2 two (set Q): heterokaryotypes of two of the four combinations"""
    rng = np.random.default_rng(2)
    a, b = np.repeat([0, 1], 15), np.repeat([0, 1], 15)
    n = 12
    P0, Q2 = np.tile(2 * a, (n, 1)), np.tile(2 * b, (n, 1))
    ha, hb = np.repeat([0, 1], 10), np.repeat([1, 0], 10)
    G = np.vstack([np.hstack([P0, np.zeros((n, 30)), np.tile(ha, (n, 1))]), np.hstack([np.zeros((n, 30)), Q2, np.tile(hb, (n, 1))])])
    ms = snps(G, ["c"] * 2 * n, np.arange(1, 2 * n + 1) * 100, klass="DEL")
    pc = lambda lab: np.column_stack([lab * 20 + rng.normal(0, 1, len(lab)), rng.normal(0, 1, len(lab))])
    X = np.vstack([pc(a), pc(b), rng.normal(0, 1, (20, 2))])
    I = pd.DataFrame(dict(interval="i", markers="SNPs", individual=ms.samples, genotype=[0] * 30 + [2] * 30 + [1] * 20, pc1=X[:, 0], pc2=X[:, 1]))
    S = pd.DataFrame([dict(interval="i", chrom="c", start=0, end=10_000)])
    sweep, comb, who = A.subcluster_tables(I, S, ms, cfg, 1)
    assert sweep["merge_2_sd"].tolist() == [2, 2] and comb.iloc[0][["possible", "realised", "assigned"]].tolist() == [4, 2, 20]
    assert set(zip(who.subcluster_0, who.subcluster_2)) == {(1, 2), (2, 1)} and (who.error_best < 1e-9).all()


def test_sample_columns_find_the_planted_column_only():
    rng = np.random.default_rng(4)
    n = 120
    k = rng.integers(0, 3, n)
    meta = pd.DataFrame(dict(sex=np.where(k == 2, "F", np.where(k == 0, "M", rng.choice(["M", "F"], n))), batch=rng.choice(["b1", "b2", "b3"], n), one="x"))
    K = np.column_stack([k, rng.integers(0, 3, n)]).astype(float)
    T = A.sample_columns(K, ["a", "b"], meta, np.array([f"F{i // 6}" for i in range(n)], object), np.arange(n) < 60, config.DEFAULTS["arrangements"] | dict(column_permutations=500), 1)
    t = T[T.state == "COMPUTED"].set_index(["column", "interval"])
    assert (t.loc[("sex", "a"), ["q_all", "q_unrelated", "q_within_family"]] < .02).all() and t.drop(("sex", "a")).P_all.min() > .01
    assert T[T.column == "one"].state.str.startswith("NOT_TESTED").all()
    # a column that follows the family, not the karyotype inside families, is not significant inside families
    fam = np.repeat([f"F{i}" for i in range(20)], 6)
    K = np.repeat(np.tile([0., 2.], 10), 6)[:, None]
    lab = np.where(np.arange(120) % 6 == 0, "B", np.where(K[:, 0] == 0, "A", "B"))
    T = A.sample_columns(K, ["a"], pd.DataFrame(dict(batch=lab)), fam.astype(object), np.ones(120, bool), config.DEFAULTS["arrangements"] | dict(column_permutations=500), 1)
    assert T.P_all[0] < .01 and not T.P_within_family[0] < .5


def test_catalogue_counts():
    ms = snps(np.array([[0, 1, 2], [0, 0, -1], [1, 1, 1]]), ["c"] * 3, [100, 1000, 5000], klass="DEL")
    ms.end = np.array([400, 3000, 5000])
    C, Z = V.catalogue([ms])
    assert C.iloc[0][["calls", "calls_with_length", "total_bp", "carried_by_none"]].tolist() == [3, 2, 2300, 1] and Z.calls.sum() == 2
    P = V.per_fish([ms]).set_index("individual")
    assert np.isnan(P.sequence_bp[0]) and P.sequence_bp.tolist()[1:] == [300, 300] and P.carried_without_length.tolist()[0] == 1 and P.homozygous.tolist() == [0, 0, 1] and P.calls_carried.tolist() == [1, 2, 2]


def test_linkage_decay_on_planted_blocks():
    rng = np.random.default_rng(6)
    G, pos, ch = [], [], []
    for c in ("a", "b"):
        for b in range(60):
            x = rng.integers(0, 3, 80)
            for k in range(3):
                G.append(np.where(rng.random(80) < .05, rng.integers(0, 3, 80), x)); pos.append(b * 1_000_000 + 200 * k + 1); ch.append(c)
    ms = snps(np.array(G), ch, pos, klass="DEL")
    T = V.linkage_decay(ms, np.zeros(ms.n, bool), ms.samples, config.DEFAULTS["structural_variants"], 1).set_index("distance")
    assert T.loc["0-1,000 bp"].median_abs_r > .8 and T.loc["different chromosomes"].median_abs_r < .15 and T.loc["NEG-: fish shuffled within each call"].median_abs_r < .15
    assert T.loc["0-1,000 bp"].pairs == 360 and T.loc["1,000-10,000 bp"].state.startswith("NOT_ASSESSED")


def test_fit_of_offspring_genotypes_to_a_cross():
    assert V.fit_probability(5, 5, 0, .02) > .05 and V.fit_probability(0, 6, 0, .02) > .05 and V.fit_probability(10, 0, 10, .02) < .05
    assert math.isclose(V.fit_probability(3, 0, 0, .02), 1)


def test_shared_deletions_per_link():
    """families A and B share a parent that carries 60 rare deletions; every other family has its own"""
    rng = np.random.default_rng(8)
    fams = {f"F{i}": list(range(8 * i, 8 * i + 8)) for i in range(12)}
    n = 1400
    G = np.zeros((n, 96))
    owner = np.repeat(np.arange(14), 100)
    for f, v in enumerate(fams.values()):
        for own in [o for o in range(12) if o == f] + ([12] if f < 2 else []) + [13]:
            k = owner == own
            G[np.ix_(k, v)] = rng.random((k.sum(), 8)) < .5
    ms = snps(G, np.repeat([["c1", "c2"]], n // 2, 0).ravel(), np.arange(1, n + 1), klass="DEL")
    names = {f: [ms.samples[i] for i in v] for f, v in fams.items()}
    L, H = V.shared_per_link(ms, names, [("F0", "F1", "supported"), ("F2", "F3", "rejected")], None, config.DEFAULTS["structural_variants"], {frozenset(("F0", "F1")), frozenset(("F2", "F3"))}, 4)
    t = L.set_index(["family_a", "allele_frequency"])
    assert t.loc[("F0", "<= 0.1")].shared > 60 and str(t.loc[("F0", "<= 0.1")].above_null_95) == "True" and t.loc[("F2", "<= 0.1")].shared == 0
    assert t.loc[("F2", "all")].shared > 60 and 0.7 < t.loc[("F2", "all")].ratio_to_null < 1.3 and H[H.family_a == "F0"].shared.sum() == t.loc[("F0", "<= 0.1")].shared


def test_every_run_writes_both_folders(named_run):  # noqa: F811
    out = named_run[0]
    for folder, files in (("arrangements", ("diversity", "control_windows", "frequency_classes", "profile", "edge_interior", "subcluster_merge_sweep", "subcluster_combinations", "sample_columns")),
                          ("structural_variants", ("catalogue", "size_classes", "per_fish", "linkage_decay", "shared_deletions_per_link", "shared_deletions_per_link_and_chromosome"))):
        L = read(out, f"{folder}/layers.tsv")
        assert (L[L.layer != "caller agreement"].state == "RUN").all(), L.to_string()
        for f in files:
            assert len(read(out, f"{folder}/{f}.tsv")), f
    D = read(out, "arrangements/diversity.tsv")
    assert (D.state == "COMPUTED").any() and D[D.state == "COMPUTED"].fst.min() > D.fst_permuted_max.max()


def test_runs_without_the_inputs_say_so(run_relatedness_only):
    for folder in ("arrangements", "structural_variants"):
        L = read(run_relatedness_only, f"{folder}/layers.tsv")
        assert (L.state == "NOT_RUN").all() and L.note.str.len().min() > 5


def test_segregating_sites_from_likelihoods_need_evidence():
    """one fish with a single odd read is not a segregating SNP; three clear heterozygotes are"""
    D = np.array([[0] * 19 + [40], [3] * 17 + [100] * 3, [200] * 19 + [170], [0] * 10 + [200] * 10], np.uint8)
    ms = snps(np.rint(D / 100).astype(int), ["c"] * 4, [1, 2, 3, 4], D)
    one = np.ones((20, 1), np.float32)
    assert A.per_snp(A.Block(ms, np.arange(4), np.arange(20)), one, one, .5, 5)["seg0"][:, 0].tolist() == [False, True, False, True]
