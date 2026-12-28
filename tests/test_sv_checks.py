"""structural_variants/: blocks, second caller, fit to a cross, sharing settings, sibling concordance"""
import numpy as np
import pandas as pd

from broodlink import config, sv_checks as X
from broodlink.cli import main
from conftest import DATA, read
from test_arrangements import snps

C = config.DEFAULTS["structural_variants"] | dict(block_sign_flips=199, concordance_draws=200)


def calls(G, chrom, pos, end, ids=None, klass="DEL"):
    m = snps(np.asarray(G), chrom, pos, klass=klass)
    m.end = np.array(end)
    if ids:
        m.ids = np.array(ids, object)
    return m


def test_planted_blocks_are_found_and_none_after_shuffling():
    rng = np.random.default_rng(1)
    G, pos = [], []
    for b in range(6):                                            # six blocks of four calls, 5 Mb apart; then 40 single calls
        x = rng.integers(0, 3, 90)
        for k in range(4):
            G.append(np.where(rng.random(90) < .03, rng.integers(0, 3, 90), x)); pos.append(5_000_000 * b + 50_000 * k + 1)
    for k in range(40):
        G.append(rng.integers(0, 3, 90)); pos.append(40_000_000 + 100_000 * k)
    ms = calls(G, ["7"] * len(G), pos, np.array(pos) + 300)
    fam = [f"F{i // 6}" for i in range(90)]
    T, B = X.blocks([ms], np.zeros(ms.n, bool), ms.samples, fam, C, 1)
    t = T.set_index("abs_r_at_least").loc[.8]
    assert t.blocks == 6 and t.calls_in_blocks == 24 and t.blocks_fish_shuffled == 0
    assert B.start.tolist() == [5_000_000 * b for b in range(6)] and (B.loci == 4).all() and B.end[0] == 150_301 and set(B.classes) == {"DEL:4"}
    inside = np.array(pos) < 5_000_000
    assert X.blocks([ms], inside, ms.samples, fam, C, 1)[0].set_index("abs_r_at_least").loc[.8].blocks == 5


def test_overlapping_copies_of_one_call_are_one_locus():
    x = np.random.default_rng(2).integers(0, 3, 60)
    G = [x] * 4 + [np.random.default_rng(k).integers(0, 3, 60) for k in range(10, 20)]
    ms = calls(G, ["a"] * 14, [100, 110, 120, 130] + list(range(2_000_000, 12_000_000, 1_000_000)), [900] * 4 + list(range(2_000_100, 12_000_100, 1_000_000)))
    assert X.blocks([ms], np.zeros(14, bool), ms.samples, [""] * 60, C, 1)[0].blocks.max() == 0


def test_a_block_carried_by_one_family_is_flagged():
    rng = np.random.default_rng(3)
    base = np.zeros(80, int)
    base[:8] = 2                                                  # carried by one family only
    G = [base] * 4 + [rng.integers(0, 3, 80) for _ in range(10)]
    ms = calls(G, ["a"] * 14, [1 + 10_000 * k for k in range(4)] + list(range(2_000_000, 12_000_000, 1_000_000)), [100 + 10_000 * k for k in range(4)] + list(range(2_000_100, 12_000_100, 1_000_000)))
    T, B = X.blocks([ms], np.zeros(14, bool), ms.samples, [f"F{i // 8}" for i in range(80)], C, 1)
    assert T.set_index("abs_r_at_least").loc[.8].blocks_carried_by_one_family == 1 and B.families_of_carriers.tolist() == [1]


def test_second_caller_matches_and_carriers():
    A = calls([[0, 1, 2], [1, 1, 0], [0, 0, 1]], ["1", "1", "2"], [1000, 5000, 1000], [2000, 5400, 2000])
    B = calls([[-1, 1, 1], [-1, 1, -1], [1, 1, 1]], ["1", "1", "3"], [1100, 5000, 1000], [2000, 5900, 2000])
    idx, ro = X.best_match(A, B, 100)
    assert idx.tolist() == [0, 1, -1] and np.allclose(ro, [.9, 400 / 900, 0])
    T, F = X.caller_agreement([A], [B], C)
    a = T[T.size_bp == "all"].iloc[0]
    assert (a.calls, a["matched_overlap_0.5"], a["matched_overlap_0.8"], a.calls_of_second_file) == (3, 1, 1, 3)
    F = F.set_index("individual")
    assert F.carried_in_both.tolist() == [0, 1, 1] and np.isnan(F.same_copies["f0"]) and F.same_copies["f1"] == 1 and F.same_copies["f2"] == 0


def test_a_long_call_that_starts_early_is_not_missed():
    A = calls([[1]], ["1"], [5000], [6000])
    B = calls([[1]] * 3, ["1"] * 3, [100, 4000, 5500], [200, 6100, 5600])
    assert X.best_match(A, B, 100)[0][0] == 1
    B = calls([[1]] * 2, ["1"] * 2, [4900, 4950], [6050, 4960])   # a short call after the long one must not hide it
    assert X.best_match(A, B, 100)[0][0] == 0


def test_planted_miscall_is_reported():
    rng = np.random.default_rng(4)
    fam = {f"F{i}": [f"f{k}" for k in range(12 * i, 12 * i + 12)] for i in range(6)}
    G = np.vstack([np.concatenate([rng.binomial(1, .5, 12) + rng.binomial(1, .5, 12) for _ in range(6)]) for _ in range(200)] + [np.tile([0, 2], 36)])      # last call: 0/0 and 1/1 only, no heterozygote
    ms = calls(G, ["c"] * 201, np.arange(201) * 1000 + 1, np.arange(201) * 1000 + 500, [f"d{i}" for i in range(201)])
    P, V, D = X.cross_misfit(ms, fam, C, 4)
    assert (P.share_not_fitting < .1).all() and V.variant_id[0] == "d200" and V.families_not_fitting[0] == 6
    assert D.calls.sum() == 201 and np.isclose(D.expected_if_independent.sum(), 201)


def test_sibs_are_more_alike_than_random_sets_and_no_family_says_so():
    rng = np.random.default_rng(5)
    fam = {f"F{i}": [f"f{k}" for k in range(6 * i, 6 * i + 6)] for i in range(9)}
    p = rng.integers(0, 3, (300, 9, 2))
    G = np.hstack([np.stack([rng.binomial(1, p[:, i, 0] / 2) + rng.binomial(1, p[:, i, 1] / 2) for _ in range(6)], 1) for i in range(9)])
    ms = calls(G, np.repeat(["x", "y"], 150), np.arange(300) + 1, np.arange(300) + 50)
    T = X.sibling_concordance(ms, fam, C, 1)
    assert len(T) == 18 and (T.P < .02).all() and (T.mean_concordance > T.random_max).mean() > .8
    assert X.sibling_concordance(ms, {}, C, 1).state[0].startswith("NOT_ASSESSED") and X.cross_misfit(ms, {}, C, 4)[0].state[0].startswith("NOT_ASSESSED")
    assert X.sibling_concordance(ms, dict(list(fam.items())[:3]), C, 1).state.str.startswith("NOT_ASSESSED").all()


def test_sharing_settings_see_a_planted_link():
    rng = np.random.default_rng(6)
    n, fam = 600, {f"F{i}": [f"f{k}" for k in range(5 * i, 5 * i + 5)] for i in range(12)}
    has = rng.random((n, 12)) < .2
    has[:, 1] = has[:, 0]
    G = np.hstack([(rng.random((n, 5)) < .6) * has[:, [i]] for i in range(12)]).astype(int)
    ms = calls(G, np.repeat(["1", "2", "3"], 200), np.arange(n) + 1, np.arange(n) + 50)
    T = X.sharing_settings(ms, fam, [("F0", "F1", "supported")], None, C, {frozenset(("F0", "F1"))}, 4)
    assert len(T) == 6 and set(T.null_matched_on) == {"family size"} and (T.cells == 3).all() and (T.above_null_maximum == 3).all()


def test_run_with_a_second_caller(tmp_path, quick_cfg):
    import os
    sv = os.path.join(DATA, "sv.vcf.gz")
    base = ["run", "--relatedness", os.path.join(DATA, "relatedness.tsv"), "--gt", sv, "--config", quick_cfg, "--no-figures", "--no-inversion-scan", "-q"]
    main([*base, "--compare-vcf", sv, "--out", str(tmp_path / "a")])
    main([*base, "--out", str(tmp_path / "b")])
    T = read(str(tmp_path / "a"), "structural_variants/caller_agreement.tsv")
    assert (T["share_overlap_0.8"] == 1).all() and (read(str(tmp_path / "a"), "structural_variants/caller_agreement_per_fish.tsv").same_copies == 1).all()
    for f in ("05_network/network_links.tsv", "04_audit/audit_edges.tsv"):      # the second file changes nothing else
        assert read(str(tmp_path / "a"), f).equals(read(str(tmp_path / "b"), f))
    for f in ("linkage_blocks_by_threshold", "cross_misfit_per_family", "cross_misfit_distribution", "sharing_settings", "sibling_concordance", "missing_cutoffs"):
        assert len(read(str(tmp_path / "b"), f"structural_variants/{f}.tsv")), f
