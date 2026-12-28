"""`broodlink crossing`: planted karyotypes with known offspring expectations."""
import numpy as np
import pandas as pd
import pytest

from broodlink import crossing as X
from broodlink.cli import main


def W(t, p, **k):
    t.to_csv(p, sep="\t", **k)
    return str(p)


def R(p):
    return pd.read_csv(p, sep="\t", comment="#")


def cohort(tmp, sex=True):
    """8 fish, 4 families of two, 2 groups. Intervals: f1 and f2 focal, o1 other (group A = 0, group B = 2)."""
    fish = [f"x{i}" for i in range(8)]
    K = pd.DataFrame(dict(f1=[0, 1, 0, 1, 2, 1, 2, 1], f2=[0, 1, 0, 0, 0, 1, 2, 0], o1=[0, 0, 0, 0, 2, 2, 2, 2]), index=fish)
    th = pd.DataFrame([(fish[i], fish[j], .25 if i // 2 == j // 2 else .01) for i in range(8) for j in range(i + 1, 8)], columns=["id1", "id2", "theta"])
    g = pd.DataFrame(dict(id=fish, family=[f"F{i // 2}" for i in range(8)], group=list("AAAABBBB"), sex=list("MFMFMFMF")))
    f = pd.DataFrame(dict(interval=["f1", "f2"], chrom=["c1", "c2"]))
    return ["--karyotypes", W(K, tmp / "k.tsv", index_label="id"), "--kinship", W(th, tmp / "t.tsv", index=False), "--groups", W(g, tmp / "g.tsv", index=False), "--focal", W(f, tmp / "f.tsv", index=False)]


def test_POS_known_mendelian_expectations(tmp_path):
    main(["crossing", *cohort(tmp_path), "--random-plans", "3", "--permutations", "50", "--out", str(tmp_path / "o")])
    T = R(tmp_path / "o" / "CROSSING_PAIRS.tsv").set_index(["id1", "id2"])
    assert len(T) == 28
    a = T.loc[("x0", "x4")]                                              # 0 x 2, 0 x 0, 0 x 2
    assert a.expected_n_het_focal == 1 and a.P_offspring_1_het_focal == 1 and a.expected_het_share_others == 1 and abs(a.expected_het_share - 2 / 3) < 1e-5
    b = T.loc[("x1", "x5")]                                              # 1 x 1 at both focal intervals: number of HET = binomial(2, 0.5)
    assert np.allclose(b[["P_offspring_0_het_focal", "P_offspring_1_het_focal", "P_offspring_2_het_focal"]].astype(float), [.25, .5, .25]) and b.parental_het_load == 4
    assert T.loc[("x0", "x1")].kinship_rule == "no" and T.loc[("x0", "x2")].kinship_rule == "yes"


def test_POS_matrix_rules_and_plans(tmp_path):
    main(["crossing", *cohort(tmp_path), "--random-plans", "3", "--permutations", "50", "--out", str(tmp_path / "o")])
    M = R(tmp_path / "o" / "CROSSING_GROUP_MATRIX.tsv").set_index(["group1", "group2"])
    assert M.pairs.to_dict() == {("A", "A"): 6, ("A", "B"): 16, ("B", "B"): 6} and M.pairs_same_family[("A", "A")] == 2
    C = R(tmp_path / "o" / "CROSSING_RULE_COST.tsv")
    assert C.pairs[1] == 24 and C.individuals_with_a_partner[2] == 4      # fish with no HET focal interval: x0, x2, x4, x6
    P = R(tmp_path / "o" / "CROSSING_PLANS.tsv")
    best = P[P.plan == "fewest heterokaryotypic focal intervals"].iloc[0]
    ref = P[P.plan.str.startswith("reference")]
    assert best.pairs == 4 and len(ref) == 3 and (ref.mean_expected_n_het_focal >= best.mean_expected_n_het_focal - 1e-9).all()
    q = R(tmp_path / "o" / "CROSSING_PLAN_PAIRS.tsv")
    for _, d in q.groupby("plan"):
        assert not pd.concat([d.id1, d.id2]).duplicated().any() and (d.theta < .0884).all()


def test_NEG_missing_karyotype_is_not_zero(tmp_path):
    a = cohort(tmp_path)
    K = pd.read_csv(tmp_path / "k.tsv", sep="\t", index_col=0).astype(float)
    K.loc["x0", "f1"] = np.nan
    W(K, tmp_path / "k.tsv", index_label="id")
    main(["crossing", *a, "--random-plans", "1", "--permutations", "10", "--out", str(tmp_path / "o")])
    T = R(tmp_path / "o" / "CROSSING_PAIRS.tsv")
    d = T[T.id1 == "x0"]
    assert d.expected_n_het_focal.isna().all() and d.n_het_focal1.isna().all() and d.focal_state.str.startswith("NOT_ASSESSED").all() and (d.intervals_called_in_both == 2).all()


def test_use_sex_and_dependent_intervals_are_reported(tmp_path, capsys):
    a = cohort(tmp_path)
    W(pd.DataFrame(dict(interval=["f1", "f2"], chrom=["c1", "c1"])), tmp_path / "f.tsv", index=False)
    main(["crossing", *a, "--use-sex", "--random-plans", "1", "--permutations", "10", "--out", str(tmp_path / "o")])
    assert "NOT INDEPENDENT" in capsys.readouterr().out
    q = R(tmp_path / "o" / "CROSSING_PLAN_PAIRS.tsv")
    assert set(q.sexes) <= {"MxF", "FxM"}


def test_group_null_POS_structured_and_NEG_random():
    rng = np.random.default_rng(3)
    fam = np.repeat([f"F{i}" for i in range(12)], 4).astype(object)
    comp = np.repeat(["A", "B"], 24).astype(object)
    i, j = np.triu_indices(48, 1)
    for structured in (True, False):
        p = np.where(comp == "A", .1, .9)[:, None] if structured else .5
        K = rng.binomial(2, np.broadcast_to(p, (48, 30))).astype(float)
        T = X.pair_table([str(k) for k in range(48)], K, i, j, np.zeros(len(i)), [], fam, comp, .0884)
        P = X.matrix_null(T, fam, comp, i, j, 200, 1).P_greater[0]
        assert P < .02 if structured else P > .02


def test_bad_inputs_stop(tmp_path):
    a = cohort(tmp_path)
    W(pd.DataFrame(dict(interval=["zz"])), tmp_path / "f.tsv", index=False)
    with pytest.raises(SystemExit):
        main(["crossing", *a, "--out", str(tmp_path / "o")])


def test_square_matrix_equals_pair_table(tmp_path):
    a = cohort(tmp_path)
    t = R(tmp_path / "t.tsv")
    f = [f"x{i}" for i in range(8)]
    m = pd.DataFrame(.5, index=f, columns=f)
    for r in t.itertuples():
        m.loc[r.id1, r.id2] = m.loc[r.id2, r.id1] = r.theta
    W(m, tmp_path / "m.tsv", index_label="id")
    i, j, th = X._pairs(tmp_path / "m.tsv", f)
    i2, j2, th2 = X._pairs(tmp_path / "t.tsv", f)
    assert dict(zip(zip(i, j), th)) == dict(zip(zip(i2, j2), th2))
