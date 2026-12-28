"""component diversity, sampling schemes, marker priority: known answers and controls."""
import numpy as np
import pytest

from broodlink import diversity as D
from broodlink.crossing import NO_GROUP
from conftest import read
from test_exports import named_run  # noqa: F401


def world(seed=1):
    fam = np.repeat([f"F{i}" for i in range(8)], 4).astype(object)
    comp = np.repeat(["A", "B"], 16).astype(object)
    rng = np.random.default_rng(seed)
    K = rng.integers(0, 3, (32, 3)).astype(float)
    K[:, 0] = np.where(comp == "A", 0, 2)                        # POS: everything between components
    K[:, 1] = np.tile([0, 1, 1, 2], 8)                           # NEG: every family alike
    return K, fam, comp


def test_known_partition():
    K, fam, comp = world()
    t = D.component_diversity(K, ["pos", "neg", "rnd"], fam, comp, 400, 1).set_index("interval")
    assert t.entropy_within_components["pos"] == 0 and t.entropy_between_components["pos"] == pytest.approx(np.log(2) / np.log(3))
    assert (t.HT["pos"], t.HS["pos"], t.HO["pos"]) == (.5, 0, 0) and t.P_between["pos"] < .06
    assert t.entropy_between_components["neg"] == pytest.approx(0, abs=1e-12) and t.P_between["neg"] == 1 and t.HO["neg"] == .5
    assert np.allclose(t.entropy_total, t.entropy_within_components + t.entropy_between_components)


def test_missing_karyotype_is_not_a_class():
    K, fam, comp = world()
    K[:5, 1] = np.nan
    t = D.component_diversity(K, ["a", "b", "c"], fam, comp, 10, 1)
    assert list(t.individuals) == [32, 27, 32]
    assert D.component_diversity(K, ["a", "b", "c"], fam, np.full(32, NO_GROUP, object), 10, 1).state[0].startswith("NOT_ASSESSED")


def test_sampling_known_numbers():
    K, fam, comp = world()
    S = {"family private": np.stack([fam == f for f in sorted(set(fam))]), "common": np.ones((3, 32), bool)}
    t, need = D.sampling(S, fam, comp, 50, 1)
    need = need.set_index(["metric", "scheme"])
    assert need.individuals_for_99pct["family private", "one per family"] == 8            # one fish of each family is exactly enough
    assert need.individuals_for_99pct["family private", "family by family"] == 29         # the last family comes in with fish 29
    assert (need.xs("common").individuals_for_99pct == 1).all()
    x = t[t.metric == "family private"]
    assert (x.groupby("scheme").states_mean.last() == 8).all() and (x.groupby("scheme").states_mean.apply(lambda v: v.is_monotonic_increasing)).all()


def test_hwe_exact_known_value():
    from scipy.stats import chi2
    assert D.hwe_exact(25, 50, 25) == pytest.approx(1) and D.hwe_exact(50, 0, 50) < 1e-20 and np.isnan(D.hwe_exact(10, 0, 0))
    n0, n1, n2 = 298, 489, 213                                    # MN blood group example (Hartl and Clark): chi-square 0.222
    p = (2 * n0 + n1) / 2000
    e = np.array([p * p, 2 * p * (1 - p), (1 - p) ** 2]) * 1000
    assert D.hwe_exact(n0, n1, n2) == pytest.approx(chi2.sf(((np.array([n0, n1, n2]) - e) ** 2 / e).sum(), 1), abs=.05)


def test_priority():
    K = np.array([[0] * 18 + [1, 2], [0] * 5 + [1] * 10 + [2] * 5, [0] * 18 + [1, 2], [0] * 5 + [1] * 10 + [2] * 5], float).T
    t = D.priority(K, list("abcd"), np.arange(20), {"a": "main", "b": "relaxed", "c": "no product at the locus"}).set_index("interval").priority.str[:2]
    assert t.to_dict() == {"a": "P1", "b": "P3", "c": "P2", "d": "P4"}


def test_files_of_a_run(named_run):  # noqa: F811
    for f in ("component_diversity", "marker_priority", "sampling_schemes", "sampling_individuals_needed"):
        assert len(read(named_run[0], f"breeding/{f}.tsv")), f
