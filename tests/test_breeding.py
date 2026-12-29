"""Folder breeding/: component markers with planted answers, and the default files of a run."""
import os

import numpy as np
import pandas as pd

from broodlink import breeding as B, config
from broodlink.io import MarkerSet
from conftest import read
from test_exports import named_run  # noqa: F401


def test_microsatellite_known_answers():
    u = {2: 6, 3: 5, 4: 5}
    assert B.microsatellite("GGT" + "CA" * 8 + "GGT", u) == ("CA", 8, 3, 19)
    assert B.microsatellite("TT" + "GATA" * 6 + "CC", u)[:2] == ("GATA", 6)
    assert B.microsatellite("G" + "A" * 40 + "G", u) is None and B.microsatellite("CACACACAGGTT", u) is None


class Ref:
    index = {"c1": 1}
    seq = "ACGTTGCA" * 100 + "CA" * 10 + "GGTTCAGT" * 100

    def fetch(self, c, a, b):
        return self.seq[max(0, a):b]


def cohort(signal, seed=1):
    rng = np.random.default_rng(seed)
    fam = np.repeat([f"F{i}" for i in range(9)], 5).astype(object)
    comp = np.repeat(["CC1", "CC2", "CC3"], 15).astype(object)
    n = 300
    p = np.full((n, 45), .3)
    if signal:
        for g, c in enumerate(("CC1", "CC2", "CC3")):
            p[g * 10:(g + 1) * 10] = np.where(comp == c, .9, .05)
    G = rng.binomial(2, p).astype(np.int8)
    G[0, :3] = -1
    pos = np.arange(n) * 2_000_000 + 811
    ms = MarkerSet("INS (gt)", "INS", "gt", "x", [f"i{k}" for k in range(45)], np.array(["c1"] * n), pos, pos, np.array([f"v{k}" for k in range(n)]), G)
    return ms, ms.samples, fam, comp


def test_POS_planted_markers_are_found_and_assign_left_out_families():
    ms, fish, fam, comp = cohort(True)
    c = dict(config.DEFAULTS["breeding"], markers_per_group=5)
    P, who, S = B.component_markers([ms], fish, fam, comp, c, 1, Ref())
    for g, k in (("CC1", 0), ("CC2", 1), ("CC3", 2)):
        v = P[P.component == g].variant_id.str[1:].astype(int)
        assert len(v) == 5 and v.between(k * 10, k * 10 + 9).all()
    s = S.iloc[0]
    assert s.share_right_component > .95 and s.share_right_permuted_mean < .6 and s.P < .06 and s.marker_class == "INS"
    r = P[P.variant_id == "v0"]
    if len(r):
        assert r.microsatellite.iloc[0] == "(CA)11"          # the CA before the planted (CA)10 belongs to the repeat


def test_NEG_no_signal_assigns_at_chance():
    ms, fish, fam, comp = cohort(False)
    S = B.component_markers([ms], fish, fam, comp, config.DEFAULTS["breeding"], 1)[2].iloc[0]
    assert S.share_right_component < .65 and S.P > .05


def test_equal_differences_are_picked_by_position_not_by_row():
    chrom, pos = np.array(["c2", "c1", "c1", "c1"]), np.array([50, 900, 100, 500])
    d = np.array([[.5], [.5], [.5], [.9]])
    want = [("c1", 500), ("c1", 100), ("c1", 900)]
    for o in ([0, 1, 2, 3], [3, 2, 1, 0], [2, 0, 3, 1]):
        assert [(chrom[o][r], pos[o][r]) for r in B.pick(d[o], chrom[o], pos[o], 3, 10)[0]] == want


def test_single_family_component_is_not_assessed():
    ms, fish, fam, comp = cohort(True)
    comp = comp.copy()
    comp[fam == "F8"] = "CC4"
    who = B.component_markers([ms], fish, fam, comp, dict(config.DEFAULTS["breeding"], panel_permutations=2), 1)[1]
    assert who[who.family == "F8"].state.str.startswith("NOT_ASSESSED").all()


def test_every_run_writes_the_breeding_folder(named_run):  # noqa: F811
    out = named_run[0]
    L = read(out, "breeding/layers.tsv")
    assert (L.state == "RUN").all(), L.to_string()
    for f in ("crossing_pairs", "crossing_group_matrix", "crossing_rule_cost", "crossing_plans", "crossing_plan_pairs", "component_markers", "component_assignment", "component_marker_summary"):
        assert len(read(out, f"breeding/{f}.tsv")), f
    q = read(out, "breeding/crossing_plan_pairs.tsv")
    assert (q.theta < .0884).all()
    assert os.path.exists(os.path.join(out, "breeding", "README.txt"))
