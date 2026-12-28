"""Folder heldout/: families, slots and links with planted answers, and the default files of a run."""
import os

import numpy as np
import pandas as pd
import pytest

from broodlink import config, heldout as H
from broodlink.io import MarkerSet
from conftest import read

C = dict(config.DEFAULTS["heldout"], n_splits=30, n_split_controls=20, n_loo_controls=10, n_pseudo_chains=40, n_bootstrap=400, n_wrong_edges=10)


def cohort(slot, n=1200, seed=3, swap=False):
    """14 families of 6 fish; F1 = P x A, F2 = P x Q, F3 = P x B (same), Q x B (chain) or unrelated (none); F4 to F14 unrelated.
    swap: one fish of F5 is written under F6."""
    rng = np.random.default_rng(seed)
    p = rng.uniform(.1, .9, n)
    par = rng.random((40, n, 2)) < p[:, None]
    cross = {f"F{k}": (2 * k, 2 * k + 1) for k in range(4, 15)} | {"F1": (0, 1), "F2": (0, 2), "F3": {"same": (0, 3), "chain": (2, 3), "none": (4, 5)}[slot]}
    G, fam = [], []
    for f, (a, b) in cross.items():
        for _ in range(6):
            G.append(par[a, np.arange(n), rng.integers(0, 2, n)].astype(np.int8) + par[b, np.arange(n), rng.integers(0, 2, n)])
            fam.append(f)
    G = np.array(G, np.int8).T
    G[rng.random(G.shape) < .03] = -1
    fish = [f"i{k:03d}" for k in range(len(fam))]
    if swap:
        fam[fam.index("F5")] = "F6"
    members = {}
    for s, f in zip(fish, fam):
        members.setdefault(f, []).append(s)
    z = np.arange(n)
    k = n // 2
    return H.Loci([(c, MarkerSet(c, c, "gt", "x", fish, np.array([f"c{i % 12:02d}" for i in z[w]]), z[w], z[w], z[w].astype(str), G[w])) for c, w in (("DEL", slice(0, k)), ("INV", slice(k, n)))], members, .03), members


def test_known_answer_context_equals_the_full_sum():
    """every model against the sum over the four parents written out, two loci"""
    L, _ = cohort("same", n=40)
    mem = [L.members[f] for f in ("F1", "F2", "F3")]
    pri, _ = L.prior(np.concatenate(mem))
    CC = [L.C(i) for i in mem]
    m = [(pri[:, None, :] * c).sum(2) for c in CC]
    for model, full in (("M_same", "mp,ma,mq,mb,mpa,mpq,mpb->m"), ("M_chain", "mp,ma,mq,mb,mpa,mpq,mqb->m")):
        want = np.einsum(full, pri, pri, pri, pri, *CC)
        for t in range(3):
            assert np.allclose((H.context(pri, m, CC, model, t) * CC[t]).sum((1, 2)), want)
    iso = np.einsum("mp,mq,mpq->m", pri, pri, CC[0])
    assert np.allclose((H.context(pri, m, CC, "isolated", 0) * CC[0]).sum((1, 2)), iso)


def test_withheld_genotype_enters_nothing():
    L, _ = cohort("same", n=60)
    a = H.leave_fish_out(L, ("F1", "F2", "F3"), ("M_same",))[0]
    h = L.members["F1"][0]
    obs = L.G[:, h].copy()
    L.G[:, h] = np.where(obs < 0, obs, 2 - obs)
    L.code[:, h] = np.where(L.G[:, h] < 0, 3, L.G[:, h])
    b = H.leave_fish_out(L, ("F1", "F2", "F3"), ("M_same",))[0]
    het = obs == 1                                               # unchanged genotypes keep their probability
    assert np.allclose(a["M_same"][het], b["M_same"][het]) and np.isnan(a["M_same"][obs < 0]).all()


def test_POS_NEG_family_compatibility():
    L, _ = cohort("none", swap=True)
    F, X, W, S = H.compatibility(L, C, np.random.default_rng(1))
    assert (F.n_splits[F.n == 6] == 25).all() and (F.mean_LLR_all_classes > 0).all() and (F.state == "COMPUTED").all()
    bad = W[W.LLR_all_classes < 0]
    assert list(bad.family) == ["F6"] and len(W) == 84              # the planted wrong fish, no other
    s = S.set_index("marker_class").loc["all_classes"]
    assert s.fish_LLR_negative == 1 and s.controls_LLR_negative_share > .95 and s.split_controls_positive_share < .05
    assert F.P_control.max() <= 2 / 21


def test_compatibility_needs_enough_fish():
    L, _ = cohort("none", n=200)
    L.members = {"F1": L.members["F1"][:2], "F2": L.members["F2"][:3]}
    F, X, W, S = H.compatibility(L, C, np.random.default_rng(1))
    assert F.state.str.startswith("NOT_ASSESSED").all() and len(W) == 3 and not len(X) and np.isnan(S.split_controls_positive_share).all()


LINKED = {frozenset(x) for x in (("F1", "F2"), ("F2", "F3"), ("F1", "F3"))}


@pytest.mark.parametrize("slot,call", [("same", "M_same favoured"), ("chain", "M_chain favoured")])
def test_POS_slots(slot, call):
    L, _ = cohort(slot)
    ch, n = H.pseudo_chains(L, LINKED, "F2", C, np.random.default_rng(1))
    assert len(ch) == 40 and n > 400 and all(frozenset(p) not in LINKED for x, y, z in ch for p in ((x, y), (y, z), (x, z)))
    fish, T, N = H.topology(L, ("F1", "F2", "F3"), ch, C, np.random.default_rng(1))
    assert T.slot_call.iloc[0] == call and len(fish) == 18 and T.P_smallest_attainable.iloc[0] == pytest.approx(1 / 41)
    O, _ = H.one_family_out(L, ("F1", "F2", "F3"), ch, C, np.random.default_rng(1))
    o = O[(O.quantity == "M_same - M_chain") & (O.position == "end_b")].iloc[0]
    assert (o["mean"] > 0) == (slot == "same") and (o.P_null_ge if slot == "same" else o.P_null_le) < .05


def test_NEG_unlinked_path_is_unresolved():
    L, _ = cohort("none")
    ch, _ = H.pseudo_chains(L, set(), "F5", C, np.random.default_rng(1))
    T = H.topology(L, ("F4", "F5", "F6"), ch, C, np.random.default_rng(1))[1]
    assert T.slot_call.iloc[0] == "unresolved" and .05 < T.P_null_ge.iloc[0] and .05 < T.P_null_le.iloc[0]


def test_POS_NEG_leave_one_edge_out():
    L, _ = cohort("same")
    E, N = H.one_edge_out(L, [("F1", "F2", "supported"), ("F7", "F8", "supported")], LINKED, C, np.random.default_rng(1))
    a, b = E.iloc[0], E.iloc[1]
    assert a.gain > 0 and a.ci_low > 0 and a.P_null_ge == pytest.approx(1 / (1 + a.null_n)) and a.brier_edge < a.brier_removed
    assert b.gain < 0 and b.P_null_ge > .05 and {"gain_DEL", "gain_INV"} <= set(E)
    few = dict(C, min_null=50)
    assert H.one_edge_out(L, [("F1", "F2", "supported")], LINKED, few, np.random.default_rng(1))[0].null_state.iloc[0].startswith("NOT_ASSESSED")
    few = dict(C, min_fish_outside=1000)
    assert H.one_edge_out(L, [("F1", "F2", "supported")], LINKED, few, np.random.default_rng(1))[0].state.iloc[0].startswith("NOT_ASSESSED")


def test_two_edge_paths_and_eligibility():
    E = pd.DataFrame([("F1", "F2", 6, "supported"), ("F2", "F3", 6, "supported"), ("F1", "F3", 6, "Gate-1 only"), ("F3", "F4", 6, "rejected"), ("F3", "F5", 3, "supported")], columns=["unit_a", "unit_b", "min_n", "status"])
    P = H.two_edge_paths(E, 4)
    assert len(P) == 3 and P.eligible.sum() == 1 and tuple(P.iloc[0][["end_a", "center", "end_b"]]) == ("F1", "F2", "F3") and P.link_between_ends.iloc[0] == "Gate-1 only"
    assert P.slot_status[~P.eligible].str.startswith("NOT_ELIGIBLE").all()
    assert not len(H.two_edge_paths(E.iloc[:1], 4))


def test_too_few_chromosomes_give_no_interval():
    L, _ = cohort("same", n=100)
    L.blocks = L.blocks[:3]
    v = np.where(np.isin(np.arange(L.n), np.concatenate(L.blocks)), 1., np.nan)
    r = H.block_ci(L, v, C, np.random.default_rng(1))
    assert r["mean"] == 1 and np.isnan(r["ci_low"])


def test_a_run_writes_the_folder(run_with_haplotypes, run_relatedness_only, run_snp_indel_only):
    d = os.path.join(run_with_haplotypes, "heldout")
    lay = read(run_with_haplotypes, "heldout/layers.tsv").set_index("layer").state
    assert lay["family compatibility"] == "RUN" and lay["leave one edge out"] == "RUN"
    with open(os.path.join(d, "leave_one_edge_out.tsv"), encoding="utf-8") as fh:
        head = [x for x in fh if x.startswith("#")]
    assert any("[EXPERIMENTAL]" in x for x in head) and any("n_wrong_edges = 10" in x and "seed = 1" in x for x in head)
    S = read(run_with_haplotypes, "heldout/compatibility_summary.tsv").set_index("marker_class")
    assert "HAPLOTYPE" in S.index and S.fish_LLR_negative["all_classes"] == 0
    E = read(run_with_haplotypes, "heldout/leave_one_edge_out.tsv")
    assert (E[E.link_status == "supported"].gain > E[E.link_status == "supported"].null_mean).all()
    assert set(read(run_relatedness_only, "heldout/layers.tsv").state) == {"NOT_RUN"}
    m = read(run_snp_indel_only, "heldout/marker_classes.tsv")
    assert m.note.str.contains("audit half").any()
