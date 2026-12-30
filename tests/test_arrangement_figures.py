"""Figures of arrangements/ and structural_variants/: any number of intervals, any names, missing inputs"""
import os
import types

import numpy as np
import pandas as pd
import pytest

from broodlink.figures import FIGURES, arrangements as A, generic
from broodlink.figures.style import A4_H
from broodlink.io import MarkerSet
from test_exports import named_run  # noqa: F401

NEW = ["arrangement_diversity", "arrangement_profiles", "arrangement_subclusters", "structural_variant_map", "shared_deletions", "structural_variants"]


def save(d, folder, name, T):
    os.makedirs(os.path.join(d, folder), exist_ok=True)
    T.to_csv(os.path.join(d, folder, name + ".tsv"), sep="\t", index=False)


def calls(chroms, n=40):
    k = len(chroms) * n
    pos = np.tile(np.arange(1, n + 1) * 50_000, len(chroms))
    return MarkerSet("DEL", "DEL", "gt", "x", ["a", "b"], np.repeat(np.array(chroms, object), n), pos, pos + 900, np.arange(k).astype(object), np.ones((k, 2), np.int8))


def cohort(d, n, name="interval_{}", families=True):
    """tables as the two folders write them, for n intervals"""
    r = np.random.default_rng(1)
    iv = [name.format(k + 1) for k in range(n)]
    D = pd.DataFrame(dict(interval=iv, chrom="7", start=0, end=1_000_000, pi_0=r.uniform(.1, .3, n), pi_2=r.uniform(.1, .3, n), dxy=r.uniform(.3, .6, n), fst=r.uniform(.2, .8, n)))
    save(d, "arrangements", "diversity", D)
    P = pd.DataFrame([dict(interval=i, chrom="7", start=k * 200_000, end=(k + 1) * 200_000, place="inside" if 2 <= k < 6 else "left flank" if k < 2 else "right flank", fst=.5 if 2 <= k < 6 else .02) for i in iv for k in range(8)])
    save(d, "arrangements", "profile", P)
    save(d, "arrangements", "subcluster_merge_sweep", pd.DataFrame([dict(interval=i, genotype=g, individuals=20, before_merging=3, merge_2_sd=2, merge_4_sd=1) for i in iv for g in (0, 2)]))
    save(d, "arrangements", "subcluster_combinations", pd.DataFrame(dict(interval=iv, possible=6, realised=2)))
    save(d, "structural_variants", "size_classes", pd.DataFrame(dict(marker_set="DEL", marker_class="DEL", size_bp=["50-100", "100-500"], calls=[3, 9])))
    if families:
        save(d, "structural_variants", "shared_deletions_per_link", pd.DataFrame([dict(family_a=f"pond {k}", family_b=f"pond {k + 1}", link_status="supported", allele_frequency=c, shared=9, null_median=3, null_95=5, ratio_to_null=3., above_null_95=True, state="COMPUTED") for k in range(3) for c in ("all", "<= 0.1")]))
    return types.SimpleNamespace(out=str(d), sets=[calls(["7", "scaffold_with_a_long_name_1"])], genome={}, interval_coords=lambda: {i: ("7", 0, 1_000_000) for i in iv})


def draw(run):
    plt = generic._plt()
    out = {}
    for f in (A.fig_diversity, A.fig_profile, A.fig_subclusters, A.fig_genome_map, A.fig_shared, A.fig_variants):
        res = f(run, plt)
        out[f.__name__] = res if res is None or isinstance(res, str) else [x[1] for x in res] if isinstance(res, list) else [res[0]]
    return out


def inside_page(fig):
    """no text beyond the page"""
    fig.canvas.draw()
    w, h = fig.bbox.width, fig.bbox.height
    r = fig.canvas.get_renderer()
    bad = []
    hidden = {id(l) for a in fig.axes for ax in (a.xaxis, a.yaxis) for k in ax.get_major_ticks() if not min(ax.get_view_interval()) - 1e-9 <= k.get_loc() <= max(ax.get_view_interval()) + 1e-9 for l in (k.label1, k.label2)}
    for t in fig.findobj(lambda x: hasattr(x, "get_text") and x.get_visible() and x.get_text().strip()):
        if id(t) in hidden:
            continue
        b = t.get_window_extent(r)
        if b.x0 < -2 or b.y0 < -2 or b.x1 > w + 2 or b.y1 > h + 2:
            a = getattr(t, "axes", None)
            if a is None or a.axison:
                bad.append(t.get_text())
    return bad


@pytest.mark.parametrize("n,name,pages", [(1, "a_very_long_interval_name_from_another_program_{}", 1), (45, "LG{}", 2)])
def test_any_number_of_intervals(tmp_path, n, name, pages):
    R = draw(cohort(tmp_path, n, name))
    assert all(isinstance(x, list) for x in R.values()), R
    assert len(R["fig_diversity"]) == pages and len(R["fig_subclusters"]) == pages and len(R["fig_genome_map"]) == 1
    for figs in R.values():
        for f in figs:
            assert f.get_size_inches()[1] * 25.4 <= A4_H + .1
            assert not inside_page(f)


def test_absent_input_gives_a_reason(tmp_path):
    R = draw(cohort(tmp_path / "x", 3, families=False))
    assert isinstance(R["fig_shared"], str) and isinstance(R["fig_variants"], list)
    R = draw(types.SimpleNamespace(out=str(tmp_path / "nothing"), sets=[], genome={}, interval_coords=dict))
    assert all(isinstance(x, str) and len(x) > 20 for x in R.values())


def test_figures_from_a_run(named_run):  # noqa: F811
    out, *_ = named_run
    R = draw(types.SimpleNamespace(out=out, sets=[calls(["chr1"])], genome={"chr1": 7_500_000}, interval_coords=dict))
    assert all(isinstance(R[k], list) for k in ("fig_diversity", "fig_profile", "fig_genome_map", "fig_shared", "fig_variants")), R
    assert not [b for k in R.values() if isinstance(k, list) for f in k for b in inside_page(f)]
    assert [x[0] for x in FIGURES[-7:-1]] == NEW                     # appended: earlier numbers do not change
