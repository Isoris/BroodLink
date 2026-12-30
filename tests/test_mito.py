"""`broodlink mito`: planted mitochondrial types, wrong fish, shared mothers and fathers; every input form; refusals."""
import os

import numpy as np
import pandas as pd
import pytest

from broodlink import mito as M
from broodlink.cli import main

B = "ACGT"
FAM = {"F1": 0, "F2": 0, "F3": 0, "F4": 0, "F5": 0, "F6": 0, "F7": 1, "F8": 1, "F9": 0}       # type of the mother; F7 and F8 share the rare one
LINKS = [("F7", "F8"), ("F1", "F2"), ("F9", "F7")]


def cohort(n_sites=600, n_diff=40, per=3, wrong=True, seed=3):
    rng = np.random.default_rng(seed)
    a = rng.integers(0, 4, n_sites); b = a.copy(); d = rng.choice(n_sites, n_diff, replace=False); b[d] = (b[d] + 1) % 4
    fish, fam, seq = [], [], []
    for f, t in FAM.items():
        for k in range(per):
            fish.append(f"{f}_{k}"); fam.append(f); seq.append((b if t else a).copy())
    if wrong:
        seq[fish.index("F3_1")] = b.copy()                                                   # a fish of another mother
    return fish, fam, np.array(seq)


def put(tmp, name, text):
    p = tmp / name
    p.write_text(text, encoding="utf-8")
    return str(p)


def fasta(fish, seq):
    return "".join(f">{f}\n{''.join(B[x] if x >= 0 else 'N' for x in s)}\n" for f, s in zip(fish, seq))


def vcf(fish, seq, chrom="MT", extra=""):
    o = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(fish) + "\n"
    for p in range(seq.shape[1]):
        al = list(dict.fromkeys(x for x in seq[:, p] if x >= 0))
        if len(al) > 1:
            o += f"{chrom}\t{p + 1}\t.\t{B[al[0]]}\t{','.join(B[x] for x in al[1:])}\t.\t.\t.\tGT\t" + "\t".join("." if x < 0 else str(al.index(x)) for x in seq[:, p]) + "\n"
    return o + extra


def counts(fish, seq, depth=10):
    return "individual\tpos\tA\tC\tG\tT\n" + "".join(f"{f}\t{p + 1}\t" + "\t".join(str(depth if x == b else 0) for b in range(4)) + "\n" for f, s in zip(fish, seq) for p, x in enumerate(s) if x >= 0)


def go(tmp, mito_text, fish, fam, name="m.txt", links=LINKS, extra=()):
    a = ["mito", "--mito", put(tmp, name, mito_text), "--families", put(tmp, "f.tsv", "individual\tfamily\n" + "".join(f"{x}\t{y}\n" for x, y in zip(fish, fam))), "--out", str(tmp / "o"), "--no-figures", *extra]
    if links:
        a += ["--links", put(tmp, "l.tsv", "family_a\tfamily_b\n" + "".join(f"{x}\t{y}\n" for x, y in links))]
    main(a)
    return {n: pd.read_csv(tmp / "o" / "mitochondria" / f"{n}.tsv", sep="\t", comment="#", keep_default_na=False) for n in M.DESC}


@pytest.mark.parametrize("form", ["fasta", "vcf", "counts", "types"])
def test_POS_every_input_form_gives_the_same_reading(tmp_path, form):
    fish, fam, seq = cohort()
    ty = "individual\ttype\n" + "".join(f"{f}\t{'rare' if (s != seq[0]).any() else 'common'}\n" for f, s in zip(fish, seq))
    T = go(tmp_path, dict(fasta=fasta, vcf=vcf, counts=counts, types=lambda *_: ty)[form](fish, seq), fish, fam)
    assert list(T["types"].fish) == [20, 7]
    odd = T["fish_types"][T["fish_types"].agrees_with_family == "no"]
    assert list(odd.individual) == ["F3_1"]
    L = T["link_parent"].set_index(["family_a", "family_b"])
    r = L.loc[("F7", "F8")]
    assert r.reading.startswith("mother favoured") and float(r.P_mother_low) == pytest.approx(1 / (1 + 2 / 9), abs=1e-4) and float(r.P_mother_high) == pytest.approx(1 / (1 + 1.5 / 9), abs=1e-4)
    assert L.loc[("F7", "F9")].reading.startswith("not the mother") and float(L.loc[("F7", "F9")].P_mother_high) == 0
    assert L.loc[("F1", "F2")].reading.startswith("open")
    if form != "types":
        assert int(T["types"].different_sites_from_nearest_type[0]) == 40 and int(float(r.sites_different)) == 0


def test_POS_probability_of_the_original_cohort():
    """k = 0 of 8 other families in 4 linked pairs: 0.78 to 0.87, the values of the hatchery analysis"""
    lo, hi = M.prob_mother(0, 8, 0, 4, 0.5)
    assert (round(lo[0], 2), round(hi[0], 2)) == (0.78, 0.87)
    assert M.prob_mother(8, 8, 4, 4, .5)[1][0] < 0.56                                          # a type that all carry says nothing
    assert M.prob_mother(0, 8, 0, 4, .9)[0][0] > lo[0]


def test_NEG_one_type_only_never_names_a_parent(tmp_path):
    fish, fam, seq = cohort(n_diff=0, wrong=False)
    T = go(tmp_path, fasta(fish, seq), fish, fam)
    assert len(T["types"]) == 1 and T["link_parent"].reading.str.startswith("open").all() and not (T["fish_types"].agrees_with_family == "no").any()


def test_NEG_reading_errors_make_no_type(tmp_path):
    fish, fam, seq = cohort(n_diff=0, wrong=False)
    rng = np.random.default_rng(5)
    for s in seq:                                                                              # at most two wrong bases per fish
        p = rng.choice(len(s), 2, replace=False); s[p] = (s[p] + 1) % 4
    T = go(tmp_path, fasta(fish, seq), fish, fam)
    assert len(T["types"]) == 1 and not T["link_parent"].reading.str.startswith("not the mother").any()


def test_POS_two_types_with_reading_errors_and_a_type_of_one_fish(tmp_path):
    fish, fam, seq = cohort(wrong=False)
    rng = np.random.default_rng(6)
    for s in seq:
        p = rng.choice(len(s), 2, replace=False); s[p] = (s[p] + 1) % 4
    k = fish.index("F5_2"); p = rng.choice(600, 30, replace=False); seq[k, p] = (seq[k, p] + 2) % 4       # a third type, one fish
    T = go(tmp_path, fasta(fish, seq), fish, fam)
    assert list(T["types"].fish) == [20, 6, 1] and list(T["fish_types"].individual[T["fish_types"].agrees_with_family == "no"]) == ["F5_2"]


def test_noise_between_sibs_raises_the_limit(tmp_path):
    fish, fam, seq = cohort(n_diff=90, wrong=False)
    rng = np.random.default_rng(8)
    for s in seq:                                                                              # five wrong bases per fish: above the limit of three
        p = rng.choice(len(s), 5, replace=False); s[p] = (s[p] + 1) % 4
    T = go(tmp_path, fasta(fish, seq), fish, fam)
    assert list(T["types"].fish) == [21, 6] and T["types"].least_different_sites_for_two_types[0] >= 24
    assert not (T["fish_types"].agrees_with_family == "no").any()


def test_missing_is_never_a_base(tmp_path):
    fish, fam, seq = cohort()
    seq[fish.index("F7_0")] = -1
    k = fish.index("F8_0"); keep = seq[k].copy(); seq[k] = -1
    d = np.flatnonzero(keep != seq[0]); s = np.flatnonzero(keep == seq[0])
    seq[k, s] = keep[s]; seq[k, d[:2]] = keep[d[:2]]                                          # only two sites that tell the types apart: fits both
    T = go(tmp_path, fasta(fish, seq), fish, fam)
    P = T["fish_types"].set_index("individual")
    assert P.loc["F7_0", "type"] == "" and "too few" in P.loc["F7_0", "state"]
    assert P.loc["F8_0", "type"] == ""
    assert T["link_parent"].set_index(["family_a", "family_b"]).loc[("F7", "F8")].reading.startswith("mother favoured")


def test_few_different_sites_stay_open(tmp_path):
    fish, fam, seq = cohort(wrong=False)
    for f in ("F8_0", "F8_1", "F8_2"):
        s = seq[fish.index(f)]; s[:2] = (s[:2] + 2) % 4                                        # two sites: more than none, too few for a type
    r = go(tmp_path, fasta(fish, seq), fish, fam)["link_parent"].set_index(["family_a", "family_b"]).loc[("F7", "F8")]
    assert r.reading == "open" and "differ at 2 sites" in r.state and r.P_mother_low == ""


def test_vcf_mixed_sites_indels_and_other_sequences(tmp_path):
    fish, fam, seq = cohort(wrong=False)
    n = len(fish)
    ind = "MT\t9001\t.\tAC\tA\t.\t.\t.\tGT\t" + "\t".join(["1"] * n) + "\n"
    ad = "MT\t9002\t.\tA\tG\t.\t.\t.\tGT:AD\t" + "\t".join(["0/1:5,5", "0/1:1,19", "./.:0,0"] + ["0/0:9,0"] * (n - 3)) + "\n"
    p = put(tmp_path, "x.vcf", vcf(fish, seq, extra=ind + ad))
    f, sites, C, _, notes = M.read_calls(p)
    assert "1 records with insertions" in notes[0] and list(C[:4, sites.index("9002")]) == [-1, 2, -1, 0]
    q = put(tmp_path, "y.vcf", vcf(fish, seq, extra="chr1\t5\t.\tA\tG\t.\t.\t.\tGT\t" + "\t".join(["0/1"] * n) + "\n"))
    with pytest.raises(SystemExit, match="mito-contig"):
        M.read_calls(q)
    assert M.read_calls(q, "MT")[2].shape[1] == 40


@pytest.mark.parametrize("text,msg", [(">a\nACGT\n>b\nACG\n", "align"), ("individual\ttype\na\tx\na\ty\n", "twice"), ("x\ty\n1\t2\n", "no column individual"), (">a\nACGT\n>a\nACGT\n", "twice"),
                                      ("individual\tpos\tA\tC\tG\tT\na\t1\t2\tx\t0\t0\n", "not a number"), ("individual\tpos\tA\tC\tG\tT\na\t1\t2\t0\t0\t0\na\t1\t2\t0\t0\t0\n", "two rows")])
def test_NEG_bad_input_is_refused(tmp_path, text, msg):
    with pytest.raises(SystemExit, match=msg):
        M.read_calls(put(tmp_path, "b.txt", text))


def test_NEG_names_that_do_not_meet(tmp_path):
    fish, fam, seq = cohort()
    with pytest.raises(SystemExit, match="written the same way"):
        go(tmp_path, fasta(fish, seq), [x + "z" for x in fish], fam)


def test_order_of_the_fish_does_not_matter(tmp_path):
    fish, fam, seq = cohort()
    a = go(tmp_path, fasta(fish, seq), fish, fam)["link_parent"]
    o = np.random.default_rng(0).permutation(len(fish))
    b = go(tmp_path, fasta([fish[i] for i in o], seq[o]), fish, fam)["link_parent"]
    pd.testing.assert_frame_equal(a, b)


def test_figure_and_long_names(tmp_path):
    fish, fam, seq = cohort()
    long = {f: f"stock-2026/{f}" for f in fish}
    p, q = put(tmp_path, "m.fa", fasta([long[f] for f in fish], seq)), put(tmp_path, "f.tsv", "individual\tfamily\n" + "".join(f"{long[x]}\t{y}\n" for x, y in zip(fish, fam)))
    main(["mito", "--mito", p, "--families", q, "--out", str(tmp_path / "o")])
    assert os.path.getsize(tmp_path / "o" / "mitochondria" / "mitochondrial_types.png") > 5000


def test_folder_of_a_run_without_and_with_the_input(tmp_path):
    from types import SimpleNamespace
    fish, fam, seq = cohort()
    run = SimpleNamespace(cfg={"mito": dict(M.DEFAULTS)}, out=str(tmp_path), a=SimpleNamespace(mito=None), analysis=fish, header=lambda s: [s], t={
        "families": {"membership": pd.DataFrame(dict(individual=fish, family=fam))}, "network": {"links": pd.DataFrame(dict(unit_a=["F7", "F1"], unit_b=["F8", "F2"], status=["supported", "rejected"]))}})
    M.write_mito(run)
    assert "NOT_RUN" in (tmp_path / "mitochondria" / "layers.tsv").read_text()
    run.a.mito = put(tmp_path, "m.fa", fasta(fish, seq))
    M.write_mito(run)
    L = pd.read_csv(tmp_path / "mitochondria" / "link_parent.tsv", sep="\t", comment="#")
    assert len(L) == 1 and L.reading[0].startswith("mother favoured")


def test_example_cohort_reads_the_planted_mothers(tmp_path):
    """the example files: every family carries the type planted with its mother; a link by a mother is favoured, one by a father never"""
    D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    main(["mito", "--mito", os.path.join(D, "mito_counts.tsv"), "--families", os.path.join(D, "truth", "truth_families.tsv"), "--links", os.path.join(D, "truth", "truth_links.tsv"), "--no-figures", "--out", str(tmp_path / "o")])
    L = pd.read_csv(tmp_path / "o" / "mitochondria" / "link_parent.tsv", sep="\t", comment="#", dtype=str).fillna("")
    mother = pd.read_csv(os.path.join(D, "truth", "truth_mothers.tsv"), sep="\t", dtype=str).set_index("family")
    true = pd.read_csv(os.path.join(D, "truth", "truth_links.tsv"), sep="\t", dtype=str); chance = []
    assert len(L) == len(true) == 7
    for r, q in zip(L.to_dict("records"), true.to_dict("records")):
        assert (r["family_a"], r["family_b"]) == (q["family_a"], q["family_b"])
        if mother.mother[q["family_a"]] == q["shared_parent"]: assert r["reading"].startswith("mother favoured"), r
        elif mother.planted_type[q["family_a"]] != mother.planted_type[q["family_b"]]: assert r["reading"].startswith("not the mother"), r
        elif r["reading"].startswith("mother favoured"): chance.append((r["family_a"], r["family_b"], float(r["P_mother_high"])))
        else: assert r["reading"].startswith("open"), r
    # TF03 and TF04 share their father and their two mothers carry one fairly rare type by chance: this cannot be seen, and the probability says so
    assert [x[:2] for x in chance] == [("TF03", "TF04")] and chance[0][2] < .9
