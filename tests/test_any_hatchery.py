"""Cohorts unlike the one BroodLink was written for: no families, numeric fish names, repeated interval names, one file per chromosome, low coverage"""
import copy
import gzip
import os

import numpy as np
import pandas as pd
import pytest

from broodlink import arrangements as A, config, io, structural as V
from broodlink.io import MarkerSet
from conftest import DATA, main, read

F = {k: os.path.join(DATA, v) for k, v in dict(rel="relatedness.tsv", sv="sv.vcf.gz", bed="inversions.bed", fai="genome.fai", snp="snps.beagle.gz").items()}


def cut_vcf(src, dest, keep, rename=None, chrom=None):
    """columns of some fish (renamed) and rows of some chromosomes of a VCF"""
    with gzip.open(src, "rt") as a, gzip.open(dest, "wt") as b:
        for line in a:
            if line.startswith("##"):
                b.write(line); continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                ix = [f.index(s) for s in keep]
                b.write("\t".join(f[:9] + [(rename or {}).get(s, s) for s in keep]) + "\n"); continue
            if chrom is None or f[0] in chrom:
                b.write("\t".join(f[:9] + [f[i] for i in ix]) + "\n")
    return str(dest)


@pytest.fixture(scope="module")
def no_family(tmp_path_factory, truth, quick_cfg):
    """one fish per family, called 001, 002, ...; intervals all called "inversion\""""
    d = tmp_path_factory.mktemp("nofam")
    T = truth["families"]
    fam = next(c for c in T if c.startswith("fam"))
    fish = T[T.columns[0]][~T[fam].duplicated() | (T[fam] == "") | (T[fam] == "unassigned")].tolist()
    new = {s: f"{k + 1:03d}" for k, s in enumerate(fish)}
    R = pd.read_csv(F["rel"], sep="\t", dtype=str)
    a, b = R.columns[:2]
    R = R[R[a].isin(new) & R[b].isin(new)]
    R[a], R[b] = R[a].map(new), R[b].map(new)
    R.to_csv(d / "rel.tsv", sep="\t", index=False)
    (d / "iv.bed").write_text("".join("\t".join(l.split("\t")[:3]).strip() + "\tinversion\n" for l in open(F["bed"]) if l.strip()), encoding="utf-8")
    vcf = cut_vcf(F["sv"], d / "sv.vcf.gz", fish, new)
    out = str(d / "out")
    main(["run", "--relatedness", str(d / "rel.tsv"), "--gt", vcf, "--inversions", str(d / "iv.bed"), "--genome", F["fai"], "--config", quick_cfg, "--out", out, "--use-tier", "all"])      # no families: no interval can pass the family criterion
    return out, new


def test_cohort_without_families_runs_to_the_end(no_family):
    out, new = no_family
    assert os.path.exists(os.path.join(out, "START_HERE.html"))
    M = pd.read_csv(os.path.join(out, "02_families", "family_membership.tsv"), sep="\t", comment="#", dtype=str)
    assert set(M.individual) == set(new.values()) and (M.family == "unassigned").sum() > len(M) / 2
    g = read(out, "figures/MANIFEST.tsv")
    assert not g.status.str.startswith("failed").any(), g[g.status.str.startswith("failed")].status.tolist()
    assert g[g.file.str.contains("structural_variant_map|_structural_variants")].status.str.startswith("drawn").all()


def test_repeated_interval_names_are_told_apart(no_family):
    out, _ = no_family
    H = pd.read_csv(os.path.join(out, "06_structural_haplotypes", "structural_haplotype_genotypes.tsv"), sep="\t", comment="#", dtype=str)
    names = [c for c in H if c.startswith("inversion")]
    assert len(names) == len(set(names)) >= 3 and all(":" in c for c in names)


def test_one_file_per_chromosome_is_one_set(tmp_path):
    fish = io.read_vcf(F["sv"], "gt")[0].samples
    whole = {m.klass: m for m in io.read_vcf(F["sv"], "gt")}
    ch = sorted(set(whole["DEL"].chrom))
    parts = [m for k in range(2) for m in io.read_vcf(cut_vcf(F["sv"], tmp_path / f"{k}.vcf.gz", fish[::-1] if k else fish, chrom=ch[k::2]), "gt")]
    J = {m.klass: m for m in io.join_chromosome_files(parts)}
    assert len(parts) == 4 and set(J) == set(whole)
    for k, m in whole.items():
        assert J[k].samples == m.samples and (J[k].ids == m.ids).all() and (J[k].G == m.G).all()
    assert len(io.join_chromosome_files([whole["DEL"], whole["DEL"]])) == 2      # same chromosomes: two callers or two inputs, never joined


def reads(G, depth, rng, err=.005):
    """expected dosage x 100 from simulated reads, no prior (as a Beagle likelihood file)"""
    n = rng.poisson(depth, G.shape)
    alt = rng.binomial(n, np.array([err, .5, 1 - err])[G])
    L = np.stack([alt * np.log(p) + (n - alt) * np.log(1 - p) for p in (err, .5, 1 - err)])
    L = np.exp(L - L.max(0)); L /= L.sum(0)
    return np.where(n > 0, np.round(100 * (L[1] + 2 * L[2])), 255).astype(np.uint8)


@pytest.fixture(scope="module")
def cfg():
    c = copy.deepcopy(config.DEFAULTS)
    c["arrangements"] |= dict(balanced_draws=5, permutations=3, windows_per_interval=2, min_snps=50)
    return c


@pytest.mark.parametrize("depth,fst_off,tajima", [(4, .06, False), (10, .02, True), (30, .02, True)])
def test_low_coverage(cfg, depth, fst_off, tajima):
    """30 % of the SNPs fixed apart; the others neutral (1 / count spectrum). Values against those of the true genotypes"""
    rng = np.random.default_rng(5)
    g = np.repeat([0, 2], 20)
    w = 1 / np.arange(1, 80); w /= w.sum()
    G = []
    for _ in range(1500):
        if rng.random() < .3:
            G.append(g); continue
        h = np.zeros(80, int); h[rng.choice(80, rng.choice(79, p=w) + 1, replace=False)] = 1
        G.append(h[:40] + h[40:])
    G = np.array(G); pos = np.arange(1, 1501) * 600
    f = [f"f{i}" for i in range(40)]
    ms = lambda D: MarkerSet("s", "SNP", "bisnp", "x", f, np.full(1500, "c", object), pos, pos, np.arange(1500).astype(object), G.astype(np.int8), D)
    run = lambda D: A.diversity(ms(D), {"i": g}, f, np.full(40, "", object), {"i": ("c", 0, 900_000)}, {"c": 900_000}, None, cfg, 1, True)
    (T, _, FT, *_), (D, _, FD, *_) = run(None), run(reads(G, depth, rng))
    t, d = T.iloc[0], D.iloc[0]
    assert abs(t.fst - d.fst) < fst_off and abs(d.pi_0 / t.pi_0 - 1) < (.12 if depth < 8 else .05)
    assert abs(FT["share_fixed_0.95_0.05"][0] - FD["share_fixed_0.95_0.05"][0]) < .03
    assert np.isfinite(d.tajima_d_0) == tajima and (d.tajima_d_state == "COMPUTED") == tajima
    if tajima:
        assert abs(d.tajima_d_0 - t.tajima_d_0) < .45


def test_few_usable_snps_are_not_assessed(cfg):
    G = np.tile(np.repeat([0, 2], 20), (200, 1)).astype(np.int8)
    D = (G * 100).astype(np.uint8); D[10:] = 255
    pos = np.arange(1, 201) * 100
    f = [f"f{i}" for i in range(40)]
    ms = MarkerSet("s", "SNP", "bisnp", "x", f, np.full(200, "c", object), pos, pos, pos.astype(object), G, D)
    T = A.diversity(ms, {"i": np.repeat([0, 2], 20)}, f, np.full(40, "", object), {"i": ("c", 0, 30_000)}, {"c": 30_000}, None, cfg, 1, True)[0]
    assert T.state[0] == "NOT_ASSESSED {10 of 200 SNPs have reads in enough fish}" and "fst" not in T


def test_windows_avoid_every_known_interval(cfg):
    taken = [("c", 0, 2_000_000), ("c", 3_000_000, 5_000_000)]
    rng = np.random.default_rng(1)
    pos = np.arange(1, 1001) * 8000
    ms = MarkerSet("s", "SNP", "gt", "x", [f"f{i}" for i in range(30)], np.full(1000, "c", object), pos, pos, pos.astype(object), rng.integers(0, 3, (1000, 30)).astype(np.int8))
    c = cfg["arrangements"] | dict(window_distance_bp=0, windows_per_interval=20)
    W = A.control_windows(ms, {"a": ("c", 0, 500_000)}, taken, {"c": 8_000_000}, np.arange(30), cfg, c, rng, 5)
    assert len(W) == 20 and all(e <= s or b >= t for b, e in zip(W.start, W.end) for _c, s, t in taken for s, t in [(s, t)])
    W = A.control_windows(ms, {"a": ("c", 0, 500_000)}, [("c", 0, 8_000_000)], {"c": 8_000_000}, np.arange(30), cfg, c, rng, 5)
    assert not len(W) and "fst" in W                                  # no room: a header, no row


def test_exact_rule_sees_a_distorted_ratio():
    assert V.fit_probability(16, 4, 0, .02) > .9 and V.fit_probability(16, 4, 0, .02, "exact") < .05
    assert V.fit_probability(10, 10, 0, .02, "exact") > .5


def test_sample_table_codes_and_repeated_columns(tmp_path):
    p = tmp_path / "s.tsv"
    p.write_text("id\tbatch\tbatch\n001\tA\tN/A\n002\tB\t-9\n", encoding="utf-8")
    S = io.read_samples(str(p))
    assert S.columns.tolist() == ["id", "batch", "batch_2"] and S.id.tolist() == ["001", "002"]
    rng = np.random.default_rng(1)
    meta = pd.DataFrame(dict(batch=["A"] * 20 + ["B"] * 20, note=["N/A"] * 20 + ["-9"] * 20))
    T = A.sample_columns(rng.integers(0, 3, (40, 1)).astype(float), ["i"], meta, np.full(40, "", object), np.ones(40, bool), config.DEFAULTS["arrangements"] | dict(column_permutations=50), 1)
    assert T.set_index("column").state["note"].startswith("NOT_TESTED {0 levels") and T.set_index("column").state["batch"] == "COMPUTED"
