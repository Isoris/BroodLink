"""Shared fixtures: the synthetic cohort in tests/data and a few pipeline runs (one per session)."""
import gzip
import os
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
DATA = os.path.join(ROOT, "tests", "data")
EXAMPLE_CFG = os.path.join(ROOT, "example", "config.example.yaml")

from broodlink.cli import main  # noqa: E402

FULL = ["--relatedness", os.path.join(DATA, "relatedness.tsv"), "--bisnp", os.path.join(DATA, "snps.beagle.gz"), "--gt", os.path.join(DATA, "sv.vcf.gz"),
        "--inversions", os.path.join(DATA, "inversions.bed"), "--mask", os.path.join(DATA, "callable.bed"), "--genome", os.path.join(DATA, "genome.fai"),
        "--samples", os.path.join(DATA, "samples.tsv"), "--depth", os.path.join(DATA, "depth.tsv"), "--genes", os.path.join(DATA, "genes.gff3"), "--mito", os.path.join(DATA, "mito_counts.tsv"),
        "--config", EXAMPLE_CFG]

QUICK_CFG = """seed: 1
nomination: {n_permutations: 1000}
family_effect: {n_permutations: 50}
inversions: {min_unrelated: 20, snp_scan: {window_snps: 25, z_outlier: 2.5}, tier: {eta2_permutations: 50}, subclusters: {restarts: 2, n_permutations: 20}}
arrangements: {balanced_draws: 20, permutations: 5, windows_per_interval: 2, column_permutations: 200}
structural_variants: {block_sign_flips: 99, concordance_draws: 100}
heldout: {n_splits: 20, n_split_controls: 10, n_loo_controls: 5, n_pseudo_chains: 20, n_wrong_edges: 10, n_bootstrap: 200}
"""


def read(out, rel):
    return pd.read_csv(os.path.join(out, rel), sep="\t", comment="#", dtype={"individual": str, "sample": str})


def summary(out, folder):
    import json
    with open(os.path.join(out, folder, "summary.json"), encoding="utf-8") as fh:
        return json.load(fh)


SLOW_FIXTURES = ("full_run", "run_no_snps_with_figures")      # the README command with every figure, and the figure run without SNPs


def pytest_collection_modifyitems(config, items):
    """A test that needs a run with all figures is marked slow: left out of the default suite
    (pyproject: -m 'not slow'), run with `pytest -m slow`; everything: `pytest -m "slow or not slow"`."""
    for item in items:
        if any(f in getattr(item, "fixturenames", ()) for f in SLOW_FIXTURES):
            item.add_marker(pytest.mark.slow)


@pytest.fixture(scope="session")
def truth():
    T = pd.read_csv(os.path.join(DATA, "truth", "truth_families.tsv"), sep="\t", dtype=str).fillna("")
    L = pd.read_csv(os.path.join(DATA, "truth", "truth_links.tsv"), sep="\t", dtype=str)
    P = pd.read_csv(os.path.join(DATA, "truth", "truth_parent_haplotypes.tsv"), sep="\t", dtype={"parent": str}).set_index("parent")
    K = pd.read_csv(os.path.join(DATA, "truth", "truth_karyotypes.tsv"), sep="\t", dtype={"individual": str}).set_index("individual")
    Q = pd.read_csv(os.path.join(DATA, "truth", "truth_qc.tsv"), sep="\t", dtype=str)
    return {"families": T, "links": L, "parents": P, "karyotypes": K, "qc": Q}


@pytest.fixture(scope="session")
def quick_cfg(tmp_path_factory):
    p = tmp_path_factory.mktemp("cfg") / "quick.yaml"
    p.write_text(QUICK_CFG, encoding="utf-8")
    return str(p)


@pytest.fixture(scope="session")
def full_run(tmp_path_factory):
    """The README quick-start command (example config, all figures)."""
    out = str(tmp_path_factory.mktemp("full") / "out")
    main(["run", *FULL, "--out", out])
    return out


@pytest.fixture(scope="session")
def snp_vcf(tmp_path_factory):
    """A hard-call SNP VCF made from the Beagle likelihoods, standing in for a small-variant cohort VCF."""
    from broodlink.config import load_config
    from broodlink.io import read_beagle
    ms = read_beagle([os.path.join(DATA, "snps.beagle.gz")])[0]
    p = str(tmp_path_factory.mktemp("vcf") / "small_variants.vcf.gz")
    code = np.array(["0/0", "0/1", "1/1", "./."])
    with gzip.open(p, "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ms.samples) + "\n")
        for j in range(ms.n):
            fh.write(f"{ms.chrom[j]}\t{ms.pos[j]}\t.\tA\tC\t.\tPASS\t.\tGT\t" + "\t".join(code[ms.G[j]]) + "\n")
    return p


@pytest.fixture(scope="session")
def fig_cfg(tmp_path_factory):
    """Quick settings with small figures, for the runs that check which figures are drawn."""
    p = tmp_path_factory.mktemp("cfg") / "quick_figures.yaml"
    p.write_text(QUICK_CFG + "figures: {dpi: 60}\nconcordance: {n_bootstrap: 50}\n", encoding="utf-8")
    return str(p)


@pytest.fixture(scope="session")
def run_no_snps_with_figures(tmp_path_factory, fig_cfg):
    """Relatedness table + SV calls + supplied structural-haplotype genotypes: no SNP input, no --genes."""
    out = str(tmp_path_factory.mktemp("nosnp") / "out")
    main(["run", "--relatedness", os.path.join(DATA, "relatedness.tsv"), "--gt", os.path.join(DATA, "sv.vcf.gz"), "--haplotypes", os.path.join(DATA, "haplotypes.tsv"),
          "--config", fig_cfg, "--out", out, "--no-inversion-scan", "--quiet"])
    return out


def run_mode(tmp_path_factory, name, args, quick_cfg):
    out = str(tmp_path_factory.mktemp(name) / "out")
    main(["run", *args, "--config", quick_cfg, "--out", out, "--no-figures", "--no-inversion-scan"])
    return out


@pytest.fixture(scope="session")
def run_relatedness_only(tmp_path_factory, quick_cfg):
    return run_mode(tmp_path_factory, "rel", ["--relatedness", os.path.join(DATA, "relatedness.tsv")], quick_cfg)


@pytest.fixture(scope="session")
def run_bisnp_only(tmp_path_factory, quick_cfg):
    return run_mode(tmp_path_factory, "bisnp", ["--bisnp", os.path.join(DATA, "snps.beagle.gz")], quick_cfg)


@pytest.fixture(scope="session")
def run_gt_only(tmp_path_factory, quick_cfg):
    return run_mode(tmp_path_factory, "gt", ["--gt", os.path.join(DATA, "sv.vcf.gz")], quick_cfg)


@pytest.fixture(scope="session")
def run_snp_indel_only(tmp_path_factory, quick_cfg, snp_vcf):
    return run_mode(tmp_path_factory, "snpindel", ["--snp_indel", snp_vcf], quick_cfg)


@pytest.fixture(scope="session")
def run_with_haplotypes(tmp_path_factory, quick_cfg):
    return run_mode(tmp_path_factory, "hap", ["--relatedness", os.path.join(DATA, "relatedness.tsv"), "--gt", os.path.join(DATA, "sv.vcf.gz"),
                                               "--haplotypes", os.path.join(DATA, "haplotypes.tsv")], quick_cfg)
