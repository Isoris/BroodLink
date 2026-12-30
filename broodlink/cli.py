"""Command line: `broodlink run ...`, one subcommand per step, `report`, `export`, `sweep`, `benchmark`."""
from __future__ import annotations
import argparse
import sys

from . import __version__, maturity
from .config import load_config
from .pipeline import FOLDER, STEPS, Run

STEP_CMD = {"qc": "qc", "relatedness": "relatedness", "families": "families", "nominate": "nomination", "audit": "audit",
            "network": "network", "haplotypes": "haplotypes", "barcode": "barcode", "family-effect": "family_effect",
            "concordance": "concordance", "pcr-markers": "pcr"}


def add_inputs(p):
    g = p.add_argument_group("inputs (at least one of --bisnp, --gt, --snp_indel, --vcf, --relatedness)")
    g.add_argument("--bisnp", "--beagle", dest="bisnp", nargs="+", metavar="FILE", help="biallelic SNPs from ANGSD: Beagle genotype likelihoods (file, files or folder), or BCF/VCF with GL/PL; low coverage accepted")
    g.add_argument("--gt", action="append", metavar="FILE", help="genotype VCF with GT (Manta, DELLY, ...; repeatable; class DEL / DUP / INV / INS read from SVTYPE), or a genotype matrix TSV")
    g.add_argument("--snp_indel", metavar="FILE", help="small-variant VCF or gVCF with GT (e.g. a Clair3 cohort)")
    g.add_argument("--vcf", action="append", metavar="FILE", help="any other variant VCF with GT (repeatable)")
    g.add_argument("--relatedness", metavar="FILE_OR_DIR", help="precomputed relatedness: NGSrelate .res (or a folder of them), KING .kin/.kin0, or a TSV (id1, id2, theta or kinship, k0, k1, k2)")
    g.add_argument("--ngsrelate", metavar="PATH", help="NGSrelate binary to run on --bisnp when no --relatedness is given (default: ngsRelate-fast, then ngsRelate, when found on the PATH)")
    g.add_argument("--freqs", metavar="FILE", help="allele-frequency file for NGSrelate (one line per site of the Beagle file; default: estimated from the likelihoods)")
    g.add_argument("--threads", type=int, metavar="N", help="threads for NGSrelate (default: all cores)")
    g.add_argument("--haplotypes", metavar="FILE", help="structural-haplotype genotypes per individual (interval id, 0/1/2), for the barcode; overrides pipeline calls for the intervals it covers")
    g.add_argument("--inversions", metavar="BED", help="intervals of large structural haplotypes to genotype by local PCA (chrom, start, end, name)")
    g.add_argument("--use-tier", choices=["all_criteria", "all", "list"], help="intervals used in the comparisons (default: config inversions.use_tier = all_criteria, the intervals that meet all five criteria); every interval stays in the tables and exports")
    g.add_argument("--use-intervals", metavar="FILE", help="use exactly these intervals in the comparisons: one name per line (sets --use-tier list)")
    g.add_argument("--no-inversion-scan", action="store_true", help="do not scan for large structural haplotypes (the scan is on by default when variants are given)")
    g.add_argument("--mask", action="append", metavar="FILE", help="callable regions to KEEP (BED) or a soft-masked FASTA (uppercase = callable); several masks are intersected")
    g.add_argument("--mask-exclude", action="append", metavar="FILE", help="regions to drop (BED)")
    g.add_argument("--samples", metavar="FILE", help="sample list / metadata TSV (id, optional sex, batch, group)")
    g.add_argument("--depth", metavar="FILE_OR_DIR", help="per-sample depth table or a folder of mosdepth / samtools-depth summaries (QC only)")
    g.add_argument("--genome", metavar="FAI", help="FASTA index of the assembly (chromosome lengths)")
    g.add_argument("--families", metavar="FILE", help="import family labels (individual, family) instead of reconstructing them")
    g.add_argument("--genes", metavar="FILE", help="gene models of the assembly, GFF3 (gene features, CDS when present) or BED (chrom, start, end, name, score, strand); optional: genes of each barcode interval and the gene-level barcode figure")
    g.add_argument("--reference", metavar="FASTA", help="reference assembly (uncompressed FASTA, .fai used when present); optional: PCR-marker step only (design sequence for deletions without a split-read consensus, and in-silico PCR of every primer pair)")
    g.add_argument("--compare-vcf", nargs="+", metavar="VCF", help="structural variants of a second caller for the same fish: agreement tables in structural_variants/ only, never used for families or links")
    g.add_argument("--consensus-vcf", metavar="VCF", help="SV VCF carrying the split-read consensus of the deletions (INFO CONSENSUS / CONSBP, DELLY) when the genotypes are given in another file; optional: PCR-marker step only")
    g.add_argument("--pcr-picks", metavar="TSV", help="design primers on these deletions instead of the automatic choice (columns interval, variant_id); optional")
    g.add_argument("--primer-engine", choices=["primer3", "builtin"], help="primer design engine (default: config pcr.engine = primer3, the original procedure; falls back to builtin when primer3-py is not installed)")
    g.add_argument("--focal", metavar="TSV", help="structural-haplotype intervals whose heterokaryotypes are to be avoided in crosses (column interval); optional, folder breeding/ only")
    g.add_argument("--centromeres", metavar="BED", help="candidate centromeres (chrom, start, end): intervals that overlap one are the focal intervals when --focal is not given; optional, folder breeding/ only")
    g.add_argument("--roh", metavar="FILE", help="runs of homozygosity called by another program: TSV with a header (fish, chrom, start, end) or BED with the fish ID in column 4; optional, needs --genome; folder roh/ and the F_ROH columns of breeding/")
    g.add_argument("--roh-one-based", action="store_true", help="the coordinates of --roh are 1-based inclusive (for example PLINK .hom); default 0-based, end exclusive")
    g.add_argument("--mito", metavar="FILE", help="mitochondrial calls: VCF, read counts (individual, pos, A, C, G, T), aligned FASTA, or a table individual, type; optional, folder mitochondria/ (which parent linked families share)")
    g.add_argument("--mito-contig", metavar="NAME", help="mitochondrial sequence of the VCF of --mito, when the file holds others")
    o = p.add_argument_group("run")
    o.add_argument("--auto-exclude", action="store_true", help="remove low-coverage samples and one sample of each pair with identical genotypes (default: flag only)")
    o.add_argument("--out", default="broodlink_out", metavar="DIR")
    o.add_argument("--config", metavar="config.yaml")
    o.add_argument("--seed", type=int, help="overrides the seed of the config")
    o.add_argument("--permutations", type=int, metavar="N", help="overrides nomination.n_permutations (for quick tests)")
    o.add_argument("--no-figures", action="store_true", help="skip the figures")
    o.add_argument("-q", "--quiet", action="store_true", help="print only the step headers and their results (no details, no progress of long loops)")


def build_parser():
    ap = argparse.ArgumentParser(prog="broodlink", description="BroodLink: full-sib families, candidate shared-parent links and structural-haplotype barcodes "
                                 "from one cohort of related individuals without a pedigree. Families are relatedness-based groups, not pedigree records.")
    ap.add_argument("--version", action="version", version=f"broodlink {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)
    caution = (f"Maturity labels: {maturity.TESTED} unit tests and a known-answer or control pass; {maturity.EXPERIMENTAL} runs, not validated against an independent answer; "
               f"{maturity.NOT_CORRECT} known or suspected wrong method. {maturity.NOT_CORRECT}: the pedigree files of exports/ (parent assignment, founders, junction handling) "
               "and the sex columns (sex attribution). `broodlink maturity` lists every label.")
    ap.epilog = caution
    add_inputs(sub.add_parser("run", help=f"run every step, then the tables, statistics, figures, tracks, reports and exports (exports: pedigree files and sex columns {maturity.NOT_CORRECT})", epilog=caution))
    for name, step in STEP_CMD.items():
        add_inputs(sub.add_parser(name, help=f"{maturity.of_step(step)[0]} re-run step {FOLDER[step]} alone (earlier steps are read from --out; later steps are not re-run)"))
    add_inputs(sub.add_parser("report", help="rebuild figures, tables, tracks and reports from the tables in --out"))
    add_inputs(sub.add_parser("export", help=f"rewrite only the folder exports/ (PLINK .fam, covariates, kinship, karyotype VCF, long feature table, frequencies per group) from the tables in --out. "
                                             f"{maturity.NOT_CORRECT}: the pedigree files (parent assignment, founders, junction handling) and the sex columns (sex attribution); "
                                             "the label of every file is in exports/EXPORT_MANIFEST.tsv", epilog=caution))
    add_inputs(sub.add_parser("arrangements", help=f"{maturity.EXPERIMENTAL} rewrite only the folder arrangements/ (diversity, divergence, frequency classes, sub-clusters, sample columns) from the tables in --out"))
    add_inputs(sub.add_parser("variants", help=f"{maturity.EXPERIMENTAL} rewrite only the folder structural_variants/ (catalogue, linkage by distance, deletions shared per link) from the tables in --out"))
    add_inputs(sub.add_parser("heldout", help=f"{maturity.EXPERIMENTAL} rewrite only the folder heldout/ (families, slots and links tested on held-out markers) from the tables in --out"))
    add_inputs(sub.add_parser("roh", help=f"{maturity.EXPERIMENTAL} rewrite only the folder roh/ (F_ROH and intervals inside runs of homozygosity; needs --roh and --genome) from the tables in --out"))
    from . import crossing, mito, plan
    crossing.add_parser(sub)
    mito.add_parser(sub)
    plan.add_parser(sub, add_inputs)
    sub.add_parser("maturity", help="print the maturity label of every step, part and export file as a table (component, kind, maturity, note)")
    sp = sub.add_parser("sweep", help="parameter sweeps with a discriminator for every setting (synthetic data by default)")
    sp.add_argument("--data", default="tests/data", help="folder made by tests/data/simulate_pedigree.py")
    sp.add_argument("--out", default="sweep_out")
    sp.add_argument("--config")
    sp.add_argument("--quick", action="store_true", help="fewer values and permutations")
    sp.add_argument("--only", nargs="+", help="names of the sweeps to run")
    bp = sub.add_parser("benchmark", help="a quick benchmark on the synthetic data: each input mode against the truth, with run time")
    bp.add_argument("--data", default="tests/data")
    bp.add_argument("--out", default="benchmark_out")
    bp.add_argument("--config")
    bp.add_argument("--permutations", type=int, default=2000)
    return ap


def make_cfg(a):
    cfg = load_config(getattr(a, "config", None))
    if getattr(a, "use_intervals", None) and getattr(a, "use_tier", None) in ("all", "all_criteria"):
        raise SystemExit("ERROR: --use-intervals gives a list; leave out --use-tier or set it to list")
    if getattr(a, "use_tier", None) or getattr(a, "use_intervals", None):
        c = cfg["inversions"]; c["barcode_min_tier"] = None; c["use_tier"] = "list" if a.use_intervals else a.use_tier
        c["use_list"] = a.use_intervals or (c["use_list"] if c["use_tier"] == "list" else None)
    from .inversions import selection_rule
    selection_rule(cfg)                                          # a wrong setting stops here, not after an hour
    if getattr(a, "seed", None) is not None:
        cfg["seed"] = a.seed
    if getattr(a, "permutations", None):
        cfg["nomination"]["n_permutations"] = a.permutations
    for k in ("kin_max", "male_uses"):
        if getattr(a, k, None) is not None:
            cfg["breeding"][k] = getattr(a, k)
    return cfg


def main(argv=None):
    a = build_parser().parse_args(argv)
    if a.cmd == "maturity":
        sys.stdout.write(maturity.table().to_csv(sep="\t", index=False, lineterminator="\n")); return 0
    if a.cmd == "crossing":
        from .crossing import run as run_crossing
        run_crossing(a); return 0
    if a.cmd == "mito":
        from .mito import main as run_mito
        run_mito(a); return 0
    from .io import set_verbosity
    want_page = a.cmd == "plan"
    if a.cmd == "plan":
        from . import plan
        if a.karyotypes or a.bands or (a.genotypes and a.markers):
            if a.bands and not a.markers:
                raise SystemExit("--bands needs --markers (the table that says what each band means)")
            a.cfg = make_cfg(a)
            plan.main(a); return 0
        if not (a.genotypes or a.gt or a.bisnp or a.snp_indel or a.vcf):
            raise SystemExit("broodlink plan: give a VCF of your fish, or --bands with --markers, or --karyotypes")
        if a.genotypes:                                         # sequenced fish: the full run, which writes the page at its end
            a.gt = [a.genotypes] + (a.gt or [])
        if a.kinship:
            if a.relatedness:
                raise SystemExit("give --kinship or --relatedness, not both")
            a.relatedness = a.kinship
        a.cmd = "run"
    # sweeps and the benchmark run the pipeline many times: keep their output to one line per run
    set_verbosity(1 if getattr(a, "quiet", False) or a.cmd in ("sweep", "benchmark") else 2)
    cfg = make_cfg(a)
    if a.cmd == "sweep":
        from .sweep import run_sweeps
        run_sweeps(a.data, a.out, cfg, quick=a.quick, only=a.only); return 0
    if a.cmd == "benchmark":
        from .benchmark import run_benchmark
        run_benchmark(a.data, a.out, cfg); return 0
    from .report import write_all
    run = Run(a, cfg)
    if a.cmd == "run":
        run.execute()
    elif a.cmd == "report":
        run.execute(compute=[])
    elif a.cmd in ("arrangements", "variants"):
        run.execute(compute=[])
        from .arrangements import write_arrangements
        from .structural import write_structural
        (write_arrangements if a.cmd == "arrangements" else write_structural)(run)
        return 0
    elif a.cmd in ("heldout", "roh"):
        run.execute(compute=[])
        from . import heldout, roh
        (heldout.write_heldout if a.cmd == "heldout" else roh.write_roh)(run)
        return 0
    elif a.cmd == "export":
        run.execute(compute=[])
        from .exports import write_exports
        made = write_exports(run)
        from .roh import write_roh
        write_roh(run)
        from .breeding import write_breeding
        write_breeding(run)
        from .io import log
        log(f"done: {len(made)} files in {run.out}/exports" if made else "nothing to export: step 02_families has not been run in --out")
        return 0
    else:
        run.execute(compute=[STEP_CMD[a.cmd]])
        run.note(f"only step {FOLDER[STEP_CMD[a.cmd]]} was re-run; later steps were read from their existing tables and may be out of date")
    write_all(run, figures=not a.no_figures)
    if want_page and getattr(run, "no_interval_reason", ""):       # a plan without arrangements: say so, never end in silence
        raise SystemExit("broodlink plan: no crossing page was written: " + run.no_interval_reason)
    return 0


if __name__ == "__main__":
    sys.exit(main())
