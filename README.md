# BroodLink

**Full-sib families, candidate shared-parent links and structural-haplotype barcodes from one
cohort of related individuals without a pedigree.**

![Kinship matrix per marker class and the audited network of families, African catfish broodstock cohort](docs/figures/front_page.png)

*The cohort BroodLink was developed on: 216 African catfish broodstock without a pedigree,
drawn by `broodlink run`. Top: kinship between all pairs of fish from each marker class
(biSNPs, deletions, duplications, candidate polymorphic inversions), fish in family order, so
each of the 51 full-sib families is a block on the diagonal; under each matrix, the AUC of
within- against between-family kinship. Bottom: the network of families with a candidate
shared parent, links coloured by the outcome of the audit. The same figure for the simulated
example cohort shipped with the code is in the [gallery](#figures-synthetic-data)
([fig00](docs/figures/fig00_overview.png)); against the simulated truth that run recovers 15
of 15 families, keeps 7 of 7 true links and 0 false ones (5 reach "supported"), and calls 17
of 28 shared-parent genotypes, 17 of them correctly.*

Author: Quentin Andres. Published version 0.2.0; this branch is the development version 0.3.0.dev0
([CHANGELOG.md](CHANGELOG.md)). Licence: MIT.

BroodLink is a Python command-line pipeline for cohorts such as hatchery broodstock: a few
hundred individuals, many of them siblings, sequenced at low coverage, with no pedigree
records. From the inputs you have, one command runs quality control, relatedness, family
reconstruction, half-sib screening, an independent audit of the candidate links, the network
of families, and (when large structural haplotypes such as inversions are present) the
genotype of each shared parent at them, and PCR primer pairs on deletions that tag each
structural haplotype. It writes tables, statistics, figures, browser tracks, a run report and
a Methods paragraph.

The analysis logic was extracted from the scripts of one study (a doctoral thesis chapter on
African catfish broodstock) and generalised. The refactored code returns that study's numbers
from its intermediate tables ([docs/REPRODUCTION.md](docs/REPRODUCTION.md)). It has been run on
two data sets: that cohort and a simulated one. Please read [Limits](#limits) before using it.

## Which fish should I cross? (`broodlink plan`)

[EXPERIMENTAL] In the development version 0.3.0.dev0. Give what you have; open one page, `START_HERE.html`.

| You have | Command |
|---|---|
| a VCF of your fish (whole genome, a chip, GBS) | `broodlink plan my_fish.vcf.gz --out my_plan` |
| the same, and the inversion markers of an earlier run | `broodlink plan my_fish.vcf.gz --markers pcr_primers.tsv --out my_plan` |
| only PCR bands read from a gel, a few fish are enough | `broodlink plan --bands my_gel.tsv --markers pcr_primers.tsv --out my_plan` |
| inversion genotypes 0 / 1 / 2 already | `broodlink plan --karyotypes my_karyotypes.tsv --out my_plan` |

The page says which fish to cross with which, for three goals (both types of the inversions in the offspring,
heterozygosity, or the two together), the best partners of any one fish, a landscape of all crosses, a
fish x fish map, the inversions of your fish, and the primers to order. The same content is in TSV files beside it.
Add `--samples` with a column `sex` to pair males with females only, and `--reference` to a VCF run to get primers.
From bands or inversion genotypes alone the plan does not know who is related to whom: add `--kinship`, or cross
only fish that you know to be unrelated. Expected values follow Mendel's rules; no cross was made to test them.

## How to run

You need Python 3.10 or later and git. Everything below takes a few minutes.

**1. Get the code**

```bash
git clone https://github.com/Isoris/BroodLink.git
cd BroodLink
```

**2. Make a clean environment and install BroodLink**

With conda / mamba (recommended; it includes NGSrelate for the relatedness step and Primer3 for
the PCR-marker step):

```bash
mamba env create -f environment.yml
mamba activate broodlink
```

Or with plain Python: `python -m venv venv`, then `source venv/bin/activate`
(Windows: `venv\Scripts\activate`), then `pip install .` Add Primer3 with
`pip install ".[primers]"` (the package primer3-py); without it the PCR-marker step still
runs, with its built-in routine, and says so.

**3. Run it on the example data** (simulated, included in the repository)

The basic run needs only two files from whole-genome resequencing: SNP genotype likelihoods
(Beagle, from ANGSD) and deletion / duplication genotype calls (VCF, such as those obtained
from Manta or DELLY2):

```bash
broodlink run --beagle tests/data/snps.beagle.gz --gt tests/data/sv.vcf.gz --out broodlink_out
```

From these two files BroodLink works out relatedness and the full-sib families, nominates
and audits the shared-parent links (the deletions are the audit markers), scans the genome
for candidate polymorphic inversions (polyINVs) by local PCA, genotypes them, and infers the
genotype of each shared parent at them (the barcode). Because the example deletion file
carries the sequence across each deletion junction (the `CONSENSUS` field DELLY writes), the
run also designs one PCR primer pair per polyINV ([PCR markers](#pcr-markers)).

Relatedness (theta, k0, k1, k2) is estimated from the likelihoods by NGSrelate when it is
installed (see [Limits](#limits)); without it BroodLink falls back to a simpler kinship
matrix and says so.

Every other input is optional and adds something: a relatedness table you already have
(`--relatedness`, e.g. an NGSrelate `.res`; BroodLink then does not run NGSrelate), known polyINV intervals (`--inversions`), a callable mask, the assembly index,
sample metadata and depth for QC, gene models (`--genes`, for the gene-level view of the
barcode). The full example with all of them:

```bash
broodlink run --relatedness tests/data/relatedness.tsv --bisnp tests/data/snps.beagle.gz \
    --gt tests/data/sv.vcf.gz --inversions tests/data/inversions.bed \
    --mask tests/data/callable.bed --genome tests/data/genome.fai \
    --samples tests/data/samples.tsv --depth tests/data/depth.tsv \
    --genes tests/data/genes.gff3 --mito tests/data/mito_counts.tsv \
    --config example/config.example.yaml --out broodlink_out
```

The run prints each step as it goes (`[3/11] 03_nomination: ...`), a progress line for the
long loops, and the headline result of each step. Add `--quiet` for one line per step.
On the example the eleven steps take about half a minute and the nineteen figures (450 dpi)
about three minutes more; `--no-figures` skips them and `broodlink report` draws them later.

**4. Look at the results**, all in `broodlink_out/`:

- `run_report.md`: start here (what ran, what was found, how far to trust it)
- `figures/`: every plot, PNG and PDF, drawn automatically (`MANIFEST.tsv` lists them and says
  which panels were left out because an input is absent)
- `tables/`: every result table, TSV and one Excel file
- `statistics.tsv`: the headline numbers

**5. Run it on your own data**: give whichever inputs you have (see [Inputs](#inputs));
at least one of `--relatedness`, `--bisnp`, `--gt`, `--snp_indel` or `--vcf`. For example:

```bash
broodlink run --relatedness my_ngsrelate.res --gt my_delly.vcf.gz --out my_run
```

`broodlink run --help` lists every option. The expected results of the example are in
[example/expected/](example/expected/), and a test compares against them.

The example data are simulated by `tests/data/simulate_pedigree.py` (80 individuals,
15 full-sib families of 2 to 8, seven pairs of families sharing one parent, 8 unrelated
individuals, one sample genotyped twice, one low-coverage sample, four inversion-like
intervals, and a simulated gene file). On this cohort the example run finds the 15 families, nominates the 7 true links
and no other, labels 5 of them "supported", and calls 17 of 28 shared-parent genotypes, all
17 correct.

Run the tests with `pip install pytest && pytest` (159 tests; the unit tests alone,
`pytest tests/test_units.py`, take under a minute). The 21 tests that need the full example run with
every figure are left out by default: `pytest -m slow`.

## Does it work?

![Cross-marker concordance of kinship on the example cohort](docs/figures/does_it_work_concordance.png)

On the simulated cohort, where the truth is known, the example run finds the 15 families and
the 7 links without a false one, and every marker class tells sibling pairs from other pairs
(figure above, drawn by the run: AUC with its interval from a bootstrap over families, kinship
of within- and between-family pairs, each SV class against the biSNPs outside SV regions, and
the share of sibling pairs recovered at a strict cut). The weaker modes are in
[docs/BENCHMARK.md](docs/BENCHMARK.md): with deletions alone, 12 of 15 families and 3 of 7
links. On the catfish cohort the code was extracted from, the published numbers are returned
from the original tables ([docs/REPRODUCTION.md](docs/REPRODUCTION.md)); no image of that
cohort is shown here. Two data sets are not a validation: see [Limits](#limits).

## Inputs

At least one of `--bisnp`, `--gt`, `--snp_indel`, `--vcf`, `--relatedness`; none is
mandatory. File types and marker classes are detected and printed at the start of a run,
with what each will be used for.

| Option | What | Used for |
|---|---|---|
| `--relatedness FILE_OR_DIR` | pairwise relatedness: NGSrelate `.res` (or a folder of them), KING `.kin` / `.kin0`, or a TSV with `id1, id2, theta` (or `kinship`) and optionally `k0, k1, k2` | families and nomination, used as is |
| `--beagle FILE ...` (same as `--bisnp`) | biallelic SNPs: ANGSD Beagle genotype likelihoods, or VCF with GL / PL | structural-haplotype genotyping and scan; relatedness only when no table is given (see Limits) |
| `--gt FILE` (repeatable) | deletion / duplication genotype calls from whole-genome resequencing (VCF with GT, such as those obtained from Manta or DELLY2; class read from `SVTYPE`), or a genotype matrix TSV | audit, family effect; relatedness by GRM when it is the densest input |
| `--snp_indel FILE` | small-variant VCF / gVCF with GT | as `--gt`, one class |
| `--vcf FILE` (repeatable) | any other VCF with GT | as `--gt` |
| `--haplotypes FILE` | genotypes 0/1/2 of large structural haplotypes per individual | barcode (overrides pipeline calls) |
| `--inversions BED` | intervals of large structural haplotypes | genotyped by local PCA |
| `--use-tier all_criteria\|all`, `--use-intervals FILE` | which of these intervals the comparisons use: those that meet all five criteria (default), all, or the ones named in a file (one name per line) | arrangements, PCR markers, breeding, plan, family effect, barcode |
| `--mask FILE` (repeatable), `--mask-exclude BED` | callable regions (BED, or soft-masked FASTA) | restricts every marker class; denominator of per-base numbers |
| `--samples FILE`, `--depth FILE_OR_DIR`, `--genome FAI` | sample list / metadata, depth, chromosome lengths | QC, sample order |
| `--families FILE` | family labels from elsewhere | skips reconstruction (closure and membership class are still described) |
| `--reference FASTA` | reference assembly, uncompressed FASTA (`.fai` used when present) | optional, PCR-marker step only: design sequence for deletions without a split-read consensus, and in-silico PCR of every primer pair |
| `--consensus-vcf VCF`, `--pcr-picks TSV`, `--primer-engine` | SV VCF holding the split-read consensus when the genotypes come from another file; deletions to design on instead of the automatic choice (`interval`, `variant_id`); `primer3` or `builtin` | optional, PCR-marker step only |
| `--genes FILE` | gene models of the assembly: GFF3 (gene features; CDS used when present) or BED (chrom, start, end, name, score, strand) | optional: genes of every barcode interval and the figure "barcode at gene level"; no step depends on it |
| `--config FILE` | thresholds and permutation counts ([config.yaml](config.yaml) lists every default) | |

`broodlink run` runs everything. Each step can be re-run alone (`broodlink qc`,
`relatedness`, `families`, `nominate`, `audit`, `network`, `haplotypes`, `barcode`,
`family-effect`, `concordance`, `pcr-markers`); `broodlink report` rebuilds tables, figures and reports;
`broodlink sweep` and `broodlink benchmark` produce the results summarised below.

## What you get

```
broodlink_out/
  run_report.md  statistics.tsv  methods_text.md  config_used.yaml
  00_qc/  01_relatedness/  02_families/  03_nomination/  04_audit/  05_network/
  06_structural_haplotypes/  07_barcode/  08_family_effect/  09_cross_marker_concordance/
  10_pcr_markers/ (screened deletions, primer pairs, one table per interval, primer order list)
  tables/ (TSV + one XLSX with a definitions sheet)   tracks/ (GFF3, BED)
  figures/ (PNG 450 dpi + PDF, MANIFEST.tsv, LEDGER.tsv = every number printed in a panel and its source table)
  exports/ (PLINK .fam, covariates, kinship matrices, karyotype VCF, long feature table, frequencies per group)
  START_HERE.html (0.3.0.dev0: which fish to cross with which; opens in a browser, no internet needed)
  arrangements/ (0.3.0.dev0: diversity, divergence and sub-clusters of the two arrangements of every inversion)
  structural_variants/ (0.3.0.dev0: catalogue, linkage and blocks, rare deletions shared per link, checks, second caller)
  heldout/ (0.3.0.dev0: families and links tested on markers that did not build them)
  mitochondria/ (0.3.0.dev0: mitochondrial types and the parent that linked families share, with --mito)
  roh/ (0.3.0.dev0: F_ROH and intervals inside runs of homozygosity, with --roh)
  breeding/ (0.3.0.dev0: every pair, pairing plans, component markers with microsatellites, diversity, sampling, marker priority)
```

Every folder has a `README.txt` describing its files and columns. Every table starts with
header lines giving the version, configuration hash, analysis set, marker classes, callable
span, and the sentence "Families are relatedness-based groups, not pedigree records."
The kinship matrix (GRM) of every marker class is written to
`09_cross_marker_concordance/kinship_grm.npz`, with the order of individuals in
`kinship_grm_individuals.tsv`.

## Exports for association, QTL and breeding programs

In the development version (0.3.0.dev0, not in the published 0.2.0) every run also writes the
folder `exports/`; `broodlink export` rewrites it alone.

| File | Content |
|---|---|
| `broodlink.fam`, `pedigree_parents.tsv`, `pedigree_links.tsv` | [METHOD NOT YET CORRECT] PLINK `.fam` with family and parent IDs (parents are unsampled, inferred individuals; the two parent columns are slots, not sexes) |
| `covariates.tsv`, `components.tsv` | per individual: family, pedigree component (`CC1`, ...), population, sex, batch, depth, call rates, QC flags |
| `kinship_theta_matrix.tsv`, `grm_<class>.grm.gz` + `.grm.id` | kinship of the relatedness step (square matrix) and the GRM of each marker class (GCTA text format) |
| `inversion_karyotypes.vcf`, `arrangement_tag_variants.vcf` | karyotype of every individual at every structural-haplotype interval, and the tag deletions / duplications, as genotypes |
| `features_long.tsv`, `feature_annotation.tsv` | one row per individual and feature with value, state (`CALLED`, `LOW_SIGNAL`, `NOT_TESTABLE`) and reason; coordinates 0-based, half-open |
| `frequencies_by_group.tsv`, `fixed_differences.tsv` | frequency and fixed state of every karyotype and tag variant per cohort, population, pedigree component and family |

> **[METHOD NOT YET CORRECT]: pedigree inference and sex attribution.** The files `exports/broodlink.fam`,
> `pedigree_parents.tsv` and `pedigree_links.tsv`, the columns `parent_slot_1` and `parent_slot_2` of
> `covariates.tsv` and `components.tsv`, and the sex columns (`broodlink.fam` column 5, `covariates.tsv`
> column `sex`) come from a method that is known or suspected to be wrong (author, 8 December 2026).
> Parent assignment: the parent IDs are placeholders built from the families and the supported links, not a
> reconstructed pedigree. Founders: a fish in no family is written without parents and is read as a founder
> by Pdocs/REVIEW_2026-12-08.md, which it is not. Junction handling: links at a family on two or more supported links are left
> out, or merged by an untested assumption. Sex attribution: the sex of a fish is copied from `--samples`
> and not checked; the sex of a parent is not inferred, so the father and mother columns are arbitrary
> slots. Do not use these files or columns as a pedigree or as sex in an analysis. Reasons and what a
> correct method would need: [docs/REVIEW_2026-12-08.md](docs/REVIEW_2026-12-08.md), section 9.
>
> Status (author, 8 December 2026): these pedigree and sex outputs are **not used in the manuscript**. The intended
> method is **genetic only** and is future work; no new inference method is part of this version. Tables of tags
> or records are accepted as optional input: the columns `sex`, `population`, `tag`, `sire`, `dam`, `father`,
> `mother` of `--samples` are carried into `covariates.tsv` (`record_<column>`, [EXPERIMENTAL]) and used by no step.

[METHOD NOT YET CORRECT] applies to the pedigree inference and the sex attribution only. [EXPERIMENTAL]: the junction rows of the
barcode (`J_<family>`) and the latent-parent labels of step 05 (breeder reuse; parentage not confirmed), and the
family reconstruction of step 02 (no independent pedigree check exists).

Every step and every export file carries a maturity label (`broodlink maturity`, `maturity.tsv`,
column `maturity` of `exports/EXPORT_MANIFEST.tsv`):

- **[TESTED]**: unit tests and a known-answer or positive / negative control pass.
- **[EXPERIMENTAL]**: runs, but is not validated against an independent answer.
- **[METHOD NOT YET CORRECT]**: known or suspected wrong method.

A missing value is never written as 0, and a value is a dosage of an allele, not a copy
number. Identifiers, coordinates and every column: [docs/INTERFACE.md](docs/INTERFACE.md).
How to use the files: [MANUAL.md](MANUAL.md), section 6.

## Capabilities

| Step | What it does | Needs | Origin of the code | Status in 0.2.0 |
|---|---|---|---|---|
| 0 QC | per-sample and per-input tables, flags (low coverage, identical genotypes, possible contamination, missing samples, sex / batch effects), exclusion table; flags only, removal on request | any input | reimplemented from the written Methods | runs; tested on synthetic data |
| 1 Relatedness | uses the supplied table; otherwise a VanRaden GRM (kinship = GRM / 2) of the densest genotype input | `--relatedness`, or genotypes | GRM extracted | reproduced on the original cohort |
| 2 Families | connected blocks of full-sib pairs (theta >= 0.177 and k2 >= 0.15); closure and membership class reported | step 1 | extracted | reproduced (51 families) |
| 3 Nomination | excess of cross-unit pairs at second-degree kinship or closer against a size-matched permutation null; BH q < 0.05 | step 2 | extracted | reproduced (90 pairs) |
| 4 Audit | Gate 1: likelihood of one shared parent; Gate 2: sharing of inherited structural variants against matched pairs | genotypes not used for nomination | extracted | reproduced (12 audited, 11 pass, 6 supported) |
| 5 Network | components, latent parents per size tier, two-parent slot limit; opposite homozygotes by relationship class; deletions that fit a Mendelian cross along chains of linked families, sharing per chromosome | step 3 | extracted; opposite-homozygote classes reimplemented from the original tables | reproduced |
| 6a Structural haplotypes | local-PCA genotyping of intervals with five criteria; deletion-based genotyping; tag variants; sub-clusters | SNPs or deletions, `--inversions` | extracted | differs in part: SNP calls agree with the published calls for a median 98% of individuals per interval, at least 95% in 33 of 41 intervals, below 80% in 5; tiers equal for 40 of 41. **Default since 30 December 2026: the comparisons use the intervals with all five criteria met**; all intervals stay in the tables, with the reason (`interval_selection.tsv`) |
| 6a scan | SNP scan (local PCA in windows) and deletion scan (LD in windows) | SNPs or deletions | SNP scan reimplemented from Methods; deletion scan extracted | runs; candidates are not validated; weak recovery on the original cohort from deletions alone |
| 6b Barcode | posterior genotype of the shared parent at each structural haplotype; evidence of tag variants on that parent with a sweep and a permutation check; recurrence of a junction parent across two links; genes per interval with `--genes` | step 6a or `--haplotypes`, and links | extracted | reproduced (25 of 41 states at 0.90; recurrence statistic and null as published); the tag-variant evidence differs in part because the original tag catalogue could not be rebuilt |
| 7 Family effect | eta squared per marker class against permuted family labels; frequency-matched SNPs as the reference level | genotypes, families | extracted | reproduced (0.585 / 0.528 / 0.602) |
| 8 Concordance | kinship (GRM, written out) per marker class within and between families: AUC, recovery, bootstrap intervals over families; SNPs outside SV regions as a separate class | genotypes, families | extracted | reproduced, intervals included |
| 9 PCR markers | per structural haplotype: deletions inside it screened (allele-frequency difference between the homokaryotype classes >= 0.90, heterokaryotypes at 0.30-0.70, length <= 1.8 kb), one flanking primer pair on the first designable candidate, checks, in-silico PCR with `--reference`, simulated gels | step 6a genotypes, deletion genotypes, and sequence: split-read consensus in the SV VCF (DELLY) and / or `--reference` | screening rules reimplemented from the published screening table; design = Primer3 with settings recovered by reproducing the published primers (the design script was not found); fallback routine extracted from the later deletion toolkit | screening table reproduced row for row (4,771 deletions, 239 diagnostic and gel-resolvable); 33 of 35 published primer pairs returned exactly when given the published deletions, 30 of 35 from BroodLink's own choice (32 same deletions); in-silico design only |
| Reports | statistics with definitions, run report with capability table, Methods text, tables, 25 figures (13 are ports of the published figures), tracks | | new; figures ported from the original scripts | runs |

What changes with the inputs (the run report states it for every run):

- With a relatedness table and at least one genotype input: the benchmarked path.
- With `--relatedness` alone: families, nomination, network; no audit ("nominated, not audited").
- With one genotype input alone: relatedness by GRM; its markers are split by chromosome parity
  into a nomination set and an audit set; links are labelled "single-input, provisional".
- Barcode only with structural-haplotype genotypes (supplied, genotyped from `--inversions`, or
  from scan candidates passing two criteria, labelled as unvalidated).

## PCR markers

![PCR markers: the assay, expected bands and every primer pair, example cohort](docs/figures/fig16_pcr_assay.png)

*Example (simulated) cohort. A: one primer pair flanks a deletion carried by one arrangement;
the allele without the deletion gives the long product and the allele with it the short one.
B-E: bands expected in the three karyotype classes. F-H: every primer pair. Computed from the
designed product sizes; not gel images, and nothing was tested in a laboratory.*

A structural-haplotype genotype is an inference from many markers. A deletion that sits on one
arrangement and not on the other turns it into a single PCR: step 10 screens the deletions
inside each interval, keeps those whose allele frequency differs by at least 0.90 between the
two homokaryotype classes (heterokaryotypes near one half) and that are short enough to read
on a gel, and designs one flanking primer pair per interval on the sequence across the deletion
junction: the split-read consensus that DELLY writes into its VCF (`CONSENSUS`, `CONSBP`), or
flanks cut from `--reference`. The default engine is Primer3 through the optional package
primer3-py, with the settings that return the published primers of the original study; without
that package a built-in routine is used and the run report says so. Outputs (in
`10_pcr_markers/` and `tables/`): the screened deletions, the primer pairs with Tm, GC, both
product sizes, the sequence each pair was designed on and its checks, **one table per interval
that joins the marker counts with the primers** (`pcr_markers_per_interval.tsv`), a primer
list ready to order, the assay figure above, simulated gels (nine per page) and a schematic.
With `--reference` every pair is also searched in the assembly (products at the locus and
elsewhere). Melting temperatures are those of Primer3's `calc_tm` (SantaLucia 1998, 50 mM
monovalent, 1.5 mM divalent, 0.6 mM dNTP, 50 nM primer); the conditions are in every table
header.

## Figures (synthetic data)

Rendered by the example run (step 3 of [How to run](#how-to-run)); small copies are committed in `docs/figures/`.
`fig06` to `fig15` are the figures of the original study, drawn by the tool from the tables of
the run: same panels, encodings and style, with family names, counts and thresholds taken
from the run ([docs/DISPLAY_ITEMS.md](docs/DISPLAY_ITEMS.md) compares each with the original).
A panel whose input is absent is left out (for example the biSNP panels without SNPs).

| | |
|---|---|
| ![shared parent](docs/figures/fig06_shared_parent_nomination_audit_network.png) Shared-parent links: nomination, audit gates, network | ![kinship](docs/figures/fig08_sv_genotypes_and_kinship.png) SV genotypes follow the families; kinship per marker class |
| ![relatedness](docs/figures/fig10_relatedness_and_families.png) Relatedness and the full-sib families | ![matrix](docs/figures/fig07_nomination_matrix_all_units.png) Nomination and audit matrix, all units |
| ![augmentation](docs/figures/fig11_barcode_deletion_augmentation.png) Barcode of a shared parent with deletion evidence | ![funnel](docs/figures/fig13_funnel_to_unsampled_parent.png) Funnel from offspring relationships to an unsampled parent |
| ![genes](docs/figures/fig12_barcode_gene_level.png) Barcode at gene level (needs `--genes`) | ![deletions](docs/figures/fig14_deletion_genotypes_linked_families_chain1_F7.png) Deletion genotypes along linked families |

The first 19: [docs/figures/](docs/figures/) (`fig16` to `fig18` are the PCR-marker figures). `fig01` to `fig05` (QC panels, PC1 against
heterozygosity per interval, the scan, tag variants, the barcode of every parent) have no
published counterpart.

## A quick benchmark

Small and clearly scoped: one simulated cohort, the catfish cohort, one seed. Details and
caveats in [docs/BENCHMARK.md](docs/BENCHMARK.md).

| Data | Mode | Families identical to reference | True / reference links kept | Run time |
|---|---|---|---|---|
| synthetic (truth known) | relatedness table + SNPs + SVs | 15 / 15 | 7 / 7 (5 supported), 0 false | 17 s |
| synthetic | `--bisnp` only (GRM) | 15 / 15 | 7 / 7 nominated, none can be "supported" without an SV class | 18 s |
| synthetic | `--gt` only (605 deletions, GRM) | 12 / 15 | 3 / 7 | 7 s |
| original cohort (reference = full run) | `--relatedness` only | 51 / 51 | same 90 nominated pairs; no audit | 3 min |
| original cohort | `--gt` only (17,000 deletions, GRM) | 42 / 51 | 4 of the 6 supported links, plus 2 others | 16 min |

Without k2 (any GRM mode) families that share a parent tend to merge; that is the main
weakness of the single-input modes.

## Parameter sweeps

`broodlink sweep` varies the family thresholds (theta, k2), the second-degree bound, the
minimum family size of the audit, the permutation count and seed, the barcode posterior
cut-off, the GRM kinship threshold and the scan windows. Each sweep reports a discriminator
(agreement with reference families or links, recovery of planted intervals, stability
across seeds) and the provenance of every value. Results for both data sets:
[docs/SWEEP.md](docs/SWEEP.md). In short: the defaults sit on plateaus for the family
thresholds; fewer than about 1,000 permutations cannot nominate anything; at 1,500 to 5,000
permutations the nominated set still changes a little between seeds (mean Jaccard 0.90 to
0.94 on the original cohort) while the audited links do not; the audit at a minimum family
size below 4 lets more pairs reach "supported". No default was tuned on these results.

![sweeps](docs/sweep/sweep_summary_synthetic.png)

## Limits

- **Families are relatedness-based groups, not pedigree records.** They are connected blocks
  of full-sib pairs, not complete cliques: in the original cohort 13 of 51 families contain
  at least one pair that fails a threshold (332 of 363 within-family pairs pass). Closure is
  reported per family; `families.rule: clique` is available.
- **Links are candidates.** Nomination is screening. "Supported" means compatible with one
  shared parent on Gate 1 and above a *relative* bar on Gate 2 (the median of the compatible
  pairs, so about half pass by construction). It is not proof of a shared parent, and a
  half-sib link cannot be told from other second-degree relationships between families.
- **Nomination has no upper bound on theta by default** ("second degree or closer"), as in
  the original code and Methods. `nomination.theta_max: 0.177` restricts it to the
  second-degree band; the sweep shows the effect.
- **Low coverage: relatedness comes from NGSrelate.** BroodLink does not estimate theta and
  k0 / k1 / k2 from genotype likelihoods itself. With `--bisnp` and no `--relatedness`, it
  runs NGSrelate when a binary is installed: it looks for `ngsRelate-fast`, then `ngsRelate`,
  on the PATH, or takes `--ngsrelate PATH`. It concatenates the Beagle files, estimates the
  allele frequencies from the likelihoods (or takes `--freqs`), and calls the binary
  (`-G -f -n -z -p -O`). The sites are thinned to a balanced density along each chromosome,
  100,000 per Gb by default: the first site of each 10-kb window that passes the allele
  frequency filter is kept (`relatedness.ngsrelate_sites_per_gb`, 0 keeps every site).
  BroodLink does this before the call, so NGSrelate reads about a tenth of the sites of a
  typical whole-genome SNP set and needs a tenth of the memory and time; this is what makes
  the step practical on a laptop. [ngsRelate-fast](https://github.com/Isoris/ngsRelate-fast)
  is NGSrelate with the same rule built in as option `-D`; BroodLink uses that option only
  when you supply `--freqs` (it then leaves the Beagle file as it is).
  NGSrelate ([ANGSD/NgsRelate](https://github.com/ANGSD/NgsRelate)) is a separate GPL-licensed
  program: `environment.yml` installs it from bioconda (Linux and macOS; on Windows use WSL),
  so after `mamba env create -f environment.yml` the basic command uses it without any
  option. BroodLink (MIT) calls it and does not include its code. Tested with a stand-in
  binary in the test suite, and with real binaries on the example cohort (upstream NGSrelate,
  its bioconda package, and ngsRelate-fast; [docs/BENCHMARK.md](docs/BENCHMARK.md)): all 15
  families and all 7 links, none false, in every case. On the original cohort (226 individuals), one
  run with the thinned sites (86,387, against about 884,000 per pair in the published table)
  gave the same 51 families and the same 6 supported links; 87 unit pairs were nominated
  against 90, the differences being non-auditable pairs of small units near the q threshold.
  When no binary is found, `--bisnp` alone is hard-called (likelihood > 0.90) into a GRM,
  which underestimates half-sib kinship and has no k2, and the run report says so.
- **GRM thresholds are not benchmarked.** The original GRM benchmark measured concordance
  (AUC, recovery) and set no family threshold and no minimum marker count. BroodLink applies
  kinship >= 0.177 because an older script of the project did, and reports the marker count
  against two observed reference points (17,276 and 1,178 markers).
- **Reimplemented from the written Methods** (no original code existed): the QC rules, and the
  SNP scan for structural haplotypes. New in BroodLink, not rules of the original analysis:
  the numeric contamination flag, the genotype-concordance flag, sex / batch tests, the SV
  mask rule, setting ambiguous structural-haplotype genotypes to missing, the tracks.
- **Scan candidates are unvalidated.** On the original cohort the deletion scan alone
  overlapped 8 of the 41 published intervals and proposed 23 others. Default SNP windows (100
  SNPs) need dense data; small genomes or sparse SNPs are skipped with a note.
- **"All five criteria met" describes the groups of fish, not the DNA.** The criteria show that the
  fish fall into three clear groups at an interval. They do not show that the interval is an
  inversion: in the hatchery cohort, 317 of 395 matched windows outside the intervals (80%) met them
  too. An inversion needs its own evidence (breakpoints, assemblies, long reads).
- **Small cohorts.** The criterion "concordance" needs at least 30 unrelated fish
  (`inversions.min_unrelated`). With fewer, no interval can meet all five; the run then says so and
  the comparisons are skipped. Use `--use-tier all` to use all intervals on purpose.
- **All fish are taken as one generation,** the current one. The run warns when pairs look like parent and
  offspring; it does not sort fish into generations.
- **Tested on two data sets.** One generation, diploid, one population. Not tested on
  multi-generation pedigrees, strong population structure, inbred lines or polyploids.
  Performance: 216 individuals with 20,000 deletions and 20,000 permutations run in about 20
  minutes on a laptop; inputs are held in memory.
- **Ported figures are not the published figures.** They are drawn from the tables of the
  run with generated family colours and layouts; on the original cohort the printed numbers
  agree with the published ones except where [docs/DISPLAY_ITEMS.md](docs/DISPLAY_ITEMS.md)
  says otherwise (mainly the tag-variant evidence, whose original catalogue could not be
  rebuilt). Not drawn: the held-out prediction panel, the read-support quality bar, gene-family
  colours, the ideogram.
- **PCR markers are in-silico designs.** No primer was tested in a laboratory, and the gels in
  the figures are simulated from the designed product sizes. Check a pair against your own
  assembly (`--reference`) and for repeats before ordering. The Primer3 settings were recovered
  by reproducing the published primer table (33 of its 35 pairs are returned exactly; the
  original design script was not found), and the choice among deletions of equal rank is not
  recorded (3 of 35 intervals get the neighbouring deletion). Imprecise deletions have no
  consensus: with `--reference` their flanks are cut at the called coordinates, which may be
  off by a few bases. primer3-py is licensed GPL-2; BroodLink (MIT) therefore keeps it an
  optional dependency and never imports it unless it is installed.
- **Not implemented:** for the PCR markers, a search of the primers in a second assembly
  within one run (run again with that assembly as `--reference`), read-level checks of the
  deletion call behind a marker, and multiplexing of pairs; a tested likelihood-based k0 / k1 / k2 estimator (one is in the code,
  not wired and not tested); the parental-slot topology test (a junction barcode assumes the
  same parent on every link and is labelled a candidate; the recurrence test of a junction
  parent across two links is reported); held-out validation of links; the unresolved /
  incompatible distinction of family blocks; an exact maximum unrelated set (a greedy set is
  used); reading BCF; a `--bisnp`-only and a `--snp_indel`-only run on the original cohort
  ([docs/REPRODUCTION.md](docs/REPRODUCTION.md) lists what was not rerun and why).

## Documentation

- [SPEC.md](SPEC.md): what each step computes, states and limits ([PDF](docs/SPEC.pdf)).
- [MANUAL.md](MANUAL.md): install, run, read the results, use the exports ([PDF](docs/MANUAL.pdf)).
- [docs/INTERFACE.md](docs/INTERFACE.md): inputs, outputs, identifiers, coordinates and the exports.
- [docs/EXTRACTED_METHOD.md](docs/EXTRACTED_METHOD.md): where every step, threshold and null
  model comes from in the original scripts, and what was not found.
- [docs/REPRODUCTION.md](docs/REPRODUCTION.md): the original numbers, reproduced / differs /
  not run, with causes.
- [docs/BENCHMARK.md](docs/BENCHMARK.md), [docs/SWEEP.md](docs/SWEEP.md),
  [docs/DISPLAY_ITEMS.md](docs/DISPLAY_ITEMS.md), [CHANGELOG.md](CHANGELOG.md).

## How to cite

Andres Q. (2026) BroodLink: adaptive reconstruction of full-sib families, shared-parent links
and structural-haplotype barcodes from low-coverage cohorts. Version 0.2.0. Zenodo.
https://doi.org/10.5281/zenodo.24249045. Repository: https://github.com/Isoris/BroodLink.

Version 0.2.0 was published on Zenodo on 2026-11-16: version DOI 10.5281/zenodo.24249045,
concept DOI 10.5281/zenodo.24249044 (all versions).

See [CITATION.cff](CITATION.cff). The method is described in the thesis chapter the code was
extracted from; a reference will be added when it is public.
