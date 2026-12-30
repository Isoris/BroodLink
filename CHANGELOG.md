# Changelog

## 0.3.0.dev0 (unreleased; branch review-2026-12-08)

Review of 8 December 2026 against the use of BroodLink in the hatchery manuscript.

Changed default (30 December 2026)

- The comparisons use the intervals of large structural haplotypes that meet all five criteria. Before, they used all supplied intervals and all
  scan intervals that met two criteria. `inversions.use_tier` / `--use-tier` (`all_criteria`, `all`) and `inversions.use_list` / `--use-intervals FILE` change it;
  a configuration with the old name `barcode_min_tier` gives the old result. Every interval stays in the tables and exports with
  `used_in_tests` and the reason (`interval_selection.tsv`). When no interval is left, the step stops with the reason; there is no silent change to all intervals.
- The tier `high_confidence` is now called `all_criteria`: it shows clear groups of fish, not an inversion.
- To repeat older numbers: `--use-tier all`.
- `broodlink plan` stops with the reason when no interval can be used. This happens with deletions only and few unrelated fish (concordance cannot be
  calculated), and in cohorts without families (the family criterion cannot be passed). Before, it would have ended without its page.

New (28 December 2026)

- Warning when the random draws are too few (31 December 2026). A P from random draws cannot be smaller than 1 / (draws + 1), or 2 / (draws + 1) when both directions are counted. When this smallest P is
  too large for one test alone to pass, after the correction where there is one, a warning is printed and stands in the header of the table, in the notes of the run report or in the report of the
  sweep, with the number of draws that is enough. It also warns when the families or groups allow too few different arrangements. No P, q, state or default changes.
  The rule is in `broodlink/drawcheck.py`, the same file in every tool of the suite.
- `broodlink mito`, `--mito` and the folder `mitochondria/` (30 December 2026): mitochondrial type of every fish and family; for two linked families, whether the shared parent can be the
  mother (different types: no; the same rare type: favoured, with a probability); fish with another mother than their family; figure 25. Input: VCF, read counts, aligned FASTA or given types.
- Example data: `tests/data/mito_counts.tsv` with planted mothers; the full example run draws the figure of the mitochondrial types too.
- Equal values are no longer decided by the order of the rows (30 December 2026): marker set of Gate 1, ranks of the deletions that mark an arrangement, markers of the pedigree components,
  best partners. `best_partners` has the new column `partners_with_this_score`: how many partners are equally good for that fish. The suggested pairs of a plan can still be one of several
  equally good plans.

- `broodlink plan`: which fish to cross with which, as one page (`START_HERE.html`), from a VCF, known markers, PCR
  bands or karyotypes. Every `broodlink run` writes the page too.
- `broodlink crossing` and the folder `breeding/`, written by every run: pairs, component matrix and its null, cost of
  each pairing rule, pairing plans; markers of the pedigree components with flanking sequence, microsatellites and
  primers, checked on families left out; diversity inside and between components; sampling schemes; marker priority.
- Folder `arrangements/`, written by every run (`broodlink arrangements` rewrites it alone): diversity and divergence of the two
  arrangements with background, flanks, permuted labels, balanced draws, split SNP halves and control windows; frequency classes;
  profiles; sub-cluster sweep and combinations; karyotype against the columns of `--samples`.
- Folder `structural_variants/` (`broodlink variants`): catalogue, size classes, sequence per fish, linkage by distance, rare
  deletions shared by the two families of a link; blocks of linked calls; genotypes that fit no cross; concordance of full sibs;
  settings of the sharing score; fish lost at each limit of missing genotypes.
- `00_qc/qc_variant_screen.tsv` and `qc_variant_minimum_carriers.tsv`, for a `--snp_indel` VCF: false calls per fish, from the
  variants that only one fish carries against those it shares (six substitution types, effect when the VCF has one). Flags only,
  for small-variant calls only; every total is printed with and without rare variants.
- `--compare-vcf`: agreement of a second structural-variant caller with the first, by size and per fish.
- Figures 19 to 24: arrangements, sub-clusters, map of structural variants, shared deletions, structural variants.
- One VCF per chromosome can be given: the files are joined into one marker set.
- Folder `heldout/`, written by every run (`broodlink heldout` rewrites it alone): families, two-edge paths and links tested on
  markers that did not build them, each beside its null (halves of two families, pseudo-chains, wrong edges).
- `--roh` and the folder `roh/`: F_ROH per fish and chromosome on two denominators, length classes, share of each interval
  inside runs of homozygosity against windows of the same length; F_ROH of both parents in the crossing tables.
- PCR markers on insertions, also from callers that write no reference genotypes (candidates only).
- Second try at a relaxed threshold for intervals without a deletion marker (`marker_tier`,
  `pcr.selection.relaxed_frequency_difference`; null switches it off). A run can therefore return more primer pairs
  than before; the pairs at the main threshold do not change.

Fixed after an independent check of the new folders (28 December 2026)

- A cohort without any family runs to the end (it stopped in the audit).
- Fish named 001 are found in the relatedness and depth tables.
- Intervals that share one name in `--inversions` get their coordinates added to the name (their karyotypes were mixed).
- Allele frequencies of the arrangement classes are maximum-likelihood values. Mean dosages overstated diversity and hid fixed
  differences at low coverage. Tajima's D and theta are withheld when fewer than half of the genotypes are certain.
- An interval counts as assessed only with enough SNPs that have reads; intervals without karyotypes keep a row; control windows
  avoid every interval of the run.
- The jackknife value of FST is called `fst_spread_along_interval`: it is not a standard error.
- Cramer's V within families is computed within families. Sub-cluster combinations need deletions that tell every pair apart.
- "Above 95 % of unlinked pairs" needs at least 19 pairs; without audit scores the pairs are matched on family size.
- `structural_variants.link_fit_rule: exact` offers an exact test of the offspring ratio; the default is the published rule.
- Codes such as N/A, -9 and ? in `--samples` are missing values.

Fixed after an independent check of `broodlink plan` (28 December 2026)

- Fish names made of digits keep their leading zeros and a `#` inside a name is kept, so kinship, family and sex are no
  longer lost; a kinship table that matches no pair of fish is refused.
- `short_band_on` with an insertion: karyotype types read from a VCF and from bands now agree.
- `--kin-max`, `--male-uses`, `--kinship`, `--title`, `--type-names` and `--site-dosage` now reach the full run.
- A VCF given beside `--karyotypes` supplies the kinship and the heterozygosity; negative kinship counts as 0.
- `--focal`: an unknown interval is refused; a list with only focal intervals is planned.
- A caller output with a few reference genotypes is still read as a list of carriers, not as full genotypes.
- Marker priority uses the best marker of the interval; relaxed primer pairs are numbered R01, R02, ...
- Scanned intervals that repeat a supplied inversion (r2 at least 0.8) are left out of the plan.

Fixed: `deletion_paths.py` and `pcr.py` did not compile on Python before 3.12 (nested quotes in f-strings).

New

- Folder `exports/` and the command `broodlink export` (module `broodlink/exports.py`, config
  section `exports`): PLINK `.fam` with family and parent IDs, `pedigree_parents.tsv`,
  `pedigree_links.tsv`, `covariates.tsv`, `components.tsv` (pedigree components `CC<number>`),
  `kinship_theta_matrix.tsv`, the GRM of each marker class in the text format of GCTA,
  `inversion_karyotypes.vcf`, `arrangement_tag_variants.vcf`, `features_long.tsv`,
  `feature_annotation.tsv`, `frequencies_by_group.tsv`, `fixed_differences.tsv`. A missing
  value carries a state and a reason and is never 0.
- `SPEC.md`, `MANUAL.md` (PDF copies in `docs/`) and `docs/INTERFACE.md` (inputs, outputs,
  identifiers, coordinates and their base, exports).

- Maturity labels (author, 8 December 2026): module `broodlink/maturity.py`, command
  `broodlink maturity`, `maturity.tsv` of a run, field `maturity` of every `summary.json`,
  columns `maturity` and `maturity_note` of `exports/EXPORT_MANIFEST.tsv`, a comment line in
  the export files, labels in the command-line help and in the run report, and a warning at
  run time. The pedigree files of the exports (parent assignment, founders, junction
  handling) and the sex columns (sex attribution) are [METHOD NOT YET CORRECT]; the method was not
  changed (docs/REVIEW_2026-12-08.md, section 9). `broodlink.fam` starts with one comment line.

Fixed

- An interval that carries a name (for example `A15` in column 4 of the `--inversions` BED)
  keeps its coordinates in every step. Before, the PCR-marker step and the gene table of the
  barcode intervals read the coordinates from the interval name and needed names of the form
  `chrom:start-end`; with any other name the PCR-marker step was skipped and the gene table
  was empty.
- Relatedness computed by an NGSrelate binary called by BroodLink is put in the same form as a
  supplied table (`id1 < id2` as text, no self pair, one row per pair).
- The comment of `relatedness.method` said that `auto` uses the likelihood estimator of
  BroodLink; no step reads that key (the estimator is still not wired and not tested).

- After the verification of the first export version: `broodlink.fam` writes `0` in both parent
  columns by default (`exports.fam_parents: none`; `ids` writes the placeholder parents), because
  PLINK treats fish with named, absent parents as non-founders; the karyotype VCF has `##contig`
  lines, `POS` on the base before the interval and `INFO FEATURE` in place of a non-reserved
  `SVTYPE` value; a GRM marker count that is not known is `NA`, not 0; `frequencies_by_group.tsv`
  leaves the frequency empty on `NOT_TESTABLE` rows; column `in_fam_file` of `pedigree_links.tsv`
  is now `as_shared_parent`; named intervals are numbered in genome order in the barcode figures.

- Decisions of 8 December: [METHOD NOT YET CORRECT] stays on the pedigree inference and the sex
  attribution only; the junction rows of the barcode and the latent-parent labels of step 05 are
  [EXPERIMENTAL] (breeder reuse; parentage not confirmed; comment line in their tables); the family
  reconstruction of step 02 is [EXPERIMENTAL]; `exports.fam_comment_line: false` leaves the caution
  line out of `broodlink.fam`; the tests that need the full example run with every figure are marked
  `slow` and left out of the default suite (`pytest -m slow`).

Unchanged: every step result. The example outputs in `example/expected` are returned as before.

## 0.2.0 (2026-11-15)

Relatedness from genotype likelihoods: with `--bisnp` and no `--relatedness`, BroodLink runs
ngsRelate-fast or NGSrelate when one is installed (`ngsRelate-fast`, then `ngsRelate`, on the
PATH, or `--ngsrelate PATH`; new options `--freqs`, `--threads`; config
`relatedness.ngsrelate_binaries`, `ngsrelate_threads`, `ngsrelate_fast_sites_per_gb`). It
concatenates the Beagle files, thins the sites to a balanced density along each chromosome
(`relatedness.ngsrelate_sites_per_gb`, 100,000 per Gb by default, 0 = all: the first site of
each window that passes the frequency filter, the same rule as option `-D` of ngsRelate-fast;
not applied with `--freqs`), writes the allele-frequency file (EM on the likelihoods) and the
sample-name file, and calls the binary. Only the sites that can be kept are parsed. Files and
the command are kept in `01_relatedness/ngsrelate/`. Without a binary the GRM fallback is
used. Run once on the original cohort: same 51 families and same 6 supported links as with
the published relatedness table (docs/BENCHMARK.md).


PCR markers (step `10_pcr_markers`, `broodlink pcr-markers`): for every structural haplotype
the deletions inside it are screened, and one flanking primer pair is designed on the sequence
across the junction of the first suitable deletion.

- New module `broodlink/pcr.py`: screening rules of the published screening table (allele
  frequency difference >= 0.90 between the homokaryotype classes, heterokaryotypes at 0.30-0.70,
  deletion <= 1.8 kb), two design engines (Primer3 through the optional package primer3-py, the
  default and the procedure of the original study; the routine of the original deletion toolkit
  as the fallback), Tm as `primer3.calc_tm` (a pure-Python formula equal to it when primer3-py
  is absent), checks per pair, in-silico PCR against `--reference`, hairpin and dimer values
  (new in BroodLink).
- New inputs: `--reference FASTA` (small indexed reader, `.fai` used when present),
  `--consensus-vcf`, `--pcr-picks`, `--primer-engine`. The VCF reader keeps the split-read
  consensus of SV records (DELLY `CONSENSUS`, `CONSBP`).
- New tables `pcr_candidate_deletions.tsv`, `pcr_primers.tsv`, `pcr_markers_per_interval.tsv`
  (marker counts joined with the primers, one row per interval), `pcr_primer_order_list.tsv`;
  also `T13` to `T16` in `tables/` and the XLSX. Run report section and Methods paragraph.
- New figures `fig16_pcr_assay` (port of the assay figure, panels A-H), `fig17_pcr_simulated_gels`
  (paged, `pcr.gels_per_page` = 9) and `fig18_pcr_primer_schematic`.
- Example data: the simulated deletions carry a consensus; `simulate_pedigree.py --reference-only`
  writes the simulated reference (61 MB, not committed).
- `environment.yml` (conda / mamba, with primer3-py) and the extra `broodlink[primers]`.
- Finding recorded in `docs/EXTRACTED_METHOD.md`, section 18: the published primers were
  designed with Primer3, not with the toolkit routine (which returns none of them).

Figures: the published figures of the original study are now drawn by `broodlink run` from
the tables of the run (`docs/DISPLAY_ITEMS.md` has the panel-by-panel status and the
comparison with the original renders).

- `broodlink/figures/` replaces `figures.py`: house style of the originals (`style.py`), the
  views without a published counterpart (`generic.py`) and one module per published figure.
  Sixteen figures (`fig00` to `fig15`), PNG at 450 dpi (default was 300) and PDF, none taller
  than A4. `figures/MANIFEST.tsv` gains a `note` column (panels left out because their input
  is absent); `figures/LEDGER.tsv` lists every number printed in a ported panel with the table
  it came from.
- Ported: the shared-parent figure (matrix, nomination score, Gate 1, Gate 2, incidence,
  assignment completeness, opposite homozygotes, network by component), the matrix of all
  units, SV genotypes and kinship per marker class, cross-marker concordance (four panels and
  both headlines), relatedness and families, the barcode with deletion evidence, the barcode
  at gene level, the funnel to an unsampled parent, deletion genotypes along linked families
  and for the other links. `fig00_overview` (kinship matrices and network) is the front-page
  figure. Removed because a port shows the same thing: the old matrix, gates, incidence,
  network, theta / k2, family sizes, family effect, concordance and composite figures.
- biSNP panels are drawn whenever SNPs are given (kinship matrix, kinship distributions,
  matched biSNPs of the family effect, biSNP R0) and left out cleanly otherwise.
- New input `--genes` (GFF3 or BED): genes of every barcode interval and the gene-level
  barcode figure. Simulated gene file `tests/data/genes.gff3`.
- Step 5 (network) also writes: opposite homozygotes by relationship class
  (`opposite_homozygotes_*.tsv`), deletions that fit a Mendelian cross along chains of linked
  families and sharing per chromosome (`deletion_path_*.tsv`, `deletion_sharing_per_chromosome.tsv`).
- Step 7 (barcode) also writes: tag-variant evidence on the shared parent with its sweep and
  permutation check, the vote of a junction's links, the recurrence test of a junction parent
  across two links (previously listed as not implemented), genes per interval with `--genes`.
- Step 8 (family effect): frequency-matched SNPs as the reference level of every non-SNP class.
- Step 9 (concordance): the GRM of every marker class is written (`kinship_grm.npz` with
  `kinship_grm_individuals.tsv`); the summary table carries bootstrap intervals over families
  for AUC and recovery (previously not implemented), the class "SNPs outside SV regions" and
  the Pearson correlation of each SV GRM with it.
- Families imported with `--families` are described with the closure rules (closure, status,
  membership class) instead of being labelled "imported".
- The relatedness reader keeps the R0 column when the table has one.
- Progress output: step headers with timing, progress lines for long loops (silent for loops
  under 2 s), `--quiet`.
- New config sections `concordance`, `deletion_paths`, `barcode.tag_evidence`,
  `barcode.augmentation`, `barcode.recurrence`, and `figures.individual_noun`,
  `figures.haplotype_label`, `figures.max_chain_figures`, `figures.gene_level_*`.
- Present in the code but not wired and not tested: a likelihood-based relatedness estimator
  (`relatedness.method`, `relatedness.ml`); `--bisnp` without a relatedness table still uses
  NGSrelate when installed, otherwise the GRM.

## 0.1.0 (2026-11-13)

First release. The analysis logic is extracted from the scripts of one hatchery-cohort study
(see `docs/EXTRACTED_METHOD.md`); inputs are generalised and the refactor is checked against
the original results (`docs/REPRODUCTION.md`).

- `broodlink run`: QC, relatedness, full-sib families, half-sib nomination, two-gate audit,
  network with latent parents and slot limit, structural haplotypes (local-PCA genotyping,
  automatic scan, tag variants, sub-clusters), shared-parent barcode, family effect,
  cross-marker concordance; tables (TSV + XLSX), statistics, figures, tracks, reports.
- One subcommand per step, `report`, `sweep`, `benchmark`.
- Synthetic cohort with truth tables, generated by `tests/data/simulate_pedigree.py`.
- Reimplemented from the written Methods (no original code existed): QC rules, the SNP
  local-PCA scan.
- Not implemented: see "Limits" in the README.
