# BroodLink specification

Version of this page: branch `review-2026-12-08`, BroodLink 0.3.0.dev0 (published version:
0.2.0, https://doi.org/10.5281/zenodo.24249045). BroodLink is the pedigree part of the
hatchery tool suite: it holds the families, the links between families, the pedigree
components and the karyotypes of large structural haplotypes of one cohort.

## 1. Purpose

From one cohort of related individuals without pedigree records (hatchery broodstock: a few
hundred fish, many of them siblings, sequenced at low coverage), BroodLink

1. checks the samples and the inputs (step 00);
2. takes or computes pairwise relatedness (01);
3. reconstructs full-sib families (02);
4. nominates pairs of families that may share one parent (03) and audits them on markers
   that were not used for the nomination (04);
5. builds the network of families, with latent parents and the two-parent slot limit (05);
6. genotypes large structural haplotypes (candidate polymorphic inversions), scans for
   them, and lists the deletions and duplications that tag one arrangement (06);
7. infers the genotype of each shared parent at those intervals, the barcode (07);
8. measures how much of each marker class follows the families (08, 09);
9. designs PCR primer pairs on deletions that tag an arrangement (10);
10. writes tables, statistics, figures, browser tracks, a run report, a Methods text and
    exports for association, QTL and breeding programs.

## 2. Scope and limits

- One generation, diploid, one population. Families are relatedness-based groups, not
  pedigree records. Links are candidates: "supported" means compatible with one shared parent
  (Gate 1) and above a relative bar of structural-variant sharing (Gate 2).
- BroodLink does not estimate theta and k0 / k1 / k2 from genotype likelihoods itself: it
  reads a relatedness table or calls NGSrelate; without either it uses a GRM (no k2).
- [METHOD NOT YET CORRECT] A parent is never sampled: every parent ID of the exports is a placeholder for an
  unsampled individual of unknown sex (section 6). Where a family lies on two or more supported links the number of shared parents is not
  resolved.
- Arrangement classes 0 and 2 are labels. BroodLink infers no orientation and no ancestral
  state, and a karyotype is a dosage of an arrangement, not a copy number.
- PCR primers are in-silico designs; none was tested in a laboratory.
- Tested on two data sets: the catfish cohort it was extracted from (216 fish) and a
  simulated cohort (80 individuals) shipped with the code.

## 3. Method of each step

| Step | Rule | Defaults (configuration key) |
|---|---|---|
| 00 QC | flags only: low call rate, identical genotypes, possible contamination, sex / batch effects; removal on request | `qc.*`; `samples.exclude_confirmed` |
| 01 Relatedness | the supplied table as is; else NGSrelate on thinned sites; else VanRaden GRM, kinship = GRM / 2. Classes: duplicate, first, second, third degree | theta 0.354, 0.177, 0.0884, 0.0442 (`relatedness.*`) |
| 02 Families | full-sib pair: theta >= 0.177 and k2 >= 0.15; a family is a connected block of full-sib pairs; closure = share of within-family pairs that pass | `families.theta_min`, `families.k2_min`, `families.rule` |
| 03 Nomination | per pair of units: fraction of cross-unit pairs with theta >= 0.0884, against the same fraction with unit labels permuted among individuals; P = (exceedances + 1) / (permutations + 1); Benjamini-Hochberg q < 0.05 | 20,000 permutations (`nomination.*`) |
| 04 Audit | Gate 1: mean per-marker log-likelihood ratio of one shared parent, and of both parents shared, against no shared parent (genotype error 0.03, Hardy-Weinberg priors, allele frequency 0.02 to 0.98); compatible when the first is > 0 and the second < 0. Gate 2: share of loci with a carrier in either family that have a carrier in both, per SV class, against the 40 non-nominated pairs nearest in the Gate-1 score; supported when above the median of the compatible nominated pairs in at least one class. Families of at least 4 | `audit.*` |
| 05 Network | components of the links that were not rejected; latent parents = maximal sets of mutually linked families per size tier; slot limit = partners of a family split into two groups of mutually linked families | `network.slot_tiers` 4, 3, 2 |
| Held-out: families | markers that did not build the families (audit classes, structural haplotypes; called in >= 20 fish, allele frequency 0.02 to 0.98). Mean log-likelihood ratio per marker of one parental pair for both parts of a split family against two pairs: every split up to 8 fish, 300 random splits above. Each fish against the rest of its family. Controls: halves of two families (60 per family), a fish of another family against the whole family (20 per family; it may share a parent) | `heldout.*` |
| Held-out: paths of two links | per withheld fish, log probability of its genotypes under isolated families, one direct edge, one parent of the central family in both links (M_same) or one in each (M_chain). Only paths of two supported links are tested. Null: 240 pseudo-chains of families without a nominated link (centre >= 6 fish, ends >= 4). 95 % interval: bootstrap over chromosomes. `slot_call` needs the interval on one side of zero and P < 0.05 (rule new in BroodLink) | `heldout.*` |
| Held-out: links | leave one edge out: gain of the edge over isolated families for the withheld fish, against wrong edges (one end replaced by an unlinked family of the same size +- 1 fish, up to 30 per end). Leave one family out: joint probability of a whole family given the other two of the path, against the pseudo-chains | `heldout.*` |
| 06 Structural haplotypes | per interval: local PCA of the dosage, 1-D k-means with three clusters on PC1, fitted on the unrelated subset; five criteria give the tier. Tag variants: carrier-frequency difference between the homokaryotype classes >= 0.6, at least 5 called individuals per class. Scan: local PCA in SNP windows, linkage among deletions in fixed windows | `inversions.*` |
| 07 Barcode | posterior of the shared parent per interval: prior x product over the families of the likelihood of their offspring with the private parent summed out (error 0.03; Hardy-Weinberg prior from the individuals in families); called at posterior >= 0.90. Tag evidence: variants homozygous in a fish of both families, at least 2 tags of difference >= 0.8 | `barcode.*` |
| 08 Family effect | eta squared of each marker by family against permuted family labels | 1,000 permutations |
| 09 Concordance | GRM of each marker class; AUC and recovery of within- against between-family pairs; bootstrap over families | 1,000 resamples |
| 10 PCR markers | deletions inside an interval with a frequency difference >= 0.90 between the homokaryotype classes, heterokaryotypes at 0.30 to 0.70, length <= 1.8 kb; one flanking primer pair per interval (Primer3 settings of the original study, or a built-in routine). An interval without a pair is tried again at 0.80 (`marker_tier` relaxed) | `pcr.*` |
| 10 Insertions | same rule for insertions of at least 20 bp when the file has reference genotypes. Without them: share of fish with a detection, difference >= 0.7 between the homokaryotype classes and above every one of 20 label shuffles; candidate only. Records within 20 bp whose lengths differ by at most 10 % (or 5 bp) are one insertion. A file counts as having reference genotypes when at least 5 % of its cells are 0/0 (or some are and at most 20 % are missing) | `pcr.insertions.*` |
| Runs of homozygosity | read from `--roh`, not called. F_ROH = bases in tracts of at least 100 kb / length of the chromosomes (span), or callable bases in them / callable bases (needs `--mask`). `--mask-exclude` regions leave numerator and denominator; the length rule is applied to the tract as called. Classes 0.1 to 1 Mb and >= 1 Mb. A fish without a row in the file is NOT_ASSESSED. Interval share in ROH by genotype, against 200 random windows of the same length on the same chromosome (new in BroodLink) and the windows at the same distance from a chromosome end on the other chromosomes; no window overlaps an interval. Inside against outside: Wilcoxon signed-rank test, all fish and the unrelated subset | `roh.*` |
| Mitochondrial types | read from `--mito`, not called from reads. A base needs 2 reads and 80 % of them. A fish joins a type when it differs from its consensus at fewer than 3 sites (or 2 % of the variable sites compared, or 4 times the median difference between two fish of one family, if more) and fits no other type; a base that one fish alone carries is left out of the typing unless the fish has as many as the limit; it needs 10 % of the variable sites. Link, different types: not the mother. Same type: P(mother) = m / (m + (1 - m) q), q = (k + 1 + j) / (n + 1 + 2j), k of n other families with the type, j = 0.5 or 1, families or groups of linked families as units; smallest and largest P written; favoured from 0.75 | `mito.*` |
| Arrangements: diversity | homokaryotypes 0 and 2; allele frequency by maximum likelihood from genotype likelihoods (from genotypes: their mean), fish without reads left out, SNP used when at least half of each class (and 5 fish) has reads. pi = 2p(1-p) n/(n-1); FST = Hudson, ratio of sums; Tajima's D over SNPs segregating in the class (likelihood-ratio test, P < 0.01), withheld when fewer than half of the genotypes are certain (about 6x). Beside: other chromosomes, 1-Mb flanks, 20 label permutations, 200 draws of one fish per family with equal class sizes, classes called on the other half of the SNPs, windows of equal length outside every interval of the run | `arrangements.*` |
| Arrangements: frequency classes, profile | fixed: >= 0.95 against <= 0.05; nearly fixed: >= 0.80 against <= 0.20; 40 bins inside, four per flank; edge = outer 10 %, interior = central half | `arrangements.*` |
| Arrangements: sub-clusters | merge distance 1.5 to 4 SD; heterokaryotypes given to the closest pair of sub-clusters by deletion dosage, when at least 5 deletions tell every two pairs apart; realised = at least 3 fish and 10 % | `arrangements.*` |
| Arrangements: sample columns | karyotype against each column of `--samples`: chi-square, 5,000 permutations over all fish, unrelated fish, and inside families; q per column | `arrangements.*` |
| Structural variants | counts, lengths, size classes, sequence per fish; absolute r between calls by distance; deletions that fit a cross (exact P >= 0.05, 2 % error) in both families of a link by allele-frequency class, beside 40 pairs of families without a link nearest in LLR_one (without audit scores: nearest in family sizes); above 95 % is said with at least 19 pairs only | `structural_variants.*` |
| Structural variants: blocks | calls outside the intervals, starts within 500 kb, joined at \|r\| >= 0.7, 0.8, 0.9 when the correlation holds over families (sign flips, q <= 0.05), cut by average linkage at 0.7; at least 3 calls at 2 loci; beside the count with fish shuffled within each call | `structural_variants.block_*` |
| Structural variants: second caller | `--compare-vcf`: best call of the same class by reciprocal overlap (0.5, 0.8); insertions: starts within 100 bp, shorter / longer length. Never enters a pedigree step | `structural_variants.compare_*` |
| Structural variants: checks | deletions that fit no cross per family and in several families; 12 settings of the sharing score; identical genotypes among full sibs against sets with one fish per family; fish lost at each limit of missing genotypes | `structural_variants.*` |
| Breeding: crossing | every pair: kinship, share of intervals expected heterokaryotypic in the offspring (Mendel); plans = exact maximum-weight matching under the kinship rule, beside random plans; component contrast against labels permuted over whole families | `breeding.*` |
| Breeding: component markers | per variant class: frequency difference between one pedigree component and the others; checked by assigning each family with markers chosen without it, beside permuted component labels | `breeding.*` |
| Breeding: diversity | genotype entropy = inside + between components; HT - HO = (HT - HS) + (HS - HO); null: component labels permuted over whole families | `breeding.permutations` |
| Breeding: sampling | variant states recovered in n fish: random, one per family, one per component, family by family | `breeding.sampling_*` |
| Breeding: marker priority | rarer arrangement < 0.30, or Hardy-Weinberg exact test q <= 0.01 in unrelated fish, against the presence of a marker | |
| Plan page | expected heterozygosity of an offspring per site p1(1 - p2) + p2(1 - p1); kinship KING-robust when none is given | `broodlink plan --help` |
| Exports (pedigree files and sex columns [METHOD NOT YET CORRECT]) | PLINK `.fam`, covariates, kinship matrices, karyotype and tag-variant VCF, long feature table, frequencies and fixed differences per group | `exports.*` |

Sources of every rule and threshold: [docs/EXTRACTED_METHOD.md](docs/EXTRACTED_METHOD.md).
Agreement with the published numbers of the catfish cohort:
[docs/REPRODUCTION.md](docs/REPRODUCTION.md).

## 4. Inputs, outputs, identifiers, coordinates

The contract is [docs/INTERFACE.md](docs/INTERFACE.md). In short:

- Fish ID = the sample name of the inputs, in full, never changed.
- Family `F<number>`; a fish in no family is the unit `S_<fish ID>`.
- Link `<family>x<family>`; pedigree component `CC<number>`.
- Interval = the name given in the BED (any text); variant = the ID of the VCF record.
- Interval tables: 0-based start, end exclusive. Variant tables and VCF: 1-based, end
  inclusive. Exports: `feature_annotation.tsv` 0-based half-open, VCF 1-based.

## 5. States and reliability labels

- Step status in the run report: benchmarked, provisional, reimplemented from Methods, skipped.
- Link status: supported, Gate-1 only, provisional (a family below the audit size),
  rejected, nominated not audited.
- Interval tier: all five criteria met (`all_criteria`), candidate; the comparisons use the first
  unless `inversions.use_tier` says otherwise; this is no proof of an inversion; scan intervals are always
  "candidate, detected automatically, not validated".
- Barcode call: `0/0`, `0/1`, `1/1` at posterior >= 0.90, else unresolved.
- Exports: `CALLED`, `LOW_SIGNAL`, `NOT_TESTABLE`, with a reason; a missing value is never 0.

## 6. Maturity labels

- **[TESTED]**: unit tests and a known-answer or positive / negative control pass.
- **[EXPERIMENTAL]**: runs, but is not validated against an independent answer.
- **[METHOD NOT YET CORRECT]**: known or suspected wrong method.

The labels are machine-readable: `broodlink maturity` prints them, a run writes `maturity.tsv`, every
`summary.json` has the field `maturity`, `exports/EXPORT_MANIFEST.tsv` has the column `maturity`, the
export files carry a comment line, and a warning is printed at run time for everything labelled [METHOD NOT YET CORRECT].
A label describes the method and its tests, not one run.

| Component | Label | Basis |
|---|---|---|
| Steps 00 QC, 01 relatedness, 03 nomination, 04 audit, 05 network (components, slot limit), 08 family effect, 09 concordance, 10 PCR markers | [TESTED] | simulated cohort with known truth; published numbers of the catfish cohort returned where stated in docs/REPRODUCTION.md. PCR primers are in-silico designs |
| Step 06, karyotypes of supplied intervals | [TESTED] | simulated truth |
| `broodlink crossing`, `broodlink plan`, folder `breeding/` | [EXPERIMENTAL] | known answers; crossing, diversity and sampling tables equal those of the original cohort; no cross was made to check an expectation |
| Folder `arrangements/` | [EXPERIMENTAL] | planted frequencies, missing reads, labels and combinations recovered; textbook value of Tajima's D. Original cohort, 6 intervals: with class frequencies as mean dosages, diversity, dXY, dA and FST were within 0.01 of the published values. The likelihood estimate used now gives pi 1 to 17 % lower and FST 0.02 to 0.03 higher {definition}; simulations at 4x to 15x put it within 1 % of the truth for pi and dXY, where mean dosages overstate pi by 6 % at 10x and 23 % at 4x. Classes come from the same SNPs; clusters are not haplotypes |
| Folder `structural_variants/` | [EXPERIMENTAL] | known answers; original cohort: call counts, lengths and sequence per fish equal, shared deletions per link within 5 %; agreement of two callers equal in every size class checked and in the carriers per fish; sibling concordance equal; settings of the sharing score within 9 cells of 168; misfits 2,692 against 4,131 {exact P here, 300 random draws there: the draws alone explain it}; blocks 279 against 306 at \|r\| >= 0.9, 824 against 606 at 0.8, 1,100 against 746 at 0.7 {correlation over the cohort here, within families there}. The calls themselves are not validated |
| Folder `heldout/` | [EXPERIMENTAL] | planted wrong fish, slots and links recovered, unlinked path unresolved; every value of the original cohort returned (families, paths, pseudo-chains, links). Conditional on the families and links found from relatedness; the classes of the link audit are not independent evidence for a link (`marker_classes.tsv`) |
| `broodlink mito`, folder `mitochondria/`, `--mito` | [EXPERIMENTAL] | planted types, wrong fish and shared parents; the result of the original cohort returned (0.78 to 0.87). No family with a known mother was tested |
| Folder `roh/`, `--roh` | [EXPERIMENTAL] | known answers; tables of the original cohort returned. The runs come from another program and are not checked |
| Step 10, insertion markers | [EXPERIMENTAL] | planted insertions recovered; no laboratory test |
| Step 06, scan for intervals | [EXPERIMENTAL] | candidates, not validated |
| Step 06, arrangement-tag screen | [EXPERIMENTAL] | no independent answer |
| Step 02, family reconstruction | [EXPERIMENTAL] | the simulated families and the 51 published families are returned, but no independent pedigree check exists (no known parents, no pedigree records) |
| Step 07, barcode of a single link | [TESTED] | simulated parents |
| Step 07, junction rows (`J_<family>`, kind = junction) | [EXPERIMENTAL] | breeder reuse; parentage not confirmed. One parent is assumed on every supported link of a junction family; the barcode of a parent shared by three families rests on this assumption |
| Step 05, latent-parent labels (`H<number>`, `latent_parents.tsv`) | [EXPERIMENTAL] | breeder reuse; parentage not confirmed. Maximal sets of mutually linked families taken as one parent each; bookkeeping labels |
| Step 07, tag evidence | [EXPERIMENTAL] | the original tag catalogue could not be rebuilt |
| Likelihood estimator of k0 / k1 / k2 | [EXPERIMENTAL] | in the code, not called, not tested |
| Exports: `kinship_theta_matrix.tsv`, `features_long.tsv`, `feature_annotation.tsv`, `frequencies_by_group.tsv`, `fixed_differences.tsv` | [TESTED] | read back against the step tables; known answers |
| Exports: the two VCF files, the GRM files, pedigree components `cc` | [EXPERIMENTAL] | read back; not validated in an association analysis; CC member lists not compared with an independent table |
| Exports: `broodlink.fam`, `pedigree_parents.tsv`, `pedigree_links.tsv`, parent columns of `covariates.tsv` and `components.tsv`, sex columns | [METHOD NOT YET CORRECT] | see the caution below |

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

## 7. Determinism

A run is fixed by the inputs, the configuration and the seed (`seed: 1`). Every table header
carries the version, the configuration hash and the seed. The nomination is a Monte Carlo
test: the set of nominated pairs between small units changes a little with the seed below
about 20,000 permutations ([docs/SWEEP.md](docs/SWEEP.md)).

## 8. Tests

`pytest` (159 tests, the default suite): unit tests of every rule, runs of the simulated cohort in each
input mode against the simulated truth, and the exports. `pytest -m slow` (21 tests): the tests that
need the full run of the example with every figure, among them the comparison with the stored
example outputs. No test needs the catfish cohort.

## 9. Not implemented

A correct pedigree inference and sex attribution (section 6).

A tested likelihood estimator of k0 / k1 / k2 (one is in the code, not called by any step);
calling runs of homozygosity (they are read with `--roh`); consequence classes of coding variants; static figures of
the breeding tables (the page draws them); marker-priority flags for arrangement diversity and immune genes; an exact maximum
unrelated set; reading BCF; PLINK binary output; search of primers in a second assembly within
one run.
