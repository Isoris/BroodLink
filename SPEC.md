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
- A parent is never sampled: every parent ID is an inferred, unsampled individual of unknown
  sex. Where a family lies on two or more supported links the number of shared parents is not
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
| 06 Structural haplotypes | per interval: local PCA of the dosage, 1-D k-means with three clusters on PC1, fitted on the unrelated subset; five criteria give the tier. Tag variants: carrier-frequency difference between the homokaryotype classes >= 0.6, at least 5 called individuals per class. Scan: local PCA in SNP windows, linkage among deletions in fixed windows | `inversions.*` |
| 07 Barcode | posterior of the shared parent per interval: prior x product over the families of the likelihood of their offspring with the private parent summed out (error 0.03; Hardy-Weinberg prior from the individuals in families); called at posterior >= 0.90. Tag evidence: variants homozygous in a fish of both families, at least 2 tags of difference >= 0.8 | `barcode.*` |
| 08 Family effect | eta squared of each marker by family against permuted family labels | 1,000 permutations |
| 09 Concordance | GRM of each marker class; AUC and recovery of within- against between-family pairs; bootstrap over families | 1,000 resamples |
| 10 PCR markers | deletions inside an interval with a frequency difference >= 0.90 between the homokaryotype classes, heterokaryotypes at 0.30 to 0.70, length <= 1.8 kb; one flanking primer pair per interval (Primer3 settings of the original study, or a built-in routine) | `pcr.*` |
| Exports | PLINK `.fam`, covariates, kinship matrices, karyotype and tag-variant VCF, long feature table, frequencies and fixed differences per group | `exports.*` |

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
- Interval tier: high confidence (five criteria), candidate; scan intervals are always
  "candidate, detected automatically, not validated".
- Barcode call: `0/0`, `0/1`, `1/1` at posterior >= 0.90, else unresolved.
- Exports: `CALLED`, `LOW_SIGNAL`, `NOT_TESTABLE`, with a reason; a missing value is never 0.

## 6. Determinism

A run is fixed by the inputs, the configuration and the seed (`seed: 1`). Every table header
carries the version, the configuration hash and the seed. The nomination is a Monte Carlo
test: the set of nominated pairs between small units changes a little with the seed below
about 20,000 permutations ([docs/SWEEP.md](docs/SWEEP.md)).

## 7. Tests

`pytest` (65 tests): unit tests of every rule, runs of the simulated cohort in each input
mode against the simulated truth, comparison with the stored example outputs, and the
exports. No test needs the catfish cohort.

## 8. Not implemented

A tested likelihood estimator of k0 / k1 / k2 (one is in the code, not called by any step);
the parental-slot topology test of a junction; held-out validation of links; an exact maximum
unrelated set; reading BCF; PLINK binary output; search of primers in a second assembly within
one run.
