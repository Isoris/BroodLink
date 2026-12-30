# Reproduction of the original analysis

BroodLink was extracted from analysis scripts that had already produced published numbers
for one cohort (216 retained individuals of 226 sequenced). This page compares BroodLink
with those numbers (first compared at version 0.1.0; the core steps are unchanged in 0.2.0). Each line is marked **reproduced**, **differs** (with the cause)
or **not run** (with the reason and the command). No threshold was tuned to match.

How it was run: on the original intermediate tables (the likelihood-based relatedness table,
the deletion and duplication genotype matrices, the karyotype table of the 41 intervals, the
stored per-interval SNP dosage, the stored GRMs), through a local, git-ignored configuration
that names the files and the ten excluded samples. No cohort data, sample identifier or
path is part of this repository. Raw reads, alignments and the genotype-likelihood files
were not reprocessed.

Seed 1; 20,000 permutations for the nomination; 1,000 for the family effect.

## (a) Full run

`broodlink run --relatedness <NGSrelate .res> --gt <DEL matrix> --gt <DUP matrix>
--haplotypes <karyotypes of the 41 intervals> --inversions <41 intervals.bed>
--samples <sample order> --config <local config>`

From 30 December 2026 the comparisons use only the intervals that meet all five criteria. To repeat
the published numbers, which rest on all 41 intervals, add `--use-tier all`. For the shared parent
of families F19, F1 and F3, stored karyotypes give 24 of 41 states at posterior >= 0.95 as published
(25 at 0.90); with the 34 all-criteria intervals of the paper the same calculation gives 19 of 34
(20 at 0.90). The state of an interval does not depend on the other intervals.

| Quantity | Published | BroodLink | Status |
|---|---|---|---|
| Individuals analysed | 216 | 216 | reproduced |
| Families / individuals in families / unassigned | 51 / 188 / 28 | 51 / 188 / 28, the same sets of individuals | reproduced |
| Within-family pairs passing both thresholds | 332 of 363 | 332 of 363 | reproduced |
| Closed families | 38 (12 unresolved, 1 incompatible) | 38 closed, 13 not closed | reproduced for "closed"; the rule separating unresolved from incompatible was not found, so BroodLink reports "not closed" only |
| Families of at least 4 | 23 | 23 | reproduced |
| Unrelated subset | 78 (exact maximum set) | 78 (greedy set) | same size; the members were not compared |
| Units / unit pairs | 79 / 3,081 | 79 / 3,081 | reproduced |
| Nominated unit pairs (20,000 permutations) | 90 (54 family-family, 36 with an unassigned individual) | 90 (54 + 36), the same 90 pairs, with the original family labels and with BroodLink's own labels | reproduced |
| Pairs between families of at least 4 | 253 | 253 | reproduced |
| of which nominated / pass Gate 1 / rejected | 12 / 11 / 1 | 12 / 11 / 1 | reproduced |
| Gate 2, deletions: median sharing, matched null, P | 0.779, 0.701, 0.0023 | 0.7794, 0.7011, 0.0023 | reproduced |
| Gate 2, duplications | 0.663, 0.532, 0.0023 | 0.6631, 0.5321, 0.0023 | reproduced |
| Supported links / families / components | 6 / 11 / 5 | 6 / 11 / 5, the same six pairs | reproduced |
| Supported by DEL + DUP / DEL / DUP; Gate 1 only | 4 / 1 / 1; 5 | 4 / 1 / 1; 5 | reproduced |
| Post-audit network, families of at least 3: links, latent parents | 22 edges (11 accepted, 10 provisional, 1 rejected), 14 maximal cliques | 21 kept links + 1 rejected, 14 latent parents | reproduced |
| Slot-limit violations at minimum size 4 / 3 / 2 | 0 / 1 / 4 | 0 / 1 / 4 | reproduced |
| Barcode of the parent shared across three families (41 states) | 25 at posterior >= 0.90, 24 at >= 0.95 | 25 and 24 | reproduced |
| Family effect, median eta squared (null): deletions | 0.585 (0.285), 17,524 tested | 0.5846 (0.2845), 17,524 | reproduced |
| duplications | 0.528 (0.278), 1,182 | 0.5278 (0.2779), 1,182 | reproduced |
| inversions | 0.602 (0.266), 41 | 0.6024 (0.2655), 41 | reproduced |
| Cross-marker concordance: AUC, recovery (deletions 17,276; duplications 1,178; inversions 41) | 0.99982, 95.9%; 0.99708, 74.1%; 0.98058, 29.8% | the same values | reproduced after a correction (below) |

Notes on (a):

- **Monte Carlo.** The count of 90 depends on the number of permutations and on the seed
  (82 at 2,000 permutations in a first check; 84-85 at 1,500 and 88 at 5,000 across three
  seeds). The pairs between families of at least 4 did not change in any run. BroodLink
  names families by size, not by the original numbers; with either naming the same 90 pairs
  were nominated at 20,000 permutations and seed 1.
- **Correction made during this check.** The original GRM filter "called in at least 100 of
  216 individuals" had been stored as the rounded fraction 0.463, which dropped ten
  deletions called in exactly 100 individuals (17,266 instead of 17,276 markers). The
  default fractions were corrected to 0.4629 and 0.6944 and the concordance step rerun.
  This is a fix of a transcription error, not a tuned threshold.
- **Families are connected blocks.** The published Methods describe families as groups of
  mutually consistent pairs; the published 51 families are the connected blocks of full-sib
  pairs, and 13 of them contain a pair that fails a threshold. BroodLink reproduces the
  blocks and reports the closure.
- **No upper bound in the nomination.** The published statistic is "theta >= 0.0884", second
  degree or closer. With an upper bound of 0.177 the count differs (93 against 88 at 5,000
  permutations; see `SWEEP.md`).
- **QC flags.** BroodLink's QC ran on the 226 sequenced individuals and flagged 5 low-coverage
  samples, 3 pairs with identical genotypes and 21 individuals by its numeric contamination
  rule. That rule is new in BroodLink (the original screen fixed no number) and flags far
  more individuals than the original analysis excluded; the ten exclusions of the original
  were taken from the local configuration, not from these flags. Not compared further.
- The total number of barcode states called over all links (230 of 492) has no published
  counterpart: the published count for seven links (137 of 287) includes a link at minimum
  family size 3, which BroodLink's barcode step does not include by default.

## (b) One input at a time

Reference: the 51 families and the 6 supported links of the full run.

| Mode | Families identical to the 51 | Pair precision / recall | Links | Status |
|---|---|---|---|---|
| `--gt` only (deletion and duplication matrices; GRM of deletions, audit on duplications; through the command line) | 42 (49 called) | 0.80 / 0.99 | 6 supported: 4 of the reference six, 2 others; 5 of the six among the kept links | run; differs from the full run because a GRM has no k2 (families sharing a parent merge) and the nomination uses GRM kinship |
| SNPs: stored GRM of every third SNP (1,307,168), nomination and audit on deletions and duplications by the library functions, 5,000 permutations | 46 (49 called) | 0.98 / 0.99 | 7 supported: all six of the reference, 1 other | run outside the command line; not the single-input split mode |
| `--bisnp` only through the command line | | | | **not run** as a single-input mode (the biSNPs were read once, together with the relatedness table and the SV matrices: see "Quantities added with the figure ports"); command in `BENCHMARK.md` |
| `--snp_indel` only | | | | **not run**: the small-variant cohort VCF was not among the located inputs. `broodlink run --snp_indel <cohort.vcf.gz> --samples <list> --out out_snp_indel` |

## (c) `--relatedness` alone

`broodlink run --relatedness <NGSrelate .res> --samples <sample order> --config <local config>`

| Quantity | Expected | BroodLink | Status |
|---|---|---|---|
| Families | the same 51 | 51, identical sets | reproduced |
| Nominated unit pairs | the same 90 | 90, the same pairs | reproduced |
| Audit | none | none; links labelled "nominated, not audited" | as designed |

## (d) Mask and depth

| Quantity | Published | BroodLink | Status |
|---|---|---|---|
| Callable mask | 576,895,264 bp, 59.85% of 963,905,721 bp | | **not run**: needs the soft-masked reference FASTA. `broodlink run ... --mask <soft-masked.fa> --genome <fa.fai>`; the span and share are printed in every table header |
| Per-sample heterozygosity over the mask | | | **not run**: needs the genotype-likelihood files and the mask |
| Median depth over the mask / over the assembly | 2.54x / 9.64x | | **not run**: the per-sample depth table was not located. `--depth <table or mosdepth folder>` reports both in separate columns |

The mask code (BED and soft-masked FASTA, intersection, exclusion, the structural-variant
rule) is covered by unit tests and by the synthetic run only.

## (e) The 41 intervals

| Quantity | Published | BroodLink | Status |
|---|---|---|---|
| Karyotypes from SNPs: BroodLink's local-PCA genotyping on the stored per-interval SNP dosage, against the published calls (all 216 individuals, forced calls) | | median 98% of individuals identical per interval; at least 95% in 33 intervals, at least 90% in 35; 5 intervals below 80% (49-69%), all five in the "candidate" tier of the original; identical for all individuals in 5 intervals | **differs**. BroodLink fits the three clusters on the unrelated subset and projects the others; the script that made the published full-cohort calls was not found. Fitting on all individuals gives at least 95% in 38 intervals, minimum 66% |
| Ambiguous genotypes set to missing | none (forced calls) | median 7% of individuals per interval | new rule in BroodLink |
| Tiers | 34 with all five criteria met, 7 with some | 35 and 6; the same tier for 40 of 41 intervals | **differs** by one interval (criterion 5 is defined as "above the 95th percentile of the null" because the original comparison was not found) |
| Karyotypes from deletions alone, against the published calls | not published | 41 of 41 intervals genotyped; median concordance 0.94; at least 0.90 in 25 intervals, at least 0.80 in 33; minimum 0.45; median 19% of individuals ambiguous | new; deletion-only karyotypes are usable for most intervals, not all |
| Sub-clusters inside arrangements supported by deletions | 32 of 37 splits (one class), 21 of 35 (the other) | 31 of 35 and 19 of 29 | **differs**: BroodLink's run used PC1 / PC2 of the deletion-based local PCA (no SNP input in this run) and sets ambiguous individuals to missing; the published values come from the SNP-based PCA |
| Arrangement-tag deletions | 2,080 catalogued, 875 with tag strength >= 0.8 | 1,621 with difference >= 0.6, 905 with >= 0.8, 70 fully private | **differs**: the catalogue script was not found; BroodLink requires 5 called individuals per class (the catalogue required 20 and 10), keeps only differences >= 0.6 and uses its own deletion-based genotypes in this run |
| Scan: published intervals overlapped by a deletion-scan candidate | not published | 8 of 41; 23 further candidates | weak recovery from deletions alone |
| Scan from SNPs (reimplemented from Methods) | 41 intervals came from the original scan | | **not run** on this cohort (needs the genotype-likelihood files); tested on synthetic data only |

## (f) PCR markers (step 10, new in 0.2.0)

Run on the original deletion catalogue (genotype matrix), the published karyotypes of the 41 intervals, and the
catalogue VCF for the split-read consensus (`--consensus-vcf`); Primer3 through primer3-py 2.4.0. Two runs: one given
the 35 published deletions (`--pcr-picks`), one with BroodLink's own choice. A third added the assembly
(`--reference`; the in-silico search of 35 pairs in 964 Mb took 9 minutes). No threshold was changed to match.

| Quantity | Published | BroodLink | Status |
|---|---|---|---|
| Deletions screened inside the 41 intervals | 4,771 | 4,771, the same deletions | reproduced |
| Frequency difference, `diagnostic` and `gel_resolvable` of every screened deletion | 307 diagnostic, 3,526 gel-resolvable | equal in all 4,771 rows | reproduced (the two flags are rules read from this table: EXTRACTED_METHOD 18.2) |
| Diagnostic and gel-resolvable | 239 in 35 intervals | 239 in 35 intervals; all 239 are also step-6 tag variants | reproduced |
| Intervals without a marker | 6 | the same 6, reason "no diagnostic deletion" | reproduced |
| **Given the published deletions:** primer pairs identical to the published table | 35 | **33 of 35**; for these Tm (both primers), GC and both band sizes equal the published primer table, the assay table and the validation ledger | **differs for 2 pairs**: one primer of each is a neighbouring one (shifted by 2 and by 15 bp; products 80 / 608 instead of 82 / 610 and 119 / 1,615 instead of 134 / 1,630). The design script was not found; the Primer3 settings were recovered by reproduction and one setting or the Primer3 version is still unknown |
| Coordinates, arrangement, frequencies of the three classes and frequency difference of the 35 markers against the assay table and the validation ledger | | equal for 35 of 35 | reproduced |
| Checks: primers exact in the consensus and flanking the breakpoint; products recomputed | 35, 35 | 35, 35 | reproduced |
| In-silico PCR against the assembly: pairs with a product at the locus; off-target products; product within 5 bp of the designed long product | 31 of 35; 26 and 2 products for two pairs; 30 | the same counts for every pair, on the same markers | reproduced (for the two pairs above the product follows the other primer: 608 and 1,618 bp instead of 610 and 1,633) |
| **BroodLink's own choice:** same deletion as published | 35 | **32 of 35**; identical primer pair for 30 | **differs in 3 intervals**: the published deletion is the next candidate of equal frequency difference (1.00, 1.00 and 0.957), after one for which Primer3 also returns a pair. How the original chose among equal candidates is not recorded |
| The toolkit routine (`pick_flanking_primers`) on the published deletions | said to reproduce the table | 0 of 35 with or without primer3-py | the published primers were designed with Primer3 (EXTRACTED_METHOD 18.1) |

Not rerun: the search in the second parental haplotype of the F1 and the look-up of cohort SNPs at primer
mismatch positions (cohort-specific checks, not part of the step). The arrangement-private catalogue of 2,080
deletions (against 1,621 step-6 tag variants, section (e)) plays no part here: the primers were picked from the
screening table of 4,771 rows, which is reproduced.

## Visual check of the figures

The figures of the published study are now drawn by the tool (since 0.2.0). For the full run
each ported figure was opened next to the original render and compared panel by panel;
`DISPLAY_ITEMS.md` has the table (what is the same, what differs and why). This was a reading
of the figures and of the numbers printed in them, not a pixel comparison.

## Quantities added with the figure ports

| Quantity | Published | BroodLink 0.2.0 | Status |
|---|---|---|---|
| Bootstrap intervals of the kinship benchmark (deletions; duplications; 41 intervals) | AUC [0.99961, 0.99997], [0.99516, 0.99856], [0.97395, 0.98590]; recovery [90.6, 99.7], [63.2, 84.0], [17.8, 48.4] | the same values | reproduced |
| The same functions on the stored GRMs of the original study (five classes, including biSNPs and biSNPs outside SV regions) | summary table of the benchmark | AUC, recovery and both intervals equal to the last printed digit in all five rows | reproduced (library functions on stored matrices, not through the command line) |
| Opposite homozygotes by relationship class: pairs per class; median R0 and deletion rate relative to unrelated / unlinked pairs | 363 / 1,012 / 552 / 909 / 20,384 and 363 / 509 / 503 / 21,845 pairs; 0.16, 0.54, 0.43, 0.67; 0.42, 0.65, 0.95 | the same counts and ratios | reproduced; the classes are reimplemented from the original tables (their script was not found) with the network of the figures |
| Recurrence of the junction parent across its two links | statistic 0.320, null mean 0.094, null maximum 0.181, 190 pseudo-chains, P = 0.005 | the same values | reproduced |
| Deletions that fit a Mendelian cross along the chain of three families; sharing per link and chromosome | 160 drawn of 645 eligible; 157 of 168 squares above the null median, 93 above its 95th percentile | the same values; all 168 observed and null values equal | reproduced |
| Deletion evidence on the shared parent (tag strength >= 0.8, at least 2 tagging deletions) | 43 of 45 homozygous calls match, null 45%, P = 0.002 | the same when given the original tag catalogue and links; 38 of 40 with BroodLink's own tag variants and links | reproduced for the rule; differs in the run because the original tag catalogue could not be rebuilt (its script was not found) and one link entered by hand is not a link of the run |
| Frequency-matched biSNPs of the family effect; biSNP kinship through the command line | medians 0.62 / 0.61 / 0.59; AUC 0.99996 (1,307,168 SNPs, every third) | medians 0.61 / 0.61 / 0.61 (5,000 deletions, 200 permutations in this run); AUC 0.99996 [0.99988, 1.00000] with 653,632 SNPs (every sixth), 0.99990 with SV regions masked (492,564 SNPs); Pearson r of SV kinship against masked-biSNP kinship 0.96 / 0.83 / 0.49 as published | run through the command line with `--relatedness`, `--bisnp` (28 files, every sixth SNP, about 25 minutes), `--gt`, `--haplotypes`; agrees to three or four digits, not exactly, because half as many SNPs enter |

## What this page does not show

It shows that the refactored code returns the numbers of the analysis it was extracted from,
on the same tables. It is not an independent validation of that analysis: the cohort has no
pedigree, and the families, links and barcodes remain inferences.
