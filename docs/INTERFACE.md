# BroodLink interface

What BroodLink reads, what it writes, and which identifiers and coordinates the files carry.
Written for programs that read BroodLink outputs or feed it (the integration layer of the
hatchery tool suite, association and QTL programs, unified-ancestry). It describes branch
`review-2026-12-08` (version 0.3.0.dev0); sections marked **new** are not in the published
version 0.2.0.

## 1. Identifiers

| Entity | Identifier | Where it comes from | Stable across runs? |
|---|---|---|---|
| Fish | fish ID = the sample name of the inputs, used as given (in the catfish cohort: the SRA sample name, in full) | header of the VCF / Beagle / matrix, `id1`, `id2` of the relatedness table, first column of `--samples` | yes: never renamed, never shortened |
| Family ([EXPERIMENTAL]: no independent pedigree check) | `F<number>` (`F1` = the largest family) | step 02; or the labels of `--families` | only with `--families`. Reconstructed names depend on family sizes; pass the label file of the earlier run with `--families` to keep them |
| Unit | family ID, or `S_<fish ID>` for a fish in no family | step 02 | as the family |
| Link | `<family>x<family>` (for example `F1xF3`), families in the order of the nomination table | steps 03 to 05 | as the families |
| Shared parent of a link (barcode) | column `parent` = the link name; a junction parent is `J_<family>` | step 07 | as the families |
| Latent parent (bookkeeping label), [EXPERIMENTAL]: breeder reuse; parentage not confirmed | `H<number>` per minimum family size | step 05, `latent_parents.tsv` | no: numbered per run and per tier; a label of a maximal set of mutually linked families, not a reconstructed parent |
| Network component | integer in `05_network/network_families.tsv`, `N<number>` in the exports | step 05: every nominated link that was not rejected, any family size; largest number of fish first | no: changes with the links kept |
| Pedigree component (CC) **new** | `CC<number>` | `exports/components.tsv`: families joined by nominated links that were not rejected, between families of at least `exports.cc_min_family_size` fish (default 3 = `network.figure_min_family_size`). `CC1` holds the most families; ties by the sorted family names compared as text (`F10` before `F2`) | yes for fixed families and links. On the stored tables of the catfish cohort this rule gives six components of 7, 4, 4, 3, 2 and 2 families with 39, 18, 23, 10, 11 and 9 fish, the sizes of CC1 to CC6 in manuscript 2 |
| Parent in the pedigree file **new**, [METHOD NOT YET CORRECT] | `<family>_P1`, `<family>_P2` (parent of one family), `SP_<family>x<family>` (shared parent of one supported link), `J_<family>` (only with `exports.junction_model: same`) | `exports/pedigree_parents.tsv` | as the families |
| Structural-haplotype interval (candidate polymorphic inversion) | the name in column 4 of the `--inversions` BED, or the row / column name of `--haplotypes`; any text (for example `A15`). Without a name: `chrom:start-end`. Intervals found by the scan: `scan_<chrom>:<start>-<end>` | input | yes: never renamed |
| Structural variant | the `ID` of the VCF record (for example `DEL00085114`), or `<chrom>_<pos>_<class>` when the ID is `.` | SV input | as the input. In the exports an ID used by two records becomes `<ID>@<chrom>:<pos>` |
| PCR marker | `M<two digits>`, numbered along the genome | step 10 | no: numbered per run |

Arrangement classes. A karyotype is 0, 1 or 2: the two homokaryotype classes are 0 and 2 and
the heterokaryotype is 1. The labels carry no orientation and no ancestral state.

- Genotypes supplied with `--haplotypes` are used as coded in the file. If the file codes
  STD/STD, STD/INV, INV/INV as 0, 1, 2 (as the karyotype table of manuscript 2 does, where INV
  is the class with the lower PCA variance), class 0 is STD and class 2 is INV in every
  BroodLink table.
- Genotypes called by BroodLink (local PCA) put the more frequent homokaryotype in class 0.
  This is not the STD / INV rule of the manuscript; map the classes before comparing.
- A barcode call `0/0`, `0/1`, `1/1` is a genotype of the parent in copies of the class-2
  arrangement (`1/1` = two class-2 arrangements).
- `tagged_arrangement` is `class 0` or `class 2`; the exports print the names set in
  `exports.class_0_label` and `exports.class_2_label` (for example `STD`, `INV`).

## 2. Coordinates

| File or column | Base | Interval |
|---|---|---|
| `--inversions` BED, `--mask`, `--mask-exclude`, `--genes` BED | 0-based start | end exclusive |
| `--genes` GFF3 | read as 1-based closed, stored 0-based start, end exclusive | |
| VCF inputs | `POS` 1-based | `END` inclusive |
| Genotype matrix TSV (`CHROM`, `POS`, `END`) | as VCF | |
| Beagle marker `chrom_pos` | 1-based position | |
| `06_structural_haplotypes/structural_haplotypes.tsv` (`start`, `end`), `pcr_markers_per_interval.tsv` (`interval_start`, `interval_end`), `barcode_interval_genes.tsv` | as the BED: 0-based start | end exclusive |
| Variant tables (`arrangement_tag_variants.tsv`, `obligate_tag_variants.tsv`, `pcr_candidate_deletions.tsv`, `pcr_primers.tsv`, `deletion_path_markers.tsv`): `start`, `end`, `pos` | as the VCF: 1-based | end inclusive; `length_bp` = `end - start` |
| `tracks/*.gff3` | 1-based | closed |
| `tracks/*.bed` | 0-based | half-open |
| `exports/feature_annotation.tsv` **new** | 0-based start (variants: `POS - 1`) | end exclusive |
| `exports/*.vcf` **new** | `POS` 1-based. Karyotype records: `POS` = the base before the interval (= the BED start; the padding base of a symbolic allele). Tag variants: `POS` of the record of the SV input. `REF` is `N` (no reference sequence is read) | `END` inclusive |

Two rules of the code that a reader of the tables should know:

1. A marker is counted inside an interval when `start <= POS <= end`, with `POS` 1-based and
   `start` taken from the BED as it is. The base just before a BED interval (1-based position
   equal to the 0-based start) is therefore counted as inside. The rule is the one of the
   scripts the code was extracted from and is kept so that the published counts are returned.
2. An arrangement-tag variant (step 06) needs its `POS` inside the interval; its `END` may lie
   outside. A deletion of the PCR screen (step 10) needs both `POS` and `END` inside.

## 3. Inputs

At least one of `--relatedness`, `--bisnp` / `--beagle`, `--gt`, `--snp_indel`, `--vcf`.

| Option | Format | Columns read |
|---|---|---|
| `--relatedness` | NGSrelate `.res` (or a folder of them); KING `.kin` / `.kin0`; TSV | `.res`: `ida`, `idb` (or `a`, `b` as row numbers of `--samples`), `theta`, `J9`, `J8`, `J7` (= k0, k1, k2), `R0`. TSV: `id1`, `id2`, `theta` or `kinship`, optional `k0`, `k1`, `k2`, `R0` |
| `--bisnp` / `--beagle` | ANGSD Beagle genotype likelihoods (`marker`, `allele1`, `allele2`, three columns per fish), or VCF with GL / PL | marker = `chrom_pos`. Columns named `Ind0..IndN` take the fish IDs of `--samples` in row order |
| `--gt` (repeatable) | VCF with GT (class from `SVTYPE`; `CONSENSUS`, `CONSBP` kept for primer design) or a matrix TSV: `CHROM`, `POS`, optional `END`, `ID`, `SVTYPE`, then one column per fish (`0/0`, `0/1`, `1/1` or 0, 1, 2) | |
| `--snp_indel`, `--vcf` | VCF / gVCF with GT | multi-allelic and reference-only records are skipped |
| `--haplotypes` | TSV, wide (fish x intervals or intervals x fish, first column = the names) or long (three columns: `interval`, `sample`, genotype) | genotypes 0, 1, 2; anything else is missing |
| `--inversions` | BED: chrom, start, end, name, optional tier | the name is the interval ID |
| `--samples` | TSV with a header starting with `id` (or `sample`, `fish_id`, `individual`); optional columns `sex`, `batch`, `group`, `population`, and the record columns `tag`, `sire`, `dam`, `father`, `mother` (carried into `exports/covariates.tsv` as `record_<column>`, [EXPERIMENTAL], used by no step) | defines the fish and their order; fish absent from it are ignored |
| `--families` | TSV: `individual` (or `sample`, `fish_id`, `id`) and `family` (or `unit`) | labels are kept; `unassigned`, empty and `S_...` mean no family |
| `--depth` | TSV (fish ID, depth columns) or a folder of mosdepth summaries | QC only |
| `--genome` | FASTA index (`.fai`) | chromosome lengths |
| `--mask`, `--mask-exclude` | BED or soft-masked FASTA | |
| `--roh` | TSV with a header (`fish` or `individual` / `sample` / `id`, `chrom`, `start`, `end`), or BED with the fish ID in column 4 | 0-based half-open; `--roh-one-based` for 1-based inclusive files. Needs `--genome` |
| `--genes` | GFF3 or BED | gene table of the barcode intervals |
| `--compare-vcf` | VCF(s) of a second structural-variant caller, same fish | agreement tables only |
| `--reference`, `--consensus-vcf`, `--pcr-picks`, `--primer-engine` | FASTA; SV VCF; TSV (`interval`, `variant_id`) | PCR-marker step only |

Inputs of `broodlink plan` only:

| Option | Format |
|---|---|
| `--bands` | TSV, first column the fish, one column per marker: `short`, `long`, `both`, a size in bp, or empty (missing) |
| `--markers` | `pcr_primers.tsv` of a run, or a TSV with `marker`, `interval`, `short_band_on` (0 or 2: the type that gives the short band) |
| `--karyotypes` | TSV, fish x inversion, 0 / 1 / 2 copies; anything else is missing |
| `--kinship` | TSV `id1`, `id2`, `theta`, or a square matrix |
| `--site-dosage` | TSV, site x fish, dosage 0 to 2 |

## 4. Outputs

Every table is a TSV that starts with `#` header lines (version, configuration hash, seed,
analysis set, marker classes, relatedness source, callable span). Read them with
`comment="#"`. Each numbered folder has a `README.txt` (files and columns) and a
`summary.json` (headline numbers, file list, status of the step).

| Folder | Main tables | Key columns |
|---|---|---|
| `00_qc/` | `analysis_set.tsv`, `qc_per_sample.tsv`, `qc_exclusion_table.tsv`, `qc_variant_screen.tsv` (with `--snp_indel`: `flag`, `type_in_excess`, `false_share_least`; small-variant calls only) | `individual` / `sample` = fish ID |
| `01_relatedness/` | `relatedness_pairs.tsv`, `unrelated_subset.tsv` | `id1`, `id2` (fish IDs, `id1 < id2` as text), `theta`, `k0`, `k1`, `k2`, `class` |
| `02_families/` | `family_membership.tsv`, `families.tsv` | `individual`, `unit`, `family`, `membership`, `family_size`; `family`, `n`, `closure`, `status` |
| `03_nomination/` | `unit_pair_nomination.tsv` | `unit_a`, `unit_b`, `fraction`, `p_perm`, `q_value`, `nominated` |
| `04_audit/` | `audit_edges.tsv`, `audit_gate2_summary.tsv` | `LLR_one`, `LLR_both`, `gate1`, `share_<class>`, `link_class` |
| `05_network/` | `network_links.tsv`, `network_families.tsv`, `latent_parents.tsv` ([EXPERIMENTAL]), `slot_limit_violations.tsv` | `unit_a`, `unit_b`, `status` (supported, Gate-1 only, provisional, rejected, nominated not audited), `component` |
| `arrangements/` ([EXPERIMENTAL]) | `diversity.tsv`, `control_windows.tsv`, `frequency_classes.tsv`, `profile.tsv`, `edge_interior.tsv` (need SNPs); `subcluster_merge_sweep.tsv`, `subcluster_combinations.tsv`, `subcluster_combination_per_fish.tsv` (need called karyotypes); `sample_columns.tsv` (needs `--samples`); `layers.tsv` names what did not run. An interval without karyotypes keeps a NOT_ASSESSED row in `diversity.tsv` |
| `structural_variants/` ([EXPERIMENTAL]) | `catalogue.tsv`, `size_classes.tsv`, `per_fish.tsv`, `linkage_decay.tsv`, `shared_deletions_per_link.tsv`, `shared_deletions_per_link_and_chromosome.tsv`; `linkage_blocks_by_threshold.tsv`, `linkage_blocks.tsv`; `cross_misfit_per_family.tsv`, `cross_misfit_in_several_families.tsv`, `cross_misfit_distribution.tsv`, `sibling_concordance.tsv`, `sharing_settings.tsv`, `missing_cutoffs.tsv`; `caller_agreement.tsv`, `caller_agreement_per_fish.tsv` (need `--compare-vcf`); `layers.tsv` |
| `heldout/` ([EXPERIMENTAL]) | `family_split_compatibility.tsv`, `fish_leave_one_out.tsv`, `compatibility_summary.tsv`, `compatibility_controls.tsv`; `two_edge_paths.tsv`, `topology_scores_per_fish.tsv`, `topology_contrasts.tsv`, `topology_pseudo_chains.tsv`; `leave_one_edge_out.tsv`, `leave_one_edge_out_wrong_edges.tsv`; `leave_one_family_out.tsv`, `leave_one_family_out_null.tsv`; `marker_classes.tsv`, `layers.tsv` | `family`, `individual`, `mean_LLR_<class>`, `LLR_<class>` (natural log per marker, > 0 = one parental pair); `end_a`, `center`, `end_b`; `contrast`, `ci_low`, `ci_high`, `P_null_ge`, `P_null_le`, `P_smallest_attainable`, `slot_call`; `family_a`, `family_b`, `gain`; `state` |
| `roh/` ([EXPERIMENTAL]; needs `--roh`, else `layers.tsv` says NOT_RUN) | `froh_per_fish.tsv`, `froh_per_fish_chromosome.tsv`, `froh_per_chromosome.tsv`, `froh_summary.tsv`; `roh_intervals.tsv`, `roh_interval_control_windows.tsv`, `roh_fish_interval.tsv`; `froh_inside_outside_intervals.tsv`, `froh_inside_outside_test.tsv`; `layers.tsv` | `individual`, `F_ROH_span`, `F_ROH_callable`, `F_ROH_span_<class>`; `interval`, `start`, `end` (0-based half-open), `mean_<genotype>`, `same_chromosome_*`, `same_position_*`; `state`. `breeding/crossing_pairs.tsv` and `crossing_plan_pairs.tsv` get `F_ROH_1`, `F_ROH_2` |
| `06_structural_haplotypes/` | `structural_haplotypes.tsv`, `structural_haplotype_genotypes.tsv` (fish x intervals used in the comparisons, -1 = missing; can be passed back as `--haplotypes`), `structural_haplotype_genotypes_all.tsv` (the same for every interval), `interval_selection.tsv` (every interval: criteria failed or not evaluated, `used_in_tests`, reason), `structural_haplotype_calls_long.tsv`, `arrangement_tag_variants.tsv` | `interval`, `chrom`, `start`, `end`, `tier`; `variant_id`, `svtype`, `carrier_frequency_class_0`, `carrier_frequency_class_2`, `difference` (tag strength), `tagged_arrangement`, `fully_private` |
| `07_barcode/` | `shared_parent_barcode.tsv`, `obligate_tag_variants.tsv`, `barcode_tag_evidence.tsv`, `barcode_interval_genes.tsv` | `parent`, `kind` (link / junction; junction rows are [EXPERIMENTAL]: breeder reuse; parentage not confirmed), `families`, `interval`, `p_00`, `p_01`, `p_11`, `call`, `posterior` |
| `08_family_effect/`, `09_cross_marker_concordance/` | `family_effect_summary.tsv`, `cross_marker_concordance.tsv`, `kinship_grm.npz` + `kinship_grm_individuals.tsv` | |
| `10_pcr_markers/` | `pcr_candidate_deletions.tsv`, `pcr_primers.tsv`, `pcr_markers_per_interval.tsv`, `pcr_primer_order_list.tsv` | `marker`, `interval`, `variant_id`, primers, product sizes |
| `10_pcr_markers/` insertions | `pcr_candidate_insertions.tsv`, `pcr_insertion_primers.tsv` | `marker` (I01, ...), `evidence`, `assay` (flanking, presence), `detected_share_*`, product sizes with and without the insertion |
| `mitochondria/` ([EXPERIMENTAL]; needs `--mito`, else `layers.tsv` says NOT_RUN) | `fish_types.tsv`, `family_types.tsv`, `link_parent.tsv`, `types.tsv`, `background.tsv`, `variable_sites.tsv`, `layers.tsv` | `individual`, `family`, `type`, `agrees_with_family`; `family_a`, `family_b`, `sites_compared`, `sites_different`, `P_mother_low`, `P_mother_high`, `reading`, `state`, `caution` |
| `breeding/` ([EXPERIMENTAL]) | `crossing_pairs.tsv`, `crossing_group_matrix.tsv`, `crossing_group_null.tsv`, `crossing_rule_cost.tsv`, `crossing_plans.tsv`, `crossing_plan_pairs.tsv`; `component_markers.tsv`, `component_assignment.tsv`, `component_marker_summary.tsv`; `component_diversity.tsv`; `sampling_schemes.tsv`, `sampling_individuals_needed.tsv`; `marker_priority.tsv`; `layers.tsv` | fish IDs, `interval`, component `CC<number>`; `layers.tsv` names every layer that did not run and the missing input |
| run folder | `START_HERE.html` and its TSV files | one self-contained page |
| `tables/` | `T01` to `T18` and one XLSX | the same tables, numbered |
| `tracks/` | GFF3 and BED of the intervals and the tag variants | |

## 5. EXPORTS (**new**): folder `exports/`

Written by `broodlink run` and `broodlink report`; `broodlink export` rewrites this folder
alone from the tables in `--out` (give the same inputs as for the run). Settings: section
`exports` of the configuration.

> **[METHOD NOT YET CORRECT]: pedigree inference and sex attribution.** The files `exports/broodlink.fam`,
> `pedigree_parents.tsv` and `pedigree_links.tsv`, the columns `parent_slot_1` and `parent_slot_2` of
> `covariates.tsv` and `components.tsv`, and the sex columns (`broodlink.fam` column 5, `covariates.tsv`
> column `sex`) come from a method that is known or suspected to be wrong (author, 8 December 2026).
> Parent assignment: the parent IDs are placeholders built from the families and the supported links, not a
> reconstructed pedigree. Founders: a fish in no family is written without parents and is read as a founder
> by PREVIEW_2026-12-08.md, which it is not. Junction handling: links at a family on two or more supported links are left
> out, or merged by an untested assumption. Sex attribution: the sex of a fish is copied from `--samples`
> and not checked; the sex of a parent is not inferred, so the father and mother columns are arbitrary
> slots. Do not use these files or columns as a pedigree or as sex in an analysis. Reasons and what a
> correct method would need: [docs/REVIEW_2026-12-08.md](REVIEW_2026-12-08.md), section 9.
>
> Status (author, 8 December 2026): these pedigree and sex outputs are **not used in the manuscript**. The intended
> method is **genetic only** and is future work; no new inference method is part of this version. Tables of tags
> or records are accepted as optional input: the columns `sex`, `population`, `tag`, `sire`, `dam`, `father`,
> `mother` of `--samples` are carried into `covariates.tsv` (`record_<column>`, [EXPERIMENTAL]) and used by no step.

Maturity labels (column `maturity` and `maturity_note` of `EXPORT_MANIFEST.tsv`; a `# maturity: ...` comment line
after the header lines of every TSV; `##broodlink_maturity=` in the VCF files; field `maturity` of every
`summary.json`; `maturity.tsv` in the output folder; `broodlink maturity` on the command line):

- **[TESTED]**: unit tests and a known-answer or positive / negative control pass.
- **[EXPERIMENTAL]**: runs, but is not validated against an independent answer.
- **[METHOD NOT YET CORRECT]**: known or suspected wrong method.

| File | Maturity |
|---|---|
| `broodlink.fam`, `pedigree_parents.tsv`, `pedigree_links.tsv` | [METHOD NOT YET CORRECT] |
| `covariates.tsv` | [METHOD NOT YET CORRECT] for the columns `sex`, `parent_slot_1`, `parent_slot_2`; [EXPERIMENTAL] for `cc`; the other columns [TESTED] |
| `components.tsv` | [METHOD NOT YET CORRECT] for `parent_slot_1`, `parent_slot_2`; [EXPERIMENTAL] for `cc`, `cc_n_families`, `cc_n_fish` |
| `inversion_karyotypes.vcf`, `arrangement_tag_variants.vcf`, `grm_<class>.grm.gz` / `.grm.id` | [EXPERIMENTAL] |
| `kinship_theta_matrix.tsv`, `features_long.tsv`, `feature_annotation.tsv`, `frequencies_by_group.tsv`, `fixed_differences.tsv` | [TESTED] |

| File | Format | Content |
|---|---|---|
| `broodlink.fam` | PLINK `.fam`, space-separated, one comment line (`#`, the caution; `exports.fam_comment_line: false` leaves it out) then no header | `FID` = unit (family ID, or `S_<fish ID>`), `IID` = fish ID, two parent columns, sex (1 male, 2 female, 0 unknown, from column `sex` of `--samples`), phenotype `-9`. One row per fish of the analysis set, in the order of `family_membership.tsv`. Parent columns: `0` for every fish by default (`exports.fam_parents: none`); the placeholder parent IDs with `exports.fam_parents: ids` |
| `pedigree_parents.tsv` | TSV | every parent ID of the `.fam` file: `kind`, `slot`, `families`, `n_offspring_fish`, `sampled` (always False), `sex` (unknown) |
| `pedigree_links.tsv` | TSV | every supported link: `as_shared_parent` (written as one shared parent in `pedigree_parents.tsv` and the `parent_slot` columns), `parent_id`, `reason` when it is left out |
| `components.tsv` | TSV | per family: `n_fish`, `cc`, `cc_n_families`, `cc_n_fish`, `network_component`, the two parent IDs |
| `covariates.tsv` | TSV | per fish: `fish_id`, `FID`, `family`, `family_size`, `membership`, `cc`, `network_component`, `parent_slot_1`, `parent_slot_2`, `population`, `sex`, `batch`, `record_<column>` (when the sample table holds `tag`, `sire`, `dam`, `father`, `mother`), `depth_mask`, `depth_assembly`, `call_rate_<class>`, `qc_flags`, `in_unrelated_subset` |
| `kinship_theta_matrix.tsv` | TSV, square, first column `fish_id` | theta of step 01, order of `covariates.tsv`; diagonal 0.5; empty = pair absent. A relationship matrix on the GRM scale is 2 x theta |
| `grm_<class>.grm.gz`, `grm_<class>.grm.id` | GCTA text GRM | VanRaden GRM of each marker class of step 09 (`SNP`, `SNP_masked`, `DEL`, `DUP`, `HAPLOTYPE`): row index, column index, number of markers (`NA` with a note in the run report when the count is not known, never 0), value; `.grm.id` = `FID`, `IID` |
| `inversion_karyotypes.vcf` | VCF 4.2 | one record per interval with coordinates: `POS` = the base before the interval (BED start), `END`, `ID` = interval name, `REF` = `N`, `ALT` = `<CLASS2>`, `GT` = copies of the class-2 arrangement, `PP` = posterior of the assigned class (local-PCA calls only), `INFO` `FEATURE=STRUCTURAL_HAPLOTYPE` (not `SVTYPE`: the record is not a structural-variant call), `NS`, `AF`, `TIER`, `SOURCE`; `##contig` lines for the sequences of the records, with lengths when `--genome` is given |
| `arrangement_tag_variants.vcf` | VCF 4.2 | the tag variants of step 06 with the `GT` of the SV input: `ID` = variant ID, `ALT` = `<DEL>` / `<DUP>`, `INFO` `INTERVAL`, `TAGGED`, `TAGSTRENGTH` |
| `features_long.tsv` | TSV | `fish_id`, `feature_id`, `feature_level` (`inversion`, `variant`), `value` (0, 1, 2; empty when missing), `value_type` (`copies_of_class_2_arrangement`, `alt_allele_copies`), `quality`, `state`, `reason`, `estimator` |
| `feature_annotation.tsv` | TSV | `feature_id`, `feature_level`, `chrom`, `start`, `end` (0-based, half-open), `length_bp`, `inversion` (the interval that holds the feature), `svtype`, `source`, `tier`, `tagged_arrangement`, `tag_strength`, `fully_private`, `allele_counted` |
| `frequencies_by_group.tsv` | TSV | per feature and group: `group_level` (`cohort`, `population`, `cc`, `family`), `group`, `n_fish`, `n_called`, `n_0`, `n_1`, `n_2`, `frequency` (of the counted allele; empty on `NOT_TESTABLE` rows), `state` (`fixed_0`, `fixed_2`, `segregating`, `NOT_TESTABLE`) |
| `fixed_differences.tsv` | TSV | features fixed for class 0 in one group and class 2 in another group of the same level |
| `EXPORT_MANIFEST.tsv`, `README.txt` | | file list: `file`, `maturity`, `maturity_note`, `rows`, `description` |

Rules of the exports:

- **Missing is never 0.** `state` is `CALLED`, `LOW_SIGNAL` (the karyotype cluster assignment
  was ambiguous) or `NOT_TESTABLE` (no genotype for this fish); `reason` says why.
  `NOT_TESTABLE` in `frequencies_by_group.tsv` means fewer than
  `exports.min_called_per_group` (3) fish of the group have a genotype.
- **A value is a dosage of an allele, not a copy number.** `estimator` names its source:
  local-PCA clusters, the supplied genotype table, or the genotype call of the SV input.
- **[METHOD NOT YET CORRECT] Parents are unsampled placeholders.** Every family gets two parent IDs; full sibs share
  both. A supported link between two families that lie on no other supported link is written
  as one shared parent in the same slot of both families. Where a family lies on two or more
  supported links (a junction), BroodLink does not resolve whether one parent or both are
  involved: by default those links are not written as a shared parent and are listed in
  `pedigree_links.tsv`; `exports.junction_model: same` writes one parent shared by the
  junction family and all its partners (the assumption of the barcode step; candidate, not
  tested). The sex of a parent is unknown: the father and mother columns are two slots.
- **PLINK and the parent columns.** PLINK treats a fish whose parents are named but are not rows of the
  file as a non-founder, and its frequency and Hardy-Weinberg commands use founders only. With the
  placeholder parents written (`exports.fam_parents: ids`) PLINK 2 therefore counts only the fish in no
  family as founders (8 of 80 in the simulated cohort) unless `--nonfounders` is given. This is why the
  default writes `0` in both parent columns. A parent shared by two families is not visible to PLINK in
  either mode: PLINK looks for a parent inside the family ID, so two half-sib families would need one
  common `FID` (for example the pedigree component). BroodLink does not write such a file.
- **Population.** BroodLink reads the first of the columns `population`, `pop`, `group` of
  `--samples`; without one, `population` is `not_supplied` and no population level is written.
- **"Fixed" describes the sampled fish of a group.** A difference between families or
  components may reflect the parents represented in them.
- **Not in the exports:** genome-wide SNP or SV genotypes (they are the inputs, already in
  VCF / Beagle), PLINK binary files (PLINK 2 reads the two VCF files with `--vcf`), sub-cluster
  alleles of an arrangement, copy number.

## 6. Joining with other tools

- Join on the fish ID as text. BroodLink never adds a prefix or changes the case.
- Read `maturity` in `exports/EXPORT_MANIFEST.tsv` before using a file, and carry the label into any table built
  from it. Do not build on the parent columns or the sex columns while they are [METHOD NOT YET CORRECT].
- Pedigree components: join on the `cc` labels of `exports/components.tsv` (or `covariates.tsv`) only. Two
  earlier tables of the catfish project, `latent_parents_v01` and `component_motifs_v01`, number two pairs
  of components the other way round (CC2 / CC3 and CC5 / CC6 are swapped there); a component number taken
  from them must be mapped through the family lists, not used as it is.
- Join families and components through `exports/covariates.tsv` (`fish_id` -> `family`,
  `cc`), not through the number in `05_network/network_families.tsv`.
- Interval names are free text: give BroodLink the names the other tools use (for example
  `A1` to `A41` in column 4 of the BED and in the `--haplotypes` table). Since this branch a
  named interval keeps its coordinates in every step (in 0.2.0 the PCR-marker step and the
  gene table read the coordinates from a name of the form `chrom:start-end` only).
- `structural_haplotype_genotypes.tsv` of one run can be passed to another run as
  `--haplotypes`, and `family_membership.tsv` as `--families`.
- A command-line wrapper needs no state besides the output folder: every step reads the
  tables of the earlier steps, and `summary.json` of each folder lists its files.
