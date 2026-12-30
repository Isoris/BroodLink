# BroodLink manual

How to install BroodLink, run it, read its results and pass them to other programs.
The method is in [SPEC.md](SPEC.md); file formats and identifiers are in
[docs/INTERFACE.md](docs/INTERFACE.md).

## 1. Install

Python 3.10 or later.

```bash
git clone https://github.com/Isoris/BroodLink.git
cd BroodLink
mamba env create -f environment.yml && mamba activate broodlink    # with NGSrelate and Primer3
# or
python -m venv venv && source venv/bin/activate && pip install ".[primers]"
```

`pip install .` alone also works: the PCR-marker step then uses its built-in primer routine
and relatedness comes from a table you supply (or from a GRM).

## 2. First run, on the example data

```bash
broodlink run --beagle tests/data/snps.beagle.gz --gt tests/data/sv.vcf.gz --out broodlink_out
```

About half a minute for the steps and three minutes for the figures (`--no-figures` skips
them; `broodlink report` draws them later). Then open `broodlink_out/run_report.md`.

## 3. Your own cohort

Give whichever inputs you have:

```bash
broodlink run \
    --relatedness cohort.res \            # NGSrelate, KING or a TSV (id1, id2, theta, k0, k1, k2)
    --gt deletions.vcf.gz --gt duplications.vcf.gz \
    --bisnp snps.beagle.gz \              # optional
    --inversions intervals.bed \          # chrom, start, end, name
    --haplotypes karyotypes.tsv \         # optional: genotypes 0 / 1 / 2 you already have
    --samples samples.tsv \               # id, sex, batch, population
    --families families.tsv \             # optional: keep family labels of an earlier run
    --config my_config.yaml --out my_run
```

Points that matter:

- **Fish IDs** must be the same text in every input. A file whose names match nothing stops
  the run with the unmatched names.
- **`--samples`** defines the fish and their order. Add the columns `sex` and `population`
  if you want them in the exports. NGSrelate tables that hold row numbers (`a`, `b`) take
  their names from this file.
- **Interval names** are free: `A1`, `inv_LG08_1`, or nothing (then `chrom:start-end`). Use
  the same names in the BED and in the `--haplotypes` table.
- **Which intervals are used.** By default the comparisons (arrangements, PCR markers, breeding,
  plan, family effect, barcode) use the intervals that meet all five criteria. The others stay in
  the tables and exports, marked `used_in_tests = no` with the reason. `--use-tier all` uses every
  interval; `--use-intervals names.txt` uses the ones you name. Corrections for many tests count
  only the intervals used. When the criteria cannot be calculated for your own karyotypes (no
  SNPs), these are used and the table says so. Fewer than 30 unrelated fish: no interval can meet
  all five criteria, and the run tells you what to do.
- **Family labels.** BroodLink names families by size (`F1` = largest). To keep the labels
  of an earlier run, pass its `02_families/family_membership.tsv` with `--families`.
- **Removing samples.** QC only flags. List the samples to remove under
  `samples: {exclude_confirmed: [...]}` in the configuration, or use `--auto-exclude`.
- **Configuration.** Copy [config.yaml](config.yaml), change what you need, pass it with
  `--config`; keys you leave out keep their defaults.

What runs with which inputs:

| Inputs | Result |
|---|---|
| relatedness table + genotypes | every step; the mode the method was developed in |
| relatedness table alone | families, nomination, network; links "nominated, not audited" |
| `--bisnp` alone | NGSrelate when installed, else a GRM; links cannot reach "supported" without an SV class |
| `--gt` alone | GRM; markers split by chromosome into a nomination half and an audit half; links "single-input, provisional" |
| + `--inversions` or `--haplotypes` | karyotypes, tag variants, barcode, PCR markers |

## 4. Commands

| Command | What it does |
|---|---|
| `broodlink plan` | which fish to cross with which, as one page; from a VCF, known markers, PCR bands or karyotypes [EXPERIMENTAL] |
| `broodlink run` | every step, then tables, figures, tracks, reports, exports, `arrangements/`, `structural_variants/`, `heldout/`, `roh/`, `mitochondria/`, `breeding/` and `START_HERE.html` |
| `broodlink crossing` | the crossing tables alone, from a karyotype table and a kinship table [EXPERIMENTAL] |
| `broodlink mito` | mitochondrial types alone: which parent two linked families share, and fish with another mother than their family [EXPERIMENTAL] |
| `broodlink qc`, `relatedness`, `families`, `nominate`, `audit`, `network`, `haplotypes`, `barcode`, `family-effect`, `concordance`, `pcr-markers` | one step again; earlier steps are read from `--out`, later steps are not re-run |
| `broodlink report` | tables, figures, tracks, reports and exports again from the tables in `--out` |
| `broodlink export` | the folder `exports/` again, nothing else (pedigree files and sex columns [METHOD NOT YET CORRECT]) |
| `broodlink maturity` | the maturity label of every step, part and export file, as a table |
| `broodlink sweep`, `broodlink benchmark` | parameter sweeps and a small benchmark on the simulated data |

Give the same input options to a later command as to the run. Useful options: `--seed`,
`--permutations N` (quick tests), `--no-figures`, `--quiet`, `--no-inversion-scan`.

### 4.0 `broodlink mito`

`broodlink mito --mito calls.vcf.gz --families families.tsv --links 05_network/network_links.tsv --out DIR`, or `--mito` in a full run.

- **Input**: a VCF called on the mitochondrial sequence (`--mito-contig` when the file holds others), read counts per site
  (`individual, pos, A, C, G, T`), an aligned FASTA, or a table `individual, type`. Reads must be mapped to a mitochondrial
  sequence of the same species; an assembly without one, or with that of another species, needs its own mapping first.
- **Different types**: the shared parent is not the mother. If the link is true, it is the father. Take care when a family
  has one typed fish only (column `caution`).
- **Same type**: the mother is favoured when the type is rare among the other families. A common type says nothing.
  Sisters carry one type, so the same type is no proof of one female.
- **Few reads**: below about five reads per site, reading errors look like differences. The limit is then raised from the differences
  between full sibs (`types.tsv`), and more links stay open. Ten reads are enough.
- **One or two different sites** stay open: too few for two types, too many for one.
- Type two or more fish per family. Raise `--prior-mother` where one female is usually spawned with several males, lower it
  where one male is used with several females.
- **Example**: `tests/data/mito_counts.tsv` (synthetic; the true mothers are in `tests/data/truth/truth_mothers.tsv`). It also shows the limit of the method: families TF03 and TF04 share their
  father, but both mothers carry one fairly rare type by chance, and the mother is favoured (0.79 to 0.86). A probability of 0.86 is wrong for about one such pair in seven.

### 4.1 `broodlink plan`

- **VCF alone**: the whole run is made (families, inversion scan, markers), then the page.
- **VCF with `--markers`, or `--karyotypes` with or without a VCF**: the inversion genotypes are read, not inferred. Fish names must be
  written the same way in every file. Kinship is
  estimated from the VCF when a pair shares at least 1,000 sites (KING-robust), or read from `--kinship`.
- **`--bands`**: one row per fish, one column per marker: `short`, `long`, `both`, a size in bp, or empty. Empty or
  unreadable is missing, never "type 0".

`--markers` takes `10_pcr_markers/pcr_primers.tsv` of an earlier run. A marker is reliable only in the stock it was
designed in: check a few fish of known type before using it in another stock.

Fish at or above `--kin-max` (0.0884, second degree) are never paired. With sexes, a male serves `--male-uses`
females (default 1). `--focal` names the inversions whose heterokaryotypes you want to avoid, for example those
that span the centromere. Without `--focal` the suggested plan favours offspring with both types; whether such
fish perform better, or are less fertile, was not tested here.

## 5. Reading the results

Start with `run_report.md`: inputs detected, notes and warnings, headline numbers, and a
capability table that says for each step whether it ran in a benchmarked mode.

| Question | File |
|---|---|
| Which fish are in which family? | `02_families/family_membership.tsv` |
| How closed is each family? | `02_families/families.tsv` (`closure`, `status`) |
| Which families may share a parent, and how far was each link checked? | `05_network/network_links.tsv` (`status`) |
| Which families form a pedigree component? | `exports/components.tsv`, `exports/covariates.tsv` (`cc`) |
| Karyotype of each fish at each interval | `06_structural_haplotypes/structural_haplotype_genotypes.tsv` |
| Which intervals were used, and why were others left out? | `06_structural_haplotypes/interval_selection.tsv` |
| Karyotypes of the intervals that were left out | `06_structural_haplotypes/structural_haplotype_genotypes_all.tsv` |
| Which deletions and duplications tag an arrangement? | `06_structural_haplotypes/arrangement_tag_variants.tsv` |
| Genotype of a shared parent at each interval | `07_barcode/shared_parent_barcode.tsv` |
| Does each fish fit its family, and does a link hold, on markers that did not build them? | `heldout/fish_leave_one_out.tsv`, `heldout/leave_one_edge_out.tsv` |
| Do two linked families share their mother or their father (with `--mito`)? | `mitochondria/link_parent.tsv` |
| Is a fish in the wrong family (with `--mito`)? | `mitochondria/fish_types.tsv`, column `agrees_with_family` |
| How inbred is each fish (with `--roh`)? | `roh/froh_per_fish.tsv` |
| How different are the two arrangements of an inversion, and is that more than any window of the genome shows? | `arrangements/diversity.tsv`, `arrangements/control_windows.tsv` |
| Does an inversion follow sex, batch or another column of my sample sheet? | `arrangements/sample_columns.tsv` |
| How many structural variants does each fish carry? | `structural_variants/per_fish.tsv` |
| Do two variant callers agree (with `--compare-vcf`)? | `structural_variants/caller_agreement.tsv` |
| Which deletions have genotypes that fit no parents in several families? | `structural_variants/cross_misfit_in_several_families.tsv` |
| Pictures of the arrangements and structural variants | `figures/fig19` to `fig24` |
| Which fish to cross? | `START_HERE.html`; every pair: `breeding/crossing_pairs.tsv` |
| Primer pairs | `10_pcr_markers/pcr_primers.tsv`, `pcr_primer_order_list.tsv`; `marker_tier` = relaxed is a weaker marker |
| Primer pairs on insertions | `10_pcr_markers/pcr_insertion_primers.tsv`; read `evidence` first (5.1) |
| Markers that tell the pedigree components apart, with microsatellites | `breeding/component_markers.tsv` |
| Can those markers place a fish they were not chosen on? | `breeding/component_marker_summary.tsv` |
| Which fish to keep when not all can be kept? | `breeding/sampling_individuals_needed.tsv` |
| Which inversion to genotype first? | `breeding/marker_priority.tsv` |
| Every headline number with its definition | `statistics.tsv` |

How to read a link: "nominated" is screening only. "Supported" = not excluded by Gate 1 and
above the median sharing of the compatible pairs in at least one SV class; about half of the
compatible pairs pass by construction. A half-sib link cannot be told from other
second-degree relationships between two families.

How to read a barcode: `call` is given at posterior >= 0.90, otherwise `unresolved`. A
junction row (`J_<family>`) assumes the same parent on every supported link of that family:
[EXPERIMENTAL], breeder reuse; parentage not confirmed. The latent-parent labels of
`05_network/latent_parents.tsv` carry the same label and note.
The families of step 02 are [EXPERIMENTAL]: no independent pedigree check exists.

### 5.1 Primers on insertions

Two kinds of evidence. `genotypes`: the file has reference genotypes, the rule is that of the deletions. `detection
only {no reference genotype in the file}`: the caller lists only the fish in which it saw the insertion (Manta merged
over fish). A fish without a call may carry the insertion, so such a marker is a candidate: test it on a few fish of
known type. The caller's quality filter can remove these insertions; give the unfiltered file and let the screen decide.

## 6. Using the results in association, QTL and breeding programs

The folder `exports/` is written by every run (section 5 of
[docs/INTERFACE.md](docs/INTERFACE.md) lists every column).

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

Every file has a maturity label in `exports/EXPORT_MANIFEST.tsv` (column `maturity`) and in a comment line
of the file; `broodlink maturity` prints the label of every step and file:

- **[TESTED]**: unit tests and a known-answer or positive / negative control pass.
- **[EXPERIMENTAL]**: runs, but is not validated against an independent answer.
- **[METHOD NOT YET CORRECT]**: known or suspected wrong method.

The run prints a warning for the files labelled [METHOD NOT YET CORRECT].

Family structure and covariates:

```bash
# PLINK 2 reads the karyotypes as genotypes, with the family IDs and sex of the .fam file
plink2 --vcf my_run/exports/inversion_karyotypes.vcf --allow-extra-chr --psam my_run/exports/broodlink.fam --make-bed --out karyotypes

# GCTA reads the GRM of a marker class (files grm_DEL.grm.gz and grm_DEL.grm.id)
gcta64 --grm-gz my_run/exports/grm_DEL --reml --pheno pheno.txt --out trait
```

The PLINK 2 command was run on the simulated cohort during the review (80 samples loaded); the GCTA
command was not run. Neither is part of the test suite, which checks the files by reading them back. Family, parent
and sex columns for PLINK are in `broodlink.fam` (the six columns of a PLINK `.fam` file, one
row per fish).

- `covariates.tsv`: one row per fish (family, pedigree component, population, sex, batch,
  depth, call rates). Columns `sex`, `parent_slot_1`, `parent_slot_2`: [METHOD NOT YET CORRECT]. Use `family` or `cc` as a random or fixed effect; `in_unrelated_subset`
  marks a set without first-degree pairs.
- `kinship_theta_matrix.tsv`: the kinship of the relatedness step, in the order of
  `covariates.tsv`. Multiply by 2 for a relationship matrix on the GRM scale.
- `features_long.tsv` + `feature_annotation.tsv`: every karyotype and every tag-variant
  genotype per fish, with a state. Filter on `state == "CALLED"`; a missing value is empty,
  never 0.
- `frequencies_by_group.tsv`, `fixed_differences.tsv`: frequency and fixed state of every
  karyotype and tag variant per family, pedigree component and population. "Fixed" refers to
  the sampled fish of a group.

Pedigree in `broodlink.fam` ([METHOD NOT YET CORRECT]): the file starts with one comment line (`#`) that carries
the caution. PLINK 2 reads the file with that line; for a program that does not skip comment lines (PLINK 1.9)
set `exports: {fam_comment_line: false}` or remove the line with `grep -v '^#'`. Both parent
columns are `0` for every fish by default, so that PLINK treats every fish as a founder; the placeholder
parents are in `pedigree_parents.tsv` and in the `parent_slot` columns of `covariates.tsv`. With
`exports: {fam_parents: ids}` the placeholder IDs are written into the `.fam` file: PLINK then counts only
the fish in no family as founders, and frequency or Hardy-Weinberg commands need `--nonfounders`. A parent
shared by two families is not visible to PLINK in either case, because PLINK looks for a parent inside the
family ID (it would need one FID per pedigree component, which BroodLink does not write). The
parents are placeholders for unsampled individuals and the two parent columns are slots, not sexes. Supported links at a junction family are left out by
default (`pedigree_links.tsv` says why); set `exports: {junction_model: same}` to write one
parent shared by the junction family and all its partners.

To print STD / INV instead of class 0 / class 2 (when your `--haplotypes` table is coded
that way): `exports: {class_0_label: STD, class_2_label: INV}`.

## 7. Messages you may meet

| Message | Meaning |
|---|---|
| `sample names of ... cannot be matched` | the fish IDs of that input match no other input; check prefixes and case |
| `--bisnp is assumed to be the source of the supplied relatedness and is kept out of the audit` | the audit uses only markers independent of the nomination |
| `relatedness comes from a GRM of hard-called genotypes` | no NGSrelate binary was found; families rest on kinship alone |
| `scan not run` / `candidate, detected automatically, not validated` | intervals found by the scan are leads, not validated intervals |
| `WARNING: too few random draws` | with this number of permutations or controls no single test can pass, however strong its effect; "nothing significant" then does not show that there is no effect. Use the number of draws in the message (`nomination` with 20,000 draws: above 1,000 tests) |
| `WARNING: the groups allow only N different arrangements` | the same, but more draws do not help: larger groups or fewer tests do |
| `no sequence to design primers on` | the SV VCF has no `CONSENSUS` field and no `--reference` was given |
| `the structural-haplotype genotypes carry no interval coordinates` | give the intervals with `--inversions` |

## 8. Tests

```bash
pip install pytest && pytest                 # default suite, 207 tests
pytest -m slow                               # 21 tests that need the full example run with every figure (about ten minutes)
pytest -m "slow or not slow"                 # everything
pytest tests/test_units.py                   # under a minute
pytest tests/test_exports.py                 # exports and named intervals, about two minutes
```

## 9. Citation

Andres Q. (2026) BroodLink, version 0.2.0. Zenodo. https://doi.org/10.5281/zenodo.24249045.
The exports and the changes of this branch are not part of version 0.2.0.
