"""Maturity label of every step and of every export file.

Three labels:

  [TESTED]                  unit tests and a known-answer or positive / negative control pass
  [EXPERIMENTAL]            runs, but is not validated against an independent answer
  [METHOD NOT YET CORRECT]  the method is known or suspected to be wrong; do not use the
                            result as it is

The labels are written into `summary.json` of every step (field `maturity`), into
`maturity.tsv` of a run, into `exports/EXPORT_MANIFEST.tsv` (column `maturity`), into the
header of the export files, and printed by `broodlink maturity`. A step or a file labelled
[METHOD NOT YET CORRECT] prints a warning at run time.

A label describes the state of the method and of its tests, not the quality of one run.
"""
from __future__ import annotations

import pandas as pd

TESTED = "[TESTED]"
EXPERIMENTAL = "[EXPERIMENTAL]"
NOT_CORRECT = "[METHOD NOT YET CORRECT]"
LABELS = (TESTED, EXPERIMENTAL, NOT_CORRECT)

USE_NOTE = ("not used in the manuscript; the intended method is genetic only (future work); tables of tags or records "
            "(columns of --samples) are accepted as optional input and carried, not used for inference")
PEDIGREE_NOTE = ("parent assignment, founders and junction handling: the parent IDs are placeholders derived from the families and the supported links, "
                 "not a reconstructed pedigree; a fish in no family is written without parents and is read as a founder by PLINK; "
                 "links at a junction family are left out or merged by an untested assumption. " + USE_NOTE)
SEX_NOTE = ("sex attribution: the sex of a fish is copied from the column sex of --samples and is not checked against any genetic evidence; "
            "the sex of a parent is not inferred, so the father and mother columns are arbitrary slots. " + USE_NOTE)

JUNCTION_NOTE = ("breeder reuse; parentage not confirmed. Junction rows of the barcode (kind = junction, parent J_<family>): one parent is assumed "
                 "on every supported link of a junction family")
LATENT_NOTE = ("breeder reuse; parentage not confirmed. Latent-parent labels (H<number>): maximal sets of mutually linked families taken as one parent each; "
               "bookkeeping labels from the link graph")

# step -> (label, note). Steps are the subcommands of the command line.
STEPS = {
    "qc": (TESTED, "flags fire on the planted samples of the simulated cohort (duplicate, low coverage); the rules are reimplemented from the written Methods"),
    "relatedness": (TESTED, "a supplied table is used as it is; the GRM separates simulated sibs; the call of NGSrelate is tested with a stand-in binary, not the estimator"),
    "families": (EXPERIMENTAL, "15 of 15 simulated families and the 51 published families of the original cohort are returned, but no independent pedigree check exists (no known parents, no pedigree records)"),
    "nomination": (TESTED, "the 7 simulated links are nominated and no other; screening only"),
    "audit": (TESTED, "simulated links kept, none false; the support bar of Gate 2 is relative"),
    "network": (TESTED, "components and the slot limit on known graphs; the latent-parent labels are [EXPERIMENTAL] (part network.latent_parents)"),
    "haplotypes": (TESTED, "karyotypes of supplied intervals agree with the simulated truth; the scan is [EXPERIMENTAL] (part haplotypes.scan)"),
    "barcode": (TESTED, "shared-parent genotypes of single links agree with the simulated parents; junction rows are [EXPERIMENTAL] (part barcode.junction)"),
    "family_effect": (TESTED, "above the permutation null on the simulated cohort; published values of the original cohort returned"),
    "concordance": (TESTED, "AUC and recovery on the simulated cohort; published values of the original cohort returned"),
    "pcr": (TESTED, "screening and design rules against known answers; primers are in-silico designs, none was tested in a laboratory"),
    "exports": (NOT_CORRECT, "the pedigree files and the sex columns are [METHOD NOT YET CORRECT]; the other files carry their own label (exports/EXPORT_MANIFEST.tsv)"),
}

# parts of a step that carry another label than the step
PARTS = {
    "qc.variant_screen": (EXPERIMENTAL, "planted false calls of one type are found and clean fish are not flagged; false calls with the types of true variants or of many types are not seen; a fish of another population can be flagged without false calls; no resequenced fish"),
    "haplotypes.scan": (EXPERIMENTAL, "intervals found by the scan are candidates, detected automatically, not validated"),
    "haplotypes.tag_variants": (EXPERIMENTAL, "the rule is unchanged since version 0.1.0 and the published counts come from it; no test against an independent answer"),
    "barcode.junction": (EXPERIMENTAL, JUNCTION_NOTE),
    "network.latent_parents": (EXPERIMENTAL, LATENT_NOTE),
    "exports.records": (EXPERIMENTAL, "columns tag, sire, dam, father, mother of --samples are copied into covariates.tsv as record_<column>; they are carried, not used by any step and not checked"),
    "barcode.tag_evidence": (EXPERIMENTAL, "differs in part from the original because the original tag catalogue could not be rebuilt"),
    "relatedness.ml": (EXPERIMENTAL, "likelihood estimator of k0 / k1 / k2: in the code, not called by any step, not tested"),
    "crossing": (EXPERIMENTAL, "Mendelian expectations against known answers and parity with the tables of the original cohort; no cross was made to check an expectation"),
    "crossing_plan": (EXPERIMENTAL, "expected values and pairings checked against known answers; no cross was made to check an expectation"),
    "breeding.component_diversity": (EXPERIMENTAL, "known answers and parity with the stored tables of the original cohort (component diversity, sampling schemes); marker priority uses two of its four flags"),
    "pcr.insertions": (EXPERIMENTAL, "planted insertions in every VCF form are found and their product sizes recovered; no parity with an earlier table and no laboratory test"),
    "breeding.component_markers": (EXPERIMENTAL, "assignment is tested on families left out, against permuted component labels; the markers were not tested on fish of another cohort or in a laboratory"),
    "arrangements.diversity": (EXPERIMENTAL, "known answers on planted frequencies; values depend on the SNP ascertainment, and the classes are called from the same SNPs unless a column says split"),
    "arrangements.subclusters": (EXPERIMENTAL, "clusters of unphased fish on two principal components, not haplotypes; their number depends on the merge distance and on family structure"),
    "arrangements.sample_columns": (EXPERIMENTAL, "known answers with a planted and an unrelated column; fish of one family are not independent, so read the within-family and unrelated columns"),
    "structural.catalogue": (EXPERIMENTAL, "counts of the calls given, against known answers; the calls themselves are not validated"),
    "structural.linkage_decay": (EXPERIMENTAL, "known answers on planted blocks"),
    "structural.blocks": (EXPERIMENTAL, "planted blocks recovered and none after shuffling the fish; blocks are units of linkage in a cohort of families, and their number follows the threshold"),
    "structural.callers": (EXPERIMENTAL, "known answers; two callers on the same reads are not independent, and a fish without a call may be a missing genotype"),
    "structural.checks": (EXPERIMENTAL, "known answers; the misfit test has little power in small families"),
    "structural.shared_per_link": (EXPERIMENTAL, "planted shared deletions; the same rule as the original cohort with an exact probability in place of a simulated one; descriptive, not independent of the links"),
    "heldout.compatibility": (EXPERIMENTAL, "parity with the tables of the original cohort and planted wrong fish; markers are linked, so a log-likelihood ratio per marker is a score, not a calibrated probability"),
    "heldout.topology": (EXPERIMENTAL, "parity with the tables of the original cohort and planted slots; no path with known parents was tested"),
    "heldout.links": (EXPERIMENTAL, "parity with the tables of the original cohort and planted links; conditional on the links found from relatedness, and the classes of the link audit are not independent evidence"),
    "roh": (EXPERIMENTAL, "parity with the tables of the original cohort and known answers; the runs of homozygosity come from another program and are not checked here"),
    "mito": (EXPERIMENTAL, "planted types, wrong fish and shared mothers are recovered, and the result of the original cohort is returned; no family with a known mother was tested; sisters carry one type, so the same type is no proof of one female"),
    "exports.pedigree": (NOT_CORRECT, PEDIGREE_NOTE),
    "exports.sex": (NOT_CORRECT, SEX_NOTE),
}

# export file (grm = every grm_<class>.grm.gz / .grm.id) -> (label, note)
EXPORTS = {
    "broodlink.fam": (NOT_CORRECT, PEDIGREE_NOTE.replace(". " + USE_NOTE, "") + "; " + SEX_NOTE),
    "pedigree_parents.tsv": (NOT_CORRECT, PEDIGREE_NOTE),
    "pedigree_links.tsv": (NOT_CORRECT, PEDIGREE_NOTE),
    "covariates.tsv": (NOT_CORRECT, "columns sex, parent_slot_1, parent_slot_2 only (" + SEX_NOTE + "); the other columns are copies of the step tables [TESTED]; column cc and the record_<column> columns [EXPERIMENTAL]"),
    "components.tsv": (NOT_CORRECT, "columns parent_slot_1, parent_slot_2 only (parent assignment); columns cc, cc_n_families, cc_n_fish [EXPERIMENTAL]: the rule returns the component sizes of the original cohort, the member lists were not compared with an independent table"),
    "kinship_theta_matrix.tsv": (TESTED, "read back and compared with the pair table of step 01"),
    "grm": (EXPERIMENTAL, "layout checked by reading the files back; the values are the GRM of step 09; not validated in an association analysis"),
    "inversion_karyotypes.vcf": (EXPERIMENTAL, "genotypes read back equal the matrix of step 06; the record form (REF N, ALT <CLASS2>) is not a standard structural-variant record"),
    "arrangement_tag_variants.vcf": (EXPERIMENTAL, "genotypes read back equal the SV input; not validated in an association analysis"),
    "features_long.tsv": (TESTED, "every fish x feature once; values equal the step tables; a missing value is never 0"),
    "feature_annotation.tsv": (TESTED, "coordinates compared with the interval and variant tables"),
    "frequencies_by_group.tsv": (TESTED, "counts and states against known answers"),
    "fixed_differences.tsv": (TESTED, "against known answers"),
    "EXPORT_MANIFEST.tsv": (TESTED, "file list"),
}


# tables of the steps that carry a part with its own label: (step, table key) -> part
TABLES = {("qc", "variant_screen"): "qc.variant_screen", ("barcode", "barcode"): "barcode.junction", ("network", "latent_parents"): "network.latent_parents"}


def of_table(step, key):
    """Comment line for the header of a step table that holds a part with its own label, or None."""
    part = TABLES.get((step, key))
    if part is None:
        return None
    lab, note = PARTS[part]
    return f"maturity: {lab} {note}"


def step_warnings(step):
    """Lines printed when a step runs that holds a part labelled [METHOD NOT YET CORRECT]."""
    return [f"{NOT_CORRECT} {v[1]}" for k, v in PARTS.items() if k.split(".")[0] == step and v[0] == NOT_CORRECT]


def of_step(step):
    return STEPS.get(step, (EXPERIMENTAL, "no label recorded"))


def of_export(name):
    key = "grm" if str(name).startswith("grm_") else str(name)
    return EXPORTS.get(key, (EXPERIMENTAL, "no label recorded"))


def table():
    """One row per step, part and export file: component, kind, maturity, note."""
    rows = [{"component": k, "kind": "step", "maturity": v[0], "note": v[1]} for k, v in STEPS.items()]
    rows += [{"component": k, "kind": "part of a step", "maturity": v[0], "note": v[1]} for k, v in PARTS.items()]
    rows += [{"component": "exports/" + ("grm_<class>.grm.gz, grm_<class>.grm.id" if k == "grm" else k), "kind": "export file", "maturity": v[0], "note": v[1]} for k, v in EXPORTS.items()]
    return pd.DataFrame(rows, columns=["component", "kind", "maturity", "note"])


def warnings():
    """Lines printed at run time for everything labelled [METHOD NOT YET CORRECT]."""
    """Lines printed whenever the exports are written."""
    return [f"{NOT_CORRECT} exports/broodlink.fam, pedigree_parents.tsv, pedigree_links.tsv and the parent columns of covariates.tsv and components.tsv: {PEDIGREE_NOTE}",
            f"{NOT_CORRECT} sex columns of exports/broodlink.fam and covariates.tsv: {SEX_NOTE}"]
