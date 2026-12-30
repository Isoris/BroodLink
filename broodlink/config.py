"""Configuration: every threshold and permutation count lives here (and in config.yaml).

Each default is traced to its source in docs/EXTRACTED_METHOD.md. Keys marked
"new in BroodLink" are not rules of the original analysis.
"""
from __future__ import annotations
import copy
import os

DEFAULTS = {
    "seed": 1,
    "samples": {"exclude_confirmed": []},          # sample ids confirmed for removal by the user
    "genotypes": {
        "gl_hard_call": 0.90,                      # hard call when the best genotype likelihood exceeds this
        "bisnp_step": 1,                           # keep every n-th SNP of --bisnp (original analyses used 3)
        "max_markers_snp": 2000000,                # safety cap after thinning
    },
    "mask": {"sv_min_callable_fraction": 0.5, "sv_class_loss_warning": 0.5},
    "qc": {
        "low_coverage_factor": 0.5,                # call rate below factor x cohort median
        "identical_theta": 0.354,                  # duplicate / MZ class
        "identical_concordance": 0.99,             # new in BroodLink
        "contamination_mad": 5.0,                  # new in BroodLink (the original fixed no number)
        "po_k1_min": 0.8, "po_k2_max": 0.05,       # parent-offspring region
    },
    "relatedness": {
        "theta_duplicate": 0.354, "theta_first": 0.177, "theta_second": 0.0884, "theta_third": 0.0442,
        "ngsrelate_binaries": ["ngsRelate-fast", "ngsRelate", "ngsrelate"],   # looked up on the PATH in this order (or --ngsrelate PATH)
        "ngsrelate_threads": None,                 # None = all cores
        "ngsrelate_sites_per_gb": 100000,          # sites kept per Gb along each chromosome before a standard NGSrelate (0 = all sites); new in BroodLink
        "ngsrelate_fast_sites_per_gb": 100000,     # -D of ngsRelate-fast (its default; 0 = no downsampling)
        "method": "auto",                          # reserved, not read by any step: the likelihood estimator below (relatedness.ml_relatedness) is not wired and not tested
        "ml": {
            "max_sites": 50000,                    # evenly spaced sites kept for the estimator (run time grows with it)
            "maf_min": 0.05,
            "min_informative_fraction": 0.5,       # share of individuals with an informative likelihood at the site
            "genotype_error": 0.01,                # for inputs with hard genotypes only
            "em_iterations": 200, "em_tolerance": 1e-5,
        },
        "grm": {
            "af_min": 0.05, "af_max": 0.95,
            "min_called_fraction_snp": 0.6944,     # 150 of 216 in the original
            "min_called_fraction_sv": 0.4629,      # 100 of 216 in the original
            "markers_benchmarked_high": 17276,     # benchmark: recovery 95.9% (deletions)
            "markers_benchmarked_low": 1178,       # benchmark: recovery 74.1% (duplications)
        },
    },
    "families": {"theta_min": 0.177, "k2_min": 0.15, "rule": "components"},   # or "clique"
    "nomination": {
        "theta_min": 0.0884, "theta_max": None,    # original: second degree or closer (no upper bound)
        "n_permutations": 20000, "q_max": 0.05,
        "single_input_split": "chromosome_parity",  # or "blocks"
        "block_size_bp": 5000000,
    },
    "audit": {
        "min_family_size": 4, "af_min": 0.02, "af_max": 0.98, "genotype_error": 0.03,
        "k_match": 40, "support_rule": "median_of_gate1_pass",
        "gate1_max_markers": 50000,                # new in BroodLink: seeded subsample above this
    },
    "network": {"slot_tiers": [4, 3, 2], "figure_min_family_size": 3},   # original post-audit network: families >= 3
    "inversions": {
        "scan": True,                              # default on; --no-inversion-scan turns it off
        "min_unrelated": 30,                       # new in BroodLink (original subset: 78)
        "min_snps": 50,                            # per interval / window after filters
        "min_dels": 8,                             # arrangement_classes(min_block=8)
        "del_af_min": 0.1, "del_af_max": 0.9, "del_link_cut": 0.3,
        "ambiguous_posterior": 0.95,
        "tier": {"separation_sd": 2.0, "het_p": 0.05, "concordance": 0.90, "min_minor_copies": 5,
                 "eta2_null_quantile": 0.95, "eta2_permutations": 200},
        "use_tier": "all_criteria",                # intervals used in comparisons of arrangements, barcode, crosses, markers: all_criteria | all | list
        "use_list": None,                          # for use_tier: list: a file with one interval name per line (first column), or a list of names
        "barcode_min_tier": None,                  # old name of use_tier (all | high_confidence); when set, a run gives the result of the old versions
        "barcode_scan_criteria": ["separation", "heterozygote_excess"],
        "snp_scan": {"window_snps": 100, "n_pcs": 2, "mds_coords": 20, "z_outlier": 3.0,
                     "test_coords": 2, "merge_gap_windows": 3, "min_windows": 3,
                     "thin_to": 200000, "min_windows_per_chrom": 10, "min_size_bp": 0},
        "del_scan": {"window_bp": 1000000, "min_dels": 5, "hit_quantile": 0.90,
                     "core_quantile": 0.95, "merge_gap_bp": 2000000},
        "subclusters": {"min_class": 12, "min_component": 5, "k_max": 4, "restarts": 12,
                        "merge_sd": 2.0, "del_af_min": 0.05, "del_af_max": 0.95,
                        "diagnostic_delta": 1.0, "n_permutations": 200},
        "tags": {"min_called_per_class": 5, "min_delta": 0.6},
    },
    "barcode": {"posterior_call": 0.90, "posterior_strict": 0.95, "genotype_error": 0.03,
                # tag variants the shared parent must carry (compute_augmentation_relabelled_v1.py: called in >= 2 per family, k = 2, delta >= 0.8)
                # (allele frequency strictly inside af_min-af_max among the individuals in families: function prep of that script)
                "tag_evidence": {"min_called_per_family": 2, "min_tags": 2, "min_delta": 0.8, "af_min": 0.02, "af_max": 0.98},
                # sweep of the evidence rule and its permutation check (same script: k = 1, 2, 3; difference >= 0.6, 0.8, 0.9; 500 permutations)
                "augmentation": {"k_sweep": [1, 2, 3], "delta_sweep": [0.6, 0.8, 0.9], "n_permutations": 500},
                # recurrence of a junction parent across two links (refine_LP.py: rare deletions, pseudo-chain null)
                "recurrence": {"af_min": 0.01, "af_max": 0.10, "min_call_rate": 0.80, "n_null_max": 200, "p_max": 0.05}},
    # deletion genotypes along linked families (build_supp_chromosome_DEL_heatmaps_v2.py: fit_family, block2)
    "deletion_paths": {
        "low_call": 0.30,                          # individuals with more missing genotypes on the chromosome are not used for the fit
        "genotype_error": 0.02, "fit_p_min": 0.05, "fit_draws": 300, "fit_seed": 1, "fit_min_called": 3,
        "min_call": 0.90,                          # call rate among the well-called individuals of every family
        "thin_kb": 100, "thin_concordance": 0.90, "thin_min_called": 3,
        "max_columns": 160,                        # deletions drawn (even subsample of the eligible ones)
        "max_chain_families": 6,                   # new in BroodLink
        "chain_links": "supported",                # new in BroodLink: supported = chains around junction families (two or more supported links); kept = also families on two or more kept links
    },
    "family_effect": {"af_min": 0.05, "af_max": 0.95, "min_called": 20, "n_permutations": 1000,
                      "max_markers_per_class": 20000},
    "concordance": {
        "n_bootstrap": 1000,                       # resamples of the families (build_extdata_SV_validation_v2.py, boot_ci)
        "bootstrap_seed": 7,
        "sv_mask_flank_bp": 100000,                # SNPs "outside SV regions": structural-haplotype intervals + this flank, and every DEL / DUP span
    },
    # step 10, PCR markers of the structural haplotypes (docs/EXTRACTED_METHOD.md, section "PCR markers")
    "pcr": {
        "engine": "primer3",                       # primer3 = the original procedure (optional package primer3-py; falls back to builtin with a note) | builtin
        "markers_per_interval": 1,                 # the original designed one pair per interval
        "reference_flank_bp": 150,                 # new in BroodLink: flank cut on each side of a deletion when the design sequence comes from --reference
        "selection": {                             # the rules of the published screening table
            "min_called_per_class": 5,             # called individuals in each homokaryotype class (smallest value in the published table)
            "min_frequency_difference": 0.90,      # deletion allele frequency, class 2 against class 0
            "relaxed_frequency_difference": 0.80,  # used only for an interval without a pair at the main threshold (marker_tier = relaxed, a weaker marker); null = no second try
            "het_frequency_min": 0.30, "het_frequency_max": 0.70,   # heterokaryotypes near one half
            "screen_flank_bp": 100,                # generic pair of the screen: 2 x 100 bp of flank (bands 200 and 200 + length)
            "min_deletion_bp": 60, "max_deletion_bp": 1800,         # gel-resolvable: long band of the screen <= 2 kb; band difference >= 60 bp
        },
        # insertions (Manta, DELLY or small-variant VCF): same frequency rules as the deletions, primers on the reference flanks (needs --reference); new in BroodLink 0.3
        "insertions": {"run": True, "min_insertion_bp": 20, "max_insertion_bp": 1800,    # below min_deletion_bp the two bands need a sequencer or a high-resolution gel (column sizing)
                       "markers_per_interval": 3,
                       "detection_min_difference": 0.7,    # callers without reference genotypes (Manta merged over individuals): difference of the detected share
                       "merge_bp": 20, "shuffles": 20},    # same case: records this close with lengths within 10 % are one insertion; label shuffles for the chance level
        "tm": {"mv_mM": 50.0, "dv_mM": 1.5, "dntp_mM": 0.6, "dna_nM": 50.0},   # conditions of primer3-py calc_tm (its defaults)
        "primer3": {"opt_tm": 56.0, "min_tm": 54.0, "max_tm": 57.0, "opt_size": 20, "min_size": 18, "max_size": 27,
                    "min_gc": 30.0, "max_gc": 80.0, "max_poly_x": 5, "product_min": 60, "product_max": 300,
                    "target_left": 1, "target_length": 2,   # target: the base before and the base after the breakpoint
                    "extra": {}},                  # any other Primer3 global argument, e.g. {PRIMER_GC_CLAMP: 1}
        # fallback routine (deltools.pick_flanking_primers of the deletion toolkit, its defaults)
        "builtin": {"tm_lo": 54.5, "tm_hi": 56.6, "tm_target": 55.5, "len_min": 18, "len_max": 26, "gc_lo": 30.0, "gc_hi": 60.0,
                    "gap_min": 40, "gap_max": 160, "max_homopolymer": 4},
        "in_silico": {"run": True, "max_mismatches": 2, "product_min": 60, "product_max": 6000, "locus_window_bp": 2500},
        "gels_per_page": 9,                        # simulated gels per page (the published sheets held 18 and 17; half of that)
        "ladder_bp": [100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1500, 2000, 3000, 4000],
    },
    # folder exports/: tables for association, QTL and breeding programs (new in BroodLink 0.3)
    "exports": {
        "fam_comment_line": True,                  # one comment line (#) with the caution [METHOD NOT YET CORRECT] at the top of broodlink.fam; false leaves it out for programs that do not skip comment lines (PLINK 1.9)
        "fam_parents": "none",                     # parent columns of broodlink.fam: none = 0 for every fish (PLINK then treats every fish as a founder) | ids = the placeholder parent IDs (PLINK commands then need --nonfounders)
        "junction_model": "unresolved",            # a family on two or more supported links: unresolved = those links are left out of the .fam file | same = one parent shared by the family and all its partners (the assumption of the barcode step; candidate, not tested)
        "cc_min_family_size": None,                # pedigree components (CC): links between families of at least this size; None = network.figure_min_family_size
        "min_called_per_group": 3,                 # fish with a genotype needed in a group before a feature is called fixed or segregating there
        "class_0_label": "class_0", "class_2_label": "class_2",   # names of the two homokaryotype classes in the exports (for example STD and INV when the supplied genotypes are coded that way)
        "population_columns": ["population", "pop", "group"],     # column of --samples read as the population, first one found
    },
    # folder breeding/: crossing tables and markers that tell the pedigree components apart (new in BroodLink 0.3)
    "breeding": {
        "run": True,                               # false: do not write the folder
        "kin_max": None,                           # pairs at or above this kinship are not allowed; None = nomination.theta_min (second degree)
        "max_het_focal": None,                     # plans: only parents with at most this number of heterokaryotypic focal intervals; None = no limit
        "permutations": 1000,                      # group labels permuted over whole families (group matrix)
        "male_uses": 1,                            # crossing plan with declared sexes: crosses per male
        "random_plans": 5,                         # random pairings under the same rule, the reference of the plans
        "marker_min_called": 5,                    # individuals with a genotype needed in a component and outside it
        "markers_per_group": 10,                   # panel: markers per component and class
        "marker_spacing_bp": 1000000,              # panel: smallest distance between two markers of one component on a chromosome
        "sampling_orders": 400, "sampling_max_missing": 0.05, "sampling_rare": 0.10,   # sampling schemes: orders per scheme; variants used; what counts as rare
        "max_markers_per_class": 50000,            # markers screened per class (a seeded sample above it; stated in the table)
        "panel_permutations": 20,                  # component labels permuted over whole families (chance level of the assignment)
        "flank_bp": 200,                           # reference sequence written on each side of a panel marker (needs --reference)
        "ssr_min_units": {2: 6, 3: 5, 4: 5, 5: 4, 6: 4},   # smallest number of repeat units of a perfect microsatellite per unit length
    },
    # folder arrangements/: diversity and divergence of the two arrangements of every interval, with controls (new in BroodLink 0.3)
    "arrangements": {
        "run": True,                               # false: do not write the folder
        "min_fish": 5, "min_share_called": 0.5,    # per homokaryotype class: fish with reads at a SNP, smallest number and share
        "min_snps": 50,                            # SNPs inside an interval with reads in enough fish
        "min_certain_genotypes": 0.5,              # genotypes within 0.02 of 0, 1 or 2 copies; below this share theta_W and Tajima's D are withheld
        "balanced_draws": 200,                     # draws of one fish per family, equal numbers in both classes
        "permutations": 20,                        # class labels permuted among the homokaryotypes
        "background_snps": 20000,                  # SNPs outside every interval (seeded sample); an interval uses those of the other chromosomes
        "flank_bp": 1000000, "flank_bins": 4, "profile_bins": 40,
        "jackknife_block_bp": 100000,
        "split_block_snps": 100, "max_snps_calling": 6000,       # classes called on one half of the SNPs, values from the other
        "windows_per_interval": 5, "window_distance_bp": 1000000,   # control windows outside the intervals
        "merge_sd_sweep": [1.5, 2.0, 2.5, 3.0, 4.0],
        "combination_min_contrast": 0.5, "combination_min_deletions": 5,   # deletions that tell the sub-cluster pairs apart (expected dosage)
        "min_fish_per_level": 8, "max_levels": 12, "column_permutations": 5000,   # columns of --samples
    },
    # folder structural_variants/: catalogue, linkage by distance, rare deletions shared per link (new in BroodLink 0.3)
    "structural_variants": {
        "run": True,                               # false: do not write the folder
        "min_called": 0.7,                         # linkage: share of fish with a genotype
        "decay_max_markers": 20000, "decay_max_pairs": 30000,    # seeded samples above these
        "decay_distances_bp": [1000, 10000, 50000, 100000, 250000, 500000],
        "link_af_min": 0.02, "link_af_classes": [0.20, 0.10, 0.05], "link_af_drawn": 0.10,
        "link_max_missing": 0.30, "link_genotype_error": 0.02, "link_fit_rule": "published", "decay_far_bp": 5000000,   # fish left out of a chromosome; fit of the offspring genotypes to a cross
        "link_null_pairs": 40, "link_min_coherent_share": 0.5,   # a family below this share of the median count of fitting deletions is not scored
        "block_reach_bp": 500000, "block_thresholds": [0.7, 0.8, 0.9], "block_threshold": 0.8,   # blocks of co-varying calls outside the intervals
        "block_locus_r": 0.8, "block_cut_r": 0.7, "block_sign_flips": 999,           # overlapping calls that co-vary are one locus; family sign flips per pair
        "compare_overlap": [0.5, 0.8], "compare_insertion_bp": 100,   # --compare-vcf: overlap limits; distance of two insertions
        "sharing_af_floors": [0.02, 0.05, 0.10], "sharing_min_carriers": [1, 2],
        "concordance_min_family": 5, "concordance_draws": 2000,
    },
    # folder heldout/: families and links tested on markers that did not build them (rules and numbers of draws of the original study)
    "heldout": {
        "run": True,                               # false: do not write the folder
        "min_called": 20,                          # fish in families with a genotype, per marker (allele-frequency limits and genotype error: section audit)
        "max_markers_per_class": 50000,            # new in BroodLink: seeded sample above it
        "split_min_family_size": 4, "split_exhaustive_max_n": 8, "n_splits": 300,   # every split up to this family size, random splits above it
        "n_split_controls": 60, "loo_min_family_size": 3, "n_loo_controls": 20,     # control draws per family
        "chain_min_center": 6, "chain_min_end": 4, "n_pseudo_chains": 240,          # pseudo-chains of unlinked families
        "max_paths": 10,                           # new in BroodLink: two-edge paths tested
        "edge_status": ["supported", "Gate-1 only", "provisional"], "edge_min_family_size": 3,   # links of the leave-one-edge-out table (link_status is a column)
        "wrong_edge_size_difference": 1, "n_wrong_edges": 30,                       # per end of the link
        "n_bootstrap": 4000,                       # resamples of the chromosomes
        "min_chromosomes": 5, "min_null": 5, "min_fish_outside": 10,                # new in BroodLink: below these a value is NOT_ASSESSED
    },
    # folder roh/: F_ROH and the intervals inside runs of homozygosity (needs --roh and --genome)
    "roh": {
        "class_breaks_bp": [100000, 1000000],      # shortest tract counted, then the lower limits of the longer classes (original study)
        "control_windows": 200,                    # new in BroodLink: windows of the interval length drawn on the same chromosome
        "permutations": 10000,                     # random subsets of the size of the unrelated subset
    },
    # folder mitochondria/: mitochondrial types and the parent that linked families share (needs --mito)
    "mito": {
        "min_depth": 2, "major_share": 0.8,        # reads needed at a site, and the share of the main base (original study)
        "min_different_sites": 3, "error_share": 0.02,   # two types: at least this many sites, and more than this share of the variable sites compared
        "sib_noise_factor": 4,                     # and at least this many times the median difference between two fish of one family (noise of the reads)
        "min_site_share": 0.1,                     # share of the variable sites a fish (or a pair of families) needs; the bases must also fit one type only
        "prior_mother": 0.5,                       # before the test; higher where one female is used with several males
        "favoured": 0.75,                          # smallest estimate from which the mother is called favoured
    },
    "figures": {
        "dpi": 450,                                # raster resolution of the PNG files
        "individual_noun": "individuals",          # word printed in figures for the individuals of the cohort (e.g. fish)
        "haplotype_label": "structural haplotypes",  # name of the large structural haplotypes in figure text (e.g. candidate polyINVs)
        "max_chain_figures": 4,                    # deletion-genotype figures: at most this many chains / link panels
        "gene_level_max_intervals": 4,             # gene-level barcode figure (needs --genes): number of intervals opened
        "gene_level_intervals": [],                # interval ids to open instead of the automatic choice (most called parent states)
    },
}


def _merge(a, b):
    for k, v in (b or {}).items():
        if isinstance(v, dict) and isinstance(a.get(k), dict):
            _merge(a[k], v)
        else:
            a[k] = v
    return a


def load_config(path=None):
    cfg = copy.deepcopy(DEFAULTS)
    if path:
        import yaml
        if not os.path.exists(path):
            raise SystemExit(f"ERROR: config file not found: {path}")
        with open(path, encoding="utf-8") as fh:
            _merge(cfg, yaml.safe_load(fh) or {})
    return cfg


def dump_config(cfg, path):
    import yaml
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False)
