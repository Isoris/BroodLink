"""Screen of every fish for false small-variant calls (step 00, `--snp_indel` given as VCF). Flags only: no fish and no variant leaves the run,
and the flag is for the small-variant calls, not for relatedness, structural variants or depth. Counting and rule: screencore.py, the same file
as in ScanWeave (`scanweave sample-screen`), kept identical."""
import gzip
import re

import pandas as pd

from . import screencore as K

ALTERING = {"missense", "missense_variant", "stop_gained", "stop_lost", "start_lost", "splice_donor_variant", "splice_acceptor_variant", "splice_donor", "splice_acceptor"}
SYNONYMOUS = {"synonymous", "synonymous_variant", "stop_retained_variant"}
RULE = ("flag = yes when one of the six substitution types is so much more common among the variants only this fish carries than among those it shares "
        "that at least {limit:g} of the first must be false calls (limits at 3 standard errors); a fish that is not flagged is not proven clean")


def effect_key(path):
    """INFO key with the predicted effect, when the header declares one"""
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("##"):
                return ""
            m = re.match(r"##INFO=<ID=(ANN|CSQ|BCSQ),", line)
            if m:
                return m.group(1)
    return ""


def run(paths, limit=0.10, top=5):
    """(table per fish, table per smallest number of carriers, summary)"""
    t = None
    for p in paths:
        t = K.read_vcf(p, 10, t, effect_key(p), ALTERING, SYNONYMOUS)
    t.check()
    S = K.screen(t, 2, limit)
    D = pd.DataFrame(S).drop(columns="low").rename(columns={"sample_id": "individual"})
    first = ["individual", "flag", "type_in_excess", "false_share_least", "false_share_lower", "false_variants_least", "private_variants", "number_high", "number_limit"]
    D = D[first + [c for c in D.columns if c not in first and c != "flag_reason"] + ["flag_reason"]]
    M = pd.DataFrame(K.by_minimum(t, top))
    return D, M, dict(n_flagged=int((D.flag == "yes").sum()), n_not_assessed=int((D.flag == "not_assessed").sum()), flagged=D.individual[D.flag == "yes"].tolist(),
                      private_variants=int(t.V[1].sum()), variants=int(t.V[1:].sum()), rule=RULE.format(limit=limit))
