"""Too few random draws for one test alone to pass: the warning stands in the log, in the header of the table and in the report; no P changes."""
import itertools
import os

import numpy as np
import pandas as pd

from broodlink import crossing as X
from broodlink import io
from broodlink.cli import main

from conftest import DATA, read


def run(tmp, n, capsys):
    cfg = tmp / f"c{n}.yaml"
    cfg.write_text(f"seed: 1\nnomination: {{n_permutations: {n}}}\n", encoding="utf-8")
    out = str(tmp / f"o{n}")
    main(["run", "--relatedness", os.path.join(DATA, "relatedness.tsv"), "--config", str(cfg), "--no-figures", "--out", out])
    head = [x for x in open(os.path.join(out, "03_nomination", "unit_pair_nomination.tsv"), encoding="utf-8") if x.startswith("#")]
    return read(out, "03_nomination/unit_pair_nomination.tsv"), "".join(head), capsys.readouterr().out, open(os.path.join(out, "run_report.md"), encoding="utf-8").read()


def test_nomination_warns_with_few_permutations_only_and_keeps_every_P(tmp_path, capsys):
    T, *texts = run(tmp_path, 1000, capsys)
    assert len(T) == 253                                          # 0.05 / 253 needs more than 1,000 permutations
    for t in texts:
        assert "nomination of unit pairs: WARNING: too few random draws (1,000)" in t and "one of 253 tests" in t and "Use at least 5,060 draws" in t
    assert (int(T.nominated.sum()), round(float((T.p_perm * 1001).sum()))) == (7, 246253)      # values of the version without the warning
    _, *texts = run(tmp_path, 5060, capsys)
    assert not any("too few random draws" in t for t in texts)


def cohort(tmp, families, out):
    """two fish per family, the first half of the families in group A"""
    n = 2 * families
    fish = [f"x{i:02d}" for i in range(n)]
    rng = np.random.default_rng(3)
    p = {k: str(tmp / f"{k}{families}.tsv") for k in "ktg"}
    pd.DataFrame({f"i{j}": rng.integers(0, 3, n) for j in range(4)}, index=fish).to_csv(p["k"], sep="\t", index_label="id")
    pd.DataFrame([(a, b, .01) for a, b in itertools.combinations(fish, 2)], columns=["id1", "id2", "theta"]).to_csv(p["t"], sep="\t", index=False)
    pd.DataFrame(dict(id=fish, family=[f"F{i // 2}" for i in range(n)], group=["A" if i < families else "B" for i in range(n)])).to_csv(p["g"], sep="\t", index=False)
    main(["crossing", "--karyotypes", p["k"], "--kinship", p["t"], "--groups", p["g"], "--random-plans", "1", "--permutations", "200", "--out", str(tmp / out)])
    return open(tmp / out / "CROSSING_GROUP_NULL.tsv", encoding="utf-8").read()


def test_few_families_say_that_more_draws_do_not_help(tmp_path, capsys):
    t = cohort(tmp_path, 4, "few")
    assert "the groups allow only 3 different arrangements" in t and "More draws do not help" in t and "allow only 3" in capsys.readouterr().out
    assert "WARNING" not in cohort(tmp_path, 10, "many") and "WARNING" not in capsys.readouterr().out


def test_number_of_groupings_by_hand():
    for lab in ("AABB", "AAAB", "AABBC", "AABBCC", "ABC"):
        seen = {frozenset(frozenset(i for i, x in enumerate(p) if x == g) for g in set(p)) for p in itertools.permutations(lab)}
        assert X.distinct_groupings(lab) == len(seen), lab


def test_tests_with_their_own_number_of_draws(capsys):
    T = pd.DataFrame({"a": [1]})
    io.warn_draws_each(T, [200, 200], "x"); io.warn_draws_each(T, [], "x"); io.warn_draws(T, 0, 0)
    assert "warnings" not in T.attrs
    io.warn_draws_each(T, [200, 12, 7], "windows", limit=200)
    assert len(T.attrs["warnings"]) == 1 and "windows (2 of 3 tests): WARNING: the groups allow only 8" in T.attrs["warnings"][0]
    io.warn_draws_each(T, [19], "strict", alpha=.05 * io.STRICT)   # P < 0.05 needs 20 draws, P <= 0.05 needs 19
    assert "Use at least 20 draws" in T.attrs["warnings"][1]
    io.warn_draws(T, 99, 30, distinct=2 ** 5000, what="big")        # a huge number of arrangements is no limit
    assert "big: WARNING: too few random draws" in capsys.readouterr().out
