"""False small-variant calls per fish: planted C<->G calls in one fish are flagged, the others are not, no fish leaves the run, and the counting
file is the same as the one of ScanWeave when that repository lies beside this one."""
import os
import types

import numpy as np
import pytest

from broodlink import screencore, variant_screen
from broodlink.pipeline import Run

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def write(path, bad=2, n=12, seed=3, twice=False):
    g = np.random.default_rng(seed)
    real = ["CT", "GA", "TC", "AG", "CT", "GA", "TC", "AG", "CA", "GT", "TA", "AT", "CG", "TG"]
    rows = [(real[g.integers(14)], g.choice(n, g.integers(2, n), replace=False)) for _ in range(3000)] + [(real[g.integers(14)], [i]) for i in range(n) for _ in range(300)]
    rows += [(("CG", "GC")[g.integers(2)], [bad]) for _ in range(600)]
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write('##fileformat=VCFv4.2\n##INFO=<ID=BCSQ,Number=.,Type=String,Description="x">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + "\t".join("F%d" % i for i in range(n)) + "\n")
        for p, (q, c) in enumerate(rows + rows[:1]):
            c, e = set(c), "missense" if p % 3 == 0 else "synonymous"
            fh.write("c1\t%d\t.\t%s\t%s\t.\tPASS\tBCSQ=%s|g|t\tGT\t%s\n" % (1 if twice and p == len(rows) else p + 1, q[0], q[1], e, "\t".join("0/1" if i in c else "0/0" for i in range(n))))
    return str(path)


def test_planted_false_calls(tmp_path):
    D, M, s = variant_screen.run([write(tmp_path / "a.vcf")])
    assert s["flagged"] == ["F2"] and s["n_not_assessed"] == 0
    r = D.set_index("individual").loc["F2"]
    assert r.type_in_excess == "C>G" and abs(r.false_share_estimate - 2 / 3) < 0.05 and 0.5 < r.false_share_least < 2 / 3
    assert M.variants[0] == 3000 + 12 * 300 + 601 and M.variants[1] < M.variants[0]
    assert r.private_altering > 0 and r.private_synonymous > 0


def step(path):
    notes, tables = [], {}
    me = types.SimpleNamespace(a=types.SimpleNamespace(snp_indel=path), note=notes.append, put=lambda st, key, df, name, desc: tables.__setitem__(name, df))
    return Run._screen_small_variants(me), notes, tables


def test_the_step_writes_two_tables_and_removes_nothing(tmp_path):
    s, notes, tables = step(write(tmp_path / "a.vcf"))
    assert sorted(tables) == ["qc_variant_minimum_carriers.tsv", "qc_variant_screen.tsv"]
    assert len(tables["qc_variant_screen.tsv"]) == 12 and "nothing was removed" in notes[0]


def test_an_input_that_cannot_be_screened_is_a_note(tmp_path):
    s, notes, tables = step(write(tmp_path / "b.vcf", twice=True))
    assert s["small_variant_screen"]["state"] == "not_assessed" and not tables and "more than once" in notes[0]
    assert step(None) == ({}, [], {})


def test_an_unexpected_error_does_not_stop_the_run(tmp_path, monkeypatch):
    def broken(files):
        raise MemoryError("x")
    monkeypatch.setattr(variant_screen, "run", broken)
    s, notes, tables = step(write(tmp_path / "a.vcf"))
    assert s["small_variant_screen"]["state"] == "not_assessed" and "MemoryError" in notes[0] and not tables


def test_a_run_holds_the_screen(run_snp_indel_only):
    with open(os.path.join(run_snp_indel_only, "00_qc", "qc_variant_screen.tsv"), encoding="utf-8") as fh:
        text = fh.read()
    assert "[EXPERIMENTAL]" in text and "individual\tflag" in text


def test_same_counting_file_as_scanweave():
    p = os.path.join(os.path.dirname(HERE), "ScanWeave", "scanweave", "screencore.py")
    if not os.path.exists(p):
        pytest.skip("ScanWeave is not beside this repository")
    assert open(p, "rb").read().replace(b"\r\n", b"\n") == open(screencore.__file__, "rb").read().replace(b"\r\n", b"\n")
