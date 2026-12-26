"""v0.9.0: small variants told by models that are learned from the pair itself."""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pytest

import solvus
from sequencer import Edit, mirrored, sample, turned, write


def calls(s, folder: Path, name="s", swap=False, **how) -> dict:
    tumor, normal, reference = write(s, folder, name, **how)
    if swap:
        tumor, normal = normal, tumor
    out = folder / f"{name}.out"
    solvus.call_somatic(tumor, reference, str(out), normal_bam=normal, threads=4)
    found = {}
    with gzip.open(next(out.glob("*.vcf.gz")), "rt") as f:
        for line in f:
            if line[0] != "#":
                c = line.rstrip("\n").split("\t")
                found[int(c[1]), c[3], c[4]] = (c[6], next(float(x[5:]) for x in c[7].split(";") if x.startswith("POST=")))
    return found


def tumor_dna(folder: Path, name="s") -> tuple[float, float]:
    """how much of the normal is the tumour's DNA, and the log odds that any is"""
    told = json.loads((folder / f"{name}.out" / "summary.json").read_text())["snv_model"]
    return told["tumor_in_normal"], told["tumor_in_normal_log_odds"]


def passed(found: dict) -> set:
    return {k for k, v in found.items() if v[0] == "PASS"}


@pytest.mark.parametrize("planted", [0, 5, 10, 50])
def test_planted_variants_among_stuttering_repeats(tmp_path, planted):
    """200 repeats that stutter in both libraries give no call; the planted variants beside them are found"""
    s = sample(90 + planted, size=300_000, repeats=200, snvs=planted // 2, gaps=planted - planted // 2, share=0.4, error=2e-4)  # as often as base quality 37 says
    found = passed(calls(s, tmp_path))
    assert sorted(found - s.truth) == []
    assert len(found & s.truth) >= 0.9 * planted


@pytest.mark.parametrize("size", [60_000, 240_000, 960_000])
def test_two_libraries_of_one_person_give_no_call(tmp_path, size):
    """no variant in either order, at three sizes, whatever the depths"""
    s = sample(size, size=size, repeats=size // 1500, depth=(45, 25))
    assert not passed(calls(s, tmp_path))
    assert not passed(calls(s, tmp_path, swap=True))


def test_order_names_and_strand_do_not_matter(tmp_path):
    s = sample(7, size=250_000, repeats=120, snvs=12, gaps=12, share=0.3)
    first = calls(s, tmp_path)
    again = calls(s, tmp_path, "again", order=5)
    assert first.keys() == again.keys()
    assert max(abs(first[k][1] - again[k][1]) for k in first) < 1e-6
    n = len(s.ref)

    def back(k):  # a call on the other strand, as it reads on this one
        at, ref, alt = k
        if len(ref) == len(alt):
            return n - (at - 1) - len(ref) + 1, turned(ref), turned(alt)
        from sequencer import left_most, vcf

        e = Edit(n - (at + len(ref) - 1), len(ref) - 1, turned(alt[1:]))
        return vcf(s.ref, left_most(s.ref, e))

    other = passed(calls(mirrored(s), tmp_path, "other"))
    assert {back(k) for k in other} == passed(first)


def test_gaps_that_reads_hold_on_one_side_only(tmp_path):
    """an aligner clips most reads at a gap longer than what lies beyond it: they tell it all the same, base by base"""
    rng = np.random.default_rng(3)
    long = [Edit(20_000, 70, ""), Edit(40_000, 130, ""), Edit(60_000, 0, "".join(rng.choice(list("ACGT"), 45))), Edit(80_000, 31, "")]
    s = sample(11, size=120_000, repeats=20, extra=long, share=0.5)
    found = passed(calls(s, tmp_path))
    assert found == s.truth


def test_tumor_molecules_in_the_normal(tmp_path):
    """a tenth of the normal's molecules are the tumour's: the variants are found, and what both show is not called"""
    s = sample(5, size=400_000, repeats=100, snvs=60, gaps=30, share=0.5, in_normal=0.1)
    found = passed(calls(s, tmp_path))
    assert sorted(found - s.truth) == []
    assert len(found) >= 0.8 * len(s.truth)
    share, odds = tumor_dna(tmp_path)
    assert abs(share - 0.1) < 0.03 and odds > 5


def test_a_clean_normal_has_no_tumor_dna(tmp_path):
    s = sample(6, size=400_000, repeats=100, snvs=60, gaps=30, share=0.5)
    assert len(passed(calls(s, tmp_path)) & s.truth) >= 0.9 * len(s.truth)
    share, odds = tumor_dna(tmp_path)
    assert share < 1e-3 and odds < 0


def test_a_panel_may_hold_many_more_gaps_than_usual(tmp_path):
    """repair-deficient tumours change repeats a hundred times as often as others, which a small region alone must show"""
    s = sample(21, size=60_000, repeats=20, gaps=40, share=0.3)
    found = passed(calls(s, tmp_path))
    assert sorted(found - s.truth) == []
    assert len(found) >= 36
