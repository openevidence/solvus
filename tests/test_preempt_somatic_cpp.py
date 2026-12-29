"""Somatic calling where one part of the data is unlike the rest: depth, noise, qualities, allele fractions, lengths."""
import gzip

import numpy as np
import pytest

from solvus import _core
from solvus.somatic import _LONGEST_GAP, _merge_paired_calls, call_somatic

pysam = pytest.importorskip("pysam")
pytestmark = pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")

READ = 150


def other(base, step):
    return "ACGT"[("ACGT".index(base) + step) % 4]


def genome(path, seed, length):
    ref = "".join(np.random.default_rng(seed).choice(list("ACGT"), size=length))
    path.write_text(">chr1\n" + ref + "\n")
    pysam.faidx(str(path))
    return ref


def pairs(seed, ref, start, end, depth, single=None, gone=(), error=1e-3, phased=False):
    """Read pairs of one stretch. single: {position: (base, share)}; gone: [(position, bases deleted, share)]"""
    rng = np.random.default_rng(seed)
    at = np.array(sorted(single or {}), dtype=int)
    out = []
    for _ in range(int(depth * (end - start) / (2 * READ))):
        hap = int(rng.integers(0, 2))
        first = int(rng.integers(start, end - 420))
        second = first + int(rng.integers(320, 420)) - READ
        event = next((g for g in gone if first < g[0] < second + READ and rng.random() < g[2]), None)
        reads = []
        for p in (first, second):
            cigar, seq = [(0, READ)], ref[p : p + READ]
            if event and 15 <= event[0] - p <= READ - 15:
                left = event[0] - p
                cigar, seq = [(0, left), (2, event[1]), (0, READ - left)], ref[p : event[0]] + ref[event[0] + event[1] : event[0] + event[1] + READ - left]
            seq = list(seq)
            if len(cigar) == 1:
                for q in at[np.searchsorted(at, p) : np.searchsorted(at, p + READ)]:
                    base, share = single[int(q)]
                    if phased:
                        on_copy = (hap == 1) if share == 0.5 else (hap == 0 and rng.random() < min(1.0, 2.0 * share))
                    else:
                        on_copy = rng.random() < share
                    if on_copy:
                        seq[q - p] = base
            for e in rng.integers(0, READ, size=rng.poisson(error * READ)):
                seq[e] = other(seq[e], int(rng.integers(1, 4)))
            reads.append((p, cigar, "".join(seq)))
        out.append(reads)
    return out


def bam(path, ref, molecules, barcodes=False, qualities=True, prefix="m"):
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(ref)}]})
    records = []
    for i, two in enumerate(molecules):
        span = two[1][0] + READ - two[0][0]
        for k, (p, cigar, seq) in enumerate(two):
            a = pysam.AlignedSegment(header)
            a.query_name, a.flag, a.reference_id, a.reference_start, a.mapping_quality = f"{prefix}{i}", (99, 147)[k], 0, p, 60
            a.cigartuples, a.next_reference_id, a.next_reference_start, a.template_length = cigar, 0, two[1 - k][0], (span, -span)[k]
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("F" * len(seq)) if qualities else None
            if barcodes:
                a.set_tag("MI", f"{i}/A")
            records.append(a)
    records.sort(key=lambda a: a.reference_start)
    with pysam.AlignmentFile(path, "wb", header=header) as f:
        for a in records:
            f.write(a)
    pysam.index(str(path))
    return str(path)


def records(out):
    with gzip.open(out / "somatic.vcf.gz", "rt") as f:
        return [(int(c[1]) - 1, c[3], c[4], c[6]) for c in (line.split("\t") for line in f if line[0] != "#")]


def passed(out):
    return {r[:3] for r in records(out) if r[3] == "PASS"}


def inherited(ref):
    return {p: (other(ref[p], 1), 0.5) for p in range(1000, len(ref) - 1000, 1000)}


def test_rare_alleles_at_a_deep_place_of_a_shallow_genome(tmp_path):
    """Three quarters of the molecules at 30x say nothing about 1% alleles; the quarter at 1200x does"""
    ref = genome(tmp_path / "r.fa", 6001, 310_000)
    old = inherited(ref)
    rare = {305_500 + 200 * i: (other(ref[305_500 + 200 * i], 2), 0.010 if i < 4 else 0.015) for i in range(8)}
    common = {p: (other(ref[p], 2), 0.35) for p in range(5500, 285_000, 7000)}
    normal = pairs(1, ref, 500, 300_000, 30, old, phased=True) + pairs(2, ref, 305_000, 307_500, 1200, old, phased=True)
    tumor = pairs(3, ref, 500, 300_000, 30, {**old, **common}, phased=True) + pairs(4, ref, 305_000, 307_500, 1200, {**old, **rare}, phased=True)
    call_somatic(bam(tmp_path / "t.bam", ref, tumor, prefix="t"), str(tmp_path / "r.fa"), str(tmp_path / "o"), normal_bam=bam(tmp_path / "n.bam", ref, normal, prefix="n"), threads=4)
    found = passed(tmp_path / "o")
    truth = {(p, ref[p], b) for p, (b, _) in {**rare, **common}.items()}
    assert found <= truth, sorted(found - truth)
    assert sum(p in rare for p, _, _ in found) >= 5
    assert sum(p in common for p, _, _ in found) >= 38


@pytest.mark.parametrize("alone", [False, True])
def test_a_noisy_stretch_keeps_its_own_dispersion(tmp_path, alone):
    """Places that err at rates of their own, the same in both libraries, in the last 300 of 1,000 kb: none is a variant.
    With a normal, what is new among the clean ones is still found"""
    ref = genome(tmp_path / "r.fa", 10_001, 1_000_000)
    rate = np.random.default_rng(5).beta(15 * 1.5e-3, 15 * (1 - 1.5e-3), size=299_000)
    noisy = {700_000 + int(i): (other(ref[700_000 + int(i)], 1), float(rate[i])) for i in np.flatnonzero(rate > 0.005)}
    new = {p: (other(ref[p], 2), 0.3) for p in range(20_500, 680_000, 30_000)}
    tumor = bam(tmp_path / "t.bam", ref, pairs(6, ref, 500, 999_000, 45, {**noisy, **new}, error=2e-4), barcodes=True)
    normal = None if alone else bam(tmp_path / "n.bam", ref, pairs(7, ref, 500, 999_000, 45, noisy, error=2e-4), barcodes=True)
    import contextlib
    with (pytest.warns(UserWarning, match="tumor-only") if alone else contextlib.nullcontext()):
        call_somatic(tumor, str(tmp_path / "r.fa"), str(tmp_path / "o"), normal_bam=normal, threads=4)
    found = passed(tmp_path / "o")
    truth = {(p, ref[p], b) for p, (b, _) in new.items()}
    assert found <= truth, len(found - truth)
    assert alone or len(found) >= 0.9 * len(truth)


@pytest.mark.parametrize("without", ["tumor", "normal"])
def test_reads_without_qualities_count_alike_for_bases_and_gaps(tmp_path, without):
    ref = genome(tmp_path / "r.fa", 9501, 60_000)
    old, new = inherited(ref), {p: (other(ref[p], 2), 0.35) for p in range(2500, 52_500, 5000)}
    gone = [(15_000 + 8000 * i, 4, 0.35) for i in range(5)]
    tumor = bam(tmp_path / "t.bam", ref, pairs(8, ref, 500, 59_500, 50, {**old, **new}, gone), qualities=without != "tumor")
    normal = bam(tmp_path / "n.bam", ref, pairs(9, ref, 500, 59_500, 50, old), qualities=without != "normal")
    s = call_somatic(tumor, str(tmp_path / "r.fa"), str(tmp_path / "o"), normal_bam=normal, threads=4)
    assert (s["n_snvs_pass"], s["n_indels_pass"]) == (10, 5)
    told = [w for w in s["diagnostics"]["warnings"] if "QUAL='*'" in w]
    assert len(told) == 1 and without in told[0] and "suppressed" not in told[0]


def test_many_clonal_bases_do_not_hide_rare_gaps(tmp_path):
    ref = genome(tmp_path / "r.fa", 5026, 120_000)
    old = inherited(ref)
    gone = [(10_000 * i, 5, 0.05) for i in range(1, 11)]
    clonal = [p for p in range(1300, 118_700, 180) if p not in old and all(abs(p - g[0]) > 100 for g in gone)][:600]
    normal = bam(tmp_path / "n.bam", ref, pairs(10, ref, 500, 119_500, 200, old))
    seen = []
    for name, more in (("few", {}), ("many", {p: (other(ref[p], 2), 0.45) for p in clonal})):
        tumor = bam(tmp_path / f"{name}.bam", ref, pairs(11, ref, 500, 119_500, 200, {**old, **more}, gone))
        call_somatic(tumor, str(tmp_path / "r.fa"), str(tmp_path / name), normal_bam=normal, threads=4)
        seen.append(sum(len(r) != len(a) and any(abs(p - g[0]) <= 10 for g in gone) for p, r, a, _ in records(tmp_path / name)))
    assert seen[0] > 0 and seen[1] >= seen[0] - 1, seen


@pytest.mark.parametrize("size", [60, 900, _LONGEST_GAP, _LONGEST_GAP + 1, 12_000])
@pytest.mark.parametrize("gained", [False, True])
def test_the_two_engines_divide_gained_and_lost_bases_alike(size, gained):
    """The scanner's call of an event counts exactly where the paired engine does not reach, whichever way it goes"""
    short, long = "A", "A" + "C" * size
    ref, alt = (short, long) if gained else (long, short)
    call = ("chr1", 1000, ref, alt, "PASS", 0.3, 60, 42, 18, 50, 0, 20.0, 0.99, 9, 9, 9, 9, 0, 0, True)
    kept = _merge_paired_calls([call], [], [], 1.0, {"chr1": 0})
    assert kept == ([call] if size > _LONGEST_GAP else [])
