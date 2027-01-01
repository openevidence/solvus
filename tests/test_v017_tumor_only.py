"""Tumor-only calling: long reads, lists of known variants that lack some, and lists that name their contigs otherwise."""
from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pysam
import pytest

import solvus
from solvus._io import CorruptInputError

pytestmark = pytest.mark.filterwarnings("ignore:Running SOLVUS in tumor-only mode")
BASES = np.frombuffer(b"ACGT", np.uint8)
CHROM = "chr20"


def _simulate(d: Path, *, read: int, coverage: int, megabases: float, purity: float, error: float, quality: int, seed: int, lost: bool = False) -> dict[str, dict[int, tuple[str, str]]]:
    """A diploid person on a random reference, with new alleles on one copy of the tumour's cells, every third in half of them. lost: those cells
    have the first copy alone."""
    rng = np.random.default_rng(seed)
    size = int(megabases * 1e6)
    ref = rng.integers(0, 4, size)
    at = rng.permutation(np.arange(1000, size - 1000, 9))
    n_het, n_hom, n_new = int(8e-4 * size), int(5e-4 * size), int(60 * megabases) if purity > 0 else 0
    het, hom, new = (np.sort(x) for x in np.split(at[: n_het + n_hom + n_new], [n_het, n_het + n_hom]))
    other = (ref + rng.integers(1, 4, size)) % 4
    copies = np.stack([ref, ref])
    copies[:, hom] = other[hom]
    copies[rng.integers(0, 2, n_het), het] = other[het]
    tumour = copies.copy()
    tumour[rng.integers(0, 2, n_new), new] = other[new]
    some = new[::3]
    with open(d / "ref.fa", "w") as f:
        f.write(f">{CHROM}\n{BASES[ref].tobytes().decode()}\n")
    pysam.faidx(str(d / "ref.fa"))
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": CHROM, "LN": size}]})
    n = int(size * coverage / read)
    with pysam.AlignmentFile(str(d / "t.bam"), "wb", header=header) as out:
        for i, start in enumerate(np.sort(rng.integers(0, size - read, n)).tolist()):
            copy, cancer = int(rng.integers(0, 2)), rng.random() < purity
            copy = 0 if lost and cancer else copy
            seq = (tumour if cancer else copies)[copy, start : start + read].copy()
            if cancer and rng.random() < 0.5:
                here = some[np.searchsorted(some, start) : np.searchsorted(some, start + read)]
                seq[here - start] = copies[copy, here]
            wrong = np.flatnonzero(rng.random(read) < error)
            seq[wrong] = (seq[wrong] + rng.integers(1, 4, wrong.size)) % 4
            q = np.full(read, quality, np.uint8)
            q[wrong] = np.where(rng.random(wrong.size) < 0.7, quality // 2, quality)
            a = pysam.AlignedSegment(header)
            a.query_name, a.flag = f"r{i}", 16 * int(rng.integers(0, 2))
            a.reference_id, a.reference_start, a.mapping_quality, a.cigartuples = 0, start, 60, [(0, read)]
            a.query_sequence = BASES[seq].tobytes().decode()
            a.query_qualities = pysam.qualitystring_to_array((q + 33).tobytes().decode())
            out.write(a)
    pysam.index(str(d / "t.bam"))
    name = "ACGT"
    return {k: {int(p): (name[ref[p]], name[other[p]]) for p in v} for k, v in (("inherited", np.concatenate([het, hom])), ("new", new))}


def _list(path: Path, known: dict[int, tuple[str, str]], keep: float, contig: str = CHROM, seed: int = 5) -> Path:
    rng = np.random.default_rng(seed)
    with open(path, "w") as f:
        f.write(f"##fileformat=VCFv4.2\n##contig=<ID={contig}>\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for p in sorted(known):
            if rng.random() < keep:
                f.write(f"{contig}\t{p + 1}\t.\t{known[p][0]}\t{known[p][1]}\t.\tPASS\tAF=0.3\n")
    return Path(pysam.tabix_index(str(path), preset="vcf", force=True))


def _passed(d: Path, out: str, listed: Path | None) -> set[int]:
    solvus.call_somatic(str(d / "t.bam"), str(d / "ref.fa"), str(d / out), germline_vcf=None if listed is None else str(listed), threads=4)
    with gzip.open(d / out / "somatic.vcf.gz", "rt") as f:
        return {int(c[1]) - 1 for c in (ln.split("\t") for ln in f if ln[0] != "#") if c[6] == "PASS"}


@pytest.mark.parametrize(("read", "error", "quality"), [(12_000, 3e-4, 38), (16_000, 6e-3, 26)])
def test_long_reads_alone_and_with_a_list(tmp_path: Path, read: int, error: float, quality: int) -> None:
    truth = _simulate(tmp_path, read=read, coverage=30, megabases=2, purity=0.6, error=error, quality=quality, seed=read)
    for name, keep in (("alone", None), ("listed", 0.98)):
        found = _passed(tmp_path, name, None if keep is None else _list(tmp_path / "known.vcf", truth["inherited"], keep))
        assert len(found & set(truth["new"])) >= 0.7 * len(truth["new"]), name
        assert len(found - set(truth["new"])) <= 0.1 * len(truth["new"]), name


def test_a_list_that_lacks_a_few_does_not_make_them_somatic(tmp_path: Path) -> None:
    truth = _simulate(tmp_path, read=1_000, coverage=60, megabases=3, purity=0.95, error=1e-3, quality=36, seed=7)
    kept = _passed(tmp_path, "all", _list(tmp_path / "all.vcf", truth["inherited"], 1.0))
    assert len(kept & set(truth["new"])) >= 0.8 * len(truth["new"])
    some = _passed(tmp_path, "some", _list(tmp_path / "some.vcf", truth["inherited"], 0.98))
    # The list lacks about 80. At this purity an unlisted heterozygous allele and a new one look alike, and the new ones are more
    assert len(some & set(truth["inherited"])) <= 0.15 * len(some)
    assert len(some & set(truth["new"])) >= len(truth["new"]) // 3


def test_where_a_copy_is_lost_inherited_alleles_are_not_new(tmp_path: Path) -> None:
    truth = _simulate(tmp_path, read=12_000, coverage=40, megabases=3, purity=1.0, error=3e-4, quality=38, seed=3, lost=True)
    assert len(_passed(tmp_path, "o", None) & set(truth["inherited"])) <= 0.01 * len(truth["inherited"])


def test_a_list_without_one_region_is_complete_elsewhere(tmp_path: Path) -> None:
    truth = _simulate(tmp_path, read=1_000, coverage=60, megabases=3, purity=0.95, error=1e-3, quality=36, seed=7)
    listed = _list(tmp_path / "k.vcf", {p: x for p, x in truth["inherited"].items() if p > 300_000}, 1.0)
    found = _passed(tmp_path, "o", listed)
    elsewhere = {p for p in truth["new"] if p > 400_000}
    assert len(found & elsewhere) >= 0.7 * len(elsewhere)
    assert len(found & set(truth["inherited"])) <= 25  # of several hundred in that region


def test_a_normal_alone_stays_empty_with_any_list(tmp_path: Path) -> None:
    truth = _simulate(tmp_path, read=1_000, coverage=60, megabases=1, purity=0, error=1e-3, quality=36, seed=9)
    for keep in (0.0, 0.5, 0.98, 1.0):
        assert not _passed(tmp_path, f"o{keep}", _list(tmp_path / f"k{keep}.vcf", truth["inherited"], keep)), keep


@pytest.mark.parametrize("which", ["germline_vcf", "pon_vcf"])
def test_contigs_named_otherwise_are_refused(tmp_path: Path, which: str) -> None:
    truth = _simulate(tmp_path, read=1_000, coverage=5, megabases=0.05, purity=0, error=1e-3, quality=36, seed=11)
    listed = _list(tmp_path / "k.vcf", truth["inherited"], 1.0, contig="20")
    with pytest.raises(CorruptInputError, match="No contig"):
        solvus.call_somatic(str(tmp_path / "t.bam"), str(tmp_path / "ref.fa"), str(tmp_path / "o"), threads=2, **{which: str(listed)})
