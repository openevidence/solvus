"""v0.14.0 regression guards: empty-contig invariance & thread-count determinism."""
import gzip
from pathlib import Path

import pysam
import solvus
from sequencer import sample, write


def _pass_calls(vcf_path: Path):
    calls = []
    with gzip.open(vcf_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if cols[6] == "PASS":
                calls.append((cols[0], int(cols[1]), cols[3], cols[4]))
    return calls


def _rewrite_bam_with_extra_contigs(src_bam: Path, dst_bam: Path, extra_contigs: list[tuple[str, int]]):
    with pysam.AlignmentFile(src_bam, "rb") as fin:
        hdr = fin.header.to_dict()
        sq = list(hdr.get("SQ", []))
        for name, length in extra_contigs:
            sq.append({"SN": name, "LN": length})
        hdr["SQ"] = sq
        with pysam.AlignmentFile(dst_bam, "wb", header=hdr) as fout:
            for rec in fin.fetch(until_eof=True):
                fout.write(rec)
    pysam.index(str(dst_bam))


def test_v014_extra_empty_contigs_bit_identical(tmp_path):
    """Appending zero-read extra contigs to FASTA & BAM headers must not shift calls."""
    s = sample(71, size=200_000, depth=(50, 50), snvs=25, gaps=15, share=0.35)
    t_bam, n_bam, ref = write(s, tmp_path, "base")

    out_a = tmp_path / "out_base"
    solvus.call_somatic(t_bam, ref, str(out_a), normal_bam=n_bam, threads=4)
    calls_a = _pass_calls(out_a / "somatic.vcf.gz")
    assert len(calls_a) >= 20

    ext_dir = tmp_path / "extra"
    ext_dir.mkdir()
    ext_ref = ext_dir / "ref.fa"
    extra = [(f"chrDecoy{i}", 50_000) for i in range(20)]
    with open(ref, "r") as fin, open(ext_ref, "w") as fout:
        fout.write(fin.read())
        for name, length in extra:
            fout.write(f">{name}\n" + ("ACGT" * (length // 4)) + "\n")
    pysam.faidx(str(ext_ref))
    ext_t = ext_dir / "t.bam"
    ext_n = ext_dir / "n.bam"
    _rewrite_bam_with_extra_contigs(Path(t_bam), ext_t, extra)
    _rewrite_bam_with_extra_contigs(Path(n_bam), ext_n, extra)

    out_b = tmp_path / "out_extra"
    solvus.call_somatic(str(ext_t), str(ext_ref), str(out_b), normal_bam=str(ext_n), threads=4)
    calls_b = _pass_calls(out_b / "somatic.vcf.gz")
    assert calls_a == calls_b, f"Extra empty contigs shifted PASS calls: {set(calls_a)^set(calls_b)}"


def test_v014_thread_count_determinism_long_reads(tmp_path):
    """Indel & SNV calls must be bit-identical between threads=1 and threads=4 on long reads."""
    s = sample(83, size=200_000, depth=(40, 40), snvs=20, gaps=20, share=0.35, long=3000, error=8e-3, stutter=0.25)
    t_bam, n_bam, ref = write(s, tmp_path, "lr")
    o1 = tmp_path / "t1"
    o4 = tmp_path / "t4"
    solvus.call_somatic(t_bam, ref, str(o1), normal_bam=n_bam, threads=1)
    solvus.call_somatic(t_bam, ref, str(o4), normal_bam=n_bam, threads=4)
    c1 = _pass_calls(o1 / "somatic.vcf.gz")
    c4 = _pass_calls(o4 / "somatic.vcf.gz")
    assert len(c1) >= 15
    assert c1 == c4, f"threads=1 vs threads=4 mismatch: {set(c1)^set(c4)}"
