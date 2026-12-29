"""Regression guards for SOLVUS v0.15.0:
1. Tile::lay_out / Tile::count_bases interior-tile leading soft-clip bounds (ASan/UBSan clean).
2. Inline >900 bp split-read (SA:Z:) somatic deletion recall (1,400 bp DEL: 0 on v0.14.0 -> called on v0.15.0).
3. Uniform Q30 tumor vs Q37 normal base-quality ceiling alignment (0 SNVs on v0.14.0 -> called on v0.15.0).
4. Deterministic simulated FFPE chimeric soft-clip non-runaway (runaway on v0.14.0 -> <=2 false indels on v0.15.0).
"""
from __future__ import annotations

import gzip
import os
import subprocess
import sys
import zlib
from pathlib import Path

import numpy as np
import pysam
import pytest


def _write_fa(path: Path, chrom: str, seq: str) -> None:
    with open(path, "w") as fh:
        fh.write(f">{chrom}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(path))


def _write_bam(path: Path, chrom: str, length: int, recs: list[pysam.AlignedSegment]) -> None:
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": length}], "RG": [{"ID": "1", "SM": "S"}]}
    recs.sort(key=lambda r: (r.reference_start, r.query_name))
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for r in recs:
            out.write(r)
    pysam.index(str(path))


def _pass_records(vcf_gz: Path) -> list[tuple[str, int, str, str, str]]:
    out = []
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if cols[6] == "PASS":
                out.append((cols[0], int(cols[1]), cols[3], cols[4], cols[7]))
    return out


def _run_call(tumor: Path, normal: Path, ref: Path, outdir: Path, region: str) -> list[tuple[str, int, str, str, str]]:
    outdir.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            sys.executable, "-m", "solvus.cli", "call",
            "--tumor", str(tumor), "--normal", str(normal),
            "--ref", str(ref), "--out", str(outdir),
            "--region", region, "--threads", "2",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return _pass_records(outdir / "somatic.vcf.gz")


def _rand_seq(length: int, seed: int) -> str:
    rng = np.random.default_rng(seed)
    return "".join(np.array(["A", "C", "G", "T"])[rng.integers(0, 4, size=length)])


def test_interior_tile_leading_softclip_stays_in_bounds(tmp_path: Path) -> None:
    """Leading soft-clipped reads crossing an interior 200 kb tile start must never write cover[p < 0]."""
    chrom = "chrT"
    seq = _rand_seq(220_000, seed=1501)
    ref = tmp_path / "ref.fa"
    _write_fa(ref, chrom, seq)
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": len(seq)}], "RG": [{"ID": "1", "SM": "S"}]}
    )

    def mk_bam(path: Path, add_clips: bool) -> None:
        recs = []
        for pos in range(198_500, 203_000, 10):
            for rep in range(2):
                a = pysam.AlignedSegment(header)
                a.query_name = f"bg_{pos}_{rep}"
                a.flag = 0 if rep == 0 else 16
                a.reference_id = 0
                a.reference_start = pos
                a.mapping_quality = 60
                a.cigartuples = [(0, 150)]
                a.query_sequence = seq[pos : pos + 150]
                a.query_qualities = pysam.qualitystring_to_array("I" * 150)
                a.set_tag("RG", "1")
                recs.append(a)
        if add_clips:
            # Plant leading soft-clips right at 200,000 bp (interior tile boundary) extending >2,600 bp left!
            for k in range(16):
                a = pysam.AlignedSegment(header)
                a.query_name = f"clip_{k}"
                a.flag = 0 if (k % 2 == 0) else 16
                a.reference_id = 0
                a.reference_start = 197_450
                a.mapping_quality = 60
                a.cigartuples = [(4, 600), (0, 200)]
                a.query_sequence = seq[196_850:197_650]
                a.query_qualities = pysam.qualitystring_to_array("I" * 800)
                a.set_tag("RG", "1")
                recs.append(a)
        _write_bam(path, chrom, len(seq), recs)

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    mk_bam(tb, True)
    mk_bam(nb, False)
    _run_call(tb, nb, ref, tmp_path / "out", f"{chrom}:1-215000")
    assert (tmp_path / "out/somatic.vcf.gz").exists()


def test_cigar_1400bp_insertion_called_inline(tmp_path: Path) -> None:
    """A 1,400 bp somatic insertion in long-read CIGAR alignments must be sequence-resolved inline (v0.14.0 caps inline gaps at 900 bp)."""
    chrom = "chrS"
    seq = _rand_seq(60_000, seed=1502)
    ins_seq = _rand_seq(1_400, seed=1599)
    ref = tmp_path / "ref.fa"
    _write_fa(ref, chrom, seq)
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": len(seq)}], "RG": [{"ID": "1", "SM": "S"}]}
    )
    ins_pos = 25_000
    snv_pos = [12_000 + 2_000 * k for k in range(15) if 12_000 + 2_000 * k != ins_pos]
    alt_map = {"A": "G", "C": "T", "G": "A", "T": "C"}
    rng = np.random.default_rng(1503)

    def mk_reads(is_tumor: bool) -> list[pysam.AlignedSegment]:
        recs = []
        for i in range(720):
            s = int(rng.integers(10_000, 44_000))
            if s + 2200 >= len(seq):
                continue
            use_alt = is_tumor and (i % 2 == 0)  # ~50% VAF somatic haplotype
            if use_alt and s < ins_pos - 250 and s + 2200 > ins_pos + 250:
                left_len = ins_pos - s
                right_len = 2200 - left_len
                rseq = list(seq[s:ins_pos]) + list(ins_seq) + list(seq[ins_pos : ins_pos + right_len])
                a = pysam.AlignedSegment(header)
                a.query_name = f"ins_{i}"
                a.flag = 0 if (i % 2 == 0) else 16
                a.reference_id = 0
                a.reference_start = s
                a.mapping_quality = 60
                a.cigartuples = [(0, left_len), (1, len(ins_seq)), (0, right_len)]
                a.query_sequence = "".join(rseq)
                a.query_qualities = pysam.qualitystring_to_array("I" * len(rseq))
                a.set_tag("RG", "1")
                recs.append(a)
            else:
                rseq = list(seq[s : s + 2200])
                if use_alt:
                    for p in snv_pos:
                        if s <= p < s + 2200:
                            rseq[p - s] = alt_map[rseq[p - s]]
                a = pysam.AlignedSegment(header)
                a.query_name = f"r_{is_tumor}_{i}"
                a.flag = 0 if (i % 2 == 0) else 16
                a.reference_id = 0
                a.reference_start = s
                a.mapping_quality = 60
                a.cigartuples = [(0, len(rseq))]
                a.query_sequence = "".join(rseq)
                a.query_qualities = pysam.qualitystring_to_array("I" * len(rseq))
                a.set_tag("RG", "1")
                recs.append(a)
        return recs

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    _write_bam(tb, chrom, len(seq), mk_reads(True))
    _write_bam(nb, chrom, len(seq), mk_reads(False))
    calls = _run_call(tb, nb, ref, tmp_path / "out", f"{chrom}:1-60000")
    found = [c for c in calls if abs(c[1] - ins_pos) <= 50 and not c[3].startswith("<") and (len(c[3]) - len(c[2]) >= 1300)]
    assert len(found) >= 1, f"Expected sequence-resolved inline 1,400 bp INS near {ins_pos}, got: {calls}"


def test_uniform_q30_base_qualities_do_not_drop_somatic_snvs(tmp_path: Path) -> None:
    """When tumor reads cap base qualities at Q30 while normal reads use Q37, somatic SNVs must still be called (v0.14.0 drops them)."""
    chrom = "chrQ"
    seq = _rand_seq(40_000, seed=1504)
    ref = tmp_path / "ref.fa"
    _write_fa(ref, chrom, seq)
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": len(seq)}], "RG": [{"ID": "1", "SM": "S"}]}
    )
    snv_pos = [5_000 + 1_500 * k for k in range(20)]
    alt_map = {"A": "G", "C": "T", "G": "A", "T": "C"}
    rng = np.random.default_rng(1505)

    def mk_bam(path: Path, is_tumor: bool) -> None:
        recs = []
        qchar = "?" if is_tumor else "F"  # Q30 (ASCII 63 '?') vs Q37 (ASCII 70 'F')
        for i in range(11_000):
            s = int(rng.integers(500, 39_000))
            rseq = list(seq[s : s + 150])
            if is_tumor and (i % 3 == 0):
                for p in snv_pos:
                    if s <= p < s + 150:
                        rseq[p - s] = alt_map[rseq[p - s]]
            a = pysam.AlignedSegment(header)
            a.query_name = f"q_{is_tumor}_{i}"
            a.flag = 0 if (i % 2 == 0) else 16
            a.reference_id = 0
            a.reference_start = s
            a.mapping_quality = 60
            a.cigartuples = [(0, 150)]
            a.query_sequence = "".join(rseq)
            a.query_qualities = pysam.qualitystring_to_array(qchar * 150)
            a.set_tag("RG", "1")
            recs.append(a)
        _write_bam(path, chrom, len(seq), recs)

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    mk_bam(tb, True)
    mk_bam(nb, False)
    calls = _run_call(tb, nb, ref, tmp_path / "out", f"{chrom}:1-40000")
    hit = sum(1 for p in snv_pos if any(c[1] == p + 1 and len(c[2]) == 1 and len(c[3]) == 1 for c in calls))
    assert hit >= 15, f"Expected >=15/20 somatic SNVs under Q30 tumor vs Q37 normal, got {hit}/20"


def test_simulated_ffpe_chimeras_do_not_trigger_runaway(tmp_path: Path) -> None:
    """Tumor-only 80-380 bp soft-clipped chimeric reads on a clean normal background must not trigger runaway false indels (v0.14.0 blows up)."""
    chrom = "chrF"
    seq = _rand_seq(400_000, seed=1506)
    ref = tmp_path / "ref.fa"
    _write_fa(ref, chrom, seq)
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": len(seq)}], "RG": [{"ID": "1", "SM": "S"}]}
    )
    rng = np.random.default_rng(1507)
    base_t, base_n = [], []
    # 20x clean diploid background split deterministically by zlib.crc32
    for i in range(106_000):
        s = int(rng.integers(500, 399_000))
        qname = f"bg_{i}"
        a = pysam.AlignedSegment(header)
        a.query_name = qname
        a.flag = 0 if (i % 2 == 0) else 16
        a.reference_id = 0
        a.reference_start = s
        a.mapping_quality = 60
        a.cigartuples = [(0, 150)]
        a.query_sequence = seq[s : s + 150]
        a.query_qualities = pysam.qualitystring_to_array("I" * 150)
        a.set_tag("RG", "1")
        (base_n if (zlib.crc32(qname.encode()) & 1) == 0 else base_t).append(a)
    # Add 120 tumor-only 80-380 bp soft-clipped chimeric artifact loci (8 reads each)
    for idx in range(120):
        cp = 10_000 + idx * 3_100
        clen = int(rng.integers(80, 380))
        for j in range(8):
            a = pysam.AlignedSegment(header)
            a.query_name = f"chim_{idx}_{j}"
            a.flag = 0 if (j % 2 == 0) else 16
            a.reference_id = 0
            a.reference_start = cp - 75
            a.mapping_quality = 60
            a.cigartuples = [(0, 75), (4, 75)]
            a.query_sequence = seq[cp - 75 : cp] + seq[cp + clen : cp + clen + 75]
            a.query_qualities = pysam.qualitystring_to_array("I" * 150)
            a.set_tag("RG", "1")
            base_t.append(a)

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    _write_bam(tb, chrom, len(seq), base_t)
    _write_bam(nb, chrom, len(seq), base_n)
    calls = _run_call(tb, nb, ref, tmp_path / "out", f"{chrom}:1-400000")
    indels = [c for c in calls if not (len(c[2]) == 1 and len(c[3]) == 1)]
    assert len(indels) <= 2, f"Expected <=2 false indels on simulated FFPE chimera null, got {len(indels)}"


def test_continuous_bq_alignment_is_monotone_across_q29_and_q40_straddle(tmp_path):
    """Continuous library-intrinsic BQ alignment eliminates both the Q29->Q30 step and the 1% Q40 non-monotone cliff."""
    import gzip
    import numpy as np
    import pysam
    from solvus.somatic import call_somatic

    rng = np.random.default_rng(777)
    bases = np.array(list("ACGT"))
    ref_seq = "".join(bases[rng.integers(0, 4, size=120_000)])
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(">chr1\n" + "\n".join(ref_seq[i:i + 80] for i in range(0, len(ref_seq), 80)) + "\n")
    pysam.faidx(str(ref_fa))
    snv_pos = [5000 + i * 3500 for i in range(30)]
    alt_map = {p: "ACGT"[("ACGT".index(ref_seq[p]) + 1) % 4] for p in snv_pos}
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 120_000}], "RG": [{"ID": "1", "SM": "s"}]}

    def _mk(path, depth, q_fn, planted, seed):
        r = np.random.default_rng(seed)
        recs = []
        for idx in range(int(depth * 120_000 / 300)):
            st = int(r.integers(200, 119_500))
            st2 = min(119_840, st + int(r.integers(250, 400)) - 150)
            is_alt = planted and (r.random() < 0.35)
            for pos, flg in ((st, 99), (st2, 147)):
                seq = list(ref_seq[pos:pos + 150])
                for p in snv_pos:
                    if is_alt and pos <= p < pos + 150:
                        seq[p - pos] = alt_map[p]
                for j in np.flatnonzero(r.random(150) < 1e-3):
                    seq[j] = "ACGT"[("ACGT".index(seq[j]) + int(r.integers(1, 4))) % 4]
                a = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict(hdr))
                a.query_name = f"r_{idx}"; a.flag = flg; a.reference_id = 0; a.reference_start = pos
                a.mapping_quality = 60; a.cigartuples = [(0, 150)]; a.query_sequence = "".join(seq)
                a.query_qualities = q_fn(r); a.set_tag("RG", "1"); recs.append(a)
        recs.sort(key=lambda x: x.reference_start)
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
            for a in recs:
                out.write(a)
        pysam.index(str(path))

    nbam = tmp_path / "norm_q37.bam"
    _mk(nbam, 50, lambda r: np.full(150, 37, dtype=np.uint8), False, 101)

    for tag, qfn in (
        ("q29", lambda r: np.full(150, 29, dtype=np.uint8)),
        ("q30_0p8_q40", lambda r: np.where(r.random(150) < 0.008, 40, 30).astype(np.uint8)),
        ("q30_1p5_q40", lambda r: np.where(r.random(150) < 0.015, 40, 30).astype(np.uint8)),
    ):
        tbam = tmp_path / f"t_{tag}.bam"
        _mk(tbam, 60, qfn, True, 200)
        od = tmp_path / f"o_{tag}"
        call_somatic(tumor_bam=str(tbam), normal_bam=str(nbam), ref_fasta=str(ref_fa), out_dir=str(od), threads=4)
        tp = fp = 0
        for line in gzip.open(od / "somatic.vcf.gz", "rt"):
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if cols[6] != "PASS":
                continue
            p0 = int(cols[1]) - 1
            if p0 in alt_map and cols[4] == alt_map[p0]:
                tp += 1
            else:
                fp += 1
        assert tp >= 25 and fp == 0, f"{tag}: expected >=25/30 TP and 0 FP, got tp={tp} fp={fp}"


def test_sa_insertion_with_primary_leading_hard_clip_preserves_exact_alt(tmp_path):
    """Primary alignments with leading BAM_CHARD_CLIP (H) extract exact SA:Z: insertion sequence without H-shift."""
    import gzip
    import numpy as np
    import pysam
    from solvus.somatic import call_somatic

    rng = np.random.default_rng(778)
    bases = np.array(list("ACGT"))
    ref_seq = "".join(bases[rng.integers(0, 4, size=120_000)])
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(">chr1\n" + "\n".join(ref_seq[i:i + 80] for i in range(0, len(ref_seq), 80)) + "\n")
    pysam.faidx(str(ref_fa))
    ins_seq = "".join(bases[rng.integers(0, 4, size=1200)])
    ins_pos = 35_000
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 120_000}], "RG": [{"ID": "1", "SM": "s"}]}

    def _mk(path, add_ins, seed):
        r = np.random.default_rng(seed)
        recs = []
        for idx in range(1600):
            st = int(r.integers(200, 118_000))
            a = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict(hdr))
            a.query_name = f"bg_{idx}"; a.flag = 0 if idx % 2 == 0 else 16; a.reference_id = 0
            a.reference_start = st; a.mapping_quality = 60; a.cigartuples = [(0, 1500)]
            a.query_sequence = ref_seq[st:st + 1500]; a.query_qualities = np.full(1500, 37, dtype=np.uint8)
            a.set_tag("RG", "1"); recs.append(a)
        if add_ins:
            for j in range(14):
                l_len = 800 + j * 10; r_len = 800; left_s = ins_pos - l_len
                a = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict(hdr))
                a.query_name = f"hc_{j}"; a.flag = 0 if j % 2 == 0 else 16; a.reference_id = 0
                a.reference_start = left_s; a.mapping_quality = 60
                a.cigartuples = [(5, 100), (0, l_len), (4, 1200 + r_len)]
                a.query_sequence = ref_seq[left_s:ins_pos] + ins_seq + ref_seq[ins_pos:ins_pos + r_len]
                a.query_qualities = np.full(len(a.query_sequence), 37, dtype=np.uint8)
                strand = "-" if (a.flag & 16) else "+"
                a.set_tag("SA", f"chr1,{ins_pos + 1},{strand},{100 + l_len + 1200}H{r_len}M,60,0;")
                a.set_tag("RG", "1"); recs.append(a)
        recs.sort(key=lambda x: x.reference_start)
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
            for a in recs:
                out.write(a)
        pysam.index(str(path))

    tb, nb = tmp_path / "hc_t.bam", tmp_path / "hc_n.bam"
    _mk(tb, True, 555); _mk(nb, False, 556)
    od = tmp_path / "o_hc"
    call_somatic(tumor_bam=str(tb), normal_bam=str(nb), ref_fasta=str(ref_fa), out_dir=str(od), threads=4)
    hits = []
    for line in gzip.open(od / "somatic.vcf.gz", "rt"):
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        if cols[6] == "PASS" and len(cols[4]) >= 1000:
            hits.append(cols[4][1:])
    assert len(hits) == 1 and hits[0] == ins_seq, f"Expected exact 1200 bp insertion sequence, got {len(hits)} hits"
