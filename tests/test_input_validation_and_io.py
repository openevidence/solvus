"""Regression tests for Python input validation, stale .tbi cleanup, and pysam fallback safety."""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest

import solvus
from solvus import _io
from solvus.somatic import _scan_somatic_pysam

pytestmark = pytest.mark.filterwarnings("error")

IDX_POS1 = 1
IDX_F1R2 = 13
IDX_F2R1 = 14


def test_sccnv_rejects_negative_counts_and_alt_gt_dp():
    rng = np.random.default_rng(11)
    X_q = rng.poisson(10.0, size=(6, 12)).astype(np.float64)
    X_r = rng.poisson(10.0, size=(6, 12)).astype(np.float64)
    gchr = np.array(["chr1"] * 6 + ["chr2"] * 6)
    gpos = np.arange(12, dtype=np.float64) * 1000.0

    X_q_neg = X_q.copy()
    X_q_neg[0, 0] = -1.0
    with pytest.raises(ValueError, match="Negative"):
        solvus.call_sc_cnv(X_q_neg, X_r, gchr, gpos)

    X_r_neg = X_r.copy()
    X_r_neg[0, 0] = -0.5
    with pytest.raises(ValueError, match="Negative"):
        solvus.call_sc_cnv(X_q, X_r_neg, gchr, gpos)

    achr = np.array(["chr1", "chr2"])
    adp = np.full((6, 2), 20.0, dtype=np.float64)
    aalt = np.full((6, 2), 10.0, dtype=np.float64)

    adp_neg = adp.copy()
    adp_neg[1, 0] = -2.0
    with pytest.raises(ValueError, match="Negative"):
        solvus.call_sc_cnv(X_q, X_r, gchr, gpos, allele_chr=achr, allele_dp=adp_neg, allele_alt=aalt)

    aalt_neg = aalt.copy()
    aalt_neg[1, 0] = -1.0
    with pytest.raises(ValueError, match="Negative"):
        solvus.call_sc_cnv(X_q, X_r, gchr, gpos, allele_chr=achr, allele_dp=adp, allele_alt=aalt_neg)

    aalt_gt = aalt.copy()
    aalt_gt[0, 1] = 25.0
    with pytest.raises(ValueError, match="exceeds"):
        solvus.call_sc_cnv(X_q, X_r, gchr, gpos, allele_chr=achr, allele_dp=adp, allele_alt=aalt_gt)


def test_ploidy_rejects_nonfinite_index_and_invalid_weights():
    lrr = np.array([0.0, 0.3], dtype=np.float64)
    weights = np.array([10.0, 10.0], dtype=np.float64)
    snp_seg = np.array([0, 1], dtype=np.int64)
    snp_dp = np.array([40, 40], dtype=np.int32)
    snp_alt = np.array([20, 30], dtype=np.int32)

    with pytest.raises(ValueError, match="Non-finite"):
        solvus.infer_cnv_ploidy(lrr, weights, np.array([0.0, np.nan]), snp_dp, snp_alt, threads=1)
    with pytest.raises(ValueError, match="Non-finite"):
        solvus.infer_cnv_ploidy(
            lrr, weights, snp_seg, snp_dp, snp_alt,
            snp_ps=np.array([0.0, np.nan]), snp_phase=np.array([0, 0], dtype=np.int8), threads=1,
        )
    with pytest.raises(ValueError, match="Non-finite"):
        solvus.infer_cnv_ploidy(
            lrr, weights, snp_seg, snp_dp, snp_alt,
            snp_ps=np.array([0, 0], dtype=np.int64), snp_phase=np.array([0.0, np.inf]), threads=1,
        )
    with pytest.raises(ValueError, match="Non-finite"):
        solvus.infer_cnv_ploidy(
            lrr, weights, snp_seg, snp_dp, snp_alt,
            snv_seg=np.array([np.nan]), snv_dp_t=np.array([40]), snv_alt_t=np.array([10]), threads=1,
        )
    with pytest.raises(ValueError, match="Negative"):
        solvus.infer_cnv_ploidy(lrr, np.array([10.0, -5.0]), snp_seg, snp_dp, snp_alt, threads=1)
    with pytest.raises(ValueError, match="positive weight"):
        solvus.infer_cnv_ploidy(lrr, np.array([0.0, 0.0]), snp_seg, snp_dp, snp_alt, threads=1)


def test_write_vcf_gz_atomic_writes_bgzf_tbi_without_cli_and_preserves_gz_on_symlink_error(tmp_path: Path, monkeypatch):
    vcf_text_old = _io.build_vcf_v43([("chr1", 1000)], [])
    vcf_text_new = _io.build_vcf_v43([("chr1", 2000)], [])
    stale_tbi = tmp_path / "somatic.vcf.gz.tbi"
    stale_tbi.write_bytes(b"stale-index-bytes")

    monkeypatch.setattr(_io.shutil, "which", lambda _name: None)
    out_gz = _io.write_vcf_gz_atomic(tmp_path, vcf_text_old)
    assert out_gz.is_file()
    assert stale_tbi.is_file()
    assert stale_tbi.read_bytes() != b"stale-index-bytes"
    orig_gz_bytes = out_gz.read_bytes()
    assert orig_gz_bytes[:2] == b"\x1f\x8b" and (orig_gz_bytes[3] & 0x04) != 0 and orig_gz_bytes[12:14] == b"BC"

    stale_tbi.unlink()
    target = tmp_path / "victim.txt"
    target.write_text("keep", encoding="utf-8")
    stale_tbi.symlink_to(target)
    with pytest.raises(_io.UnsafeOutputError):
        _io.write_vcf_gz_atomic(tmp_path, vcf_text_new)
    assert target.read_text(encoding="utf-8") == "keep"
    assert out_gz.read_bytes() == orig_gz_bytes
    assert not list(tmp_path.glob(".somatic.vcf.gz.*.tmp*"))


def _build_pysam_pair(tmp_path: Path, t_spec, n_spec):
    pysam = pytest.importorskip("pysam")
    ref_seq = "ACGT" * 250  # 1000 bp; pos 200='A', pos 500='A'
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(f">chr1\n{ref_seq}\n", encoding="utf-8")
    pysam.faidx(str(ref_fa))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(ref_seq)}]}

    def write_one(path: Path, specs):
        with pysam.AlignmentFile(str(path), "wb", header=header) as bf:
            for name, start, seq, flag, mapq, qual in specs:
                a = pysam.AlignedSegment(bf.header)
                a.query_name = name
                a.reference_id = 0
                a.reference_start = start
                a.flag = flag
                a.mapping_quality = mapq
                if seq is None:
                    a.query_sequence = None
                    a.cigarstring = "50M"
                    a.query_qualities = None
                else:
                    a.query_sequence = seq
                    a.cigarstring = f"{len(seq)}M"
                    a.query_qualities = None if qual is None else pysam.qualitystring_to_array(chr(33 + qual) * len(seq))
                bf.write(a)
        s_bam = path.with_suffix(".sorted.bam")
        pysam.sort("-o", str(s_bam), str(path))
        s_bam.replace(path)
        pysam.index(str(path))

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    write_one(tb, t_spec(ref_seq))
    write_one(nb, n_spec(ref_seq))
    return str(tb), str(nb), str(ref_fa)


def _normal_ref_reads(ref_seq: str, loci=(200, 500)):
    out = []
    for loc in loci:
        s = loc - 25
        sub = ref_seq[s : s + 50]
        for i in range(30):
            out.append((f"n_{loc}_{i}", s, sub, (0x10 if i % 2 else 0), 60, 35))
    return out


def test_scan_somatic_pysam_handles_seq_star(tmp_path: Path):
    def t_spec(ref_seq: str):
        s = 175
        sub = ref_seq[s : s + 50]
        alt = sub[:25] + "G" + sub[26:]
        reads = [(f"ref_{i}", s, sub, (0x10 if i % 2 else 0), 60, 35) for i in range(20)]
        reads += [(f"alt_{i}", s, alt, (0x10 if i % 2 else 0), 60, 35) for i in range(10)]
        reads += [(f"star_{i}", s, None, 0, 60, None) for i in range(2)]
        return reads

    tb, nb, fa = _build_pysam_pair(tmp_path, t_spec, lambda r: _normal_ref_reads(r, (200,)))
    res = _scan_somatic_pysam(tb, nb, fa, [("chr1", 0, 1000, 0)])
    calls = {c[IDX_POS1]: c for c in res["calls"]}
    assert 201 in calls


def test_scan_somatic_pysam_single_end_f1r2_parity(tmp_path: Path):
    def t_spec(ref_seq: str):
        s = 175
        sub = ref_seq[s : s + 50]
        alt = sub[:25] + "G" + sub[26:]
        reads = [(f"ref_{i}", s, sub, (0x10 if i % 2 else 0), 60, 35) for i in range(20)]
        reads += [(f"alt_{i}", s, alt, (0x10 if i % 2 else 0), 60, 35) for i in range(10)]
        return reads

    tb, nb, fa = _build_pysam_pair(tmp_path, t_spec, lambda r: _normal_ref_reads(r, (200,)))
    res = _scan_somatic_pysam(tb, nb, fa, [("chr1", 0, 1000, 0)])
    calls = {c[IDX_POS1]: c for c in res["calls"]}
    assert 201 in calls
    assert calls[201][IDX_F1R2] == 5 and calls[201][IDX_F2R1] == 5


def test_scan_somatic_pysam_skips_qcfail_reads(tmp_path: Path):
    def t_spec(ref_seq: str):
        reads = []
        # Positive control at pos 200 (clean Q35 alt reads)
        s2 = 175
        sub2 = ref_seq[s2 : s2 + 50]
        alt2 = sub2[:25] + "G" + sub2[26:]
        reads += [(f"c_ref_{i}", s2, sub2, (0x10 if i % 2 else 0), 60, 35) for i in range(20)]
        reads += [(f"c_alt_{i}", s2, alt2, (0x10 if i % 2 else 0), 60, 35) for i in range(10)]
        # Target at pos 500 (same alt reads, but flagged QCFAIL 0x200)
        s5 = 475
        sub5 = ref_seq[s5 : s5 + 50]
        alt5 = sub5[:25] + "G" + sub5[26:]
        reads += [(f"q_ref_{i}", s5, sub5, (0x10 if i % 2 else 0), 60, 35) for i in range(20)]
        reads += [(f"q_alt_{i}", s5, alt5, (0x200 | (0x10 if i % 2 else 0)), 60, 35) for i in range(10)]
        return reads

    tb, nb, fa = _build_pysam_pair(tmp_path, t_spec, _normal_ref_reads)
    res = _scan_somatic_pysam(tb, nb, fa, [("chr1", 0, 1000, 0)])
    calls = {c[IDX_POS1]: c for c in res["calls"]}
    assert 201 in calls, "Positive control SNV without QCFAIL must be called"
    assert 501 not in calls, "QCFAIL alt reads must be skipped"


def test_scan_somatic_pysam_missing_qual_not_promoted_to_q30(tmp_path: Path):
    def t_spec(ref_seq: str):
        reads = []
        # Positive control at pos 200 (explicit Q35 alt reads)
        s2 = 175
        sub2 = ref_seq[s2 : s2 + 50]
        alt2 = sub2[:25] + "G" + sub2[26:]
        reads += [(f"c_ref_{i}", s2, sub2, (0x10 if i % 2 else 0), 60, 35) for i in range(20)]
        reads += [(f"c_alt_{i}", s2, alt2, (0x10 if i % 2 else 0), 60, 35) for i in range(10)]
        # Target at pos 500 (same alt reads, but QUAL='*')
        s5 = 475
        sub5 = ref_seq[s5 : s5 + 50]
        alt5 = sub5[:25] + "G" + sub5[26:]
        reads += [(f"m_ref_{i}", s5, sub5, (0x10 if i % 2 else 0), 60, 35) for i in range(20)]
        reads += [(f"m_alt_{i}", s5, alt5, (0x10 if i % 2 else 0), 60, None) for i in range(10)]
        return reads

    tb, nb, fa = _build_pysam_pair(tmp_path, t_spec, _normal_ref_reads)
    res = _scan_somatic_pysam(tb, nb, fa, [("chr1", 0, 1000, 0)])
    calls = {c[IDX_POS1]: c for c in res["calls"]}
    assert 201 in calls, "Positive control SNV with explicit Q35 must be called"
    assert 501 not in calls, "QUAL='*' alt reads must not receive phantom Q30"
