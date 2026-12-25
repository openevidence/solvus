"""SOLVUS v0.8.0 non-vacuous regression tests covering long-read continuity, allele-specific normal indel masking, continuous t_del_span, dispersion robustness, and scCNV empty-cell invariance."""
from __future__ import annotations

import gzip
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pytest
import solvus
from solvus import _core, _twin
from solvus.sccnv import call_sc_cnv


def test_v080_sccnv_diploid_null_diluted_cnloh_and_empty_cell_shuffle():
    """All-diploid alleles give 0/20 false runs, depth>=1 diluted CN-LOH is recalled, and empty-cell + sparse 0/1 row+SNP shuffles give 0/10 shifts."""
    gchr = np.repeat(np.array([f"chr{i}" for i in range(1, 23)]), 25)
    gpos = np.tile(np.arange(1, 26) * 100000, 22)
    achr = np.repeat(np.array([f"chr{i}" for i in range(1, 23)]), 40)

    fp_runs = 0
    for s in range(20):
        rng = np.random.default_rng(7000 + s)
        Xr = rng.poisson(2.0, size=(120, gchr.size)).astype(float)
        Xq = rng.poisson(2.0, size=(120, gchr.size)).astype(float)
        adp = rng.poisson(2.0, size=(120, achr.size)).astype(float)
        aalt = rng.binomial(adp.astype(int), 0.5).astype(float)
        if call_sc_cnv(Xq, Xr, gchr, gpos, allele_chr=achr, allele_dp=adp, allele_alt=aalt)["calls"]:
            fp_runs += 1
    assert fp_runs == 0, f"Diploid balanced-allele false runs: {fp_runs}/20"

    rng = np.random.default_rng(7100)
    Xr = rng.poisson(2.0, size=(120, gchr.size)).astype(float)
    Xq = rng.poisson(2.0, size=(120, gchr.size)).astype(float)
    adp = (1 + rng.poisson(1.5, size=(120, achr.size))).astype(float)
    aalt = rng.binomial(adp.astype(int), 0.5).astype(float)
    m_c1 = achr == "chr1"
    aalt[:36, m_c1] = rng.binomial(adp[:36, m_c1].astype(int), 0.90).astype(float)
    res_cn = call_sc_cnv(Xq, Xr, gchr, gpos, allele_chr=achr, allele_dp=adp, allele_alt=aalt)
    assert any(c["chrom"] == "chr1" and c["type"] == "cnloh" for c in res_cn["calls"])

    for s in range(10):
        rng_s = np.random.default_rng(7200 + s)
        Xr_s = rng_s.poisson(2.0, size=(120, gchr.size)).astype(float)
        Xq_s = rng_s.poisson(2.0, size=(120, gchr.size)).astype(float)
        adp_s = np.minimum(rng_s.poisson(0.1, size=(120, achr.size)), 1).astype(float)
        aalt_s = rng_s.binomial(adp_s.astype(int), 0.5).astype(float)
        aalt_s[:36, m_c1] = rng_s.binomial(adp_s[:36, m_c1].astype(int), 0.85).astype(float)
        Xq_s[-10:, :] = 0.0
        adp_s[-10:, :] = 0.0
        aalt_s[-10:, :] = 0.0
        r0 = call_sc_cnv(Xq_s, Xr_s, gchr, gpos, allele_chr=achr, allele_dp=adp_s, allele_alt=aalt_s)
        p_row = rng_s.permutation(120)
        p_snp = rng_s.permutation(achr.size)
        r1 = call_sc_cnv(
            Xq_s[p_row], Xr_s, gchr, gpos,
            allele_chr=achr[p_snp], allele_dp=adp_s[p_row][:, p_snp], allele_alt=aalt_s[p_row][:, p_snp],
        )
        assert r0["calls"] == r1["calls"], f"Seed {s}: call flip under empty-cell row+SNP shuffle"
        for c in r0["chrom_scores"]:
            assert r0["chrom_scores"][c]["posterior"] == pytest.approx(r1["chrom_scores"][c]["posterior"], abs=0.0)


def test_v080_continuous_t_del_span_and_twin_parity():
    """Continuous t_del_span matches C++ _core and Python _twin (<1e-10) and rejects spanning-deletion sites."""
    ch = {"eps_f1r2": [5e-4] * 12, "eps_f2r1": [5e-4] * 12, "kappa_sub": [800.0] * 12, "has_umi": False}
    base_lc = {
        "has_normal": True, "ref_idx": 0, "alt_idx": 1,
        "k_q3_f1r2": 2, "n_q3_f1r2": 4, "k_q3_f2r1": 2, "n_q3_f2r1": 4,
        "t_ss_alt": 4, "t_ss_ref": 4, "t_alt_f1r2": 2, "t_alt_f2r1": 2,
        "t_ref_f1r2": 2, "t_ref_f2r1": 2, "t_alt_fwd": 2, "t_alt_rev": 2,
        "t_ref_fwd": 2, "t_ref_rev": 2,
        "end_ref": [0, 0, 4], "end_alt": [0, 0, 4], "clip_ref": [0, 0, 4], "clip_alt": [0, 0, 4],
        "bq_ref": [0, 0, 4], "bq_alt": [0, 0, 4], "mq_ref": [0, 0, 4], "mq_alt": [0, 0, 4],
        "nm_ref": [0, 0, 4], "nm_alt": [0, 0, 4], "n_dp": 50, "n_alt": 0,
    }
    for is_ind in (False, True):
        for tds in (0, 20, 150):
            lc = {**base_lc, "is_indel": is_ind, "is_del": is_ind, "t_del_span": tds}
            c_sc = _core.score_somatic_locus(lc, ch)
            t_sc = _twin.score_somatic_locus(lc, ch)
            assert abs(c_sc[0] - t_sc[0]) < 1e-10
            assert abs(c_sc[1] - t_sc[1]) < 1e-10

    post_0 = _core.score_somatic_locus({**base_lc, "t_del_span": 0}, ch)[1]
    post_150 = _core.score_somatic_locus({**base_lc, "t_del_span": 150}, ch)[1]
    assert post_0 > 0.90, f"Expected clean site PASS (>0.90), got {post_0}"
    assert post_150 < 0.10, f"Expected spanning-deletion site rejected (<0.10), got {post_150}"


def _write_bam(path: Path, hdr: dict, recs: list, qual_ch: str = "I") -> None:
    import pysam
    unsorted = path.with_suffix(".u.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as f:
        for rec in recs:
            qn, st, s, cig, rev = rec[:5]
            qch = rec[5] if len(rec) > 5 else qual_ch
            a = pysam.AlignedSegment()
            a.query_name = qn
            a.query_sequence = s
            a.flag = 16 if rev else 0
            a.reference_id = 0
            a.reference_start = st
            a.mapping_quality = 60
            a.cigar = cig
            a.query_qualities = pysam.qualitystring_to_array(qch * len(s))
            f.write(a)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()


def _pass_loci(vcf_gz: Path) -> set[tuple[str, int, str, str]]:
    out = set()
    with gzip.open(vcf_gz, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[6] == "PASS":
                out.add((p[0], int(p[1]), p[3], p[4]))
    return out


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib required")
def test_v080_readlen_299_302_germline_del_and_cram_parity(tmp_path: Path):
    """Non-vacuous read-length continuity (299..302 bp) near a 50% het germline 15 bp deletion (v0.7.0 gets 0/10!) and BAM==CRAM parity."""
    import pysam
    rng = np.random.default_rng(4202)
    L = 220_000
    seq = "".join(rng.choice(list("ACGT"), L))
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": L}]}
    sites = [20_000 + i * 18_000 for i in range(10)]

    counts = []
    bam_set_300 = None
    for rl in (299, 300, 301, 302):
        rt, rn = [], []
        idx = 0
        for s in sites:
            alt_b = "A" if seq[s] != "A" else "C"
            dpos = s - 50
            st = dpos - 100
            right_len = rl - 100
            for k in range(50):
                if k % 2 == 0:
                    rs_n = seq[st:dpos] + seq[dpos + 15 : dpos + 15 + right_len]
                    rs_t = list(rs_n)
                    if k < 20:
                        rs_t[s - 15 - st] = alt_b
                    cig = ((0, 100), (2, 15), (0, right_len))
                    rn.append((f"N{idx}", st, rs_n, cig, (k // 2) % 2 == 1))
                    rt.append((f"T{idx}", st, "".join(rs_t), cig, (k // 2) % 2 == 1))
                else:
                    rn.append((f"N{idx}", st, seq[st : st + rl], ((0, rl),), (k // 2) % 2 == 1))
                    rt.append((f"T{idx}", st, seq[st : st + rl], ((0, rl),), (k // 2) % 2 == 1))
                idx += 1
        tb, nb = tmp_path / f"T_{rl}.bam", tmp_path / f"N_{rl}.bam"
        _write_bam(tb, hdr, rt)
        _write_bam(nb, hdr, rn)
        od = tmp_path / f"o_{rl}"
        solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), region="chr1:10000-210000", threads=2)
        pset = _pass_loci(od / "somatic.vcf.gz")
        counts.append(len(pset))
        if rl == 300:
            bam_set_300 = pset
            tc, nc = tmp_path / "T_300.cram", tmp_path / "N_300.cram"
            subprocess.run(["samtools", "view", "-C", "-T", str(fa), "-o", str(tc), str(tb)], check=True)
            subprocess.run(["samtools", "view", "-C", "-T", str(fa), "-o", str(nc), str(nb)], check=True)
            subprocess.run(["samtools", "index", str(tc)], check=True)
            subprocess.run(["samtools", "index", str(nc)], check=True)
            fa2 = tmp_path / "reloc_ref.fa"
            shutil.copy2(fa, fa2)
            pysam.faidx(str(fa2))
            od_c = tmp_path / "o_cram"
            solvus.call_somatic(str(tc), str(fa2), str(od_c), normal_bam=str(nc), region="chr1:10000-210000", threads=2)
            assert _pass_loci(od_c / "somatic.vcf.gz") == bam_set_300

    assert all(c >= 9 for c in counts), f"Germline-del SNVs dropped across 299..302 bp: {counts}"
    assert len(set(counts)) == 1, f"Discontinuity across 299..302 bp: {counts}"


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib required")
def test_v080_allele_specific_monotone_indel_mask_and_interval_edge(tmp_path: Path):
    """Allele-specific monotone normal indel masking and interval-edge invariance: normal 1 bp stutter never rescues 10 bp artifact, and left-edge germline del stays visible across 1 vs 16 intervals."""
    import pysam
    rng = np.random.default_rng(4203)
    L = 280_000
    seq = "".join(rng.choice(list("ACGT"), L))
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": L}]}

    sites12 = [20_000 + i * 18_000 for i in range(12)]
    for n_ndel in (0, 5, 6, 9):
        rt, rn = [], []
        idx = 0
        for s in sites12:
            st = s - 70
            for k in range(40):
                if k < 12:
                    rs = list(seq[st:s] + seq[s + 10 : st + 160])
                    for mo in (15, 25, 35, 45, 95, 110, 125):
                        rs[mo] = "A" if rs[mo] != "A" else "C"
                    rt.append((f"T{idx}", st, "".join(rs), ((0, 70), (2, 10), (0, 80)), k % 2 == 1))
                else:
                    rt.append((f"T{idx}", st, seq[st : st + 150], ((0, 150),), k % 2 == 1))
                if k < n_ndel:
                    rn.append((f"N{idx}", st, seq[st:s] + seq[s + 1 : st + 151], ((0, 70), (2, 1), (0, 80)), k % 2 == 1))
                else:
                    rn.append((f"N{idx}", st, seq[st : st + 150], ((0, 150),), k % 2 == 1))
                idx += 1
        tb, nb = tmp_path / f"b1T_{n_ndel}.bam", tmp_path / f"b1N_{n_ndel}.bam"
        _write_bam(tb, hdr, rt)
        _write_bam(nb, hdr, rn)
        od = tmp_path / f"o_b1_{n_ndel}"
        solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), region="chr1:10000-260000", threads=2)
        n_fp = len(_pass_loci(od / "somatic.vcf.gz"))
        assert n_fp == 0, f"Normal 1-bp stutter (n={n_ndel}) leaked {n_fp}/12 mismatched 10-bp artifacts!"

    sites15 = [20_000 + i * 14_000 for i in range(15)]
    rt, rn = [], []
    idx = 0
    for s in sites15:
        alt_b = "A" if seq[s] != "A" else "C"
        dpos = s - 60
        st = dpos - 60
        for k in range(50):
            if k % 2 == 0:
                rs_n = seq[st:dpos] + seq[dpos + 15 : st + 165]
                rs_t = list(rs_n)
                if k < 20:
                    rs_t[s - 15 - st] = alt_b
                rn.append((f"N{idx}", st, rs_n, ((0, 60), (2, 15), (0, 90)), (k // 2) % 2 == 1))
                rt.append((f"T{idx}", st, "".join(rs_t), ((0, 60), (2, 15), (0, 90)), (k // 2) % 2 == 1))
            else:
                rn.append((f"N{idx}", st, seq[st : st + 150], ((0, 150),), (k // 2) % 2 == 1))
                rt.append((f"T{idx}", st, seq[st : st + 150], ((0, 150),), (k // 2) % 2 == 1))
            idx += 1
    tb, nb = tmp_path / "m3T.bam", tmp_path / "m3N.bam"
    _write_bam(tb, hdr, rt)
    _write_bam(nb, hdr, rn)
    bed1 = tmp_path / "m3_1.bed"
    bed1.write_text("chr1\t10000\t240000\n")
    pts = [10_000] + [s - 10 for s in sites15] + [240_000]
    bed16 = tmp_path / "m3_16.bed"
    bed16.write_text("".join(f"chr1\t{pts[i]}\t{pts[i + 1]}\n" for i in range(len(pts) - 1)))
    o1, o16 = tmp_path / "o_m3_1", tmp_path / "o_m3_16"
    solvus.call_somatic(str(tb), str(fa), str(o1), normal_bam=str(nb), regions_bed=str(bed1), threads=2)
    solvus.call_somatic(str(tb), str(fa), str(o16), normal_bam=str(nb), regions_bed=str(bed16), threads=2)
    assert len(_pass_loci(o1 / "somatic.vcf.gz")) == 15
    assert _pass_loci(o1 / "somatic.vcf.gz") == _pass_loci(o16 / "somatic.vcf.gz")


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib required")
def test_v080_random_count_hypermutated_indel_dispersion_and_str_null(tmp_path: Path):
    """Non-vacuous random-count 300 deletions/Mb (25x, 15% VAF normal-only dispersion invariance) and 100 kb pure STR null."""
    import pysam
    rng = np.random.default_rng(4205)
    L = 1_050_000
    seq = "".join(rng.choice(list("ACGT"), L))
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": L}]}

    sites300 = [15_000 + i * 3_300 for i in range(300)]
    rt, rn = [], []
    idx = 0
    for s in sites300:
        st = s - 70
        n_alt = int(rng.binomial(25, 0.15))
        for k in range(25):
            if k < n_alt:
                rt.append((f"T{idx}", st, seq[st:s] + seq[s + 3 : st + 153], ((0, 70), (2, 3), (0, 80)), k % 2 == 1))
            else:
                rt.append((f"T{idx}", st, seq[st : st + 150], ((0, 150),), k % 2 == 1))
            rn.append((f"N{idx}", st, seq[st : st + 150], ((0, 150),), k % 2 == 1))
            idx += 1
    for pos in range(10_000, 1_010_000, 150):
        if any(abs(pos - s) < 160 for s in sites300):
            continue
        for k in range(16):
            rt.append((f"BT{idx}", pos, seq[pos : pos + 150], ((0, 150),), k % 2 == 1))
            rn.append((f"BN{idx}", pos, seq[pos : pos + 150], ((0, 150),), k % 2 == 1))
            idx += 1
    tb, nb = tmp_path / "h300T.bam", tmp_path / "h300N.bam"
    _write_bam(tb, hdr, rt)
    _write_bam(nb, hdr, rn)
    od_h = tmp_path / "o_h300"
    res_h = solvus.call_somatic(str(tb), str(fa), str(od_h), normal_bam=str(nb), region="chr1:10000-1010000", threads=4)
    n_called = len(_pass_loci(od_h / "somatic.vcf.gz"))
    assert n_called >= 110, f"Random-count 300/Mb 25x 15%-VAF indels collapsed: {n_called}/300"
    assert res_h["channel_summary"]["kappa_del"][0] >= 200.0, f"Tumor indels poisoned kappa_del: {res_h['channel_summary']['kappa_del'][0]}"

    str_seq = ("A" * 20 + "CA" * 15 + "CTG" * 10) * 1250
    fa_s = tmp_path / "str.fa"
    fa_s.write_text(f">chrS\n{str_seq}\n")
    pysam.faidx(str(fa_s))
    hdr_s = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chrS", "LN": len(str_seq)}]}
    rs_t, rs_n = [], []
    for pos in range(100, 99_000, 300):
        for k in range(12):
            rs_t.append((f"ST{pos}_{k}", pos, str_seq[pos : pos + 150], ((0, 150),), k % 2 == 1))
            rs_n.append((f"SN{pos}_{k}", pos, str_seq[pos : pos + 150], ((0, 150),), k % 2 == 1))
    ts, ns = tmp_path / "strT.bam", tmp_path / "strN.bam"
    _write_bam(ts, hdr_s, rs_t)
    _write_bam(ns, hdr_s, rs_n)
    od_s = tmp_path / "o_str"
    t0 = time.perf_counter()
    solvus.call_somatic(str(ts), str(fa_s), str(od_s), normal_bam=str(ns), region="chrS:1-100000", threads=2)
    assert time.perf_counter() - t0 < 30.0
    assert len(_pass_loci(od_s / "somatic.vcf.gz")) == 0
