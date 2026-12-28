"""Unit, differential-twin, contract, security, and regression tests for SOLVUS v0.3.1."""
from __future__ import annotations

import gzip
import inspect
import json
import math
import os
import shutil as _shutil
import subprocess
import sys as _sys

_SOLVUS_CLI = [_shutil.which('solvus')] if _shutil.which('solvus') else [_sys.executable, '-m', 'solvus.cli']
from pathlib import Path

import numpy as np
import pytest

import solvus
from solvus import _core, _twin, ploidy as ploidy_mod

pytestmark = pytest.mark.filterwarnings("error")


def test_version_and_zero_knob_api():
    assert solvus.__version__ == "0.14.0"
    allowed = {
        "call_somatic": {
            "tumor_bam", "ref_fasta", "out_dir", "normal_bam", "region", "regions_bed",
            "phased_vcf", "germline_vcf", "pon_vcf", "threads", "device", "verbose",
        },
        "infer_cnv_ploidy": {
            "seg_lrr", "seg_weights", "snp_seg", "snp_dp_t", "snp_alt_t",
            "snp_ps", "snp_phase", "snv_seg", "snv_dp_t", "snv_alt_t", "threads",
        },
        "call_sc_cnv": {
            "X_query", "X_ref", "gene_chr", "gene_pos",
            "allele_chr", "allele_dp", "allele_alt", "ref_clusters", "threads",
        },
    }
    for name, ok_params in allowed.items():
        sig = inspect.signature(getattr(solvus, name))
        for pn, p in sig.parameters.items():
            assert p.kind not in (inspect.Parameter.VAR_POSITIONAL, inspect.Parameter.VAR_KEYWORD)
            assert pn in ok_params, f"Unexpected parameter {pn} on solvus.{name}"


def test_twin_parity_all_kernels_and_negative_ps():
    rng = np.random.default_rng(7)
    extremes = [(0, 0, 1.0, 1.0), (0, 100, 1e-6, 100.0), (100, 100, 1.0, 1e-6),
                (5, 10000, 0.01, 1000.0), (1, 100000, 1e-4, 1e4)]
    for _ in range(120):
        n = int(rng.integers(0, 5000))
        k = int(rng.integers(0, n + 1)) if n > 0 else 0
        extremes.append((k, n, float(10.0 ** rng.uniform(-5, 4)), float(10.0 ** rng.uniform(-5, 4))))
    for k, n, a, b in extremes:
        vt = float(_twin.log_betabinom(k, n, a, b))
        vc = float(_core.log_betabinom(k, n, a, b))
        assert math.isfinite(vt) and math.isfinite(vc)
        assert abs(vt - vc) / max(1.0, abs(vt)) <= 1e-10

    # Regression: negative PS sentinels must remain unphased (not masked to +2^31-1)
    dp_p = np.array([40, 40, 40, 40], dtype=np.int32)
    alt_p = np.array([35, 5, 35, 5], dtype=np.int32)
    ph_p = np.zeros(4, dtype=np.int8)
    v_neg = float(_core.phased_baf_loglik(alt_p, dp_p, np.full(4, -1, dtype=np.int64), ph_p, 0.85, 0.01, 0.0))
    v_zero = float(_core.phased_baf_loglik(alt_p, dp_p, np.zeros(4, dtype=np.int64), ph_p, 0.85, 0.01, 0.0))
    v_tw = float(_twin.phased_baf_loglik(alt_p, dp_p, np.full(4, -1, dtype=np.int64), ph_p, 0.85, 0.01, 0.0))
    assert math.isclose(v_neg, v_zero, rel_tol=1e-12, abs_tol=1e-12)
    assert math.isclose(v_neg, v_tw, rel_tol=1e-11, abs_tol=1e-11)
    # Regression: 64-bit PS > 2^31-1 must not truncate in _twin
    ps_big = np.full(4, 3_000_000_000, dtype=np.int64)
    assert math.isclose(float(_core.phased_baf_loglik(alt_p, dp_p, ps_big, ph_p, 0.85, 0.01, 0.0)), float(_twin.phased_baf_loglik(alt_p, dp_p, ps_big, ph_p, 0.85, 0.01, 0.0)), rel_tol=1e-11)

    # Regression: score_somatic_locus twin parity with custom pi_som_indel, vaf_alpha, vaf_beta
    lc = {
        "is_indel": True, "has_normal": True, "t_ss_ref": 40, "t_ss_alt": 5,
        "k_q3_f1r2": 3, "n_q3_f1r2": 23, "k_q3_f2r1": 2, "n_q3_f2r1": 22,
        "t_alt_f1r2": 3, "t_alt_f2r1": 2, "t_ref_f1r2": 20, "t_ref_f2r1": 20,
        "t_alt_fwd": 3, "t_alt_rev": 2, "t_ref_fwd": 20, "t_ref_rev": 20,
        "end_ref": [0, 0, 40], "end_alt": [0, 0, 5], "clip_ref": [0, 0, 40], "clip_alt": [0, 0, 5],
        "bq_ref": [0, 0, 40], "bq_alt": [0, 0, 5], "mq_ref": [0, 0, 40], "mq_alt": [0, 0, 5],
        "nm_ref": [0, 0, 40], "nm_alt": [0, 0, 5], "n_dp": 40, "n_alt": 0,
    }
    ch = {"pi_som": 1e-4, "pi_som_indel": 2e-5, "vaf_alpha": 1.2, "vaf_beta": 6.5}
    sc_c = _core.score_somatic_locus(lc, ch)
    sc_t = _twin.score_somatic_locus(lc, ch)
    assert math.isclose(sc_c[1], sc_t[1], rel_tol=1e-10, abs_tol=1e-12)


def test_ploidy_pure_python_fallback_no_core():
    orig = ploidy_mod._core
    ploidy_mod._core = None
    try:
        res = ploidy_mod.infer_cnv_ploidy(
            np.zeros(4), np.ones(4),
            np.repeat(np.arange(4, dtype=np.int32), 20),
            np.full(80, 30, dtype=np.int32),
            np.full(80, 15, dtype=np.int32),
        )
        assert res["purity"] == 0.0 and res["ploidy"] == 2.0
    finally:
        ploidy_mod._core = orig


def test_cli_exit_codes_nonfinite_and_pickle_rejection(tmp_path: Path):
    # Missing .fai and .bai -> exit 2
    fa = tmp_path / "r.fa"
    fa.write_text(">chr1\n" + "ACGT" * 10 + "\n")
    tb = tmp_path / "t.bam"
    tb.write_bytes(b"\x1f\x8b\x08\x04" + b"\x00" * 24)
    assert subprocess.run([_SOLVUS_CLI[0]] + _SOLVUS_CLI[1:] + ["call", "--tumor", str(tmp_path / "none.bam"), "--ref", str(fa), "--out", str(tmp_path / "o0")], capture_output=True).returncode == 2
    assert subprocess.run([_SOLVUS_CLI[0]] + _SOLVUS_CLI[1:] + ["call", "--tumor", str(tb), "--ref", str(fa), "--out", str(tmp_path / "o1")], capture_output=True).returncode == 2
    (tmp_path / "r.fa.fai").write_text("chr1\t40\t6\t40\t41\n")
    assert subprocess.run([_SOLVUS_CLI[0]] + _SOLVUS_CLI[1:] + ["call", "--tumor", str(tb), "--ref", str(fa), "--out", str(tmp_path / "o2")], capture_output=True).returncode == 2

    # Symlink refusal -> exit 4 without modifying victim
    victim = tmp_path / "victim.txt"
    victim.write_text("SAFE")
    so = tmp_path / "sym_out"
    so.mkdir()
    os.symlink(victim, so / "summary.json")
    assert subprocess.run([_SOLVUS_CLI[0]] + _SOLVUS_CLI[1:] + ["call", "--tumor", str(tb), "--ref", str(fa), "--out", str(so)], capture_output=True).returncode == 4
    assert victim.read_text() == "SAFE"

    # Non-finite input -> exit 3
    nan_npz = tmp_path / "nan.npz"
    np.savez(nan_npz, seg_lrr=np.array([0.0, np.nan]), seg_weights=np.ones(2),
             snp_seg=np.zeros(0, dtype=np.int32), snp_dp_t=np.zeros(0, dtype=np.int32), snp_alt_t=np.zeros(0, dtype=np.int32))
    assert subprocess.run([_SOLVUS_CLI[0]] + _SOLVUS_CLI[1:] + ["ploidy", "--input", str(nan_npz), "--out", str(tmp_path / "p.json")], capture_output=True).returncode == 3

    with pytest.raises(ValueError):
        solvus.call_sc_cnv(np.array([[1.0, np.nan]]), np.ones((2, 2)), np.array(["chr1", "chr2"]), np.array([1, 2]))
    with pytest.raises(ValueError):
        solvus.infer_cnv_ploidy([0.0], [1.0], [0], [np.nan], [0])
    with pytest.raises(ValueError):
        solvus.call_sc_cnv(np.ones((2, 2)), np.ones((2, 2)), np.array(["chr1", "chr2"]), np.array([1, 2]), allele_chr=np.array(["chr1"]), allele_dp=np.array([[np.nan], [1.0]]), allele_alt=np.array([[0], [0]]))

    # Crafted pickled NPZ -> refused (allow_pickle=False), never executes payload
    evil_npz = tmp_path / "evil.npz"
    np.savez(evil_npz, X_query=np.array([{"a": 1}], dtype=object), X_ref=np.ones((2, 2)),
             gene_chr=np.array(["chr1", "chr2"]), gene_pos=np.array([1, 2]))
    assert subprocess.run([_SOLVUS_CLI[0]] + _SOLVUS_CLI[1:] + ["sccnv", "--input", str(evil_npz), "--out", str(tmp_path / "s.json")], capture_output=True).returncode != 0


def test_gauge_invariance_diploid_null_and_loh_free_wgd():
    # Exact algebraic additive-normal gauge symmetry
    rho = 0.40
    rho_p = rho / (1.0 - rho)
    states = [(2, 0), (2, 1), (2, 2), (3, 0), (1, 1)]
    psi = np.mean([a + b for a, b in states])
    dg = (1 - rho) * 2 + rho * psi
    dg_p = (1 - rho_p) * 2 + rho_p * (psi + 2.0)
    for na, nb in states:
        ds = (1 - rho) * 2 + rho * (na + nb)
        ds_p = (1 - rho_p) * 2 + rho_p * (na + nb + 2)
        assert math.isclose(ds / dg, ds_p / dg_p, rel_tol=1e-12)
        assert math.isclose(((1 - rho) + rho * na) / ds, ((1 - rho_p) + rho_p * (na + 1)) / ds_p, rel_tol=1e-12)
        assert math.isclose(rho / ds, rho_p / ds_p, rel_tol=1e-12)

    # Pure diploid null
    rng = np.random.default_rng(11)
    S = 30
    lrr = rng.normal(0.0, 0.015, size=S)
    snp_seg = np.repeat(np.arange(S, dtype=np.int32), 200)
    dp = rng.poisson(40, size=snp_seg.size).astype(np.int32)
    alt = rng.binomial(dp, 0.5).astype(np.int32)
    res_null = solvus.infer_cnv_ploidy(lrr, np.full(S, 10.0), snp_seg, dp, alt)
    assert res_null["purity"] == 0.0 and res_null["ploidy"] == 2.0 and res_null["is_wgd"] is False and res_null["n_clones"] == 1

    # Regression: LOH-free WGD resolved via m=n_maj/m=1 SNV multiplicity (no hard gauge veto!)
    r = np.random.default_rng(123)
    w_states = [(2, 2)] * 20 + [(3, 2)] * 12 + [(2, 1)] * 8
    nt = np.array([a + b for a, b in w_states])
    pl_t = float(nt.mean())
    rho_t = 0.60
    lrr_w = np.log2(((1 - rho_t) * 2 + rho_t * nt) / ((1 - rho_t) * 2 + rho_t * pl_t)) + r.normal(0, 0.02, len(w_states))
    ss = np.repeat(np.arange(len(w_states), dtype=np.int32), 400)
    nA = np.array([w_states[s][0] for s in ss]); nB = np.array([w_states[s][1] for s in ss])
    hap = r.integers(0, 2, ss.size)
    p = ((1 - rho_t) + rho_t * np.where(hap == 0, nA, nB)) / ((1 - rho_t) * 2 + rho_t * (nA + nB))
    dp_w = r.poisson(50, ss.size).astype(np.int32); alt_w = r.binomial(dp_w, p).astype(np.int32)
    vs = r.integers(0, len(w_states), 600).astype(np.int32)
    vdp = r.poisson(60, 600).astype(np.int32)
    vm = np.array([w_states[s][0] if r.random() < 0.5 else 1 for s in vs])
    valt = r.binomial(vdp, (rho_t * vm) / ((1 - rho_t) * 2 + rho_t * nt[vs])).astype(np.int32)
    rw = solvus.infer_cnv_ploidy(lrr_w, np.full(len(w_states), 10.0), ss, dp_w, alt_w, snv_seg=vs, snv_dp_t=vdp, snv_alt_t=valt)
    assert abs(rw["purity"] - rho_t) < 0.03 and abs(rw["ploidy"] - pl_t) < 0.05 and rw["is_wgd"] is True


def test_sccnv_null_focal_spike_immunity_and_cnloh():
    rng = np.random.default_rng(101)
    n_ref, n_q, n_chr, g_per = 300, 300, 12, 120
    G = n_chr * g_per
    gchr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], g_per)
    gpos = np.tile(np.arange(1, g_per + 1, dtype=np.int64) * 10_000, n_chr)
    base_mu = rng.uniform(0.3, 4.0, size=G)
    Xr = rng.poisson(base_mu, size=(n_ref, G)).astype(np.float32)
    Xq = rng.poisson(base_mu, size=(n_q, G)).astype(np.float32)
    Xq[:, 5 * g_per + 10 : 5 * g_per + 20] = rng.poisson(base_mu[5 * g_per + 10 : 5 * g_per + 20] * 20.0, size=(n_q, 10))
    assert len(solvus.call_sc_cnv(Xq, Xr, gchr, gpos)["calls"]) == 0
    assert len(solvus.call_sc_cnv(Xq[rng.permutation(n_q)], Xr, gchr, gpos)["calls"]) == 0

    Xq_c = Xq.copy()
    Xq_c[150:, 2 * g_per : 3 * g_per] = rng.poisson(base_mu[2 * g_per : 3 * g_per] * 1.8, size=(150, g_per))
    achr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], 80)
    adp = rng.poisson(0.25, size=(n_q, n_chr * 80)).astype(np.int32)
    pa = np.full_like(adp, 0.5, dtype=np.float64)
    pa[150:, achr == "chr7"] = 0.99
    aalt = rng.binomial(adp, pa).astype(np.int32)
    rc = solvus.call_sc_cnv(Xq_c, Xr, gchr, gpos, allele_chr=achr, allele_dp=adp, allele_alt=aalt)
    found = {(c["chrom"], c["type"]) for c in rc["calls"]}
    assert ("chr3", "gain") in found and ("chr7", "cnloh") in found and rc["diagnostics"]["converged"] is True


def test_phased_vcf_loader(tmp_path: Path):
    from solvus.somatic import _load_phased_vcf
    pv = tmp_path / "ph.vcf"
    pv.write_text(
        "##fileformat=VCFv4.3\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:PS\t1|0:100\n"
        "chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT:PS\t0|1:100\n"
        "chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT:PS\t0/1:.\n"
    )
    m = _load_phased_vcf(str(pv))
    assert m[("chr1", 99)] == (100, 0) and m[("chr1", 199)] == (100, 1) and ("chr1", 299) not in m


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_mini_bam_end_to_end_65bp_del_and_truncated_bam(tmp_path: Path):
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(55)
    L = 30_000
    sl = list(rng.choice(list("ACGT"), size=L))
    sl[5000] = "A"; sl[9000] = "C"; sl[13000] = "G"; sl[20000] = "T"
    seq = "".join(sl)
    fa = tmp_path / "mini.fa"
    fa.write_text(f">chrM\n{seq}\n")
    (tmp_path / "mini.fa.fai").write_text(f"chrM\t{L}\t6\t{L}\t{L+1}\n")

    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrM", "LN": L}]})
    def mk_bam(path: Path, is_tum: bool):
        reads = []
        for si, (pos0, alt, kind) in enumerate([(5000, "G", "true"), (9000, "T", "oxog"), (13000, "T", "germ"), (20000, "DEL65", "del65")]):
            for ri in range(80):
                st = pos0 - 60
                f1 = (ri % 2 == 0)
                r1 = ((ri // 2) % 2 == 0)
                cigar = [(0, 180)]
                rs = list(seq[st : st + 180])
                if kind == "true" and is_tum and ri < 24:
                    rs[60] = alt
                elif kind == "oxog" and is_tum and ri < 20:
                    rs[60] = alt; f1 = True
                elif kind == "germ" and ri < 40:
                    rs[60] = alt
                elif kind == "del65" and is_tum and ri < 28:
                    rs = list(seq[st : st + 61]) + list(seq[st + 61 + 65 : st + 61 + 65 + 119])
                    cigar = [(0, 61), (2, 65), (0, 119)]
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"s{si}_r{ri}"
                a.reference_id = 0
                a.reference_start = st
                a.query_sequence = "".join(rs)
                a.query_qualities = pysam.qualitystring_to_array("D" * len(rs))
                a.mapping_quality = 60
                a.cigar = cigar
                is_rev = (not r1) if f1 else r1
                a.flag = 0x1 | 0x2 | (0x10 if is_rev else 0x20) | (0x40 if r1 else 0x80)
                reads.append(a)
        reads.sort(key=lambda x: x.reference_start)
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
            for r in reads:
                out.write(r)
        pysam.index(str(path))

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    mk_bam(tb, True); mk_bam(nb, False)
    o1, o4 = tmp_path / "o1", tmp_path / "o4"
    s1 = solvus.call_somatic(str(tb), str(fa), str(o1), normal_bam=str(nb), region="chrM:1-30000", threads=1)
    s4 = solvus.call_somatic(str(tb), str(fa), str(o4), normal_bam=str(nb), region="chrM:1-30000", threads=4)
    assert json.dumps(s1, sort_keys=True) == json.dumps(s4, sort_keys=True)
    assert 200.0 <= s1["channel_summary"]["mean_kappa_sub"] <= 25000.0
    v1 = gzip.open(o1 / "somatic.vcf.gz", "rb").read()
    assert v1 == gzip.open(o4 / "somatic.vcf.gz", "rb").read()
    passes = [ln.split("\t") for ln in v1.decode().splitlines() if not ln.startswith("#") and ln.split("\t")[6] == "PASS"]
    assert any(int(p[1]) == 5001 and p[3] == "A" and p[4] == "G" for p in passes)
    assert not any(int(p[1]) == 9001 for p in passes)
    assert not any(int(p[1]) == 13001 for p in passes)
    # Regression: 65 bp deletion must be collected and called
    assert any(abs(int(p[1]) - 20001) <= 2 and len(p[3]) - len(p[4]) == 65 for p in passes)

    # Regression: truncated BAM must exit 3 (not silently emit partial calls)
    trunc = tmp_path / "trunc.bam"
    raw = tb.read_bytes()
    trunc.write_bytes(raw[: len(raw) // 2])
    (tmp_path / "trunc.bam.bai").write_bytes((tmp_path / "t.bam.bai").read_bytes())
    assert subprocess.run([_SOLVUS_CLI[0]] + _SOLVUS_CLI[1:] + ["call", "--tumor", str(trunc), "--ref", str(fa), "--region", "chrM:1-30000", "--out", str(tmp_path / "ot")], capture_output=True).returncode == 3


def test_twin_parity_v020_grid_and_eb_priors():
    rng = np.random.default_rng(2026)
    for _ in range(250):
        is_indel = bool(rng.random() < 0.3)
        has_normal = bool(rng.random() < 0.85)
        use_grid = bool(rng.random() < 0.75)
        n_q = rng.integers(0, 8, size=3).tolist()
        k_q = [int(rng.integers(0, n + 1)) for n in n_q]
        n_f1_g = rng.integers(0, 12, size=9).tolist() if use_grid else [0] * 9
        k_f1_g = [int(rng.integers(0, n + 1)) for n in n_f1_g] if use_grid else [0] * 9
        n_f2_g = rng.integers(0, 12, size=9).tolist() if use_grid else [0] * 9
        k_f2_g = [int(rng.integers(0, n + 1)) for n in n_f2_g] if use_grid else [0] * 9
        nf1 = sum(n_f1_g) if use_grid else int(rng.integers(0, 35))
        kf1 = sum(k_f1_g) if use_grid else int(rng.integers(0, nf1 + 1))
        nf2 = sum(n_f2_g) if use_grid else int(rng.integers(0, 35))
        kf2 = sum(k_f2_g) if use_grid else int(rng.integers(0, nf2 + 1))
        t_ss_alt = sum(k_q) + kf1 + kf2
        t_ss_ref = sum(n_q) + nf1 + nf2 - t_ss_alt
        ndup = int(rng.integers(0, 8)) if rng.random() < 0.25 else 0
        kdup = int(rng.integers(0, ndup + 1))
        ndp = int(rng.integers(0, 80)) if has_normal else 0
        nalt = int(rng.integers(0, min(ndp, 10) + 1)) if has_normal else 0
        lc = {
            "is_indel": is_indel, "is_del": bool(rng.random() < 0.5), "has_normal": has_normal,
            "ref_idx": int(rng.integers(0, 4)), "alt_idx": int(rng.integers(0, 4)), "rep_bin": int(rng.integers(0, 4)),
            "k_q": k_q, "n_q": n_q, "k_q3_f1r2": kf1, "n_q3_f1r2": nf1, "k_q3_f2r1": kf2, "n_q3_f2r1": nf2,
            "k_q3_f1_g": k_f1_g, "n_q3_f1_g": n_f1_g, "k_q3_f2_g": k_f2_g, "n_q3_f2_g": n_f2_g,
            "t_ss_ref": t_ss_ref, "t_ss_alt": t_ss_alt, "t_other_alt": int(rng.integers(0, 4)),
            "t_alt_f1r2": kf1, "t_alt_f2r1": kf2, "t_ref_f1r2": nf1 - kf1, "t_ref_f2r1": nf2 - kf2,
            "t_alt_fwd": t_ss_alt // 2, "t_alt_rev": t_ss_alt - t_ss_alt // 2,
            "t_ref_fwd": t_ss_ref // 2, "t_ref_rev": t_ss_ref - t_ss_ref // 2,
            "end_ref": rng.integers(0, 20, 3).tolist(), "end_alt": rng.integers(0, 5, 3).tolist(),
            "clip_ref": rng.integers(0, 20, 3).tolist(), "clip_alt": rng.integers(0, 5, 3).tolist(),
            "bq_ref": rng.integers(0, 20, 3).tolist(), "bq_alt": rng.integers(0, 5, 3).tolist(),
            "mq_ref": rng.integers(0, 20, 3).tolist(), "mq_alt": rng.integers(0, 5, 3).tolist(),
            "nm_ref": rng.integers(0, 20, 3).tolist(), "nm_alt": rng.integers(0, 5, 3).tolist(),
            "t_n_dup": ndup, "t_k_dup": kdup, "t_k_disc": int(rng.integers(0, 3)), "t_n_dup_tot": ndup + 3,
            "n_dp": ndp, "n_alt": nalt, "n_nearby_indel": nalt + int(rng.integers(0, 3)),
        }
        ch = {
            "eps_f1r2": (10.0 ** rng.uniform(-5, -2, 12)).tolist(),
            "eps_f2r1": (10.0 ** rng.uniform(-5, -2, 12)).tolist(),
            "kappa_sub": (10.0 ** rng.uniform(2, 4.5, 12)).tolist(),
            "eps_n": (10.0 ** rng.uniform(-4.5, -2, 12)).tolist(),
            "kappa_n": (10.0 ** rng.uniform(2, 4.3, 12)).tolist(),
            "log_prior_orient_f1r2": rng.uniform(-17, -9, 12).tolist(),
            "log_prior_orient_f2r1": rng.uniform(-17, -9, 12).tolist(),
            "end_err_mult": [float(rng.uniform(1.0, 12.0)), float(rng.uniform(1.0, 4.0)), 1.0],
            "bq_err_mult": [float(rng.uniform(1.0, 20.0)), float(rng.uniform(0.5, 5.0)), float(rng.uniform(0.3, 1.0))],
            "eps_q20": float(10.0 ** rng.uniform(-3.7, -1.5)),
            "tin_fraction": float(rng.uniform(0.0, 0.1)) if rng.random() < 0.3 else 0.0,
            "pi_som": float(10.0 ** rng.uniform(-6.5, -3.0)),
            "pi_som_indel": float(10.0 ** rng.uniform(-6.5, -4.0)),
            "pi_art_base": float(10.0 ** rng.uniform(-8, -6)),
            "pi_art_orient": float(10.0 ** rng.uniform(-7, -4)),
            "pi_art_strand": float(10.0 ** rng.uniform(-7, -4)),
            "pi_art_end": float(10.0 ** rng.uniform(-7, -4)),
            "pi_art_shared": float(10.0 ** rng.uniform(-7, -3.5)),
            "pi_art_shared_indel": float(10.0 ** rng.uniform(-7, -5)),
            "vaf_alpha": float(rng.uniform(0.4, 8.0)),
            "vaf_beta": float(rng.uniform(0.8, 40.0)),
        }
        sc = _core.score_somatic_locus(lc, ch)
        st = _twin.score_somatic_locus(lc, ch)
        for a, b in zip(sc, st):
            if math.isinf(a) and math.isinf(b) and a == b:
                continue
            assert math.isfinite(a) and math.isfinite(b)
            scale = max(1.0, abs(b), abs(st[2]) if math.isfinite(st[2]) else 1.0, abs(st[3]) if math.isfinite(st[3]) else 1.0)
            assert abs(a - b) / scale <= 1e-10


def test_empty_segments_rejects_nan_snps_and_adaptive_pelt():
    with pytest.raises(ValueError):
        solvus.infer_cnv_ploidy([], [], [0], [np.nan], [0])
    # Adaptive 2-channel PELT on diploid null vs sharp focal gain
    rng = np.random.default_rng(77)
    n = 120
    chrs = np.array(["chr1"] * n)
    starts = np.arange(n, dtype=np.int64) * 100_000
    ends = starts + 100_000
    s_bin = np.repeat(np.arange(n, dtype=np.int32), 50)
    dp = rng.poisson(40, s_bin.size).astype(np.int32)
    alt_null = rng.binomial(dp, 0.5).astype(np.int32)
    lrr_null = rng.normal(0.0, 0.08, n)
    segs_null = ploidy_mod.segment_bins_joint(chrs, starts, lrr_null, s_bin, dp, alt_null, end=ends)
    assert len(segs_null) == 1
    lrr_gain = lrr_null.copy()
    lrr_gain[40:48] += 0.90
    segs_gain = ploidy_mod.segment_bins_joint(chrs, starts, lrr_gain, s_bin, dp, alt_null, end=ends)
    bps = sorted({int(s[1]) for s in segs_gain} | {int(s[2]) for s in segs_gain})
    assert 4_000_000 in bps and 4_800_000 in bps


# --- Added in v0.3.0 (SNV calibration and BMA) ---
def test_v030_chunk_robust_kappa_q10_normal_and_bma_stability(tmp_path: Path):
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(3030)
    # 400 kb -> 4 deterministic 100 kb calibration chunks; inject 1 heavily noisy normal chunk
    # and confirm Student-t4 IRLS keeps mean_kappa_sub high and 1t == 4t byte-identical.
    L = 400_000
    # Avoid long homopolymers so rep_bin == 0 across interior bases
    bases = np.array(list("ACGT"))
    seq_arr = rng.integers(0, 4, size=L)
    for i in range(2, L):
        if seq_arr[i] == seq_arr[i - 1] and seq_arr[i] == seq_arr[i - 2]:
            seq_arr[i] = (seq_arr[i] + 1) % 4
    seq_arr[50_000] = 0  # A -> G somatic with a single Q8 normal alt error
    seq_arr[150_000] = 0  # A -> G site with a single Q20 normal alt read
    seq = "".join(bases[seq_arr])
    fa = tmp_path / "r400.fa"
    fa.write_text(f">chrS\n{seq}\n")
    (tmp_path / "r400.fa.fai").write_text(f"chrS\t{L}\t6\t{L}\t{L+1}\n")
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrS", "LN": L}]})

    def tile_chunk(reads, start0, depth, err_rate, hot_every, tag_prefix):
        rlen = 120
        step = 40
        for pos in range(start0, start0 + 8_000, step):
            for ri in range(depth):
                rs = list(seq[pos : pos + rlen])
                if hot_every > 0:
                    for off in range(15, rlen - 15):
                        g = pos + off
                        if g % hot_every == 0 and ri < 3:
                            rs[off] = "T" if rs[off] != "T" else "C"
                elif err_rate > 0 and rng.random() < err_rate * 20:
                    off = int(rng.integers(15, rlen - 15))
                    rs[off] = "T" if rs[off] != "T" else "C"
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"{tag_prefix}_{pos}_{ri}"
                a.reference_id = 0
                a.reference_start = pos
                a.query_sequence = "".join(rs)
                a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                a.mapping_quality = 60
                a.cigar = [(0, rlen)]
                r1 = (ri % 2 == 0)
                a.flag = 0x1 | 0x2 | (0x40 if r1 else (0x80 | 0x10))
                reads.append(a)

    def add_locus(reads, pos0, n_ref, n_alt, alt_bq, tag):
        rlen = 120
        st = pos0 - 60
        for ri in range(n_ref + n_alt):
            rs = list(seq[st : st + rlen])
            qs = [40] * rlen
            if ri < n_alt:
                rs[60] = "G"
                qs[60] = alt_bq
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"{tag}_{ri}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = "".join(rs)
            a.query_qualities = pysam.qualitystring_to_array("".join(chr(33 + q) for q in qs))
            a.mapping_quality = 60
            a.cigar = [(0, rlen)]
            f1 = (ri % 2 == 0)
            r1 = ((ri // 2) % 2 == 0)
            is_rev = (not r1) if f1 else r1
            a.flag = 0x1 | 0x2 | (0x10 if is_rev else 0x20) | (0x40 if r1 else 0x80)
            reads.append(a)

    t_reads, n_reads = [], []
    # 3 clean chunks (0, 100k, 200k) + 1 heavily corrupted pericentromere-like outlier chunk (300k)
    for ci, cs0 in enumerate((10_000, 110_000, 210_000, 310_000)):
        tile_chunk(t_reads, cs0, 12, 0.0, 0, f"tc{ci}")
        tile_chunk(n_reads, cs0, 12, 0.0, 120 if ci == 3 else 0, f"nc{ci}")
    add_locus(t_reads, 50_000, 35, 6, 37, "tl1")
    add_locus(n_reads, 50_000, 35, 1, 8, "nl1")    # single Q8 normal alt error (< kMinNormalSnvBq = 10)
    add_locus(t_reads, 150_000, 35, 6, 37, "tl2")
    add_locus(n_reads, 150_000, 35, 1, 25, "nl2")   # single Q25 normal alt read (>= 10)

    def write_bam(path: Path, reads):
        reads.sort(key=lambda x: x.reference_start)
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
            for r in reads:
                out.write(r)
        pysam.index(str(path))

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    write_bam(tb, t_reads)
    write_bam(nb, n_reads)
    o1, o4 = tmp_path / "o1", tmp_path / "o4"
    s1 = solvus.call_somatic(str(tb), str(fa), str(o1), normal_bam=str(nb), region="chrS:1-400000", threads=1)
    s4 = solvus.call_somatic(str(tb), str(fa), str(o4), normal_bam=str(nb), region="chrS:1-400000", threads=4)
    assert json.dumps(s1, sort_keys=True) == json.dumps(s4, sort_keys=True)
    v1 = gzip.open(o1 / "somatic.vcf.gz", "rb").read()
    assert v1 == gzip.open(o4 / "somatic.vcf.gz", "rb").read()
    # Chunk-robust kappa_sub must not collapse to the 200 floor from 1 outlier chunk out of 4
    assert s1["channel_summary"]["mean_kappa_sub"] > 2000.0
    # Sparse candidate set must not collapse the BMA VAF prior into a sharp spike
    assert s1["channel_summary"]["vaf_alpha"] + s1["channel_summary"]["vaf_beta"] < 15.0
    # Q8 normal alt is excluded from NAD; Q25 normal alt is counted as NAD=1
    rec_map = {}
    for ln in v1.decode().splitlines():
        if ln.startswith("#"):
            continue
        p = ln.split("\t")
        info = dict(kv.split("=", 1) for kv in p[7].split(";") if "=" in kv)
        rec_map[int(p[1])] = (p[6], int(info["NAD"]))
    assert rec_map[50_001][1] == 0
    if 150_001 in rec_map:
        assert rec_map[150_001][1] == 1


# --- Added in v0.3.0 (indel dispersion and structural deletions) ---
def test_twin_parity_v030_indels_500_loci():
    """500-locus differential parity between C++20 and pure-Python _twin for symmetric indel scoring."""
    rng = np.random.default_rng(20260301)
    ch = {
        "eps_f1r2": rng.uniform(2.5e-5, 2e-3, 12).tolist(),
        "eps_f2r1": rng.uniform(2.5e-5, 2e-3, 12).tolist(),
        "kappa_sub": rng.uniform(400.0, 12000.0, 12).tolist(),
        "eps_n": rng.uniform(1e-4, 2e-3, 12).tolist(),
        "kappa_n": rng.uniform(300.0, 8000.0, 12).tolist(),
        "rep_snv_mult": [1.0, 2.2, 7.5, 22.0],
        "rep_snv_kappa": [2500.0, 1800.0, 420.0, 15.0],
        "eps_ins": [2e-6, 8e-6, 6e-5, 3e-4],
        "eps_del": [5e-6, 2e-5, 1e-4, 4e-4],
        "eps_ins_long": [2e-6, 4e-6, 2e-5, 1.5e-4],
        "eps_del_long": [2e-6, 6e-6, 3e-5, 2e-4],
        "eps_ins_n": [5e-5, 5e-5, 8e-5, 3e-4],
        "eps_del_n": [5e-5, 5e-5, 1.2e-4, 4e-4],
        "kappa_ins": [900.0, 220.0, 180.0, 12.0],
        "kappa_del": [2400.0, 650.0, 140.0, 9.0],
        "end_err_mult": [4.0, 1.5, 1.0],
        "bq_err_mult": [2.0, 1.0, 0.5],
        "eps_q20": 4e-4,
        "pi_som": 2e-5,
        "pi_som_indel": 8e-6,
        "pi_art_shared": 1e-6,
        "pi_art_shared_indel": 7e-7,
        "vaf_alpha": 2.1,
        "vaf_beta": 18.0,
        "tin_fraction": 0.02,
    }
    max_rel = 0.0
    for i in range(500):
        is_ind = bool(i % 4 != 0)
        n_q = rng.integers(0, 15, 3).tolist()
        k_q = [int(rng.integers(0, x + 1)) for x in n_q]
        if i % 2 == 0:
            n_f1g = rng.integers(0, 6, 9).tolist()
            k_f1g = [int(rng.integers(0, x + 1)) for x in n_f1g]
            n_f2g = rng.integers(0, 6, 9).tolist()
            k_f2g = [int(rng.integers(0, x + 1)) for x in n_f2g]
            nf1, kf1 = sum(n_f1g), sum(k_f1g)
            nf2, kf2 = sum(n_f2g), sum(k_f2g)
        else:
            n_f1g = k_f1g = n_f2g = k_f2g = [0] * 9
            nf1 = int(rng.integers(0, 40)); kf1 = int(rng.integers(0, nf1 + 1))
            nf2 = int(rng.integers(0, 40)); kf2 = int(rng.integers(0, nf2 + 1))
        ta = sum(k_q) + kf1 + kf2
        td = sum(n_q) + nf1 + nf2
        if ta == 0:
            kf1 += 1; nf1 += 1; ta += 1; td += 1
            if sum(n_f1g) == nf1 - 1 and nf1 > 1:
                n_f1g[8] += 1; k_f1g[8] += 1
        tr = td - ta
        ndp = int(rng.integers(0, 80))
        nalt = int(rng.integers(0, ndp + 1)) if ndp > 0 else 0
        # Exercise n_nearby_indel > n_alt and > n_dp (must not break shared-artifact likelihood)
        n_near = int(rng.integers(0, ndp + 50)) if is_ind else 0
        ref_i = int(rng.integers(0, 4))
        alt_i = (ref_i + int(rng.integers(1, 4))) % 4
        c = {
            "is_indel": is_ind,
            "is_del": bool(rng.integers(0, 2)),
            "has_normal": bool(i % 5 != 0),
            "ref_idx": ref_i, "alt_idx": alt_i,
            "rep_bin": int(rng.integers(0, 4)),
            "indel_len": int(rng.choice([1, 2, 5, 30, 600, 1500])) if is_ind else 1,
            "k_q": k_q, "n_q": n_q,
            "k_q3_f1r2": kf1, "n_q3_f1r2": nf1,
            "k_q3_f2r1": kf2, "n_q3_f2r1": nf2,
            "k_q3_f1_g": k_f1g, "n_q3_f1_g": n_f1g,
            "k_q3_f2_g": k_f2g, "n_q3_f2_g": n_f2g,
            "t_ss_ref": tr, "t_ss_alt": ta, "t_other_alt": int(rng.integers(0, 3)),
            "t_alt_f1r2": kf1, "t_alt_f2r1": ta - kf1,
            "t_ref_f1r2": max(0, nf1 - kf1), "t_ref_f2r1": max(0, tr - (nf1 - kf1)),
            "t_alt_fwd": ta // 2, "t_alt_rev": ta - ta // 2,
            "t_ref_fwd": tr // 2, "t_ref_rev": tr - tr // 2,
            "end_ref": [1, 2, max(0, tr - 3)], "end_alt": [0, 0, ta],
            "clip_ref": [0, 1, max(0, tr - 1)], "clip_alt": [0, 0, ta],
            "bq_ref": [0, 1, max(0, tr - 1)], "bq_alt": [0, 0, ta],
            "mq_ref": [0, 0, tr], "mq_alt": [0, 0, ta],
            "nm_ref": [0, 0, tr], "nm_alt": [0, 0, ta],
            "n_dp": ndp, "n_alt": nalt, "n_nearby_indel": n_near,
        }
        vc = _core.score_somatic_locus(c, ch)
        vt = _twin.score_somatic_locus(c, ch)
        for a, b in zip(vc, vt):
            assert math.isfinite(a) == math.isfinite(b)
            if math.isfinite(a):
                max_rel = max(max_rel, abs(a - b) / max(1.0, abs(b)))
    assert max_rel <= 1e-9, f"twin mismatch: {max_rel:.3e}"


def test_h_art_shared_ignores_nearby_germline_indel():
    """A high-VAF unrelated nearby normal indel must not suppress H_art_shared when c.n_alt matches tumor VAF."""
    ch = {
        "eps_del": [2e-6, 3e-6, 2e-5, 2e-4],
        "eps_del_long": [2e-6, 2e-6, 1.5e-5, 2e-4],
        "eps_del_n": [5e-5, 5e-5, 5e-5, 4e-4],
        "kappa_del": [5000.0, 1000.0, 300.0, 200.0],
        "pi_som_indel": 1e-6,
        "pi_art_shared_indel": 2e-6,
        "vaf_alpha": 1.4,
        "vaf_beta": 24.0,
    }
    c = {
        "is_indel": True, "is_del": True, "has_normal": True, "rep_bin": 3, "indel_len": 2,
        "k_q3_f1r2": 4, "n_q3_f1r2": 110, "k_q3_f2r1": 3, "n_q3_f2r1": 111,
        "t_ss_ref": 214, "t_ss_alt": 7,
        "t_alt_f1r2": 4, "t_alt_f2r1": 3, "t_ref_f1r2": 106, "t_ref_f2r1": 108,
        "t_alt_fwd": 3, "t_alt_rev": 4, "t_ref_fwd": 107, "t_ref_rev": 107,
        "end_ref": [0, 0, 214], "end_alt": [0, 0, 7],
        "clip_ref": [0, 0, 214], "clip_alt": [0, 0, 7],
        "bq_ref": [0, 0, 214], "bq_alt": [0, 0, 7],
        "mq_ref": [0, 0, 214], "mq_alt": [0, 0, 7],
        "nm_ref": [0, 0, 214], "nm_alt": [0, 0, 7],
        "n_dp": 262, "n_alt": 9, "n_nearby_indel": 159,
    }
    _, post, *_ = _core.score_somatic_locus(c, ch)
    assert post < 0.01


def test_rtbb_synthetic_recovery():
    """Verify exact 2- and 3-component RT-BB MAP recover dispersion kappa under germline + shared hotspots."""
    rng = np.random.default_rng(77)
    n_sites = 400_000
    depth = 60
    pi_g = 5.6e-5
    for true_mu, true_kap in [(5e-4, 25.0), (2e-4, 250.0), (1e-4, 2500.0)]:
        u = rng.random(n_sites)
        is_g = u < pi_g
        p = rng.beta(true_kap * true_mu, true_kap * (1.0 - true_mu), n_sites)
        p[is_g] = 0.5
        k = rng.binomial(depth, p)
        h = [[int((k == j).sum()) for j in range(4)]]
        mu_hat, kap_hat = _core.fit_rtbb_map(h, [n_sites * depth], [n_sites], pi_g, 1e-4, 150.0)
        assert 0.5 * true_kap <= kap_hat <= 2.0 * true_kap, (true_kap, kap_hat, mu_hat)

    # 3-component RT-BB with injected shared-hotspot component BB(0.8, 3.0) must not collapse high kappa
    true_mu, true_kap, true_ps = 3e-5, 2000.0, 5e-4
    n3 = 600_000
    u = rng.random(n3)
    p = rng.beta(true_kap * true_mu, true_kap * (1.0 - true_mu), n3)
    m_g = u < pi_g
    m_s = (u >= pi_g) & (u < pi_g + true_ps)
    p[m_g] = 0.5
    p[m_s] = rng.beta(0.8, 3.0, int(m_s.sum()))
    k = rng.binomial(depth, p)
    h3 = [[int((k == j).sum()) for j in range(6)]]
    mu3, kap3, ps3 = _core.fit_rtbb3_map(h3, [n3 * depth], [n3], pi_g, 5e-5, 200.0)
    assert kap3 >= 800.0, (true_kap, kap3, mu3, ps3)
    assert 0.25 * true_ps <= ps3 <= 4.0 * true_ps


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_rtbb_loh_invariance_and_sa_structural_del(tmp_path: Path):
    """Normal-only repeat-bin RT-BB is bit-invariant to tumor LOH, and SA+discordant calls >250 bp DELs."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(91)
    L = 40_000
    seq = "".join(rng.choice(list("ACGT"), size=L))
    fa = tmp_path / "sv.fa"
    fa.write_text(f">chrS\n{seq}\n")
    (tmp_path / "sv.fa.fai").write_text(f"chrS\t{L}\t6\t{L}\t{L+1}\n")
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrS", "LN": L}]})

    def add_sv_del(reads, tag, pos0, dlen, n_sa, n_dp):
        # Delete seq[pos0+1 : pos0+1+dlen]; anchor is pos0 (pos1 = pos0 + 1)
        bp1_end = pos0 + 1
        bp2_start = pos0 + 1 + dlen
        for i in range(n_sa):
            left_len = 60 + (i * 5) % 45
            right_len = 150 - left_len
            rs = bp1_end - left_len
            qseq = seq[rs:bp1_end] + seq[bp2_start:bp2_start + right_len]
            rev = (i % 2 == 1)
            st_ch = "-" if rev else "+"
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"sa_{tag}_{i}"
            a.reference_id = 0; a.reference_start = rs
            a.query_sequence = qseq
            a.query_qualities = pysam.qualitystring_to_array("I" * 150)
            a.mapping_quality = 60
            a.cigar = [(0, left_len), (4, right_len)]
            a.flag = 0x1 | (0x10 if rev else 0) | 0x40
            a.set_tag("NM", 0); a.set_tag("AS", left_len); a.set_tag("XS", 0)
            a.set_tag("SA", f"chrS,{bp2_start + 1},{st_ch},{left_len}S{right_len}M,60,0;")
            reads.append(a)
        for i in range(n_dp):
            r1s = pos0 - 250 - (i * 7) % 60
            r2s = bp2_start + 40 + (i * 11) % 60
            tlen = (r2s + 150) - r1s
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"dp_{tag}_{i}"
            a.reference_id = 0; a.reference_start = r1s
            a.next_reference_id = 0; a.next_reference_start = r2s
            a.template_length = tlen
            a.query_sequence = seq[r1s:r1s + 150]
            a.query_qualities = pysam.qualitystring_to_array("I" * 150)
            a.mapping_quality = 60; a.cigar = [(0, 150)]
            a.flag = 0x1 | 0x20 | (0x40 if i % 2 == 0 else 0x80)
            a.set_tag("NM", 0); a.set_tag("AS", 150); a.set_tag("XS", 0)
            reads.append(a)

    def mk_bam(path: Path, is_tum: bool, loh: bool):
        reads = []
        # Uniform proper-pair background (400 bp insert) around the 3 test loci + calibration span
        for i in range(6000):
            r1s = 500 + (i * 5) % (L - 1000)
            r2s = r1s + 250
            for is_r2, st in ((False, r1s), (True, r2s)):
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"bg_{i}"
                a.reference_id = 0; a.reference_start = st
                a.next_reference_id = 0; a.next_reference_start = r1s if is_r2 else r2s
                a.template_length = -400 if is_r2 else 400
                qs = list(seq[st:st + 150])
                if is_tum and loh and (st % 200 == 0):
                    # Inject heavy allele-fraction shift simulating tumor LOH/somatic load
                    qs[75] = "A" if qs[75] != "A" else "G"
                a.query_sequence = "".join(qs)
                a.query_qualities = pysam.qualitystring_to_array("I" * 150)
                a.mapping_quality = 60; a.cigar = [(0, 150)]
                f1_pair = (i % 2 == 0)
                is_read2 = is_r2 if f1_pair else (not is_r2)
                a.flag = 0x1 | 0x2 | (0x10 if is_r2 else 0x20) | (0x80 if is_read2 else 0x40)
                reads.append(a)
        if is_tum:
            add_sv_del(reads, "som600", 10000, 600, 16, 12)
            # Single-molecule chimeric SA (R1 + R2 sharing the same QNAME) must collapse to 1 and not call
            for r2f in (0x40, 0x80):
                a = pysam.AlignedSegment(hdr)
                a.query_name = "chim_single_mol"
                a.reference_id = 0; a.reference_start = 29920
                a.query_sequence = seq[29920:30001] + seq[30501:30570]
                a.query_qualities = pysam.qualitystring_to_array("I" * 150)
                a.mapping_quality = 60; a.cigar = [(0, 81), (4, 69)]
                a.flag = 0x1 | r2f
                a.set_tag("NM", 0); a.set_tag("AS", 81); a.set_tag("XS", 0)
                a.set_tag("SA", "chrS,30502,+,81S69M,60,0;")
                reads.append(a)
        # Germline 450 bp DEL in both tumor and normal
        add_sv_del(reads, "germ450", 20000, 450, 16, 12)
        reads.sort(key=lambda x: x.reference_start)
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
            for r in reads:
                out.write(r)
        pysam.index(str(path))

    nb = tmp_path / "n.bam"; tb0 = tmp_path / "t0.bam"; tb1 = tmp_path / "t1.bam"
    mk_bam(nb, False, False); mk_bam(tb0, True, False); mk_bam(tb1, True, True)
    sr0 = _core.scan_somatic_htslib(str(tb0), str(nb), str(fa), [("chrS", 0, L, 0)], 1)
    sr1 = _core.scan_somatic_htslib(str(tb1), str(nb), str(fa), [("chrS", 0, L, 0)], 1)
    for k in ("kappa_sub", "rep_snv_kappa", "kappa_ins", "kappa_del", "isize_median", "isize_sigma"):
        assert sr0["channel"][k] == sr1["channel"][k], f"{k} changed under tumor LOH"
    o1, o4 = tmp_path / "o1", tmp_path / "o4"
    solvus.call_somatic(str(tb0), str(fa), str(o1), normal_bam=str(nb), region=f"chrS:1-{L}", threads=1)
    solvus.call_somatic(str(tb0), str(fa), str(o4), normal_bam=str(nb), region=f"chrS:1-{L}", threads=4)
    v1 = gzip.open(o1 / "somatic.vcf.gz", "rb").read()
    assert v1 == gzip.open(o4 / "somatic.vcf.gz", "rb").read()
    passes = [ln.split("\t") for ln in v1.decode().splitlines() if not ln.startswith("#") and ln.split("\t")[6] == "PASS"]
    assert len(passes) == 1, passes
    assert abs(int(passes[0][1]) - 10001) <= 10 and len(passes[0][3]) - len(passes[0][4]) == 600


# --- Added in v0.3.0 (hierarchical CNV and clonal CCF) ---
def test_v030_hierarchical_ploidy_jitter_null_and_k3_wgd():
    rng = np.random.default_rng(2027)

    # 1. Subclonal segment-level BAF jitter (+-0.015) at rho=0.67, psi=3.0 must not flip to psi~4.2
    base_st = [(3, 0)] * 10 + [(2, 0)] * 12 + [(2, 1)] * 10 + [(2, 2)] * 8 + [(4, 0)] * 6 + [(1, 0)] * 4
    nt_b = np.array([a + b for a, b in base_st], dtype=np.float64)
    psi_t, rho_t = float(nt_b.mean()), 0.67
    S = len(base_st)
    lrr = np.log2(((1.0 - rho_t) * 2.0 + rho_t * nt_b) / ((1.0 - rho_t) * 2.0 + rho_t * psi_t)) + rng.normal(0.0, 0.03, S)
    ss = np.repeat(np.arange(S, dtype=np.int32), 400)
    dp = rng.poisson(40, ss.size).astype(np.int32)
    jitter = rng.uniform(-0.015, 0.015, S)
    alt = np.empty_like(dp)
    for s, (a, b) in enumerate(base_st):
        pm = float(np.clip(((1.0 - rho_t) + rho_t * a) / ((1.0 - rho_t) * 2.0 + rho_t * (a + b)) + jitter[s], 0.5, 0.995))
        hap = rng.integers(0, 2, 400)
        pv = np.where(hap == 0, pm, 1.0 - pm)
        pv = rng.beta(pv * 220.0, (1.0 - pv) * 220.0)
        alt[s * 400 : (s + 1) * 400] = rng.binomial(dp[s * 400 : (s + 1) * 400], pv)
    rj = solvus.infer_cnv_ploidy(lrr, np.full(S, 1.0e6), ss, dp, alt)
    assert abs(rj["ploidy"] - psi_t) < 0.25 and abs(rj["purity"] - rho_t) < 0.06 and rj["is_wgd"] is True

    # 2. Single polymorphic segment in a 3-segment slice and 2 in 60 stay diploid null
    sl3 = np.array([0.004, -0.50, -0.005])
    sw3 = np.array([3.9e6, 0.2e6, 10.9e6])
    ss3 = np.repeat(np.arange(3, dtype=np.int32), 200)
    dp3 = rng.poisson(50, ss3.size).astype(np.int32)
    ps3 = np.array([0.5, 0.70, 0.5])[ss3]
    hap3 = rng.integers(0, 2, ss3.size)
    alt3 = rng.binomial(dp3, np.where(hap3 == 0, ps3, 1.0 - ps3)).astype(np.int32)
    r3 = solvus.infer_cnv_ploidy(sl3, sw3, ss3, dp3, alt3)
    assert r3["purity"] == 0.0 and r3["ploidy"] == 2.0

    sl60 = rng.normal(0.0, 0.01, 60)
    sl60[5], sl60[25] = -0.50, 0.40
    ss60 = np.repeat(np.arange(60, dtype=np.int32), 200)
    dp60 = rng.poisson(50, ss60.size).astype(np.int32)
    ps60 = np.full(60, 0.5)
    ps60[5], ps60[25] = 0.65, 0.62
    hap60 = rng.integers(0, 2, ss60.size)
    alt60 = rng.binomial(dp60, np.where(hap60 == 0, ps60[ss60], 1.0 - ps60[ss60])).astype(np.int32)
    r60 = solvus.infer_cnv_ploidy(sl60, np.full(60, 1.0e6), ss60, dp60, alt60)
    assert r60["purity"] == 0.0 and r60["ploidy"] == 2.0

    # 3. Correlated wave null (std=0.03, BB=250) stays diploid null
    e = rng.normal(0.0, 1.0, 60)
    xw = np.zeros(60)
    for i in range(60):
        xw[i] = (0.7 * xw[i - 1] if i > 0 else 0.0) + e[i]
    xw = xw / float(np.std(xw)) * 0.03
    altw = rng.binomial(dp60, rng.beta(125.0, 125.0, ss60.size)).astype(np.int32)
    rw = ploidy_mod._infer_cnv_ploidy_impl(xw, np.full(60, 1.0e6), ss60, dp60, altw, seg_lrr_se=np.full(60, 0.005))
    assert rw["purity"] == 0.0 and rw["ploidy"] == 2.0

    # 4. Left-truncated 3-clone WGD (1.0, 0.55, 0.25) recovers K=3 without merging
    nA = np.array([a for a, _ in base_st], dtype=np.int32)
    nB = np.array([b for _, b in base_st], dtype=np.int32)
    vs = rng.integers(0, S, 2400).astype(np.int32)
    vdp = np.maximum(rng.poisson(70, 2400), 15).astype(np.int32)
    cl = rng.choice(3, size=2400, p=[0.5, 0.3, 0.2])
    cc = np.array([1.0, 0.55, 0.25])[cl]
    mult = np.where((cl == 0) & (nA[vs] >= 2) & (rng.random(2400) < 0.45), nA[vs], 1)
    denom = 0.65 * (nA[vs] + nB[vs]) + 0.70
    valt = rng.binomial(vdp, np.clip(0.65 * mult * cc / denom, 1.0e-6, 0.999)).astype(np.int32)
    keep = np.where(valt >= 2)[0][:1200]
    sf = ploidy_mod._fit_snv_clones_bic(vs[keep], vdp[keep], valt[keep], nA, nB, 0.65, conc=0.0)
    assert sf["n_clones"] == 3 and sf["converged"] is True
    assert all(abs(a - b) < 0.08 for a, b in zip(sf["clone_ccfs"], [1.0, 0.55, 0.25]))

    # 5. Deterministic 1t == 4t on infer_cnv_ploidy
    rj4 = solvus.infer_cnv_ploidy(lrr, np.full(S, 1.0e6), ss, dp, alt, threads=4)
    assert rj["purity"] == rj4["purity"] and rj["ploidy"] == rj4["ploidy"]
    assert np.array_equal(rj["n_major"], rj4["n_major"]) and np.array_equal(rj["n_minor"], rj4["n_minor"])


def test_v030_depth_preserving_null_and_shuffle_invariance():
    """Mandatory depth-preserving/depth-rising nulls and row/column shuffle invariance."""
    rng = np.random.default_rng(20261219)
    n_ref, n_qry, n_ch, gpc = 60, 60, 10, 12
    n_g = n_ch * gpc
    gene_chr = np.array([f"chr{c + 1}" for c in range(n_ch) for _ in range(gpc)])
    gene_pos = np.tile(np.arange(1, gpc + 1, dtype=np.int64) * 1_000_000, n_ch)
    gene_share = rng.dirichlet(np.ones(n_g) * 2.0)
    # 1) Depth-preserving Poisson null (cell total * gene share)
    ref_tot = rng.integers(800, 3000, size=n_ref).astype(np.float64)
    qry_tot = rng.integers(800, 3000, size=n_qry).astype(np.float64)
    xr = rng.poisson(ref_tot[:, None] * gene_share[None, :]).astype(np.float64)
    xq = rng.poisson(qry_tot[:, None] * gene_share[None, :]).astype(np.float64)
    r_dp = solvus.call_sc_cnv(xq, xr, gene_chr, gene_pos)
    assert len(r_dp["calls"]) == 0, f"False CNA on Poisson depth-preserving null: {r_dp['calls']}"

    # 2) Rising-depth null: query has 3x higher depth + linear ramp across cells (no true CNAs)
    ramp_q = np.linspace(1500.0, 9000.0, n_qry)
    xq_hi = rng.poisson(ramp_q[:, None] * gene_share[None, :]).astype(np.float64)
    r_hi = solvus.call_sc_cnv(xq_hi, xr, gene_chr, gene_pos)
    assert len(r_hi["calls"]) == 0, f"False CNA on rising-depth null: {r_hi['calls']}"

    # 3) call_sc_cnv cell-row & gene-column shuffle invariance (with a real 1-chr gain so scores are nontrivial)
    xq_sig = xq.copy()
    xq_sig[:30, :gpc] = rng.poisson(qry_tot[:30, None] * gene_share[None, :gpc] * 1.6)
    base_sc = solvus.call_sc_cnv(xq_sig, xr, gene_chr, gene_pos)
    pq = rng.permutation(n_qry)
    pr = rng.permutation(n_ref)
    pg = rng.permutation(n_g)
    shuf_sc = solvus.call_sc_cnv(xq_sig[pq][:, pg], xr[pr][:, pg], gene_chr[pg], gene_pos[pg])
    assert len(base_sc["calls"]) == len(shuf_sc["calls"])
    b_map = {c["chrom"]: (c["type"], round(c["log2_fc"], 4)) for c in base_sc["calls"]}
    s_map = {c["chrom"]: (c["type"], round(c["log2_fc"], 4)) for c in shuf_sc["calls"]}
    assert b_map == s_map, f"scCNV shuffle mismatch: {b_map} vs {s_map}"

    # 4) infer_cnv_ploidy segment-row, SNP-row, and SNV-row shuffle invariance
    S = 16
    states = [(2, 1)] * 6 + [(1, 0)] * 4 + [(1, 1)] * 6
    rho = 0.55
    psi = float(np.mean([a + b for a, b in states]))
    seg_lrr = np.array([math.log2((rho * (a + b) + 2 * (1 - rho)) / (rho * psi + 2 * (1 - rho))) for a, b in states])
    seg_w = np.linspace(0.8, 1.5, S)
    s_seg = np.repeat(np.arange(S, dtype=np.int32), 40)
    s_dp = rng.poisson(50, s_seg.size).astype(np.int32)
    s_pm = np.array([(rho * states[i][0] + (1 - rho)) / (rho * sum(states[i]) + 2 * (1 - rho)) for i in s_seg])
    s_alt = rng.binomial(s_dp, np.where(rng.random(s_seg.size) < 0.5, s_pm, 1.0 - s_pm)).astype(np.int32)
    v_seg = rng.integers(0, S, size=120, dtype=np.int32)
    v_dp = rng.poisson(60, v_seg.size).astype(np.int32)
    v_f = np.array([rho * states[i][0] / (rho * sum(states[i]) + 2 * (1 - rho)) for i in v_seg])
    v_alt = np.maximum(3, rng.binomial(v_dp, v_f)).astype(np.int32)
    b_pl = solvus.infer_cnv_ploidy(seg_lrr, seg_w, s_seg, s_dp, s_alt, snv_seg=v_seg, snv_dp_t=v_dp, snv_alt_t=v_alt, threads=1)
    ps = rng.permutation(S)
    inv_ps = np.empty(S, dtype=np.int32)
    inv_ps[ps] = np.arange(S, dtype=np.int32)
    pk = rng.permutation(s_seg.size)
    pv = rng.permutation(v_seg.size)
    s_pl = solvus.infer_cnv_ploidy(
        seg_lrr[ps], seg_w[ps], inv_ps[s_seg[pk]], s_dp[pk], s_alt[pk],
        snv_seg=inv_ps[v_seg[pv]], snv_dp_t=v_dp[pv], snv_alt_t=v_alt[pv], threads=1,
    )
    assert abs(b_pl["purity"] - s_pl["purity"]) < 1e-6, f"purity shuffle drift: {b_pl['purity']} vs {s_pl['purity']}"
    assert abs(b_pl["ploidy"] - s_pl["ploidy"]) < 1e-6, f"ploidy shuffle drift: {b_pl['ploidy']} vs {s_pl['ploidy']}"
    assert b_pl["is_wgd"] == s_pl["is_wgd"] and b_pl["n_clones"] == s_pl["n_clones"]
    assert np.array_equal(np.array(b_pl["n_major"])[ps], np.array(s_pl["n_major"]))
    assert np.array_equal(np.array(b_pl["n_minor"])[ps], np.array(s_pl["n_minor"]))


def test_v030_snv_conc_monotone_no_subclone_cliff():
    """Continuous snv_conc prevents false subclones and genome doubling at conc = 90 across seeds 1..5."""
    from scipy.stats import betabinom

    n_segs = 36
    n_maj = np.array([2] * 12 + [2] * 12 + [1] * 12, dtype=np.int32)
    n_min = np.array([1] * 12 + [0] * 12 + [1] * 12, dtype=np.int32)
    rho = 0.70
    psi = float(np.mean(n_maj + n_min))
    seg_lrr = np.array([math.log2((rho * (a + b) + 2.0 * (1.0 - rho)) / (rho * psi + 2.0 * (1.0 - rho))) for a, b in zip(n_maj, n_min)])
    seg_w = np.ones(n_segs, dtype=np.float64)
    conc_true = 90.0
    s_seg = np.repeat(np.arange(n_segs, dtype=np.int32), 200)
    s_pm = (rho * n_maj[s_seg] + (1.0 - rho)) / (rho * (n_maj[s_seg] + n_min[s_seg]) + 2.0 * (1.0 - rho))
    for seed in (1, 2, 3, 4, 5):
        rng = np.random.default_rng(seed)
        s_dp = rng.poisson(150, size=s_seg.size).astype(np.int32)
        s_p = np.where(rng.random(s_seg.size) < 0.5, s_pm, 1.0 - s_pm)
        s_alt = betabinom.rvs(s_dp, s_p * conc_true, (1.0 - s_p) * conc_true, random_state=rng).astype(np.int32)
        v_seg = rng.integers(0, n_segs, size=1000, dtype=np.int32)
        v_dp = rng.poisson(150, size=1000).astype(np.int32)
        v_f = (rho * n_maj[v_seg]) / (rho * (n_maj[v_seg] + n_min[v_seg]) + 2.0 * (1.0 - rho))
        v_alt = betabinom.rvs(v_dp, v_f * conc_true, (1.0 - v_f) * conc_true, random_state=rng).astype(np.int32)
        res = solvus.infer_cnv_ploidy(seg_lrr, seg_w, s_seg, s_dp, s_alt, snv_seg=v_seg, snv_dp_t=v_dp, snv_alt_t=v_alt, threads=4)
        assert res["n_clones"] == 1, f"seed={seed}: expected K=1, got {res['n_clones']} ({res['clone_ccfs']})"
        assert abs(res["ploidy"] - psi) < 0.05, f"seed={seed}: expected ploidy {psi:.3f}, got {res['ploidy']:.3f}"
        assert abs(res["purity"] - rho) < 0.03, f"seed={seed}: expected purity {rho:.2f}, got {res['purity']:.3f}"


def test_v031_diploid_baf_jitter_null_symmetric_sigma_p():
    """Profiling sigma_p symmetrically inside H0 eliminates false WGD/tumor calls on BAF-jittered diploid nulls."""
    from solvus import ploidy as pm

    S = 20
    s_seg = np.repeat(np.arange(S, dtype=np.int32), 400)
    w = np.ones(S, dtype=np.float64)
    for seed in range(1000, 1010):
        rng = np.random.default_rng(seed)
        lrr = rng.normal(0.0, 0.008, S)
        s_dp = rng.poisson(45, s_seg.size).astype(np.int32)
        seg_p = np.clip(rng.normal(0.5, 0.035, S), 0.35, 0.65)
        s_p = np.where(rng.random(s_seg.size) < 0.5, seg_p[s_seg], 1.0 - seg_p[s_seg])
        s_alt = rng.binomial(s_dp, s_p).astype(np.int32)
        res = solvus.infer_cnv_ploidy(lrr, w, s_seg, s_dp, s_alt, threads=4)
        assert res["purity"] == 0.0 and res["ploidy"] == 2.0 and not res["is_wgd"], f"seed={seed}: {res}"
    # Pure-Python fallback (_core=None) on seed 1000
    rng = np.random.default_rng(1000)
    S_py = 10
    s_seg_py = np.repeat(np.arange(S_py, dtype=np.int32), 400)
    lrr_py = rng.normal(0.0, 0.008, S_py)
    s_dp_py = rng.poisson(45, s_seg_py.size).astype(np.int32)
    seg_p_py = np.clip(rng.normal(0.5, 0.035, S_py), 0.35, 0.65)
    s_p_py = np.where(rng.random(s_seg_py.size) < 0.5, seg_p_py[s_seg_py], 1.0 - seg_p_py[s_seg_py])
    s_alt_py = rng.binomial(s_dp_py, s_p_py).astype(np.int32)
    orig_core = pm._core
    try:
        pm._core = None
        res_py = pm.infer_cnv_ploidy(lrr_py, np.ones(S_py), s_seg_py, s_dp_py, s_alt_py, threads=1)
        assert res_py["purity"] == 0.0 and res_py["ploidy"] == 2.0 and not res_py["is_wgd"], f"py fallback: {res_py}"
    finally:
        pm._core = orig_core



def test_v040_delta_lrr_shift_invariance_and_null_calibration():
    """Global delta_lrr nuisance parameter absorbs additive LRR shifts symmetrically under H0 and H1."""
    from scipy.stats import betabinom

    # 1. Low-purity aneuploid tumor stays stable across additive LRR shifts in [-0.10, +0.10]
    rng = np.random.default_rng(4041)
    states = [(3, 0)] * 8 + [(2, 0)] * 10 + [(2, 1)] * 8 + [(2, 2)] * 8 + [(4, 0)] * 4 + [(1, 0)] * 2
    nt = np.array([a + b for a, b in states], dtype=np.float64)
    rho_t = 0.25
    psi_t = float(nt.mean())
    S = len(states)
    base_lrr = np.log2(((1.0 - rho_t) * 2.0 + rho_t * nt) / ((1.0 - rho_t) * 2.0 + rho_t * psi_t)) + rng.normal(0.0, 0.012, S)
    seg_w = np.full(S, 1.0e6, dtype=np.float64)
    ss = np.repeat(np.arange(S, dtype=np.int32), 350)
    dp = rng.poisson(45, size=ss.size).astype(np.int32)
    nA = np.array([states[s][0] for s in ss], dtype=np.float64)
    pm = ((1.0 - rho_t) + rho_t * nA) / ((1.0 - rho_t) * 2.0 + rho_t * nt[ss])
    pv = np.where(rng.random(ss.size) < 0.5, pm, 1.0 - pm)
    alt = betabinom.rvs(dp, pv * 300.0, (1.0 - pv) * 300.0, random_state=rng).astype(np.int32)

    for shift in (-0.10, -0.07, 0.0, 0.07, 0.10):
        res = solvus.infer_cnv_ploidy(base_lrr + shift, seg_w, ss, dp, alt, threads=4)
        assert abs(res["purity"] - rho_t) < 0.03, f"shift={shift}: purity={res['purity']}"
        assert abs(res["ploidy"] - psi_t) < 0.20, f"shift={shift}: ploidy={res['ploidy']} vs {psi_t}"
        assert res["is_wgd"] is True, f"shift={shift}: lost WGD"
        assert abs(res["delta_lrr"] - shift) < 0.06, f"shift={shift}: delta_lrr={res['delta_lrr']}"

    # 2. Shifted overdispersed diploid null stays strictly diploid (no false positives)
    null_lrr = rng.normal(0.0, 0.015, S)
    null_dp = rng.poisson(45, size=ss.size).astype(np.int32)
    null_alt = betabinom.rvs(null_dp, np.full(ss.size, 150.0), np.full(ss.size, 150.0), random_state=rng).astype(np.int32)
    for shift in (-0.10, 0.0, 0.10):
        rn = solvus.infer_cnv_ploidy(null_lrr + shift, seg_w, ss, null_dp, null_alt, threads=4)
        assert rn["purity"] == 0.0 and rn["ploidy"] == 2.0, f"null shift={shift}: {rn['purity']}/{rn['ploidy']}"

    # 3. Shifted LOH-free WGD stays exact
    w_states = [(2, 2)] * 20 + [(3, 2)] * 12 + [(2, 1)] * 8
    w_nt = np.array([a + b for a, b in w_states], dtype=np.float64)
    w_psi, w_rho = float(w_nt.mean()), 0.60
    w_lrr = np.log2(((1.0 - w_rho) * 2.0 + w_rho * w_nt) / ((1.0 - w_rho) * 2.0 + w_rho * w_psi)) + rng.normal(0.0, 0.02, len(w_states))
    w_ss = np.repeat(np.arange(len(w_states), dtype=np.int32), 400)
    w_nA = np.array([w_states[s][0] for s in w_ss])
    w_nB = np.array([w_states[s][1] for s in w_ss])
    w_hap = rng.integers(0, 2, w_ss.size)
    w_p = ((1.0 - w_rho) + w_rho * np.where(w_hap == 0, w_nA, w_nB)) / ((1.0 - w_rho) * 2.0 + w_rho * (w_nA + w_nB))
    w_dp = rng.poisson(50, w_ss.size).astype(np.int32)
    w_alt = rng.binomial(w_dp, w_p).astype(np.int32)
    vs = rng.integers(0, len(w_states), 600).astype(np.int32)
    vdp = rng.poisson(60, 600).astype(np.int32)
    vm = np.array([w_states[s][0] if rng.random() < 0.5 else 1 for s in vs])
    valt = rng.binomial(vdp, (w_rho * vm) / ((1.0 - w_rho) * 2.0 + w_rho * w_nt[vs])).astype(np.int32)
    for shift in (-0.07, 0.07):
        rw = solvus.infer_cnv_ploidy(w_lrr + shift, np.full(len(w_states), 10.0), w_ss, w_dp, w_alt, snv_seg=vs, snv_dp_t=vdp, snv_alt_t=valt, threads=4)
        assert abs(rw["purity"] - w_rho) < 0.03 and abs(rw["ploidy"] - w_psi) < 0.05 and rw["is_wgd"] is True


def test_v040_exact_zero_drift_shuffle_invariance_large_segments():
    """Exact 0.0 float drift across permutations for S > 64 segments, per-segment SNP cap, and SNVs."""
    from solvus import ploidy as ploidy_mod

    for S in (80, 150):
        rng = np.random.default_rng(4050 + S)
        palette = [(2, 1), (1, 0), (1, 1), (2, 0), (2, 2)]
        states = [palette[i % len(palette)] for i in range(S)]
        rho = 0.50
        psi = float(np.mean([a + b for a, b in states]))
        seg_lrr = np.array([
            math.log2((rho * (a + b) + 2.0 * (1.0 - rho)) / (rho * psi + 2.0 * (1.0 - rho)))
            for a, b in states
        ], dtype=np.float64) + rng.normal(0.0, 0.01, S)
        seg_w = rng.uniform(0.5e6, 2.0e6, S)
        # Include segments exceeding per_seg_cap = max(500, 65536 // 64) = 1024 and a 0-SNP segment
        seg_cnts = np.full(S, 120, dtype=np.int64)
        seg_cnts[0] = 1300
        seg_cnts[1] = 1250
        seg_cnts[2] = 0
        seg_w[2] = 0.0
        s_seg = np.repeat(np.arange(S, dtype=np.int32), seg_cnts)
        s_dp = rng.poisson(40, s_seg.size).astype(np.int32)
        s_pm = np.array([
            (rho * states[i][0] + (1.0 - rho)) / (rho * sum(states[i]) + 2.0 * (1.0 - rho))
            for i in s_seg
        ])
        s_alt = rng.binomial(s_dp, np.where(rng.random(s_seg.size) < 0.5, s_pm, 1.0 - s_pm)).astype(np.int32)
        v_choices = [i for i in range(S) if seg_w[i] > 0.0]
        v_seg = rng.choice(v_choices, size=180).astype(np.int32)
        v_dp = rng.poisson(60, v_seg.size).astype(np.int32)
        v_f = np.array([rho * states[i][0] / (rho * sum(states[i]) + 2.0 * (1.0 - rho)) for i in v_seg])
        v_alt = np.maximum(3, rng.binomial(v_dp, v_f)).astype(np.int32)

        base = solvus.infer_cnv_ploidy(
            seg_lrr, seg_w, s_seg, s_dp, s_alt,
            snv_seg=v_seg, snv_dp_t=v_dp, snv_alt_t=v_alt, threads=1,
        )
        # 0-SNP segment breaks ties deterministically toward balanced copy number (never spurious LOH for even CN)
        if base["total_cn"][2] == 2:
            assert int(base["n_major"][2]) == 1 and int(base["n_minor"][2]) == 1
        elif base["total_cn"][2] == 4:
            assert int(base["n_major"][2]) == 2 and int(base["n_minor"][2]) == 2

        base_off = np.zeros(S + 1, dtype=np.int64)
        np.cumsum(np.bincount(s_seg, minlength=S), out=base_off[1:])
        base_conc = ploidy_mod._estimate_baf_conc_pair(s_alt, s_dp, base_off, threads=1)

        for perm_i in range(5):
            ps = rng.permutation(S)
            inv_ps = np.empty(S, dtype=np.int32)
            inv_ps[ps] = np.arange(S, dtype=np.int32)
            pk = rng.permutation(s_seg.size)
            pv = rng.permutation(v_seg.size)
            ns_seg = inv_ps[s_seg[pk]]
            ns_dp = s_dp[pk]
            ns_alt = s_alt[pk]
            res = solvus.infer_cnv_ploidy(
                seg_lrr[ps], seg_w[ps], ns_seg, ns_dp, ns_alt,
                snv_seg=inv_ps[v_seg[pv]], snv_dp_t=v_dp[pv], snv_alt_t=v_alt[pv],
                threads=4 if (perm_i % 2 == 1) else 1,
            )
            for key in ("purity", "dna_fraction", "ploidy", "wgd_posterior", "delta_lrr", "dll_null", "is_wgd", "n_clones", "clone_ccfs", "clone_weights"):
                assert res[key] == base[key], f"S={S} perm={perm_i} {key}: {res[key]} != {base[key]}"
            assert np.array_equal(res["n_major"], base["n_major"][ps])
            assert np.array_equal(res["n_minor"], base["n_minor"][ps])
            assert np.array_equal(res["total_cn"], base["total_cn"][ps])
            assert np.array_equal(res["snv_ccf"], base["snv_ccf"][pv])
            assert np.array_equal(res["snv_mult"], base["snv_mult"][pv])

            ord_s = np.argsort(ns_seg, kind="mergesort")
            p_off = np.zeros(S + 1, dtype=np.int64)
            np.cumsum(np.bincount(ns_seg[ord_s], minlength=S), out=p_off[1:])
            p_conc = ploidy_mod._estimate_baf_conc_pair(ns_alt[ord_s], ns_dp[ord_s], p_off, threads=1)
            assert p_conc == base_conc, f"S={S} perm={perm_i} conc: {p_conc} != {base_conc}"


def test_v040_precompute_baf_table_lut_parity():
    """Per-depth lgamma lookup table in precompute_baf_table matches direct HMM evaluation to 1e-12."""
    from solvus import _core

    if _core is None:
        pytest.skip("compiled _core unavailable")
    rng = np.random.default_rng(4099)
    pg = np.array([0.5, 0.501, 0.55, 0.72, 0.998, 1.0 - 1.0e-12], dtype=np.float64)
    for conc in (0.0, 1.0e-6, 15.0, 250.0, 5000.0, 1.0e8):
        for is_ph in (False, True):
            for maxd in (60, 5000):
                S = 4
                dp = rng.integers(0, maxd, size=S * 80).astype(np.int32)
                dp[0] = 0
                alt = np.array([rng.integers(-2, int(d) + 3) for d in dp], dtype=np.int32)
                ps = np.repeat(np.array([-1, 0, 1, 2], dtype=np.int64), 80) if is_ph else None
                ph = rng.integers(0, 2, size=S * 80).astype(np.int8) if is_ph else None
                off = np.array([0, 80, 80, 200, 320], dtype=np.int64)
                t1 = _core.precompute_baf_table(alt, dp, ps, ph, off, pg, 0.02, conc, 1)
                t4 = _core.precompute_baf_table(alt, dp, ps, ph, off, pg, 0.02, conc, 4)
                assert np.array_equal(t1, t4)
                ref_conc = 1.0e8 if conc <= 0.0 else conc
                for s in range(S):
                    lo, hi = int(off[s]), int(off[s + 1])
                    ps_s = ps[lo:hi] if is_ph else np.zeros(hi - lo, dtype=np.int64)
                    ph_s = ph[lo:hi] if is_ph else np.zeros(hi - lo, dtype=np.int8)
                    for g, pm in enumerate(pg):
                        ref = float(_core.phased_baf_loglik(alt[lo:hi], dp[lo:hi], ps_s, ph_s, float(pm), 0.02, ref_conc))
                        rel = abs(float(t1[s, g]) - ref) / max(1.0, abs(ref))
                        assert np.isfinite(t1[s, g]) and rel < 1.0e-12


def test_hierarchical_baf_conc_separates_imbalance_from_overdispersion():
    """Joint (conc, sigma_p) MLE avoids conflating sub-threshold segment imbalance with BB noise."""
    from scipy.stats import betabinom
    from solvus import ploidy as pm

    S, m = 40, 500
    s_seg = np.repeat(np.arange(S, dtype=np.int32), m)
    off = np.arange(0, (S + 1) * m, m, dtype=np.int64)
    rng = np.random.default_rng(2026)
    s_dp = rng.poisson(60, S * m).astype(np.int32)
    # Binomial low-purity segments (half p=0.50, half p=0.54) -> conc should stay near Binomial limit
    seg_p = np.where(np.arange(S) % 2 == 0, 0.50, 0.54)
    p_i = np.where(rng.random(S * m) < 0.5, seg_p[s_seg], 1.0 - seg_p[s_seg])
    s_alt = rng.binomial(s_dp, p_i).astype(np.int32)
    c_bin, cn_bin = pm._estimate_baf_conc_pair(s_alt, s_dp, off, threads=4)
    assert c_bin == cn_bin
    assert c_bin == 0.0 or c_bin > 2000.0, f"expected near-Binomial conc, got {c_bin}"
    # True Beta-Binomial (conc=180) with segment imbalance -> recovers finite conc near 180
    s_alt_bb = betabinom.rvs(s_dp, p_i * 180.0, (1.0 - p_i) * 180.0, random_state=rng).astype(np.int32)
    c_bb, cn_bb = pm._estimate_baf_conc_pair(s_alt_bb, s_dp, off, threads=4)
    assert c_bb == cn_bb
    assert 100.0 <= c_bb <= 350.0, f"expected conc near 180, got {c_bb}"


def test_standardized_gc_ridge_removes_quadratic_wave():
    """Standardizing GC before ridge-regularized IRLS removes linear and quadratic depth waves."""
    from solvus.somatic import _compute_bin_lrr

    rng = np.random.default_rng(2027)
    nb = 400
    gc_frac = rng.uniform(0.32, 0.58, nb)
    acgt = np.full(nb, 100_000, dtype=np.int64)
    gc_bases = np.round(gc_frac * acgt).astype(np.int64)
    x = (gc_frac - np.median(gc_frac)) / np.std(gc_frac)
    true_lrr = 0.08 * x - 0.05 * (x * x) + rng.normal(0.0, 0.015, nb)
    n_reads = np.full(nb, 20000, dtype=np.int64)
    t_reads = np.maximum(1, np.round(n_reads * (2.0 ** true_lrr))).astype(np.int64)
    bins = [(i // 10, "chr1", i * 100_000, (i + 1) * 100_000, int(t_reads[i]), int(n_reads[i]), int(gc_bases[i]), int(acgt[i])) for i in range(nb)]
    raw_corr = float(np.std(true_lrr))
    corr_lrr = _compute_bin_lrr(bins)
    assert np.all(np.isfinite(corr_lrr))
    assert float(np.std(corr_lrr)) < 0.025 < 0.3 * raw_corr
    assert abs(float(np.corrcoef(corr_lrr, gc_frac)[0, 1])) < 0.08


def test_cn_snv_bma_detects_low_purity_and_rejects_hypermutated_diploid_null():
    """Equal-weight CN / CN+SNV BMA recovers 8% diploid tumors while rejecting hypermutated diploid nulls."""
    S, m = 44, 600
    states = [(1, 1)] * 20 + [(2, 1)] * 10 + [(1, 0)] * 8 + [(2, 0)] * 6
    na = np.array([a for a, _ in states], dtype=np.int32)
    nb = np.array([b for _, b in states], dtype=np.int32)
    ct = (na + nb).astype(np.float64)
    psi = float(np.mean(ct))
    w = np.ones(S, dtype=np.float64)
    s_seg = np.repeat(np.arange(S, dtype=np.int32), m)

    # 8% diploid tumor with clonal SNVs (unphased)
    rng = np.random.default_rng(2028)
    rho = 0.08
    ds = rho * ct + 2.0 * (1.0 - rho)
    dg = rho * psi + 2.0 * (1.0 - rho)
    lrr = np.log2(ds / dg) + rng.normal(0.0, 0.012, S)
    pm_s = (rho * na + (1.0 - rho)) / ds
    s_dp = rng.poisson(80, S * m).astype(np.int32)
    s_alt = rng.binomial(s_dp, np.where(rng.random(S * m) < 0.5, pm_s[s_seg], 1.0 - pm_s[s_seg])).astype(np.int32)
    v_seg = rng.integers(0, S, size=1000, dtype=np.int32)
    v_dp = rng.poisson(80, 1000).astype(np.int32)
    v_mult = np.where((na[v_seg] == 2) & (rng.random(1000) < 0.5), 2.0, 1.0)
    v_alt = rng.binomial(v_dp, (rho * v_mult) / ds[v_seg]).astype(np.int32)
    res_t = solvus.infer_cnv_ploidy(lrr, w, s_seg, s_dp, s_alt, snv_seg=v_seg, snv_dp_t=v_dp, snv_alt_t=v_alt, threads=4)
    assert abs(res_t["purity"] - rho) < 0.02 and abs(res_t["ploidy"] - psi) < 0.08 and not res_t["is_wgd"]

    # Hypermutated diploid null (2 clones + segment-level BAF jitter sigma_p=0.035)
    for seed in (2029, 2030, 2031):
        rn = np.random.default_rng(seed)
        lrr_n = rn.normal(0.0, 0.015, S)
        sp_n = np.clip(0.5 + np.abs(rn.normal(0.0, 0.035, S)), 0.5, 0.70)
        dp_n = rn.poisson(50, S * m).astype(np.int32)
        alt_n = rn.binomial(dp_n, np.where(rn.random(S * m) < 0.5, sp_n[s_seg], 1.0 - sp_n[s_seg])).astype(np.int32)
        vs_n = rn.integers(0, S, size=1000, dtype=np.int32)
        vd_n = rn.poisson(70, 1000).astype(np.int32)
        vf_n = np.where(rn.random(1000) < 0.5, 0.08, 0.04)
        va_n = rn.binomial(vd_n, vf_n).astype(np.int32)
        keep = va_n >= 3
        res_n = solvus.infer_cnv_ploidy(lrr_n, w, s_seg, dp_n, alt_n, snv_seg=vs_n[keep], snv_dp_t=vd_n[keep], snv_alt_t=va_n[keep], threads=4)
        assert res_n["purity"] == 0.0 and res_n["ploidy"] == 2.0 and not res_n["is_wgd"], f"seed={seed}: {res_n}"


def test_microhaplotype_collapse_deduplicates_fragments_and_is_deterministic(tmp_path):
    """Normal-phased micro-haplotype collapse counts each tumor fragment once and matches 1t == 4t."""
    import pysam
    from solvus import _core

    if not (getattr(_core, "HAVE_HTSLIB", False) and hasattr(_core, "collapse_microhaplotypes_htslib")):
        pytest.skip("htslib micro-haplotype helper not compiled")

    ref_seq = "A" * 500
    ref_p = tmp_path / "ref.fa"
    ref_p.write_text(f">chr1\n{ref_seq}\n", encoding="utf-8")
    pysam.faidx(str(ref_p))

    # Two linked het SNPs at pos0=100 (A/C) and pos0=120 (A/G), in cis (hap0: A-A, hap1: C-G)
    # Plus one unlinked singleton het SNP at pos0=400 (A/T)
    header = {"HD": {"VN": "1.6"}, "SQ": [{"LN": 500, "SN": "chr1"}]}

    def _make_read(qn, start, seq_s, flag=0, mq=60):
        a = pysam.AlignedSegment()
        a.query_name = qn
        a.query_sequence = seq_s
        a.flag = flag
        a.reference_id = 0
        a.reference_start = start
        a.mapping_quality = mq
        a.cigar = ((0, len(seq_s)),)
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq_s))
        return a

    def _write_bam(path, reads):
        uns = path.with_suffix(".uns.bam")
        with pysam.AlignmentFile(str(uns), "wb", header=header) as out:
            for r in reads:
                out.write(r)
        pysam.sort("-o", str(path), str(uns))
        pysam.index(str(path))
        uns.unlink()

    def _hap_seq(b100, b120):
        s = list("A" * 60)
        s[10] = b100  # pos0=100
        s[30] = b120  # pos0=120
        return "".join(s)

    n_reads = []
    for i in range(4):
        n_reads.append(_make_read(f"nh0_{i}", 90, _hap_seq("A", "A")))
        n_reads.append(_make_read(f"nh1_{i}", 90, _hap_seq("C", "G")))
    nbam = tmp_path / "N.bam"
    _write_bam(nbam, n_reads)

    # Tumor: 6 hap0 spanning fragments (each covers both SNPs -> 6, not 12!),
    # 3 hap1 spanning fragments, 2 hap1 single-SNP fragments (pos 100 only),
    # 1 discordant fragment (A at 100, G at 120 -> discarded!).
    # Total expected block: h0=6, h1=5, dp=11.
    t_reads = []
    for i in range(6):
        t_reads.append(_make_read(f"th0_{i}", 90, _hap_seq("A", "A")))
    for i in range(3):
        t_reads.append(_make_read(f"th1_{i}", 90, _hap_seq("C", "G")))
    for i in range(2):
        s = list("A" * 15)
        s[10] = "C"  # pos0=100 only
        t_reads.append(_make_read(f"th1s_{i}", 90, "".join(s)))
    t_reads.append(_make_read("tdisc", 90, _hap_seq("A", "G")))
    tbam = tmp_path / "T.bam"
    _write_bam(tbam, t_reads)

    hseg = np.array([0, 0, 0], dtype=np.int32)
    hpos = np.array([100, 120, 400], dtype=np.int64)
    hdp = np.array([12, 10, 20], dtype=np.int32)
    halt = np.array([5, 4, 9], dtype=np.int32)

    r1 = _core.collapse_microhaplotypes_htslib(str(tbam), str(nbam), str(ref_p), ["chr1"], hseg, hpos, hdp, halt, 1)
    r4 = _core.collapse_microhaplotypes_htslib(str(tbam), str(nbam), str(ref_p), ["chr1"], hseg, hpos, hdp, halt, 4)
    assert all(np.array_equal(a, b) for a, b in zip(r1, r4))
    assert r1[0].tolist() == [0, 0]
    # Singleton at 400 kept verbatim (20, 9), followed by collapsed block (11, 5)
    assert r1[1].tolist() == [20, 11]
    assert r1[2].tolist() == [9, 5]

def test_v040_structureless_gaussian_and_uniform_null():
    """Structureless Gaussian LRR + Binomial(0.5) BAF + GC-independent bins produce zero spurious structure."""
    from solvus import ploidy as pm, somatic as smod

    rng = np.random.default_rng(2026)
    n_bins = 200
    chrs = np.array(["chr1"] * n_bins)
    starts = np.arange(n_bins, dtype=np.int64) * 100_000
    lrr = rng.normal(0.0, 0.04, n_bins)
    # 5 het SNPs per bin, pure Binomial(0.5)
    snp_bin = np.repeat(np.arange(n_bins, dtype=np.int32), 5)
    snp_dp = rng.poisson(50, snp_bin.size).astype(np.int32)
    snp_alt = rng.binomial(snp_dp, 0.5).astype(np.int32)
    segs = pm.segment_bins_joint(chrs, starts, lrr, snp_bin, snp_dp, snp_alt)
    assert len(segs) == 1, f"expected 0 spurious breakpoints (1 seg), got {len(segs)}"
    # Multi-segment uniform Gaussian LRR (S=30) stays exact diploid 0.0/2.0/False
    S = 30
    s_lrr = rng.normal(0.0, 0.025, S)
    s_seg = np.repeat(np.arange(S, dtype=np.int32), 200)
    s_dp = rng.poisson(50, s_seg.size).astype(np.int32)
    s_alt = rng.binomial(s_dp, 0.5).astype(np.int32)
    res = solvus.infer_cnv_ploidy(s_lrr, np.ones(S), s_seg, s_dp, s_alt, threads=4)
    assert res["purity"] == 0.0 and res["ploidy"] == 2.0 and not res["is_wgd"]
    # Pure GC-independent uniform depth bins leave zero spurious GC trend
    gc_frac = rng.uniform(0.32, 0.60, n_bins)
    ac = np.full(n_bins, 80_000, dtype=np.int64)
    gc_c = np.round(gc_frac * ac).astype(np.int64)
    depth_bins = [("chr1", int(i * 100_000), int((i + 1) * 100_000), 0, 5000.0, 5000.0, int(gc_c[i]), int(ac[i])) for i in range(n_bins)]
    corr = smod._compute_bin_lrr(depth_bins)
    assert np.all(np.isfinite(corr)) and float(np.std(corr)) < 1.0e-6
    # Structureless uniform-rate Poisson scCNV counts return 0 calls
    n_c, n_ch, gpc = 60, 4, 80
    g_chr = np.array([f"chr{c + 1}" for c in range(n_ch) for _ in range(gpc)])
    g_pos = np.tile(np.arange(1, gpc + 1, dtype=np.int64) * 500_000, n_ch)
    xq = rng.poisson(2.0, size=(n_c, n_ch * gpc)).astype(np.float32)
    xr = rng.poisson(2.0, size=(n_c, n_ch * gpc)).astype(np.float32)
    sc = solvus.call_sc_cnv(xq, xr, g_chr, g_pos)
    assert len(sc["calls"]) == 0


def test_v041_offtarget_low_ndp_eb_em_contraction_and_bed_invariance(tmp_path):
    """Adding poorly covered (NDP=0..2) off-target germline hets must not inflate pi_som or alter in-BED calls."""
    import gzip, shutil, subprocess
    import solvus
    assert solvus.__version__ == "0.14.0"
    sam = shutil.which("samtools")
    if sam is None or not solvus._core.HAVE_HTSLIB:
        pytest.skip("requires samtools and htslib")

    # Build a deterministic 200 kb synthetic reference (chr1)
    rng = np.random.default_rng(41)
    bases = np.array(list("ACGT"))
    seq = "".join(bases[rng.integers(0, 4, size=200000)])
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i+80] for i in range(0, len(seq), 80)) + "\n")
    subprocess.run([sam, "faidx", str(fa)], check=True)

    # Plant 400 homozygous/het SNPs in off-target [100000, 180000) where tumor has 4 alt reads and normal has 0..1 reads
    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}
    t_sam = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:200000"]
    n_sam = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:200000"]
    # On-target [10000, 20000): 20x clean diploid reference in both tumor & normal
    qid = 0
    het_pos0 = 15000
    for pos0 in range(10000, 19850, 25):
        rseq = seq[pos0:pos0+100]
        qual = "I" * 100
        for rep in range(5):
            r_use = rseq
            nm = 0; as_v = 100
            if pos0 <= het_pos0 < pos0 + 100 and (rep % 2 == 1):
                rl = list(rseq); rl[het_pos0 - pos0] = alt_map[rl[het_pos0 - pos0]]
                r_use = "".join(rl); nm = 1; as_v = 95
            qid += 1
            t_sam.append(f"ton_{qid}\t99\tchr1\t{pos0+1}\t60\t100M\t=\t{pos0+1}\t100\t{r_use}\t{qual}\tNM:i:{nm}\tAS:i:{as_v}\tXS:i:0")
            n_sam.append(f"non_{qid}\t99\tchr1\t{pos0+1}\t60\t100M\t=\t{pos0+1}\t100\t{r_use}\t{qual}\tNM:i:{nm}\tAS:i:{as_v}\tXS:i:0")
    # Off-target [100000, 180000): 400 SNPs at spacing 200 bp with 4 tumor alt reads, 0 normal reads (and 1 normal ref read on half)
    for k in range(400):
        pos0 = 100000 + k * 200
        rseq = list(seq[pos0:pos0+100])
        rseq[50] = alt_map[rseq[50]]
        aseq = "".join(rseq)
        qual = "I" * 100
        for rep in range(4):
            qid += 1
            t_sam.append(f"toff_{qid}\t99\tchr1\t{pos0+1}\t60\t100M\t=\t{pos0+1}\t100\t{aseq}\t{qual}\tNM:i:1\tAS:i:95\tXS:i:0")
        if k % 2 == 0:
            qid += 1
            n_sam.append(f"noff_{qid}\t99\tchr1\t{pos0+1}\t60\t100M\t=\t{pos0+1}\t100\t{seq[pos0:pos0+100]}\t{qual}\tNM:i:0\tAS:i:100\tXS:i:0")

    def to_bam(lines, out_bam):
        s_p = tmp_path / (out_bam.name + ".sam")
        s_p.write_text("\n".join(lines) + "\n")
        subprocess.run([sam, "sort", "-o", str(out_bam), str(s_p)], check=True)
        subprocess.run([sam, "index", str(out_bam)], check=True)

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    to_bam(t_sam, tb); to_bam(n_sam, nb)
    bed = tmp_path / "on.bed"
    bed.write_text("chr1\t10000\t20000\n")

    sm_whole = solvus.call_somatic(str(tb), str(fa), str(tmp_path / "whole"), normal_bam=str(nb), threads=1)
    sm_bed = solvus.call_somatic(str(tb), str(fa), str(tmp_path / "bed"), normal_bam=str(nb), regions_bed=str(bed), threads=1)
    assert sm_whole["version"] == solvus.__version__
    with gzip.open(tmp_path / "whole" / "somatic.vcf.gz", "rt") as vf:
        hdr = [ln.strip() for ln in vf if ln.startswith("##source=")]
    assert hdr == [f"##source=SOLVUSv{solvus.__version__}"], hdr
    assert sm_whole["n_snvs_pass"] == 0, f"Off-target NDP=0..1 SNPs triggered {sm_whole['n_snvs_pass']} PASS SNVs"
    assert sm_bed["n_snvs_pass"] == 0
    # Jeffreys posterior mean drops naturally below legacy 3e-7 floor on pure null
    assert sm_bed["channel_summary"]["pi_som"] < 3.0e-7
    assert abs(sm_whole["channel_summary"]["pi_som"] - sm_bed["channel_summary"]["pi_som"]) < 1e-9
    # Bound-hit diagnostics are explicitly exposed
    for key in ("kappa_sub_at_cap", "kappa_sub_at_floor", "pi_som_at_cap", "pi_som_at_floor", "bound_hit"):
        assert key in sm_whole["diagnostics"]


def test_v041_cram_calibration_parity_above_32_chunks(tmp_path):
    """CRAM iterators have off==nullptr in htslib; ensure CRAM == BAM calibration above 32 chunks (non-fused path)."""
    import shutil, subprocess
    import solvus
    sam = shutil.which("samtools")
    if sam is None or not solvus._core.HAVE_HTSLIB:
        pytest.skip("requires samtools and htslib")

    rng = np.random.default_rng(77)
    seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=100000)])
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i+80] for i in range(0, len(seq), 80)) + "\n")
    subprocess.run([sam, "faidx", str(fa)], check=True)

    t_sam = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:100000"]
    n_sam = list(t_sam)
    bed_lines = []
    qid = 0
    for idx in range(40):
        s0 = 1000 + idx * 2000
        bed_lines.append(f"chr1\t{s0}\t{s0+200}\n")
        for off in (0, 50, 100):
            rseq = seq[s0+off:s0+off+100]
            qual = "I" * 100
            for _ in range(10):
                qid += 1
                t_sam.append(f"t{qid}\t99\tchr1\t{s0+off+1}\t60\t100M\t=\t{s0+off+1}\t100\t{rseq}\t{qual}\tNM:i:0\tAS:i:100\tXS:i:0")
                n_sam.append(f"n{qid}\t99\tchr1\t{s0+off+1}\t60\t100M\t=\t{s0+off+1}\t100\t{rseq}\t{qual}\tNM:i:0\tAS:i:100\tXS:i:0")

    bed = tmp_path / "iv40.bed"
    bed.write_text("".join(bed_lines))
    for lines, nm in ((t_sam, "t"), (n_sam, "n")):
        sp_f = tmp_path / f"{nm}.sam"
        sp_f.write_text("\n".join(lines) + "\n")
        bam_f = tmp_path / f"{nm}.bam"
        cram_f = tmp_path / f"{nm}.cram"
        subprocess.run([sam, "sort", "-o", str(bam_f), str(sp_f)], check=True)
        subprocess.run([sam, "index", str(bam_f)], check=True)
        r_c = subprocess.run([sam, "view", "-C", "-T", str(fa), "-o", str(cram_f), str(bam_f)], capture_output=True)
        if r_c.returncode != 0:
            pytest.skip("samtools CRAM encoding unavailable")
        subprocess.run([sam, "index", str(cram_f)], check=True)

    sm_bam = solvus.call_somatic(str(tmp_path / "t.bam"), str(fa), str(tmp_path / "ob"), normal_bam=str(tmp_path / "n.bam"), regions_bed=str(bed), threads=2)
    sm_cram = solvus.call_somatic(str(tmp_path / "t.cram"), str(fa), str(tmp_path / "oc"), normal_bam=str(tmp_path / "n.cram"), regions_bed=str(bed), threads=2)
    assert sm_bam["channel_summary"]["callable_bp"] > 0
    assert sm_bam["channel_summary"]["mean_eps_f1r2"] == sm_cram["channel_summary"]["mean_eps_f1r2"]
    assert sm_bam["channel_summary"]["mean_kappa_sub"] == sm_cram["channel_summary"]["mean_kappa_sub"]
    assert sm_bam["channel_summary"]["pi_som"] == sm_cram["channel_summary"]["pi_som"]
    assert sm_cram["channel_summary"]["mean_eps_f1r2"] != 0.0001


# --- Added in v0.5.0 (v050_sccnv_f) ---


def test_v050_sccnv_dilution_subpopulation_and_invariance():
    """Mixture-over-cells EM recovers diluted (5% and 20%) subpopulations, pure CN-LOH,
    and heavy-aneuploidy genomes while remaining invariant to row/column/allele permutations."""
    rng = np.random.default_rng(2027)
    n_ref, n_q, n_chr, g_per = 200, 200, 12, 100
    G = n_chr * g_per
    gchr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], g_per)
    gpos = np.tile(np.arange(1, g_per + 1, dtype=np.int64) * 20_000, n_chr)
    base_mu = rng.uniform(0.5, 4.0, size=G)
    Xr = rng.poisson(base_mu, size=(n_ref, G)).astype(np.float32)

    # 1) 5% tumor subpopulation (10/200 cells) carrying a single-chromosome gain (chr3 1.8x)
    Xq_5 = rng.poisson(base_mu, size=(n_q, G)).astype(np.float32)
    Xq_5[:10, 2 * g_per : 3 * g_per] = rng.poisson(base_mu[2 * g_per : 3 * g_per] * 1.8, size=(10, g_per))
    r5 = solvus.call_sc_cnv(Xq_5, Xr, gchr, gpos)
    assert {c["chrom"] for c in r5["calls"]} == {"chr3"}
    assert int(np.sum(r5["cell_aneuploid"][:10])) >= 9
    assert int(np.sum(r5["cell_aneuploid"][10:])) == 0

    # 2) Heavy-aneuploidy genome (5 of 12 chroms altered) in 20% of cells + row/col shuffle invariance
    Xq_h = rng.poisson(base_mu, size=(n_q, G)).astype(np.float32)
    for ci, mult in [(0, 1.6), (2, 1.6), (4, 0.5), (6, 0.5), (8, 1.6)]:
        Xq_h[:40, ci * g_per : (ci + 1) * g_per] = rng.poisson(
            base_mu[ci * g_per : (ci + 1) * g_per] * mult, size=(40, g_per)
        )
    rh1 = solvus.call_sc_cnv(Xq_h, Xr, gchr, gpos)
    assert {"chr1", "chr3", "chr5", "chr7", "chr9"}.issubset({c["chrom"] for c in rh1["calls"]})
    assert int(np.sum(rh1["cell_aneuploid"][:40])) == 40
    assert int(np.sum(rh1["cell_aneuploid"][40:])) == 0

    qp = rng.permutation(n_q)
    rp = rng.permutation(n_ref)
    gp = rng.permutation(G)
    rh2 = solvus.call_sc_cnv(Xq_h[qp][:, gp], Xr[rp][:, gp], gchr[gp], gpos[gp])
    inv_qp = np.argsort(qp)
    assert rh1["calls"] == rh2["calls"]
    assert np.array_equal(rh1["cell_aneuploid"], rh2["cell_aneuploid"][inv_qp])
    assert float(np.max(np.abs(rh1["cell_posterior"] - rh2["cell_posterior"][inv_qp]))) < 1e-10

    # 3) Pure CN-LOH (no expression CNA) recovers event and affected cells
    Xq_loh = rng.poisson(base_mu, size=(n_q, G)).astype(np.float32)
    achr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], 60)
    adp = rng.poisson(0.3, size=(n_q, n_chr * 60)).astype(np.int32)
    pa = np.full_like(adp, 0.5, dtype=np.float64)
    pa[:80, achr == "chr7"] = 0.99
    aalt = rng.binomial(adp, pa).astype(np.int32)
    rloh = solvus.call_sc_cnv(Xq_loh, Xr, gchr, gpos, allele_chr=achr, allele_dp=adp, allele_alt=aalt)
    assert {(c["chrom"], c["type"]) for c in rloh["calls"]} == {("chr7", "cnloh")}
    assert int(np.sum(rloh["cell_aneuploid"][:80])) >= 75
    assert int(np.sum(rloh["cell_aneuploid"][80:])) <= 2


def test_v050_sccnv_depth_log1p_and_binary_nulls():
    """Depth-shifted, linear-ramp, Scanpy log1p, and binary 0/1 diploid nulls return 0 calls and clean warnings."""
    rng = np.random.default_rng(2028)
    n_c, n_chr, g_per = 160, 12, 80
    G = n_chr * g_per
    gchr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], g_per)
    gpos = np.tile(np.arange(1, g_per + 1, dtype=np.int64) * 50_000, n_chr)
    base_mu = rng.lognormal(mean=0.0, sigma=0.8, size=G)
    # Depth varying across cells (3x shift + linear ramp)
    depths_r = rng.uniform(0.8, 1.2, size=(n_c, 1))
    depths_q = np.linspace(0.3, 1.2, n_c)[:, None]
    Xr = rng.poisson(base_mu[None, :] * depths_r).astype(np.float64)
    Xq = rng.poisson(base_mu[None, :] * depths_q).astype(np.float64)

    r_raw = solvus.call_sc_cnv(Xq, Xr, gchr, gpos)
    assert len(r_raw["calls"]) == 0 and int(np.sum(r_raw["cell_aneuploid"])) == 0
    assert r_raw["diagnostics"]["warnings"] == []

    # Scanpy-style normalize_total(1e4) + log1p (float32)
    def _log1p_norm(m: np.ndarray) -> np.ndarray:
        return np.log1p((m / np.maximum(m.sum(axis=1, keepdims=True), 1.0)) * 1e4).astype(np.float32)

    r_log = solvus.call_sc_cnv(_log1p_norm(Xq), _log1p_norm(Xr), gchr, gpos)
    assert len(r_log["calls"]) == 0 and int(np.sum(r_log["cell_aneuploid"])) == 0
    assert "non_integer_input" in r_log["diagnostics"]["warnings"]

    # Binary 0/1 clipped counts under depth ramp
    r_bin = solvus.call_sc_cnv((Xq > 0).astype(np.float64), (Xr > 0).astype(np.float64), gchr, gpos)
    assert len(r_bin["calls"]) == 0 and int(np.sum(r_bin["cell_aneuploid"])) == 0
    assert "binary_input" in r_bin["diagnostics"]["warnings"]



# --- Added in v0.5.0 (v050_ffpe) ---



def test_v050_twin_kappa_sub_tumor_parity():
    """Verify _twin.score_somatic_locus matches _core and honors kappa_sub_tumor < kappa_sub."""
    from solvus import _core, _twin

    ch_base = {
        "eps_f1r2": [5e-5] * 12,
        "eps_f2r1": [5e-5] * 12,
        "kappa_sub": [15000.0] * 12,
        "eps_n": [1e-4] * 12,
        "kappa_n": [9000.0] * 12,
        "rep_snv_mult": [1.0, 2.0, 8.0, 25.0],
        "rep_snv_kappa": [2500.0, 500.0, 50.0, 15.0],
        "pi_som": 1.5e-6,
    }
    lc = {
        "is_indel": False,
        "is_del": False,
        "has_normal": True,
        "ref_idx": 1,
        "alt_idx": 3,
        "rep_bin": 0,
        "k_q3_f1r2": 2,
        "n_q3_f1r2": 25,
        "k_q3_f2r1": 1,
        "n_q3_f2r1": 25,
        "t_ss_ref": 47,
        "t_ss_alt": 3,
        "t_alt_f1r2": 2,
        "t_alt_f2r1": 1,
        "t_ref_f1r2": 23,
        "t_ref_f2r1": 24,
        "t_alt_fwd": 2,
        "t_alt_rev": 1,
        "t_ref_fwd": 24,
        "t_ref_rev": 23,
        "end_ref": [2, 5, 40],
        "end_alt": [0, 0, 3],
        "clip_ref": [0, 0, 47],
        "clip_alt": [0, 0, 3],
        "bq_ref": [0, 0, 47],
        "bq_alt": [0, 0, 3],
        "mq_ref": [0, 0, 47],
        "mq_alt": [0, 0, 3],
        "nm_ref": [0, 0, 47],
        "nm_alt": [0, 0, 3],
        "n_dp": 50,
        "n_alt": 0,
    }
    c_res = _core.score_somatic_locus(lc, ch_base)
    t_res = _twin.score_somatic_locus(lc, ch_base)
    assert abs(float(c_res[0]) - float(t_res[0])) <= 1e-9
    assert abs(float(c_res[1]) - float(t_res[1])) <= 1e-9

    ch_ffpe = dict(ch_base, kappa_sub_tumor=[2000.0] * 12)
    ch_equiv = dict(ch_base, kappa_sub=[2000.0] * 12)
    t_ffpe = _twin.score_somatic_locus(lc, ch_ffpe)
    c_equiv = _core.score_somatic_locus(lc, ch_equiv)
    assert abs(float(t_ffpe[0]) - float(c_equiv[0])) <= 1e-9
    assert float(t_ffpe[0]) < float(t_res[0]) - 1.5


def test_v050_ploidy_hmm_lut_clamp_parity():
    """Verify ploidy_hmm LUT std::clamp matches exact per-site loglik on boundary alt/dp/conc."""
    from solvus import _core

    alt = np.array([-3, 0, 5, 25, 42, 100], dtype=np.int32)
    dp = np.array([20, 20, 20, 20, 40, 50], dtype=np.int32)
    ps = np.array([1, 1, 1, 0, 2, 2], dtype=np.int64)
    phase = np.array([0, 1, 0, 0, 1, 0], dtype=np.int8)
    seg_off = np.array([0, len(alt)], dtype=np.int64)
    p_grid = np.array([0.5, 0.65, 0.85, 0.999], dtype=np.float64)

    for conc in [1e-12, 25.0, 1e9]:
        for is_phased in [False, True]:
            tbl = _core.precompute_baf_table(
                alt, dp, ps if is_phased else None, phase if is_phased else None,
                seg_off, p_grid, 0.02, conc, 2
            )
            assert np.all(np.isfinite(tbl))
            for gi, pm in enumerate(p_grid):
                ref = (
                    _core.phased_baf_loglik(alt, dp, ps, phase, float(pm), 0.02, conc)
                    if is_phased
                    else _core.phased_baf_loglik(alt, dp, np.zeros_like(ps), np.zeros_like(phase), float(pm), 0.02, conc)
                )
                assert abs(float(tbl[0, gi]) - float(ref)) <= 1e-9


def test_v050_sa_cigar_overflow_safety(tmp_path):
    """Verify parse_sa_cigar_bounds safely rejects INT_MAX-overflowing and malformed SA CIGARs."""
    pysam = pytest.importorskip("pysam")
    if not getattr(_core, "HAVE_HTSLIB", False):
        pytest.skip("htslib required")

    ref_p = tmp_path / "ref.fa"
    seq = ("ACGTACGTACGTTGCATGCATGCA" * 100)[:2000]
    ref_p.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(ref_p))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(seq)}]}

    def write_bam(path, add_malformed_sa):
        raw = tmp_path / (path.stem + ".unsorted.bam")
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as out:
            for i in range(40):
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"r_{i}"
                a.flag = 99 if (i % 2 == 0) else 163
                a.reference_id = 0
                a.reference_start = 200 + (i % 10)
                a.mapping_quality = 60
                a.cigarstring = "50M50S" if (add_malformed_sa and i < 12) else "100M"
                a.query_sequence = seq[a.reference_start : a.reference_start + 100]
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                a.next_reference_id = 0
                a.next_reference_start = a.reference_start + 120
                a.template_length = 220
                if add_malformed_sa and i < 12:
                    huge_cig = "1000000M" * 2200
                    sa_val = f"chr1,500,+,{huge_cig},60,0;chr1,600,+,,60,0;chr1,700,+,999999999999M,60,0;"
                    a.set_tag("SA", sa_val)
                out.write(a)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))

    tbam = tmp_path / "T.bam"
    nbam = tmp_path / "N.bam"
    write_bam(tbam, True)
    write_bam(nbam, False)
    out_dir = tmp_path / "out"
    res = solvus.call_somatic(str(tbam), str(ref_p), str(out_dir), normal_bam=str(nbam), region="chr1:1-2000", threads=2)
    assert res["n_indels_pass"] == 0 and res["n_snvs_pass"] == 0


def test_v050_cross_chem_overdispersion_and_streaming_umi(tmp_path):
    """Verify streaming dup_probes eviction matches 1t==4t and cross-chemistry overdispersion stays calibrated."""
    pysam = pytest.importorskip("pysam")
    if not getattr(_core, "HAVE_HTSLIB", False):
        pytest.skip("htslib required")

    rng = np.random.default_rng(5050)
    bases = np.array(list("ACGT"))
    L = 4000
    seq = "".join(bases[rng.integers(0, 4, size=L)])
    ref_p = tmp_path / "ref.fa"
    ref_p.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(ref_p))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}

    def make_umi_bam(path, n_mols=120):
        raw = tmp_path / (path.stem + ".u.bam")
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as out:
            for m in range(n_mols):
                pos = 100 + (m * 25) % 3000
                for strand in ("A", "B"):
                    for c in range(2):
                        a = pysam.AlignedSegment(out.header)
                        a.query_name = f"m{m}_{strand}_{c}"
                        a.flag = 99 if strand == "A" else 163
                        a.reference_id = 0
                        a.reference_start = pos
                        a.mapping_quality = 60
                        a.cigarstring = "100M"
                        a.query_sequence = seq[pos : pos + 100]
                        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                        a.next_reference_id = 0
                        a.next_reference_start = pos + 100
                        a.template_length = 200
                        a.set_tag("MI", f"{m}/{strand}")
                        out.write(a)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))

    tbam = tmp_path / "umi_T.bam"
    nbam = tmp_path / "umi_N.bam"
    make_umi_bam(tbam, 120)
    make_umi_bam(nbam, 60)
    r1 = solvus.call_somatic(str(tbam), str(ref_p), str(tmp_path / "o1"), normal_bam=str(nbam), region="chr1:1-4000", threads=1)
    r4 = solvus.call_somatic(str(tbam), str(ref_p), str(tmp_path / "o4"), normal_bam=str(nbam), region="chr1:1-4000", threads=4)
    assert r1["duplex_detected"] is True and r4["duplex_detected"] is True
    assert r1["n_snvs_pass"] == 0 and r4["n_snvs_pass"] == 0
    assert r1["channel_summary"]["eps_ss"] == r4["channel_summary"]["eps_ss"]
    assert r1["channel_summary"]["eps_dup"] == r4["channel_summary"]["eps_dup"]


# --- Added in v0.5.0 (v050_tomode) ---

def test_tumor_only_runtime_warning_and_data_driven_dispersion(tmp_path: Path, capsys):
    """Tumor-only mode emits UserWarning + stderr + summary warning and estimates dispersion without hardcoded 2500."""
    import warnings as _warn
    import pysam

    # Build a deterministic 80 kb reference with varied non-repeat sequence
    rng = np.random.default_rng(7)
    bases = np.array(list("ACGT"))
    ref_len = 80_000
    ref_arr = bases[rng.integers(0, 4, size=ref_len)]
    ref_seq = "".join(ref_arr.tolist())
    ref_p = tmp_path / "ref.fa"
    ref_p.write_text(">chr1\n" + ref_seq + "\n")
    pysam.faidx(str(ref_p))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": ref_len}]}

    def _build_bam(path: Path, noisy_sites: set[int], seed: int):
        rrng = np.random.default_rng(seed)
        uns = path.with_suffix(".uns.bam")
        specs = [(99, +250, +370), (147, -250, -370), (163, +250, +370), (83, -250, -370)]
        with pysam.AlignmentFile(str(uns), "wb", header=header) as out:
            rlen = 120
            rid = 0
            # Tile 48x non-overlapping paired coverage across [2000, 77000)
            for start in range(2000, 77000, 30):
                sub = list(ref_seq[start:start + rlen])
                for rep in range(12):
                    seq = list(sub)
                    # Uniform iid sequencing error (~0.25% per interior base) -> pure Binomial (high kappa)
                    if rrng.random() < 0.22:
                        ep = int(rrng.integers(15, rlen - 15))
                        seq[ep] = "A" if seq[ep] != "A" else "G"
                    # Inject site-specific overdispersed k=2 errors (only 1 of 4 overlapping windows, rep<2 -> exactly 2 reads!)
                    if rep < 2:
                        for p0 in range(start + 15, start + 45):
                            if p0 in noisy_sites:
                                seq[p0 - start] = "A" if seq[p0 - start] != "A" else "C"
                    a = pysam.AlignedSegment()
                    a.query_name = f"r_{rid}"
                    rid += 1
                    a.reference_id = 0
                    a.reference_start = start
                    a.query_sequence = "".join(seq)
                    a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                    a.cigar = [(0, rlen)]
                    a.mapping_quality = 60
                    fl, dm, tl = specs[rep % 4]
                    a.flag = fl
                    a.next_reference_id = 0
                    a.next_reference_start = max(0, start + dm)
                    a.template_length = tl
                    out.write(a)
        pysam.sort("-o", str(path), str(uns))
        pysam.index(str(path))
        uns.unlink()

    clean_bam = tmp_path / "clean.bam"
    noisy_bam = tmp_path / "noisy.bam"
    _build_bam(clean_bam, set(), seed=11)
    # Inject ~2,400 site-specific k=2 overdispersed error sites across 75 kb (simulating FFPE dispersion)
    noisy_sites = set(range(3000, 75000, 30))
    _build_bam(noisy_bam, noisy_sites, seed=11)

    with pytest.warns(UserWarning, match="tumor-only mode without a matched normal"):
        sm_clean = solvus.call_somatic(str(clean_bam), str(ref_p), str(tmp_path / "out_clean"), normal_bam=None, threads=2)
    captured = capsys.readouterr()
    assert "tumor-only mode without a matched normal" in captured.err
    assert "without --germline-vcf or --pon-vcf" in captured.err
    assert any("tumor-only mode without a matched normal" in w for w in sm_clean["diagnostics"]["warnings"])

    with _warn.catch_warnings():
        _warn.simplefilter("ignore", UserWarning)
        sm_noisy = solvus.call_somatic(str(noisy_bam), str(ref_p), str(tmp_path / "out_noisy"), normal_bam=None, threads=2)

    k_clean = sm_clean["channel_summary"]["mean_kappa_sub"]
    k_noisy = sm_noisy["channel_summary"]["mean_kappa_sub"]
    assert k_clean != 2500.0, f"clean tumor-only kappa_sub fell back to hardcoded 2500: {k_clean}"
    assert sm_clean["channel_summary"]["rep_snv_kappa"][0] == k_clean
    assert k_clean > k_noisy * 2.0, f"expected clean kappa_sub ({k_clean}) >> noisy ({k_noisy})"

    # Paired mode must NOT emit the tumor-only runtime warning
    with _warn.catch_warnings(record=True) as rec:
        _warn.simplefilter("always")
        sm_paired = solvus.call_somatic(
            str(clean_bam), str(ref_p), str(tmp_path / "out_paired"), normal_bam=str(clean_bam), threads=2
        )
    assert not any("tumor-only mode" in str(w.message) for w in rec)
    assert not any("tumor-only mode" in w for w in sm_paired["diagnostics"]["warnings"])


def test_tumor_only_pop_af_pon_and_thread_invariance(tmp_path: Path):
    """Tumor-only INFO/AF Hardy-Weinberg rescues clonal somatic SNVs, preserves AF=1e-6 hotspots, filters PON, and is 1t==4t exact."""
    import gzip
    import warnings as _warn
    import pysam

    rng = np.random.default_rng(19)
    bases = np.array(list("ACGT"))
    ref_len = 60_000
    ref_arr = bases[rng.integers(0, 4, size=ref_len)]
    ref_seq = "".join(ref_arr.tolist())
    ref_p = tmp_path / "ref.fa"
    ref_p.write_text(">chr1\n" + ref_seq + "\n")
    pysam.faidx(str(ref_p))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": ref_len}]}

    def _alt(b: str) -> str:
        return "A" if b != "A" else "G"

    # 200 germline homs (VAF 1.0) in germline_vcf
    hom_sites = [2512 + 120 * i for i in range(200)]
    unlisted_ghet = 31_012  # VAF 0.50, NOT in germline_vcf -> must STAY GERMLINE (absence != somatic!)
    common_ghet = 33_012    # VAF 0.25, in germline_vcf with AF=0.25 -> GERMLINE via HWE prior
    som_sites = [35_012 + 250 * i for i in range(30)]  # VAF 0.167 (100% interior), NOT in germline_vcf -> PASS
    rare_hot = 44_012       # VAF 0.167, in germline_vcf with ultra-rare AF=1e-6 -> preserved PASS!
    pon_art = 46_012        # VAF 0.167, in pon_vcf -> ARTIFACT_SHARED!

    uns = tmp_path / "T.uns.bam"
    tbam = tmp_path / "T.bam"
    specs = [(99, +250, +350), (147, -250, -350), (163, +250, +350), (83, -250, -350)]
    with pysam.AlignmentFile(str(uns), "wb", header=header) as out:
        rlen = 100
        rid = 0
        # 64x non-overlapping paired depth over [2000, 56000) with balanced F1R2/F2R1 & fwd/rev strands
        for start in range(2000, 55000, 25):
            win_idx = ((start - 2000) // 25) % 2
            sub_reps = (0, 1) if win_idx == 0 else (2, 3)
            for rep in range(16):
                seq = list(ref_seq[start:start + rlen])
                for p0 in hom_sites:
                    if start <= p0 < start + rlen:
                        seq[p0 - start] = _alt(seq[p0 - start])
                if start <= unlisted_ghet < start + rlen and (rep < 8):
                    seq[unlisted_ghet - start] = _alt(seq[unlisted_ghet - start])
                if start <= common_ghet < start + rlen and (rep < 4):
                    seq[common_ghet - start] = _alt(seq[common_ghet - start])
                for sp in som_sites:
                    if start <= sp < start + rlen and (rep in sub_reps):
                        seq[sp - start] = _alt(seq[sp - start])
                if start <= rare_hot < start + rlen and (rep in sub_reps):
                    seq[rare_hot - start] = _alt(seq[rare_hot - start])
                if start <= pon_art < start + rlen and (rep in sub_reps):
                    seq[pon_art - start] = _alt(seq[pon_art - start])
                a = pysam.AlignedSegment()
                a.query_name = f"r_{rid}"
                rid += 1
                a.reference_id = 0
                a.reference_start = start
                a.query_sequence = "".join(seq)
                a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                a.cigar = [(0, rlen)]
                a.mapping_quality = 60
                fl, dm, tl = specs[rep % 4]
                a.flag = fl
                a.next_reference_id = 0
                a.next_reference_start = max(0, start + dm)
                a.template_length = tl
                out.write(a)
    pysam.sort("-o", str(tbam), str(uns))
    pysam.index(str(tbam))
    uns.unlink()

    gvcf = tmp_path / "germ.vcf.gz"
    g_lines = [
        "##fileformat=VCFv4.3",
        f"##contig=<ID=chr1,length={ref_len}>",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Population allele frequency">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]
    for p0 in hom_sites:
        rb = ref_seq[p0]
        g_lines.append(f"chr1\t{p0 + 1}\t.\t{rb}\t{_alt(rb)}\t50\tPASS\tAF=0.50")
    g_lines.append(f"chr1\t{common_ghet + 1}\t.\t{ref_seq[common_ghet]}\t{_alt(ref_seq[common_ghet])}\t50\tPASS\tAF=0.25")
    g_lines.append(f"chr1\t{rare_hot + 1}\t.\t{ref_seq[rare_hot]}\t{_alt(ref_seq[rare_hot])}\t50\tPASS\tAF=0.000001")
    with gzip.open(gvcf, "wt") as f:
        f.write("\n".join(g_lines) + "\n")

    pvcf = tmp_path / "pon.vcf"
    p_lines = [
        "##fileformat=VCFv4.3",
        f"##contig=<ID=chr1,length={ref_len}>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        f"chr1\t{pon_art + 1}\t.\t{ref_seq[pon_art]}\t{_alt(ref_seq[pon_art])}\t50\tPASS\t.",
    ]
    pvcf.write_text("\n".join(p_lines) + "\n")

    out1 = tmp_path / "out_1t"
    out4 = tmp_path / "out_4t"
    with _warn.catch_warnings():
        _warn.simplefilter("ignore", UserWarning)
        sm1 = solvus.call_somatic(str(tbam), str(ref_p), str(out1), normal_bam=None, germline_vcf=str(gvcf), pon_vcf=str(pvcf), threads=1)
        sm4 = solvus.call_somatic(str(tbam), str(ref_p), str(out4), normal_bam=None, germline_vcf=str(gvcf), pon_vcf=str(pvcf), threads=4)

    assert sm1 == sm4
    assert gzip.open(out1 / "somatic.vcf.gz", "rt").read() == gzip.open(out4 / "somatic.vcf.gz", "rt").read()
    assert any("--germline-vcf" in w and "--pon-vcf" in w for w in sm1["diagnostics"]["warnings"])

    pass_pos = set()
    with gzip.open(out1 / "somatic.vcf.gz", "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            c = ln.rstrip("\n").split("\t")
            if c[6] == "PASS":
                pass_pos.add(int(c[1]))
    assert (som_sites[0] + 1) in pass_pos, f"subclonal somatic SNV missed: {pass_pos}"
    assert (rare_hot + 1) in pass_pos, f"ultra-rare AF=1e-6 somatic hotspot wrongly filtered: {pass_pos}"
    assert (unlisted_ghet + 1) not in pass_pos, f"unlisted germline het at VAF=0.50 wrongly called PASS: {pass_pos}"
    assert (common_ghet + 1) not in pass_pos, f"common AF=0.25 germline het wrongly called PASS: {pass_pos}"
    assert (pon_art + 1) not in pass_pos, f"PON artifact wrongly called PASS: {pass_pos}"


def test_sym_ghet_twin_properties():
    """Symmetric tumor-only germline BAF prior reduces to Beta(35, 35) at b=0.5 and shifts mass cleanly at b=0.35."""
    from solvus import _twin

    lw_dip = _twin._make_sym_ghet_logw(0.5)
    lw_b35 = _twin._make_vaf_logw(35.0, 35.0)
    assert all(abs(a - b) < 1e-12 for a, b in zip(lw_dip, lw_b35))
    lw_tri = _twin._make_sym_ghet_logw(0.35)
    # Normalization check
    assert abs(sum(math.exp(x) for x in lw_tri) - 1.0) < 1e-12
    # At b=0.35, density at 0.35 and 0.60-0.72 exceeds diploid Beta(35,35)
    idx_35 = _twin._VAF_PTS.index(0.35)
    assert lw_tri[idx_35] > lw_dip[idx_35] + 1.0



# --- Added in v0.5.0 (v050_ampliseq_e) ---


def test_v050_strand_end_geometry_and_shared_abs_twin_parity():
    """Verify exact C++/_twin parity and mathematical behavior of locus-geometry strand/end & H_shared_abs."""
    rng = np.random.default_rng(202612)
    max_diff = 0.0
    for _ in range(100):
        nf = int(rng.integers(0, 60))
        nr = int(rng.integers(0, 60))
        kf = int(rng.integers(0, nf + 1)) if nf > 0 else 0
        kr = int(rng.integers(0, nr + 1)) if nr > 0 else 0
        if kf + kr == 0:
            kf = 1
            nf = max(nf, 1)
        kt = kf + kr
        rt = (nf - kf) + (nr - kr)
        kf1 = int(rng.integers(0, kt + 1))
        kf2 = kt - kf1
        rf1 = int(rng.integers(0, rt + 1))
        rf2 = rt - rf1
        ea = rng.multinomial(kt, [0.1, 0.2, 0.7]).tolist()
        er = rng.multinomial(rt, [0.06, 0.12, 0.82]).tolist()
        counts = {
            "is_indel": bool(rng.integers(0, 2)),
            "is_del": bool(rng.integers(0, 2)),
            "has_normal": bool(rng.integers(0, 2)),
            "ref_idx": 0,
            "alt_idx": 2,
            "rep_bin": int(rng.integers(0, 4)),
            "indel_len": int(rng.integers(1, 6)),
            "k_q": [0, 0, 0],
            "n_q": [0, 0, 0],
            "k_q3_f1r2": kf1,
            "n_q3_f1r2": kf1 + rf1,
            "k_q3_f2r1": kf2,
            "n_q3_f2r1": kf2 + rf2,
            "t_ss_ref": rt,
            "t_ss_alt": kt,
            "t_other_alt": 0,
            "t_alt_f1r2": kf1,
            "t_alt_f2r1": kf2,
            "t_ref_f1r2": rf1,
            "t_ref_f2r1": rf2,
            "t_alt_fwd": kf,
            "t_alt_rev": kr,
            "t_ref_fwd": nf - kf,
            "t_ref_rev": nr - kr,
            "end_ref": er,
            "end_alt": ea,
            "clip_ref": er,
            "clip_alt": ea,
            "bq_ref": er,
            "bq_alt": ea,
            "mq_ref": er,
            "mq_alt": ea,
            "nm_ref": er,
            "nm_alt": ea,
            "n_dp": int(rng.integers(0, 200)),
            "n_alt": int(rng.integers(0, 12)),
        }
        ch = {
            "pi_som": float(10.0 ** rng.uniform(-6, -4)),
            "pi_art_strand": float(10.0 ** rng.uniform(-7, -5)),
            "pi_art_end": float(10.0 ** rng.uniform(-7, -4)),
            "pi_art_shared": float(10.0 ** rng.uniform(-7, -5)),
            "tin_fraction": float(rng.choice([0.0, 0.1])),
        }
        c_res = _core.score_somatic_locus(counts, ch)
        p_res = _twin.score_somatic_locus(counts, ch)
        for a, b in zip(c_res, p_res):
            if math.isfinite(a) and math.isfinite(b):
                max_diff = max(max_diff, abs(a - b))
    assert max_diff <= 1e-9

    # Single-strand amplicon site (ref+alt both 100% forward, Jeffreys str_prior_t=1.0) must PASS cleanly
    amp_counts = {
        "is_indel": False, "is_del": False, "has_normal": True,
        "ref_idx": 1, "alt_idx": 3, "rep_bin": 0, "indel_len": 1,
        "k_q": [0, 0, 0], "n_q": [0, 0, 0],
        "k_q3_f1r2": 125, "n_q3_f1r2": 400, "k_q3_f2r1": 125, "n_q3_f2r1": 400,
        "t_ss_ref": 550, "t_ss_alt": 250, "t_other_alt": 0,
        "t_alt_f1r2": 125, "t_alt_f2r1": 125, "t_ref_f1r2": 275, "t_ref_f2r1": 275,
        "t_alt_fwd": 250, "t_alt_rev": 0, "t_ref_fwd": 550, "t_ref_rev": 0,
        "end_ref": [0, 0, 550], "end_alt": [0, 0, 250],
        "clip_ref": [0, 0, 550], "clip_alt": [0, 0, 250],
        "bq_ref": [0, 0, 550], "bq_alt": [0, 0, 250],
        "mq_ref": [0, 0, 550], "mq_alt": [0, 0, 250],
        "nm_ref": [0, 0, 550], "nm_alt": [0, 0, 250],
        "n_dp": 600, "n_alt": 0,
    }
    _, post_amp, *_ = _twin.score_somatic_locus(amp_counts, {"pi_som": 1e-4, "str_prior_t": 1.0})
    assert post_amp > 0.99

    # Balanced-F1R2/F2R1 strand-artifact trap (50/50 ref, 100% fwd alt) must be rejected even at str_prior_t=1.0
    trap_counts = dict(amp_counts)
    trap_counts.update({
        "k_q3_f1r2": 11, "n_q3_f1r2": 57, "k_q3_f2r1": 11, "n_q3_f2r1": 57,
        "t_ss_ref": 92, "t_ss_alt": 22, "t_alt_f1r2": 11, "t_alt_f2r1": 11,
        "t_ref_f1r2": 46, "t_ref_f2r1": 46, "t_alt_fwd": 22, "t_alt_rev": 0,
        "t_ref_fwd": 46, "t_ref_rev": 46, "end_ref": [0, 0, 92], "end_alt": [0, 0, 22],
        "clip_ref": [0, 0, 92], "clip_alt": [0, 0, 22], "bq_ref": [0, 0, 92], "bq_alt": [0, 0, 22],
        "mq_ref": [0, 0, 92], "mq_alt": [0, 0, 22], "nm_ref": [0, 0, 92], "nm_alt": [0, 0, 22],
    })
    _, post_trap, *_ = _twin.score_somatic_locus(trap_counts, {"pi_som": 1e-4, "str_prior_t": 1.0})
    assert post_trap < 0.05

    # Clean-interior alt against primer-end ref must never invert ARTIFACT_END
    clean_int = dict(amp_counts)
    clean_int.update({
        "t_alt_fwd": 125, "t_alt_rev": 125, "t_ref_fwd": 275, "t_ref_rev": 275,
        "end_ref": [300, 5, 245], "end_alt": [0, 0, 250],
    })
    _, post_int, *_ = _twin.score_somatic_locus(clean_int, {"pi_som": 1e-4})
    assert post_int > 0.99

    # Dropout shared artifact (t_alt=26/27, n_alt=15/280, log_tn_loc=0) rejected by H_shared_abs;
    # 0.5x CNV deletion with 20% TiN preserved
    drop_counts = dict(amp_counts)
    drop_counts.update({
        "k_q3_f1r2": 13, "n_q3_f1r2": 14, "k_q3_f2r1": 13, "n_q3_f2r1": 13,
        "t_ss_ref": 1, "t_ss_alt": 26, "t_alt_f1r2": 13, "t_alt_f2r1": 13,
        "t_ref_f1r2": 1, "t_ref_f2r1": 0, "t_alt_fwd": 13, "t_alt_rev": 13,
        "t_ref_fwd": 1, "t_ref_rev": 0, "end_ref": [0, 0, 1], "end_alt": [0, 0, 26],
        "clip_ref": [0, 0, 1], "clip_alt": [0, 0, 26], "bq_ref": [0, 0, 1], "bq_alt": [0, 0, 26],
        "mq_ref": [0, 0, 1], "mq_alt": [0, 0, 26], "nm_ref": [0, 0, 1], "nm_alt": [0, 0, 26],
        "n_dp": 280, "n_alt": 15, "log_tn_loc": 0.0,
    })
    _, post_drop, *_ = _twin.score_somatic_locus(drop_counts, {"pi_som": 1e-4, "pi_art_shared_abs": 1e-8})
    assert post_drop < 0.01


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_v050_high_depth_indel_realign_rc_symmetry(tmp_path: Path):
    """High-depth (>400x) somatic indel keeps balanced strand tallies and passes identically under reverse complement."""
    pysam = pytest.importorskip("pysam")
    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    rng = np.random.default_rng(777)
    L = 16_000
    seq = "".join(rng.choice(list("ACGT"), size=L))
    seq = seq[:7980] + "GCTAGTCATGCAATCGATGCTAGTCATGCAGTCAGTGCAT" + seq[8020:]
    seq_rc = seq.translate(comp)[::-1]
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrS", "LN": L}]})

    def run_orient(is_rc: bool):
        s_use = seq_rc if is_rc else seq
        del_s = (L - 8004) if is_rc else 8001
        tag = "rc" if is_rc else "fw"
        fa = tmp_path / f"{tag}.fa"
        fa.write_text(f">chrS\n{s_use}\n", encoding="utf-8")
        pysam.faidx(str(fa))
        tb, nb = tmp_path / f"{tag}_T.bam", tmp_path / f"{tag}_N.bam"
        for is_tum, bp in ((True, tb), (False, nb)):
            recs = []
            for p in range(400, L - 400, 120):
                for k in range(20):
                    st = p + (k * 3) % 60
                    rlen = 120
                    if st + rlen >= L:
                        continue
                    m = k % 4
                    is_rev, is_r1 = (m >= 2), (m in (0, 2))
                    a = pysam.AlignedSegment(hdr)
                    a.query_name = f"bg_{p}_{k}"
                    a.query_sequence = s_use[st : st + rlen]
                    a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                    a.reference_id = 0
                    a.reference_start = st
                    a.mapping_quality = 60
                    a.cigar = [(0, rlen)]
                    a.flag = 0x1 | 0x2 | (0x40 if is_r1 else 0x80) | (0x10 if is_rev else 0x20)
                    a.next_reference_id = 0
                    a.next_reference_start = st + 150 if not is_rev else max(0, st - 150)
                    a.template_length = 270 if not is_rev else -270
                    recs.append(a)
            for i in range(600):
                rlen = 120
                is_alt = is_tum and (i % 2 == 0)
                st = del_s - 60 + ((i % 20) - 10)
                m = i % 4
                is_rev, is_r1 = (m >= 2), (m in (0, 2))
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"ind_{i}"
                a.reference_id = 0
                a.reference_start = st
                a.mapping_quality = 60
                if is_alt:
                    l_arm = del_s - st
                    r_arm = rlen - l_arm
                    a.query_sequence = s_use[st:del_s] + s_use[del_s + 3 : del_s + 3 + r_arm]
                    a.cigar = [(0, l_arm), (2, 3), (0, r_arm)]
                else:
                    a.query_sequence = s_use[st : st + rlen]
                    a.cigar = [(0, rlen)]
                a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                a.flag = 0x1 | 0x2 | (0x40 if is_r1 else 0x80) | (0x10 if is_rev else 0x20)
                a.next_reference_id = 0
                a.next_reference_start = st + 150 if not is_rev else max(0, st - 150)
                a.template_length = 270 if not is_rev else -270
                recs.append(a)
            recs.sort(key=lambda r: r.reference_start)
            with pysam.AlignmentFile(str(bp), "wb", header=hdr) as out_b:
                for r in recs:
                    out_b.write(r)
            pysam.index(str(bp))
        solvus.call_somatic(str(tb), str(fa), str(tmp_path / f"out_{tag}"), normal_bam=str(nb), threads=2)
        calls = []
        with gzip.open(tmp_path / f"out_{tag}/somatic.vcf.gz", "rt") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    continue
                c = ln.rstrip("\n").split("\t")
                if c[6] == "PASS":
                    inf = dict(kv.split("=", 1) for kv in c[7].split(";") if "=" in kv)
                    calls.append((c[3], c[4], inf["STRAND"], float(inf["POST"])))
        return calls

    c_fw = run_orient(False)
    c_rc = run_orient(True)
    assert len(c_fw) == 1 and len(c_rc) == 1
    assert c_fw[0][2] == "150,150" and c_rc[0][2] == "150,150"
    assert abs(c_fw[0][3] - c_rc[0][3]) < 1e-4


def test_v050_d1_d3_unmarked_dup_diagnostic_and_binomial_limit_key(tmp_path):
    """D3 flags 0x400-absent BAMs with elevated duplicate rate (pure diagnostic); D1 exposes binomial limit key."""
    import shutil
    import subprocess
    if shutil.which("samtools") is None:
        pytest.skip("samtools not installed")
    fa = tmp_path / "r.fa"
    seq = ("ACGT" * 2500)
    fa.write_text(f">chr1\n{seq}\n")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    def _mk_bam(path, n_pairs, dup_frac, mark_flag=False):
        sam = tmp_path / (path.name + ".sam")
        hdr = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:10000\n@RG\tID:r\tSM:s\n"
        recs = []
        rseq = "A" * 50
        rq = "I" * 50
        n_dup = int(n_pairs * dup_frac)
        for i in range(n_pairs):
            pos = 100 + ((i // 2) * 3 if i < 2 * n_dup else i * 3)
            mpos = pos + 150
            fl = 99 | (0x400 if (mark_flag and i < 2 * n_dup and i % 2 == 1) else 0)
            recs.append((pos, f"q{i}\t{fl}\tchr1\t{pos}\t60\t50M\t=\t{mpos}\t200\t{seq[pos-1:pos+49]}\t{rq}\tRG:Z:r\n"))
            fl2 = 147 | (0x400 if (mark_flag and i < 2 * n_dup and i % 2 == 1) else 0)
            recs.append((mpos, f"q{i}\t{fl2}\tchr1\t{mpos}\t60\t50M\t=\t{pos}\t-200\t{seq[mpos-1:mpos+49]}\t{rq}\tRG:Z:r\n"))
        recs.sort(key=lambda x: x[0])
        sam.write_text(hdr + "".join(x[1] for x in recs))
        subprocess.run(["samtools", "view", "-b", "-o", str(path), str(sam)], check=True)
        subprocess.run(["samtools", "index", str(path)], check=True)
    bu = tmp_path / "unmk.bam"; bm = tmp_path / "mark.bam"
    _mk_bam(bu, 1500, 0.25, False); _mk_bam(bm, 1500, 0.25, True)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        smu = solvus.call_somatic(str(bu), str(fa), str(tmp_path / "ou"), region="chr1:1-10000", threads=1)
        smm = solvus.call_somatic(str(bm), str(fa), str(tmp_path / "om"), region="chr1:1-10000", threads=1)
    assert any("0x400" in w for w in smu["diagnostics"]["warnings"]), smu["diagnostics"]["warnings"]
    assert not any("0x400" in w for w in smm["diagnostics"]["warnings"]), smm["diagnostics"]["warnings"]
    assert "kappa_sub_at_binomial_limit" in smu["diagnostics"]
