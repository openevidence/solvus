"""Combined v0.5.0 ploidy & low-purity regression tests (box-t4, dynamic sigma_p, near-0.5 quadrature, exact 2D BF, microhap QNAME dedup)."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

import solvus


def test_v050_box_t4_density_limits_and_flat_uniform_lrr_null():
    """Exact boxcar-t4 density integrates to 1, matches t4 at alpha=0, and eliminates uniform/platykurtic LRR FPs."""
    from solvus import ploidy as pm

    xs = np.linspace(-3.0, 3.0, 60001, dtype=np.float64)
    dx = float(xs[1] - xs[0])
    sig = np.full_like(xs, 0.02)
    lp0 = pm._box_t4_logpdf(xs, sig, 0.0)
    ref_t4 = pm._STUDENT_T_C - np.log(sig) - 2.5 * np.log1p((xs * xs) / (4.0 * sig * sig))
    assert np.allclose(lp0, ref_t4, rtol=1.0e-12, atol=1.0e-12)
    for alpha in pm._LRR_BOX_ALPHAS:
        lp = pm._box_t4_logpdf(xs, sig, alpha)
        assert np.all(np.isfinite(lp))
        assert abs(float(np.sum(np.exp(lp)) * dx) - 1.0) < 2.0e-3

    # Flat uniform-LRR nulls across sizes S=160 and S=640 (plus Beta(2,2), arcsine Beta(0.5,0.5), and ramped LRR)
    for hw in (0.02, 0.05):
        for S in (160, 640):
            rng = np.random.default_rng(75000 + int(hw * 1000) * 100 + S)
            lrr = rng.uniform(-hw, hw, S)
            s_seg = np.repeat(np.arange(S, dtype=np.int32), 100)
            s_dp = rng.poisson(50, s_seg.size).astype(np.int32)
            s_alt = rng.binomial(s_dp, 0.5).astype(np.int32)
            res = solvus.infer_cnv_ploidy(lrr, np.ones(S), s_seg, s_dp, s_alt, threads=4)
            assert res["purity"] == 0.0 and res["ploidy"] == 2.0 and not res["is_wgd"], f"Unif({hw}) S={S}: {res}"
            assert res["dll_null"] < 0.0, f"expected strictly negative dll_null on Unif({hw}) S={S}, got {res['dll_null']}"

    for name, gen in [
        ("beta_2_2", lambda r, S: (r.beta(2.0, 2.0, S) - 0.5) * 0.10),
        ("beta_05_05", lambda r, S: (r.beta(0.5, 0.5, S) - 0.5) * 0.10),
        ("ramped", lambda r, S: np.linspace(-0.04, 0.04, S) + r.normal(0.0, 0.01, S)),
    ]:
        S = 320
        rng = np.random.default_rng(76000 + len(name) * 100)
        lrr = gen(rng, S)
        s_seg = np.repeat(np.arange(S, dtype=np.int32), 100)
        s_dp = rng.poisson(50, s_seg.size).astype(np.int32)
        s_alt = rng.binomial(s_dp, 0.5).astype(np.int32)
        res = solvus.infer_cnv_ploidy(lrr, np.ones(S), s_seg, s_dp, s_alt, threads=4)
        assert res["purity"] == 0.0 and res["ploidy"] == 2.0 and not res["is_wgd"], f"{name}: {res}"


def test_v050_data_driven_sigma_p_grid_extreme_baf_jitter_and_no_cliff():
    """Self-calibrating sigma_p grid eliminates false calls up to sp=0.35 and stays flat across 0.5x/2x multiplier."""
    from solvus import ploidy as pm

    S = 20
    s_seg = np.repeat(np.arange(S, dtype=np.int32), 400)
    w = np.ones(S, dtype=np.float64)
    orig_mult = pm._SIGMA_P_HI_MULT
    try:
        for mult in (1.0, 2.0, 4.0):
            pm._SIGMA_P_HI_MULT = mult
            for sp in (0.10, 0.25, 0.35):
                for seed in (8501, 8502):
                    rng = np.random.default_rng(seed + int(sp * 1000))
                    lrr = rng.normal(0.0, 0.008, S)
                    s_dp = rng.poisson(45, s_seg.size).astype(np.int32)
                    seg_p = np.clip(0.5 + np.abs(rng.normal(0.0, sp, S)), 0.5, 0.995)
                    s_p = np.where(rng.random(s_seg.size) < 0.5, seg_p[s_seg], 1.0 - seg_p[s_seg])
                    s_alt = rng.binomial(s_dp, s_p).astype(np.int32)
                    res = solvus.infer_cnv_ploidy(lrr, w, s_seg, s_dp, s_alt, threads=4)
                    assert res["purity"] == 0.0 and res["ploidy"] == 2.0 and not res["is_wgd"], (
                        f"mult={mult} sp={sp} seed={seed}: {res}"
                    )
    finally:
        pm._SIGMA_P_HI_MULT = orig_mult

    # Pure-Python fallback (_core=None) with extreme BAF jitter and flat LRR
    rng = np.random.default_rng(8600)
    S_py = 12
    s_seg_py = np.repeat(np.arange(S_py, dtype=np.int32), 200)
    lrr_py = rng.uniform(-0.03, 0.03, S_py)
    s_dp_py = rng.poisson(45, s_seg_py.size).astype(np.int32)
    seg_p_py = np.clip(0.5 + np.abs(rng.normal(0.0, 0.20, S_py)), 0.5, 0.995)
    s_p_py = np.where(rng.random(s_seg_py.size) < 0.5, seg_p_py[s_seg_py], 1.0 - seg_p_py[s_seg_py])
    s_alt_py = rng.binomial(s_dp_py, s_p_py).astype(np.int32)
    orig_core = pm._core
    try:
        pm._core = None
        res_py = pm.infer_cnv_ploidy(lrr_py, np.ones(S_py), s_seg_py, s_dp_py, s_alt_py, threads=1)
        assert res_py["purity"] == 0.0 and res_py["ploidy"] == 2.0 and not res_py["is_wgd"], f"py fallback: {res_py}"
    finally:
        pm._core = orig_core


def test_v050_baf_quadrature_convergence_and_cauchy_segment_location():
    """Near-0.5 BAF quadrature converges cleanly under 2x refinement and Cauchy M-estimator beats median on Gaussian LRR."""
    from solvus import ploidy as pm
    from solvus import somatic as smod

    rng = np.random.default_rng(5051)
    S, m = 24, 400
    s_seg = np.repeat(np.arange(S, dtype=np.int32), m)
    s_dp = np.maximum(rng.poisson(45, S * m), 10).astype(np.int32)
    pm_true = np.where(np.arange(S) < 12, 0.535, 0.500)
    p_i = np.where(rng.random(S * m) < 0.5, pm_true[s_seg], 1.0 - pm_true[s_seg])
    s_alt = rng.binomial(s_dp, p_i).astype(np.int32)
    lrr = np.where(np.arange(S) < 12, -0.025, 0.025) + rng.normal(0.0, 0.010, S)
    w = np.ones(S, dtype=np.float64)

    r200 = pm.infer_cnv_ploidy(lrr, w, s_seg, s_dp, s_alt, threads=2)
    pg400, dp400 = pm._make_baf_quad_grid(400)
    orig_pg, orig_pw, orig_lw = pm._BAF_P_GRID, pm._BAF_P_WEIGHTS, pm._BAF_P_LOG_W
    try:
        pm._BAF_P_GRID = pg400
        pm._BAF_P_WEIGHTS = dp400
        pm._BAF_P_LOG_W = np.log(np.maximum(dp400 / float(pg400[-1] - pg400[0]), 1.0e-300))
        r400 = pm.infer_cnv_ploidy(lrr, w, s_seg, s_dp, s_alt, threads=2)
    finally:
        pm._BAF_P_GRID, pm._BAF_P_WEIGHTS, pm._BAF_P_LOG_W = orig_pg, orig_pw, orig_lw
    # End-to-end convergence (includes Nyquist s_floor refining 2x with 400 pts)
    assert abs(float(r200["dll_null"]) - float(r400["dll_null"])) < 0.25, (r200["dll_null"], r400["dll_null"])
    # Pure BAF quadrature convergence at fixed sigma_p_grid (< 0.05 nats)
    orig_spfn = pm._sigma_p_grid_for_sample
    fixed_sp = (0.0, 0.004, 0.008, 0.014, 0.022, 0.035)
    try:
        pm._sigma_p_grid_for_sample = lambda btv, pg, lbo: fixed_sp
        f200 = pm.infer_cnv_ploidy(lrr, w, s_seg, s_dp, s_alt, threads=2)
        pm._BAF_P_GRID, pm._BAF_P_WEIGHTS = pg400, dp400
        pm._BAF_P_LOG_W = np.log(np.maximum(dp400 / float(pg400[-1] - pg400[0]), 1.0e-300))
        f400 = pm.infer_cnv_ploidy(lrr, w, s_seg, s_dp, s_alt, threads=2)
    finally:
        pm._sigma_p_grid_for_sample = orig_spfn
        pm._BAF_P_GRID, pm._BAF_P_WEIGHTS, pm._BAF_P_LOG_W = orig_pg, orig_pw, orig_lw
    assert abs(float(f200["dll_null"]) - float(f400["dll_null"])) < 0.05, (f200["dll_null"], f400["dll_null"])

    errs_med, errs_cauchy = [], []
    for _ in range(200):
        x = rng.normal(0.0, 0.03, size=12)
        errs_med.append(float(np.median(x)) ** 2)
        errs_cauchy.append(smod._cauchy_segment_location(x) ** 2)
    assert float(np.mean(errs_cauchy)) < float(np.mean(errs_med))
    x_out = np.concatenate([rng.normal(0.0, 0.01, size=10), [1.5, -1.5]])
    assert abs(smod._cauchy_segment_location(x_out)) < 0.02


def test_v050_microhap_single_link_and_singleton_qname_dedup(tmp_path: Path):
    """Exact LLR phasing accepts clean 1-link edges and QNAME-dedups both blocks and singletons."""
    import pysam
    from solvus import _core

    if not (getattr(_core, "HAVE_HTSLIB", False) and hasattr(_core, "collapse_microhaplotypes_htslib")):
        pytest.skip("htslib micro-haplotype helper not compiled")

    ref_p = tmp_path / "ref.fa"
    ref_p.write_text(">chr1\n" + ("A" * 600) + "\n", encoding="utf-8")
    pysam.faidx(str(ref_p))
    header = {"HD": {"VN": "1.6"}, "SQ": [{"LN": 600, "SN": "chr1"}]}

    def _mk_read(qn: str, start: int, seq_s: str, flag: int = 0):
        a = pysam.AlignedSegment()
        a.query_name = qn
        a.query_sequence = seq_s
        a.flag = flag
        a.reference_id = 0
        a.reference_start = start
        a.mapping_quality = 60
        a.cigar = ((0, len(seq_s)),)
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq_s))
        return a

    n_bam = tmp_path / "n.bam"
    n_reads = []
    s_cg = list("A" * 60)
    s_cg[10] = "C"
    s_cg[30] = "G"
    n_reads.append(_mk_read("nb_bridge", 90, "".join(s_cg)))
    for i in range(6):
        n_reads.append(_mk_read(f"n100_a_{i}", 90, "A" * 10 + "C" + "A" * 9))
        n_reads.append(_mk_read(f"n120_a_{i}", 115, "A" * 5 + "G" + "A" * 14))
        n_reads.append(_mk_read(f"n400_a_{i}", 390, "A" * 10 + "T" + "A" * 10))
    n_reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(n_bam), "wb", header=header) as fh:
        for r in n_reads:
            fh.write(r)
    pysam.index(str(n_bam))

    t_bam = tmp_path / "t.bam"
    with pysam.AlignmentFile(str(t_bam), "wb", header=header) as fh:
        for i in range(12):
            s_t = list("A" * 60)
            if i < 9:
                s_t[10] = "C"
                s_t[30] = "G"
            fh.write(_mk_read(f"tb_{i}", 90, "".join(s_t)))
        for i in range(10):
            base = "T" if i < 6 else "A"
            fh.write(_mk_read(f"ts_{i}", 390, "A" * 10 + base + "A" * 10, flag=0x43))
            fh.write(_mk_read(f"ts_{i}", 390, "A" * 10 + base + "A" * 10, flag=0x83))
    pysam.index(str(t_bam))

    seg, dp, alt = _core.collapse_microhaplotypes_htslib(
        str(t_bam), str(n_bam), str(ref_p), ["chr1"],
        np.array([0, 0, 0], dtype=np.int32),
        np.array([100, 120, 400], dtype=np.int64),
        np.array([12, 12, 20], dtype=np.int32),
        np.array([9, 9, 12], dtype=np.int32),
        2,
    )
    pairs = sorted(zip(dp.tolist(), alt.tolist()))
    assert pairs == [(10, 6), (12, 9)], f"expected [(10, 6), (12, 9)], got {pairs}"


def test_v050_exact_bf_rejects_high_jitter_and_detects_low_purity_post_wgd():
    """Exact 2D marginal Bayes factor rejects sp=0.10 and two-point sp=0.08 nulls while detecting 10% post-WGD."""
    from solvus import ploidy as pm

    for kind, sd in [("sp10", 10311), ("2pt08", 10695)]:
        rng = np.random.default_rng(sd)
        S = 40
        lrr = rng.normal(0.0, 0.015, size=S)
        lrr -= math.log2(max(float(np.mean(2.0 ** np.clip(lrr, -3.0, 3.0))), 1e-4))
        dps = np.abs(rng.normal(0.0, 0.10, size=S)) if kind == "sp10" else rng.choice([0.0, 0.08], size=S)
        ps = np.clip(0.5 + dps, 0.5, 0.95)
        s_seg = np.repeat(np.arange(S, dtype=np.int32), 400)
        s_dp = np.maximum(rng.poisson(40, S * 400), 8).astype(np.int32)
        p_i = 0.5 + rng.choice([-1.0, 1.0], S * 400) * (ps[s_seg] - 0.5)
        s_alt = rng.binomial(s_dp, p_i).astype(np.int32)
        res = pm.infer_cnv_ploidy(lrr, np.ones(S), s_seg, s_dp, s_alt, threads=2)
        assert res["purity"] == 0.0 and res["ploidy"] == 2.0 and not res["is_wgd"], f"{kind}: {res}"

    rng_t = np.random.default_rng(5052)
    states = [(2, 0)] * 20 + [(2, 2)] * 8 + [(3, 0)] * 7 + [(2, 1)] * 5 + [(1, 1)] * 4 + [(1, 0)] * 2
    na = np.array([a for a, _ in states], dtype=np.int32)
    nb = np.array([b for _, b in states], dtype=np.int32)
    ct = (na + nb).astype(np.float64)
    psi = float(ct.mean())
    rho = 0.072
    S_t = len(states)
    ds = rho * ct + 2.0 * (1.0 - rho)
    dg = rho * psi + 2.0 * (1.0 - rho)
    lrr_t = np.log2(ds / dg) + rng_t.normal(0.0, 0.012, S_t)
    s_seg = np.repeat(np.arange(S_t, dtype=np.int32), 500)
    s_dp = np.maximum(rng_t.poisson(50, S_t * 500), 10).astype(np.int32)
    pm_t = (rho * na + (1.0 - rho)) / ds
    s_alt = rng_t.binomial(s_dp, np.where(rng_t.random(S_t * 500) < 0.5, pm_t[s_seg], 1.0 - pm_t[s_seg])).astype(np.int32)
    rt = pm.infer_cnv_ploidy(lrr_t, np.ones(S_t), s_seg, s_dp, s_alt, threads=2)
    assert rt["purity"] > 0.04 and rt["is_wgd"] is True and 2.2 <= rt["ploidy"] <= 3.3, rt


def test_copy_number_that_goes_along_with_gc_content_is_kept():
    """Few regions of different GC content: copy number is not taken for a GC trend, and a true trend is still removed."""
    from solvus.somatic import _compute_bin_lrr

    rng = np.random.default_rng(17)
    regions, per = 22, 15
    copies = rng.choice([2.0, 3.0, 4.0], regions)
    level = np.log2(copies / copies.mean())
    gc_region = 0.42 + 0.05 * level + rng.normal(0.0, 0.015, regions)
    gc = (gc_region[:, None] + rng.normal(0.0, 0.02, (regions, per))).ravel()
    for slope in (0.0, 1.5):
        ratio = 2.0 ** (np.repeat(level, per) + slope * (gc - gc.mean()) + rng.normal(0.0, 0.02, regions * per))
        bins = [
            (i // per, f"chr{i // per + 1}", (i % per) * 100_000, (i % per + 1) * 100_000, int(20_000 * ratio[i]), 20_000, int(gc[i] * 100_000), 100_000)
            for i in range(regions * per)
        ]
        got = np.median(_compute_bin_lrr(bins).reshape(regions, per), axis=1)
        assert 0.95 <= np.polyfit(level, got, 1)[0] <= 1.05
        assert np.std(got - np.polyval(np.polyfit(level, got, 1), level)) < 0.02


def test_more_than_eight_copies_only_where_they_fit_better() -> None:
    """Between 8 and 10 balanced copies (0.305 apart on the log2 scale) the call changes where the two fit alike, not before."""
    n, rho = 48, 0.8
    cn = np.tile([2, 2, 3, 1, 2, 2, 4, 2, 3, 2, 1, 2], 4).astype(float)
    minor = np.tile([1, 1, 1, 0, 1, 1, 2, 1, 1, 1, 0, 1], 4).astype(float)
    cn[0], minor[0] = 8, 4
    width = np.ones(n)
    width[0] = 0.05
    dna = rho * cn + 2 * (1 - rho)
    mean = rho * float((width * cn).sum() / width.sum()) + 2 * (1 - rho)
    seg = np.repeat(np.arange(n, dtype=np.int32), 120)
    for seed in (1, 2, 3):
        for shift, expected in ((0.0, 8), (0.13, 8), (0.20, 10), (0.30, 10)):
            rng = np.random.default_rng(seed)
            lrr = np.log2(dna / mean) + rng.normal(0, 0.05, n)
            lrr[0] = math.log2(dna[0] / mean) + shift
            depth = rng.poisson(80, seg.size).astype(np.int32)
            share = ((rho * minor + (1 - rho)) / dna)[seg]
            alt = rng.binomial(depth, np.where(rng.random(seg.size) < 0.5, share, 1 - share)).astype(np.int32)
            res = solvus.infer_cnv_ploidy(lrr, width, seg, depth, alt, threads=2)
            assert (int(res["total_cn"][0]), int(res["n_minor"][0])) == (expected, expected // 2), (seed, shift)
