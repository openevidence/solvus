"""Regression tests for SOLVUS v0.5.2 high-depth scCNV diploid-drift calibration and aneuploid preservation."""
from __future__ import annotations

import numpy as np

import solvus
import solvus.sccnv as sc


def _make_chr_genes(n_chr: int = 22, g_per_chr: int = 50) -> tuple[np.ndarray, np.ndarray]:
    gchr = np.array([f"chr{c + 1}" for c in range(n_chr) for _ in range(g_per_chr)])
    gpos = np.tile(np.arange(g_per_chr, dtype=np.int64) * 100000, n_chr)
    return gchr, gpos


def _n_called(res: dict) -> int:
    return sum(1 for v in res["chrom_scores"].values() if v["call"] != "diploid")


def test_version_v052() -> None:
    assert solvus.__version__ == "0.14.0"
    assert abs(sc._TAU0_PRIOR_MIN_SD - 0.022) < 1e-12


def test_high_depth_diploid_drift_null_40cell_and_100cell() -> None:
    """Wide-seed (100-run) high-depth diploid drift stays <= 4% on 40-cell matrix (vs ~53% unfloored) and <= 2% on 100-cell 22-chr."""
    fp_40 = 0
    for idx_c, (nc, gpc, lam, sd) in enumerate([
        (10, 40, 100.0, 0.05),
        (10, 40, 200.0, 0.05),
        (12, 40, 500.0, 0.05),
        (22, 40, 100.0, 0.05),
        (22, 40, 200.0, 0.08),
    ]):
        gchr, gpos = _make_chr_genes(nc, gpc)
        G = gchr.size
        for s in range(20):
            rng = np.random.default_rng(61000 + idx_c * 100 + s)
            dg = np.repeat(2.0 ** rng.normal(0.0, sd, nc), gpc)
            Xr = rng.poisson(lam, size=(40, G)).astype(np.float64)
            Xt = rng.poisson(lam * dg, size=(40, G)).astype(np.float64)
            if _n_called(sc.call_sc_cnv(Xt, Xr, gchr, gpos)) > 0:
                fp_40 += 1
    assert fp_40 <= 4, f"40-cell 5-config high-depth drift FP={fp_40}/100 (expected <= 4%)"

    gchr22, gpos22 = _make_chr_genes(22, 50)
    G22 = gchr22.size
    fp_100_d05 = 0
    for s in range(50):
        rng = np.random.default_rng(71050 + s)
        dg = np.repeat(2.0 ** rng.normal(0.0, 0.05, 22), 50)
        Xr = rng.poisson(100.0, size=(100, G22)).astype(np.float64)
        Xt = rng.poisson(100.0 * dg, size=(100, G22)).astype(np.float64)
        if _n_called(sc.call_sc_cnv(Xt, Xr, gchr22, gpos22)) > 0:
            fp_100_d05 += 1
    assert fp_100_d05 <= 1, f"100-cell 22-chr d=0.05 FP={fp_100_d05}/50"


def test_four_chrom_high_depth_diploid_drift_null() -> None:
    """Wide-seed (100-seed, original 51000+) 4-chr high-depth diploid drift at sd=0.05 stays <= 12% (vs ~55% unfloored)."""
    gchr4, gpos4 = _make_chr_genes(4, 200)
    G4 = gchr4.size
    fp4 = 0
    for s in range(100):
        rng = np.random.default_rng(51000 + s)
        dg = np.repeat(2.0 ** rng.normal(0.0, 0.05, 4), 200)
        Xr = rng.poisson(40.0, size=(200, G4)).astype(np.float64)
        Xt = rng.poisson(40.0 * dg, size=(200, G4)).astype(np.float64)
        if _n_called(sc.call_sc_cnv(Xt, Xr, gchr4, gpos4)) > 0:
            fp4 += 1
    assert fp4 <= 12, f"4-chr high-depth d=0.05 FP={fp4}/100 (expected <= 12%, vs ~55% unfloored)"


def test_heavily_aneuploid_low_depth_and_drifted_tumors_not_collapsed_to_diploid() -> None:
    """Genomes with >50% same-direction gains (12/22 chroms) never collapse to all-diploid at low depth or with drift."""
    gchr22, gpos22 = _make_chr_genes(22, 50)
    G22 = gchr22.size
    mult12 = np.ones(G22)
    mult12[10 * 50 : 16 * 50] = 1.50
    mult12[16 * 50 : 22 * 50] = 1.65
    gained = {f"chr{c}" for c in range(11, 23)}
    for rate, drift in ((0.4, 0.0), (0.7, 0.0), (10.0, 0.05)):
        collapsed = 0
        correct_gain_runs = 0
        for s in range(10):
            rng = np.random.default_rng(11000 + s)
            dg = np.repeat(2.0 ** (rng.normal(0.0, drift, 22) if drift > 0 else np.zeros(22)), 50)
            Xr = rng.poisson(rate, size=(120, G22)).astype(np.float64)
            Xt = rng.poisson(rate * mult12 * dg, size=(120, G22)).astype(np.float64)
            res = sc.call_sc_cnv(Xt, Xr, gchr22, gpos22)
            if _n_called(res) == 0:
                collapsed += 1
            n_true_gain = sum(1 for c in gained if res["chrom_scores"][c]["call"] == "gain")
            if n_true_gain >= 8:
                correct_gain_runs += 1
        assert collapsed == 0, f"Collapsed {collapsed}/10 at rate={rate}, drift={drift}"
        assert correct_gain_runs >= 8, f"Only {correct_gain_runs}/10 called >=8 true gains at rate={rate}, drift={drift}"
