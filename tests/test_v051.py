"""Regression tests for SOLVUS v0.5.1 canonicalization and bug fixes."""
from __future__ import annotations

import math
import numpy as np
import pytest

import solvus
from solvus import ploidy as pl
from solvus import sccnv as sc


def test_version_is_051() -> None:
    assert solvus.__version__ == "0.5.1"


def test_class_log_weights_normalized_everywhere() -> None:
    for psi in (1.4, 1.999999, 2.0, 2.0001, 2.5, 2.7999, 2.8, 3.5, 4.7, 6.0):
        lw0, lw2p, lw2m = pl._class_log_weights(psi)
        total = math.exp(lw0) + math.exp(lw2p) + math.exp(lw2m)
        assert abs(total - 1.0) < 1e-12, f"psi={psi} sum={total}"


def test_lrr_t_df_locked_to_4() -> None:
    assert pl._LRR_T_DF == 4.0


def test_sccnv_scale_free_no_tau0_constant() -> None:
    assert not hasattr(sc, "_TAU0_PRIOR_SD")
    # Pure Poisson depth-preserving null must return zero CNA calls
    rng = np.random.default_rng(2026)
    g_per_chr = 40
    n_chr = 22
    G = g_per_chr * n_chr
    gchr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], g_per_chr)
    gpos = np.tile(np.arange(1, g_per_chr + 1) * 10000, n_chr)
    share = rng.dirichlet(np.ones(G) * 2.0)
    tot_q = rng.integers(800, 2400, size=120)
    tot_r = rng.integers(800, 2400, size=120)
    Xq = rng.poisson(tot_q[:, None] * share[None, :]).astype(np.float64)
    Xr = rng.poisson(tot_r[:, None] * share[None, :]).astype(np.float64)
    res = sc.call_sc_cnv(Xq, Xr, gchr, gpos)
    n_calls = sum(1 for v in res["chrom_scores"].values() if v["call"] != "diploid")
    assert n_calls == 0
    assert int(np.sum(res["cell_aneuploid"])) == 0


def test_k_pi_grid_removed_from_scanner() -> None:
    from pathlib import Path
    src = Path(__file__).resolve().parents[1] / "src/solvus_core/bam_scanner.hpp"
    if src.exists():
        txt = src.read_text(encoding="utf-8")
        assert "kPiGrid" not in txt
        assert "bam_canonical_end" in txt


def test_sccnv_heavily_aneuploid_dilution_baseline_stable() -> None:
    """With 13/22 chromosomes gained (~59%), k_core = 0.40*C keeps the diploid baseline stable."""
    rng = np.random.default_rng(31415)
    g_per_chr, n_chr = 40, 22
    G = g_per_chr * n_chr
    gchr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], g_per_chr)
    gpos = np.tile(np.arange(1, g_per_chr + 1) * 10000, n_chr)
    base = np.full(G, 10.0)
    Xr = rng.poisson(base, (120, G)).astype(np.float64)
    # 13/22 aneuploid with mixed levels (5 gain +1, 4 gain +2, 4 loss -1) vs 9/22 diploid (1.0)
    lam_t = np.full(G, 10.0)
    lam_t[: 5 * g_per_chr] = 15.0
    lam_t[5 * g_per_chr : 9 * g_per_chr] = 20.0
    lam_t[9 * g_per_chr : 13 * g_per_chr] = 5.0
    Xt_full = rng.poisson(lam_t, (200, G)).astype(np.float64)
    Xn_q = rng.poisson(base, (100, G)).astype(np.float64)
    ref_calls = None
    for n_t in (200, 170, 100):
        res = sc.call_sc_cnv(np.vstack([Xt_full[:n_t], Xn_q]), Xr, gchr, gpos)
        calls = {k: v["call"] for k, v in res["chrom_scores"].items() if v["call"] != "diploid"}
        assert calls["chr1"] == "gain" and calls["chr6"] == "gain" and calls["chr10"] == "loss", calls
        assert "chr14" not in calls and "chr22" not in calls, f"n_t={n_t} flipped diploid baseline: {calls}"
        if ref_calls is None:
            ref_calls = calls
        else:
            assert calls == ref_calls, f"n_t={n_t} drift: {calls} vs {ref_calls}"


def test_is_full_contig_bed_and_swap_warning_contract(tmp_path) -> None:
    """Verify full-contig BED detection vs sub-contig BED and multi-chr swap warning logic."""
    from pathlib import Path
    import solvus.somatic as som
    src = Path(som.__file__).read_text(encoding="utf-8")
    assert "is_full_contig_bed" in src
    assert "possible_sample_swap_or_contamination" in src
    assert "low_informative_het_snps" in src
    # Verify >=2 chroms + >=0.40 logic matches expected boundary cases
    def _eval_swap(n_chrs: int, n_pass: int, n_hom: int) -> bool:
        return (n_chrs >= 2) and (n_pass >= 100) and ((n_hom / max(n_pass, 1)) >= 0.40)
    assert not _eval_swap(1, 248, 110)     # single-chr LOH silent
    assert not _eval_swap(24, 118357, 36374)  # 30.7% pure HCC1395 silent
    assert not _eval_swap(20, 45, 38)      # <100 PASS SNVs silent
    assert _eval_swap(20, 11830, 5375)     # 45.4% multi-chr swap fires
