"""Regression and memory tests for ct-collapsed _profile_sigma_seg_alphas."""
from __future__ import annotations

import math
import tracemalloc
import warnings

import numpy as np

import solvus.ploidy as pm


def _ref_profile_sigma_seg_alphas(
    lrr: np.ndarray,
    se: np.ndarray,
    baf_conv: np.ndarray,
    p_grid: np.ndarray,
    priors: pm._StatePriorTable,
    rho: float,
    psi: float,
    sig_grid: np.ndarray,
    ll_baf_out: np.ndarray,
    alphas: tuple[float, ...] = pm._LRR_BOX_ALPHAS,
) -> tuple[list[float], list[float]]:
    """Verbatim copy of main's _profile_sigma_seg_alphas for direct parity testing."""
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu = np.log2(ds / dg)
    p_maj = np.clip((rho * priors.sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    ll_b = pm._interp_baf_rows(baf_conv, p_grid, p_maj)  # (S, K)
    has_2x = psi > 2.0 + 1.0e-6
    lp0 = priors.log_prior_0x(psi)
    lp2p = priors.log_prior_2x(psi) if has_2x else None
    lp2m = priors.log_prior_2x_post(psi) if has_2x else None
    d = lrr[:, None] - mu[None, :]  # (S, K)
    sig = np.sqrt(se[None, :] ** 2 + sig_grid[:, None] ** 2 + pm._SIGMA_LRR_FLOOR ** 2)  # (M, S)
    sig_out = np.maximum(pm._OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    lo_all = (
        pm._LOG_OUTLIER
        + pm._OUTLIER_T_C
        - np.log(sig_out)
        - 0.5 * (pm._OUTLIER_T_DF + 1.0) * np.log1p((lrr[None, :] ** 2) / (pm._OUTLIER_T_DF * sig_out * sig_out))
        + ll_baf_out[None, :]
    )
    n_s = lrr.size
    best_lls: list[float] = []
    best_sigs: list[float] = []
    b0_s = ll_b + lp0[None, :]
    mb0_s = np.max(b0_s, axis=1)
    eb0_s = np.exp(np.clip(b0_s - mb0_s[:, None], -700.0, 0.0))
    if has_2x and lp2p is not None and lp2m is not None:
        b2p_s = ll_b + lp2p[None, :]
        mb2p_s = np.max(b2p_s, axis=1)
        eb2p_s = np.exp(np.clip(b2p_s - mb2p_s[:, None], -700.0, 0.0))
        b2m_s = ll_b + lp2m[None, :]
        mb2m_s = np.max(b2m_s, axis=1)
        eb2m_s = np.exp(np.clip(b2m_s - mb2m_s[:, None], -700.0, 0.0))
        eb_s = np.stack([eb0_s, eb2p_s, eb2m_s], axis=2)  # (S, K, 3)
        mb_s = np.stack([mb0_s, mb2p_s, mb2m_s], axis=1)  # (S, 3)
    else:
        eb_s = eb0_s[:, :, None]
        mb_s = mb0_s[:, None]
    d2_s = d * d
    inv_df_sig2 = 1.0 / (pm._LRR_T_DF * sig * sig)
    base_sig = pm._LOG_INLIER + pm._STUDENT_T_C - np.log(sig)  # (M, S)
    for al in alphas:
        if al <= 1.0e-9:
            t_all = np.zeros((sig_grid.size, eb_s.shape[2]), dtype=np.float64)
            for s0 in range(0, n_s, 256):
                s1 = min(n_s, s0 + 256)
                u = 1.0 + d2_s[s0:s1, None, :] * inv_df_sig2[:, s0:s1].T[:, :, None]  # (chunk, M, K)
                el = 1.0 / (u * u * np.sqrt(u))
                s_prod = np.matmul(el, eb_s[s0:s1])  # (chunk, M, C)
                in_ll = base_sig[:, s0:s1].T[:, :, None] + mb_s[s0:s1, None, :] + np.log(np.maximum(s_prod, 1.0e-300))
                t_all += np.sum(np.logaddexp(in_ll, lo_all[:, s0:s1].T[:, :, None]), axis=0)
            lw0, lw2p, lw2m = pm._class_log_weights(psi, has_2x)
            if has_2x:
                tot = np.logaddexp(
                    lw0 + t_all[:, 0],
                    np.logaddexp(lw2p + t_all[:, 1], lw2m + t_all[:, 2]),
                )
            else:
                tot = lw0 + t_all[:, 0]
        else:
            t_all = np.zeros((sig_grid.size, eb_s.shape[2]), dtype=np.float64)
            for s0 in range(0, n_s, 256):
                s1 = min(n_s, s0 + 256)
                ll_l = pm._box_t4_logpdf(d[s0:s1, None, :], sig[:, s0:s1].T[:, :, None], al)  # (chunk, M, K)
                ml = np.max(ll_l, axis=2)
                el = np.exp(np.clip(ll_l - ml[:, :, None], -700.0, 0.0))
                s_prod = np.matmul(el, eb_s[s0:s1])  # (chunk, M, C)
                in_ll = pm._LOG_INLIER + ml[:, :, None] + mb_s[s0:s1, None, :] + np.log(np.maximum(s_prod, 1.0e-300))
                t_all += np.sum(np.logaddexp(in_ll, lo_all[:, s0:s1].T[:, :, None]), axis=0)
            lw0, lw2p, lw2m = pm._class_log_weights(psi, has_2x)
            if has_2x:
                tot = np.logaddexp(
                    lw0 + t_all[:, 0],
                    np.logaddexp(lw2p + t_all[:, 1], lw2m + t_all[:, 2]),
                )
            else:
                tot = lw0 + t_all[:, 0]
        bi = int(np.argmax(tot))
        best_lls.append(float(tot[bi]))
        best_sigs.append(float(sig_grid[bi]))
    return best_lls, best_sigs


def test_state_prior_table_ct_groups_readonly() -> None:
    """_StatePriorTable exposes frozen ct/uniq_ct/ct_inv/ct_groups and an exact partition by total CN."""
    sa, sb = pm._allowed_states()
    priors = pm._StatePriorTable(sa, sb)
    assert not priors.ct.flags.writeable
    assert not priors.uniq_ct.flags.writeable
    assert not priors.ct_inv.flags.writeable
    assert priors.uniq_ct.shape == (np.unique(sa + sb).size,)
    covered = sorted(int(i) for g in priors.ct_groups for i in g)
    assert covered == list(range(sa.size))
    for gi, g in enumerate(priors.ct_groups):
        assert not g.flags.writeable
        assert np.all(priors.ct[g] == priors.uniq_ct[gi])


def test_profile_sigma_seg_alphas_parity_across_boundaries_and_custom_priors() -> None:
    """Collapsed _profile_sigma_seg_alphas matches main's implementation across chunk boundaries up to S=1280."""
    assert any(a <= 1.0e-9 for a in pm._LRR_BOX_ALPHAS)
    sa, sb = pm._allowed_states()
    priors = pm._StatePriorTable(sa, sb)
    p_grid = pm._BAF_P_GRID

    class _OddCtMass2xPriors(pm._StatePriorTable):
        def log_prior_2x(self, psi: float) -> np.ndarray:
            return self.log_prior_0x(psi)

    odd_priors = _OddCtMass2xPriors(sa, sb)
    rng = np.random.default_rng(20261221)
    for S in (0, 1, 63, 64, 65, 128, 129, 200, 1280):
        lrr = rng.normal(0.0, 0.08, S)
        se = rng.uniform(0.0, 0.03, S)
        baf_conv = rng.normal(-2.0, 0.5, (S, p_grid.size))
        if S >= 3:
            baf_conv[0, :] = -3.0
        ll_bo = rng.normal(-4.0, 0.4, S)
        for pr, rho, psi in (
            (priors, 0.12, 1.85),
            (priors, 0.22, 2.0 + 1.0e-6),
            (priors, 0.22, 2.0 + 2.0e-6),
            (priors, 0.41, 3.15),
            (odd_priors, 0.28, 2.75),
        ):
            got_ll, got_sig = pm._profile_sigma_seg_alphas(
                lrr, se, baf_conv, p_grid, pr, rho, psi, pm._SIGMA_SEG_GRID, ll_bo
            )
            ref_ll, ref_sig = _ref_profile_sigma_seg_alphas(
                lrr, se, baf_conv, p_grid, pr, rho, psi, pm._SIGMA_SEG_GRID, ll_bo, pm._LRR_BOX_ALPHAS
            )
            assert got_sig == ref_sig, f"S={S} rho={rho} psi={psi}: {got_sig} vs {ref_sig}"
            for g, r in zip(got_ll, ref_ll):
                assert math.isclose(g, r, rel_tol=1.0e-12, abs_tol=1.0e-10), f"S={S}: {g} vs {r}"


def test_profile_sigma_seg_alphas_moderate_outliers_match_main() -> None:
    """Moderate outlier LRRs match main's implementation across all box-t4 alphas with zero warnings."""
    sa, sb = pm._allowed_states()
    priors = pm._StatePriorTable(sa, sb)
    p_grid = pm._BAF_P_GRID
    rng = np.random.default_rng(909)
    S = 16
    lrr_mod = rng.normal(0.0, 0.02, S)
    lrr_mod[0] = 1.0e3
    lrr_mod[1] = -1.0e3
    se = rng.uniform(0.005, 0.02, S)
    baf_conv = rng.normal(-2.5, 0.3, (S, p_grid.size))
    ll_bo = np.full(S, -4.0, dtype=np.float64)

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got_m, sig_m = pm._profile_sigma_seg_alphas(
            lrr_mod, se, baf_conv, p_grid, priors, 0.30, 3.10, pm._SIGMA_SEG_GRID, ll_bo
        )
        ref_m, rsig_m = _ref_profile_sigma_seg_alphas(
            lrr_mod, se, baf_conv, p_grid, priors, 0.30, 3.10, pm._SIGMA_SEG_GRID, ll_bo, pm._LRR_BOX_ALPHAS
        )
    assert sig_m == rsig_m
    for g, r in zip(got_m, ref_m):
        assert math.isfinite(g)
        assert math.isclose(g, r, rel_tol=1.0e-12, abs_tol=1.0e-9)


def test_profile_sigma_seg_alphas_peak_memory_bounded_at_s640() -> None:
    """Peak Python allocation delta at S=640 stays below both 12 MB and half of main's peak (~5 vs ~39 MB on reference host)."""
    sa, sb = pm._allowed_states()
    priors = pm._StatePriorTable(sa, sb)
    p_grid = pm._BAF_P_GRID
    rng = np.random.default_rng(640)
    S = 640
    lrr = rng.uniform(-0.05, 0.05, S)
    se = rng.uniform(0.005, 0.02, S)
    baf_conv = rng.normal(-2.0, 0.3, (S, p_grid.size))
    ll_bo = np.full(S, -4.0, dtype=np.float64)

    # Warm up so one-time NumPy/BLAS allocations do not skew peak comparisons.
    pm._profile_sigma_seg_alphas(lrr, se, baf_conv, p_grid, priors, 0.25, 3.20, pm._SIGMA_SEG_GRID, ll_bo)
    _ref_profile_sigma_seg_alphas(lrr, se, baf_conv, p_grid, priors, 0.25, 3.20, pm._SIGMA_SEG_GRID, ll_bo)

    was_tracing = tracemalloc.is_tracing()
    if not was_tracing:
        tracemalloc.start()
    try:
        tracemalloc.reset_peak()
        base_opt, _ = tracemalloc.get_traced_memory()
        pm._profile_sigma_seg_alphas(lrr, se, baf_conv, p_grid, priors, 0.25, 3.20, pm._SIGMA_SEG_GRID, ll_bo)
        _, peak_opt = tracemalloc.get_traced_memory()
        opt_peak = peak_opt - base_opt

        tracemalloc.reset_peak()
        base_ref, _ = tracemalloc.get_traced_memory()
        _ref_profile_sigma_seg_alphas(lrr, se, baf_conv, p_grid, priors, 0.25, 3.20, pm._SIGMA_SEG_GRID, ll_bo)
        _, peak_ref = tracemalloc.get_traced_memory()
        ref_peak = peak_ref - base_ref
    finally:
        if not was_tracing:
            tracemalloc.stop()

    assert opt_peak < 12 * 1024 * 1024, f"Unexpected peak allocation: {opt_peak / (1024 * 1024):.2f} MB"
    if ref_peak > 4 * 1024 * 1024:
        assert opt_peak < 0.5 * ref_peak, (
            f"Peak allocation did not shrink enough vs main: "
            f"{opt_peak / (1024 * 1024):.2f} MB vs {ref_peak / (1024 * 1024):.2f} MB"
        )
