"""Joint allele-specific CNV, purity/ploidy/WGD, phased-block HMM, and Kiefer-Wolfowitz CCF."""
from __future__ import annotations

import hashlib
import math
from collections.abc import Callable, Iterable
from concurrent.futures import ThreadPoolExecutor
from typing import Any, NamedTuple

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from scipy.special import gammaln

from . import _twin

try:
    from . import _core
except ImportError:  # pragma: no cover
    _core = None  # type: ignore[assignment]

# Canonical hierarchical CNV/ploidy constants (all dimensionless, continuous, and self-normalizing)
_MAX_EXACT_CN = 8
_MAX_TOTAL_CN = 8
_HIGH_CN_LEVELS = (10, 12, 16, 20, 24, 32, 48, 64, 96, 128, 192, 256)
_MAX_GRID_CN = 256
_AMP_SLAB_W = 0.005  # Heavy-tailed Pareto (c^-1.5) prior slab mass on high-level focal amplifications (c > 8)
_LRR_T_DF = 4.0
assert _LRR_T_DF == 4.0  # Exact df=4 required by _box_t4_logpdf analytical closed form  # Student-t degrees of freedom for segment-level LRR residuals
_OUTLIER_T_DF = 3.0  # Broad heavy-tailed LRR outlier component (shared under H0 and H1)
_OUTLIER_SIGMA_FLOOR = 0.35  # Minimum log2-ratio scale for the shared outlier/polymorphic component
_OUTLIER_FRAC = 0.02  # Prior fraction of polymorphic/paralogous outlier segments (shared under H0 and H1)
_SIGMA_LRR_FLOOR = 0.004  # Guard against degenerate zero-variance LRR singularity when se == 0
_HOMDEL_PRIOR_W = 0.02  # Relative prior weight on whole-segment homozygous deletion (0, 0)
def _make_baf_quad_grid(n_pts: int) -> tuple[np.ndarray, np.ndarray]:
    """Near-0.5-refined folded-BAF quadrature grid p in [0.5, 0.998] with exact trapezoidal weights."""
    u = np.linspace(0.0, 1.0, n_pts, dtype=np.float64)
    pg = 0.5 + 0.498 * (u ** 1.5)
    dp = np.empty_like(pg)
    dp[0] = 0.5 * (pg[1] - pg[0])
    dp[-1] = 0.5 * (pg[-1] - pg[-2])
    dp[1:-1] = 0.5 * (pg[2:] - pg[:-2])
    return pg, dp


_BAF_P_GRID, _BAF_P_WEIGHTS = _make_baf_quad_grid(200)
_BAF_P_LOG_W = np.log(np.maximum(_BAF_P_WEIGHTS / float(_BAF_P_GRID[-1] - _BAF_P_GRID[0]), 1.0e-300))
_SIGMA_P_HI_MULT = 2.0  # Data-driven upper-bound multiplier on sample BAF H0 profile MLE (0.5x covers MLE)
_SIGMA_P_LOG_STEP = math.log(0.5 * (1.0 + math.sqrt(5.0)))  # Golden-ratio log spacing (~1.618x) across [s_floor, s_hi]
_SIGMA_SEG_GRID = np.concatenate([[0.0], np.geomspace(0.002, 0.35, 36)])  # Shared 37-point LRR excess-SD grid (H0 and H1)
_PROFILE_SEG_CHUNK = 64  # Segment chunk cap for _profile_sigma_seg_alphas (was 256)
_LRR_BOX_ALPHAS = (0.0, 2.5, 5.0, 10.0, 25.0)  # Dimensionless boxcar-to-t4 width ratios spanning t4 -> Beta(2,2) -> Uniform
_LRR_BOX_LOG_W = (
    math.log(0.5),
    math.log(0.5 / 4.0),
    math.log(0.5 / 4.0),
    math.log(0.5 / 4.0),
    math.log(0.5 / 4.0),
)  # 50/50 spike-and-slab BMA weights between leptokurtic t4 and platykurtic boxcar-t4
_NULL_LOG_BF_THRESH = math.log(10.0)  # Jeffreys strong-evidence Bayes factor threshold (BF > 10) for nested H1 vs H0
_PSI_GRID_MIN = 0.95  # Minimum candidate ploidy (includes near-haploid psi ~ 1.0-1.35 karyotypes)
_PSI_GRID_MAX = 6.50  # Maximum candidate ploidy on the canonical 2D Bayes-factor quadrature grid (includes pentaploid+)
_WGD_PURE_PSI_MIN = 2.80  # Pure recent genome-doubled tetraploid domain lower bound (2 * 1.40)
_WGD_PURE_PSI_MAX = 4.70  # Pure recent single-WGD tetraploid domain upper bound (prevents spurious 2x doubling of triploids into pure-even hexaploids)
# Share of tumours whose genome was doubled: 30% of 9,692 (Bielski et al., Nat Genet 2018). Where all copies are even, nothing but
# this tells a doubled genome from the same one undoubled
_DOUBLED_SHARE = 0.30
_WGD_HYPERDIPLOID_SPAN = 0.20  # Smooth ramp width above diploid psi=2.0 for evolved post-WGD karyotype class
_CONC_MIN = 2.0  # Beta(1, 1): below this the site-frequency law turns U-shaped, which no diploid heterozygote follows
_CONC_MAX = 5000.0  # Above this the Beta-Binomial is Binomial at sequencing depths (the Binomial limit is its own atom)
_CONC_NODES = np.geomspace(_CONC_MIN, _CONC_MAX, 15)  # INFRA: log-spaced nodes where BAF likelihoods are evaluated exactly
_CONC_FINE = np.geomspace(_CONC_MIN, _CONC_MAX, 240)  # INFRA: quadrature support of the learned concentration law
_CONC_INTERP = CubicSpline(np.log(_CONC_NODES), np.eye(_CONC_NODES.size), axis=0)(np.log(_CONC_FINE))  # nodes -> support
# Variance degrees of freedom per value of a median absolute deviation: its asymptotic Gaussian efficiency, and the
# same for first differences of white noise, whose lag-1 correlation of -1/2 costs a factor 1 + 0.3675 / 2.
_MAD_DF = 0.3675
_DIFF_MAD_DF = _MAD_DF / (1.0 + 0.5 * _MAD_DF)
_SIGMA_DELTA_LRR = 0.12  # Weakly informative Gaussian prior SD on global log2-ratio offset delta_lrr (~8.7% depth shift)
_DELTA_LRR_BOUND = 0.5  # Search-window half-width for global log2-ratio offset optimization (> 4 * _SIGMA_DELTA_LRR)
_LOG_W0X = -math.log(3.0)  # Uninformative equal prior over {0x undoubled, 2x pure WGD, 2x evolved post-WGD}
_LOG_W2X_PURE = -math.log(3.0)
_LOG_W2X_POST = -math.log(3.0)
_LOG_HALF = -math.log(2.0)  # Exact equal prior when 2 classes are active at psi in (2.0, 2*_PSI_GRID_MIN]


def _class_log_weights(psi: float, has_2x: bool | None = None) -> tuple[float, float, float]:
    """Exact per-ploidy normalized log-weights over active CN classes so sum_c P(c | psi) == 1."""
    if has_2x is None:
        has_2x = psi > 2.0 + 1.0e-6
    if not has_2x:
        return 0.0, -1.0e30, -1.0e30
    if psi < _WGD_PURE_PSI_MIN - 1.0e-9:
        return _LOG_HALF, -1.0e30, _LOG_HALF
    return _LOG_W0X, _LOG_W2X_PURE, _LOG_W2X_POST


def _logsumexp(a: np.ndarray, axis: int = -1, keepdims: bool = False) -> np.ndarray:
    """Numerically stable log-sum-exp without importing scipy.special.logsumexp overhead."""
    m = np.max(a, axis=axis, keepdims=True)
    m_safe = np.where(np.isfinite(m), m, 0.0)
    s = np.sum(np.exp(np.clip(a - m_safe, -700.0, 0.0)), axis=axis, keepdims=True)
    out = m_safe + np.log(np.maximum(s, 1.0e-300))
    if not keepdims:
        out = np.squeeze(out, axis=axis)
    return out


def _eb_group_scales(scales: np.ndarray, df: np.ndarray) -> np.ndarray:
    """Posterior noise scale of each group (chromosome) under a learned inverse-chi-squared law across groups.

    s_c^2 | sigma_c^2 ~ sigma_c^2 chi2(df_c) / df_c and sigma_c^2 ~ inv-chi2(d0, s0^2), so s_c^2 is marginally scaled F.
    (d0, s0) maximise that likelihood: equally noisy groups give d0 -> inf (one pooled scale), unequal groups a small d0
    (each keeps its own scale), and a group with few values always leans on s0.
    """
    s2 = np.asarray(scales, dtype=np.float64) ** 2
    d = np.asarray(df, dtype=np.float64)
    ok = (s2 > 0.0) & (d > 0.0)
    if not ok.any():
        return np.sqrt(s2)
    x, dk = s2[ok], d[ok]
    order = np.lexsort((dk, x))  # fixed summation order: relabelling the groups cannot change a bit
    x, dk = x[order], dk[order]
    d0 = np.geomspace(0.1, 1.0e6, 141)[:, None]
    lo = np.full_like(d0, math.log(float(x.min())))
    hi = np.full_like(d0, math.log(float(x.max())))
    target = float(np.sum(dk))
    for _ in range(60):  # bisection on the monotone score equation for s0^2 at each d0
        mid = 0.5 * (lo + hi)
        up = np.sum((d0 + dk) * dk * x / (d0 * np.exp(mid) + dk * x), axis=1, keepdims=True) > target
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    log_v = 0.5 * (lo + hi)
    ll = np.sum(
        gammaln(0.5 * (d0 + dk)) - gammaln(0.5 * d0) + 0.5 * dk * (np.log(dk * x / d0) - log_v)
        - 0.5 * (d0 + dk) * np.log1p(dk * x / (d0 * np.exp(log_v))),
        axis=1,
    )
    bi = int(np.argmax(ll))
    d0_b, v_b = float(d0[bi, 0]), math.exp(float(log_v[bi, 0]))
    return np.sqrt((d0_b * v_b + d * s2) / (d0_b + d))


def _allowed_states(max_cn: int = _MAX_TOTAL_CN) -> tuple[np.ndarray, np.ndarray]:
    exact_cap = min(int(max_cn), _MAX_EXACT_CN)
    sa, sb = [], []
    for na in range(exact_cap + 1):
        for nb in range(na + 1):
            if na + nb <= exact_cap:
                sa.append(na)
                sb.append(nb)
    if max_cn > _MAX_EXACT_CN:
        for ct_hi in _HIGH_CN_LEVELS:
            if ct_hi > max_cn:
                break
            for nb_hi in (0, 1):
                na_hi = ct_hi - nb_hi
                if na_hi >= nb_hi:
                    sa.append(na_hi)
                    sb.append(nb_hi)
    a_arr = np.asarray(sa, dtype=np.int32)
    b_arr = np.asarray(sb, dtype=np.int32)
    order = np.lexsort((a_arr - b_arr, a_arr + b_arr))
    return a_arr[order], b_arr[order]


def _trapz_weights(p_grid: np.ndarray) -> np.ndarray:
    """Exact trapezoidal quadrature widths for any monotonic folded-BAF grid."""
    if p_grid.size < 2:
        return np.ones_like(p_grid, dtype=np.float64)
    dp = np.empty_like(p_grid, dtype=np.float64)
    dp[0] = 0.5 * (p_grid[1] - p_grid[0])
    dp[-1] = 0.5 * (p_grid[-1] - p_grid[-2])
    if p_grid.size > 2:
        dp[1:-1] = 0.5 * (p_grid[2:] - p_grid[:-2])
    return np.maximum(dp, 1.0e-15)


def _build_baf_kernel(p_grid: np.ndarray, sigma_p: float) -> np.ndarray | None:
    """Quadrature-weighted reflected-Gaussian transition kernel K(g_out, g_in) on folded p_major in [0.5, 1)."""
    if sigma_p <= 1.0e-6:
        return None
    dp = _trapz_weights(p_grid)
    d1 = (p_grid[None, :] - p_grid[:, None]) / sigma_p
    d2 = ((1.0 - p_grid[None, :]) - p_grid[:, None]) / sigma_p
    k = (np.exp(np.clip(-0.5 * d1 * d1, -700.0, 0.0)) + np.exp(np.clip(-0.5 * d2 * d2, -700.0, 0.0))) * dp[None, :]
    k /= np.maximum(k.sum(axis=1, keepdims=True), 1.0e-300)
    return k


_BAF_CONC_P_GRID, _BAF_CONC_P_WEIGHTS = _make_baf_quad_grid(100)
_BAF_CONC_P_LOG_W = np.log(np.maximum(_BAF_CONC_P_WEIGHTS / float(_BAF_CONC_P_GRID[-1] - _BAF_CONC_P_GRID[0]), 1.0e-300))
_BAF_P_STEP = float(np.max(np.diff(_BAF_P_GRID)))  # Global Nyquist floor across non-uniform [0.5, 0.998] grid
_BAF_P_SPAN = float(_BAF_P_GRID[-1] - _BAF_P_GRID[0])
_SIGMA_P_CONC_GRID: tuple[float, ...] = (0.0,) + tuple(
    float(x) for x in np.geomspace(0.5 * _BAF_P_STEP, _BAF_P_SPAN, 10)
)
_BAF_CONC_KERNEL_ROWS: dict[float, np.ndarray] = {
    sp: k[0].copy() for sp in _SIGMA_P_CONC_GRID if (k := _build_baf_kernel(_BAF_CONC_P_GRID, sp)) is not None
}


def _sigma_p_grid_for_sample(
    btv: np.ndarray, p_grid: np.ndarray, ll_bo_raw: np.ndarray,
) -> tuple[float, ...]:
    """Self-calibrating golden-ratio-spaced segment BAF SD grid anchored to the sample's H0 BAF profile MLE."""
    dp_step = float(np.max(np.diff(p_grid))) if p_grid.size >= 2 else _BAF_P_STEP
    s_floor = dp_step
    s_max = float(p_grid[-1] - p_grid[0]) if p_grid.size >= 2 else _BAF_P_SPAN
    if btv.size == 0 or btv.shape[0] == 0:
        return (0.0,)
    m_row = np.max(btv, axis=1, keepdims=True)
    min_row = np.min(btv, axis=1)
    info = (m_row[:, 0] - min_row) > 1.0e-9
    if not np.any(info):
        return (0.0,)
    bt_i = btv[info]
    m_i = m_row[info]
    eb_i = np.exp(np.clip(bt_i - m_i, -700.0, 0.0))
    bo_i = ll_bo_raw[info]
    dp_w = _trapz_weights(p_grid)
    dp2 = (p_grid - float(p_grid[0])) ** 2

    def _baf_h0_ll(sp: float) -> float:
        if sp <= 1.0e-9:
            ll_in = bt_i[:, 0]
        else:
            k0 = np.exp(np.clip(-0.5 * dp2 / (sp * sp), -700.0, 0.0)) * dp_w
            k0 /= max(float(np.sum(k0)), 1.0e-300)
            ll_in = m_i[:, 0] + np.log(np.maximum(eb_i @ k0, 1.0e-300))
        return float(np.sum(np.logaddexp(_LOG_INLIER + ll_in, _LOG_OUTLIER + bo_i)))

    coarse = [0.0] + [float(x) for x in np.geomspace(s_floor, s_max, 16)]
    vals = [_baf_h0_ll(sp) for sp in coarse]
    bi = int(np.argmax(vals))
    sp_mle = coarse[bi]
    best_v = vals[bi]
    if bi > 0:
        lo_ls = math.log(coarse[bi - 1]) if bi > 1 else math.log(s_floor)
        hi_ls = math.log(coarse[bi + 1]) if bi + 1 < len(coarse) else math.log(s_max)
        opt = minimize_scalar(
            lambda ls: -_baf_h0_ll(math.exp(ls)),
            bounds=(lo_ls, hi_ls),
            method="bounded",
            options={"xatol": 0.04, "maxiter": 8},
        )
        if -float(opt.fun) > best_v:
            sp_mle = math.exp(float(opt.x))
    else:
        sp_mle = 0.0
    s_hi = min(s_max, max(8.0 * s_floor, _SIGMA_P_HI_MULT * max(sp_mle, s_floor)))
    n_pos = max(2, int(round(math.log(s_hi / s_floor) / _SIGMA_P_LOG_STEP)) + 1)
    return (0.0,) + tuple(float(x) for x in np.geomspace(s_floor, s_hi, n_pos))


def _convolve_baf_table(
    baf_table: np.ndarray, p_grid: np.ndarray, sigma_p: float, kernel: np.ndarray | None = None,
) -> np.ndarray:
    """Marginalize segment BAF log-likelihood rows over a reflected-Gaussian random effect."""
    if sigma_p <= 1.0e-6 or baf_table.size == 0:
        return baf_table
    k = kernel if kernel is not None else _build_baf_kernel(p_grid, sigma_p)
    if k is None:
        return baf_table
    m = np.max(baf_table, axis=1, keepdims=True)
    eb = np.exp(np.clip(baf_table - m, -700.0, 0.0))
    out = m + np.log(np.maximum(eb @ k.T, 1.0e-300))
    flat = m[:, 0] == np.min(baf_table, axis=1)
    if np.any(flat):
        out[flat] = m[flat]
    return out


def _count_support(n: np.ndarray, p: np.ndarray, m: int, c: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Log mass at or above m, probability below m and first moment below m."""
    nn, pp = np.broadcast_arrays(n, p)
    d, u = nn.ravel(), pp.ravel()
    if _core is not None:
        parts = _core._count_support(d, u, m, c)
        return tuple(v.reshape(nn.shape) for v in parts)
    if m < 1 or not math.isfinite(c) or c < 0:
        raise ValueError("invalid detection parameters")

    def one(n: float, p: float) -> tuple[float, float, float]:
        if not (m <= n <= np.iinfo(np.int32).max and n == int(n) and 0. < p < 1.):
            raise ValueError("count or rate outside support")
        a, b = (p * c, (1. - p) * c) if c else (p, 1. - p)
        room = math.ldexp(1., 512)
        if not max(a, b) < room / n or min(a, b) < (n + max(a, b)) * (n * n / room):
            raise ValueError("count-law shape outside numerical range")

        def back(j: int) -> float:
            left, right = (j - 1. + a, n - j + b) if c else (a, b)
            return (j * right) / ((n - j + 1.) * left)

        def sum_side(indices: range, below: bool) -> tuple[float, float]:
            mass, first, unit, scale = 1., 0., 1., 0
            for j in indices:
                if mass > room or mass < 1. / room:
                    mass, e = math.frexp(mass)
                    first = math.ldexp(first, -e)
                    scale += e
                    unit = 0. if scale > 1074 else math.ldexp(1., -scale)
                ratio = back(j) if below else 1. / back(j)
                mass = unit + ratio * mass
                first = (j if below else 0.) * unit + ratio * first
            return math.log(mass) + scale * math.log(2.), first / mass

        low, mu = sum_side(range(1, m), True)
        high, _ = sum_side(range(int(n), m, -1), False)
        odds = low - high + math.log(back(m))
        z = math.exp(-abs(odds))
        lt = (1. if odds > 0 else z) / (1. + z)
        return -max(0., odds) - math.log1p(z), lt, lt * mu

    memo = {}
    out = np.empty((3, d.size), dtype=np.float64)
    for j, pair in enumerate(zip(d.tolist(), u.tolist())):
        if pair not in memo:
            memo[pair] = one(*pair)
        out[:, j] = memo[pair]
    return tuple(v.reshape(nn.shape) for v in out)


def _log_binom_and_trunc(
    k: np.ndarray, n: np.ndarray, p: np.ndarray, k_min: int = 0, conc: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (ll_untrunc, log_p_det, p_lt, ek_lt) for exact left-truncated (Beta-)Binomial EM."""
    pc = np.clip(p, 1.0e-12, 1.0 - 1.0e-12)
    is_bb = 0.0 < conc < 1.0e5
    if is_bb:
        a = pc * conc
        b = (1.0 - pc) * conc
        log_norm = gammaln(n + 1.0) - gammaln(n + conc) - gammaln(a) - gammaln(b) + gammaln(conc)
        llu = log_norm - gammaln(k + 1.0) - gammaln(n - k + 1.0) + gammaln(k + a) + gammaln(n - k + b)
    else:
        lc = gammaln(n + 1.0) - gammaln(k + 1.0) - gammaln(n - k + 1.0)
        llu = lc + k * np.log(pc) + (n - k) * np.log1p(-pc)
    if k_min < 2:
        z = np.zeros_like(pc, dtype=np.float64)
        return llu, z, z, z
    return llu, *_count_support(n, pc, k_min, conc if is_bb else 0.)


def _estimate_baf_conc_pair(
    alt: np.ndarray, dp: np.ndarray, seg_offsets: np.ndarray, threads: int = 1,
) -> tuple[float, float]:
    """Empirical-Bayes Beta-Binomial concentration estimates: (conc_alt, conc_null)."""
    n_segs = seg_offsets.size - 1
    if _core is not None:
        good_keys: list[tuple[tuple[int, int, int, int, int, int], int]] = []
        for s in range(n_segs):
            lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
            m = hi - lo
            if m < 25:
                continue
            d_s = dp[lo:hi].astype(np.uint64, copy=False) if int(np.min(dp[lo:hi])) >= 0 else dp[lo:hi].astype(np.int64, copy=False)
            a_s = np.clip(alt[lo:hi], 0, dp[lo:hi]).astype(np.uint64, copy=False) if d_s.dtype == np.uint64 else alt[lo:hi].astype(np.int64, copy=False)
            key = (
                m,
                int(np.sum(d_s)),
                int(np.sum(a_s)),
                int(np.sum(d_s * d_s)),
                int(np.sum(a_s * a_s)),
                int(np.sum(d_s * a_s)),
            )
            good_keys.append((key, s))
        if not good_keys:
            return 0.0, 0.0
        # Sort by content-invariant moments (tie-break equal tuples via digest of sorted (dp, alt))
        good_keys.sort(key=lambda x: x[0])
        ti = 0
        while ti < len(good_keys):
            tj = ti + 1
            while tj < len(good_keys) and good_keys[tj][0] == good_keys[ti][0]:
                tj += 1
            if tj - ti > 1:
                tied = []
                for tk in range(ti, tj):
                    s_t = good_keys[tk][1]
                    lo_t, hi_t = int(seg_offsets[s_t]), int(seg_offsets[s_t + 1])
                    ds_t = dp[lo_t:hi_t]
                    as_t = alt[lo_t:hi_t]
                    od_t = np.lexsort((as_t, ds_t))
                    dig = hashlib.blake2b(ds_t[od_t].tobytes() + as_t[od_t].tobytes(), digest_size=16).digest()
                    tied.append((dig, good_keys[tk]))
                tied.sort(key=lambda x: x[0])
                for tk in range(ti, tj):
                    good_keys[tk] = tied[tk - ti][1]
            ti = tj
        good = [s for _, s in good_keys]
        if len(good) > 64:
            pick = np.linspace(0, len(good) - 1, 64, dtype=np.int64)
            good = [good[int(i)] for i in pick]
        chunks_a: list[np.ndarray] = []
        chunks_d: list[np.ndarray] = []
        lens: list[int] = []
        per_seg_cap = max(500, 65536 // max(len(good), 1))
        for s in good:
            lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
            m = hi - lo
            ds_s = dp[lo:hi]
            as_s = alt[lo:hi]
            od_s = np.lexsort((as_s, ds_s))
            ds_s = ds_s[od_s]
            as_s = as_s[od_s]
            if m > per_seg_cap:
                sel = np.linspace(0, m - 1, per_seg_cap, dtype=np.int64)
                chunks_a.append(as_s[sel])
                chunks_d.append(ds_s[sel])
                lens.append(per_seg_cap)
            else:
                chunks_a.append(as_s)
                chunks_d.append(ds_s)
                lens.append(m)
        sub_alt = np.concatenate(chunks_a).astype(np.int32, copy=False)
        sub_dp = np.concatenate(chunks_d).astype(np.int32, copy=False)
        lens_a = np.asarray(lens, dtype=np.int64)
        sub_off = np.zeros(len(good) + 1, dtype=np.int64)
        np.cumsum(lens_a, out=sub_off[1:])
        nt = int(threads)

        # Outlier-robust hierarchical H0 marginal MLE jointly over (conc, sigma_p),
        # separating within-segment Beta-Binomial overdispersion from between-segment imbalance
        # without a hard per-segment significance threshold.
        p_grid = _BAF_CONC_P_GRID
        log_pw = _BAF_CONC_P_LOG_W

        def _hier_ll(c: float) -> float:
            tbl = _core.precompute_baf_table(sub_alt, sub_dp, None, None, sub_off, p_grid, 0.02, c, nt)
            ll_unif = _logsumexp(tbl + log_pw[None, :], axis=1)
            m_row = np.max(tbl, axis=1, keepdims=True)
            eb = np.exp(np.clip(tbl - m_row, -700.0, 0.0))
            best_ll = -1.0e300
            for sp in _SIGMA_P_CONC_GRID:
                ll_in = tbl[:, 0] if sp <= 1.0e-6 else (m_row[:, 0] + np.log(np.maximum(eb @ _BAF_CONC_KERNEL_ROWS[sp], 1.0e-300)))
                val = float(np.sum(np.logaddexp(_LOG_INLIER + ll_in, _LOG_OUTLIER + ll_unif)))
                if val > best_ll:
                    best_ll = val
            return best_ll

        conc_grid = [float(x) for x in np.geomspace(_CONC_MIN, _CONC_MAX, 10)] + [0.0]
        vals = [_hier_ll(c) for c in conc_grid]
        bi = int(np.argmax(vals))
        best_c = conc_grid[bi]
        best_v = vals[bi]
        if best_c > 0.0:
            lo_lc = math.log(conc_grid[bi - 1]) if bi > 0 else math.log(_CONC_MIN)
            hi_lc = math.log(conc_grid[bi + 1]) if (bi + 1 < len(conc_grid) - 1) else math.log(_CONC_MAX)
            opt = minimize_scalar(
                lambda lc: -_hier_ll(math.exp(lc)),
                bounds=(lo_lc, hi_lc),
                method="bounded",
                options={"xatol": 0.05, "maxiter": 6},
            )
            if -float(opt.fun) > best_v:
                best_c = math.exp(float(opt.x))
        return float(best_c), float(best_c)

    phis = []
    med_dps = []
    seg_ns = []
    for s in range(n_segs):
        lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
        if hi - lo < 25:
            continue
        k = alt[lo:hi].astype(np.float64)
        n = dp[lo:hi].astype(np.float64)
        ok = n >= 10.0
        m_ok = int(ok.sum())
        if m_ok < 25:
            continue
        k, n = k[ok], n[ok]
        phis.append(float(np.mean((k - 0.5 * n) ** 2 / (0.25 * n))))
        med_dps.append(float(np.median(n)))
        seg_ns.append(m_ok)
    if not phis:
        return 0.0, 0.0
    med_m = float(np.median(seg_ns)) if seg_ns else 100.0
    se_phi = math.sqrt(2.0 / max(med_m, 10.0))
    phi_hat = float(np.percentile(phis, 20)) + 0.8416 * se_phi
    if phi_hat <= 1.001:
        return 0.0, 0.0
    ndp = float(np.median(med_dps))
    conc = (ndp - 1.0) / max(phi_hat - 1.0, 1.0e-4) - 1.0
    if conc >= 1.0e5:
        return 0.0, 0.0
    c_val = float(np.clip(conc, _CONC_MIN, 1.0e5))
    return c_val, c_val



def _baf_table(
    alt: np.ndarray, dp: np.ndarray, ps: np.ndarray | None, phase: np.ndarray | None,
    seg_offsets: np.ndarray, p_grid: np.ndarray, sw_err: float, conc: float, threads: int,
) -> np.ndarray:
    """Segment x major-allele-frequency BAF log-likelihoods at one concentration (conc = 0 is Binomial)."""
    if _core is not None:
        return _core.precompute_baf_table(alt, dp, ps, phase, seg_offsets, p_grid, sw_err, conc, threads)
    n_segs = seg_offsets.size - 1
    out = np.zeros((n_segs, p_grid.size), dtype=np.float64)
    for s in range(n_segs):
        lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
        if ps is not None and phase is not None:
            out[s] = [_twin.phased_baf_loglik(alt[lo:hi], dp[lo:hi], ps[lo:hi], phase[lo:hi], float(pm), sw_err, conc) for pm in p_grid]
        elif hi > lo:
            n = dp[lo:hi, None].astype(np.float64)
            k = np.clip(alt[lo:hi, None].astype(np.float64), 0.0, n)
            e = [_log_binom_and_trunc(k, n, p[None, :], 0, conc)[0] for p in (p_grid, 1.0 - p_grid)]
            out[s] = np.sum(np.logaddexp(e[0], e[1]) + _LOG_HALF, axis=0)
    return out


def _fit_mixing_law(lik: np.ndarray) -> tuple[float, np.ndarray]:
    """Nonparametric maximum-likelihood mixing weights over the columns of a (units, support) likelihood matrix."""
    w = np.full(lik.shape[1], 1.0 / lik.shape[1])
    prev = -np.inf
    while True:
        mix = lik @ w
        cur = float(np.sum(np.log(mix)))
        if not cur - prev >= 1.0e-3:  # nats over the whole sample
            return cur, w
        prev = cur
        w = w * np.mean(lik / mix[:, None], axis=0)


def _baf_tables_by_law(node_tables: np.ndarray, p_grid: np.ndarray) -> list[np.ndarray]:
    """Segment BAF likelihoods with the Beta-Binomial concentration of each segment integrated out, one table per law.

    node_tables holds log L_s(p | conc) at the _CONC_NODES and, last, the Binomial limit; between nodes log L is smooth in
    log(conc) and spline-interpolated. A law w over concentrations is shared by all segments and turns the nodes into one
    table log sum_c w_c L_s(p | c). Excess allelic spread can be noise or imbalance, so the sample does not settle w alone.
    Two readings of it are returned, both nonparametric maximum-likelihood (Kiefer-Wolfowitz) laws, and the diploid null
    and every tumor model choose between the same two: beside the imbalance spread that fits the sample best, which
    credits small excess to noise, and with each segment's imbalance unrestricted, which credits it to imbalance.
    """
    n_segs = node_tables.shape[1]
    informative = np.flatnonzero(np.any(node_tables != 0.0, axis=(0, 2)))
    if informative.size == 0:
        return [np.zeros((n_segs, p_grid.size), dtype=np.float64)]
    # Content order, so that relabelling segments cannot change a bit of the fitted law
    seg = np.array(sorted(informative.tolist(), key=lambda s: node_tables[:, s].tobytes()), dtype=np.int64)

    def support_ll(rows: np.ndarray) -> np.ndarray:
        t = np.transpose(node_tables[:, rows], (1, 0, 2))  # (rows, nodes, p)
        return np.concatenate([np.matmul(_CONC_INTERP, t[:, :-1]), t[:, -1:]], axis=1)  # (rows, support, p)

    dp_w = _trapz_weights(p_grid)
    sp_grid = (0.0, *np.geomspace(0.5 * float(np.max(np.diff(p_grid))), float(p_grid[-1] - p_grid[0]), 10))
    kern = np.zeros((p_grid.size, len(sp_grid) + 1), dtype=np.float64)
    for j, sp in enumerate(sp_grid):
        k = _build_baf_kernel(p_grid, sp)
        kern[:, j] = k[0] if k is not None else np.eye(1, p_grid.size)[0]
    kern[:, -1] = dp_w / float(np.sum(dp_w))
    chunks = [seg[i:i + 64] for i in range(0, seg.size, 64)]
    lik = []
    for rows in chunks:
        ll = support_ll(rows)
        ll -= np.max(ll, axis=(1, 2), keepdims=True)
        lik.append(np.matmul(np.exp(np.maximum(ll, -700.0)), kern))
    m_all = np.concatenate(lik, axis=0)  # (segments, support, imbalance SD); last column is the outlier component
    outlier = m_all[:, :, -1]
    by_spread = [(1.0 - _OUTLIER_FRAC) * m_all[:, :, j] + _OUTLIER_FRAC * outlier for j in range(len(sp_grid))]
    own = max((_fit_mixing_law(m) for m in by_spread), key=lambda f: f[0])[1]
    unrestricted = _fit_mixing_law(outlier)[1]
    log_w = np.log(np.maximum(np.stack([own, unrestricted]), 1.0e-300))
    out = np.zeros((len(log_w), n_segs, p_grid.size), dtype=np.float64)
    for rows in chunks:
        ll = support_ll(rows)
        for t, lw in zip(out, log_w):
            t[rows] = _logsumexp(ll + lw[None, :, None], axis=1)
    return list(out)


def _estimate_switch_error(
    alt: np.ndarray, dp: np.ndarray, ps: np.ndarray, phase: np.ndarray,
    seg_offsets: np.ndarray, conc: float,
) -> float:
    if _core is None:
        return 0.02
    n_segs = seg_offsets.size - 1
    seg_scores = []
    for s in range(n_segs):
        lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
        if hi - lo < 20:
            continue
        k = alt[lo:hi].astype(np.float64)
        n = np.maximum(dp[lo:hi].astype(np.float64), 1.0)
        seg_scores.append((float(np.mean((k / n - 0.5) ** 2)), hi - lo, int(np.sum(dp[lo:hi], dtype=np.int64)), int(np.sum(alt[lo:hi], dtype=np.int64)), s))
    seg_scores.sort(key=lambda x: (-x[0], -x[1], -x[2], -x[3]))
    top_segs = [x[4] for x in seg_scores[:8]]
    if not top_segs:
        return 0.02
    sw_grid = [0.002, 0.008, 0.02, 0.05, 0.12]
    p_cands = [0.54, 0.62, 0.72, 0.85]
    best_sw = 0.02
    best_ll = -1.0e300
    for sw in sw_grid:
        tot = 0.0
        for s in top_segs:
            lo, hi = int(seg_offsets[s]), int(seg_offsets[s + 1])
            best_p = max(
                float(_core.phased_baf_loglik(alt[lo:hi], dp[lo:hi], ps[lo:hi], phase[lo:hi], pm, sw, conc))
                for pm in p_cands
            )
            tot += best_p
        if tot > best_ll:
            best_ll = tot
            best_sw = sw
    return best_sw


def _interp_baf_rows(baf_table: np.ndarray, p_grid: np.ndarray, p_query: np.ndarray) -> np.ndarray:
    """Vectorized linear interpolation of p_query along each row of baf_table for any monotonic grid."""
    ng = p_grid.size
    if ng == 0:
        return np.zeros((baf_table.shape[0], p_query.size), dtype=np.float64)
    if ng == 1:
        return np.repeat(baf_table[:, :1], p_query.size, axis=1)
    pc = np.clip(p_query, float(p_grid[0]), float(p_grid[-1]))
    hi = np.clip(np.searchsorted(p_grid, pc, side="right"), 1, ng - 1)
    lo = hi - 1
    denom = np.maximum(p_grid[hi] - p_grid[lo], 1.0e-15)
    frac = (pc - p_grid[lo]) / denom
    return baf_table[:, lo] * (1.0 - frac)[None, :] + baf_table[:, hi] * frac[None, :]


class _StatePriorTable:
    """Cached normalized karyotype log-priors: undoubled (0x) and doubled (2x WGD).

    With altered set, it is instead the one-class prior of a mostly unaltered karyotype: a segment keeps the state every
    segment started from, (1, 1) or after genome doubling (2, 2), with probability 1 - altered, and otherwise draws from
    the 0x law, or after doubling from the evolved post-WGD law.
    """

    def __init__(self, sa: np.ndarray, sb: np.ndarray, altered: float | None = None, wgd: bool = False) -> None:
        self.altered = altered
        self.wgd = wgd
        self.k_start = int(np.flatnonzero((sa == (2 if wgd else 1)) & (sb == (2 if wgd else 1)))[0])
        self.sa = sa
        self.sb = sb
        self.ct = (sa + sb).astype(np.float64)
        self.ct.setflags(write=False)
        self.is_even = (sa % 2 == 0) & (sb % 2 == 0)
        uniq_ct, ct_inv = np.unique(self.ct, return_inverse=True)
        uniq_ct.setflags(write=False)
        ct_inv.setflags(write=False)
        ct_groups = []
        for gi in range(uniq_ct.size):
            g = np.flatnonzero(ct_inv == gi)
            g.setflags(write=False)
            ct_groups.append(g)
        self.uniq_ct = uniq_ct
        self.ct_inv = ct_inv
        self.ct_groups: tuple[np.ndarray, ...] = tuple(ct_groups)
        self.is_homdel = (sa == 0) & (sb == 0)
        self.log_fact_ct = gammaln(self.ct + 1.0)
        self.log_part_ct = np.log((sa + sb) // 2 + 1.0)
        ch = self.ct * 0.5
        self.ch = ch
        self.log_fact_ch = gammaln(ch + 1.0)
        self.log_part_ch = np.log((sa + sb) // 4 + 1.0)
        self.log_hd_w = math.log(_HOMDEL_PRIOR_W)
        self.is_high = self.ct > _MAX_EXACT_CN
        self.has_high = bool(np.any(self.is_high))
        if self.has_high:
            raw_slab = np.zeros_like(self.ct, dtype=np.float64)
            for gi, idx_g in enumerate(self.ct_groups):
                c_val = float(self.uniq_ct[gi])
                if c_val > _MAX_EXACT_CN:
                    raw_slab[idx_g] = (c_val ** -1.5) / float(idx_g.size)
            raw_slab /= max(float(np.sum(raw_slab)), 1.0e-300)
            self.log_slab = np.where(self.is_high, np.log(np.maximum(_AMP_SLAB_W * raw_slab, 1.0e-300)), -1.0e30)
            self.log_keep_base = math.log(1.0 - _AMP_SLAB_W)
        else:
            self.log_slab = np.full_like(self.ct, -1.0e30)
            self.log_keep_base = 0.0

    def doubled(self, psi: float) -> bool:
        """Whether the doubled classes are active at this ploidy."""
        return self.altered is None and psi > 2.0 + 1.0e-6

    def ploidy_allowed(self, psi: float) -> bool:
        """Whether losing, or maximally amplifying, every altered segment brackets this mean ploidy."""
        start = 4.0 if self.wgd else 2.0
        cap_bulk = max(float(_MAX_EXACT_CN), _PSI_GRID_MAX)
        lo, hi = start * (1.0 - self.altered), start + (cap_bulk - start) * self.altered
        return lo - 1.0e-9 <= psi <= hi + 1.0e-9 and (not self.wgd or psi > 2.0 + 1.0e-6)

    def _norm_base_and_slab(self, lp_base: np.ndarray) -> np.ndarray:
        if not self.has_high:
            log_z = float(_logsumexp(lp_base, axis=0))
            return lp_base - log_z
        lp_low = np.where(self.is_high, -1.0e30, lp_base)
        log_z = float(_logsumexp(lp_low, axis=0))
        return np.where(self.is_high, self.log_slab, (lp_low - log_z) + self.log_keep_base)

    def log_prior_main(self, psi: float) -> np.ndarray:
        """Prior of the first (or, with altered set, only) karyotype class."""
        if self.altered is None:
            return self.log_prior_0x(psi)
        lp = math.log(self.altered) + (self.log_prior_2x_post(psi) if self.wgd else self.log_prior_0x(psi))
        if self.altered < 1.0:
            lp[self.k_start] = np.logaddexp(math.log1p(-self.altered), lp[self.k_start])
        return lp

    def log_prior_0x(self, psi: float) -> np.ndarray:
        """Analytically normalized zero-suppressed Poisson(c; psi) / (floor(c/2) + 1) + heavy-tailed ecDNA slab prior."""
        ps = max(psi, 1.0e-3)
        ct_safe = np.minimum(self.ct, float(_MAX_EXACT_CN))
        lp = ct_safe * math.log(ps) - ps - self.log_fact_ct - self.log_part_ct
        lp = np.where(self.is_homdel, lp + self.log_hd_w, lp)
        if not self.has_high:
            log_z = math.log(max(1.0 - (1.0 - _HOMDEL_PRIOR_W) * math.exp(-ps), 1.0e-12))
            return lp - log_z
        return self._norm_base_and_slab(lp)

    def _log_even_unnorm(self, psi: float) -> np.ndarray:
        psi_half = 0.5 * psi
        ch_safe = np.minimum(self.ch, 0.5 * float(_MAX_EXACT_CN))
        lp = np.where(
            self.is_even & (~self.is_high),
            ch_safe * math.log(psi_half) - psi_half - self.log_fact_ch - self.log_part_ch,
            -1.0e30,
        )
        return np.where(self.is_homdel, lp + self.log_hd_w, lp)

    def log_prior_2x(self, psi: float) -> np.ndarray:
        """Analytically normalized pure doubled-karyotype prior (2*n_A, 2*n_B) on doubled-0x domain (psi >= _WGD_PURE_PSI_MIN)."""
        if psi < _WGD_PURE_PSI_MIN - 1.0e-9 or psi > _WGD_PURE_PSI_MAX + 1.0e-9:
            return np.full_like(self.ct, -1.0e30)
        lp = self._log_even_unnorm(psi)
        if not self.has_high:
            psi_half = 0.5 * psi
            log_z = math.log(max(1.0 - (1.0 - _HOMDEL_PRIOR_W) * math.exp(-psi_half), 1.0e-12))
            return np.where(self.is_even, lp - log_z, -1.0e30)
        return self._norm_base_and_slab(lp)

    def log_prior_2x_post(self, psi: float) -> np.ndarray:
        """Smoothly hyperdiploid, analytically normalized post-WGD prior (blending 0x into 50/50 doubled+altered above psi=2)."""
        if psi <= 2.0 + 1.0e-6:
            return np.full_like(self.ct, -1.0e30)
        wp = 0.5 * float(np.clip((psi - 2.0) / _WGD_HYPERDIPLOID_SPAN, 0.0, 1.0))
        ps = max(psi, 1.0e-3)
        ct_safe = np.minimum(self.ct, float(_MAX_EXACT_CN))
        lp0_u = np.where(self.is_high, -1.0e30, ct_safe * math.log(ps) - ps - self.log_fact_ct - self.log_part_ct)
        lp0_u = np.where(self.is_homdel, lp0_u + self.log_hd_w, lp0_u)
        z0 = float(np.sum(np.exp(np.clip(lp0_u[~self.is_high], -700.0, 700.0))))
        lpe_u = self._log_even_unnorm(psi)
        ze = float(np.sum(np.exp(np.clip(lpe_u[~self.is_high], -700.0, 700.0))))
        lp_mix = np.logaddexp(
            math.log(max(wp, 1.0e-12)) + (lpe_u - math.log(max(ze, 1.0e-12))),
            math.log(max(1.0 - wp, 1.0e-12)) + (lp0_u - math.log(max(z0, 1.0e-12))),
        )
        if not self.has_high:
            return lp_mix
        return np.where(self.is_high, self.log_slab, lp_mix + self.log_keep_base)


_STUDENT_T_C = float(gammaln(0.5 * (_LRR_T_DF + 1.0)) - gammaln(0.5 * _LRR_T_DF) - 0.5 * math.log(_LRR_T_DF * math.pi))
_OUTLIER_T_C = float(gammaln(0.5 * (_OUTLIER_T_DF + 1.0)) - gammaln(0.5 * _OUTLIER_T_DF) - 0.5 * math.log(_OUTLIER_T_DF * math.pi))
_LOG_INLIER = math.log(1.0 - _OUTLIER_FRAC)
_LOG_OUTLIER = math.log(_OUTLIER_FRAC)
_HALF_LRR_DF1 = 0.5 * (_LRR_T_DF + 1.0)


class _ScaleLaw(NamedTuple):
    """Uneven LRR noise: a segment's Student-t4 scale is ratio[j] >= 1 times the common one with probability exp(log_w[j])."""

    log_w: tuple[float, ...]
    ratio: tuple[float, ...]


def _lrr_scale_law(lrr: np.ndarray, se: np.ndarray) -> _ScaleLaw:
    """Nonparametric maximum-likelihood law of LRR noise scales across segments around their median."""
    grid = _SIGMA_SEG_GRID[::3]
    sig = np.sqrt(se[:, None] ** 2 + grid ** 2 + _SIGMA_LRR_FLOOR ** 2)
    d = (lrr - float(np.median(lrr)))[:, None]
    ll = np.logaddexp(_LOG_INLIER + _box_t4_logpdf(d, sig), _LOG_OUTLIER + _outlier_lrr_logpdf(d, sig))
    w = _fit_mixing_law(np.exp(ll - np.max(ll, axis=1, keepdims=True)))[1]
    keep = w > 0.01  # INFRA: atoms holding under 1% of the segments cost time and move no call
    w, scale = w[keep] / float(np.sum(w[keep])), np.sqrt(grid[keep] ** 2 + _SIGMA_LRR_FLOOR ** 2)
    ratio = scale / float(scale[0])  # the common scale is the quietest segments', so no ratio undercuts the noise floor
    return _ScaleLaw(tuple(np.log(w).tolist()), tuple(ratio.tolist()))


def _outlier_lrr_logpdf(d: np.ndarray, sig: np.ndarray) -> np.ndarray:
    """Broad Student-t3 density of polymorphic or paralogous segments, shared by both hypotheses."""
    sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    return _OUTLIER_T_C - np.log(sig_out) - 0.5 * (_OUTLIER_T_DF + 1.0) * np.log1p((d * d) / (_OUTLIER_T_DF * sig_out * sig_out))


def _box_t4_logpdf(d: np.ndarray, sig: np.ndarray, alpha: float | _ScaleLaw = 0.0) -> np.ndarray:
    """Exact algebraic log-density of Uniform(-w, +w) * (sig_t * t_4) with w = alpha * sig_t.

    At alpha == 0 this reduces identically to Student-t(df=4, scale=sig); as alpha increases
    it smoothly spans platykurtic flat-top distributions up to exact Uniform while keeping
    Student-t_4 heavy tails outside [-w, +w] with zero cancellation in the upper tail. A _ScaleLaw in
    place of alpha mixes t_4 densities over the segments' own noise scales, relative to sig.
    """
    if isinstance(alpha, _ScaleLaw):
        out = alpha.log_w[0] + _box_t4_logpdf(d, sig * alpha.ratio[0])
        for lw, r in zip(alpha.log_w[1:], alpha.ratio[1:]):
            out = np.logaddexp(out, lw + _box_t4_logpdf(d, sig * r))
        return out
    if alpha <= 1.0e-9:
        return _STUDENT_T_C - np.log(sig) - _HALF_LRR_DF1 * np.log1p((d * d) / (_LRR_T_DF * sig * sig))
    inv_norm = 1.0 / math.sqrt(1.0 + (alpha * alpha) / 3.0)
    scale_t = sig * inv_norm
    w = alpha * scale_t
    ad = np.abs(d)
    a = (ad - w) / scale_t
    b = (ad + w) / scale_t
    pos_a = a >= 0.0
    aa = np.abs(a)
    aa2 = aa * aa
    ua = _LRR_T_DF + aa2
    ua32 = ua * np.sqrt(ua)
    b2 = b * b
    ub = _LRR_T_DF + b2
    ub32 = ub * np.sqrt(ub)
    sa = (2.0 * (16.0 + 3.0 * aa2)) / (ua32 * (ua32 + aa * (6.0 + aa2)))
    sb = (2.0 * (16.0 + 3.0 * b2)) / (ub32 * (ub32 + b * (6.0 + b2)))
    diff_pos = sa - sb
    diff_neg = (b * (6.0 + b2)) / (2.0 * ub32) + (aa * (6.0 + aa2)) / (2.0 * ua32)
    diff = np.where(pos_a, diff_pos, diff_neg)
    h = b - a
    use_dir = (diff > 1.0e-12 * np.maximum(sa, 1.0e-300)) & (h > 1.0e-3)
    log_diff = np.empty_like(diff)
    if np.all(use_dir):
        np.log(np.maximum(diff, 1.0e-300), out=log_diff)
    else:
        log_diff[use_dir] = np.log(np.maximum(diff[use_dir], 1.0e-300))
        fb = ~use_dir
        af = a[fb]
        bf = b[fb]
        mf = 0.5 * (af + bf)
        la = _STUDENT_T_C - _HALF_LRR_DF1 * np.log1p((af * af) / _LRR_T_DF)
        lm = _STUDENT_T_C - _HALF_LRR_DF1 * np.log1p((mf * mf) / _LRR_T_DF)
        lb = _STUDENT_T_C - _HALF_LRR_DF1 * np.log1p((bf * bf) / _LRR_T_DF)
        mx = np.maximum(np.maximum(la, lm), lb)
        log_diff[fb] = np.log(np.maximum(bf - af, 1.0e-300)) + mx + np.log(
            np.maximum((np.exp(la - mx) + 4.0 * np.exp(lm - mx) + np.exp(lb - mx)) / 6.0, 1.0e-300)
        )
    return log_diff - np.log(2.0 * w)


def _eval_marginal_cn_pre(
    lrr: np.ndarray, sig: np.ndarray, lo_c: np.ndarray, lp0: np.ndarray,
    lp2p: np.ndarray | None, lp2m: np.ndarray | None,
    baf_conv: np.ndarray, p_grid: np.ndarray, priors: _StatePriorTable,
    rho: float, psi: float, alpha: float | _ScaleLaw = 0.0,
) -> float:
    """Fast scalar marginal CN log-likelihood reusing precomputed sig, lo_c, and class priors across rho searches."""
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu = np.log2(ds / dg)
    p_maj = np.clip((rho * priors.sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    ll_emit = _box_t4_logpdf(lrr[:, None] - mu[None, :], sig[:, None], alpha) + _interp_baf_rows(baf_conv, p_grid, p_maj)
    tot0 = float(np.sum(np.logaddexp(_LOG_INLIER + _logsumexp(lp0[None, :] + ll_emit, axis=1), lo_c)))
    lw0, lw2p, lw2m = _class_log_weights(psi, lp2p is not None)
    if lp2p is not None and lp2m is not None:
        tot2p = float(np.sum(np.logaddexp(_LOG_INLIER + _logsumexp(lp2p[None, :] + ll_emit, axis=1), lo_c)))
        tot2m = float(np.sum(np.logaddexp(_LOG_INLIER + _logsumexp(lp2m[None, :] + ll_emit, axis=1), lo_c)))
        return float(np.logaddexp(lw0 + tot0, np.logaddexp(lw2p + tot2p, lw2m + tot2m)))
    return lw0 + tot0


def _eval_marginal_cn(
    lrr: np.ndarray, se: np.ndarray, baf_conv: np.ndarray, p_grid: np.ndarray,
    priors: _StatePriorTable, rho: float, psi: float, sig_seg: float,
    ll_baf_out: np.ndarray, alpha: float | _ScaleLaw = 0.0,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Exact marginalized CN log-likelihood over discrete states and {0x, 2x} karyotype classes."""
    sig = np.sqrt(se * se + sig_seg * sig_seg + _SIGMA_LRR_FLOOR * _SIGMA_LRR_FLOOR)
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu = np.log2(ds / dg)
    p_maj = np.clip((rho * priors.sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    d = lrr[:, None] - mu[None, :]
    ll_l = _box_t4_logpdf(d, sig[:, None], alpha)
    ll_b = _interp_baf_rows(baf_conv, p_grid, p_maj)
    ll_emit = ll_l + ll_b

    sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    ll_out = _OUTLIER_T_C - np.log(sig_out) - 0.5 * (_OUTLIER_T_DF + 1.0) * np.log1p((lrr * lrr) / (_OUTLIER_T_DF * sig_out * sig_out)) + ll_baf_out

    lo_c = _LOG_OUTLIER + ll_out
    lp0 = priors.log_prior_main(psi)
    comp0 = lp0[None, :] + ll_emit
    tot0 = float(np.sum(np.logaddexp(_LOG_INLIER + _logsumexp(comp0, axis=1), lo_c)))
    if priors.doubled(psi):
        lp2p = priors.log_prior_2x(psi)
        lp2m = priors.log_prior_2x_post(psi)
        comp2p = lp2p[None, :] + ll_emit
        comp2m = lp2m[None, :] + ll_emit
        tot2p = float(np.sum(np.logaddexp(_LOG_INLIER + _logsumexp(comp2p, axis=1), lo_c)))
        tot2m = float(np.sum(np.logaddexp(_LOG_INLIER + _logsumexp(comp2m, axis=1), lo_c)))
        lw0, lw2p, lw2m = _class_log_weights(psi, True)
        tot = float(np.logaddexp(lw0 + tot0, np.logaddexp(lw2p + tot2p, lw2m + tot2m)))
        w0_v, w2p_v, w2m_v = lw0 + tot0, lw2p + tot2p, lw2m + tot2m
        if w2p_v >= w0_v and w2p_v >= w2m_v:
            best_lp, best_comp = lp2p, comp2p
        elif w2m_v >= w0_v:
            best_lp, best_comp = lp2m, comp2m
        else:
            best_lp, best_comp = lp0, comp0
    else:
        lw0, _, _ = _class_log_weights(psi, False)
        tot = lw0 + tot0
        best_lp, best_comp = lp0, comp0
    return tot, best_comp, best_lp


def _best_sigma_p(
    lrr: np.ndarray, se: np.ndarray, baf_convs: dict[tuple[int, float], np.ndarray], sp_cands: tuple[tuple[int, float], ...],
    p_grid: np.ndarray, priors: _StatePriorTable, rho: float, psi: float, sig_seg: float,
    ll_baf_out: np.ndarray, alpha: float | _ScaleLaw = 0.0,
) -> tuple[int, float]:
    """Select maximizing sigma_p while computing LRR emissions once across all candidates."""
    if len(sp_cands) <= 1:
        return sp_cands[0]
    sig = np.sqrt(se * se + sig_seg * sig_seg + _SIGMA_LRR_FLOOR * _SIGMA_LRR_FLOOR)
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu = np.log2(ds / dg)
    p_maj = np.clip((rho * priors.sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    ll_l = _box_t4_logpdf(lrr[:, None] - mu[None, :], sig[:, None], alpha)
    sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    lo_c = _LOG_OUTLIER + _OUTLIER_T_C - np.log(sig_out) - 0.5 * (_OUTLIER_T_DF + 1.0) * np.log1p((lrr * lrr) / (_OUTLIER_T_DF * sig_out * sig_out)) + ll_baf_out
    has_2x = priors.doubled(psi)
    lp0 = priors.log_prior_main(psi)[None, :] + ll_l
    lp2p = (priors.log_prior_2x(psi)[None, :] + ll_l) if has_2x else None
    lp2m = (priors.log_prior_2x_post(psi)[None, :] + ll_l) if has_2x else None
    best_sp = sp_cands[0]
    best_v = -1.0e300
    for sp_c in sp_cands:
        ll_b = _interp_baf_rows(baf_convs[sp_c], p_grid, p_maj)
        tot0 = float(np.sum(np.logaddexp(_LOG_INLIER + _logsumexp(lp0 + ll_b, axis=1), lo_c)))
        lw0, lw2p, lw2m = _class_log_weights(psi, has_2x and lp2p is not None and lp2m is not None)
        if has_2x and lp2p is not None and lp2m is not None:
            tot2p = float(np.sum(np.logaddexp(_LOG_INLIER + _logsumexp(lp2p + ll_b, axis=1), lo_c)))
            tot2m = float(np.sum(np.logaddexp(_LOG_INLIER + _logsumexp(lp2m + ll_b, axis=1), lo_c)))
            v = float(np.logaddexp(lw0 + tot0, np.logaddexp(lw2p + tot2p, lw2m + tot2m)))
        else:
            v = lw0 + tot0
        if v > best_v:
            best_v = v
            best_sp = sp_c
    return best_sp


def _profile_sigma_seg_alphas(
    lrr: np.ndarray, se: np.ndarray, baf_conv: np.ndarray, p_grid: np.ndarray,
    priors: _StatePriorTable, rho: float, psi: float, sig_grid: np.ndarray,
    ll_baf_out: np.ndarray, alphas: tuple[float | _ScaleLaw, ...] = _LRR_BOX_ALPHAS,
) -> tuple[list[float], list[float]]:
    """Vectorized profile maximization of sigma_seg for each boxcar-t4 shape alpha in alphas.

    Collapses states sharing identical total copy number (ct) before evaluating LRR densities
    over 64-segment C-contiguous chunks, keeping the profile objective exact while lowering
    compute and peak temporary memory.
    """
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3)
    ds_u = np.maximum(rho * priors.uniq_ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu_u = np.log2(ds_u / dg)
    ds = ds_u[priors.ct_inv]
    p_maj = np.clip((rho * priors.sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    ll_b = _interp_baf_rows(baf_conv, p_grid, p_maj)  # (S, K)
    has_2x = priors.doubled(psi)
    lp0 = priors.log_prior_main(psi)
    lp2p = priors.log_prior_2x(psi) if has_2x else None
    lp2m = priors.log_prior_2x_post(psi) if has_2x else None
    n_s = lrr.size
    n_m = sig_grid.size
    n_u = priors.uniq_ct.size
    d_u = lrr[:, None] - mu_u[None, :]  # (S, U)
    sig = np.sqrt(se[:, None] ** 2 + sig_grid[None, :] ** 2 + _SIGMA_LRR_FLOOR ** 2)  # (S, M)
    sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    lo_all = (
        _LOG_OUTLIER
        + _OUTLIER_T_C
        - np.log(sig_out)
        - 0.5 * (_OUTLIER_T_DF + 1.0) * np.log1p((lrr[:, None] ** 2) / (_OUTLIER_T_DF * sig_out * sig_out))
        + ll_baf_out[:, None]
    )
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
        del eb2p_s, eb2m_s
    else:
        eb_s = eb0_s[:, :, None]
        mb_s = mb0_s[:, None]
    del eb0_s
    n_c = eb_s.shape[2]
    eb_g = np.empty((n_s, n_u, n_c), dtype=np.float64)
    for gi, idx in enumerate(priors.ct_groups):
        if idx.size == 1:
            eb_g[:, gi, :] = eb_s[:, idx[0], :]
        else:
            eb_g[:, gi, :] = np.sum(eb_s[:, idx, :], axis=1)
    del eb_s

    need_t = n_s > 0 and any(al == 0.0 for al in alphas)
    d2_u: np.ndarray | None = None
    inv_df_sig2: np.ndarray | None = None
    base_sig: np.ndarray | None = None
    u_buf: np.ndarray | None = None
    el_buf: np.ndarray | None = None
    if need_t:
        d2_u = d_u * d_u
        inv_df_sig2 = 1.0 / (_LRR_T_DF * sig * sig)
        base_sig = _LOG_INLIER + _STUDENT_T_C - np.log(sig)  # (S, M)
        sc_max = min(_PROFILE_SEG_CHUNK, n_s)
        u_buf = np.empty((sc_max, n_m, n_u), dtype=np.float64)
        el_buf = np.empty((sc_max, n_m, n_u), dtype=np.float64)

    for al in alphas:
        t_all = np.zeros((n_m, n_c), dtype=np.float64)
        if al == 0.0 and d2_u is not None and inv_df_sig2 is not None and base_sig is not None and u_buf is not None and el_buf is not None:
            for s0 in range(0, n_s, _PROFILE_SEG_CHUNK):
                s1 = min(n_s, s0 + _PROFILE_SEG_CHUNK)
                sc = s1 - s0
                # Exact df=4 identity: (1 + x)^(-5/2) = inv_u^2 * sqrt(inv_u); overflow-safe after reciprocal (0 <= inv_u <= 1).
                inv_u = u_buf[:sc]
                el = el_buf[:sc]
                np.multiply(d2_u[s0:s1, None, :], inv_df_sig2[s0:s1, :, None], out=inv_u)
                inv_u += 1.0
                np.reciprocal(inv_u, out=inv_u)
                np.sqrt(inv_u, out=el)
                inv_u *= inv_u
                inv_u *= el
                s_prod = np.matmul(inv_u, eb_g[s0:s1])  # (sc, M, C)
                in_ll = base_sig[s0:s1, :, None] + mb_s[s0:s1, None, :] + np.log(np.maximum(s_prod, 1.0e-300))
                t_all += np.sum(np.logaddexp(in_ll, lo_all[s0:s1, :, None]), axis=0)
        else:
            for s0 in range(0, n_s, _PROFILE_SEG_CHUNK):
                s1 = min(n_s, s0 + _PROFILE_SEG_CHUNK)
                ll_l = _box_t4_logpdf(d_u[s0:s1, None, :], sig[s0:s1, :, None], al)  # (sc, M, U)
                ml = np.max(ll_l, axis=2)
                el = np.exp(np.clip(ll_l - ml[:, :, None], -700.0, 0.0))
                s_prod = np.matmul(el, eb_g[s0:s1])  # (sc, M, C)
                in_ll = _LOG_INLIER + ml[:, :, None] + mb_s[s0:s1, None, :] + np.log(np.maximum(s_prod, 1.0e-300))
                t_all += np.sum(np.logaddexp(in_ll, lo_all[s0:s1, :, None]), axis=0)
        lw0, lw2p, lw2m = _class_log_weights(psi, has_2x)
        if has_2x:
            tot = np.logaddexp(lw0 + t_all[:, 0], np.logaddexp(lw2p + t_all[:, 1], lw2m + t_all[:, 2]))
        else:
            tot = lw0 + t_all[:, 0]
        bi = int(np.argmax(tot))
        best_lls.append(float(tot[bi]))
        best_sigs.append(float(sig_grid[bi]))
    return best_lls, best_sigs


def _best_sigma_seg(
    lrr: np.ndarray, se: np.ndarray, baf_conv: np.ndarray, p_grid: np.ndarray,
    priors: _StatePriorTable, rho: float, psi: float, sig_grid: np.ndarray,
    ll_baf_out: np.ndarray, alpha: float | _ScaleLaw = 0.0,
) -> float:
    """Vectorized profile maximization of segment-level excess LRR SD sigma_seg."""
    _, sigs = _profile_sigma_seg_alphas(lrr, se, baf_conv, p_grid, priors, rho, psi, sig_grid, ll_baf_out, alphas=(alpha,))
    return sigs[0]


def _delta_lrr_center(lrr: np.ndarray, weights: np.ndarray | None = None) -> float:
    """Depth-ratio weighted mean log2 offset (0 when already mean-ratio normalized)."""
    lin = np.power(2.0, np.clip(lrr, -3.0, 3.0))
    if weights is not None:
        w_sum = float(np.sum(weights))
        if w_sum > 0.0:
            mean_r = float(np.sum(weights * lin) / w_sum)
            return float(np.clip(math.log2(max(mean_r, 1.0e-4)), -_DELTA_LRR_BOUND, _DELTA_LRR_BOUND))
    mean_r = float(np.mean(lin)) if lin.size > 0 else 1.0
    return float(np.clip(math.log2(max(mean_r, 1.0e-4)), -_DELTA_LRR_BOUND, _DELTA_LRR_BOUND))


def _eval_diploid_null(
    lrr: np.ndarray,
    se: np.ndarray,
    ll_baf0_list: np.ndarray | list[np.ndarray],
    ll_baf_out: np.ndarray,
    sigma_delta: float | None = None,
    shapes: tuple[float | _ScaleLaw, ...] = _LRR_BOX_ALPHAS,
    shape_lw: tuple[float, ...] = _LRR_BOX_LOG_W,
) -> float:
    """Diploid null H0 marginalized over boxcar-t4 shape alpha and profiled over (sigma_seg, sigma_p, delta_lrr)."""
    sd = _SIGMA_DELTA_LRR if sigma_delta is None else float(sigma_delta)
    if isinstance(ll_baf0_list, np.ndarray) and ll_baf0_list.ndim == 1:
        b0_rows = [ll_baf0_list]
    else:
        b0_rows = list(ll_baf0_list)
    sig_grid = _SIGMA_SEG_GRID
    sig = np.sqrt(se[:, None] ** 2 + sig_grid[None, :] ** 2 + _SIGMA_LRR_FLOOR ** 2)
    sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    log_so = np.log(sig_out)
    inv_odf_s2 = 1.0 / (_OUTLIER_T_DF * sig_out * sig_out)
    half_odf1 = 0.5 * (_OUTLIER_T_DF + 1.0)

    def _at_delta(dl: float, al: float | _ScaleLaw) -> float:
        r = lrr - dl
        ll_l = _box_t4_logpdf(r[:, None], sig, al)
        ll_out = _LOG_OUTLIER + _OUTLIER_T_C - log_so - half_odf1 * np.log1p((r[:, None] ** 2) * inv_odf_s2) + ll_baf_out[:, None]
        pen = -0.5 * (dl / sd) ** 2 if sd > 0.0 else 0.0
        best_sp_v = -1.0e300
        for b0 in b0_rows:
            v = float(np.max(np.sum(np.logaddexp(_LOG_INLIER + ll_l + b0[:, None], ll_out), axis=0))) + pen
            if v > best_sp_v:
                best_sp_v = v
        return best_sp_v

    if sd <= 0.0 or lrr.size == 0:
        per_a = np.array([_at_delta(0.0, al) + lw for al, lw in zip(shapes, shape_lw)], dtype=np.float64)
        return float(_logsumexp(per_a, axis=0))

    med = float(np.median(lrr))
    dgrid = np.unique(np.clip(np.concatenate([
        np.linspace(-_DELTA_LRR_BOUND, _DELTA_LRR_BOUND, 21),
        np.linspace(med - 0.12, med + 0.12, 25),
        [0.0, med],
    ]), -_DELTA_LRR_BOUND, _DELTA_LRR_BOUND))
    per_a_vals: list[float] = []
    for al, lw in zip(shapes, shape_lw):
        vals = [_at_delta(float(dl), al) for dl in dgrid]
        bi = int(np.argmax(vals))
        best = vals[bi]
        step = 0.015
        lo = max(-_DELTA_LRR_BOUND, float(dgrid[bi]) - step)
        hi = min(_DELTA_LRR_BOUND, float(dgrid[bi]) + step)
        for dl in np.linspace(lo, hi, 11):
            v = _at_delta(float(dl), al)
            if v > best:
                best = v
        per_a_vals.append(best + lw)
    return float(_logsumexp(np.asarray(per_a_vals, dtype=np.float64), axis=0))


def _best_delta_lrr(
    lrr: np.ndarray, se: np.ndarray, baf_conv: np.ndarray, p_grid: np.ndarray,
    priors: _StatePriorTable, rho: float, psi: float, sig_seg: float,
    ll_baf_out: np.ndarray, d_cur: float = 0.0, wide: bool = False, alpha: float | _ScaleLaw = 0.0,
) -> float:
    """Two-stage vectorized profile maximization of global LRR offset delta_lrr ~ N(0, _SIGMA_DELTA_LRR^2)."""
    sd = float(_SIGMA_DELTA_LRR)
    if sd <= 0.0 or lrr.size == 0:
        return 0.0
    sig = np.sqrt(se * se + sig_seg * sig_seg + _SIGMA_LRR_FLOOR * _SIGMA_LRR_FLOOR)
    dg = max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu = np.log2(ds / dg)
    p_maj = np.clip((rho * priors.sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    ll_b = _interp_baf_rows(baf_conv, p_grid, p_maj)
    has_2x = priors.doubled(psi)
    lp0 = priors.log_prior_main(psi)
    lp2p = priors.log_prior_2x(psi) if has_2x else None
    lp2m = priors.log_prior_2x_post(psi) if has_2x else None
    sig_out = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig)
    log_so = np.log(sig_out)
    inv_odf_s2 = 1.0 / (_OUTLIER_T_DF * sig_out * sig_out)
    half_odf1 = 0.5 * (_OUTLIER_T_DF + 1.0)
    n_s = lrr.size

    def _eval_grid(dgrid: np.ndarray) -> np.ndarray:
        t0 = np.zeros(dgrid.size, dtype=np.float64)
        t2p = np.zeros(dgrid.size, dtype=np.float64)
        t2m = np.zeros(dgrid.size, dtype=np.float64)
        for s0 in range(0, n_s, 128):
            s1 = min(n_s, s0 + 128)
            ld = lrr[None, s0:s1] - dgrid[:, None]
            r = ld[:, :, None] - mu[None, None, :]
            ll_l = _box_t4_logpdf(r, sig[None, s0:s1, None], alpha)
            emit = ll_l + ll_b[None, s0:s1, :]
            ll_out = _OUTLIER_T_C - log_so[None, s0:s1] - half_odf1 * np.log1p(ld * ld * inv_odf_s2[None, s0:s1]) + ll_baf_out[None, s0:s1]
            lo_c = _LOG_OUTLIER + ll_out
            in0 = _logsumexp(emit + lp0[None, None, :], axis=2)
            t0 += np.sum(np.logaddexp(_LOG_INLIER + in0, lo_c), axis=1)
            if has_2x and lp2p is not None and lp2m is not None:
                in2p = _logsumexp(emit + lp2p[None, None, :], axis=2)
                in2m = _logsumexp(emit + lp2m[None, None, :], axis=2)
                t2p += np.sum(np.logaddexp(_LOG_INLIER + in2p, lo_c), axis=1)
                t2m += np.sum(np.logaddexp(_LOG_INLIER + in2m, lo_c), axis=1)
        lw0, lw2p, lw2m = _class_log_weights(psi, has_2x)
        if has_2x:
            return np.logaddexp(lw0 + t0, np.logaddexp(lw2p + t2p, lw2m + t2m)) - 0.5 * (dgrid / sd) ** 2
        return (lw0 + t0) - 0.5 * (dgrid / sd) ** 2

    span = max(0.16, 2.5 * sd) if wide else 0.04
    n_pts = 17 if wide else 9
    g1 = np.linspace(max(-_DELTA_LRR_BOUND, d_cur - span), min(_DELTA_LRR_BOUND, d_cur + span), n_pts, dtype=np.float64)
    v1 = _eval_grid(g1)
    bi = int(np.argmax(v1))
    step = float(g1[1] - g1[0]) if g1.size > 1 else 0.01
    g2 = np.linspace(max(-_DELTA_LRR_BOUND, float(g1[bi]) - step), min(_DELTA_LRR_BOUND, float(g1[bi]) + step), 9, dtype=np.float64)
    v2 = _eval_grid(g2)
    return float(g2[int(np.argmax(v2))])


def _each(f: Callable[..., Any], over: Iterable[Any], threads: int) -> list[Any]:
    """[f(x) for x in over], several at a time. Each is computed on its own, so the number of threads changes nothing."""
    if threads <= 1:
        return [f(x) for x in over]
    with ThreadPoolExecutor(threads) as pool:
        return list(pool.map(f, over))


def _coarse_marginal_grid(
    lrr: np.ndarray, se: np.ndarray, baf_convs: dict[tuple[int, float], np.ndarray], p_grid: np.ndarray,
    priors: _StatePriorTable, rho_grid: np.ndarray, psi_grid: np.ndarray, ll_baf_out: np.ndarray,
    sigma_p_grid: tuple[tuple[int, float], ...],
    weights: np.ndarray | None = None,
    quiet: tuple[_StatePriorTable, ...] = (),
    log_w_t4: float = _LRR_BOX_LOG_W[0],
    threads: int = 1,
) -> tuple[np.ndarray, np.ndarray]:
    """Batched-BLAS marginalized 2D (rho, psi) grid over {0x, 2x_pure, 2x_post}, all sigma_p, sigma_seg, and delta_lrr.

    Layer 0 holds the three broadly altered classes; layer j the j-th mostly unaltered prior in quiet, at the mean ploidies
    its altered fraction allows."""
    n_r, n_p, n_s = rho_grid.size, psi_grid.size, lrr.size
    best_sc = np.full((1 + len(quiet), n_r, n_p), -1.0e300, dtype=np.float64)
    best_dc = np.zeros((1 + len(quiet), n_r, n_p), dtype=np.float64)
    if n_s == 0:
        return best_sc, best_dc
    sd = float(_SIGMA_DELTA_LRR)
    if sd > 0.0:
        d0 = _delta_lrr_center(lrr, weights)
        med = float(np.median(lrr))
        d_raw = np.concatenate([
            np.array([d0, med], dtype=np.float64),
            d0 + np.array([-0.10, -0.03, 0.03, 0.10], dtype=np.float64),
        ])
        d_coarse = np.unique(np.round(np.clip(d_raw, -_DELTA_LRR_BOUND, _DELTA_LRR_BOUND), 4))
        d_kept = [float(d_coarse[0])]
        for dv in d_coarse[1:]:
            if float(dv) - d_kept[-1] >= 0.012:
                d_kept.append(float(dv))
        d_coarse = np.asarray(d_kept, dtype=np.float64)
        prior_d = -0.5 * (d_coarse / sd) ** 2
    else:
        d_coarse = np.array([0.0], dtype=np.float64)
        prior_d = np.array([0.0], dtype=np.float64)
    n_d = d_coarse.size
    p0, p1 = float(p_grid[0]), float(p_grid[-1])
    ng = p_grid.size
    ds = np.maximum(rho_grid[:, None] * priors.ct[None, :] + 2.0 * (1.0 - rho_grid[:, None]), 1.0e-3)
    p_maj = np.clip((rho_grid[:, None] * priors.sa[None, :] + (1.0 - rho_grid[:, None])) / ds, p0, p1)
    hi = np.clip(np.searchsorted(p_grid, p_maj, side="right"), 1, ng - 1)
    lo = hi - 1
    frac = (p_maj - p_grid[lo]) / np.maximum(p_grid[hi] - p_grid[lo], 1.0e-15)
    log2_dgs = np.log2(np.maximum(rho_grid[:, None] * psi_grid[None, :] + 2.0 * (1.0 - rho_grid[:, None]), 1.0e-3))

    lps0 = np.stack([priors.log_prior_0x(float(p)) for p in psi_grid], axis=0)
    lps2p = np.stack([priors.log_prior_2x(float(p)) for p in psi_grid], axis=0)
    lps2m = np.stack([priors.log_prior_2x_post(float(p)) for p in psi_grid], axis=0)
    quiet_at = [
        [
            j + 1 for j, q in enumerate(quiet) if q.ploidy_allowed(float(p))
        ]
        for p in psi_grid
    ]

    bcs_arr = np.stack([baf_convs[sp] for sp in sigma_p_grid], axis=0)  # (n_sp, S, ng)
    n_sp = bcs_arr.shape[0]
    sig_g = np.concatenate([[0.0], np.geomspace(0.003, 0.35, 10)])  # 11 sigma_seg points
    n_m = sig_g.size
    sig_m = np.sqrt(se[:, None] ** 2 + sig_g[None, :] ** 2 + _SIGMA_LRR_FLOOR ** 2)  # (S, M)
    log_sig_m = np.log(sig_m)
    inv_df_s2 = 1.0 / (_LRR_T_DF * sig_m * sig_m)
    sig_o = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig_m)
    log_so = np.log(sig_o)
    inv_odf_s2 = 1.0 / (_OUTLIER_T_DF * sig_o * sig_o)
    half_odf1 = 0.5 * (_OUTLIER_T_DF + 1.0)
    llo_by_d = [
        _LOG_OUTLIER + _OUTLIER_T_C - log_so - half_odf1 * np.log1p(((lrr - float(dl))[:, None] ** 2) * inv_odf_s2) + ll_baf_out[:, None]
        for dl in d_coarse
    ]  # each (S, M)

    # Exact algebraic Student-t4 kernel: exp(-2.5*log1p(x)) == 1 / ((1+x)^2 * sqrt(1+x)) (zero log1p/exp in inner loop).
    # States with equal total copy number share one LRR density, and every mostly unaltered prior mixes the same sums
    # (starting state, 0x or post-WGD law), so each segment costs one log1p per prior against its outlier component.
    base_ll_m = _LOG_INLIER + _STUDENT_T_C - log_sig_m  # (S, M)
    by_ct = np.zeros((priors.ct.size, priors.uniq_ct.size), dtype=np.float64)
    by_ct[np.arange(priors.ct.size), priors.ct_inv] = 1.0
    log2_ds_u = np.log2(np.maximum(rho_grid[:, None] * priors.uniq_ct[None, :] + 2.0 * (1.0 - rho_grid[:, None]), 1.0e-3))
    chunk, rows = 1024, 128  # segments at a time; rows of one matrix product, few enough that BLAS makes it on the calling thread
    psis = [float(p) for p in psi_grid]
    n_law = [3 if p > 2.0 + 1.0e-6 else 1 for p in psis]  # classes: undoubled, and above two copies both doubled ones
    e_lps = [[np.exp(np.maximum(lp[ip], -700.0)) for lp in (lps0, lps2p, lps2m)[:n_law[ip]]] for ip in range(n_p)]
    starts_at = [
        [(wgd, js) for wgd in (False, True) if (js := [j for j in quiet_at[ip] if quiet[j - 1].wgd == wgd])]
        for ip in range(n_p)
    ]

    def at_purity(ir: int) -> None:
        lo_k, hi_k, fr_k = lo[ir], hi[ir], frac[ir]
        mu_at = [log2_ds_u[ir] - float(log2_dgs[ir, ip]) for ip in range(n_p)]
        t_all = [np.zeros((n_d, n_m, n_law[ip] * n_sp), dtype=np.float64) for ip in range(n_p)]
        t_quiet = [{j: np.zeros((n_d, n_m, n_sp), dtype=np.float64) for j in quiet_at[ip]} for ip in range(n_p)]
        for s0 in range(0, n_s, chunk):
            s1 = min(n_s, s0 + chunk)
            baf_k = bcs_arr[:, s0:s1, lo_k] * (1.0 - fr_k) + bcs_arr[:, s0:s1, hi_k] * fr_k  # (n_sp, chunk, K)
            mb = np.max(baf_k, axis=2)  # (n_sp, chunk)
            eb_k = np.exp(np.maximum(baf_k - mb[:, :, None], -700.0))
            inlier = [
                np.exp(np.minimum((base_ll_m[s0:s1] - llo[s0:s1])[:, :, None] + mb.T[:, None, :], 700.0)) for llo in llo_by_d
            ]
            for ip in range(n_p):
                # (chunk, U, classes * n_sp): prior-weighted BAF likelihood of each total copy number
                eb_u = np.concatenate([
                    np.concatenate([np.transpose((eb_k[:, a:a + rows] * e_lp) @ by_ct, (1, 2, 0)) for e_lp in e_lps[ip]], axis=2)
                    for a in range(0, s1 - s0, rows)
                ])
                for id_, ratio in enumerate(inlier):
                    d2 = ((lrr[s0:s1] - float(d_coarse[id_]))[:, None] - mu_at[ip][None, :]) ** 2
                    u = 1.0 + d2[:, None, :] * inv_df_s2[s0:s1, :, None]
                    el = 1.0 / (u * u * np.sqrt(u))  # (chunk, M, U)
                    s_prod = np.matmul(el, eb_u).reshape(s1 - s0, n_m, n_law[ip], n_sp)
                    t_all[ip][id_] += np.sum(np.log1p(ratio[:, :, None, :] * s_prod), axis=0).reshape(n_m, -1)
                    for wgd, js in starts_at[ip]:
                        k_start = quiet[js[0] - 1].k_start
                        keep = ratio * el[:, :, priors.ct_inv[k_start], None] * eb_k[:, :, k_start].T[:, None, :]
                        draw = ratio * s_prod[:, :, 2 if wgd else 0]
                        for j in js:
                            t_quiet[ip][j][id_] += np.sum(np.log1p(keep + quiet[j - 1].altered * (draw - keep)), axis=0)
        for ip in range(n_p):
            lw = _class_log_weights(psis[ip], n_law[ip] > 1)[:n_law[ip]]
            for id_ in range(n_d):
                out_sum = np.sum(llo_by_d[id_], axis=0)[:, None]  # (M, 1)
                t_cls = (t_all[ip][id_] + out_sum).reshape(n_m, n_law[ip], n_sp)
                offset = float(prior_d[id_]) + log_w_t4
                tot = _logsumexp(t_cls + np.array(lw)[None, :, None], axis=1)
                peaks = [float(np.max(tot)), *(float(np.max(t_quiet[ip][j][id_] + out_sum)) for j in quiet_at[ip])]
                for lay, v in zip([0, *quiet_at[ip]], peaks):
                    if v + offset > best_sc[lay, ir, ip]:
                        best_sc[lay, ir, ip] = v + offset
                        best_dc[lay, ir, ip] = float(d_coarse[id_])

    _each(at_purity, range(n_r), threads)
    return best_sc, best_dc


def _extract_candidate_modes(scores: np.ndarray, rho_grid: np.ndarray, psi_grid: np.ndarray) -> list[tuple[float, float]]:
    """Extract strict 2D local maxima first, then top separated points, plus WGD and gauge twins."""
    n_r, n_p = scores.shape
    peaks: list[tuple[float, int, int]] = []
    for ir in range(n_r):
        r_lo, r_hi = max(0, ir - 1), min(n_r, ir + 2)
        for ip in range(n_p):
            p_lo, p_hi = max(0, ip - 1), min(n_p, ip + 2)
            v = float(scores[ir, ip])
            if v >= float(np.max(scores[r_lo:r_hi, p_lo:p_hi])):
                peaks.append((v, ir, ip))
    peaks.sort(key=lambda x: (-x[0], x[1], x[2]))
    modes: list[tuple[float, float]] = []
    for _, ir, ip in peaks:
        r, p = float(rho_grid[ir]), float(psi_grid[ip])
        if all(abs(r - mr) > 0.04 or abs(p - mp) > 0.28 for mr, mp in modes):
            modes.append((r, p))
        if len(modes) >= 14:
            break
    if len(modes) < 14:
        flat_ord = np.argsort(-scores.ravel(), kind="mergesort")
        for fi in flat_ord[:500]:
            ir, ip = divmod(int(fi), n_p)
            r, p = float(rho_grid[ir]), float(psi_grid[ip])
            if all(abs(r - mr) > 0.04 or abs(p - mp) > 0.28 for mr, mp in modes):
                modes.append((r, p))
            if len(modes) >= 14:
                break
    # Explicitly add exact doubled, halved, and additive-normal gauge twins of the top 6 modes
    extra: list[tuple[float, float]] = []
    for r, p in modes[:6]:
        if p * 2.0 <= float(psi_grid[-1]):
            r2 = r / (2.0 - r)
            if 0.015 <= r2 <= 0.99:
                extra.append((r2, p * 2.0))
        if p * 0.5 >= 1.25:
            rh = 2.0 * r / (1.0 + r)
            if 0.015 <= rh <= 0.99:
                extra.append((rh, p * 0.5))
        if p - 2.0 >= 1.25:
            rg = r / (1.0 + r)
            if 0.015 <= rg <= 0.99:
                extra.append((rg, p - 2.0))
        if p + 2.0 <= float(psi_grid[-1]) and r < 0.5:
            rg2 = r / (1.0 - r)
            if 0.015 <= rg2 <= 0.99:
                extra.append((rg2, p + 2.0))
    modes.extend(extra)
    return modes


def _clonal_mult_set(na: int, nb: int) -> list[int]:
    if na <= 1:
        return [1]
    ms = {1, int(na)}
    if nb >= 2:
        ms.add(int(nb))
    return sorted(ms)


def _fit_snv_clones_bic(
    snv_seg: np.ndarray, snv_dp: np.ndarray, snv_alt: np.ndarray,
    n_maj: np.ndarray, n_min: np.ndarray, rho: float, conc: float = 0.0,
    max_iter: int = 2000,
) -> dict[str, Any]:
    """Exact left-truncated mixture EM with Dirichlet(1)-marginalized multiplicities and VDM splitting."""
    V = snv_dp.size
    k_min_trunc = int(np.min(snv_alt)) if (V > 0 and int(np.min(snv_alt)) >= 2) else 0
    if V == 0 or rho <= 0.01:
        return {
            "n_clones": 1, "clone_ccfs": [1.0 if rho > 0.01 else 0.0], "clone_weights": [1.0],
            "snv_ccf": np.zeros(V, dtype=np.float64), "snv_mult": np.ones(V, dtype=np.int32),
            "bic": 0.0, "ll": 0.0, "n_mult_params": 0, "converged": True, "n_iter": 0,
        }
    na_v = n_maj[snv_seg]
    nb_v = n_min[snv_seg]
    # With one clonal state and one pair of counts the likelihood rows
    # are identical. Evaluate each once; expand before every reduction
    # over variants (not a weighted sum, which rounds differently).
    keys = np.column_stack((na_v, nb_v, snv_dp, snv_alt))
    _, unique, original = np.unique(keys, axis=0, return_index=True, return_inverse=True)
    original = original.reshape(-1)
    n_observed = V
    if unique.size == V:
        original = slice(None)
    else:
        na_v, nb_v = na_v[unique], nb_v[unique]
        snv_dp, snv_alt = snv_dp[unique], snv_alt[unique]
        V = unique.size
    ct_v = (na_v + nb_v).astype(np.float64)
    denom_v = np.maximum(rho * ct_v + 2.0 * (1.0 - rho), 1.0e-3)
    unit_f = rho / denom_v
    dp_f = snv_dp.astype(np.float64)
    alt_f = snv_alt.astype(np.float64)
    is_bb = 0.0 < conc < 1.0e5
    def _unique_rows(*columns: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        _, index, inverse = np.unique(np.column_stack(columns), axis=0, return_index=True, return_inverse=True)
        return index, inverse.reshape(-1)

    # A single multiplicity depends on total copies and depth. Its mixture
    # over multiplicities depends on the copy state and depth but not the
    # observed alternate count. Keep both detection tables compressed.
    depth_row, by_depth = _unique_rows(ct_v, dp_f)
    n = dp_f[depth_row]
    state_depth, as_variant = _unique_rows(na_v, nb_v, dp_f)
    distinct = state_depth.size
    log_n1 = gammaln(dp_f + 1.0)
    count_norm, other_norm = gammaln(alt_f + 1.0), gammaln(dp_f - alt_f + 1.0)
    lcomb_k = log_n1 - count_norm - other_norm
    # At fixed allele fraction, beta-binomial normalisation depends on
    # total copies and depth only; read-count terms stay in variant order.
    if is_bb:
        ref_f = dp_f - alt_f
        alt_idx, alt_inv = _unique_rows(ct_v, alt_f)
        ref_idx, ref_inv = _unique_rows(ct_v, ref_f)
        alt_count, ref_count = alt_f[alt_idx], ref_f[ref_idx]
        alt_depth, ref_depth = by_depth[alt_idx], by_depth[ref_idx]
        base_norm = log_n1[depth_row] - gammaln(n + conc)
        full_norm = gammaln(conc)

    def _fast_binom_trunc(p_arr: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        p = np.clip(p_arr[depth_row], 1.0e-12, 1.0 - 1.0e-12)
        if is_bb:
            a, b = p * conc, (1.0 - p) * conc
            norm = base_norm - gammaln(a) - gammaln(b) + full_norm
            left = gammaln(alt_count + a[alt_depth])[alt_inv]
            right = gammaln(ref_count + b[ref_depth])[ref_inv]
            llu = norm[by_depth] - count_norm - other_norm + left + right
        else:
            llu = lcomb_k + alt_f * np.log(p)[by_depth] + (dp_f - alt_f) * np.log1p(-p)[by_depth]
        if k_min_trunc < 2:
            z = np.zeros_like(llu)
            return llu, z, z, z
        lpd, plt, ek = _count_support(n, p, k_min_trunc, conc if is_bb else 0.)
        return llu, lpd[by_depth], plt[by_depth], ek[by_depth]

    states_present = sorted(set(zip(na_v.tolist(), nb_v.tolist())))
    n_st = len(states_present)
    st_to_id = {st: i for i, st in enumerate(states_present)}
    st_id_v = np.array([st_to_id[(int(a), int(b))] for a, b in zip(na_v.tolist(), nb_v.tolist())], dtype=np.int32)
    states_full = st_id_v[original]
    st_mults = [_clonal_mult_set(a, b) for a, b in states_present]
    uniq_mults = sorted({int(m) for ms in st_mults for m in ms})
    m_to_col = {m: idx for idx, m in enumerate(uniq_mults)}
    max_m = len(uniq_mults)
    uniq_mults_arr = np.asarray(uniq_mults, dtype=np.int32)
    valid_m_st = np.zeros((n_st, max_m), dtype=bool)
    for sid, ms in enumerate(st_mults):
        for m in ms:
            valid_m_st[sid, m_to_col[int(m)]] = True
    any_amp = any(len(ms) > 1 for ms in st_mults)
    amp_v = np.array([len(st_mults[int(sid)]) > 1 for sid in states_full], dtype=bool)
    n_amp_states = sum(1 for ms in st_mults if len(ms) > 1)

    llu_cm = np.full((V, max_m), -1.0e12, dtype=np.float64)
    lpd_cm = np.zeros((distinct, max_m), dtype=np.float64)
    plt_cm = np.zeros((distinct, max_m), dtype=np.float64)
    for col_i, m in enumerate(uniq_mults):
        llu_m, lpd_m, plt_m, _ = _fast_binom_trunc(np.clip(unit_f * float(m), 1.0e-6, 0.999))
        llu_cm[:, col_i] = llu_m
        lpd_cm[:, col_i] = lpd_m[state_depth]
        plt_cm[:, col_i] = plt_m[state_depth]

    # A width of eight starts NumPy's pairwise sum down a contiguous
    # row. Keep such rows contiguous to preserve the reduction tree;
    # otherwise use unit-stride columns, as for the (at most five) clones.
    mult_order = "F" if max_m < 8 else "C"
    llu_cm = np.asanyarray(llu_cm, order=mult_order)
    lpd_cm = np.asanyarray(lpd_cm, order=mult_order)
    plt_cm = np.asanyarray(plt_cm, order=mult_order)

    phi_grid = np.linspace(0.06, 0.92, 44, dtype=np.float64)
    llu_sg = np.empty((V, phi_grid.size), dtype=np.float64)
    lpd_sg = np.empty((V, phi_grid.size), dtype=np.float64)
    for gi, gc in enumerate(phi_grid):
        llu_g, lpd_g, _, _ = _fast_binom_trunc(np.clip(unit_f * float(gc), 1.0e-6, 0.999))
        llu_sg[:, gi] = llu_g
        lpd_sg[:, gi] = lpd_g

    def _make_shared_gamma(tau_val: float) -> np.ndarray:
        g = np.zeros((n_st, max_m), dtype=np.float64)
        for sid, ((na_s, nb_s), ms) in enumerate(zip(states_present, st_mults)):
            if len(ms) == 1:
                g[sid, 0] = 1.0
                continue
            ct_s = float(na_s + nb_s)
            w1 = (1.0 - tau_val) * ct_s + (tau_val if na_s < 2 else 0.0) + (tau_val if nb_s == 1 else 0.0)
            g[sid, 0] = w1
            if na_s >= 2 and int(na_s) in m_to_col:
                g[sid, m_to_col[int(na_s)]] += tau_val
            if nb_s >= 2 and int(nb_s) in m_to_col:
                g[sid, m_to_col[int(nb_s)]] += tau_val
            s_tot = float(np.sum(g[sid]))
            if s_tot > 0.0:
                g[sid] /= s_tot
            else:
                g[sid, 0] = 1.0
        return g

    # The golden search revisits the same brackets in every EM pass. Its
    # likelihood weights depend on the current responsibilities; the log
    # prior for a given tau depends only on this fit's copy-number states.
    prior_cache: dict[float, np.ndarray] = {}

    def _log_shared(tau: float) -> np.ndarray:
        prior = prior_cache.get(tau)
        if prior is None:
            prior = np.log(np.maximum(_make_shared_gamma(tau), 1.0e-12))
            prior_cache[tau] = prior
        return prior

    def _opt_alpha_gs(st_rc: np.ndarray) -> float:
        a_lo, b_hi = 0.01, 0.99
        phi = 0.6180339887498949
        def _q(tv: float) -> float:
            return float(np.sum(st_rc * _log_shared(tv)))
        c_pt = b_hi - phi * (b_hi - a_lo)
        d_pt = a_lo + phi * (b_hi - a_lo)
        fc, fd = _q(c_pt), _q(d_pt)
        for _ in range(18):
            if fc > fd:
                b_hi = d_pt; d_pt = c_pt; fd = fc; c_pt = b_hi - phi * (b_hi - a_lo); fc = _q(c_pt)
            else:
                a_lo = c_pt; c_pt = d_pt; fc = fd; d_pt = a_lo + phi * (b_hi - a_lo); fd = _q(d_pt)
        return 0.5 * (a_lo + b_hi)

    # Apply the inverse map during accumulation. Always sum in variant
    # order: multiplying an identical row by its frequency rounds differently.
    state_index = states_full.astype(np.intp, copy=False)
    row_index = np.arange(n_observed, dtype=np.intp) if isinstance(original, slice) else original
    total_bin = np.zeros(n_observed, dtype=np.intp)
    native_counts = getattr(_core, "_ordered_clone_counts", None)

    def _counts(weights: np.ndarray, state: np.ndarray, groups: int) -> np.ndarray:
        if native_counts is not None and row_index.size >= groups >= 1:
            return native_counts(weights, row_index, state, groups)
        sums = np.empty((groups, weights.shape[1]), dtype=np.float64)
        for c in range(weights.shape[1]):
            sums[:, c] = np.bincount(state, weights=weights[:, c][original], minlength=groups)
        return sums

    def _fit_k_mode(sub_inits: list[float], shared_mult: bool) -> dict[str, Any]:
        K = 1 + len(sub_inits)
        pi_k = np.full(K, 1.0 / K, dtype=np.float64)
        ccfs = np.array([1.0] + list(sub_inits), dtype=np.float64)
        alpha = 0.5
        gamma = np.where(valid_m_st, 1.0, 0.0)
        gamma /= np.maximum(gamma.sum(axis=1, keepdims=True), 1.0)
        zeros_v = np.zeros(V, dtype=np.float64)

        def _pack(pk: np.ndarray, cc: np.ndarray, al: float, gm: np.ndarray) -> np.ndarray:
            parts = [pk, cc[1:]]
            if any_amp:
                parts.append(np.array([al], dtype=np.float64) if shared_mult else gm[valid_m_st])
            return np.concatenate(parts)

        def _unpack(th: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
            pk = np.clip(th[:K], 1.0e-6, None)
            pk /= pk.sum()
            cc = np.empty(K, dtype=np.float64)
            cc[0] = 1.0
            if K > 1:
                cc[1:] = np.clip(th[K : 2 * K - 1], 0.04, 0.95)
            al = alpha
            gm = gamma
            if any_amp:
                off = 2 * K - 1
                if shared_mult:
                    al = float(np.clip(th[off], 0.01, 0.99))
                    gm = _make_shared_gamma(al)
                else:
                    gm = np.zeros((n_st, max_m), dtype=np.float64)
                    gm[valid_m_st] = np.clip(th[off:], 1.0e-6, None)
                    gm /= np.maximum(gm.sum(axis=1, keepdims=True), 1.0e-12)
            return pk, cc, al, gm

        # The clonal component depends on the copy-state distribution,
        # not on the subclonal prevalence or mixture proportions. Reuse
        # just its previous value when every weight is bit-identical.
        last_key = None
        memo = None

        def _em_step(pk: np.ndarray, cc: np.ndarray, al: float, gm: np.ndarray):
            nonlocal last_key, memo
            key = gm.tobytes()
            if key != last_key:
                gm_log = np.where(gm > 1.0e-12, np.log(np.maximum(gm, 1.0e-12)), -1.0e12)
                lc = llu_cm + np.asanyarray(gm_log[st_id_v], order=mult_order)
                lpd = lpd_cm + np.asanyarray(gm_log[st_id_v[state_depth]], order=mult_order)
                num = _logsumexp(lc, axis=1)
                cond = np.exp(np.clip(lc - num[:, None], -700.0, 0.0)) if any_amp else None
                memo = lc, num, _logsumexp(lpd, axis=1), cond
                last_key = key
            lc_mat, ll_c, lpd_c, conditional = memo
            ll_k = np.empty((V, K), dtype=np.float64, order="F")
            lpd_k = np.empty((distinct, K), dtype=np.float64, order="F")
            plt_k = np.zeros((distinct, K), dtype=np.float64)
            ek_k = np.zeros((distinct, K), dtype=np.float64)
            lp0 = math.log(max(pk[0], 1.0e-9))
            ll_k[:, 0] = ll_c + lp0
            lpd_k[:, 0] = lpd_c + lp0
            for k in range(1, K):
                llu_s, lpd_s, plt_s, ek_s = _fast_binom_trunc(np.clip(unit_f * cc[k], 1.0e-6, 0.999))
                lpk = math.log(max(pk[k], 1.0e-9))
                ll_k[:, k] = llu_s + lpk
                lpd_k[:, k] = lpd_s[state_depth] + lpk
                plt_k[:, k] = plt_s[state_depth]
                ek_k[:, k] = ek_s[state_depth]
            log_num = _logsumexp(ll_k, axis=1)
            detected = _logsumexp(lpd_k, axis=1) if k_min_trunc >= 2 else zeros_v[state_depth]
            log_den = detected[as_variant]
            ll_tot = float(np.sum((log_num - log_den)[original]))
            resp = np.exp(np.clip(ll_k - log_num[:, None], -700.0, 0.0))
            if k_min_trunc >= 2:
                inv_pdet = np.exp(np.clip(-detected, 0.0, 12.0))
                r_miss_cm = pk[0] * np.asanyarray(gm[st_id_v[state_depth]], order=mult_order) * plt_cm * inv_pdet[:, None]
                r_tot = resp.copy(order="F")
                r_tot[:, 0] += r_miss_cm.sum(axis=1)[as_variant]
                for k in range(1, K):
                    r_tot[:, k] += (pk[k] * plt_k[:, k] * inv_pdet)[as_variant]
            else:
                inv_pdet = zeros_v
                r_miss_cm = None
                r_tot = resp
            # For more than one component the original K-column row
            # table is reduced down strided columns, left to right.
            if K > 1:
                pk_n = _counts(r_tot, total_bin, 1)[0]
                np.maximum(pk_n, 1.0e-6, out=pk_n)
            else:
                pk_n = np.clip(r_tot[original].sum(axis=0), 1.0e-6, None)
            pk_n /= pk_n.sum()
            al_n, gm_n = al, gm
            if any_amp:
                rc_m = resp[:, 0:1] * conditional
                if r_miss_cm is not None:
                    rc_m = rc_m + r_miss_cm[as_variant]
                st_rc = _counts(rc_m, state_index, n_st)
                if shared_mult:
                    al_n = _opt_alpha_gs(st_rc)
                    gm_n = _make_shared_gamma(al_n)
                else:
                    st_rc_p = np.where(valid_m_st, st_rc + 0.5, 0.0)
                    gm_n = st_rc_p / np.maximum(st_rc_p.sum(axis=1, keepdims=True), 1.0e-12)
            ll_eval = ll_tot
            cc_n = cc.copy()
            for k in range(1, K):
                reads = resp[:, k] * alt_f + ((pk[k] * ek_k[:, k] * inv_pdet)[as_variant] if k_min_trunc >= 2 else 0.0)
                num = float(np.sum(reads[original]))
                den = float(np.sum((r_tot[:, k] * dp_f * unit_f)[original]))
                if den <= 1.0e-6:
                    continue
                c_bin = float(np.clip(num / den, 0.04, 0.95))
                if (not is_bb) or conc >= 1.0e4:
                    cc_n[k] = c_bin
                else:
                    # Exact monotone 1D Beta-Binomial coordinate ascent (guarded 1-step Newton)
                    lpk_v = math.log(max(pk[k], 1.0e-9))
                    def _slice_ll(cv: float) -> tuple[float, np.ndarray, np.ndarray]:
                        llu_v, lpd_v, _, _ = _fast_binom_trunc(np.clip(unit_f * cv, 1.0e-6, 0.999))
                        ll_tmp = ll_k.copy()
                        ll_tmp[:, k] = llu_v + lpk_v
                        if k_min_trunc >= 2:
                            lpd_tmp = lpd_k.copy()
                            lpd_tmp[:, k] = lpd_v[state_depth] + lpk_v
                            val = float(np.sum((_logsumexp(ll_tmp, axis=1) - _logsumexp(lpd_tmp, axis=1)[as_variant])[original]))
                        else:
                            val = float(np.sum(_logsumexp(ll_tmp, axis=1)[original]))
                        return val, llu_v, lpd_v
                    c0 = float(cc[k])
                    f0 = ll_tot
                    fb, lub, lpb = _slice_ll(c_bin)
                    if fb > f0 + 1.0e-3:
                        cc_n[k] = c_bin
                        ll_k[:, k] = lub + lpk_v
                        lpd_k[:, k] = lpb[state_depth] + lpk_v
                        ll_tot = fb
                    else:
                        h = 1.0e-3
                        cp = min(0.95, c0 + h)
                        cm = max(0.04, c0 - h)
                        fp, lup, lpp = _slice_ll(cp)
                        fm, lum, lpm = _slice_ll(cm)
                        best_c, best_f, best_lu, best_lp = c0, f0, None, None
                        for vc, vf, vlu, vlp in ((c_bin, fb, lub, lpb), (cp, fp, lup, lpp), (cm, fm, lum, lpm)):
                            if vf > best_f:
                                best_c, best_f, best_lu, best_lp = vc, vf, vlu, vlp
                        if cp > c0 and cm < c0:
                            g = (fp - fm) / (cp - cm)
                            H = (fp - 2.0 * f0 + fm) / (h * h)
                            if H < -1.0e-6:
                                c_nr = float(np.clip(c0 - g / H, 0.04, 0.95))
                                fnr, lunr, lpnr = _slice_ll(c_nr)
                                if fnr > best_f:
                                    best_c, best_f, best_lu, best_lp = c_nr, fnr, lunr, lpnr
                        cc_n[k] = best_c
                        if best_lu is not None:
                            ll_k[:, k] = best_lu + lpk_v
                            lpd_k[:, k] = best_lp[state_depth] + lpk_v
                            ll_tot = best_f
            snap = (cc.tolist(), pk.copy(), resp, lc_mat, ll_c, log_num, log_den)
            return ll_eval, pk_n, cc_n, al_n, gm_n, snap

        best_ll = -1.0e300
        best_snap: tuple[list[float], np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None
        conv = False
        em_it = 0
        th0 = _pack(pi_k, ccfs, alpha, gamma)
        while em_it < max_iter:
            ll0, pk1, cc1, al1, gm1, sn0 = _em_step(*_unpack(th0))
            em_it += 1
            if ll0 >= best_ll:
                best_ll = ll0
                best_snap = sn0
            if em_it >= max_iter:
                break
            th1 = _pack(pk1, cc1, al1, gm1)
            ll1, pk2, cc2, al2, gm2, sn1 = _em_step(pk1, cc1, al1, gm1)
            em_it += 1
            if ll1 >= best_ll:
                best_ll = ll1
                best_snap = sn1
            if abs(ll1 - ll0) < 1.0e-4:
                conv = True
                break
            th2 = _pack(pk2, cc2, al2, gm2)
            r_vec = th1 - th0
            v_vec = (th2 - th1) - r_vec
            r2 = float(np.dot(r_vec, r_vec))
            v2 = float(np.dot(v_vec, v_vec))
            if v2 > 1.0e-16 and r2 > 1.0e-16 and em_it < max_iter:
                step = -math.sqrt(r2 / v2)
                if step > -1.0:
                    step = -1.0
                th_s = th0 - 2.0 * step * r_vec + (step * step) * v_vec
                lls, pks1, ccs1, als1, gms1, sns = _em_step(*_unpack(th_s))
                em_it += 1
                if lls >= ll1:
                    if lls >= best_ll:
                        best_ll = lls
                        best_snap = sns
                    th0 = _pack(pks1, ccs1, als1, gms1)
                    if abs(lls - ll1) < 1.0e-4 and abs(lls - ll0) < 1.0e-4:
                        conv = True
                        break
                    continue
            th0 = th2

        assert best_snap is not None
        ccfs_b, pi_k_b, resp, lc_mat, ll_c, log_num, log_den = best_snap
        occam_mult = 0.0
        n_mp = 0
        if any_amp:
            rc_obs = resp[:, 0:1] * np.exp(np.clip(lc_mat - ll_c[:, None], -700.0, 0.0))
            rc_obs = np.ascontiguousarray(rc_obs[original])
            if shared_mult:
                r_m1 = float(np.sum(rc_obs[amp_v, 0]))
                r_hi = float(np.sum(rc_obs[amp_v, 1:])) if max_m > 1 else 0.0
                n_s = r_m1 + r_hi
                if n_s >= 1.0:
                    n_mp = 1
                    g1 = max(r_m1 / n_s, 1.0e-12)
                    g2 = max(r_hi / n_s, 1.0e-12)
                    log_dm = float(gammaln(2.0) - gammaln(n_s + 2.0) + gammaln(r_m1 + 1.0) + gammaln(r_hi + 1.0))
                    log_mle = r_m1 * math.log(g1) + r_hi * math.log(g2)
                    occam_mult = max(0.0, log_mle - log_dm)
            else:
                st_obs = np.zeros((n_st, max_m), dtype=np.float64)
                np.add.at(st_obs, states_full, rc_obs)
                for sid, ms in enumerate(st_mults):
                    if len(ms) <= 1:
                        continue
                    n_s = float(st_obs[sid].sum())
                    if n_s < 1.0:
                        continue
                    n_mp += len(ms) - 1
                    rs = np.array([st_obs[sid, m_to_col[int(m)]] for m in ms], dtype=np.float64)
                    gs = np.maximum(rs / n_s, 1.0e-12)
                    log_dm = float(gammaln(float(len(ms))) - gammaln(n_s + float(len(ms))) + np.sum(gammaln(rs + 1.0)))
                    log_mle = float(np.sum(rs * np.log(gs)))
                    occam_mult += max(0.0, log_mle - log_dm)
        bic = -2.0 * best_ll + 2 * (K - 1) * math.log(max(n_observed, 2)) + 2.0 * occam_mult
        best_k = np.argmax(resp, axis=1)
        snv_ccf = np.array([ccfs_b[int(k)] for k in best_k], dtype=np.float64)
        snv_mult = np.where(best_k == 0, uniq_mults_arr[np.argmax(lc_mat, axis=1)], 1).astype(np.int32)
        return {
            "n_clones": K, "clone_ccfs": [float(c) for c in ccfs_b],
            "clone_weights": [float(w) for w in pi_k_b],
            "snv_ccf": snv_ccf, "snv_mult": snv_mult,
            "bic": float(bic), "ll": float(best_ll), "n_mult_params": int(n_mp),
            "converged": conv, "n_iter": int(em_it),
            "_log_num": log_num, "_log_den": log_den,
        }

    def fit_k(sub_inits: list[float]) -> dict[str, Any]:
        # Exact BIC selection between 1-param shared-timing multiplicity and per-state multiplicity
        res_sh = _fit_k_mode(sub_inits, True)
        if n_amp_states <= 1 and max_m <= 2:
            return res_sh
        res_ps = _fit_k_mode(sub_inits, False)
        return res_ps if res_ps["bic"] < res_sh["bic"] else res_sh

    # Vertex-direction forward addition. The mean of f_phi / f - 1 over the variants, times their number, bounds what any further
    # clone can add to the log-likelihood (which is concave in the mixture), so once it is under the BIC price of one, log n, none pays
    best = fit_k([])
    cur = best
    n_all = float(max(int(n_observed), 2))
    while cur["n_clones"] <= phi_grid.size:
        term1 = np.exp(np.clip(llu_sg - cur["_log_num"][:, None], -50.0, 50.0))
        term2 = np.exp(np.clip(lpd_sg - cur["_log_den"][:, None], -50.0, 50.0)) if k_min_trunc >= 2 else 1.0
        d_phi = np.mean((term1 - term2)[original], axis=0)
        bi = int(np.argmax(d_phi))
        if n_all * float(d_phi[bi]) <= math.log(n_all):
            break
        seed_phi = float(phi_grid[bi])
        split_h = 0.35 / float(cur["n_clones"])
        cands = [cur["clone_ccfs"][1:] + [seed_phi]]
        if cur["n_clones"] >= 2:
            si = int(np.argmax(cur["clone_weights"][1:]))
            sc = cur["clone_ccfs"][1 + si]
            other = [c for j, c in enumerate(cur["clone_ccfs"][1:]) if j != si]
            cands.append(other + [max(0.06, sc - split_h), min(0.92, sc + split_h)])
        best_next = min((fit_k(init) for init in cands), key=lambda x: x["bic"])
        if best_next["bic"] < cur["bic"]:
            cur = best_next
            best = best_next
        else:
            break

    order = np.argsort(-np.asarray(best["clone_ccfs"]), kind="mergesort")
    best["clone_ccfs"] = [round(best["clone_ccfs"][int(i)], 4) for i in order]
    best["clone_weights"] = [round(best["clone_weights"][int(i)], 4) for i in order]
    best.pop("_log_num", None)
    best["snv_ccf"] = best["snv_ccf"][original]
    best["snv_mult"] = best["snv_mult"][original]
    best.pop("_log_den", None)
    return best

def _null_snv_bic(
    snv_seg: np.ndarray, snv_dp: np.ndarray, snv_alt: np.ndarray,
    n_segs: int, conc: float, ref_rho: float,
) -> float:
    """Diploid all-(1,1) SNV mixture BIC profiled over free clonal purity rho0 and subclones."""
    if snv_dp.size == 0:
        return 0.0
    ones = np.ones(n_segs, dtype=np.int32)
    vaf = snv_alt.astype(np.float64) / np.maximum(snv_dp.astype(np.float64), 1.0)
    qs = np.quantile(vaf, (0.5, 0.75, 0.85, 0.92, 0.97)) * 2.0
    # Restrict candidate rho0 to the solver's valid clonal purity interval [0.015, 0.99]
    grid = np.unique(np.round(np.clip(
        np.concatenate((np.geomspace(0.02, 0.96, 14), qs, np.array([ref_rho], dtype=np.float64))),
        0.015, 0.99,
    ), 4))
    best_bic = 1.0e300
    best_r0 = float(grid[0])
    for r0 in grid:
        fit = _fit_snv_clones_bic(snv_seg, snv_dp, snv_alt, ones, ones, float(r0), conc=conc, max_iter=100)
        if fit["bic"] < best_bic:
            best_bic = float(fit["bic"])
            best_r0 = float(r0)
    for dr in (-0.015, -0.008, -0.004, 0.004, 0.008, 0.015):
        r0 = float(min(0.99, max(0.015, best_r0 + dr)))
        fit = _fit_snv_clones_bic(snv_seg, snv_dp, snv_alt, ones, ones, r0, conc=conc, max_iter=150)
        if fit["bic"] < best_bic:
            best_bic = float(fit["bic"])
    # Include exact BIC DOF penalty (+log(V)) for profiling the extra free diploid purity rho0 under H0_snv
    return best_bic + math.log(max(int(snv_dp.size), 2))



def _pelt_joint(
    z_lrr: np.ndarray,
    z_baf: np.ndarray,
    w_baf: np.ndarray,
    pen: float,
    min_seg: int = 2,
) -> list[tuple[int, int]]:
    """Exact PELT joint two-channel piecewise-constant Gaussian SSE segmentation."""
    m = int(z_lrr.size)
    if m < 2 * min_seg:
        return [(0, m)]
    pl1 = np.empty(m + 1, dtype=np.float64)
    pl2 = np.empty(m + 1, dtype=np.float64)
    pl1[0] = 0.0
    pl2[0] = 0.0
    np.cumsum(z_lrr, out=pl1[1:])
    np.cumsum(z_lrr * z_lrr, out=pl2[1:])

    wb = np.maximum(w_baf, 0.0)
    zb = np.where(wb > 0.0, z_baf, 0.0)
    pb0 = np.empty(m + 1, dtype=np.float64)
    pb1 = np.empty(m + 1, dtype=np.float64)
    pb2 = np.empty(m + 1, dtype=np.float64)
    pb0[0] = 0.0
    pb1[0] = 0.0
    pb2[0] = 0.0
    np.cumsum(wb, out=pb0[1:])
    np.cumsum(wb * zb, out=pb1[1:])
    np.cumsum(wb * zb * zb, out=pb2[1:])

    f_cost = np.full(m + 1, np.inf, dtype=np.float64)
    f_cost[0] = -pen
    prev = np.zeros(m + 1, dtype=np.int32)
    cand_starts = np.array([0], dtype=np.int32)
    last = np.full(m + 1, m, dtype=np.int64)
    for t in range(min_seg, m + 1):
        new_s = t - min_seg
        if new_s >= min_seg:
            cand_starts = np.concatenate((cand_starts, np.asarray(new_s, dtype=cand_starts.dtype).ravel()))
        nl = (t - cand_starts).astype(np.float64)
        sl1 = pl1[t] - pl1[cand_starts]
        sl2 = pl2[t] - pl2[cand_starts]
        c_lrr = np.maximum(sl2 - (sl1 * sl1) / nl, 0.0)

        nb = pb0[t] - pb0[cand_starts]
        sb1 = pb1[t] - pb1[cand_starts]
        sb2 = pb2[t] - pb2[cand_starts]
        c_baf = np.where(nb > 0.0, np.maximum(sb2 - (sb1 * sb1) / np.maximum(nb, 1.0), 0.0), 0.0)

        seg_c = c_lrr + c_baf
        tot = f_cost[cand_starts] + seg_c + pen
        bi = int(np.argmin(tot))
        ft = float(tot[bi])
        f_cost[t] = ft
        prev[t] = int(cand_starts[bi])
        # A cheaper path through t can replace a segment starting at s
        # only at endpoints u >= t + min_seg. Earlier endpoints would
        # leave the replacement [t, u) shorter than the minimum length.
        dominated = cand_starts[f_cost[cand_starts] + seg_c > ft]
        last[dominated] = np.minimum(last[dominated], t + min_seg - 1)
        cand_starts = cand_starts[last[cand_starts] > t]

    segs: list[tuple[int, int]] = []
    cur = m
    while cur > 0:
        st = int(prev[cur])
        segs.append((st, cur))
        cur = st
    segs.reverse()
    return segs


def segment_bins_joint(
    chrom: Any,
    start: np.ndarray,
    bin_lrr: np.ndarray,
    snp_bin: np.ndarray,
    snp_dp: np.ndarray,
    snp_alt: np.ndarray,
    *,
    end: np.ndarray | None = None,
    valid_mask: np.ndarray | None = None,
    min_seg: int = 2,
    pen_mult: float = 4.0,
    gap_bp: int = 1_000_000,
) -> list[tuple[str, int, int, np.ndarray]]:
    """Adaptive joint LRR + folded-BAF PELT breakpoint segmentation on ordered bins."""
    n_bins = len(chrom)
    if n_bins == 0:
        return []
    ch_arr = [str(c) for c in chrom]
    st_arr = np.asarray(start, dtype=np.int64)
    if end is None:
        if n_bins > 1:
            diffs = [int(st_arr[i] - st_arr[i - 1]) for i in range(1, n_bins) if ch_arr[i] == ch_arr[i - 1] and st_arr[i] > st_arr[i - 1]]
            step = int(np.median(diffs)) if diffs else 100_000
        else:
            step = 100_000
        en_arr = st_arr + step
    else:
        en_arr = np.asarray(end, dtype=np.int64)
    lrr = np.asarray(bin_lrr, dtype=np.float64)
    vm = np.isfinite(lrr) if valid_mask is None else (np.asarray(valid_mask, dtype=bool) & np.isfinite(lrr))
    sb = np.asarray(snp_bin, dtype=np.int64)
    sd = np.asarray(snp_dp, dtype=np.float64)
    sa = np.asarray(snp_alt, dtype=np.float64)

    # Depth-debiased, depth-weighted folded BAF per bin: E[|k/n - 0.5| - 1/sqrt(2*pi*n)] = 0 at d=0
    bin_baf = np.full(n_bins, np.nan, dtype=np.float64)
    bin_baf_w = np.zeros(n_bins, dtype=np.float64)
    if sb.size > 0:
        ok_s = (sb >= 0) & (sb < n_bins) & (sd >= 8.0) & np.isfinite(sd) & np.isfinite(sa)
        sb_v, sd_v, sa_v = sb[ok_s], sd[ok_s], sa[ok_s]
        if sb_v.size > 0:
            vaf_dev = np.abs(sa_v / sd_v - 0.5) - 1.0 / np.sqrt(2.0 * math.pi * sd_v)
            w_sum = np.bincount(sb_v, weights=sd_v, minlength=n_bins)
            vw_sum = np.bincount(sb_v, weights=sd_v * vaf_dev, minlength=n_bins)
            has_b = w_sum >= 80.0
            bin_baf[has_b] = vw_sum[has_b] / w_sum[has_b]
            bin_baf_w[has_b] = w_sum[has_b]

    runs: list[np.ndarray] = []
    lrr_d1: dict[str, list[np.ndarray]] = {}
    lrr_d2: dict[str, list[np.ndarray]] = {}
    baf_d1: dict[str, list[np.ndarray]] = {}
    i = 0
    while i < n_bins:
        if not vm[i]:
            i += 1
            continue
        j = i + 1
        while j < n_bins and ch_arr[j] == ch_arr[i] and vm[j] and (st_arr[j] - en_arr[j - 1]) <= gap_bp:
            j += 1
        ridx = np.arange(i, j, dtype=np.int64)
        runs.append(ridx)
        lv = lrr[ridx]
        lrr_d1.setdefault(ch_arr[i], []).append(np.diff(lv))
        lrr_d2.setdefault(ch_arr[i], []).append(lv[2:] - lv[:-2])
        bv = bin_baf[ridx]
        bw = bin_baf_w[ridx]
        bok = np.isfinite(bv[:-1]) & np.isfinite(bv[1:])
        scale = np.sqrt(1.0 / np.maximum(bw[:-1][bok], 1.0) + 1.0 / np.maximum(bw[1:][bok], 1.0))
        baf_d1.setdefault(ch_arr[i], []).append((bv[1:][bok] - bv[:-1][bok]) / scale)
        i = j

    # Step-change-invariant diff-MAD noise scale of each chromosome, shrunk by the law of scales across chromosomes
    def _chrom_scales(diffs: dict[str, list[np.ndarray]]) -> dict[str, float]:
        vals = {c: np.concatenate(v) for c, v in diffs.items()}
        vals = {c: v for c, v in vals.items() if v.size > 0}
        mads = np.array([1.4826 * float(np.median(np.abs(v))) for v in vals.values()], dtype=np.float64)
        sc = _eb_group_scales(mads, _DIFF_MAD_DF * np.array([v.size for v in vals.values()], dtype=np.float64))
        return dict(zip(vals, sc.tolist()))

    sig_l = {c: v / math.sqrt(2.0) for c, v in _chrom_scales(lrr_d1).items()}
    sig_b = _chrom_scales(baf_d1)
    # AR(1) Bartlett variance inflation from the scale-free lag-2 / lag-1 ratio, common to all chromosomes
    infl = 1.0
    if any(v > 1.0e-6 for v in sig_l.values()):
        z1 = np.concatenate([d / max(sig_l[c], 1.0e-6) for c, v in lrr_d1.items() for d in v if d.size > 0])
        z2 = np.concatenate([d / max(sig_l[c], 1.0e-6) for c, v in lrr_d2.items() if c in sig_l for d in v])
        m1 = float(np.median(np.abs(z1)))
        if z2.size >= 10 and m1 > 0.0:
            r1_l = float(np.clip((float(np.median(np.abs(z2))) / m1) ** 2 - 1.0, 0.0, 0.70))
            infl = math.sqrt(1.0 + r1_l) / max(1.0 - r1_l, 0.30)

    total_valid = sum(int(r.size) for r in runs)
    pen = float(pen_mult) * math.log(max(total_valid, 10))

    out_segs: list[tuple[str, int, int, np.ndarray]] = []
    for ridx in runs:
        ch = ch_arr[int(ridx[0])]
        zl = lrr[ridx] / max(sig_l.get(ch, 0.05) * infl, 0.02)
        vb = np.isfinite(bin_baf[ridx])
        zb = np.where(vb, bin_baf[ridx] / max(sig_b.get(ch, 0.35), 0.15), 0.0)
        wb = np.where(vb, bin_baf_w[ridx], 0.0)
        for a, b in _pelt_joint(zl, zb, wb, pen, min_seg=max(1, int(min_seg))):
            bidx = ridx[a:b]
            out_segs.append((ch_arr[int(bidx[0])], int(st_arr[int(bidx[0])]), int(en_arr[int(bidx[-1])]), bidx))
    return out_segs


def _diploid_result(
    n_segs: int, n_snv_out: int, sw_err: float, warnings: list[str],
    n_iter: int = 0, dll_null: float | None = None, bic_thresh: float | None = None,
) -> dict[str, Any]:
    out: dict[str, Any] = {
        "purity": 0.0, "dna_fraction": 0.0, "ploidy": 2.0, "is_wgd": False, "wgd_posterior": 0.0, "delta_lrr": 0.0,
        "n_major": np.ones(n_segs, dtype=np.int32) if n_segs > 0 else np.zeros(0, dtype=np.int32),
        "n_minor": np.ones(n_segs, dtype=np.int32) if n_segs > 0 else np.zeros(0, dtype=np.int32),
        "total_cn": np.full(n_segs, 2, dtype=np.int32) if n_segs > 0 else np.zeros(0, dtype=np.int32),
        "seg_ccf": np.zeros(n_segs, dtype=np.float64),
        "n_clones": 1, "clone_ccfs": [0.0], "clone_weights": [1.0],
        "snv_ccf": np.zeros(n_snv_out, dtype=np.float64),
        "snv_mult": np.ones(n_snv_out, dtype=np.int32),
        "switch_error_rate": round(float(sw_err), 6),
        "diagnostics": {
            "converged": True, "n_iter": int(n_iter), "max_iter": 2000,
            "cap_hit": False, "nan_count": 0, "inf_count": 0, "warnings": warnings,
        },
    }
    if dll_null is not None:
        out["dll_null"] = round(float(dll_null), 2)
    if bic_thresh is not None:
        out["bic_thresh"] = round(float(bic_thresh), 2)
    return out



def _refine_high_cn_map(
    lrr_corr: np.ndarray,
    sig: np.ndarray,
    baf_conv: np.ndarray,
    p_grid: np.ndarray,
    nm_in: np.ndarray,
    nn_in: np.ndarray,
    low_score: np.ndarray,
    low_nm: np.ndarray,
    low_nn: np.ndarray,
    rho: float,
    dg: float,
    alpha: float | _ScaleLaw,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact unbounded integer (n_major, n_minor) MAP refinement for high-copy amplicon/ecDNA segments (CN >= 9).

    A segment has 9 copies or more only where that scores higher than its best state of up to 8 (low_*)."""
    nm = nm_in.copy()
    nn = nn_in.copy()
    if rho < 0.015 or lrr_corr.size == 0:
        return nm, nn
    mu_8 = math.log2(max(rho * 8.0 + 2.0 * (1.0 - rho), 1.0e-3) / max(dg, 1.0e-3))
    cand_segs = np.flatnonzero(((nm + nn) > _MAX_EXACT_CN) | ((lrr_corr > np.maximum(0.75, mu_8 + 1.5 * sig)) & (lrr_corr > mu_8 + 0.12)))
    if cand_segs.size == 0:
        return nm, nn
    for s_idx in cand_segs.tolist():
        lr_s = float(lrr_corr[s_idx])
        sg_s = float(sig[s_idx])
        ds_est = dg * (2.0 ** min(lr_s, 13.5))
        c_est = max(9.0, (ds_est - 2.0 * (1.0 - rho)) / rho)
        c_lo = max(9, int(math.floor(0.72 * c_est)))
        c_hi = min(10000, max(c_lo + 2, int(math.ceil(1.35 * c_est)) + 2))
        if c_hi - c_lo <= 48:
            c_cands = list(range(c_lo, c_hi + 1))
        else:
            c_cands = sorted({int(round(x)) for x in np.linspace(c_lo, c_hi, 45)} | {int(math.floor(c_est)), int(round(c_est)), int(math.ceil(c_est))})
        b_row = baf_conv[s_idx : s_idx + 1]
        has_baf = bool(np.any(b_row != 0.0))
        p_peak = float(p_grid[int(np.argmax(b_row[0]))]) if has_baf else 0.95
        best_score = float(low_score[s_idx])
        best_pair = (int(low_nm[s_idx]), int(low_nn[s_idx]))
        for c_tot in c_cands:
            ds_c = max(rho * float(c_tot) + 2.0 * (1.0 - rho), 1.0e-3)
            mu_c = math.log2(ds_c / dg)
            ll_l = float(_box_t4_logpdf(np.array([lr_s - mu_c]), np.array([sg_s]), alpha)[0])
            lp_c = math.log(_AMP_SLAB_W) - 1.5 * math.log(float(c_tot))
            if has_baf:
                nb_est = int(np.clip(round(((1.0 - p_peak) * ds_c - (1.0 - rho)) / rho), 0, c_tot // 2))
                nb_list = sorted({0, 1, min(2, c_tot // 2), c_tot // 2, nb_est})
            else:
                nb_list = [1 if c_tot >= 2 else 0]
            p_qs = np.array(
                [np.clip((rho * float(c_tot - nb_v) + (1.0 - rho)) / ds_c, float(p_grid[0]), float(p_grid[-1])) for nb_v in nb_list],
                dtype=np.float64,
            )
            ll_bs = _interp_baf_rows(b_row, p_grid, p_qs)[0] if has_baf else np.zeros(len(nb_list), dtype=np.float64)
            for j_b, nb_v in enumerate(nb_list):
                sc_v = lp_c + ll_l + float(ll_bs[j_b])
                if sc_v > best_score:
                    best_score = sc_v
                    best_pair = (c_tot - nb_v, nb_v)
        nm[s_idx], nn[s_idx] = best_pair
    return nm, nn


def _infer_cnv_ploidy_impl(
    seg_lrr: np.ndarray,
    seg_weights: np.ndarray,
    snp_seg: np.ndarray,
    snp_dp_t: np.ndarray,
    snp_alt_t: np.ndarray,
    *,
    snp_ps: np.ndarray | None = None,
    snp_phase: np.ndarray | None = None,
    snv_seg: np.ndarray | None = None,
    snv_dp_t: np.ndarray | None = None,
    snv_alt_t: np.ndarray | None = None,
    seg_lrr_se: np.ndarray | None = None,
    threads: int = 1,
) -> dict[str, Any]:
    """Internal hierarchical marginalized joint CNV/ploidy/WGD/CCF solver."""
    lrr = np.asarray(seg_lrr, dtype=np.float64)
    w_raw = np.asarray(seg_weights, dtype=np.float64)
    if not (np.all(np.isfinite(lrr)) and np.all(np.isfinite(w_raw))):
        raise ValueError("Non-finite value (NaN/Inf) in seg_lrr or seg_weights")
    for _nm, _arr in (
        ("snp_seg", snp_seg), ("snp_dp_t", snp_dp_t), ("snp_alt_t", snp_alt_t),
        ("snp_ps", snp_ps), ("snp_phase", snp_phase),
        ("snv_seg", snv_seg), ("snv_dp_t", snv_dp_t), ("snv_alt_t", snv_alt_t),
    ):
        if _arr is not None and not np.all(np.isfinite(np.asarray(_arr, dtype=np.float64))):
            raise ValueError(f"Non-finite value (NaN/Inf) in {_nm}")
    n_segs = lrr.size
    n_snv_in = 0 if snv_seg is None else int(np.asarray(snv_seg).size)
    warnings: list[str] = []
    if n_segs == 0:
        return _diploid_result(0, n_snv_in, 0.0, ["empty_segments"])

    if seg_lrr_se is not None:
        se_all = np.asarray(seg_lrr_se, dtype=np.float64)
        if se_all.shape != (n_segs,) or not np.all(np.isfinite(se_all)):
            raise ValueError("seg_lrr_se must be finite and match seg_lrr length")
        se_all = np.maximum(se_all, 0.0)
    else:
        se_all = np.zeros(n_segs, dtype=np.float64)

    if np.any(w_raw < 0.0):
        raise ValueError("Negative value in seg_weights")
    if not (w_raw > 0.0).any():
        raise ValueError("seg_weights must contain at least one positive weight")
    ok_seg = w_raw > 0.0
    n_valid = int(np.sum(ok_seg))
    if n_valid < 2:
        return _diploid_result(n_segs, n_snv_in, 0.0, warnings)
    sseg = np.asarray(snp_seg, dtype=np.int64)
    sdp = np.asarray(snp_dp_t, dtype=np.int32)
    salt = np.asarray(snp_alt_t, dtype=np.int32)
    is_phased = snp_ps is not None and snp_phase is not None and sseg.size > 0
    sps = np.asarray(snp_ps, dtype=np.int64) if is_phased else None
    sph = np.asarray(snp_phase, dtype=np.int8) if is_phased else None

    valid_snp = (sseg >= 0) & (sseg < n_segs) & (sdp > 0)
    sseg, sdp, salt = sseg[valid_snp], sdp[valid_snp], salt[valid_snp]
    if is_phased and sps is not None and sph is not None:
        sps, sph = sps[valid_snp], sph[valid_snp]
        if sseg.size > 1 and not np.all(sseg[:-1] <= sseg[1:]):
            ord_s = np.argsort(sseg, kind="mergesort")
            sseg, sdp, salt = sseg[ord_s], sdp[ord_s], salt[ord_s]
            sps, sph = sps[ord_s], sph[ord_s]
    elif sseg.size > 1:
        ord_s = np.lexsort((salt, sdp, sseg))
        sseg, sdp, salt = sseg[ord_s], sdp[ord_s], salt[ord_s]
    counts = np.bincount(sseg, minlength=n_segs)
    seg_offsets = np.zeros(n_segs + 1, dtype=np.int64)
    np.cumsum(counts, out=seg_offsets[1:])

    nt = max(1, int(threads))
    # Threads for work inside NumPy: more than four wait for memory, and few segments make calls too short to share
    nt_np = min(4, nt) if n_valid >= 256 else 1
    conc, conc_null = _estimate_baf_conc_pair(salt, sdp, seg_offsets, threads=nt)
    sw_err = _estimate_switch_error(salt, sdp, sps, sph, seg_offsets, conc) if (is_phased and sps is not None and sph is not None) else 0.02

    p_grid = _BAF_P_GRID
    baf_tables = _baf_tables_by_law(
        np.stack([_baf_table(salt, sdp, sps, sph, seg_offsets, p_grid, sw_err, c, nt) for c in (*_CONC_NODES.tolist(), 0.0)]),
        p_grid,
    )
    baf_table = baf_tables[0]

    # Order valid segments deterministically by content key for exact zero-drift shuffle invariance
    ok_idx = np.flatnonzero(ok_seg)
    v_order = [
        (
            float(lrr[s]),
            float(w_raw[s]),
            float(se_all[s]),
            int(counts[s]),
            float(baf_table[s, 0]) if p_grid.size > 0 else 0.0,
            float(baf_table[s, -1]) if p_grid.size > 0 else 0.0,
            hashlib.blake2b(np.ascontiguousarray(baf_table[s]).tobytes(), digest_size=16).digest(),
            int(s),
        )
        for s in ok_idx.tolist()
    ]
    v_order.sort()
    v_ord = np.array([x[-1] for x in v_order], dtype=np.int64)
    seg_rank = np.full(n_segs, -1, dtype=np.int64)
    seg_rank[v_ord] = np.arange(n_valid, dtype=np.int64)

    lv = lrr[v_ord]
    wv = w_raw[v_ord]
    w_sum = max(float(np.sum(wv)), 1.0e-6)
    sev = se_all[v_ord]
    btv = baf_table[v_ord]
    if p_grid is _BAF_P_GRID:
        ll_bo_raw = _logsumexp(btv + _BAF_P_LOG_W[None, :], axis=1)
    else:
        dp_w = _trapz_weights(p_grid)
        log_pw = np.log(np.maximum(dp_w / max(float(p_grid[-1] - p_grid[0]), 1.0e-12), 1.0e-300))
        ll_bo_raw = _logsumexp(btv + log_pw[None, :], axis=1)

    # BAF noise models, keyed (concentration law, segment imbalance SD) and profiled alike under both hypotheses
    sigma_p_by_law = [tuple((li, sp) for sp in _sigma_p_grid_for_sample(t[v_ord], p_grid, ll_bo_raw)) for li, t in enumerate(baf_tables)]
    sigma_p_grid = tuple(key for keys in sigma_p_by_law for key in keys)
    baf_convs = {(li, sp): _convolve_baf_table(baf_tables[li][v_ord], p_grid, sp) for li, sp in sigma_p_grid}
    # Model-level nested diploid null H0 marginalized over boxcar-t4 shape alpha and profiled
    # symmetrically over sigma_seg >= 0, sigma_p in sigma_p_grid, and delta_lrr ~ N(0, _SIGMA_DELTA_LRR^2).
    del conc_null
    # LRR residual shapes, a third of the weight each: Student-t4, flat-topped, and unevenly noisy segments
    shapes = (*_LRR_BOX_ALPHAS, _lrr_scale_law(lv, sev))
    shape_lw = (*(lw + math.log(2.0 / 3.0) for lw in _LRR_BOX_LOG_W), -math.log(3.0))
    null_ll = _eval_diploid_null(
        lv, sev, [baf_convs[sp][:, 0] for sp in sigma_p_grid], ll_bo_raw, shapes=shapes, shape_lw=shape_lw,
    )
    sa, sb = _allowed_states(_MAX_GRID_CN)
    priors = _StatePriorTable(sa, sb)

    # Canonical 2D (rho, psi) quadrature grid (psi hits 2.00 exactly for WGD boundary)
    rho_grid = np.concatenate([np.geomspace(0.015, 0.24, 20), np.linspace(0.28, 0.96, 12)])
    _psi_core = np.linspace(1.40, 4.70, 38)
    _psi_h = float(_psi_core[1] - _psi_core[0])
    psi_grid = np.concatenate([
        1.40 - _psi_h * np.arange(5, 0, -1, dtype=np.float64),
        _psi_core,
        4.70 + _psi_h * np.arange(1, 22, dtype=np.float64),
    ])
    # Karyotype layers: broadly altered (layer 0, half the prior weight), and mostly unaltered from a diploid or a doubled
    # start (a quarter each) with an unknown altered fraction, uniform on [1 / segments, 1] and integrated by trapezoids
    # on octave-spaced nodes. Without the latter two, each unaltered segment would count as evidence against a tumor.
    altered = np.geomspace(1.0 / n_valid, 1.0, 1 + int(math.ceil(math.log2(n_valid))))
    altered_w = _trapz_weights(altered)
    altered_lw = np.log(altered_w / float(np.sum(altered_w))) + math.log(0.25)
    layer_priors = (priors, *(_StatePriorTable(sa, sb, altered=float(f), wgd=wgd) for wgd in (False, True) for f in altered))
    layer_lw = np.concatenate([[_LOG_HALF], altered_lw, altered_lw])
    scores, best_dc = _coarse_marginal_grid(
        lv, sev, baf_convs, p_grid, priors, rho_grid, psi_grid, ll_bo_raw, sigma_p_grid, weights=wv, quiet=layer_priors[1:],
        log_w_t4=shape_lw[0], threads=nt_np,
    )
    scores += layer_lw[:, None, None]
    best_quiet = 1 + np.argmax(scores[1:], axis=0)
    modes = [(r0, p0, 0) for r0, p0 in _extract_candidate_modes(scores[0], rho_grid, psi_grid)]
    for r0, p0 in _extract_candidate_modes(np.max(scores[1:], axis=0), rho_grid, psi_grid):
        lay = int(best_quiet[int(np.argmin(np.abs(rho_grid - r0))), int(np.argmin(np.abs(psi_grid - p0)))])
        if scores[lay].max() > -1.0e299:
            modes.append((r0, p0, lay))

    has_snv_in = snv_seg is not None and snv_dp_t is not None and snv_alt_t is not None and len(snv_seg) > 0
    if has_snv_in:
        vseg_all = np.asarray(snv_seg, dtype=np.int64)
        vdp_all = np.asarray(snv_dp_t, dtype=np.int32)
        valt_all = np.asarray(snv_alt_t, dtype=np.int32)
        vok = (vseg_all >= 0) & (vseg_all < n_segs) & (vdp_all > 0)
        vok &= w_raw[np.clip(vseg_all, 0, n_segs - 1)] > 0.0
        if int(vok.sum()) >= 30:
            km_q = int(np.percentile(valt_all[vok], 1.0))
            if km_q >= 2:
                vok &= valt_all >= km_q
        vseg_fit = vseg_all[vok]
        vdp_fit = vdp_all[vok]
        valt_fit = valt_all[vok]
        n_snv_out = int(vseg_all.size)
        has_snv = vseg_fit.size > 0
        if has_snv:
            v_ord_idx = np.lexsort((valt_fit, vdp_fit, seg_rank[vseg_fit]))
            v_inv = np.empty(v_ord_idx.size, dtype=np.int64)
            v_inv[v_ord_idx] = np.arange(v_ord_idx.size, dtype=np.int64)
            vs_s = seg_rank[vseg_fit[v_ord_idx]]
            vd_s = vdp_fit[v_ord_idx]
            va_s = valt_fit[v_ord_idx]
        else:
            v_inv = np.zeros(0, dtype=np.int64)
            vs_s = np.zeros(0, dtype=np.int64)
            vd_s = np.zeros(0, dtype=np.int32)
            va_s = np.zeros(0, dtype=np.int32)
    else:
        vok = np.zeros(0, dtype=bool)
        v_inv = np.zeros(0, dtype=np.int64)
        vs_s = np.zeros(0, dtype=np.int64)
        vd_s = np.zeros(0, dtype=np.int32)
        va_s = np.zeros(0, dtype=np.int32)
        n_snv_out = 0
        has_snv = False

    sd_lrr = float(_SIGMA_DELTA_LRR)
    sig_fine = _SIGMA_SEG_GRID
    sp_init_cands = tuple(dict.fromkeys(keys[min(len(keys) - 1, i)] for keys in sigma_p_by_law for i in (0, 3, 5)))

    def _refine_mode(r0: float, p0: float, dl0: float, fixed_sp: tuple[int, float] | None = None, layer: int = 0) -> dict[str, Any]:
        priors = layer_priors[layer]
        r, p, dl = r0, p0, dl0
        lv_d = lv - dl
        sp = (
            fixed_sp
            if fixed_sp is not None
            else _best_sigma_p(lv_d, sev, baf_convs, sp_init_cands, p_grid, priors, r, p, 0.02, ll_bo_raw, alpha=0.0)
        )
        al_lls, al_sigs = _profile_sigma_seg_alphas(lv_d, sev, baf_convs[sp], p_grid, priors, r, p, sig_fine, ll_bo_raw, alphas=shapes)
        bi_a = int(np.argmax([v + lw for v, lw in zip(al_lls, shape_lw)]))
        alpha = shapes[bi_a]
        ss = al_sigs[bi_a]
        if sd_lrr > 0.0:
            dl = _best_delta_lrr(lv, sev, baf_convs[sp], p_grid, priors, r, p, ss, ll_bo_raw, dl, wide=True, alpha=alpha)
            lv_d = lv - dl
        for _ in range(8):
            if fixed_sp is None:
                sp = _best_sigma_p(lv_d, sev, baf_convs, sigma_p_grid, p_grid, priors, r, p, ss, ll_bo_raw, alpha=alpha)
            bc = baf_convs[sp]
            ss = _best_sigma_seg(lv_d, sev, bc, p_grid, priors, r, p, sig_fine, ll_bo_raw, alpha=alpha)
            if sd_lrr > 0.0:
                dl = _best_delta_lrr(lv, sev, bc, p_grid, priors, r, p, ss, ll_bo_raw, dl, wide=False, alpha=alpha)
                lv_d = lv - dl
            r_prev, p_prev = r, p
            lo_r, hi_r = max(float(rho_grid[0]), r - 0.05), min(0.995, r + 0.05)
            sig_m = np.sqrt(sev * sev + ss * ss + _SIGMA_LRR_FLOOR * _SIGMA_LRR_FLOOR)
            sig_om = np.maximum(_OUTLIER_SIGMA_FLOOR, 3.0 * sig_m)
            lo_cm = _LOG_OUTLIER + _OUTLIER_T_C - np.log(sig_om) - 0.5 * (_OUTLIER_T_DF + 1.0) * np.log1p((lv_d * lv_d) / (_OUTLIER_T_DF * sig_om * sig_om)) + ll_bo_raw
            has_2x_m = priors.doubled(p)
            lp0_m = priors.log_prior_main(p)
            lp2p_m = priors.log_prior_2x(p) if has_2x_m else None
            lp2m_m = priors.log_prior_2x_post(p) if has_2x_m else None
            opt = minimize_scalar(
                lambda rc: -_eval_marginal_cn_pre(lv_d, sig_m, lo_cm, lp0_m, lp2p_m, lp2m_m, bc, p_grid, priors, float(rc), p, alpha=alpha),
                bounds=(lo_r, hi_r), method="bounded", options={"xatol": 2.0e-4, "maxiter": 20},
            )
            r = float(opt.x)
            _, comp, _ = _eval_marginal_cn(lv_d, sev, bc, p_grid, priors, r, p, ss, ll_bo_raw, alpha=alpha)
            post = np.exp(np.clip(comp - _logsumexp(comp, axis=1, keepdims=True), -700.0, 0.0))
            p_new = float(np.clip(np.sum(wv * (post @ priors.ct)) / w_sum, float(psi_grid[0]), float(priors.ct[-1])))
            if abs(p_new - p_prev) < 1.0e-4 and abs(r - r_prev) < 1.0e-3:
                p = p_new
                break
            p = 0.5 * p + 0.5 * p_new

        bc = baf_convs[sp]
        if sd_lrr > 0.0:
            dl = _best_delta_lrr(lv, sev, bc, p_grid, priors, r, p, ss, ll_bo_raw, dl, wide=False, alpha=alpha)
            lv_d = lv - dl
        al_lls, al_sigs = _profile_sigma_seg_alphas(lv_d, sev, bc, p_grid, priors, r, p, sig_fine, ll_bo_raw, alphas=shapes)
        bi_a = int(np.argmax([v + lw for v, lw in zip(al_lls, shape_lw)]))
        alpha_new = shapes[bi_a]
        if alpha_new != alpha:
            alpha = alpha_new
            ss = al_sigs[bi_a]
            if sd_lrr > 0.0:
                dl = _best_delta_lrr(lv, sev, bc, p_grid, priors, r, p, ss, ll_bo_raw, dl, wide=False, alpha=alpha)
                lv_d = lv - dl
            al_lls, al_sigs = _profile_sigma_seg_alphas(lv_d, sev, bc, p_grid, priors, r, p, sig_fine, ll_bo_raw, alphas=shapes)
            bi_a = int(np.argmax([v + lw for v, lw in zip(al_lls, shape_lw)]))
            alpha = shapes[bi_a]
        ss = al_sigs[bi_a]
        _, comp, best_lp = _eval_marginal_cn(lv_d, sev, bc, p_grid, priors, r, p, ss, ll_bo_raw, alpha=alpha)
        ll_cn = float(_logsumexp(np.asarray([v + lw for v, lw in zip(al_lls, shape_lw)], dtype=np.float64), axis=0))
        if sd_lrr > 0.0:
            ll_cn -= 0.5 * (dl / sd_lrr) ** 2
        ll_cn += float(layer_lw[layer])
        bk = np.argmax(comp, axis=1)
        nm_v, nn_v = sa[bk].astype(np.int32), sb[bk].astype(np.int32)
        psi_hat = float(np.sum(wv * (nm_v + nn_v)) / w_sum)
        is_wgd = float(np.sum(wv[nm_v >= 2]) / w_sum) >= 0.50
        return {
            "rho": r, "psi": psi_hat, "psi_marg": p, "ss": ss, "sp": sp, "dl": dl, "alpha": alpha,
            "ll_cn": ll_cn, "is_wgd": is_wgd, "nm_v": nm_v, "nn_v": nn_v, "lp": best_lp, "layer": layer,
        }

    cn_modes: list[dict[str, Any]] = []

    def _refine_peak(at: tuple[float, float, int]) -> dict[str, Any]:
        r0, p0, lay = at
        ir = int(np.argmin(np.abs(rho_grid - r0)))
        ip = int(np.argmin(np.abs(psi_grid - p0)))
        return _refine_mode(r0, p0, float(best_dc[lay, ir, ip]), fixed_sp=None, layer=lay)

    for m in _each(_refine_peak, modes, nt_np):
        if any(m["layer"] == x["layer"] and abs(m["rho"] - x["rho"]) < 0.015 and abs(m["psi"] - x["psi"]) < 0.05 and m["is_wgd"] == x["is_wgd"] for x in cn_modes):
            continue
        cn_modes.append(m)

    # Preserve self-consistent halved WGD gauge twins at moderate BAF dispersion so sharp low-sp
    # high-ploidy Farey attractors cannot hide their lower-ploidy twin before joint SNV scoring.
    cn_modes.sort(key=lambda x: (-x["ll_cn"], x["psi"], x["rho"]))
    for x in cn_modes[:3]:
        p_half = 0.5 * x["psi"]
        if p_half >= _PSI_GRID_MIN:
            law_keys = sigma_p_by_law[x["sp"][0]]
            sp_twin = law_keys[min(len(law_keys) - 1, 4)]
            r_half = float(np.clip(2.0 * x["rho"] / (1.0 + x["rho"]), 0.015, 0.995))
            m = _refine_mode(r_half, p_half, 0.0, fixed_sp=sp_twin)
            if not any(abs(m["rho"] - y["rho"]) < 0.015 and abs(m["psi"] - y["psi"]) < 0.05 and m["is_wgd"] == y["is_wgd"] for y in cn_modes):
                cn_modes.append(m)

    if not cn_modes:
        return _diploid_result(n_segs, n_snv_out, sw_err, warnings)

    cn_modes.sort(key=lambda x: (-x["ll_cn"], x["psi"], x["rho"]))
    # Score every deduplicated CN mode jointly with SNVs so low-purity modes are not truncated
    # behind near-zero-purity CN-only modes before SNV multiplicity evidence is evaluated.
    psi_lo_c, psi_hi_c = float(psi_grid[0]), float(psi_grid[-1])
    _in_dom = [
        x for x in cn_modes
        if psi_lo_c <= x["psi"] <= psi_hi_c and psi_lo_c - 1.0e-3 <= x["psi_marg"] <= psi_hi_c + 1.0e-3
    ]
    cand_modes = _in_dom if _in_dom else list(cn_modes)

    snv_conc = conc
    refined: list[dict[str, Any]] = []
    for x in cand_modes:
        snv_fit = None
        if has_snv:
            snv_fit = _fit_snv_clones_bic(vs_s, vd_s, va_s, x["nm_v"], x["nn_v"], x["rho"], conc=snv_conc, max_iter=200)
        joint = x["ll_cn"] + (-0.5 * snv_fit["bic"] if snv_fit is not None else 0.0) - math.log(max(float(x["psi"]), 0.5)) + math.log(_DOUBLED_SHARE if x["is_wgd"] else 1.0 - _DOUBLED_SHARE)
        entry = dict(x)
        entry["snv_fit"] = snv_fit
        entry["joint"] = joint
        refined.append(entry)

    refined.sort(key=lambda x: (-x["joint"], x["psi"], x["rho"]))
    best = refined[0]

    # Exact 2D integrated marginal log-Bayes factor log P(D | H1) - log P(D | H0)
    # under canonical Jeffreys Beta(0.5, 0.5) prior on purity rho and scale-invariant Jeffreys 1/psi prior on ploidy psi.
    dr_w = _trapz_weights(rho_grid)
    jw = dr_w / np.sqrt(np.maximum(rho_grid * (1.0 - rho_grid), 1.0e-6))
    jw /= float(np.sum(jw))
    dp_psi = _trapz_weights(psi_grid) / np.maximum(psi_grid, 0.5)
    dp_psi /= float(np.sum(dp_psi))
    # Within a layer the ploidy prior covers the ploidies its altered fraction allows
    psi_w = np.where(scores[:, 0, :] > -1.0e299, dp_psi[None, :], 0.0)
    psi_w /= np.maximum(np.sum(psi_w, axis=1, keepdims=True), 1.0e-300)
    log_w_rp = np.log(np.maximum(jw, 1.0e-300))[None, :, None] + np.log(np.maximum(psi_w, 1.0e-300))[:, None, :]
    # Incorporate continuous box-t4-marginalized refined mode peaks within the quadrature domain
    bf_scores = scores.copy()
    rho_lo, rho_hi = float(rho_grid[0]), float(rho_grid[-1])
    psi_lo, psi_hi = float(psi_grid[0]), float(psi_grid[-1])
    for x in cn_modes:
        rx = float(x["rho"])
        pm_x = float(x["psi_marg"])
        if (rho_lo - 1.0e-6 <= rx <= rho_hi + 1.0e-6) and (psi_lo - 1.0e-6 <= pm_x <= psi_hi + 1.0e-6):
            ir_m = int(np.argmin(np.abs(rho_grid - rx)))
            ip_m = int(np.argmin(np.abs(psi_grid - pm_x)))
            if float(x["ll_cn"]) > bf_scores[x["layer"], ir_m, ip_m]:
                bf_scores[x["layer"], ir_m, ip_m] = float(x["ll_cn"])
    log_bf_cn = float(_logsumexp((bf_scores + log_w_rp).ravel())) - null_ll
    if has_snv and best["snv_fit"] is not None:
        null_snv = _null_snv_bic(vs_s, vd_s, va_s, n_valid, snv_conc, float(best["rho"]))
        max_ll_cn = max(x["ll_cn"] for x in cn_modes)
        dsnv_best = (float(best["ll_cn"]) - max_ll_cn) - 0.5 * (float(best["snv_fit"]["bic"]) - null_snv)
        log_bf_joint = log_bf_cn + dsnv_best
        dll_null = float(np.logaddexp(log_bf_cn, log_bf_joint)) - math.log(2.0)
    else:
        dll_null = log_bf_cn
    bic_thresh = float(_NULL_LOG_BF_THRESH)
    if dll_null <= bic_thresh:
        return _diploid_result(n_segs, n_snv_out, sw_err, warnings, n_iter=len(refined), dll_null=dll_null, bic_thresh=bic_thresh)

    # Re-run winning mode's SNV EM up to 2000 iterations if it did not converge in the 200-iter ranking pass
    sf = best["snv_fit"]
    rho = float(best["rho"])
    psi = float(best["psi"])
    dl_best = float(best["dl"])
    # Final per-segment MAP state assignment across ALL segments (including w == 0)
    bc_all = _convolve_baf_table(baf_tables[best["sp"][0]], p_grid, best["sp"][1])
    sig_all = np.sqrt(se_all * se_all + best["ss"] ** 2 + _SIGMA_LRR_FLOOR ** 2)
    dg = max(rho * best["psi_marg"] + 2.0 * (1.0 - rho), 1.0e-3)
    ds = np.maximum(rho * priors.ct + 2.0 * (1.0 - rho), 1.0e-3)
    mu_all = np.log2(ds / dg) + dl_best
    pm_all = np.clip((rho * sa + (1.0 - rho)) / ds, float(p_grid[0]), float(p_grid[-1]))
    d_all = lrr[:, None] - mu_all[None, :]
    ll_l_all = _box_t4_logpdf(d_all, sig_all[:, None], best["alpha"])
    ll_b_all = _interp_baf_rows(bc_all, p_grid, pm_all)
    score_all = best["lp"][None, :] + ll_l_all + ll_b_all
    bk_all = np.argmax(score_all, axis=1)
    nm_out = sa[bk_all].astype(np.int32, copy=True)
    nn_out = sb[bk_all].astype(np.int32, copy=True)
    bk_low = np.argmax(np.where(priors.ct[None, :] <= _MAX_EXACT_CN, score_all, -np.inf), axis=1)
    nm_out, nn_out = _refine_high_cn_map(
        lrr - dl_best, sig_all, bc_all, p_grid, nm_out, nn_out,
        score_all[np.arange(n_segs), bk_low], sa[bk_low], sb[bk_low], rho, dg, best["alpha"],
    )
    if sf is not None and not sf["converged"]:
        sf = _fit_snv_clones_bic(vs_s, vd_s, va_s, nm_out[v_ord], nn_out[v_ord], rho, conc=snv_conc, max_iter=2000)

    dip_modes = [x["joint"] for x in refined if not x["is_wgd"]]
    wgd_modes = [x["joint"] for x in refined if x["is_wgd"]]
    if dip_modes and wgd_modes:
        diff_w = float(np.clip(max(wgd_modes) - max(dip_modes), -40.0, 40.0))
        wgd_post = 1.0 / (1.0 + math.exp(-diff_w))
    else:
        wgd_post = 1.0 if best["is_wgd"] else 0.0

    dna_frac = (rho * psi) / max(rho * psi + 2.0 * (1.0 - rho), 1.0e-6)
    snv_ccf_out = np.zeros(n_snv_out, dtype=np.float64)
    snv_mult_out = np.ones(n_snv_out, dtype=np.int32)
    if sf is None:
        sf = {
            "n_clones": 1, "clone_ccfs": [1.0], "clone_weights": [1.0],
            "snv_ccf": snv_ccf_out, "snv_mult": snv_mult_out, "converged": True, "n_iter": 0,
        }
    else:
        if n_snv_out > 0 and has_snv:
            snv_ccf_out[vok] = sf["snv_ccf"][v_inv]
            snv_mult_out[vok] = sf["snv_mult"][v_inv]
        sf = dict(sf)
        sf["snv_ccf"] = snv_ccf_out
        sf["snv_mult"] = snv_mult_out

    return {
        "purity": round(rho, 6),
        "dna_fraction": round(float(dna_frac), 6),
        "ploidy": round(psi, 6),
        "is_wgd": bool(best["is_wgd"]),
        "wgd_posterior": round(float(wgd_post), 6),
        "delta_lrr": round(dl_best, 6),
        "n_major": nm_out,
        "n_minor": nn_out,
        "total_cn": nm_out + nn_out,
        "seg_ccf": np.where((nm_out != 1) | (nn_out != 1), 1.0, 0.0),
        "n_clones": int(sf["n_clones"]),
        "clone_ccfs": sf["clone_ccfs"],
        "clone_weights": sf["clone_weights"],
        "snv_ccf": sf["snv_ccf"],
        "snv_mult": sf["snv_mult"],
        "switch_error_rate": round(float(sw_err), 6),
        "dll_null": round(float(dll_null), 2),
        "bic_thresh": round(float(bic_thresh), 2),
        "diagnostics": {
            "converged": bool(sf["converged"]),
            "n_iter": int(sf.get("n_iter", len(refined))),
            "max_iter": 2000,
            "cap_hit": bool(not sf["converged"]),
            "nan_count": 0,
            "inf_count": 0,
            "warnings": warnings,
        },
    }


def infer_cnv_ploidy(
    seg_lrr: np.ndarray,
    seg_weights: np.ndarray,
    snp_seg: np.ndarray,
    snp_dp_t: np.ndarray,
    snp_alt_t: np.ndarray,
    *,
    snp_ps: np.ndarray | None = None,
    snp_phase: np.ndarray | None = None,
    snv_seg: np.ndarray | None = None,
    snv_dp_t: np.ndarray | None = None,
    snv_alt_t: np.ndarray | None = None,
    threads: int = 1,
) -> dict[str, Any]:
    """Joint hierarchical marginalized allele-specific CNV, purity, ploidy, WGD, and CCF inference."""
    n_segs = np.asarray(seg_lrr).size
    for name, seg, depth, alt in (("snp", snp_seg, snp_dp_t, snp_alt_t), ("snv", snv_seg, snv_dp_t, snv_alt_t)):
        if seg is None or depth is None or alt is None:
            continue
        at, dp, k = (np.asarray(x, dtype=np.float64) for x in (seg, depth, alt))
        if np.any((at < 0) | (at >= n_segs)):
            raise ValueError(f"{name}_seg must name segments 0 to {n_segs - 1}")
        if np.any(dp < 0) or np.any(k < 0):
            raise ValueError(f"Negative count in {name}_dp_t or {name}_alt_t")
        if dp.shape == k.shape and np.any(k > dp):
            raise ValueError(f"{name}_alt_t is larger than {name}_dp_t")
    return _infer_cnv_ploidy_impl(
        seg_lrr, seg_weights, snp_seg, snp_dp_t, snp_alt_t,
        snp_ps=snp_ps, snp_phase=snp_phase,
        snv_seg=snv_seg, snv_dp_t=snv_dp_t, snv_alt_t=snv_alt_t,
        seg_lrr_se=None, threads=threads,
    )
