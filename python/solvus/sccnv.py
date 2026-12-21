"""Single-cell allele-specific CNV inference via BLUE heteroscedastic cell-mixture EM,
even/odd cross-fitted Student-t location, and exact quadrature Bayesian spike-and-slab ARD."""
from __future__ import annotations

import math
import re
from typing import Any

import numpy as np
from scipy.special import gammaln, logsumexp

# Physical copy-number scale anchor: single-copy diploid gain log2(3/2) ~= 0.58496.
_LOG2_SINGLE_GAIN = math.log2(1.5)
# Diploid across-chromosome random effect tau0 uses a scale-free unit-SE Half-Normal prior
# tau0 ~ N_+(0, median(sqrt(vs))^2) inside _fit_bayesian_ard (zero fixed log2-scale constant).
# Numerical stability guard floor (prevents log(0) and zero-variance division).
_EPS = 1e-6


def _chrom_sort_key(ch: str) -> tuple[int, str]:
    s = str(ch)
    m = re.match(r"^(?:chr)?(\d+)$", s, re.I)
    if m:
        return (int(m.group(1)), s)
    return (1000, s)


def _student_t_loc_em(y: np.ndarray, sigma: float, nu: float = 3.0, n_iter: int = 20) -> tuple[float, float, np.ndarray]:
    """Variational EM for 1D Student-t location with fixed robust scale sigma (downweights focal DE bursts)."""
    if y.size == 0:
        return 0.0, 1.0, np.empty(0, dtype=np.float64)
    s2 = max(sigma * sigma, _EPS)
    mu = float(np.median(y))
    u = np.ones_like(y, dtype=np.float64)
    for _ in range(n_iter):
        u = (nu + 1.0) / (nu + ((y - mu) ** 2) / s2)
        new_mu = float(np.sum(u * y) / max(float(np.sum(u)), 1e-9))
        if abs(new_mu - mu) < _EPS:
            mu = new_mu
            break
        mu = new_mu
    var_mu = s2 / max(float(np.sum(u)), 1.0)
    return mu, var_mu, u


def _log_betabinom_vec(k: np.ndarray, n: np.ndarray, a: float, b: float) -> float:
    comb = gammaln(n + 1.0) - gammaln(k + 1.0) - gammaln(n - k + 1.0)
    t1 = gammaln(k + a) - gammaln(a)
    t2 = gammaln(n - k + b) - gammaln(b)
    t3 = gammaln(n + a + b) - gammaln(a + b)
    return float(np.sum(comb + t1 + t2 - t3))


def _choose_cn_state(lam: float, p_maj: float | None, call_type: str) -> list[int]:
    if call_type == "cnloh":
        return [2, 0]
    if call_type == "loss":
        return [1, 0]
    cands = [[2, 1], [2, 2], [3, 1], [3, 2], [4, 1], [4, 2]]
    best = [2, 1]
    best_d = 1e9
    lfc = math.log2(max(lam, 0.1))
    for na, nb in cands:
        cn = na + nb
        d = (math.log2(cn / 2.0) - lfc) ** 2
        if p_maj is not None:
            d += 4.0 * ((na / float(cn)) - p_maj) ** 2
        if d < best_d:
            best_d = d
            best = [na, nb]
    return best


def _fit_hetero_var(y_r: np.ndarray, inv_lr: np.ndarray, inv_lq: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Fit physical 2-term variance model var(y_{i,c}) = sigma_bio_c^2 + a_c / L_i from diploid ref cells."""
    nr, C = y_r.shape
    mu_r = np.mean(y_r, axis=0)
    res2 = (y_r - mu_r[None, :]) ** 2
    mad = np.median(np.abs(y_r - np.median(y_r, axis=0)[None, :]), axis=0) * 1.4826022185076024
    cap2 = np.maximum(16.0 * (mad ** 2), _EPS)
    res2_c = np.minimum(res2, cap2[None, :])
    x = inv_lr
    xm = float(np.mean(x))
    x_var = float(np.mean((x - xm) ** 2))
    ym = np.mean(res2_c, axis=0)
    if x_var > 1e-18 and nr >= 10:
        cov_xy = np.mean((x - xm)[:, None] * (res2_c - ym[None, :]), axis=0)
        slope = np.maximum(0.0, cov_xy / x_var)
        intercept = ym - slope * xm
        neg = intercept < 0.0
        if np.any(neg):
            x2m = max(float(np.mean(x * x)), 1e-18)
            slope[neg] = np.maximum(0.0, np.mean(x[:, None] * res2_c[:, neg], axis=0) / x2m)
            intercept[neg] = 0.0
    else:
        slope = np.zeros(C, dtype=np.float64)
        intercept = ym
    min_v = np.maximum(0.25 * (mad ** 2), _EPS)
    var_q = np.maximum(intercept[None, :] + inv_lq[:, None] * slope[None, :], min_v[None, :])
    return mu_r, var_q


def _build_blue_profiles(
    Xq_n: np.ndarray,
    Xr_n: np.ndarray,
    mr: np.ndarray,
    w_gene: np.ndarray,
    chr_gene_lists: list[np.ndarray],
    dip_weights: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute centered log2 Gauss-Markov BLUE chromosome ratios per cell."""
    G = Xq_n.shape[1]
    C = len(chr_gene_lists)
    W = np.zeros((G, C), dtype=np.float64)
    for ci, idx in enumerate(chr_gene_lists):
        if idx.size == 0:
            continue
        wc = w_gene[idx]
        e0 = float(np.sum(wc * mr[idx]))
        if e0 > 0.0:
            W[idx, ci] = wc / e0
    lam_q = Xq_n @ W
    lam_r = Xr_n @ W
    if dip_weights is None:
        base_q = np.maximum(np.median(lam_q, axis=1, keepdims=True), _EPS)
        base_r = np.maximum(np.median(lam_r, axis=1, keepdims=True), _EPS)
    else:
        dw = dip_weights / max(float(np.sum(dip_weights)), 1e-9)
        base_q = np.maximum((lam_q @ dw)[:, None], _EPS)
        base_r = np.maximum((lam_r @ dw)[:, None], _EPS)
    # Smooth stabilized log2 ratio centered at 0 when lam == base
    Yq = np.log2((lam_q / base_q + 0.1) / 1.1)
    Yr = np.log2((lam_r / base_r + 0.1) / 1.1)
    return Yq, Yr


def _fit_cell_mixture_em(
    Yq: np.ndarray,
    mu_r: np.ndarray,
    var_q: np.ndarray,
    adp_chr: np.ndarray | None = None,
    aalt_chr: np.ndarray | None = None,
) -> tuple[np.ndarray, float, np.ndarray, float]:
    """Deterministic 2-component cell mixture EM (comp 0 = diploid ref, comp 1 = shifted subpop).
    Uses exact Bayesian spike-and-slab shrinkage on Delta_c inside the M-step to prevent overfitting
    small subpopulations in C dimensions. Zero RNG, 100% row-permutation invariant."""
    nq, C = Yq.shape
    D = Yq - mu_r[None, :]
    inv_v = 1.0 / var_q
    ll0_cell = -0.5 * np.sum(np.log(var_q) + (D ** 2) * inv_v, axis=1)
    has_al = adp_chr is not None and aalt_chr is not None and adp_chr.shape[1] > 0
    if has_al:
        ll0_cell = ll0_cell + np.sum(adp_chr * math.log(0.5), axis=1)
    ll_null_tot = float(np.sum(ll0_cell))

    # Deterministic multi-start initializations spanning full-tumor, diluted, and single-chrom CNAs
    z_signed = D * np.sqrt(inv_v)
    mahal = np.mean(z_signed ** 2, axis=1)
    inits: list[np.ndarray] = [np.full(nq, 0.8, dtype=np.float64)]
    for q_frac in (0.75, 0.94):
        thr = float(np.quantile(mahal, q_frac))
        inits.append(np.where(mahal >= thr, 0.9, 0.05))
    chr_p95 = np.quantile(np.abs(z_signed), 0.95, axis=0)
    top_c = int(np.argmax(chr_p95))
    for sgn in (1.0, -1.0):
        sc = sgn * z_signed[:, top_c]
        thr = float(np.quantile(sc, 0.92))
        if thr > 1.5:
            inits.append(np.where(sc >= thr, 0.9, 0.05))

    tau_slab2 = _LOG2_SINGLE_GAIN ** 2
    prior_lo = math.log(0.15 / 0.85)
    best_obj = -1e30
    best_res = (np.ones(nq, dtype=np.float64), 1.0, np.zeros(C, dtype=np.float64), 0.0)

    for g_init in inits:
        gamma = g_init.copy()
        pi_c = float(np.clip(np.mean(gamma), _EPS, 1.0 - _EPS))
        delta = np.zeros(C, dtype=np.float64)
        w_c = np.zeros(C, dtype=np.float64)
        p1_al = np.full(adp_chr.shape[1], 0.5, dtype=np.float64) if has_al else np.empty(0)
        for _ in range(30):
            prec_c = gamma @ inv_v
            num_c = gamma @ (D * inv_v)
            denom_c = prec_c + 1.0 / tau_slab2
            lbf_c = 0.5 * ((num_c ** 2) / denom_c - np.log1p(prec_c * tau_slab2))
            lo_c = lbf_c + prior_lo
            w_c = np.exp(lo_c - np.logaddexp(0.0, lo_c))
            delta = w_c * (num_c / denom_c)

            if has_al:
                num_a = (gamma @ aalt_chr) + 1.0
                den_a = (gamma @ adp_chr) + 2.0
                p1_al = np.clip(num_a / den_a, _EPS, 1.0 - _EPS)

            ll1_cell = -0.5 * np.sum(np.log(var_q) + ((D - delta[None, :]) ** 2) * inv_v, axis=1)
            if has_al:
                ll1_cell = ll1_cell + np.sum(
                    aalt_chr * np.log(p1_al[None, :]) + (adp_chr - aalt_chr) * np.log1p(-p1_al[None, :]),
                    axis=1,
                )
            a0 = ll0_cell + math.log(max(1.0 - pi_c, _EPS))
            a1 = ll1_cell + math.log(max(pi_c, _EPS))
            g_new = np.exp(a1 - np.logaddexp(a0, a1))
            pi_new = float(np.clip(np.mean(g_new), _EPS, 1.0 - _EPS))
            if float(np.max(np.abs(g_new - gamma))) < 1e-5:
                gamma = g_new
                pi_c = pi_new
                break
            gamma = g_new
            pi_c = pi_new

        ll1_cell = -0.5 * np.sum(np.log(var_q) + ((D - delta[None, :]) ** 2) * inv_v, axis=1)
        if has_al:
            ll1_cell = ll1_cell + np.sum(
                aalt_chr * np.log(p1_al[None, :]) + (adp_chr - aalt_chr) * np.log1p(-p1_al[None, :]),
                axis=1,
            )
        ll_mix = float(np.sum(np.logaddexp(
            ll0_cell + math.log(max(1.0 - pi_c, _EPS)),
            ll1_cell + math.log(max(pi_c, _EPS)),
        )))
        n_eff_par = 1.0 + float(np.sum(w_c)) + (float(np.sum(np.abs(p1_al - 0.5) > 0.05)) if has_al else 0.0)
        bic_gain = 2.0 * (ll_mix - ll_null_tot) - n_eff_par * math.log(max(nq, 2))
        if bic_gain > best_obj:
            best_obj = bic_gain
            best_res = (gamma, pi_c, delta, bic_gain)

    return best_res


def _fit_bayesian_ard(
    mus: np.ndarray,
    vs: np.ndarray,
    tau0_prior_sd: float,
) -> tuple[float, float, np.ndarray, np.ndarray, float]:
    """Exact quadrature Bayesian spike-and-slab across chromosomes with Gelman Half-Normal prior
    tau0 ~ N_+(0, tau0_prior_sd^2) integrated over [0, 1.0] (no hard clamp on tau0).
    Returns (log_bf, p_h1, p_chrom, mu_centered, tau_bma)."""
    C = mus.size
    t_grid = np.concatenate([np.linspace(0.0, 0.15, 31), np.linspace(0.16, 1.0, 43)])
    dt = np.empty_like(t_grid)
    dt[0] = 0.5 * (t_grid[1] - t_grid[0])
    dt[-1] = 0.5 * (t_grid[-1] - t_grid[-2])
    dt[1:-1] = 0.5 * (t_grid[2:] - t_grid[:-2])
    log_p_t = -0.5 * ((t_grid / tau0_prior_sd) ** 2) + np.log(dt)
    log_p_t = log_p_t - float(logsumexp(log_p_t))

    # H0: All C chromosomes diploid, mu_c ~ N(m0, vs_c + tau0^2)
    v0_all = vs[None, :] + (t_grid[:, None] ** 2)
    w0_all = 1.0 / v0_all
    m0_all = np.sum(w0_all * mus[None, :], axis=1) / np.sum(w0_all, axis=1)
    ll_h0_grid = -0.5 * np.sum(
        np.log(2.0 * math.pi * v0_all) + ((mus[None, :] - m0_all[:, None]) ** 2) / v0_all,
        axis=1,
    ) + log_p_t
    log_marg_h0 = float(logsumexp(ll_h0_grid))

    # Diploid-core center initialization: tightest 40% subset survives up to 60% aneuploid genomes
    s_mus = np.sort(mus)
    k_core = max(3, int(round(0.40 * C)))
    widths = s_mus[k_core - 1 :] - s_mus[: C - k_core + 1]
    bi = int(np.argmin(widths))
    core_center = float(np.median(s_mus[bi : bi + k_core]))

    # Exact quadrature grid over (tau0, pi_cna, tau_slab)
    # Uniform Beta(1, 1) prior over pi_cna in [1/C, 1 - 1/C] (handles heavily aneuploid genomes > 55%)
    pi_grid = np.linspace(1.0 / C, 1.0 - 1.0 / C, max(3, C - 1), dtype=np.float64)
    log_p_pi = np.full(pi_grid.size, -math.log(pi_grid.size), dtype=np.float64)
    slab_grid = np.array([0.5 * _LOG2_SINGLE_GAIN, _LOG2_SINGLE_GAIN, 1.5 * _LOG2_SINGLE_GAIN], dtype=np.float64)
    log_p_slab = np.full(slab_grid.size, -math.log(slab_grid.size), dtype=np.float64)

    T, P, S = t_grid.size, pi_grid.size, slab_grid.size
    v0_m = np.broadcast_to(v0_all[:, None, None, :], (T, P, S, C)).reshape(-1, C)
    slab2_m = np.broadcast_to((slab_grid[None, None, :, None] ** 2), (T, P, S, 1)).reshape(-1, 1)
    v1_m = v0_m + slab2_m
    log_p_m = np.broadcast_to(np.log(pi_grid)[None, :, None, None], (T, P, S, 1)).reshape(-1, 1)
    log_1mp_m = np.broadcast_to(np.log(1.0 - pi_grid)[None, :, None, None], (T, P, S, 1)).reshape(-1, 1)
    log_prior_m = (
        log_p_t[:, None, None] + log_p_pi[None, :, None] + log_p_slab[None, None, :]
    ).reshape(-1)
    tau_m = np.broadcast_to(t_grid[:, None, None], (T, P, S)).reshape(-1)

    log_2pi_v0 = np.log(2.0 * math.pi * v0_m)
    log_2pi_v1 = np.log(2.0 * math.pi * v1_m)
    inv_v0_m = 1.0 / v0_m
    inv_v1_m = 1.0 / v1_m

    dc = np.full((v0_m.shape[0], 1), core_center, dtype=np.float64)
    for _ in range(3):
        mc = mus[None, :] - dc
        ll0 = -0.5 * (log_2pi_v0 + (mc ** 2) * inv_v0_m) + log_1mp_m
        ll1 = -0.5 * (log_2pi_v1 + (mc ** 2) * inv_v1_m) + log_p_m
        r = np.exp(ll1 - np.logaddexp(ll0, ll1))
        w_dip = np.maximum(1.0 - r, _EPS) * inv_v0_m
        dc = np.sum(w_dip * mus[None, :], axis=1, keepdims=True) / np.sum(w_dip, axis=1, keepdims=True)

    mc = mus[None, :] - dc
    ll0 = -0.5 * (log_2pi_v0 + (mc ** 2) * inv_v0_m) + log_1mp_m
    ll1 = -0.5 * (log_2pi_v1 + (mc ** 2) * inv_v1_m) + log_p_m
    log_mix = np.logaddexp(ll0, ll1)
    r_m = np.exp(ll1 - log_mix)
    log_joints = np.sum(log_mix, axis=1) + log_prior_m
    log_marg_h1 = float(logsumexp(log_joints))
    post_w = np.exp(log_joints - log_marg_h1)

    r_h1 = post_w @ r_m
    mc_bma = post_w @ mc
    tau_bma = float(post_w @ tau_m)

    log_bf = log_marg_h1 - log_marg_h0
    lo = log_bf + math.log(0.1 / 0.9)
    p_h1 = float(np.exp(lo - np.logaddexp(0.0, lo)))
    p_chrom = p_h1 * r_h1
    return log_bf, p_h1, p_chrom, mc_bma, tau_bma


def call_sc_cnv(
    X_query: np.ndarray,
    X_ref: np.ndarray,
    gene_chr: np.ndarray,
    gene_pos: np.ndarray,
    *,
    allele_chr: np.ndarray | None = None,
    allele_dp: np.ndarray | None = None,
    allele_alt: np.ndarray | None = None,
    ref_clusters: np.ndarray | None = None,
    threads: int = 1,
) -> dict[str, Any]:
    """Infer chromosome-level and per-cell CNVs via BLUE cell-mixture EM + cross-fitted Bayesian ARD."""
    del threads
    Xq = np.asarray(X_query, dtype=np.float64)
    Xr = np.asarray(X_ref, dtype=np.float64)
    gchr = np.asarray(gene_chr, dtype=str).ravel()
    gpos = np.asarray(gene_pos, dtype=np.float64).ravel()
    if not (np.all(np.isfinite(Xq)) and np.all(np.isfinite(Xr)) and np.all(np.isfinite(gpos))):
        raise ValueError("Non-finite value (NaN/Inf) in call_sc_cnv input arrays")
    if np.any(Xq < 0.0) or np.any(Xr < 0.0):
        raise ValueError("Negative count value in X_query or X_ref")
    nq, G = Xq.shape
    nr = Xr.shape[0]
    if nq == 0 or nr == 0 or G == 0:
        return {
            "calls": [],
            "cell_aneuploid": np.zeros(nq, dtype=bool),
            "cell_posterior": np.zeros(nq, dtype=np.float64),
            "chrom_scores": {},
            "diagnostics": {"converged": True, "nan_count": 0, "inf_count": 0, "cap_hit": False, "warnings": ["empty_input"]},
        }

    # Diagnostic warning only; identical unified math runs across all non-negative inputs
    warnings_list: list[str] = []
    if np.any(np.abs(Xq - np.round(Xq)) > _EPS) or np.any(np.abs(Xr - np.round(Xr)) > _EPS):
        warnings_list.append("non_integer_input")
    elif float(max(Xq.max(), Xr.max())) <= 1.0:
        warnings_list.append("binary_input")

    # Strictly cell-permutation-invariant library-size normalization
    lq_raw = np.maximum(Xq.sum(axis=1), 1.0)
    lr_raw = np.maximum(Xr.sum(axis=1), 1.0)
    Xq_n = (Xq / lq_raw[:, None]) * 1e4
    Xr_n = (Xr / lr_raw[:, None]) * 1e4
    mq_bulk = Xq_n.mean(axis=0)
    mr = Xr_n.mean(axis=0)
    vr = Xr_n.var(axis=0)
    vq = Xq_n.var(axis=0)

    keep = (mr > 0.1) & (mq_bulk > 0.1) & np.isfinite(mr) & np.isfinite(mq_bulk)
    if int(keep.sum()) < 200:
        keep = ((mr > 0.02) | (mq_bulk > 0.02)) & np.isfinite(mr) & np.isfinite(mq_bulk)

    # Optional reference-cluster variance downweighting of highly lineage-specific genes
    gene_extra_var = np.zeros(G, dtype=np.float64)
    if ref_clusters is not None:
        rc = np.asarray(ref_clusters).ravel()
        uniq_c = np.unique(rc)
        if uniq_c.size >= 2:
            c_means = []
            for uc in uniq_c:
                mk = rc == uc
                if int(mk.sum()) >= 5:
                    c_means.append(np.log2(Xr_n[mk].mean(axis=0) + 0.1))
            if len(c_means) >= 2:
                gene_extra_var = np.var(np.vstack(c_means), axis=0)

    chroms = sorted(set(gchr.tolist()), key=_chrom_sort_key)
    if allele_chr is not None:
        achr = np.asarray(allele_chr, dtype=str).ravel()
        adp = np.asarray(allele_dp, dtype=np.float64) if allele_dp is not None else None
        aalt = np.asarray(allele_alt, dtype=np.float64) if allele_alt is not None else None
        if (adp is not None and not np.all(np.isfinite(adp))) or (aalt is not None and not np.all(np.isfinite(aalt))):
            raise ValueError("Non-finite value (NaN/Inf) in allele_dp or allele_alt")
        if (adp is not None and np.any(adp < 0.0)) or (aalt is not None and np.any(aalt < 0.0)):
            raise ValueError("Negative count value in allele_dp or allele_alt")
        if adp is not None and aalt is not None and np.any(aalt > adp):
            raise ValueError("allele_alt exceeds allele_dp")
        for c in set(achr.tolist()):
            if c not in chroms:
                chroms.append(c)
        chroms.sort(key=_chrom_sort_key)
    else:
        achr, adp, aalt = None, None, None

    # Sort genes per chromosome strictly by (gene_pos, mr, mq_bulk) -> 100% column-permutation invariant
    chr_gene_idx: dict[str, np.ndarray] = {}
    chr_even_idx: dict[str, np.ndarray] = {}
    chr_odd_idx: dict[str, np.ndarray] = {}
    expr_chroms: list[str] = []
    for ch in chroms:
        idx = np.where((gchr == ch) & keep)[0]
        if idx.size > 0:
            ord_g = np.lexsort((mq_bulk[idx], mr[idx], gpos[idx]))
            idx = idx[ord_g]
        chr_gene_idx[ch] = idx
        chr_even_idx[ch] = idx[0::2]
        chr_odd_idx[ch] = idx[1::2]
        if idx.size >= 10:
            expr_chroms.append(ch)

    # Stage 1: Gauss-Markov BLUE gene weights for per-cell chromosome ratio estimation
    med_scale = float(np.median(1e4 / lr_raw))
    v_floor = np.maximum(med_scale * mr, _EPS)
    w_blue = np.where(keep, mr / (0.5 * (vr + vq) + v_floor + gene_extra_var * (mr ** 2)), 0.0)

    # Aggregate phased allele counts per chromosome for cell EM if provided
    adp_chr = None
    aalt_chr = None
    if achr is not None and adp is not None and aalt is not None and adp.size > 0:
        adp_l, aalt_l = [], []
        for ch in chroms:
            mk = achr == ch
            if int(mk.sum()) >= 5 and float(adp[:, mk].sum()) >= 50.0:
                d_c = adp[:, mk].sum(axis=1)
                k_c = np.clip(aalt[:, mk].sum(axis=1), 0.0, d_c)
                adp_l.append(d_c)
                aalt_l.append(k_c)
        if adp_l:
            adp_chr = np.column_stack(adp_l)
            aalt_chr = np.column_stack(aalt_l)

    # Stage 2: Even/Odd Cross-Fitted Cell Mixture EM (eliminates dilution and double-dipping)
    gamma_even = np.ones(nq, dtype=np.float64)
    gamma_odd = np.ones(nq, dtype=np.float64)
    gamma_full = np.ones(nq, dtype=np.float64)
    inv_lr = 1.0 / lr_raw
    inv_lq = 1.0 / lq_raw
    if len(expr_chroms) >= 4 and nq >= 10:
        even_lists = [chr_even_idx[ch] for ch in expr_chroms]
        odd_lists = [chr_odd_idx[ch] for ch in expr_chroms]
        full_lists = [chr_gene_idx[ch] for ch in expr_chroms]

        Yq_e, Yr_e = _build_blue_profiles(Xq_n, Xr_n, mr, w_blue, even_lists)
        mu_re, var_qe = _fit_hetero_var(Yr_e, inv_lr, inv_lq)
        ge, _, _, bic_e = _fit_cell_mixture_em(Yq_e, mu_re, var_qe, adp_chr, aalt_chr)
        if float(np.sum(ge)) >= 3.0 and bic_e > 0.0:
            gamma_even = ge

        Yq_o, Yr_o = _build_blue_profiles(Xq_n, Xr_n, mr, w_blue, odd_lists)
        mu_ro, var_qo = _fit_hetero_var(Yr_o, inv_lr, inv_lq)
        go, _, _, bic_o = _fit_cell_mixture_em(Yq_o, mu_ro, var_qo, adp_chr, aalt_chr)
        if float(np.sum(go)) >= 3.0 and bic_o > 0.0:
            gamma_odd = go

        Yq_f, Yr_f = _build_blue_profiles(Xq_n, Xr_n, mr, w_blue, full_lists)
        mu_rf, var_qf = _fit_hetero_var(Yr_f, inv_lr, inv_lq)
        gf, _, _, bic_f = _fit_cell_mixture_em(Yq_f, mu_rf, var_qf, adp_chr, aalt_chr)
        if float(np.sum(gf)) >= 3.0 and bic_f > 0.0:
            gamma_full = gf

    # Cross-fitted subpopulation gene means (odd genes weighted by even-fit cells, and vice versa)
    w_e_norm = gamma_even / max(float(np.sum(gamma_even)), 1e-9)
    w_o_norm = gamma_odd / max(float(np.sum(gamma_odd)), 1e-9)
    mq_for_odd = w_e_norm @ Xq_n
    mq_for_even = w_o_norm @ Xq_n

    pseudo = 0.1
    lfc_xfit = np.zeros(G, dtype=np.float64)
    for ch in expr_chroms:
        ie = chr_even_idx[ch]
        io = chr_odd_idx[ch]
        lfc_xfit[ie] = np.log2((mq_for_even[ie] + pseudo) / (mr[ie] + pseudo))
        lfc_xfit[io] = np.log2((mq_for_odd[io] + pseudo) / (mr[io] + pseudo))

    chr_mads: list[float] = []
    chr_meds: list[float] = []
    for ch in expr_chroms:
        idx = chr_gene_idx[ch]
        if idx.size >= 15:
            v = lfc_xfit[idx]
            med = float(np.median(v))
            mad = float(np.median(np.abs(v - med))) * 1.4826022185076024
            chr_meds.append(med)
            if mad > _EPS:
                chr_mads.append(mad)

    sigma_gene = float(np.median(chr_mads)) if chr_mads else 0.25
    sigma_gene = max(sigma_gene, 0.05)
    base_med = float(np.median(chr_meds)) if chr_meds else 0.0
    lfc_c = lfc_xfit - base_med

    # Variational Student-t location EM per chromosome (downweights focal lineage DE bursts)
    mu_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    var_map: dict[str, float] = {ch: 1.0 for ch in chroms}
    for ch in expr_chroms:
        idx = chr_gene_idx[ch]
        mu_c, var_c, u_c = _student_t_loc_em(lfc_c[idx], sigma_gene, nu=3.0)
        if ref_clusters is not None:
            u_c = u_c * (sigma_gene ** 2) / (sigma_gene ** 2 + gene_extra_var[idx])
            usum = max(float(np.sum(u_c)), 1e-9)
            mu_c = float(np.sum(u_c * lfc_c[idx]) / usum)
            var_c = (sigma_gene ** 2) / max(usum, 1.0)
        mu_map[ch] = mu_c
        var_map[ch] = var_c

    # Stage 3: Exact Quadrature Bayesian Spike-and-Slab ARD across chromosomes
    post_expr_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    stat_expr_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    p_h1_expr = 0.0
    tau_bma = 0.0
    log_bf_expr = 0.0
    if len(expr_chroms) >= 4:
        mus = np.array([mu_map[c] for c in expr_chroms], dtype=np.float64)
        vs = np.array([var_map[c] for c in expr_chroms], dtype=np.float64)
        log_bf_expr, p_h1_expr, p_chr, mc_bma, tau_bma = _fit_bayesian_ard(mus, vs, tau0_prior_sd=max(float(np.median(np.sqrt(vs))), _EPS))
        se_final = np.sqrt(vs + tau_bma ** 2)
        for i, ch in enumerate(expr_chroms):
            mu_map[ch] = float(mc_bma[i])
            stat_expr_map[ch] = float(mc_bma[i] / se_final[i])
            post_expr_map[ch] = float(p_chr[i])

    # Phased allele Beta-Binomial model (weighted by gamma_full so diluted CN-LOH is un-diluted)
    baf_dev_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    post_al_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    al_p_hat_map: dict[str, float] = {ch: 0.5 for ch in chroms}
    if achr is not None and adp is not None and aalt is not None and adp.size > 0:
        gw = gamma_full if float(np.sum(gamma_full)) >= 3.0 else np.ones(nq, dtype=np.float64)
        snp_dp_tot = gw @ adp
        snp_alt_tot = gw @ aalt
        rho_al_list: list[float] = []
        for ch in chroms:
            mk = (achr == ch) & (snp_dp_tot >= 10)
            if int(mk.sum()) < 10:
                continue
            d = snp_dp_tot[mk]
            k = np.clip(snp_alt_tot[mk], 0.0, d)
            pm = float(np.clip(k.sum() / d.sum(), 0.05, 0.95))
            f = k / d
            obs_v = float(np.mean((f - pm) ** 2))
            exp_v = pm * (1.0 - pm) * float(np.mean(1.0 / d))
            rho_al_list.append((obs_v - exp_v) / max(_EPS, pm * (1.0 - pm)))
        med_ra = float(np.median(rho_al_list)) if rho_al_list else 0.0
        kap_sc = 1e5 if med_ra <= 1e-3 else float(np.clip((1.0 - min(med_ra, 0.2)) / min(med_ra, 0.2), 20.0, 1e5))
        p_al_grid = np.linspace(0.05, 0.95, 37)
        for ch in chroms:
            mk = (achr == ch) & (snp_dp_tot > 0)
            if int(mk.sum()) < 5:
                continue
            d = snp_dp_tot[mk]
            k = np.clip(snp_alt_tot[mk], 0.0, d)
            if float(d.sum()) < 50.0:
                continue
            phat = float(k.sum() / d.sum())
            al_p_hat_map[ch] = phat
            baf_dev_map[ch] = abs(phat - 0.5)
            ll0 = _log_betabinom_vec(k, d, 0.5 * kap_sc, 0.5 * kap_sc)
            lls = np.array([_log_betabinom_vec(k, d, p * kap_sc, (1.0 - p) * kap_sc) for p in p_al_grid], dtype=np.float64)
            ll1 = float(logsumexp(lls) - math.log(len(p_al_grid)))
            lbf = ll1 - ll0
            lo = lbf + math.log(0.05 / 0.95)
            post_al_map[ch] = float(np.exp(lo - np.logaddexp(0.0, lo)))

    # Jointly classify chromosomes (Bayes MAP posterior >= 0.50 on marginalized event posteriors)
    raw_calls: list[dict[str, Any]] = []
    chrom_scores: dict[str, dict[str, Any]] = {}
    p_no_al = 1.0
    for ch in chroms:
        pe = post_expr_map[ch]
        pa = post_al_map[ch]
        mu = mu_map[ch]
        bd = baf_dev_map[ch]
        p_joint = 1.0 - (1.0 - pe) * (1.0 - pa)
        p_no_al *= (1.0 - pa)
        call_type = "diploid"
        if pe >= 0.50 and abs(mu) >= 0.08:
            call_type = "gain" if mu > 0.0 else "loss"
        elif pa >= 0.50 and bd >= 0.04:
            call_type = "cnloh"
        chrom_scores[ch] = {
            "log2_fc": round(float(mu), 5),
            "baf_dev": round(float(bd), 5),
            "stat": round(float(stat_expr_map[ch]), 4),
            "posterior": round(float(p_joint), 6),
            "call": call_type,
        }
        if call_type != "diploid":
            raw_calls.append({
                "chrom": ch,
                "type": call_type,
                "state": [2, 1] if call_type == "gain" else ([1, 0] if call_type == "loss" else [2, 0]),
                "log2_fc": float(mu),
                "baf_dev": float(bd),
                "posterior": float(p_joint),
                "cell_fraction": 0.0,
            })

    # Sample-level probability of any CNA (independent-channel union of expression H1 and allele channels)
    p_any_cna = 1.0 - (1.0 - p_h1_expr) * p_no_al

    if not expr_chroms and p_no_al > 1.0 - _EPS:
        return {
            "calls": raw_calls,
            "cell_aneuploid": np.zeros(nq, dtype=bool),
            "cell_posterior": np.zeros(nq, dtype=np.float64),
            "chrom_scores": chrom_scores,
            "diagnostics": {
                "converged": True, "nan_count": 0, "inf_count": 0, "cap_hit": False,
                "warnings": warnings_list, "sigma_gene": round(sigma_gene, 4),
            },
        }

    # Stage 4: Unified BLUE Heteroscedastic + Allele Per-Cell EM Soft-Marginalized over Event Posteriors
    pe_arr = np.array([post_expr_map[ch] for ch in expr_chroms], dtype=np.float64)
    full_lists = [chr_gene_idx[ch] for ch in expr_chroms]
    dip_w = np.maximum(1.0 - pe_arr, _EPS)
    Yq_s4, Yr_s4 = _build_blue_profiles(Xq_n, Xr_n, mr, w_blue, full_lists, dip_weights=dip_w)
    mu_r4, var_q4 = _fit_hetero_var(Yr_s4, inv_lr, inv_lq)
    D4 = Yq_s4 - mu_r4[None, :]
    inv_v0_4 = 1.0 / var_q4

    obs_adp, obs_aalt, pa_vec, p1_init, al_chrs_used = [], [], [], [], []
    if achr is not None and adp is not None and aalt is not None:
        for ch in chroms:
            pa = post_al_map[ch]
            if pa > _EPS:
                mk = achr == ch
                if int(mk.sum()) > 0:
                    d_c = adp[:, mk].sum(axis=1)
                    k_c = np.clip(aalt[:, mk].sum(axis=1), 0.0, d_c)
                    obs_adp.append(d_c)
                    obs_aalt.append(k_c)
                    pa_vec.append(pa)
                    al_chrs_used.append(ch)
                    p1_init.append(float(np.clip(al_p_hat_map[ch], _EPS, 1.0 - _EPS)))
    adp_arr = np.vstack(obs_adp) if obs_adp else np.empty((0, nq))
    aalt_arr = np.vstack(obs_aalt) if obs_aalt else np.empty((0, nq))
    pa_arr = np.array(pa_vec, dtype=np.float64)
    p1 = np.array(p1_init, dtype=np.float64)

    resp = np.clip(gamma_full.copy(), _EPS, 1.0 - _EPS)
    pi_a = float(np.clip(resp.mean(), _EPS, 1.0 - _EPS))
    delta = np.array([mu_map[ch] for ch in expr_chroms], dtype=np.float64)
    var1 = var_q4.copy()
    conv_em = False
    for _ in range(50):
        ll0 = np.full(nq, math.log(max(1.0 - pi_a, _EPS)), dtype=np.float64)
        ll1 = np.full(nq, math.log(max(pi_a, _EPS)), dtype=np.float64)
        if expr_chroms:
            ll0 += -0.5 * np.sum(pe_arr[None, :] * (np.log(var_q4) + (D4 ** 2) * inv_v0_4), axis=1)
            ll1 += -0.5 * np.sum(pe_arr[None, :] * (np.log(var1) + ((D4 - delta[None, :]) ** 2) / var1), axis=1)
        for ci in range(len(al_chrs_used)):
            w_ev = pa_arr[ci]
            d_c = adp_arr[ci]
            k_c = aalt_arr[ci]
            ll0 += w_ev * (d_c * math.log(0.5))
            pc = float(np.clip(p1[ci], _EPS, 1.0 - _EPS))
            ll1 += w_ev * (k_c * math.log(pc) + (d_c - k_c) * math.log1p(-pc))
        r_new = np.exp(ll1 - np.logaddexp(ll0, ll1))
        pi_new = float(np.clip(r_new.mean(), _EPS, 1.0 - _EPS))
        if expr_chroms:
            inv_v1 = 1.0 / var1
            prec = r_new @ inv_v1
            num = r_new @ (D4 * inv_v1)
            delta = num / np.maximum(prec, _EPS)
            n_r = float(np.sum(r_new))
            res2 = (r_new @ ((D4 - delta[None, :]) ** 2 - var_q4)) / (n_r + 2.0)
            extra = np.maximum(0.0, res2)
            var1 = var_q4 + extra[None, :]
        for ci in range(len(al_chrs_used)):
            num_a = float(np.sum(r_new * aalt_arr[ci])) + 0.5
            den_a = float(np.sum(r_new * adp_arr[ci])) + 1.0
            p1[ci] = float(np.clip(num_a / den_a, _EPS, 1.0 - _EPS))
        if float(np.max(np.abs(r_new - resp))) < 1e-5:
            resp = r_new
            pi_a = pi_new
            conv_em = True
            break
        resp = r_new
        pi_a = pi_new

    # Exact marginalization over sample-level aneuploidy posterior P(any CNA | data)
    cell_post = p_any_cna * resp

    lam_by_chr = {ch: float(2.0 ** mu_map[ch]) for ch in expr_chroms}
    p1_by_chr = {ch: max(float(p1[i]), 1.0 - float(p1[i])) for i, ch in enumerate(al_chrs_used)}
    for c in raw_calls:
        ch = c["chrom"]
        c["cell_fraction"] = round(float(pi_a), 4)
        c["log2_fc"] = round(float(c["log2_fc"]), 5)
        c["baf_dev"] = round(float(c["baf_dev"]), 5)
        c["posterior"] = round(float(c["posterior"]), 6)
        c["state"] = _choose_cn_state(lam_by_chr.get(ch, 1.0), p1_by_chr.get(ch), c["type"])

    return {
        "calls": raw_calls,
        "cell_aneuploid": (cell_post >= 0.5).astype(bool),
        "cell_posterior": cell_post.astype(np.float64),
        "chrom_scores": chrom_scores,
        "diagnostics": {
            "converged": bool(conv_em),
            "nan_count": 0,
            "inf_count": 0,
            "cap_hit": bool(not conv_em),
            "warnings": warnings_list,
            "sigma_gene": round(sigma_gene, 4),
            "p_any_cna": round(float(p_any_cna), 6),
            "log_bf_expr": round(float(log_bf_expr), 4),
        },
    }
