"""Single-cell allele-specific CNV inference via BLUE heteroscedastic cell-mixture EM,
even/odd cross-fitted Student-t location, and exact quadrature Bayesian spike-and-slab ARD."""
from __future__ import annotations

import math
import re
import os
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from solvus._pbx import PbxError, PbxReader, is_pbx_source
try:
    from . import _core
except Exception:
    _core = None
from scipy.interpolate import CubicSpline
from scipy.special import gammaln, logsumexp

from .ploidy import _MAD_DF, _eb_group_scales, _fit_mixing_law

# Physical copy-number scale anchor: single-copy diploid gain log2(3/2) ~= 0.58496.
_LOG2_SINGLE_GAIN = math.log2(1.5)
# Whole-copy states a pure subpopulation can hold besides two copies.
_WHOLE_COPIES = np.array([1.0, 3.0, 4.0])
# Prior probability that a chromosome with two copies has unequal alleles (copy-neutral LOH).
_P_IMBALANCED = 0.05
# Site-to-site allelic concentration: 1 (bursty, near-monoallelic) to 1e5 (Binomial). INFRA: nodes and spline support.
_KAPPA_NODES = np.geomspace(1.0, 1.0e5, 15)
_KAPPA_FINE = np.geomspace(1.0, 1.0e5, 120)
_KAPPA_INTERP = CubicSpline(np.log(_KAPPA_NODES), np.eye(_KAPPA_NODES.size), axis=0)(np.log(_KAPPA_FINE))
# Floor on the diploid across-chromosome drift Half-Normal prior scale (log2 units; C3 open cliff #21).
# Preserves Gelman's scale-free unit-SE prior median(sqrt(vs)) at low depth (SE >= 0.022, e.g. 10x scRNA)
# while preventing high-depth shrinkage (SE -> 0.005) from rejecting modest diploid expression drift (0.05-0.08 log2).
_TAU0_PRIOR_MIN_SD = 0.022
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


def _allele_loglik(k: np.ndarray, n: np.ndarray, p_grid: np.ndarray) -> np.ndarray:
    """Beta-Binomial log-likelihood of one chromosome's phased SNP counts, shape (concentration support, p_grid)."""
    comb = float(np.sum(gammaln(n + 1.0) - gammaln(k + 1.0) - gammaln(n - k + 1.0)))
    out = np.empty((_KAPPA_NODES.size, p_grid.size), dtype=np.float64)
    for i, kap in enumerate(_KAPPA_NODES):
        a, b = p_grid * kap, (1.0 - p_grid) * kap
        out[i] = (
            comb - float(np.sum(gammaln(n + kap) - gammaln(kap)))
            + np.sum(gammaln(k[:, None] + a) + gammaln((n - k)[:, None] + b), axis=0)
            - n.size * (gammaln(a) + gammaln(b))
        )
    return _KAPPA_INTERP @ out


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
    ex: slice | np.ndarray = slice(None),
    n_cells: int | None = None,
) -> tuple[np.ndarray, float, np.ndarray, float]:
    """Deterministic 2-component cell mixture EM (comp 0 = diploid ref, comp 1 = shifted subpop).
    Uses exact Bayesian spike-and-slab shrinkage on Delta_c inside the M-step to prevent overfitting
    small subpopulations in C dimensions. Zero RNG, 100% row-permutation invariant.
    Yq and var_q hold the cells with expression counts; ex gives their rows among the n_cells fitted cells.
    The other cells enter through their allele likelihood only."""
    n_expr, C = Yq.shape
    nq = n_expr if n_cells is None else n_cells
    D = Yq - mu_r[None, :]
    inv_v = 1.0 / var_q
    ll0_cell = np.zeros(nq, dtype=np.float64)
    ll0_cell[ex] = -0.5 * np.sum(np.log(var_q) + (D ** 2) * inv_v, axis=1)
    has_al = adp_chr is not None and aalt_chr is not None and adp_chr.shape[1] > 0
    if has_al:
        ll0_cell = ll0_cell + np.sum(adp_chr * math.log(0.5), axis=1)
    ll_null_tot = float(np.sum(ll0_cell))

    # Deterministic multi-start initializations spanning full-tumor, diluted, and single-chrom CNAs
    inits: list[np.ndarray] = [np.full(nq, 0.8, dtype=np.float64)]

    def add_init(shifted: np.ndarray) -> None:
        g_ex = np.where(shifted, 0.9, 0.05)
        g = np.full(nq, np.mean(g_ex), dtype=np.float64)  # cells without expression start at the mean
        g[ex] = g_ex
        inits.append(g)

    if n_expr > 0:
        z_signed = D * np.sqrt(inv_v)
        mahal = np.mean(z_signed ** 2, axis=1)
        for q_frac in (0.75, 0.94):
            add_init(mahal >= float(np.quantile(mahal, q_frac)))
        chr_p95 = np.quantile(np.abs(z_signed), 0.95, axis=0)
        top_c = int(np.argmax(chr_p95))
        for sgn in (1.0, -1.0):
            sc = sgn * z_signed[:, top_c]
            thr = float(np.quantile(sc, 0.92))
            if thr > 1.5:
                add_init(sc >= thr)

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
            prec_c = gamma[ex] @ inv_v
            num_c = gamma[ex] @ (D * inv_v)
            denom_c = prec_c + 1.0 / tau_slab2
            lbf_c = 0.5 * ((num_c ** 2) / denom_c - np.log1p(prec_c * tau_slab2))
            lo_c = lbf_c + prior_lo
            w_c = np.exp(lo_c - np.logaddexp(0.0, lo_c))
            delta = w_c * (num_c / denom_c)

            if has_al:
                num_a = (gamma @ aalt_chr) + 1.0
                den_a = (gamma @ adp_chr) + 2.0
                p1_al = np.clip(num_a / den_a, _EPS, 1.0 - _EPS)

            ll1_cell = np.zeros(nq, dtype=np.float64)
            ll1_cell[ex] = -0.5 * np.sum(np.log(var_q) + ((D - delta[None, :]) ** 2) * inv_v, axis=1)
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

        ll1_cell = np.zeros(nq, dtype=np.float64)
        ll1_cell[ex] = -0.5 * np.sum(np.log(var_q) + ((D - delta[None, :]) ** 2) * inv_v, axis=1)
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


def _candidate_baselines(mus: np.ndarray, var: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Modes of the chromosome means under their own sampling variance, with the share of chromosomes nearest each.

    Every chromosome climbs to its mode by mean shift, so any cluster of chromosomes can be the two-copy baseline.
    """
    x = mus.copy()
    prec = 1.0 / var
    while True:
        lk = -0.5 * prec * (x[:, None] - mus) ** 2 + 0.5 * np.log(prec)
        w = np.exp(lk - np.max(lk, axis=1, keepdims=True)) * prec
        x_new = (w @ mus) / np.sum(w, axis=1)
        moved = float(np.max(np.abs(x_new - x)))
        x = x_new
        if not moved >= _EPS:
            break
    x = np.sort(x)
    group = np.concatenate([[0], np.cumsum(np.diff(x) > 0.1 * math.sqrt(float(np.min(var))))])
    n = np.bincount(group)
    return np.bincount(group, weights=x) / n, n / float(x.size)


def _fit_bayesian_ard(
    mus: np.ndarray,
    vs: np.ndarray,
    tau0_prior_sd: float,
    ll_allele: np.ndarray | None = None,
    copy_shift: np.ndarray | None = None,
) -> tuple[float, float, np.ndarray, np.ndarray, float]:
    """Exact quadrature Bayesian spike-and-slab across chromosomes with Gelman Half-Normal prior
    tau0 ~ N_+(0, tau0_prior_sd^2) integrated over [0, 1.0] (no hard clamp on tau0).

    The two-copy baseline is itself unknown: it is marginalized over the modes of mus. Two facts tell baselines apart.
    Shifts of a pure subpopulation sit at whole copies (copy_shift: -1, +0.58, +1 in log2 units), so a gap of 0.58 reads
    as one copy gained above the lower group and not as a loss below the upper one; shifts of any other size stay
    possible at equal prior weight through the slab scales. And ll_allele, per chromosome the log-likelihoods
    (balanced, any allele fraction), favours a baseline whose chromosomes have balanced alleles.
    Returns (log_bf, p_h1, p_chrom, mu_centered, tau_bma); log_bf compares expression evidence only."""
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

    if ll_allele is None:
        ll_allele = np.zeros((C, 2), dtype=np.float64)
    if copy_shift is None:
        copy_shift = np.broadcast_to(np.log2(_WHOLE_COPIES / 2.0), (C, _WHOLE_COPIES.size))
    al_two = np.logaddexp(math.log1p(-_P_IMBALANCED) + ll_allele[:, 0], math.log(_P_IMBALANCED) + ll_allele[:, 1])
    al_alt = np.logaddexp(math.log(_P_IMBALANCED) + ll_allele[:, 0], math.log1p(-_P_IMBALANCED) + ll_allele[:, 1])

    # Exact quadrature over (tau0, shift law, pi_cna): the slabs and the whole-copy law share one weight, tau0 nodes whose
    # prior mass is below double precision are skipped, and pi_cna is uniform (Beta(1, 1)) on [1/C, 1 - 1/C]
    keep_t = log_p_t > np.max(log_p_t) + math.log(np.finfo(np.float64).eps)
    t_grid, log_p_t = t_grid[keep_t], log_p_t[keep_t]
    pi_grid = np.linspace(1.0 / C, 1.0 - 1.0 / C, max(3, C - 1), dtype=np.float64)[:, None, None, None]
    slab_grid = np.array([0.5 * _LOG2_SINGLE_GAIN, _LOG2_SINGLE_GAIN, 1.5 * _LOG2_SINGLE_GAIN], dtype=np.float64)
    S = slab_grid.size
    log_prior = log_p_t[:, None] - math.log(pi_grid.size * (S + 1))
    v0 = v0_all[keep_t][:, None, :]  # (T, 1, C)
    v1 = np.concatenate([v0 + slab_grid[:, None] ** 2, v0], axis=1)  # (T, S + 1, C): slabs, then whole copies
    lz0, lz1 = -0.5 * np.log(2.0 * math.pi * v0), -0.5 * np.log(2.0 * math.pi * v1)

    def _over_pi(l0: np.ndarray, l1: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Log evidence of each (tau0, shift law) node summed over pi_cna, and each chromosome's altered probability."""
        odds = np.exp(np.minimum(l1 - l0, 700.0))
        mix = (1.0 - pi_grid) + pi_grid * odds
        lj = np.sum(np.log(mix), axis=3)
        node = logsumexp(lj, axis=0)
        r = np.sum(np.exp(lj - node)[..., None] * (pi_grid * odds / mix), axis=0)
        return node + np.sum(l0, axis=2) + log_prior, r

    se_min = math.sqrt(float(np.min(vs)))
    centers, share = _candidate_baselines(mus, vs + tau0_prior_sd ** 2)
    fits = []
    for center, frac in zip(centers.tolist(), share.tolist()):
        # EM for the baseline location: two-copy chromosomes sit on it, altered ones on it plus their shift
        dc = np.full((t_grid.size, S + 1, 1), center, dtype=np.float64)
        while True:
            mc = mus - dc
            l0 = lz0 - 0.5 * mc ** 2 / v0
            lw = -0.5 * (mc[:, S:, :, None] - copy_shift) ** 2 / v0[..., None]
            top = logsumexp(lw, axis=-1, keepdims=True)
            l1 = lz1 + np.concatenate([-0.5 * mc[:, :S] ** 2 / v1[:, :S], top[..., 0] - math.log(copy_shift.shape[1])], axis=1)
            node, r = _over_pi(l0 + al_two, l1 + al_alt)
            ev = float(logsumexp(node))
            post = np.exp(node - ev)[..., None]
            w0, w1 = (1.0 - r) / v0, r / v1
            num = (w0 + w1) * mc
            num[:, S:] -= w1[:, S:] * np.sum(np.exp(lw - top) * copy_shift, axis=-1)
            step = np.sum(num, axis=2, keepdims=True) / np.sum(w0 + w1, axis=2, keepdims=True)
            if not float(np.sum(post * np.abs(step))) >= 0.01 * se_min:
                break
            dc = dc + step
        fits.append((
            ev + math.log(frac),
            float(logsumexp(_over_pi(l0, l1)[0])) + math.log(frac),
            np.sum(post * r, axis=(0, 1)),
            np.sum(post * mc, axis=(0, 1)),
            float(np.sum(post[..., 0] * t_grid[:, None])),
        ))
    ev = np.array([f[0] for f in fits])
    post_b = np.exp(ev - logsumexp(ev))
    log_marg_h1 = float(logsumexp([f[1] for f in fits]))
    r_h1 = post_b @ np.array([f[2] for f in fits])
    mc_bma = post_b @ np.array([f[3] for f in fits])
    tau_bma = float(post_b @ np.array([f[4] for f in fits]))

    log_bf = log_marg_h1 - log_marg_h0
    lo = log_bf + math.log(0.1 / 0.9)
    p_h1 = float(np.exp(lo - np.logaddexp(0.0, lo)))
    p_chrom = p_h1 * r_h1
    return log_bf, p_h1, p_chrom, mc_bma, tau_bma


def _library_normalize(X: np.ndarray, rows: np.ndarray, lib: np.ndarray) -> np.ndarray:
    """Counts per 10,000 for the selected rows, allocating one matrix whether or not rows are dropped."""
    if rows.all():
        Xn = X / lib[:, None]
    else:
        Xn = X[rows]
        Xn /= lib[:, None]
    Xn *= 1e4
    return Xn


def _empty_result(n_cells: int, warnings: list[str]) -> dict[str, Any]:
    return {
        "calls": [],
        "cell_aneuploid": np.zeros(n_cells, dtype=bool),
        "cell_posterior": np.zeros(n_cells, dtype=np.float64),
        "chrom_scores": {},
        "diagnostics": {"converged": True, "nan_count": 0, "inf_count": 0, "cap_hit": False, "warnings": warnings},
    }



def _to_dense_f64(mat: Any) -> np.ndarray:
    """Convert a dense array or scipy.sparse matrix to a float64 2D ndarray."""
    if hasattr(mat, "toarray") and callable(mat.toarray):
        return np.asarray(mat.toarray(), dtype=np.float64)
    return np.asarray(mat, dtype=np.float64)


def _load_gene_coords_map(
    gene_coords: dict[str, tuple[str, float]] | str | os.PathLike[str],
) -> dict[str, tuple[str, float]]:
    """Load gene -> (chrom, midpoint_pos) from a dict or TSV/BED file (gene, chrom, start[, end])."""
    if isinstance(gene_coords, dict):
        return {str(k): (str(v[0]), float(v[1])) for k, v in gene_coords.items()}
    out: dict[str, tuple[str, float]] = {}
    with open(os.fspath(gene_coords), "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split("\t")
            if len(parts) < 3:
                continue
            # Support both (gene, chrom, start[, end]) and BED-like (chrom, start, end, gene)
            if parts[0].lower() in ("gene", "gene_name", "gene_id", "chrom", "chr"):
                continue
            try:
                pos_a = float(parts[1])
                pos_b = float(parts[2])
                if len(parts) >= 4:
                    out[parts[3]] = (parts[0], 0.5 * (pos_a + pos_b))
                continue
            except ValueError:
                pass
            try:
                start = float(parts[2])
                end = float(parts[3]) if len(parts) >= 4 else start
                out[parts[0]] = (parts[1], 0.5 * (start + end))
            except ValueError:
                continue
    return out


def _read_pbx_gene_coords(
    reader: PbxReader,
    gene_chr: np.ndarray | None,
    gene_pos: np.ndarray | None,
    gene_coords: dict[str, tuple[str, float]] | str | os.PathLike[str] | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Resolve (gene_chr, gene_pos, keep_mask) from explicit arrays, PBX gene blocks, or gene_coords map."""
    n_genes = reader.n_genes
    if gene_chr is not None and gene_pos is not None:
        return (
            np.asarray(gene_chr, dtype=str).ravel(),
            np.asarray(gene_pos, dtype=np.float64).ravel(),
            np.ones(n_genes, dtype=bool),
        )
    gcols = set(reader.gene_columns)
    chr_key = next((k for k in ("chrom", "chr", "chromosome") if k in gcols), None)
    if chr_key is not None and ("pos" in gcols or "mid" in gcols or ("start" in gcols and "end" in gcols) or "start" in gcols):
        gchr = np.asarray(reader.gene_column(chr_key), dtype=str).ravel()
        if "pos" in gcols:
            gpos = np.asarray(reader.gene_column("pos"), dtype=np.float64).ravel()
        elif "mid" in gcols:
            gpos = np.asarray(reader.gene_column("mid"), dtype=np.float64).ravel()
        elif "start" in gcols and "end" in gcols:
            gpos = 0.5 * (
                np.asarray(reader.gene_column("start"), dtype=np.float64).ravel()
                + np.asarray(reader.gene_column("end"), dtype=np.float64).ravel()
            )
        else:
            gpos = np.asarray(reader.gene_column("start"), dtype=np.float64).ravel()
        keep = (gchr != "") & np.isfinite(gpos)
        return gchr[keep], gpos[keep], keep
    if gene_coords is not None:
        cmap = _load_gene_coords_map(gene_coords)
        names = reader.gene_names()
        ids = reader.gene_ids()
        gchr_l: list[str] = []
        gpos_l: list[float] = []
        keep = np.zeros(n_genes, dtype=bool)
        for i, (nm, gid) in enumerate(zip(names, ids)):
            hit = cmap.get(nm) or cmap.get(gid)
            if hit is not None:
                keep[i] = True
                gchr_l.append(hit[0])
                gpos_l.append(hit[1])
        if not np.any(keep):
            raise ValueError("gene_coords matched zero genes in the .pbx file")
        return np.asarray(gchr_l, dtype=str), np.asarray(gpos_l, dtype=np.float64), keep
    raise ValueError(
        "PBX input has no gene/chrom + gene/pos (or gene/start, gene/end) blocks; "
        "pass gene_chr and gene_pos or gene_coords."
    )


def load_pbx_sccnv(
    source: str | os.PathLike[str] | PbxReader,
    *,
    ref_source: str | os.PathLike[str] | PbxReader | None = None,
    ref_column: str | None = None,
    ref_values: Sequence[Any] | None = None,
    gene_chr: np.ndarray | None = None,
    gene_pos: np.ndarray | None = None,
    gene_coords: dict[str, tuple[str, float]] | str | os.PathLike[str] | None = None,
    ref_clusters: np.ndarray | None = None,
    load_ref: bool = True,
) -> dict[str, Any]:
    """Load query/reference CSR matrices, gene coordinates, and metadata from PBX v1 (.pbx) file(s) or URL(s)."""
    own_q = not isinstance(source, PbxReader)
    rq = PbxReader(source) if own_q else source
    try:
        Xq_csr = rq.read_counts_csr()
        gchr, gpos, keep = _read_pbx_gene_coords(rq, gene_chr, gene_pos, gene_coords)
        q_names = rq.gene_names()
        q_ids = rq.gene_ids()
        q_barcodes = rq.barcodes()

        if not load_ref:
            if not np.all(keep):
                Xq_csr = Xq_csr[:, keep]
            return {
                "X_query": Xq_csr,
                "X_ref": None,
                "gene_chr": gchr,
                "gene_pos": gpos,
                "ref_clusters": ref_clusters,
                "query_barcodes": q_barcodes,
                "ref_barcodes": [],
            }
        elif ref_source is not None:
            own_r = not isinstance(ref_source, PbxReader)
            rr = PbxReader(ref_source) if own_r else ref_source
            try:
                Xr_csr = rr.read_counts_csr()
                r_names = rr.gene_names()
                r_ids = rr.gene_ids()
                if r_names == q_names or r_ids == q_ids:
                    if not np.all(keep):
                        Xq_csr = Xq_csr[:, keep]
                        Xr_csr = Xr_csr[:, keep]
                else:
                    # Align reference genes onto kept query genes by gene_name then gene_id
                    r_idx_by_name = {g: i for i, g in enumerate(r_names)}
                    r_idx_by_id = {g: i for i, g in enumerate(r_ids)}
                    q_keep_idx, r_keep_idx, c_keep = [], [], []
                    for pos_k, i in enumerate(np.flatnonzero(keep)):
                        j = r_idx_by_name.get(q_names[i], r_idx_by_id.get(q_ids[i]))
                        if j is not None:
                            q_keep_idx.append(int(i))
                            r_keep_idx.append(int(j))
                            c_keep.append(pos_k)
                    if not q_keep_idx:
                        raise ValueError("Query and reference .pbx files share zero genes")
                    Xq_csr = Xq_csr[:, q_keep_idx]
                    Xr_csr = Xr_csr[:, r_keep_idx]
                    gchr = gchr[c_keep]
                    gpos = gpos[c_keep]
                rc = ref_clusters
                if rc is None:
                    for col in ("cluster", "cell_type"):
                        if col in rr.cell_columns:
                            rc = np.asarray(rr.cell_column(col))
                            break
                return {
                    "X_query": Xq_csr,
                    "X_ref": Xr_csr,
                    "gene_chr": gchr,
                    "gene_pos": gpos,
                    "ref_clusters": rc,
                    "query_barcodes": q_barcodes,
                    "ref_barcodes": rr.barcodes(),
                }
            finally:
                if own_r:
                    rr.close()

        # Single .pbx file split into reference vs query cells via ref_column + ref_values
        if not np.all(keep):
            Xq_csr = Xq_csr[:, keep]
        if ref_column is None:
            for cand in ("cell_type", "cluster"):
                if cand in rq.cell_columns:
                    ref_column = cand
                    break
        if ref_column is None or ref_values is None:
            raise ValueError(
                "Single-.pbx scCNV requires ref_source (a normal .pbx) or ref_column + ref_values "
                "identifying diploid reference cells."
            )
        labels = np.asarray(rq.cell_column(ref_column))
        val_set = {str(v) for v in ref_values}
        is_ref = np.asarray([str(x) in val_set for x in labels], dtype=bool)
        if not np.any(is_ref) or np.all(is_ref):
            raise ValueError(
                f"ref_column={ref_column!r} with ref_values={sorted(val_set)!r} must select "
                f"both reference and query cells (selected {int(is_ref.sum())}/{labels.size})"
            )
        rc = ref_clusters
        if rc is None:
            for col in ("cluster", "cell_type"):
                if col in rq.cell_columns:
                    rc = np.asarray(rq.cell_column(col))[is_ref]
                    break
        return {
            "X_query": Xq_csr[~is_ref],
            "X_ref": Xq_csr[is_ref],
            "gene_chr": gchr,
            "gene_pos": gpos,
            "ref_clusters": rc,
            "query_barcodes": [b for b, m in zip(q_barcodes, ~is_ref) if m],
            "ref_barcodes": [b for b, m in zip(q_barcodes, is_ref) if m],
        }
    finally:
        if own_q:
            rq.close()


def call_sc_cnv_pbx(
    source: str | os.PathLike[str] | PbxReader,
    *,
    ref_source: str | os.PathLike[str] | PbxReader | None = None,
    ref_column: str | None = None,
    ref_values: Sequence[Any] | None = None,
    gene_chr: np.ndarray | None = None,
    gene_pos: np.ndarray | None = None,
    gene_coords: dict[str, tuple[str, float]] | str | os.PathLike[str] | None = None,
    allele_chr: np.ndarray | None = None,
    allele_dp: np.ndarray | None = None,
    allele_alt: np.ndarray | None = None,
    ref_clusters: np.ndarray | None = None,
    threads: int = 1,
) -> dict[str, Any]:
    """Call single-cell CNVs directly from PBX v1 (.pbx) local file(s), HTTP(S) Range URL(s), or PbxReader."""
    loaded = load_pbx_sccnv(
        source,
        ref_source=ref_source,
        ref_column=ref_column,
        ref_values=ref_values,
        gene_chr=gene_chr,
        gene_pos=gene_pos,
        gene_coords=gene_coords,
        ref_clusters=ref_clusters,
    )
    return call_sc_cnv(
        loaded["X_query"],
        loaded["X_ref"],
        loaded["gene_chr"],
        loaded["gene_pos"],
        allele_chr=allele_chr,
        allele_dp=allele_dp,
        allele_alt=allele_alt,
        ref_clusters=loaded["ref_clusters"],
        threads=threads,
    )


def call_sc_cnv(
    X_query: Any,
    X_ref: Any = None,
    gene_chr: np.ndarray | None = None,
    gene_pos: np.ndarray | None = None,
    *,
    allele_chr: np.ndarray | None = None,
    allele_dp: np.ndarray | None = None,
    allele_alt: np.ndarray | None = None,
    ref_clusters: np.ndarray | None = None,
    threads: int = 1,
) -> dict[str, Any]:
    """Infer chromosome-level and per-cell CNVs via BLUE cell-mixture EM + cross-fitted Bayesian ARD.

    Reference cells without expression counts, and query cells with neither expression counts nor allele depth,
    are left out of the fit and reported by the "empty_cells" warning. Left-out query cells return
    cell_aneuploid False and cell_posterior 0. Query cells with allele depth but no expression counts are fitted
    on their allele counts alone. calls[*]["cell_fraction"] is computed over the observed (fitted) query cells.
    """
    del threads
    if is_pbx_source(X_query):
        ref_is_external_array = X_ref is not None and not is_pbx_source(X_ref)
        loaded = load_pbx_sccnv(
            X_query,
            ref_source=X_ref if (X_ref is not None and is_pbx_source(X_ref)) else None,
            gene_chr=gene_chr,
            gene_pos=gene_pos,
            ref_clusters=ref_clusters,
            load_ref=not ref_is_external_array,
        )
        Xq = _to_dense_f64(loaded["X_query"])
        Xr = _to_dense_f64(X_ref) if ref_is_external_array else _to_dense_f64(loaded["X_ref"])
        gchr = loaded["gene_chr"]
        gpos = loaded["gene_pos"]
        if ref_clusters is None:
            ref_clusters = loaded["ref_clusters"]
    else:
        if X_ref is None or gene_chr is None or gene_pos is None:
            raise ValueError("X_ref, gene_chr, and gene_pos are required for non-.pbx inputs")
        Xq = _to_dense_f64(X_query)
        Xr = _to_dense_f64(X_ref)
        gchr = np.asarray(gene_chr, dtype=str).ravel()
        gpos = np.asarray(gene_pos, dtype=np.float64).ravel()
    if not (np.all(np.isfinite(Xq)) and np.all(np.isfinite(Xr)) and np.all(np.isfinite(gpos))):
        raise ValueError("Non-finite value (NaN/Inf) in call_sc_cnv input arrays")
    if np.any(Xq < 0.0) or np.any(Xr < 0.0):
        raise ValueError("Negative count value in X_query or X_ref")
    nq, G = Xq.shape
    nr = Xr.shape[0]
    if nq == 0 or nr == 0 or G == 0:
        return _empty_result(nq, ["empty_input"])

    # Diagnostic warning only; identical unified math runs across all non-negative inputs
    warnings_list: list[str] = []
    if np.any(np.abs(Xq - np.round(Xq)) > _EPS) or np.any(np.abs(Xr - np.round(Xr)) > _EPS):
        warnings_list.append("non_integer_input")
    elif float(max(Xq.max(), Xr.max())) <= 1.0:
        warnings_list.append("binary_input")

    if allele_chr is not None:
        achr = np.asarray(allele_chr, dtype=str).ravel()
        adp = np.asarray(allele_dp, dtype=np.float64) if allele_dp is not None else None
        aalt = np.asarray(allele_alt, dtype=np.float64) if allele_alt is not None else None
        if (adp is not None and not np.all(np.isfinite(adp))) or (aalt is not None and not np.all(np.isfinite(aalt))):
            raise ValueError("Non-finite value (NaN/Inf) in allele_dp or allele_alt")
        if (adp is not None and np.any(adp < 0.0)) or (aalt is not None and np.any(aalt < 0.0)):
            raise ValueError("Negative count value in allele_dp or allele_alt")
        has_al = adp is not None and aalt is not None and max(adp.size, aalt.size, achr.size) > 0
        if has_al and not (adp.shape == aalt.shape == (nq, achr.size)):
            raise ValueError("allele_dp and allele_alt must have shape (n_query_cells, len(allele_chr))")
        if adp is not None and aalt is not None and np.any(aalt > adp):
            raise ValueError("allele_alt exceeds allele_dp")
    else:
        achr, adp, aalt, has_al = None, None, None, False
    rc = None if ref_clusters is None else np.asarray(ref_clusters).ravel()
    if rc is not None and rc.size != nr:
        raise ValueError("ref_clusters must have one label per reference cell")

    # A zero expression row has no profile: normalized, it would read as a log2(0.1 / 1.1) shift on every chromosome.
    # Drop reference rows without counts and query rows without counts or allele depth. Query rows with allele depth
    # only stay in the fit; the expression arrays below exclude them and ex maps expression rows to fitted cells.
    lq_sum = Xq.sum(axis=1)
    lr_sum = Xr.sum(axis=1)
    n_query = nq
    expr_q = lq_sum > 0.0
    obs_r = lr_sum > 0.0
    obs_q = expr_q | (adp.sum(axis=1) > 0.0) if has_al and not expr_q.all() else expr_q
    if not (obs_q.any() and obs_r.any()):
        return _empty_result(n_query, ["empty_input", "empty_cells"])
    if not (obs_q.all() and obs_r.all()):
        warnings_list.append("empty_cells")
    n_expr = int(expr_q.sum())
    ex: slice | np.ndarray = slice(None)
    if n_expr < n_query:
        ex = np.flatnonzero(expr_q[obs_q])
        nq = int(obs_q.sum())
        if has_al and nq < n_query:
            adp, aalt = adp[obs_q], aalt[obs_q]
    if rc is not None:
        rc = rc[obs_r]

    # Strictly cell-permutation-invariant library-size normalization
    lq_raw = np.maximum(lq_sum[expr_q], 1.0)
    lr_raw = np.maximum(lr_sum[obs_r], 1.0)
    Xq_n = _library_normalize(Xq, expr_q, lq_raw)
    Xr_n = _library_normalize(Xr, obs_r, lr_raw)
    mq_bulk = Xq_n.mean(axis=0) if n_expr else np.zeros(G, dtype=np.float64)
    mr = Xr_n.mean(axis=0)
    vr = Xr_n.var(axis=0)
    vq = Xq_n.var(axis=0) if n_expr else np.zeros(G, dtype=np.float64)

    keep = ((mr > 0.1) | (mq_bulk > 0.1)) & np.isfinite(mr) & np.isfinite(mq_bulk)
    if int(keep.sum()) < 200:
        keep = ((mr > 0.02) | (mq_bulk > 0.02)) & np.isfinite(mr) & np.isfinite(mq_bulk)

    # Optional reference-cluster variance downweighting of highly lineage-specific genes
    gene_extra_var = np.zeros(G, dtype=np.float64)
    if rc is not None:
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
    if achr is not None:
        chroms = sorted(set(chroms) | set(achr.tolist()), key=_chrom_sort_key)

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
        if idx.size >= 10 and n_expr:
            expr_chroms.append(ch)

    # Stage 1: Gauss-Markov BLUE gene weights for per-cell chromosome ratio estimation
    med_scale = float(np.median(1e4 / lr_raw))
    v_floor = np.maximum(med_scale * mr, _EPS)
    w_blue = np.where(keep, mr / (0.5 * (vr + vq) + v_floor + gene_extra_var * (mr ** 2)), 0.0)

    # Deterministic column-permutation-invariant even/odd SNP split per chromosome (mirrors gene cross-fitting!)
    chr_al_even_idx: dict[str, np.ndarray] = {}
    chr_al_odd_idx: dict[str, np.ndarray] = {}
    adp_chr_e = aalt_chr_e = None
    adp_chr_o = aalt_chr_o = None
    adp_chr = aalt_chr = None
    if has_al:
        # Single-pass C++ (or L2-cache-resident NumPy fallback) computing per-SNP/per-cell moments and a 192-bit
        # commutative SplitMix64 multiset digest (100% invariant to cell-row, gene-col, and SNP-col permutations).
        n_cells_al, n_snps_al = adp.shape
        Xq_obs = Xq[obs_q]
        if Xq_obs.shape[1] > 0:
            cell_e1 = np.asarray(Xq_obs.sum(axis=1), dtype=np.float64).ravel()
            cell_e2 = np.asarray(Xq_obs.multiply(Xq_obs).sum(axis=1), dtype=np.float64).ravel() if hasattr(Xq_obs, "multiply") else (Xq_obs * Xq_obs).sum(axis=1)
        else:
            cell_e1 = np.zeros(n_cells_al, dtype=np.float64)
            cell_e2 = np.zeros(n_cells_al, dtype=np.float64)

        if _core is not None and hasattr(_core, "sccnv_column_stats_and_hashes"):
            snp_dp_all, snp_alt_all, col_h1, col_h2, col_h3, is_int_al = _core.sccnv_column_stats_and_hashes(adp, aalt, cell_e1, cell_e2)
        else:
            snp_dp_all = np.zeros(n_snps_al, dtype=np.float64)
            snp_alt_all = np.zeros(n_snps_al, dtype=np.float64)
            cell_a1 = np.zeros(n_cells_al, dtype=np.float64)
            cell_a2 = np.zeros(n_cells_al, dtype=np.float64)
            cell_a3 = np.zeros(n_cells_al, dtype=np.float64)
            blk = 256
            is_int_al = True
            for r0 in range(0, n_cells_al, blk):
                r1 = min(n_cells_al, r0 + blk)
                db = adp[r0:r1]
                ab = np.minimum(np.maximum(aalt[r0:r1], 0.0), db)
                if is_int_al and not (np.array_equal(db, np.floor(db)) and np.array_equal(ab, np.floor(ab))):
                    is_int_al = False
                snp_dp_all += db.sum(axis=0)
                snp_alt_all += ab.sum(axis=0)
                cell_a1[r0:r1] = db.sum(axis=1)
                cell_a2[r0:r1] = ab.sum(axis=1)
                cell_a3[r0:r1] = np.einsum("ij,ij->i", db, db)

            def _sm64(x: np.ndarray) -> np.ndarray:
                with np.errstate(over="ignore"):
                    z = x + np.uint64(0x9E3779B97F4A7C15)
                    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
                    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
                    return z ^ (z >> np.uint64(31))

            with np.errstate(over="ignore"):
                cell_sig = _sm64(np.rint(cell_e1 * 1e4).astype(np.int64).view(np.uint64))
                cell_sig = _sm64(cell_sig ^ np.rint(cell_e2 * 1e4).astype(np.int64).view(np.uint64))
                cell_sig = _sm64(cell_sig ^ np.rint(cell_a1 * 1e4).astype(np.int64).view(np.uint64))
                cell_sig = _sm64(cell_sig ^ np.rint(cell_a2 * 1e4).astype(np.int64).view(np.uint64))
                cell_sig = _sm64(cell_sig ^ np.rint(cell_a3 * 1e4).astype(np.int64).view(np.uint64))
                col_h1 = np.zeros(n_snps_al, dtype=np.uint64)
                col_h2 = np.zeros(n_snps_al, dtype=np.uint64)
                col_h3 = np.zeros(n_snps_al, dtype=np.uint64)
                for r0 in range(0, n_cells_al, blk):
                    r1 = min(n_cells_al, r0 + blk)
                    db = adp[r0:r1]
                    nz_r, nz_c = np.nonzero(db > 0.0)
                    if nz_r.size == 0:
                        continue
                    dq_v = db[nz_r, nz_c]
                    aq_v = np.minimum(np.maximum(aalt[r0:r1][nz_r, nz_c], 0.0), dq_v)
                    dq = np.rint(dq_v * 1000.0).astype(np.int64).view(np.uint64)
                    aq = np.rint(aq_v * 1000.0).astype(np.int64).view(np.uint64)
                    cs = cell_sig[r0 + nz_r]
                    e1 = _sm64(_sm64(cs ^ (dq * np.uint64(0xD6E8FEB86659FD93))) ^ (aq * np.uint64(0xA5A3564E27F8862D)))
                    e2 = _sm64(e1 ^ np.uint64(0x517CC1B727220A95))
                    e3 = _sm64(e2 ^ np.uint64(0x9E3779B97F4A7C15))
                    np.add.at(col_h1, nz_c, e1)
                    np.add.at(col_h2, nz_c, e2)
                    np.bitwise_xor.at(col_h3, nz_c, e3)
        snp_dp_q = np.rint(snp_dp_all * 1e6).astype(np.int64)
        snp_alt_q = np.rint(snp_alt_all * 1e6).astype(np.int64)
        n_chr_al = len(chroms)
        snp_bkt = np.full(n_snps_al, -1, dtype=np.int32)
        chr_tot_ok = [False] * n_chr_al
        chr_e_ok = [False] * n_chr_al
        chr_o_ok = [False] * n_chr_al
        for ci_a, ch in enumerate(chroms):
            idx_a = np.where(achr == ch)[0]
            if idx_a.size > 0:
                ord_a = np.lexsort((col_h3[idx_a], col_h2[idx_a], col_h1[idx_a], snp_alt_q[idx_a], snp_dp_q[idx_a]))
                idx_a = idx_a[ord_a]
            ie_a = idx_a[0::2]
            io_a = idx_a[1::2]
            chr_al_even_idx[ch] = ie_a
            chr_al_odd_idx[ch] = io_a
            if idx_a.size >= 5 and float(snp_dp_all[idx_a].sum()) >= 50.0:
                chr_tot_ok[ci_a] = True
                snp_bkt[ie_a] = 2 * ci_a
                snp_bkt[io_a] = 2 * ci_a + 1
                chr_e_ok[ci_a] = (ie_a.size >= 2 and float(snp_dp_all[ie_a].sum()) >= 25.0)
                chr_o_ok[ci_a] = (io_a.size >= 2 and float(snp_dp_all[io_a].sum()) >= 25.0)

        if is_int_al:
            if _core is not None and hasattr(_core, "sccnv_chr_parity_sums"):
                D_eo, K_eo = _core.sccnv_chr_parity_sums(adp, aalt, snp_bkt, 2 * n_chr_al)
            else:
                W_eo = np.zeros((n_snps_al, 2 * n_chr_al), dtype=np.float64)
                m_v = snp_bkt >= 0
                W_eo[np.nonzero(m_v)[0], snp_bkt[m_v]] = 1.0
                D_eo = adp @ W_eo
                K_eo = aalt @ W_eo
        else:
            D_eo = K_eo = None
        adp_le, aalt_le, adp_lo, aalt_lo, adp_l, aalt_l = [], [], [], [], [], []
        for ci_a, ch in enumerate(chroms):
            if chr_tot_ok[ci_a]:
                if is_int_al:
                    de_raw = D_eo[:, 2 * ci_a]
                    do_raw = D_eo[:, 2 * ci_a + 1]
                    ke_raw = K_eo[:, 2 * ci_a]
                    ko_raw = K_eo[:, 2 * ci_a + 1]
                else:
                    ie_a = chr_al_even_idx[ch]
                    io_a = chr_al_odd_idx[ch]
                    de_raw = adp[:, ie_a].sum(axis=1)
                    do_raw = adp[:, io_a].sum(axis=1)
                    ke_raw = aalt[:, ie_a].sum(axis=1)
                    ko_raw = aalt[:, io_a].sum(axis=1)
                d_c = de_raw + do_raw
                k_c = np.clip(ke_raw + ko_raw, 0.0, d_c)
                adp_l.append(d_c); aalt_l.append(k_c)
                if chr_e_ok[ci_a]:
                    adp_le.append(de_raw); aalt_le.append(np.clip(ke_raw, 0.0, de_raw))
                if chr_o_ok[ci_a]:
                    adp_lo.append(do_raw); aalt_lo.append(np.clip(ko_raw, 0.0, do_raw))
        if adp_l:
            adp_chr = np.column_stack(adp_l); aalt_chr = np.column_stack(aalt_l)
        if adp_le:
            adp_chr_e = np.column_stack(adp_le); aalt_chr_e = np.column_stack(aalt_le)
        if adp_lo:
            adp_chr_o = np.column_stack(adp_lo); aalt_chr_o = np.column_stack(aalt_lo)
    # Stage 2: Even/Odd Cross-Fitted Cell Mixture EM (eliminates dilution and double-dipping)
    gamma_even = np.ones(nq, dtype=np.float64)
    gamma_odd = np.ones(nq, dtype=np.float64)
    gamma_even_al = np.ones(nq, dtype=np.float64)
    gamma_odd_al = np.ones(nq, dtype=np.float64)
    gamma_full = np.ones(nq, dtype=np.float64)
    inv_lr = 1.0 / lr_raw
    inv_lq = 1.0 / lq_raw
    if len(expr_chroms) >= 4 and nq >= 10:
        even_lists = [chr_even_idx[ch] for ch in expr_chroms]
        odd_lists = [chr_odd_idx[ch] for ch in expr_chroms]
        full_lists = [chr_gene_idx[ch] for ch in expr_chroms]

        Yq_e, Yr_e = _build_blue_profiles(Xq_n, Xr_n, mr, w_blue, even_lists)
        mu_re, var_qe = _fit_hetero_var(Yr_e, inv_lr, inv_lq)
        ge, _, _, bic_e = _fit_cell_mixture_em(Yq_e, mu_re, var_qe, adp_chr, aalt_chr, ex, nq)
        if float(np.sum(ge[ex])) >= 3.0 and bic_e > 0.0:
            gamma_even = ge
        if adp_chr_e is not None:
            ge_a, _, _, bic_ea = _fit_cell_mixture_em(Yq_e, mu_re, var_qe, adp_chr_e, aalt_chr_e, ex, nq)
            if float(np.sum(ge_a)) >= 3.0 and bic_ea > 0.0:
                gamma_even_al = ge_a

        Yq_o, Yr_o = _build_blue_profiles(Xq_n, Xr_n, mr, w_blue, odd_lists)
        mu_ro, var_qo = _fit_hetero_var(Yr_o, inv_lr, inv_lq)
        go, _, _, bic_o = _fit_cell_mixture_em(Yq_o, mu_ro, var_qo, adp_chr, aalt_chr, ex, nq)
        if float(np.sum(go[ex])) >= 3.0 and bic_o > 0.0:
            gamma_odd = go
        if adp_chr_o is not None:
            go_a, _, _, bic_oa = _fit_cell_mixture_em(Yq_o, mu_ro, var_qo, adp_chr_o, aalt_chr_o, ex, nq)
            if float(np.sum(go_a)) >= 3.0 and bic_oa > 0.0:
                gamma_odd_al = go_a

        Yq_f, Yr_f = _build_blue_profiles(Xq_n, Xr_n, mr, w_blue, full_lists)
        mu_rf, var_qf = _fit_hetero_var(Yr_f, inv_lr, inv_lq)
        gf, _, _, bic_f = _fit_cell_mixture_em(Yq_f, mu_rf, var_qf, adp_chr, aalt_chr, ex, nq)
        if float(np.sum(gf)) >= 3.0 and bic_f > 0.0:
            gamma_full = gf
    elif n_expr == 0 and adp_chr is not None and nq >= 10:
        no_expr = np.empty((0, 0), dtype=np.float64)
        if adp_chr_e is not None:
            ge, _, _, bic_e = _fit_cell_mixture_em(no_expr, np.empty(0), no_expr, adp_chr_e, aalt_chr_e, ex, nq)
            if float(np.sum(ge)) >= 3.0 and bic_e > 0.0:
                gamma_even = ge
                gamma_even_al = ge
        if adp_chr_o is not None:
            go, _, _, bic_o = _fit_cell_mixture_em(no_expr, np.empty(0), no_expr, adp_chr_o, aalt_chr_o, ex, nq)
            if float(np.sum(go)) >= 3.0 and bic_o > 0.0:
                gamma_odd = go
                gamma_odd_al = go
        gf, _, _, bic_f = _fit_cell_mixture_em(no_expr, np.empty(0), no_expr, adp_chr, aalt_chr, ex, nq)
        if float(np.sum(gf)) >= 3.0 and bic_f > 0.0:
            gamma_full = gf

    # Cross-fitted subpopulation gene means (odd genes weighted by even-fit cells, and vice versa)
    w_e_norm = gamma_even[ex] / max(float(np.sum(gamma_even[ex])), 1e-9)
    w_o_norm = gamma_odd[ex] / max(float(np.sum(gamma_odd[ex])), 1e-9)
    mq_for_odd = w_e_norm @ Xq_n
    mq_for_even = w_o_norm @ Xq_n

    pseudo = 0.1
    lfc_xfit = np.zeros(G, dtype=np.float64)
    for ch in expr_chroms:
        ie = chr_even_idx[ch]
        io = chr_odd_idx[ch]
        lfc_xfit[ie] = np.log2((mq_for_even[ie] + pseudo) / (mr[ie] + pseudo))
        lfc_xfit[io] = np.log2((mq_for_odd[io] + pseudo) / (mr[io] + pseudo))

    # Gene-level scatter of each chromosome, shrunk by the law of scatters learned across chromosomes
    chr_meds = {ch: float(np.median(lfc_xfit[chr_gene_idx[ch]])) for ch in expr_chroms}
    chr_mads = np.array([
        1.4826022185076024 * float(np.median(np.abs(lfc_xfit[chr_gene_idx[ch]] - chr_meds[ch]))) for ch in expr_chroms
    ], dtype=np.float64)
    chr_df = _MAD_DF * np.array([chr_gene_idx[ch].size for ch in expr_chroms], dtype=np.float64)
    sigma_c = dict(zip(expr_chroms, np.maximum(_eb_group_scales(chr_mads, chr_df), 0.05).tolist()))
    sigma_gene = float(np.median(list(sigma_c.values()))) if sigma_c else 0.25
    base_med = float(np.median(list(chr_meds.values()))) if chr_meds else 0.0
    lfc_c = lfc_xfit - base_med

    # Variational Student-t location EM per chromosome (downweights focal lineage DE bursts)
    mu_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    var_map: dict[str, float] = {ch: 1.0 for ch in chroms}
    for ch in expr_chroms:
        idx = chr_gene_idx[ch]
        mu_c, var_c, u_c = _student_t_loc_em(lfc_c[idx], sigma_c[ch], nu=3.0)
        if rc is not None:
            s2_c = sigma_c[ch] ** 2
            u_c = u_c * s2_c / (s2_c + gene_extra_var[idx])
            usum = max(float(np.sum(u_c)), 1e-9)
            mu_c = float(np.sum(u_c * lfc_c[idx]) / usum)
            var_c = s2_c / max(usum, 1.0)
        mu_map[ch] = mu_c
        var_map[ch] = var_c

    # Phased allele Beta-Binomial model (weighted by gamma_full so diluted CN-LOH is un-diluted)
    baf_dev_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    post_al_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    al_p_hat_map: dict[str, float] = {ch: 0.5 for ch in chroms}
    ll_al_map: dict[str, tuple[float, float]] = {ch: (0.0, 0.0) for ch in chroms}
    if has_al:
        # Cross-fitted phased allele aggregation (odd SNPs weighted by even-fit cells, and vice versa)
        gw_e = gamma_even_al if float(np.sum(gamma_even_al)) >= 3.0 else np.ones(nq, dtype=np.float64)
        gw_o = gamma_odd_al if float(np.sum(gamma_odd_al)) >= 3.0 else np.ones(nq, dtype=np.float64)
        snp_dp_tot = np.zeros(adp.shape[1], dtype=np.float64)
        snp_alt_tot = np.zeros(adp.shape[1], dtype=np.float64)
        for ch in chroms:
            ie_a = chr_al_even_idx.get(ch)
            io_a = chr_al_odd_idx.get(ch)
            if ie_a is not None and ie_a.size > 0:
                snp_dp_tot[ie_a] = gw_o @ adp[:, ie_a]
                snp_alt_tot[ie_a] = gw_o @ aalt[:, ie_a]
            if io_a is not None and io_a.size > 0:
                snp_dp_tot[io_a] = gw_e @ adp[:, io_a]
                snp_alt_tot[io_a] = gw_e @ aalt[:, io_a]
        p_al_grid = np.linspace(0.05, 0.95, 37)  # its midpoint is the balanced fraction 0.5
        al_used: list[str] = []
        al_ll: list[np.ndarray] = []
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
            ll = _allele_loglik(k, d, p_al_grid)
            al_used.append(ch)
            al_ll.append(np.stack([ll[:, p_al_grid.size // 2], logsumexp(ll, axis=1) - math.log(p_al_grid.size)]))
        if al_used:
            # Each chromosome integrates over its own site-to-site concentration under one law learned across chromosomes,
            # the same law for balanced and imbalanced alleles
            ll2 = np.array(al_ll)  # (chromosomes, {balanced, any fraction}, concentration support)
            ll2 -= np.max(ll2, axis=(1, 2), keepdims=True)
            lik = np.exp(np.maximum(ll2, -700.0))
            _, w_kap = _fit_mixing_law((1.0 - _P_IMBALANCED) * lik[:, 0] + _P_IMBALANCED * lik[:, 1])
            for ch, (l_bal, l_any) in zip(al_used, np.log(np.maximum(lik @ w_kap, 1e-300))):
                ll_al_map[ch] = (float(l_bal), float(l_any))
                lo = float(l_any - l_bal) + math.log(_P_IMBALANCED / (1.0 - _P_IMBALANCED))
                post_al_map[ch] = float(np.exp(lo - np.logaddexp(0.0, lo)))

    # Stage 3: Exact Quadrature Bayesian Spike-and-Slab ARD across chromosomes
    post_expr_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    stat_expr_map: dict[str, float] = {ch: 0.0 for ch in chroms}
    p_h1_expr = 0.0
    tau_bma = 0.0
    log_bf_expr = 0.0
    if len(expr_chroms) >= 4:
        mus = np.array([mu_map[c] for c in expr_chroms], dtype=np.float64)
        vs = np.array([var_map[c] for c in expr_chroms], dtype=np.float64)
        lfc_bulk = np.log2((mq_bulk + pseudo) / (mr + pseudo))
        bulk_ses = []
        for ch in expr_chroms:
            idx = chr_gene_idx[ch]
            if idx.size >= 15:
                vb = lfc_bulk[idx]
                mb_ = float(np.median(vb))
                mad_b = max(float(np.median(np.abs(vb - mb_))) * 1.4826022185076024, 0.05)
                bulk_ses.append(mad_b / math.sqrt(float(idx.size)))
        se_bulk_med = float(np.median(bulk_ses)) if bulk_ses else float(np.median(np.sqrt(vs)))
        # Whole-copy shifts as the pseudocounted gene ratios of each chromosome show them
        copy_shift = np.array([
            [float(np.median(np.log2((0.5 * cn * mr[chr_gene_idx[ch]] + pseudo) / (mr[chr_gene_idx[ch]] + pseudo)))) for cn in _WHOLE_COPIES]
            for ch in expr_chroms
        ])
        log_bf_expr, p_h1_expr, p_chr, mc_bma, tau_bma = _fit_bayesian_ard(
            mus, vs, tau0_prior_sd=max(se_bulk_med, _TAU0_PRIOR_MIN_SD),
            ll_allele=np.array([ll_al_map[ch] for ch in expr_chroms]), copy_shift=copy_shift,
        )
        se_final = np.sqrt(vs + tau_bma ** 2)
        for i, ch in enumerate(expr_chroms):
            mu_map[ch] = float(mc_bma[i])
            stat_expr_map[ch] = float(mc_bma[i] / se_final[i])
            post_expr_map[ch] = float(p_chr[i])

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
            "cell_aneuploid": np.zeros(n_query, dtype=bool),
            "cell_posterior": np.zeros(n_query, dtype=np.float64),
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
    if has_al:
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
            ll0[ex] += -0.5 * np.sum(pe_arr[None, :] * (np.log(var_q4) + (D4 ** 2) * inv_v0_4), axis=1)
            ll1[ex] += -0.5 * np.sum(pe_arr[None, :] * (np.log(var1) + ((D4 - delta[None, :]) ** 2) / var1), axis=1)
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
            r_ex = r_new[ex]
            prec = r_ex @ inv_v1
            num = r_ex @ (D4 * inv_v1)
            delta = num / np.maximum(prec, _EPS)
            n_r = float(np.sum(r_ex))
            res2 = (r_ex @ ((D4 - delta[None, :]) ** 2 - var_q4)) / (n_r + 2.0)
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
    if nq < n_query:
        full = np.zeros(n_query, dtype=np.float64)
        full[obs_q] = cell_post
        cell_post = full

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
