"""Exact pure-Python/NumPy reference implementations mirroring solvus._core."""
from __future__ import annotations

import math
from typing import Any

import numpy as np

_NEG_INF = float("-inf")
_LOG_2PI = math.log(2.0 * math.pi)
_VAF_PTS = (
    0.0005, 0.001, 0.002, 0.0035, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03,
    0.045, 0.06, 0.08, 0.10, 0.13, 0.17, 0.22, 0.28, 0.35, 0.42,
    0.50, 0.60, 0.72, 0.85, 0.96,
)


def _clamp_prob(p: float, eps: float = 1e-12) -> float:
    if not math.isfinite(p):
        return 0.5
    if p < eps:
        return eps
    if p > 1.0 - eps:
        return 1.0 - eps
    return p


def _logsumexp2(a: float, b: float) -> float:
    if a == _NEG_INF:
        return b
    if b == _NEG_INF:
        return a
    if a < b:
        a, b = b, a
    return a + math.log1p(math.exp(b - a))


def _logsumexp(xs: list[float]) -> float:
    if not xs:
        return _NEG_INF
    m = max(xs)
    if not math.isfinite(m):
        return m
    return m + math.log(sum(math.exp(x - m) for x in xs))


def _log_binom_coeff(n: int, k: int) -> float:
    if k < 0 or k > n:
        return _NEG_INF
    if k == 0 or k == n:
        return 0.0
    return math.lgamma(n + 1.0) - math.lgamma(k + 1.0) - math.lgamma(n - k + 1.0)


def _log_negbin_pmf(k: int, r: float, p: float) -> float:
    if k < 0 or r <= 0.0:
        return _NEG_INF
    pc = _clamp_prob(p, 1e-12)
    return (
        math.lgamma(float(k) + r)
        - math.lgamma(r)
        - math.lgamma(float(k) + 1.0)
        + r * math.log(pc)
        + float(k) * math.log1p(-pc)
    )


def _log_binom_pmf(k: int, n: int, p: float) -> float:
    if n < 0 or k < 0 or k > n:
        return _NEG_INF
    if n == 0:
        return 0.0
    if p <= 0.0:
        return 0.0 if k == 0 else -1e6
    if p >= 1.0:
        return 0.0 if k == n else -1e6
    pc = _clamp_prob(p, 1e-15)
    comb = 0.0
    if 0 < k < n:
        comb = math.lgamma(n + 1.0) - math.lgamma(k + 1.0) - math.lgamma(n - k + 1.0)
    res = comb
    if k > 0:
        res += k * math.log(pc)
    if k < n:
        res += (n - k) * math.log1p(-pc)
    return res


def log_betabinom(k: int, n: int, alpha: float, beta: float) -> float:
    """Numerically stable log Beta-Binomial PMF matching solvus._core."""
    k = int(k)
    n = int(n)
    if n <= 0:
        return 0.0
    if k < 0:
        k = 0
    if k > n:
        k = n
    tiny = 1e-300
    a = float(alpha) if (math.isfinite(float(alpha)) and float(alpha) > tiny) else tiny
    b = float(beta) if (math.isfinite(float(beta)) and float(beta) > tiny) else tiny
    ab = a + b
    if ab > 1e12 and ab > 1e8 * float(n):
        return _log_binom_pmf(k, n, a / ab)
    dn = float(n)
    dk = float(k)
    dnr = float(n - k)
    comb = 0.0
    if 0 < k < n:
        comb = math.lgamma(dn + 1.0) - math.lgamma(dk + 1.0) - math.lgamma(dnr + 1.0)
    t1 = (math.lgamma(dk + a) - math.lgamma(a)) if k > 0 else 0.0
    t2 = (math.lgamma(dnr + b) - math.lgamma(b)) if k < n else 0.0
    t3 = math.lgamma(dn + ab) - math.lgamma(ab)
    out = comb + t1 + t2 - t3
    if not math.isfinite(out):
        return _log_binom_pmf(k, n, a / ab)
    return out


def _log_dirmult3(c0: int, c1: int, c2: int, a0: float, a1: float, a2: float) -> float:
    n = int(c0) + int(c1) + int(c2)
    if n <= 0:
        return 0.0
    tiny = 1e-12
    a0 = max(float(a0), tiny)
    a1 = max(float(a1), tiny)
    a2 = max(float(a2), tiny)
    asum = a0 + a1 + a2
    res = (
        math.lgamma(n + 1.0)
        - math.lgamma(c0 + 1.0)
        - math.lgamma(c1 + 1.0)
        - math.lgamma(c2 + 1.0)
        + math.lgamma(asum)
        - math.lgamma(asum + n)
    )
    if c0 > 0:
        res += math.lgamma(c0 + a0) - math.lgamma(a0)
    if c1 > 0:
        res += math.lgamma(c1 + a1) - math.lgamma(a1)
    if c2 > 0:
        res += math.lgamma(c2 + a2) - math.lgamma(a2)
    return res


def phased_baf_loglik(
    alt: np.ndarray,
    dp: np.ndarray,
    ps: np.ndarray | None,
    phase: np.ndarray | None,
    p_major: float,
    switch_err: float,
    conc: float = 0.0,
) -> float:
    """Exact 2-state Binomial forward HMM for phased het-SNP BAF."""
    alt_a = np.asarray(alt, dtype=np.int32).ravel()
    dp_a = np.asarray(dp, dtype=np.int32).ravel()
    n = alt_a.size
    if dp_a.size != n:
        raise ValueError("alt and dp must have equal length")
    if n == 0:
        return 0.0
    ps_a = np.asarray(ps, dtype=np.int64).ravel() if ps is not None else None
    ph_a = np.asarray(phase, dtype=np.int8).ravel() if phase is not None else None
    pm = _clamp_prob(float(p_major), 1e-9)
    sw = min(0.5, _clamp_prob(float(switch_err), 1e-12))
    log_stay = math.log1p(-sw)
    log_sw = math.log(sw)
    log_half = math.log(0.5)

    total = 0.0
    a0 = 0.0
    a1 = 0.0
    in_block = False
    prev_ps = -1
    for i in range(n):
        d = int(dp_a[i])
        if d <= 0:
            continue
        k = max(0, min(d, int(alt_a[i])))
        ph = int(ph_a[i]) if ph_a is not None else 0
        h0 = k if ph == 0 else (d - k)
        if conc > 0.0 and conc < 1.0e7:
            e0 = log_betabinom(h0, d, pm * conc, (1.0 - pm) * conc)
            e1 = log_betabinom(h0, d, (1.0 - pm) * conc, pm * conc)
        else:
            e0 = _log_binom_pmf(h0, d, pm)
            e1 = _log_binom_pmf(h0, d, 1.0 - pm)
        cur_ps = int(ps_a[i]) if ps_a is not None else 0
        same_block = in_block and cur_ps > 0 and cur_ps == prev_ps
        if not same_block:
            if in_block:
                total += _logsumexp2(a0, a1)
            a0 = log_half + e0
            a1 = log_half + e1
            in_block = True
            prev_ps = cur_ps
        else:
            na0 = _logsumexp2(a0 + log_stay, a1 + log_sw) + e0
            na1 = _logsumexp2(a0 + log_sw, a1 + log_stay) + e1
            a0, a1 = na0, na1
    if in_block:
        total += _logsumexp2(a0, a1)
    return total


def ploidy_segment_loglik(
    lrr: float,
    baf_counts: Any,
    rho: float,
    psi: float,
    n_a: int,
    n_b: int,
    sigma_lrr: float,
) -> float:
    """Single-segment LRR + unphased Binomial BAF log-likelihood."""
    r = max(0.0, min(1.0, float(rho)))
    p = max(0.1, float(psi))
    cn = float(int(n_a) + int(n_b))
    denom = r * p + 2.0 * (1.0 - r)
    num = r * cn + 2.0 * (1.0 - r)
    mu_lrr = math.log2(max(num, 1e-6) / max(denom, 1e-6))
    s = max(float(sigma_lrr), 1e-4)
    z = (float(lrr) - mu_lrr) / s
    ll = -0.5 * (_LOG_2PI + 2.0 * math.log(s) + z * z)
    if baf_counts is None:
        return ll
    if isinstance(baf_counts, (tuple, list)) and len(baf_counts) == 2:
        alt_a = np.asarray(baf_counts[0], dtype=np.int32).ravel()
        dp_a = np.asarray(baf_counts[1], dtype=np.int32).ravel()
    else:
        arr = np.asarray(baf_counts, dtype=np.int32)
        if arr.ndim == 2 and arr.shape[1] == 2:
            alt_a, dp_a = arr[:, 0], arr[:, 1]
        else:
            return ll
    pm = _clamp_prob((r * float(max(int(n_a), int(n_b))) + (1.0 - r)) / max(num, 1e-6), 1e-9)
    log_half = math.log(0.5)
    for k, d in zip(alt_a.tolist(), dp_a.tolist()):
        if d <= 0:
            continue
        kk = max(0, min(d, k))
        ll += _logsumexp2(log_half + _log_binom_pmf(kk, d, pm), log_half + _log_binom_pmf(kk, d, 1.0 - pm))
    return ll


def _make_vaf_logw(a: float, b: float) -> list[float]:
    lw = []
    n = len(_VAF_PTS)
    for i, f in enumerate(_VAF_PTS):
        lo = 0.0 if i == 0 else 0.5 * (_VAF_PTS[i - 1] + f)
        hi = 1.0 if i == n - 1 else 0.5 * (f + _VAF_PTS[i + 1])
        df = max(1e-6, hi - lo)
        lw.append((a - 1.0) * math.log(f) + (b - 1.0) * math.log1p(-f) + math.log(df))
    z = _logsumexp(lw)
    return [x - z for x in lw]


def _make_sym_ghet_logw(b_minor: float) -> list[float]:
    """Pure-Python twin of solvus::make_sym_ghet_logw (exact Beta(35, 35) at b_minor=0.5)."""
    conc = 70.0
    b = min(0.5, _clamp_prob(b_minor, 1e-6))
    lw1 = _make_vaf_logw(conc * b, conc * (1.0 - b))
    if b >= 0.5 - 1e-9:
        return lw1
    lw2 = _make_vaf_logw(conc * (1.0 - b), conc * b)
    lhalf = math.log(0.5)
    out = [_logsumexp2(lhalf + x, lhalf + y) for x, y in zip(lw1, lw2)]
    z = _logsumexp(out)
    return [x - z for x in out]


def _sub_idx(r: int, a: int) -> int:
    if r < 0 or r >= 4 or a < 0 or a >= 4 or r == a:
        return 0
    return r * 3 + (a if a < r else a - 1)


def score_somatic_locus(counts: dict[str, Any], channel: dict[str, Any]) -> tuple[float, float, float, float, float, float]:
    """Pure-Python twin of solvus._core.score_somatic_locus."""
    def gi(k: str, d: int = 0) -> int:
        return int(counts.get(k, d))

    def ga(k: str) -> list[int]:
        v = counts.get(k, [0, 0, 0])
        return [int(v[0]), int(v[1]), int(v[2])]

    def ga9(k: str) -> list[int]:
        v = counts.get(k)
        if v is None:
            return [0] * 9
        out = [0] * 9
        for i in range(min(9, len(v))):
            out[i] = int(v[i])
        return out

    is_indel = bool(counts.get("is_indel", False))
    is_del = bool(counts.get("is_del", False))
    has_normal = bool(counts.get("has_normal", False))
    ref_idx = gi("ref_idx", 0)
    alt_idx = gi("alt_idx", 1)
    rep_bin = max(0, min(3, gi("rep_bin", 0)))
    indel_len = gi("indel_len", 1)
    k_q = ga("k_q")
    n_q = ga("n_q")
    k_q3_f1 = gi("k_q3_f1r2")
    n_q3_f1 = gi("n_q3_f1r2")
    k_q3_f2 = gi("k_q3_f2r1")
    n_q3_f2 = gi("n_q3_f2r1")
    k_q3_f1_g = ga9("k_q3_f1_g")
    n_q3_f1_g = ga9("n_q3_f1_g")
    k_q3_f2_g = ga9("k_q3_f2_g")
    n_q3_f2_g = ga9("n_q3_f2_g")
    t_ss_ref = gi("t_ss_ref")
    t_ss_alt = gi("t_ss_alt")
    t_other_alt = gi("t_other_alt")
    t_del_span = max(0, gi("t_del_span"))
    t_alt_f1 = gi("t_alt_f1r2")
    t_alt_f2 = gi("t_alt_f2r1")
    t_ref_f1 = gi("t_ref_f1r2")
    t_ref_f2 = gi("t_ref_f2r1")
    t_alt_fwd = gi("t_alt_fwd")
    t_alt_rev = gi("t_alt_rev")
    t_ref_fwd = gi("t_ref_fwd")
    t_ref_rev = gi("t_ref_rev")
    end_ref, end_alt = ga("end_ref"), ga("end_alt")
    clip_ref, clip_alt = ga("clip_ref"), ga("clip_alt")
    bq_ref, bq_alt = ga("bq_ref"), ga("bq_alt")
    mq_ref, mq_alt = ga("mq_ref"), ga("mq_alt")
    nm_ref, nm_alt = ga("nm_ref"), ga("nm_alt")
    t_n_dup = gi("t_n_dup")
    t_k_dup = gi("t_k_dup")
    t_k_disc = gi("t_k_disc")
    t_n_dup_tot = gi("t_n_dup_tot")
    n_dp = gi("n_dp")
    n_alt = gi("n_alt")
    n_nearby_indel = gi("n_nearby_indel")

    t_alt_tot = t_ss_alt + t_k_dup
    t_ref_tot = t_ss_ref + (t_n_dup - t_k_dup)
    t_dp_tot = t_alt_tot + t_ref_tot
    if t_dp_tot <= 0 or t_alt_tot <= 0:
        return (-50.0, 0.0, _NEG_INF, _NEG_INF, _NEG_INF, _NEG_INF)

    eps_f1_arr = channel.get("eps_f1r2", [5e-4] * 12)
    eps_f2_arr = channel.get("eps_f2r1", [5e-4] * 12)
    kap_sub_arr = channel.get("kappa_sub", [800.0] * 12)
    kap_sub_t_arr = channel.get("kappa_sub_tumor", [0.0] * 12)
    eps_n_arr = channel.get("eps_n", [5e-4] * 12)
    kap_n_arr = channel.get("kappa_n", [800.0] * 12)
    lp_of1_arr = channel.get("log_prior_orient_f1r2", [math.log(1e-7)] * 12)
    lp_of2_arr = channel.get("log_prior_orient_f2r1", [math.log(1e-7)] * 12)
    rep_mult = channel.get("rep_snv_mult", [1.0, 2.0, 8.0, 25.0])
    rep_kap = channel.get("rep_snv_kappa", [3000.0, 500.0, 50.0, 12.0])
    eps_ins = channel.get("eps_ins", [1e-4, 6e-4, 5e-3, 3e-2])
    eps_del = channel.get("eps_del", [1.2e-4, 8e-4, 6e-3, 4e-2])
    kap_ins = channel.get("kappa_ins", [500.0, 140.0, 22.0, 6.0])
    kap_del = channel.get("kappa_del", [450.0, 120.0, 20.0, 5.0])
    eps_ins_n = channel.get("eps_ins_n", [1e-4, 6e-4, 5e-3, 3e-2])
    eps_del_n = channel.get("eps_del_n", [1.2e-4, 8e-4, 6e-3, 4e-2])
    eps_ins_long = channel.get("eps_ins_long", eps_ins)
    eps_del_long = channel.get("eps_del_long", eps_del)
    end_err_mult = [float(x) for x in channel.get("end_err_mult", [1.0, 1.0, 1.0])]
    bq_err_mult = [float(x) for x in channel.get("bq_err_mult", [1.0, 1.0, 1.0])]
    eps_q20 = float(channel.get("eps_q20", 0.004))
    eps_ss = float(channel.get("eps_ss", 0.002))
    eps_dup = float(channel.get("eps_dup", 1e-6))
    kap_dup = float(channel.get("kappa_dup", 1e5))
    tin = max(0.0, min(0.25, float(channel.get("tin_fraction", 0.0))))
    pi_som_base = float(channel.get("pi_som", 1.5e-6))
    pi_som = float(channel.get("pi_som_indel", pi_som_base)) if is_indel else pi_som_base
    pi_ghet = float(channel.get("pi_germ_het", 7e-4))
    pi_ghom = float(channel.get("pi_germ_hom", 3e-4))
    pi_art = float(channel.get("pi_art_base", 1e-7))
    pi_art_or = float(channel.get("pi_art_orient", pi_art))
    pi_art_str = float(channel.get("pi_art_strand", pi_art))
    pi_art_end = float(channel.get("pi_art_end", pi_art))
    pi_sh = float(channel.get("pi_art_shared", 5e-7))
    pi_sh_ind = float(channel.get("pi_art_shared_indel", pi_sh))
    pi_sh_abs = float(channel.get("pi_art_shared_abs", 1e-8))
    pi_sh_abs_ind = float(channel.get("pi_art_shared_abs_indel", pi_sh_abs))
    log_tn_loc = float(counts.get("log_tn_loc", 0.0))

    rb = rep_bin
    si = _sub_idx(ref_idx, alt_idx)
    if is_indel:
        if indel_len >= 2:
            e_f1 = float(eps_del_long[rb] if is_del else eps_ins_long[rb])
        else:
            e_f1 = float(eps_del[rb] if is_del else eps_ins[rb])
        e_f2 = e_f1
        kap = float(kap_del[rb] if is_del else kap_ins[rb])
        e_n = float(eps_del_n[rb] if is_del else eps_ins_n[rb])
        kap_n = max(15.0, kap)
    else:
        rm = max(1.0, float(rep_mult[rb]))
        e_f1 = max(2.0e-5, min(0.25, float(eps_f1_arr[si]) * rm))
        e_f2 = max(2.0e-5, min(0.25, float(eps_f2_arr[si]) * rm))
        kap_n_s = float(kap_sub_arr[si])
        kap_t_v = float(kap_sub_t_arr[si]) if si < len(kap_sub_t_arr) else 0.0
        kap_t = min(kap_n_s, kap_t_v) if kap_t_v > 0.0 else kap_n_s
        kap = kap_t if rb == 0 else min(kap_t, float(rep_kap[rb]))
        e_n = max(1e-4, min(0.25, float(eps_n_arr[si]) * math.sqrt(rm)))
        kap_n = float(kap_n_arr[si]) if rb == 0 else min(float(kap_n_arr[si]), max(40.0, float(rep_kap[rb])))

    eq2_base = max(2e-4, min(0.05, eps_q20))
    e_q = (0.42, 0.04, max(eq2_base, 0.5 * (e_f1 + e_f2)))
    k_q_kap = (20.0, 100.0, min(kap, 400.0))
    kap_som = 500.0

    n_q_eff = [n_q[0], n_q[1], n_q[2] + t_del_span]
    n_hi = n_q3_f1 + n_q3_f2 + n_q_eff[2]
    k_hi = k_q3_f1 + k_q3_f2 + k_q[2]
    lc_hi_sub = (
        _log_binom_coeff(n_q_eff[2], k_q[2])
        + _log_binom_coeff(n_q3_f1, k_q3_f1)
        + _log_binom_coeff(n_q3_f2, k_q3_f2)
    )
    e_f1_bar = e_f1
    e_f2_bar = e_f2
    hi_ll_null = 0.0
    if n_hi > 0:
        e_lo_base = 1.0e-6 if is_indel else 2.0e-5
        e_lo_eff = 1.0e-6 if is_indel else 1.5e-5
        e_base = max(e_lo_base, min(0.25, 0.5 * (e_f1 + e_f2)))
        M_tot = 0.0
        sum_lm = 0.0

        def accum_orient(k_tot: int, n_tot: int, kg: list[int], ng: list[int], e0: float) -> float:
            nonlocal M_tot, sum_lm
            if n_tot <= 0:
                return e0
            m_o = 0.0
            if not is_indel and sum(ng) == n_tot:
                for qb in range(3):
                    bm = max(1e-3, bq_err_mult[qb])
                    for eb in range(3):
                        idx = qb * 3 + eb
                        if ng[idx] <= 0:
                            continue
                        em = max(1e-3, end_err_mult[eb])
                        eff_e = max(e_lo_eff, min(0.50, e0 * bm * em))
                        mc = eff_e / e_base
                        m_o += float(ng[idx]) * mc
                        if kg[idx] > 0:
                            sum_lm += float(kg[idx]) * math.log(mc)
            else:
                eff_e = max(e_lo_eff, min(0.50, e0))
                mc = eff_e / e_base
                m_o = float(n_tot) * mc
                if k_tot > 0:
                    sum_lm += float(k_tot) * math.log(mc)
            M_tot += m_o
            return max(e_lo_eff, min(0.25, e_base * (m_o / float(n_tot))))

        e_f1_bar = accum_orient(k_q3_f1, n_q3_f1, k_q3_f1_g, n_q3_f1_g, e_f1)
        e_f2_bar = accum_orient(k_q3_f2, n_q3_f2, k_q3_f2_g, n_q3_f2_g, e_f2)
        if n_q_eff[2] > 0:
            eff_e2 = max(e_lo_eff, min(0.50, e_q[2]))
            mc2 = eff_e2 / e_base
            M_tot += float(n_q_eff[2]) * mc2
            if k_q[2] > 0:
                sum_lm += float(k_q[2]) * math.log(mc2)
        kap_eff = kap
        if is_indel and has_normal and n_dp > 0:
            n_ind_any = max(0, min(max(n_alt, int(counts.get('n_nearby_indel', 0))), n_dp))
            kap_eff = kap + float(n_dp) * math.exp(-float(n_ind_any))
        a0 = kap_eff * e_base
        dn = float(n_hi)
        hi_ll_null = (
            log_betabinom(k_hi, n_hi, a0, kap_eff * (1.0 - e_base))
            - _log_binom_coeff(n_hi, k_hi)
            + sum_lm
            - (a0 + float(k_hi)) * (math.log(kap_eff + M_tot) - math.log(kap_eff + dn))
        )

    def ss_ll_null() -> float:
        s = 0.0
        for b in range(2):
            if n_q[b] > 0:
                s += log_betabinom(k_q[b], n_q[b], k_q_kap[b] * e_q[b], k_q_kap[b] * (1.0 - e_q[b]))
        s += hi_ll_null
        return s

    def ss_ll_at_f(f: float) -> float:
        s = -lc_hi_sub
        for b in range(3):
            if n_q_eff[b] > 0:
                p = f * (1.0 - e_q[b]) + (1.0 - f) * e_q[b]
                s += log_betabinom(k_q[b], n_q_eff[b], kap_som * p, kap_som * (1.0 - p))
        if n_q3_f1 > 0:
            p = f * (1.0 - e_f1_bar) + (1.0 - f) * e_f1_bar
            s += log_betabinom(k_q3_f1, n_q3_f1, kap_som * p, kap_som * (1.0 - p))
        if n_q3_f2 > 0:
            p = f * (1.0 - e_f2_bar) + (1.0 - f) * e_f2_bar
            s += log_betabinom(k_q3_f2, n_q3_f2, kap_som * p, kap_som * (1.0 - p))
        return s

    dup_ll_null = log_betabinom(t_k_dup, t_n_dup, kap_dup * eps_dup, kap_dup * (1.0 - eps_dup)) if t_n_dup > 0 else 0.0
    n_ll_null = log_betabinom(n_alt, n_dp, kap_n * e_n, kap_n * (1.0 - e_n)) if (has_normal and n_dp > 0) else 0.0

    n_non_alt1 = t_alt_tot + t_ref_tot + t_other_alt
    e_other = max(8e-4, min(0.25, e_f1 + e_f2))
    ll_other_shared = log_betabinom(t_other_alt, n_non_alt1, kap * e_other, kap * (1.0 - e_other)) if n_non_alt1 > 0 else 0.0
    ll_other_multi = log_betabinom(t_other_alt, n_non_alt1, 1.0, 4.0) if n_non_alt1 > 0 else 0.0

    ll_disc_shared = log_betabinom(t_k_disc, t_n_dup_tot, 500.0 * eps_ss, 500.0 * (1.0 - eps_ss)) if t_n_dup_tot > 0 else 0.0
    ll_disc_art = log_betabinom(t_k_disc, t_n_dup_tot, 1.0, 10.0) if t_n_dup_tot > 0 else 0.0

    n_alt_ss = t_alt_f1 + t_alt_f2
    cov_o_sh = log_betabinom(t_alt_f1, n_alt_ss, 2.0 + t_ref_f1, 2.0 + t_ref_f2) if n_alt_ss > 0 else 0.0
    cov_o_f1 = log_betabinom(t_alt_f1, n_alt_ss, 12.0, 0.5) if n_alt_ss > 0 else 0.0
    cov_o_f2 = log_betabinom(t_alt_f1, n_alt_ss, 0.5, 12.0) if n_alt_ss > 0 else 0.0

    sp = _clamp_prob(float(channel.get("str_prior_p", 0.5)), 1e-3)
    st_c = max(0.05, float(channel.get("str_prior_t", 4.0)))
    str_a0 = sp * st_c
    k_fwd_str = max(0, t_alt_fwd)
    k_rev_str = max(0, t_alt_rev)
    r_fwd_t = max(0, t_ref_fwd)
    r_rev_t = max(0, t_ref_rev)
    r_fwd_n = max(0, gi("n_ref_fwd"))
    r_rev_n = max(0, gi("n_ref_rev"))
    t_af_e = ga("t_alt_fwd_e") if "t_alt_fwd_e" in counts else [0, 0, 0]
    t_ar_e = ga("t_alt_rev_e") if "t_alt_rev_e" in counts else [0, 0, 0]
    t_rf_e = ga("t_ref_fwd_e") if "t_ref_fwd_e" in counts else [0, 0, 0]
    t_rr_e = ga("t_ref_rev_e") if "t_ref_rev_e" in counts else [0, 0, 0]
    n_rf_e = ga("n_ref_fwd_e") if "n_ref_fwd_e" in counts else [0, 0, 0]
    n_rr_e = ga("n_ref_rev_e") if "n_ref_rev_e" in counts else [0, 0, 0]
    n_end_ref = ga("n_end_ref") if "n_end_ref" in counts else [0, 0, 0]
    use_end_str = (
        sum(t_af_e) == k_fwd_str
        and sum(t_ar_e) == k_rev_str
        and sum(t_rf_e) == r_fwd_t
        and sum(t_rr_e) == r_rev_t
        and sum(n_rf_e) == r_fwd_n
        and sum(n_rr_e) == r_rev_n
        and (k_fwd_str + k_rev_str) > 0
    )
    cov_s_sh = 0.0
    cov_s_f = 0.0
    cov_s_r = 0.0
    if use_end_str:
        for eb in range(3):
            kf = max(0, t_af_e[eb])
            kr = max(0, t_ar_e[eb])
            kt = kf + kr
            if kt <= 0:
                continue
            rf_t = float(max(0, t_rf_e[eb]))
            rr_t = float(max(0, t_rr_e[eb]))
            rf_n = float(max(0, n_rf_e[eb]))
            rr_n = float(max(0, n_rr_e[eb]))
            n_n = rf_n + rr_n
            p_n = (str_a0 + rf_n) / (st_c + n_n)
            w_p = (8.0 * (st_c + n_n)) / (8.0 + st_c + n_n)
            cov_s_sh += log_betabinom(kf, kt, w_p * p_n + rf_t, w_p * (1.0 - p_n) + rr_t)
            cov_s_f += log_betabinom(kf, kt, 12.0, 0.5)
            cov_s_r += log_betabinom(kf, kt, 0.5, 12.0)
    else:
        n_alt_str = k_fwd_str + k_rev_str
        if n_alt_str > 0:
            n_n = float(r_fwd_n + r_rev_n)
            p_n = (str_a0 + float(r_fwd_n)) / (st_c + n_n)
            w_p = (8.0 * (st_c + n_n)) / (8.0 + st_c + n_n)
            cov_s_sh = log_betabinom(k_fwd_str, n_alt_str, w_p * p_n + float(r_fwd_t), w_p * (1.0 - p_n) + float(r_rev_t))
            cov_s_f = log_betabinom(k_fwd_str, n_alt_str, 12.0, 0.5)
            cov_s_r = log_betabinom(k_fwd_str, n_alt_str, 0.5, 12.0)

    ea0, ea1, ea2 = max(0, end_alt[0]), max(0, end_alt[1]), max(0, end_alt[2])
    er0 = max(0, end_ref[0])
    er1 = max(0, end_ref[1])
    er2 = max(0, end_ref[2])
    ep_arr = [float(x) for x in channel.get("end_prior_p", [0.0625, 0.1125, 0.825])]
    et_c = max(0.05, float(channel.get("end_prior_t", 4.0)))
    k_e01 = ea0 + ea1
    k_etot = k_e01 + ea2
    cov_end_sh = _log_dirmult3(
        ea0, ea1, ea2,
        max(1e-3, ep_arr[0]) * et_c + er0,
        max(1e-3, ep_arr[1]) * et_c + er1,
        max(1e-3, ep_arr[2]) * et_c + er2,
    )
    cov_end_ar = (_log_binom_pmf(k_e01, k_etot, 10.0 / 10.25) + log_betabinom(ea0, k_e01, 6.5, 3.5)) if k_etot > 0 else 0.0
    ca0, ca1, ca2 = max(0, clip_alt[0]), max(0, clip_alt[1]), max(0, clip_alt[2])
    k_c01 = ca0 + ca1
    k_ctot = k_c01 + ca2
    cov_clip_sh = _log_dirmult3(ca0, ca1, ca2, 0.3 + clip_ref[0], 0.5 + clip_ref[1], 3.0 + clip_ref[2])
    cov_clip_ar = (_log_binom_pmf(k_c01, k_ctot, 10.5 / 10.9) + log_betabinom(ca0, k_c01, 9.0, 1.5)) if k_ctot > 0 else 0.0
    cov_bq_sh = _log_dirmult3(bq_alt[0], bq_alt[1], bq_alt[2], 0.3 + bq_ref[0], 0.5 + bq_ref[1], 4.0 + bq_ref[2])
    cov_bq_ar = _log_dirmult3(bq_alt[0], bq_alt[1], bq_alt[2], 9.0, 2.0, 0.4)
    cov_mq_sh = _log_dirmult3(mq_alt[0], mq_alt[1], mq_alt[2], 0.25 + 0.35 * mq_ref[0], 0.5 + 0.65 * mq_ref[1], 10.0 + mq_ref[2])
    cov_mq_ar = _log_dirmult3(mq_alt[0], mq_alt[1], mq_alt[2], 9.0, 2.0, 0.4)
    cov_nm_sh = _log_dirmult3(nm_alt[0], nm_alt[1], nm_alt[2], 0.25 + 0.5 * nm_ref[0], 0.5 + nm_ref[1], 4.0 + nm_ref[2])
    cov_nm_ar = _log_dirmult3(nm_alt[0], nm_alt[1], nm_alt[2], 9.0, 2.0, 0.4)

    cov_sum = cov_o_sh + cov_s_sh + cov_end_sh + cov_clip_sh + cov_bq_sh + cov_mq_sh + cov_nm_sh
    va = max(1e-3, float(channel.get("vaf_alpha", 0.7)))
    vb = max(1e-3, float(channel.get("vaf_beta", 1.4)))
    lw_som = _make_vaf_logw(va, vb)
    lw_art = _make_vaf_logw(0.8, 3.0)
    lw_ghet_t = _make_vaf_logw(1.5, 1.5)
    lw_ghet_to = _make_vaf_logw(35.0, 35.0)
    lw_ghom = _make_vaf_logw(40.0, 1.2)
    n_alt_shared = max(0, min(max(0, n_dp), n_alt))
    n_ghet_ll = log_betabinom(n_alt, n_dp, 35.0, 35.0) if (has_normal and n_dp > 0) else 0.0
    n_ghom_ll = log_betabinom(n_alt, n_dp, 40.0, 1.2) if (has_normal and n_dp > 0) else 0.0

    b_som, b_aa, b_as, b_sh, b_gh, b_gm = [], [], [], [], [], []
    for i, f in enumerate(_VAF_PTS):
        l_ss = ss_ll_at_f(f)
        l_dp = _log_binom_pmf(t_k_dup, t_n_dup, f * (1.0 - eps_dup) + (1.0 - f) * eps_dup) if t_n_dup > 0 else 0.0
        l_n_som = n_ll_null
        if has_normal and n_dp > 0 and tin > 1e-6:
            pn = _clamp_prob(e_n + tin * f, 1e-6)
            kn = max(kap_n, 250.0)
            l_n_som = log_betabinom(n_alt, n_dp, kn * pn, kn * (1.0 - pn))
        b_som.append(lw_som[i] + l_ss + l_dp + l_n_som)
        b_aa.append(lw_art[i] + l_ss + l_dp + n_ll_null)
        b_as.append(lw_art[i] + l_ss + dup_ll_null + n_ll_null)
        if has_normal and n_dp > 0:
            l_n_sh = _log_binom_pmf(n_alt_shared, n_dp, _clamp_prob(f * (1.0 - e_n) + (1.0 - f) * e_n, 1e-6))
            b_sh.append(lw_art[i] + l_ss + l_dp + l_n_sh)
        else:
            b_sh.append(_NEG_INF)
        b_gh.append((lw_ghet_t[i] if has_normal else lw_ghet_to[i]) + l_ss + l_dp + n_ghet_ll)
        b_gm.append(lw_ghom[i] + l_ss + l_dp + n_ghom_ll)

    tail = ll_other_shared + ll_disc_shared + cov_sum
    ll_null = ss_ll_null() + dup_ll_null + n_ll_null + tail
    ll_som = _logsumexp(b_som) + tail
    ll_ghet = _logsumexp(b_gh) + tail
    ll_ghom = _logsumexp(b_gm) + tail
    ll_aa = _logsumexp(b_aa) + tail
    ll_as = _logsumexp(b_as) + tail
    log_w_sh_norm = math.log(24.0 + 2.0)
    d_str_sh = _logsumexp([
        math.log(24.0) - log_w_sh_norm,
        (cov_s_f - cov_s_sh) - log_w_sh_norm,
        (cov_s_r - cov_s_sh) - log_w_sh_norm,
    ])
    ll_ash = (_logsumexp(b_sh) + tail + d_str_sh) if has_normal else ll_aa
    if has_normal and n_dp > 0:
        mu_loc = log_tn_loc if math.isfinite(log_tn_loc) else 0.0
        p_tn = (1.0 / (1.0 + math.exp(-mu_loc))) if mu_loc >= 0.0 else (math.exp(mu_loc) / (1.0 + math.exp(mu_loc)))
        l_n_abs = _log_negbin_pmf(n_alt_shared, float(t_alt_tot) + 0.5, p_tn)
        ll_ash_abs = (_logsumexp(b_aa) - n_ll_null) + l_n_abs + tail + d_str_sh
    else:
        ll_ash_abs = _NEG_INF
    ll_ssd = (ll_as + (ll_disc_art - ll_disc_shared)) if t_n_dup_tot > 0 else _NEG_INF

    arts = [
        ll_as + (cov_o_f1 - cov_o_sh),
        ll_as + (cov_o_f2 - cov_o_sh),
        ll_as + (cov_s_f - cov_s_sh),
        ll_as + (cov_s_r - cov_s_sh),
        ll_aa + (cov_end_ar - cov_end_sh),
        ll_aa + (cov_clip_ar - cov_clip_sh),
        ll_aa + (cov_bq_ar - cov_bq_sh),
        ll_aa + (cov_mq_ar - cov_mq_sh),
        ll_aa + (cov_nm_ar - cov_nm_sh),
        ll_as + (ll_other_multi - ll_other_shared),
        ll_ash,
        ll_ssd,
        ll_ash_abs,
    ]
    lp_null = math.log(max(1e-6, 1.0 - pi_som - pi_ghet - pi_ghom))
    lp_som = math.log(max(1e-12, pi_som))
    lp_gh = math.log(max(1e-12, pi_ghet))
    lp_gm = math.log(max(1e-12, pi_ghom))
    lp_art = math.log(max(1e-12, pi_art))
    lp_or = math.log(max(1e-12, pi_art_or))
    lp_str = math.log(max(1e-12, pi_art if is_indel else pi_art_str))
    lp_end = math.log(max(1e-12, pi_art if is_indel else pi_art_end))
    lp_of1 = lp_art if is_indel else max(float(lp_of1_arr[si]), lp_or)
    lp_of2 = lp_art if is_indel else max(float(lp_of2_arr[si]), lp_or)
    lp_sh = math.log(max(1e-12, pi_sh_ind if is_indel else pi_sh))
    lp_sh_abs = math.log(max(1e-12, pi_sh_abs_ind if is_indel else pi_sh_abs))
    lp_ssd = math.log(max(1e-12, pi_som * 0.5))

    unnorm = [
        lp_som + ll_som,
        lp_null + ll_null,
        lp_gh + ll_ghet,
        lp_gm + ll_ghom,
        lp_of1 + arts[0],
        lp_of2 + arts[1],
        lp_str + arts[2],
        lp_str + arts[3],
        lp_end + arts[4],
        lp_art + arts[5],
        lp_art + arts[6],
        lp_art + arts[7],
        lp_art + arts[8],
        lp_art + arts[9],
        lp_sh + arts[10],
        lp_ssd + arts[11],
        lp_sh_abs + arts[12],
    ]
    logZ = _logsumexp(unnorm)
    log_ns = _logsumexp(unnorm[1:])
    post = math.exp(max(-700.0, min(0.0, unnorm[0] - logZ))) if math.isfinite(logZ) else 0.0
    lp_ns = math.log1p(-max(1e-12, min(0.999999, pi_som)))
    ll_ns = log_ns - lp_ns
    lbf = max(-1e6, min(1e6, ll_som - ll_ns)) if math.isfinite(ll_som - ll_ns) else -1e6
    return (lbf, post, ll_som, ll_null, max(ll_ghet, ll_ghom), max(arts))
