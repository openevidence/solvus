#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "solvus_core/math_utils.hpp"

namespace solvus {

enum class FilterCode : uint8_t {
    PASS = 0,
    LOW_EV = 1,
    GERMLINE = 2,
    ARTIFACT_ORIENT = 3,
    ARTIFACT_STRAND = 4,
    ARTIFACT_END = 5,
    ARTIFACT_MAPQ = 6,
    ARTIFACT_BQ = 7,
    ARTIFACT_DUP = 8,
    ARTIFACT_CLIP = 9,
    ARTIFACT_MULTI = 10,
    ARTIFACT_SHARED = 11,
};

inline const char* filter_name(FilterCode fc) {
    switch (fc) {
        case FilterCode::PASS: return "PASS";
        case FilterCode::LOW_EV: return "LOW_EV";
        case FilterCode::GERMLINE: return "GERMLINE";
        case FilterCode::ARTIFACT_ORIENT: return "ARTIFACT_ORIENT";
        case FilterCode::ARTIFACT_STRAND: return "ARTIFACT_STRAND";
        case FilterCode::ARTIFACT_END: return "ARTIFACT_END";
        case FilterCode::ARTIFACT_MAPQ: return "ARTIFACT_MAPQ";
        case FilterCode::ARTIFACT_BQ: return "ARTIFACT_BQ";
        case FilterCode::ARTIFACT_DUP: return "ARTIFACT_DUP";
        case FilterCode::ARTIFACT_CLIP: return "ARTIFACT_CLIP";
        case FilterCode::ARTIFACT_MULTI: return "ARTIFACT_MULTI";
        case FilterCode::ARTIFACT_SHARED: return "ARTIFACT_SHARED";
    }
    return "LOW_EV";
}

// Exact 2-state Binomial forward HMM for phased germline het-SNP BAF.
// Matches solvus._twin.phased_baf_loglik identically.
inline double phased_baf_loglik(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    int64_t n_snps,
    double p_major,
    double switch_err
) {
    if (n_snps <= 0) return 0.0;
    double pm = clamp_prob(p_major, 1e-9);
    double sw = clamp_prob(switch_err, 1e-12);
    if (sw > 0.5) sw = 0.5;
    double log_stay = std::log1p(-sw);
    double log_sw = std::log(sw);
    double log_half = std::log(0.5);

    double total = 0.0;
    double a0 = 0.0, a1 = 0.0;
    bool in_block = false;
    int64_t prev_ps = -1;

    for (int64_t i = 0; i < n_snps; ++i) {
        int32_t d = dp[i];
        if (d <= 0) continue;
        int32_t k = alt[i];
        if (k < 0) k = 0;
        if (k > d) k = d;
        int8_t ph = phase ? phase[i] : 0;
        int32_t h0 = (ph == 0) ? k : (d - k);
        double e0 = log_binom_pmf(h0, d, pm);
        double e1 = log_binom_pmf(h0, d, 1.0 - pm);
        int64_t cur_ps = ps ? ps[i] : 0;
        bool same_block = in_block && (cur_ps > 0) && (cur_ps == prev_ps);
        if (!same_block) {
            if (in_block) {
                total += logsumexp2(a0, a1);
            }
            a0 = log_half + e0;
            a1 = log_half + e1;
            in_block = true;
            prev_ps = cur_ps;
        } else {
            double na0 = logsumexp2(a0 + log_stay, a1 + log_sw) + e0;
            double na1 = logsumexp2(a0 + log_sw, a1 + log_stay) + e1;
            a0 = na0;
            a1 = na1;
        }
    }
    if (in_block) {
        total += logsumexp2(a0, a1);
    }
    return total;
}

// Beta-Binomial (or Binomial when kappa >= 1e6) 2-state forward HMM with optional reference-bias center.
inline double phased_baf_loglik_bb(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    int64_t n_snps,
    double p_major,
    double switch_err,
    double kappa,
    double p_center = 0.5
) {
    if (n_snps <= 0) return 0.0;
    double pm = clamp_prob(p_major, 1e-6);
    double delta = std::abs(pm - 0.5);
    double p_hi = clamp_prob(p_center + delta, 1e-6);
    double p_lo = clamp_prob(p_center - delta, 1e-6);
    double sw = clamp_prob(switch_err, 1e-12);
    if (sw > 0.5) sw = 0.5;
    double log_stay = std::log1p(-sw);
    double log_sw = std::log(sw);
    double log_half = std::log(0.5);
    bool use_bb = (std::isfinite(kappa) && kappa > 0.5 && kappa < 1e6);

    double total = 0.0;
    double a0 = 0.0, a1 = 0.0;
    bool in_block = false;
    int64_t prev_ps = -1;

    for (int64_t i = 0; i < n_snps; ++i) {
        int32_t d = dp[i];
        if (d <= 0) continue;
        int32_t k = std::clamp(alt[i], int32_t(0), d);
        int8_t ph = phase ? phase[i] : 0;
        int32_t h0 = (ph == 0) ? k : (d - k);
        // Apply ref-bias symmetrically in alt coordinates when ph==1
        double e0, e1;
        if (use_bb) {
            if (ph == 0) {
                e0 = log_betabinom(k, d, kappa * p_hi, kappa * (1.0 - p_hi));
                e1 = log_betabinom(k, d, kappa * p_lo, kappa * (1.0 - p_lo));
            } else {
                e0 = log_betabinom(k, d, kappa * p_lo, kappa * (1.0 - p_lo));
                e1 = log_betabinom(k, d, kappa * p_hi, kappa * (1.0 - p_hi));
            }
        } else {
            (void)h0;
            double q0 = (ph == 0) ? p_hi : p_lo;
            double q1 = (ph == 0) ? p_lo : p_hi;
            e0 = log_binom_pmf(k, d, q0);
            e1 = log_binom_pmf(k, d, q1);
        }
        int64_t cur_ps = ps ? ps[i] : 0;
        bool same_block = in_block && (cur_ps > 0) && (cur_ps == prev_ps);
        if (!same_block) {
            if (in_block) total += logsumexp2(a0, a1);
            a0 = log_half + e0;
            a1 = log_half + e1;
            in_block = true;
            prev_ps = cur_ps;
        } else {
            double na0 = logsumexp2(a0 + log_stay, a1 + log_sw) + e0;
            double na1 = logsumexp2(a0 + log_sw, a1 + log_stay) + e1;
            a0 = na0;
            a1 = na1;
        }
    }
    if (in_block) total += logsumexp2(a0, a1);
    return total;
}

// Forward-backward expected switch-error counts for a single segment.
inline std::pair<double, double> phased_baf_fb_switches(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    int64_t n_snps,
    double p_major,
    double switch_err,
    double kappa,
    double p_center = 0.5
) {
    if (n_snps <= 1 || !ps) return {0.0, 0.0};
    double pm = clamp_prob(p_major, 1e-6);
    double delta = std::abs(pm - 0.5);
    if (delta < 1e-4) return {0.0, 0.0};
    double p_hi = clamp_prob(p_center + delta, 1e-6);
    double p_lo = clamp_prob(p_center - delta, 1e-6);
    double sw = clamp_prob(switch_err, 1e-6);
    if (sw > 0.49) sw = 0.49;
    double log_stay = std::log1p(-sw);
    double log_sw = std::log(sw);
    double log_half = std::log(0.5);
    bool use_bb = (std::isfinite(kappa) && kappa > 0.5 && kappa < 1e6);

    double exp_sw = 0.0;
    double exp_tot = 0.0;

    int64_t i = 0;
    std::vector<double> f0, f1, e0v, e1v;
    while (i < n_snps) {
        int64_t bps = ps[i];
        int64_t j = i + 1;
        if (bps > 0) {
            while (j < n_snps && ps[j] == bps) ++j;
        }
        int64_t len = j - i;
        if (len >= 2 && bps > 0) {
            f0.resize(len);
            f1.resize(len);
            e0v.resize(len);
            e1v.resize(len);
            for (int64_t t = 0; t < len; ++t) {
                int32_t d = dp[i + t];
                int32_t k = std::clamp(alt[i + t], int32_t(0), std::max(0, d));
                int8_t ph = phase ? phase[i + t] : 0;
                double q0 = (ph == 0) ? p_hi : p_lo;
                double q1 = (ph == 0) ? p_lo : p_hi;
                if (d <= 0) {
                    e0v[t] = 0.0;
                    e1v[t] = 0.0;
                } else if (use_bb) {
                    e0v[t] = log_betabinom(k, d, kappa * q0, kappa * (1.0 - q0));
                    e1v[t] = log_betabinom(k, d, kappa * q1, kappa * (1.0 - q1));
                } else {
                    e0v[t] = log_binom_pmf(k, d, q0);
                    e1v[t] = log_binom_pmf(k, d, q1);
                }
                if (t == 0) {
                    f0[0] = log_half + e0v[0];
                    f1[0] = log_half + e1v[0];
                } else {
                    f0[t] = logsumexp2(f0[t - 1] + log_stay, f1[t - 1] + log_sw) + e0v[t];
                    f1[t] = logsumexp2(f0[t - 1] + log_sw, f1[t - 1] + log_stay) + e1v[t];
                }
            }
            double logZ = logsumexp2(f0[len - 1], f1[len - 1]);
            double b0 = 0.0, b1 = 0.0;
            for (int64_t t = len - 2; t >= 0; --t) {
                double p01 = std::exp(f0[t] + log_sw + e1v[t + 1] + b1 - logZ);
                double p10 = std::exp(f1[t] + log_sw + e0v[t + 1] + b0 - logZ);
                if (std::isfinite(p01 + p10)) {
                    exp_sw += p01 + p10;
                    exp_tot += 1.0;
                }
                double nb0 = logsumexp2(log_stay + e0v[t + 1] + b0, log_sw + e1v[t + 1] + b1);
                double nb1 = logsumexp2(log_sw + e0v[t + 1] + b0, log_stay + e1v[t + 1] + b1);
                b0 = nb0;
                b1 = nb1;
            }
        }
        i = j;
    }
    return {exp_sw, exp_tot};
}

// Single-segment LRR + unphased Binomial BAF log-likelihood (exact twin parity).
inline double ploidy_segment_loglik(
    double lrr,
    const int32_t* baf_alt,
    const int32_t* baf_dp,
    int64_t n_snps,
    double rho,
    double psi,
    int n_a,
    int n_b,
    double sigma_lrr
) {
    double r = std::clamp(rho, 0.0, 1.0);
    double p = std::max(psi, 0.1);
    double cn = static_cast<double>(n_a + n_b);
    double denom = r * p + 2.0 * (1.0 - r);
    double num = r * cn + 2.0 * (1.0 - r);
    double mu_lrr = std::log2(std::max(num, 1e-6) / std::max(denom, 1e-6));
    double ll = log_norm_pdf(lrr, mu_lrr, std::max(sigma_lrr, 1e-4));

    if (n_snps > 0 && baf_alt && baf_dp) {
        double p_maj = (r * static_cast<double>(std::max(n_a, n_b)) + (1.0 - r)) / std::max(num, 1e-6);
        p_maj = clamp_prob(p_maj, 1e-9);
        double log_half = std::log(0.5);
        for (int64_t i = 0; i < n_snps; ++i) {
            int32_t d = baf_dp[i];
            if (d <= 0) continue;
            int32_t k = std::clamp(baf_alt[i], int32_t(0), d);
            ll += logsumexp2(
                log_half + log_binom_pmf(k, d, p_maj),
                log_half + log_binom_pmf(k, d, 1.0 - p_maj)
            );
        }
    }
    return ll;
}

// Canonical 25-point VAF quadrature grid covering [0.0005, 0.96]
inline constexpr int kVafGrid = 25;
inline constexpr std::array<double, kVafGrid> kVafPts = {
    0.0005, 0.001, 0.002, 0.0035, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03,
    0.045, 0.06, 0.08, 0.10, 0.13, 0.17, 0.22, 0.28, 0.35, 0.42,
    0.50, 0.60, 0.72, 0.85, 0.96
};

inline double log_beta_prior_unnorm(double f, double a, double b) {
    return (a - 1.0) * std::log(f) + (b - 1.0) * std::log1p(-f);
}

inline std::array<double, kVafGrid> make_vaf_logw(double a, double b) {
    std::array<double, kVafGrid> lw{};
    for (int i = 0; i < kVafGrid; ++i) {
        double lo = (i == 0) ? 0.0 : 0.5 * (kVafPts[i - 1] + kVafPts[i]);
        double hi = (i == kVafGrid - 1) ? 1.0 : 0.5 * (kVafPts[i] + kVafPts[i + 1]);
        double df = std::max(1e-6, hi - lo);
        lw[i] = log_beta_prior_unnorm(kVafPts[i], a, b) + std::log(df);
    }
    double z = logsumexp_arr(lw.data(), kVafGrid);
    for (int i = 0; i < kVafGrid; ++i) lw[i] -= z;
    return lw;
}


// Exact untruncated Negative Binomial log PMF:
//   n_alt | t_alt ~ NegBin(r = t_alt + 0.5, p = T / (T + N)) under Poisson-Gamma(0.5, 0) Jeffreys prior.
inline double log_negbin_pmf(int32_t k, double r, double p) noexcept {
    if (k < 0 || r <= 0.0) return kNegInf;
    const double pc = clamp_prob(p, 1e-12);
    return std::lgamma(static_cast<double>(k) + r) - std::lgamma(r) - lgamma_int(k + 1)
         + r * std::log(pc) + static_cast<double>(k) * std::log1p(-pc);
}

struct ChannelModel {
    std::array<double, 12> eps_f1r2{};
    std::array<double, 12> eps_f2r1{};
    std::array<double, 12> kappa_sub{};
    // Optional normal-masked tumor-channel dispersion per directed substitution (0 = use kappa_sub).
    std::array<double, 12> kappa_sub_tumor{};
    std::array<double, 12> eps_n{};
    std::array<double, 12> kappa_n{};
    // Log prior odds boost for orientation-biased damage channels per directed substitution (learned via EM)
    std::array<double, 12> log_prior_orient_f1r2{};
    std::array<double, 12> log_prior_orient_f2r1{};

    // 4-bin tandem-repeat stratified rates (0=unique, 1=mild, 2=moderate, 3=long STR/homopolymer)
    std::array<double, 4> rep_snv_mult{};
    std::array<double, 4> rep_snv_kappa{};
    std::array<double, 4> eps_ins{};
    std::array<double, 4> kappa_ins{};
    std::array<double, 4> eps_del{};
    std::array<double, 4> kappa_del{};
    std::array<double, 4> eps_ins_n{};
    std::array<double, 4> eps_del_n{};
    // Multi-base (|len| >= 2) empirical indel error rates per repeat bin (distinct from 1-bp indel error).
    std::array<double, 4> eps_ins_long{};
    std::array<double, 4> eps_del_long{};

    // Empirical high-Q (q_eff >= 30) error-rate multipliers:
    // end_err_mult: ed <= 3, 4..11, >= 12 (interior anchored at 1.0)
    // bq_err_mult:  q_eff 30..34, 35..39, >= 40 (relative to interior q_eff >= 30 mean)
    std::array<double, 3> end_err_mult{1.0, 1.0, 1.0};
    std::array<double, 3> bq_err_mult{1.0, 1.0, 1.0};
    double eps_q20 = 0.004;
    // Empirical paired-end fragment-length center and robust scale (1.4826 * MAD) from normal proper pairs.
    double isize_median = 350.0;
    double isize_sigma = 80.0;

    double bg_f1r2 = 0.5;
    double bg_fwd = 0.5;
    // Library-wide callable-reference locus-geometry priors (Beta/Dirichlet method-of-moments)
    double str_prior_p = 0.5;
    double str_prior_t = 4.0;
    std::array<double, 3> end_prior_p{0.0625, 0.1125, 0.825};
    double end_prior_t = 4.0;
    double eps_ss = 0.002;
    double eps_dup = 1e-6;
    double kappa_dup = 1e5;
    double tin_fraction = 0.0;

    bool has_umi = false;
    bool duplex_detected = false;
    bool tumor_no_qual = false;
    bool tumor_unmarked_dups = false;
    bool normal_unmarked_dups = false;
    double tumor_est_dup_rate = 0.0;
    double normal_est_dup_rate = 0.0;
    uint64_t cal_dup_pairs = 0;
    uint64_t cal_ss_mols = 0;
    uint64_t cal_disc_pairs = 0;

    // 7-component read-level EM mixture weights:
    // [true_mol, seq_err, orient_F1R2, orient_F2R1, end_err, map_err, clip_err]

    // Genomic locus priors (log scale handled during scoring)
    double pi_som = 1.5e-6;
    double pi_som_indel = 1.5e-6;
    double vaf_alpha = 0.7;
    double vaf_beta = 1.4;
    std::array<double, kVafGrid> lw_som{};
    double pi_germ_het = 7e-4;
    double pi_germ_hom = 3e-4;
    double pi_art_base = 1e-7;
    double pi_art_orient = 1e-7;
    double pi_art_strand = 1e-7;
    double pi_art_end = 1e-7;
    double pi_art_shared = 5e-7;
    double pi_art_shared_indel = 5e-7;
    double pi_art_shared_abs = 1e-8;
    double pi_art_shared_abs_indel = 1e-8;

    ChannelModel() {
        eps_f1r2.fill(5e-4);
        eps_f2r1.fill(5e-4);
        kappa_sub.fill(800.0);
        eps_n.fill(5e-4);
        kappa_n.fill(800.0);
        log_prior_orient_f1r2.fill(std::log(1e-7));
        log_prior_orient_f2r1.fill(std::log(1e-7));
        rep_snv_mult = {1.0, 2.0, 8.0, 25.0};
        rep_snv_kappa = {3000.0, 500.0, 50.0, 12.0};
        eps_ins = {1e-4, 6e-4, 5e-3, 3e-2};
        eps_del = {1.2e-4, 8e-4, 6e-3, 4e-2};
        kappa_ins = {500.0, 140.0, 22.0, 6.0};
        kappa_del = {450.0, 120.0, 20.0, 5.0};
        eps_ins_n = eps_ins;
        eps_del_n = eps_del;
        eps_ins_long = eps_ins;
        eps_del_long = eps_del;
        lw_som = make_vaf_logw(vaf_alpha, vaf_beta);
    }
};

struct LocusCounts {
    bool is_indel = false;
    bool is_del = false;
    bool has_normal = false;
    int ref_idx = 0;
    int alt_idx = 1;
    int hplen = 1;
    int rep_bin = 0;
    int indel_len = 1;

    // Single-strand (post-MI/QNAME collapse) quality-stratified counts (ref + primary alt)
    std::array<int32_t, 3> k_q{};  // q_eff <10, 10..19, 20..29
    std::array<int32_t, 3> n_q{};
    int32_t k_q3_f1r2 = 0;
    int32_t n_q3_f1r2 = 0;
    int32_t k_q3_f2r1 = 0;
    int32_t n_q3_f2r1 = 0;
    // Optional 3x3 (bq_tier * 3 + end_bin) decomposition of q_eff >= 30 single-strand counts
    // bq_tier: 0=30..34, 1=35..39, 2=>=40; end_bin: 0=0..3, 1=4..11, 2=>=12
    std::array<int32_t, 9> k_q3_f1_g{};
    std::array<int32_t, 9> n_q3_f1_g{};
    std::array<int32_t, 9> k_q3_f2_g{};
    std::array<int32_t, 9> n_q3_f2_g{};

    // Summary counts (SS only)
    int32_t t_ss_ref = 0;
    int32_t t_ss_alt = 0;
    int32_t t_other_alt = 0;
    int32_t t_del_span = 0;

    // Orientation & strand (SS only)
    int32_t t_alt_f1r2 = 0;
    int32_t t_alt_f2r1 = 0;
    int32_t t_ref_f1r2 = 0;
    int32_t t_ref_f2r1 = 0;
    int32_t t_alt_fwd = 0;
    int32_t t_alt_rev = 0;
    int32_t t_ref_fwd = 0;
    int32_t t_ref_rev = 0;
    // Optional read-end-stratified (end_b: 0=0..3, 1=4..11, 2=>=12) single-strand counts (tumor + normal ref)
    std::array<int32_t, 3> t_alt_fwd_e{};
    std::array<int32_t, 3> t_alt_rev_e{};
    std::array<int32_t, 3> t_ref_fwd_e{};
    std::array<int32_t, 3> t_ref_rev_e{};
    int32_t n_ref_fwd = 0;
    int32_t n_ref_rev = 0;
    std::array<int32_t, 3> n_ref_fwd_e{};
    std::array<int32_t, 3> n_ref_rev_e{};
    std::array<int32_t, 3> n_end_ref{};

    // 3-bin covariate histograms (SS + duplex combined)
    // bin 0 = severe artifact-prone, bin 1 = moderate, bin 2 = clean
    std::array<int32_t, 3> end_ref{};
    std::array<int32_t, 3> end_alt{};
    std::array<int32_t, 3> clip_ref{};
    std::array<int32_t, 3> clip_alt{};
    std::array<int32_t, 3> bq_ref{};
    std::array<int32_t, 3> bq_alt{};
    std::array<int32_t, 3> mq_ref{};
    std::array<int32_t, 3> mq_alt{};
    std::array<int32_t, 3> nm_ref{};
    std::array<int32_t, 3> nm_alt{};

    // Duplex-confirmed counts (when /A and /B strands of same MI prefix are both observed)
    int32_t t_n_dup = 0;       // concordant duplex (ref + primary alt)
    int32_t t_k_dup = 0;       // concordant duplex carrying primary alt
    int32_t t_k_disc = 0;      // strand-discordant duplex where one strand carries primary alt
    int32_t t_n_dup_tot = 0;   // total paired duplex molecules (concordant + discordant)

    // Normal counts (post-MI/QNAME collapse)
    int32_t n_dp = 0;
    int32_t n_alt = 0;
    int32_t n_nearby_indel = 0;
    double log_tn_loc = 0.0;  // Local callable-site expected log(td/nd) over td>0 && nd>0
};

struct LocusScore {
    double log_bf = -100.0;
    double post = 0.0;
    double ll_somatic = kNegInf;
    double ll_null = kNegInf;
    double ll_germ = kNegInf;
    double ll_art = kNegInf;
    double vaf_hat = 0.0;
    float post_orient = 0.0f;
    float post_strand = 0.0f;
    float post_end = 0.0f;
    float post_shared = 0.0f;
    float post_shared_abs = 0.0f;
    FilterCode filter = FilterCode::LOW_EV;
};

struct ChannelLogPriors {
    double lp_null_snv = 0.0, lp_null_ind = 0.0;
    double lp_som_snv = 0.0, lp_som_ind = 0.0;
    double lp_ghet = 0.0, lp_ghom = 0.0;
    double lp_art = 0.0, lp_or = 0.0, lp_str_snv = 0.0, lp_end_snv = 0.0;
    double lp_sh_snv = 0.0, lp_sh_ind = 0.0;
    double lp_sh_abs_snv = 0.0, lp_sh_abs_ind = 0.0;
    double lp_ssd_snv = 0.0, lp_ssd_ind = 0.0;
    double lp_non_som_snv = 0.0, lp_non_som_ind = 0.0;
    std::array<double, 12> lp_of1{};
    std::array<double, 12> lp_of2{};

    static ChannelLogPriors from(const ChannelModel& ch) noexcept {
        ChannelLogPriors p;
        p.lp_null_snv = std::log(std::max(1e-6, 1.0 - ch.pi_som - ch.pi_germ_het - ch.pi_germ_hom));
        p.lp_null_ind = std::log(std::max(1e-6, 1.0 - ch.pi_som_indel - ch.pi_germ_het - ch.pi_germ_hom));
        p.lp_som_snv = std::log(std::max(1e-12, ch.pi_som));
        p.lp_som_ind = std::log(std::max(1e-12, ch.pi_som_indel));
        p.lp_ghet = std::log(std::max(1e-12, ch.pi_germ_het));
        p.lp_ghom = std::log(std::max(1e-12, ch.pi_germ_hom));
        p.lp_art = std::log(std::max(1e-12, ch.pi_art_base));
        p.lp_or = std::log(std::max(1e-12, ch.pi_art_orient));
        p.lp_str_snv = std::log(std::max(1e-12, ch.pi_art_strand));
        p.lp_end_snv = std::log(std::max(1e-12, ch.pi_art_end));
        p.lp_sh_snv = std::log(std::max(1e-12, ch.pi_art_shared));
        p.lp_sh_ind = std::log(std::max(1e-12, ch.pi_art_shared_indel));
        p.lp_sh_abs_snv = std::log(std::max(1e-12, ch.pi_art_shared_abs));
        p.lp_sh_abs_ind = std::log(std::max(1e-12, ch.pi_art_shared_abs_indel));
        p.lp_ssd_snv = std::log(std::max(1e-12, ch.pi_som * 0.5));
        p.lp_ssd_ind = std::log(std::max(1e-12, ch.pi_som_indel * 0.5));
        auto lp_non_som = [](double pi_s) noexcept { return std::log1p(-std::clamp(pi_s, 1e-12, 0.999999)); };
        p.lp_non_som_snv = lp_non_som(ch.pi_som);
        p.lp_non_som_ind = lp_non_som(ch.pi_som_indel);
        for (int i = 0; i < 12; ++i) {
            p.lp_of1[i] = std::max(ch.log_prior_orient_f1r2[i], p.lp_or);
            p.lp_of2[i] = std::max(ch.log_prior_orient_f2r1[i], p.lp_or);
        }
        return p;
    }
};

inline const std::array<double, kVafGrid>& vaf_lw_art() {
    static const auto t = make_vaf_logw(0.8, 3.0);
    return t;
}
inline const std::array<double, kVafGrid>& vaf_lw_ghet_t() {
    static const auto t = make_vaf_logw(1.5, 1.5);
    return t;
}
inline const std::array<double, kVafGrid>& vaf_lw_ghet_to() {
    static const auto t = make_vaf_logw(35.0, 35.0);
    return t;
}
inline const std::array<double, kVafGrid>& vaf_lw_ghom() {
    static const auto t = make_vaf_logw(40.0, 1.2);
    return t;
}

// Symmetric tumor-only germline het VAF prior for allelic-imbalance minor BAF b_minor in (0, 0.5].
// Uses total concentration 70.0 so b_minor = 0.50 reduces identically to vaf_lw_ghet_to() = Beta(35, 35).
inline std::array<double, kVafGrid> make_sym_ghet_logw(double b_minor) {
    constexpr double kGhetConc = 70.0; // Matches existing diploid Beta(35, 35) concentration (35 + 35).
    const double b = std::min(0.5, clamp_prob(b_minor, 1e-6));
    const auto lw1 = make_vaf_logw(kGhetConc * b, kGhetConc * (1.0 - b));
    if (b >= 0.5 - 1e-9) return lw1;
    const auto lw2 = make_vaf_logw(kGhetConc * (1.0 - b), kGhetConc * b);
    std::array<double, kVafGrid> out{};
    const double lhalf = std::log(0.5);
    for (int i = 0; i < kVafGrid; ++i) {
        out[i] = logsumexp2(lhalf + lw1[i], lhalf + lw2[i]);
    }
    const double z = logsumexp_arr(out.data(), kVafGrid);
    for (int i = 0; i < kVafGrid; ++i) out[i] -= z;
    return out;
}

// Per-locus cached likelihood terms invariant across EB-EM prior (pi_*, lw_som) updates.
// Stores l_ss, l_dp, l_n_som separately to preserve exact left-to-right FP addition order.
struct SomaticLocusCache {
    bool valid = false;
    bool is_indel = false;
    bool has_normal = false;
    bool has_dup_tot = false;
    int si = 0;
    double vaf_hat = 0.0;
    double e_n = 0.0;
    double kap_n = 0.0;
    double n_ll_null = 0.0;
    double ss_ll_null = 0.0;
    double dup_ll_null = 0.0;
    double base_tail = 0.0;
    double ll_null = 0.0;
    double ll_ghet = 0.0;
    double ll_ghom = 0.0;
    double ll_art_of1 = 0.0, ll_art_of2 = 0.0, ll_art_sf = 0.0, ll_art_sr = 0.0;
    double ll_art_end = 0.0, ll_art_clip = 0.0, ll_art_bq = 0.0, ll_art_mq = 0.0;
    double ll_art_nm = 0.0, ll_art_multi = 0.0, ll_art_shared = kNegInf, ll_art_shared_abs = kNegInf, ll_art_ss_dmg = kNegInf;
    double ll_art_all = kNegInf;
    double ll_art_shared_abs_base = kNegInf;
    double max_art = kNegInf;
    // Covariate / multi-allelic differences retained for exact zero-lgamma tumor-only scoring in TiN pool.
    double d_of1 = 0.0, d_of2 = 0.0, d_sf = 0.0, d_sr = 0.0;
    double d_end = 0.0, d_clip = 0.0, d_bq = 0.0, d_mq = 0.0, d_nm = 0.0;
    double d_multi = 0.0, d_disc = 0.0;
    std::array<double, kVafGrid> l_ss{};
    std::array<double, kVafGrid> l_dp{};
    std::array<double, kVafGrid> l_n_som{};
};

inline double log_betabinom_kap500(int64_t k, int64_t n, double p, double comb, double t3_500) noexcept {
    constexpr double kKapSom = 500.0; // Existing somatic Beta-Binomial concentration shared with score_somatic_locus.
    const double tiny = 1e-300;
    double alpha = kKapSom * p;
    double beta = kKapSom * (1.0 - p);
    double a = (std::isfinite(alpha) && alpha > tiny) ? alpha : tiny;
    double b = (std::isfinite(beta) && beta > tiny) ? beta : tiny;
    double ab = a + b;
    double t1 = (k > 0) ? (std::lgamma(static_cast<double>(k) + a) - std::lgamma(a)) : 0.0;
    double t2 = (k < n) ? (std::lgamma(static_cast<double>(n - k) + b) - std::lgamma(b)) : 0.0;
    double t3 = (ab == kKapSom) ? t3_500 : (std::lgamma(static_cast<double>(n) + ab) - std::lgamma(ab));
    double out = comb + t1 + t2 - t3;
    if (!std::isfinite(out)) {
        return log_binom_pmf(k, n, a / ab);
    }
    return out;
}

inline void build_somatic_cache(const LocusCounts& c, const ChannelModel& ch, SomaticLocusCache& out) {
    out.valid = false;
    int32_t t_alt_tot = c.t_ss_alt + c.t_k_dup;
    int32_t t_ref_tot = c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
    int32_t t_dp_tot = t_alt_tot + t_ref_tot;
    out.vaf_hat = (t_dp_tot > 0) ? static_cast<double>(t_alt_tot) / static_cast<double>(t_dp_tot) : 0.0;
    if (t_dp_tot <= 0 || t_alt_tot <= 0) return;

    out.valid = true;
    out.is_indel = c.is_indel;
    out.has_normal = c.has_normal;
    out.has_dup_tot = (c.t_n_dup_tot > 0);
    int rb = std::clamp(c.rep_bin, 0, 3);
    int si = sub_idx(c.ref_idx, c.alt_idx);
    out.si = si;

    double e_f1, e_f2, kap, e_n, kap_n;
    if (c.is_indel) {
        const bool long_ind = (c.indel_len >= 2);
        if (long_ind) {
            e_f1 = c.is_del ? ch.eps_del_long[rb] : ch.eps_ins_long[rb];
        } else {
            e_f1 = c.is_del ? ch.eps_del[rb] : ch.eps_ins[rb];
        }
        e_f2 = e_f1;
        kap = c.is_del ? ch.kappa_del[rb] : ch.kappa_ins[rb];
        e_n = c.is_del ? ch.eps_del_n[rb] : ch.eps_ins_n[rb];
        kap_n = std::max(15.0, kap);
    } else {
        double rm = std::max(1.0, ch.rep_snv_mult[rb]);
        e_f1 = std::clamp(ch.eps_f1r2[si] * rm, 2.0e-5, 0.25);
        e_f2 = std::clamp(ch.eps_f2r1[si] * rm, 2.0e-5, 0.25);
        double kap_t = (ch.kappa_sub_tumor[si] > 0.0)
            ? std::min(ch.kappa_sub[si], ch.kappa_sub_tumor[si])
            : ch.kappa_sub[si];
        kap = (rb == 0) ? kap_t : std::min(kap_t, ch.rep_snv_kappa[rb]);
        e_n = std::clamp(ch.eps_n[si] * std::sqrt(rm), 1e-4, 0.25);
        kap_n = std::min(ch.kappa_n[si], (rb == 0) ? ch.kappa_n[si] : std::max(40.0, ch.rep_snv_kappa[rb]));
    }
    out.e_n = e_n;
    out.kap_n = kap_n;

    const double eq2_base = std::clamp(ch.eps_q20, 2e-4, 0.05);
    const double e_q[3] = {0.42, 0.04, std::max(eq2_base, 0.5 * (e_f1 + e_f2))};
    const double k_q_kap[3] = {20.0, 100.0, std::min(kap, 400.0)};
    (void)k_q_kap[2];

    const int32_t n_q2_eff = c.n_q[2] + std::max<int32_t>(0, c.t_del_span);
    const int32_t n_hi = c.n_q3_f1r2 + c.n_q3_f2r1 + n_q2_eff;
    const int32_t k_hi = c.k_q3_f1r2 + c.k_q3_f2r1 + c.k_q[2];
    // Binomial coefficients for the 3 high-Q bins
    const double lc_hi_sub = log_binom_coeff(n_q2_eff, c.k_q[2])
                           + log_binom_coeff(c.n_q3_f1r2, c.k_q3_f1r2)
                           + log_binom_coeff(c.n_q3_f2r1, c.k_q3_f2r1);
    double e_f1_bar = e_f1;
    double e_f2_bar = e_f2;
    double hi_ll_null = 0.0;
    if (n_hi > 0) {
        const double e_lo_base = c.is_indel ? 1.0e-6 : 2.0e-5;
        const double e_lo_eff = c.is_indel ? 1.0e-6 : 1.5e-5;
        const double e_base = std::clamp(0.5 * (e_f1 + e_f2), e_lo_base, 0.25);
        double M = 0.0;
        double sum_lm = 0.0;
        auto accum_orient = [&](int32_t k_tot, int32_t n_tot,
                                const std::array<int32_t, 9>& kg,
                                const std::array<int32_t, 9>& ng,
                                double e0) -> double {
            if (n_tot <= 0) return e0;
            int32_t gn = 0;
            if (!c.is_indel) {
                for (int i = 0; i < 9; ++i) gn += ng[i];
            }
            double m_o = 0.0;
            if (!c.is_indel && gn == n_tot) {
                for (int qb = 0; qb < 3; ++qb) {
                    double bm = std::max(1e-3, ch.bq_err_mult[qb]);
                    for (int eb = 0; eb < 3; ++eb) {
                        int idx = qb * 3 + eb;
                        if (ng[idx] <= 0) continue;
                        double em = std::max(1e-3, ch.end_err_mult[eb]);
                        double eff_e = std::clamp(e0 * bm * em, e_lo_eff, 0.50);
                        double mc = eff_e / e_base;
                        m_o += static_cast<double>(ng[idx]) * mc;
                        if (kg[idx] > 0) sum_lm += static_cast<double>(kg[idx]) * std::log(mc);
                    }
                }
            } else {
                double eff_e = std::clamp(e0, e_lo_eff, 0.50);
                double mc = eff_e / e_base;
                m_o = static_cast<double>(n_tot) * mc;
                if (k_tot > 0) sum_lm += static_cast<double>(k_tot) * std::log(mc);
            }
            M += m_o;
            return std::clamp(e_base * (m_o / static_cast<double>(n_tot)), e_lo_eff, 0.25);
        };
        e_f1_bar = accum_orient(c.k_q3_f1r2, c.n_q3_f1r2, c.k_q3_f1_g, c.n_q3_f1_g, e_f1);
        e_f2_bar = accum_orient(c.k_q3_f2r1, c.n_q3_f2r1, c.k_q3_f2_g, c.n_q3_f2_g, e_f2);
        if (n_q2_eff > 0) {
            double eff_e2 = std::clamp(e_q[2], e_lo_eff, 0.50);
            double mc2 = eff_e2 / e_base;
            M += static_cast<double>(n_q2_eff) * mc2;
            if (c.k_q[2] > 0) sum_lm += static_cast<double>(c.k_q[2]) * std::log(mc2);
        }
        double kap_eff = kap;
        if (c.is_indel && c.has_normal && c.n_dp > 0) {
            const int32_t n_ind_any = std::clamp(std::max(c.n_alt, c.n_nearby_indel), 0, c.n_dp);
            kap_eff = kap + static_cast<double>(c.n_dp) * std::exp(-static_cast<double>(n_ind_any));
        }
        double a0 = kap_eff * e_base;
        double dn = static_cast<double>(n_hi);
        hi_ll_null = log_betabinom(k_hi, n_hi, a0, kap_eff * (1.0 - e_base))
                   - log_binom_coeff(n_hi, k_hi)
                   + sum_lm
                   - (a0 + static_cast<double>(k_hi)) * (std::log(kap_eff + M) - std::log(kap_eff + dn));
    }

    double ss_null = 0.0;
    for (int b = 0; b < 2; ++b) {
        if (c.n_q[b] > 0) {
            ss_null += log_betabinom(c.k_q[b], c.n_q[b], k_q_kap[b] * e_q[b], k_q_kap[b] * (1.0 - e_q[b]));
        }
    }
    ss_null += hi_ll_null;
    out.ss_ll_null = ss_null;

    // Precompute exact binomial coeffs and lgamma(n + 500) - lgamma(500) once across all 25 VAF points
    const double lg500 = lgamma_int(500);
    const double t3_q[3] = {
        (c.n_q[0] > 0) ? (lgamma_int(c.n_q[0] + 500) - lg500) : 0.0,
        (c.n_q[1] > 0) ? (lgamma_int(c.n_q[1] + 500) - lg500) : 0.0,
        (n_q2_eff > 0) ? (lgamma_int(n_q2_eff + 500) - lg500) : 0.0
    };
    const double t3_f1 = (c.n_q3_f1r2 > 0) ? (lgamma_int(c.n_q3_f1r2 + 500) - lg500) : 0.0;
    const double t3_f2 = (c.n_q3_f2r1 > 0) ? (lgamma_int(c.n_q3_f2r1 + 500) - lg500) : 0.0;
    // Clamp k into [0, n] identically to log_betabinom for direct fast helper
    const int64_t kq_c[3] = {
        std::clamp<int64_t>(c.k_q[0], 0, std::max<int32_t>(0, c.n_q[0])),
        std::clamp<int64_t>(c.k_q[1], 0, std::max<int32_t>(0, c.n_q[1])),
        std::clamp<int64_t>(c.k_q[2], 0, std::max<int32_t>(0, n_q2_eff))
    };
    const int64_t kf1_c = std::clamp<int64_t>(c.k_q3_f1r2, 0, std::max<int32_t>(0, c.n_q3_f1r2));
    const int64_t kf2_c = std::clamp<int64_t>(c.k_q3_f2r1, 0, std::max<int32_t>(0, c.n_q3_f2r1));
    const double comb_q_c[3] = {
        (c.n_q[0] > 0) ? log_binom_coeff(c.n_q[0], kq_c[0]) : 0.0,
        (c.n_q[1] > 0) ? log_binom_coeff(c.n_q[1], kq_c[1]) : 0.0,
        (n_q2_eff > 0) ? log_binom_coeff(n_q2_eff, kq_c[2]) : 0.0
    };
    const double comb_f1_c = (c.n_q3_f1r2 > 0) ? log_binom_coeff(c.n_q3_f1r2, kf1_c) : 0.0;
    const double comb_f2_c = (c.n_q3_f2r1 > 0) ? log_binom_coeff(c.n_q3_f2r1, kf2_c) : 0.0;

    double dup_ll_null = (c.t_n_dup > 0)
        ? log_betabinom(c.t_k_dup, c.t_n_dup, ch.kappa_dup * ch.eps_dup, ch.kappa_dup * (1.0 - ch.eps_dup))
        : 0.0;
    out.dup_ll_null = dup_ll_null;

    double n_ll_null = (c.has_normal && c.n_dp > 0)
        ? log_betabinom(c.n_alt, c.n_dp, kap_n * e_n, kap_n * (1.0 - e_n))
        : 0.0;
    out.n_ll_null = n_ll_null;

    int32_t n_non_alt1 = t_alt_tot + t_ref_tot + c.t_other_alt;
    double e_other = std::clamp(e_f1 + e_f2, 8e-4, 0.25);
    double ll_other_shared = (n_non_alt1 > 0)
        ? log_betabinom(c.t_other_alt, n_non_alt1, kap * e_other, kap * (1.0 - e_other))
        : 0.0;
    double ll_other_multi = (n_non_alt1 > 0)
        ? log_betabinom(c.t_other_alt, n_non_alt1, 1.0, 4.0)
        : 0.0;

    double kap_disc = 500.0;
    double ll_disc_shared = (c.t_n_dup_tot > 0)
        ? log_betabinom(c.t_k_disc, c.t_n_dup_tot, kap_disc * ch.eps_ss, kap_disc * (1.0 - ch.eps_ss))
        : 0.0;
    double ll_disc_art = (c.t_n_dup_tot > 0)
        ? log_betabinom(c.t_k_disc, c.t_n_dup_tot, 1.0, 10.0)
        : 0.0;

    int32_t n_alt_ss = c.t_alt_f1r2 + c.t_alt_f2r1;
    double cov_orient_shared = (n_alt_ss > 0)
        ? log_betabinom(c.t_alt_f1r2, n_alt_ss, 2.0 + c.t_ref_f1r2, 2.0 + c.t_ref_f2r1)
        : 0.0;
    double cov_orient_f1 = (n_alt_ss > 0)
        ? log_betabinom(c.t_alt_f1r2, n_alt_ss, 12.0, 0.5)
        : 0.0;
    double cov_orient_f2 = (n_alt_ss > 0)
        ? log_betabinom(c.t_alt_f1r2, n_alt_ss, 0.5, 12.0)
        : 0.0;

    // Library-learned locus-geometry Beta-Binomial / Dirichlet-Multinomial model pooling tumor + normal reference reads
    // for strand (read-end stratified) and read-end geometry (F1R2/F2R1 orient stays strictly tumor-ref-only!).
    constexpr double kCovArtOdds = 24.0;
    const double sp = clamp_prob(ch.str_prior_p, 1e-3);
    const double st_c = std::max(0.05, ch.str_prior_t);
    const double str_a0 = sp * st_c;
    const int32_t k_fwd_str = std::max<int32_t>(0, c.t_alt_fwd);
    const int32_t k_rev_str = std::max<int32_t>(0, c.t_alt_rev);
    const int32_t r_fwd_t = std::max<int32_t>(0, c.t_ref_fwd);
    const int32_t r_rev_t = std::max<int32_t>(0, c.t_ref_rev);
    const int32_t r_fwd_n = std::max<int32_t>(0, c.n_ref_fwd);
    const int32_t r_rev_n = std::max<int32_t>(0, c.n_ref_rev);
    const int32_t s_af = c.t_alt_fwd_e[0] + c.t_alt_fwd_e[1] + c.t_alt_fwd_e[2];
    const int32_t s_ar = c.t_alt_rev_e[0] + c.t_alt_rev_e[1] + c.t_alt_rev_e[2];
    const int32_t s_rf = c.t_ref_fwd_e[0] + c.t_ref_fwd_e[1] + c.t_ref_fwd_e[2];
    const int32_t s_rr = c.t_ref_rev_e[0] + c.t_ref_rev_e[1] + c.t_ref_rev_e[2];
    const int32_t s_nrf = c.n_ref_fwd_e[0] + c.n_ref_fwd_e[1] + c.n_ref_fwd_e[2];
    const int32_t s_nrr = c.n_ref_rev_e[0] + c.n_ref_rev_e[1] + c.n_ref_rev_e[2];
    const bool use_end_str = (s_af == k_fwd_str && s_ar == k_rev_str && s_rf == r_fwd_t && s_rr == r_rev_t
                              && s_nrf == r_fwd_n && s_nrr == r_rev_n && (s_af + s_ar) > 0);
    double cov_strand_shared = 0.0;
    double cov_strand_fwd = 0.0;
    double cov_strand_rev = 0.0;
    if (use_end_str) {
        for (int eb = 0; eb < 3; ++eb) {
            const int32_t kf = std::max<int32_t>(0, c.t_alt_fwd_e[eb]);
            const int32_t kr = std::max<int32_t>(0, c.t_alt_rev_e[eb]);
            const int32_t kt = kf + kr;
            if (kt <= 0) continue;
            // Two-level hierarchical cross-tube Beta prior: normal informs locus theta, bounded by cross-tube conc kTubeConc
            // so asymmetric normal depth never overrides balanced tumor reference reads while rescuing zero-tumor-ref loci.
            constexpr double kTubeConc = 8.0;
            const double rf_t = static_cast<double>(std::max<int32_t>(0, c.t_ref_fwd_e[eb]));
            const double rr_t = static_cast<double>(std::max<int32_t>(0, c.t_ref_rev_e[eb]));
            const double rf_n = static_cast<double>(std::max<int32_t>(0, c.n_ref_fwd_e[eb]));
            const double rr_n = static_cast<double>(std::max<int32_t>(0, c.n_ref_rev_e[eb]));
            const double n_n = rf_n + rr_n;
            const double p_n = (str_a0 + rf_n) / (st_c + n_n);
            const double w_p = (kTubeConc * (st_c + n_n)) / (kTubeConc + st_c + n_n);
            cov_strand_shared += log_betabinom(kf, kt, w_p * p_n + rf_t, w_p * (1.0 - p_n) + rr_t);
            cov_strand_fwd += log_betabinom(kf, kt, 12.0, 0.5);
            cov_strand_rev += log_betabinom(kf, kt, 0.5, 12.0);
        }
    } else {
        const int32_t n_alt_str = k_fwd_str + k_rev_str;
        if (n_alt_str > 0) {
            constexpr double kTubeConc = 8.0;
            const double n_n = static_cast<double>(r_fwd_n + r_rev_n);
            const double p_n = (str_a0 + static_cast<double>(r_fwd_n)) / (st_c + n_n);
            const double w_p = (kTubeConc * (st_c + n_n)) / (kTubeConc + st_c + n_n);
            cov_strand_shared = log_betabinom(k_fwd_str, n_alt_str, w_p * p_n + r_fwd_t, w_p * (1.0 - p_n) + r_rev_t);
            cov_strand_fwd = log_betabinom(k_fwd_str, n_alt_str, 12.0, 0.5);
            cov_strand_rev = log_betabinom(k_fwd_str, n_alt_str, 0.5, 12.0);
        }
    }

    // Factored read-end & soft-clip artifact models:
    // H_som pools tumor + normal ref read-end counts with library-learned (p_end, t_end);
    // H_art_end uses Binomial(bin 0+1 vs clean bin 2) * BetaBinom(bin 0 vs bin 1) so clean interior alt reads
    // strictly falsify H_art_end while preserving full power on read-end traps.
    const int32_t ea0 = std::max<int32_t>(0, c.end_alt[0]);
    const int32_t ea1 = std::max<int32_t>(0, c.end_alt[1]);
    const int32_t ea2 = std::max<int32_t>(0, c.end_alt[2]);
    const int32_t er0 = std::max<int32_t>(0, c.end_ref[0]);
    const int32_t er1 = std::max<int32_t>(0, c.end_ref[1]);
    const int32_t er2 = std::max<int32_t>(0, c.end_ref[2]);
    const double et_c = std::max(0.05, ch.end_prior_t);
    const int32_t k_e01 = ea0 + ea1;
    const int32_t k_etot = k_e01 + ea2;
    double cov_end_shared = log_dirmult3(
        ea0, ea1, ea2,
        std::max(1e-3, ch.end_prior_p[0]) * et_c + er0,
        std::max(1e-3, ch.end_prior_p[1]) * et_c + er1,
        std::max(1e-3, ch.end_prior_p[2]) * et_c + er2);
    double cov_end_art = (k_etot > 0)
        ? (log_binom_pmf(k_e01, k_etot, 10.0 / 10.25) + log_betabinom(ea0, k_e01, 6.5, 3.5))
        : 0.0;

    const int32_t ca0 = std::max<int32_t>(0, c.clip_alt[0]);
    const int32_t ca1 = std::max<int32_t>(0, c.clip_alt[1]);
    const int32_t ca2 = std::max<int32_t>(0, c.clip_alt[2]);
    const int32_t k_c01 = ca0 + ca1;
    const int32_t k_ctot = k_c01 + ca2;
    double cov_clip_shared = log_dirmult3(
        ca0, ca1, ca2,
        0.3 + c.clip_ref[0], 0.5 + c.clip_ref[1], 3.0 + c.clip_ref[2]);
    double cov_clip_art = (k_ctot > 0)
        ? (log_binom_pmf(k_c01, k_ctot, 10.5 / 10.9) + log_betabinom(ca0, k_c01, 9.0, 1.5))
        : 0.0;

    double cov_bq_shared = log_dirmult3(
        c.bq_alt[0], c.bq_alt[1], c.bq_alt[2],
        0.3 + c.bq_ref[0], 0.5 + c.bq_ref[1], 4.0 + c.bq_ref[2]);
    double cov_bq_art = log_dirmult3(
        c.bq_alt[0], c.bq_alt[1], c.bq_alt[2], 9.0, 2.0, 0.4);

    double cov_mq_shared = log_dirmult3(
        c.mq_alt[0], c.mq_alt[1], c.mq_alt[2],
        0.25 + 0.35 * c.mq_ref[0], 0.5 + 0.65 * c.mq_ref[1], 10.0 + c.mq_ref[2]);
    double cov_mq_art = log_dirmult3(
        c.mq_alt[0], c.mq_alt[1], c.mq_alt[2], 9.0, 2.0, 0.4);

    double cov_nm_shared = log_dirmult3(
        c.nm_alt[0], c.nm_alt[1], c.nm_alt[2],
        0.25 + 0.5 * c.nm_ref[0], 0.5 + c.nm_ref[1], 4.0 + c.nm_ref[2]);
    double cov_nm_art = log_dirmult3(
        c.nm_alt[0], c.nm_alt[1], c.nm_alt[2], 9.0, 2.0, 0.4);

    double cov_shared_sum = cov_orient_shared + cov_strand_shared + cov_end_shared
                          + cov_clip_shared + cov_bq_shared + cov_mq_shared + cov_nm_shared;

    const auto& lw_art = vaf_lw_art();
    const auto& lw_ghet = c.has_normal ? vaf_lw_ghet_t() : vaf_lw_ghet_to();
    const auto& lw_ghom = vaf_lw_ghom();

    std::array<double, kVafGrid> buf_art_all{}, buf_art_ss{}, buf_art_sh{}, buf_ghet{}, buf_ghom{};
    double tin = std::clamp(ch.tin_fraction, 0.0, 0.25);
    int32_t n_alt_shared = std::clamp(c.n_alt, int32_t(0), std::max(int32_t(0), c.n_dp));
    double n_ghet_ll = (c.has_normal && c.n_dp > 0) ? log_betabinom(c.n_alt, c.n_dp, 35.0, 35.0) : 0.0;
    double n_ghom_ll = (c.has_normal && c.n_dp > 0) ? log_betabinom(c.n_alt, c.n_dp, 40.0, 1.2) : 0.0;
    const bool has_tin = (c.has_normal && c.n_dp > 0 && tin > 1e-6);
    const double kn_tin = std::max(kap_n, 250.0);

    for (int i = 0; i < kVafGrid; ++i) {
        double f = kVafPts[i];
        double s = -lc_hi_sub;
        for (int b = 0; b < 3; ++b) {
            const int32_t nb = (b == 2) ? n_q2_eff : c.n_q[b];
            if (nb > 0) {
                double p = f * (1.0 - e_q[b]) + (1.0 - f) * e_q[b];
                s += log_betabinom_kap500(kq_c[b], nb, p, comb_q_c[b], t3_q[b]);
            }
        }
        if (c.n_q3_f1r2 > 0) {
            double p = f * (1.0 - e_f1_bar) + (1.0 - f) * e_f1_bar;
            s += log_betabinom_kap500(kf1_c, c.n_q3_f1r2, p, comb_f1_c, t3_f1);
        }
        if (c.n_q3_f2r1 > 0) {
            double p = f * (1.0 - e_f2_bar) + (1.0 - f) * e_f2_bar;
            s += log_betabinom_kap500(kf2_c, c.n_q3_f2r1, p, comb_f2_c, t3_f2);
        }
        double l_dp = 0.0;
        if (c.t_n_dup > 0) {
            double p = f * (1.0 - ch.eps_dup) + (1.0 - f) * ch.eps_dup;
            l_dp = log_binom_pmf(c.t_k_dup, c.t_n_dup, p);
        }
        double l_n_som = n_ll_null;
        if (has_tin) {
            double pn = clamp_prob(e_n + tin * f, 1e-6);
            l_n_som = log_betabinom(c.n_alt, c.n_dp, kn_tin * pn, kn_tin * (1.0 - pn));
        }
        out.l_ss[i] = s;
        out.l_dp[i] = l_dp;
        out.l_n_som[i] = l_n_som;
        buf_art_all[i] = lw_art[i] + s + l_dp + n_ll_null;
        buf_art_ss[i] = lw_art[i] + s + dup_ll_null + n_ll_null;
        if (c.has_normal && c.n_dp > 0) {
            double l_n_sh = log_binom_pmf(n_alt_shared, c.n_dp, clamp_prob(f * (1.0 - e_n) + (1.0 - f) * e_n, 1e-6));
            buf_art_sh[i] = lw_art[i] + s + l_dp + l_n_sh;
        } else {
            buf_art_sh[i] = kNegInf;
        }
        buf_ghet[i] = lw_ghet[i] + s + l_dp + n_ghet_ll;
        buf_ghom[i] = lw_ghom[i] + s + l_dp + n_ghom_ll;
    }

    double ll_y_null = ss_null + dup_ll_null + n_ll_null;
    double ll_y_art_all = logsumexp_arr(buf_art_all.data(), kVafGrid);
    double ll_y_art_ss = logsumexp_arr(buf_art_ss.data(), kVafGrid);
    double ll_y_art_sh = logsumexp_arr(buf_art_sh.data(), kVafGrid);
    double ll_y_ghet = logsumexp_arr(buf_ghet.data(), kVafGrid);
    double ll_y_ghom = logsumexp_arr(buf_ghom.data(), kVafGrid);

    double base_tail = ll_other_shared + ll_disc_shared + cov_shared_sum;
    out.base_tail = base_tail;
    out.ll_null = ll_y_null + base_tail;
    out.ll_ghet = ll_y_ghet + base_tail;
    out.ll_ghom = ll_y_ghom + base_tail;

    out.d_of1 = cov_orient_f1 - cov_orient_shared;
    out.d_of2 = cov_orient_f2 - cov_orient_shared;
    out.d_sf = cov_strand_fwd - cov_strand_shared;
    out.d_sr = cov_strand_rev - cov_strand_shared;
    out.d_end = cov_end_art - cov_end_shared;
    out.d_clip = cov_clip_art - cov_clip_shared;
    out.d_bq = cov_bq_art - cov_bq_shared;
    out.d_mq = cov_mq_art - cov_mq_shared;
    out.d_nm = cov_nm_art - cov_nm_shared;
    out.d_multi = ll_other_multi - ll_other_shared;
    out.d_disc = ll_disc_art - ll_disc_shared;

    out.ll_art_of1 = ll_y_art_ss + base_tail + out.d_of1;
    out.ll_art_of2 = ll_y_art_ss + base_tail + out.d_of2;
    out.ll_art_sf = ll_y_art_ss + base_tail + out.d_sf;
    out.ll_art_sr = ll_y_art_ss + base_tail + out.d_sr;
    out.ll_art_end = ll_y_art_all + base_tail + out.d_end;
    out.ll_art_clip = ll_y_art_all + base_tail + out.d_clip;
    out.ll_art_bq = ll_y_art_all + base_tail + out.d_bq;
    out.ll_art_mq = ll_y_art_all + base_tail + out.d_mq;
    out.ll_art_nm = ll_y_art_all + base_tail + out.d_nm;
    out.ll_art_multi = ll_y_art_ss + base_tail + out.d_multi;
    out.ll_art_all = ll_y_art_all + base_tail;
    const double log_w_sh_norm = std::log(kCovArtOdds + 2.0);
    const double d_str_sh_arr[3] = {
        std::log(kCovArtOdds) - log_w_sh_norm,
        out.d_sf - log_w_sh_norm,
        out.d_sr - log_w_sh_norm
    };
    const double d_str_sh = logsumexp_arr(d_str_sh_arr, 3);
    out.ll_art_shared = c.has_normal ? (ll_y_art_sh + base_tail + d_str_sh) : out.ll_art_all;
    if (c.has_normal && c.n_dp > 0) {
        const double mu_loc = std::isfinite(c.log_tn_loc) ? c.log_tn_loc : 0.0;
        const double p_tn = (mu_loc >= 0.0)
            ? (1.0 / (1.0 + std::exp(-mu_loc)))
            : (std::exp(mu_loc) / (1.0 + std::exp(mu_loc)));
        const double l_n_abs = log_negbin_pmf(n_alt_shared, static_cast<double>(t_alt_tot) + 0.5, p_tn);
        out.ll_art_shared_abs_base = (ll_y_art_all - n_ll_null) + base_tail + d_str_sh;
        out.ll_art_shared_abs = (ll_y_art_all - n_ll_null) + l_n_abs + base_tail + d_str_sh;
    } else {
        out.ll_art_shared_abs_base = kNegInf;
        out.ll_art_shared_abs = kNegInf;
    }
    out.ll_art_ss_dmg = (c.t_n_dup_tot > 0) ? (ll_y_art_ss + base_tail + out.d_disc) : kNegInf;

    double max_art = out.ll_art_of1;
    for (double v : {out.ll_art_of2, out.ll_art_sf, out.ll_art_sr, out.ll_art_end, out.ll_art_clip,
                     out.ll_art_bq, out.ll_art_mq, out.ll_art_nm, out.ll_art_multi,
                     out.ll_art_shared, out.ll_art_shared_abs, out.ll_art_ss_dmg}) {
        if (v > max_art) max_art = v;
    }
    out.max_art = max_art;
}

// Re-evaluate tumor-only germline het log-likelihood under a segment-specific symmetric BAF prior (zero lgamma calls).
inline double eval_to_ll_ghet_from_cache(
    const SomaticLocusCache& ca,
    const std::array<double, kVafGrid>& lw_ghet
) noexcept {
    if (!ca.valid) return kNegInf;
    std::array<double, kVafGrid> buf{};
    for (int i = 0; i < kVafGrid; ++i) {
        buf[i] = lw_ghet[i] + ca.l_ss[i] + ca.l_dp[i];
    }
    return logsumexp_arr(buf.data(), kVafGrid) + ca.base_tail;
}

inline void update_cache_tin(const LocusCounts& c, const ChannelModel& ch, SomaticLocusCache& out) {
    if (!out.valid || !c.has_normal || c.n_dp <= 0) return;
    double tin = std::clamp(ch.tin_fraction, 0.0, 0.25);
    if (tin <= 1e-6) {
        out.l_n_som.fill(out.n_ll_null);
        return;
    }
    double kn = std::max(out.kap_n, 250.0);
    for (int i = 0; i < kVafGrid; ++i) {
        double pn = clamp_prob(out.e_n + tin * kVafPts[i], 1e-6);
        out.l_n_som[i] = log_betabinom(c.n_alt, c.n_dp, kn * pn, kn * (1.0 - pn));
    }
}

// Optional per-locus Bayesian prior override for tumor-only population-AF (Hardy-Weinberg) and PON scoring.
struct LocusPriorOverride {
    bool active = false;
    bool in_pon = false;
    double lp_null = 0.0;
    double lp_ghet = 0.0;
    double lp_ghom = 0.0;
    double lp_sh = 0.0;
};

template <typename CacheLike>
inline LocusScore score_from_cache_impl(
    const CacheLike& ca,
    const double* l_dp_p,
    const double* l_ns_p,
    bool is_indel,
    int si,
    const std::array<double, kVafGrid>& lw_som,
    const ChannelLogPriors& pr,
    double* out_vaf_post = nullptr,
    const LocusPriorOverride* loc_pr = nullptr
) noexcept {
    LocusScore out;
    out.vaf_hat = ca.vaf_hat;
    std::array<double, kVafGrid> buf_som{};
    for (int i = 0; i < kVafGrid; ++i) {
        const double ld = l_dp_p ? l_dp_p[i] : 0.0;
        const double ln = l_ns_p ? l_ns_p[i] : ca.n_ll_null;
        buf_som[i] = lw_som[i] + ca.l_ss[i] + ld + ln;
    }
    double ll_y_som = logsumexp_arr(buf_som.data(), kVafGrid);
    if (out_vaf_post) {
        for (int i = 0; i < kVafGrid; ++i) {
            out_vaf_post[i] = std::isfinite(ll_y_som) ? std::exp(std::clamp(buf_som[i] - ll_y_som, -700.0, 0.0)) : 0.0;
        }
    }
    double ll_som = ll_y_som + ca.base_tail;

    double lp_null = is_indel ? pr.lp_null_ind : pr.lp_null_snv;
    double lp_som = is_indel ? pr.lp_som_ind : pr.lp_som_snv;
    double lp_ghet = pr.lp_ghet;
    double lp_ghom = pr.lp_ghom;
    double lp_str = is_indel ? pr.lp_art : pr.lp_str_snv;
    double lp_end = is_indel ? pr.lp_art : pr.lp_end_snv;
    double lp_of1 = is_indel ? pr.lp_art : pr.lp_of1[si];
    double lp_of2 = is_indel ? pr.lp_art : pr.lp_of2[si];
    double lp_sh = is_indel ? pr.lp_sh_ind : pr.lp_sh_snv;
    double lp_sh_abs = is_indel ? pr.lp_sh_abs_ind : pr.lp_sh_abs_snv;
    double lp_ssd = is_indel ? pr.lp_ssd_ind : pr.lp_ssd_snv;
    double lp_non_som = is_indel ? pr.lp_non_som_ind : pr.lp_non_som_snv;
    if (loc_pr != nullptr && loc_pr->active) {
        lp_null = loc_pr->lp_null;
        lp_ghet = loc_pr->lp_ghet;
        lp_ghom = loc_pr->lp_ghom;
        if (loc_pr->in_pon) lp_sh = loc_pr->lp_sh;
    }

    const double unnorm[17] = {
        lp_som + ll_som,
        lp_null + ca.ll_null,
        lp_ghet + ca.ll_ghet,
        lp_ghom + ca.ll_ghom,
        lp_of1 + ca.ll_art_of1,
        lp_of2 + ca.ll_art_of2,
        lp_str + ca.ll_art_sf,
        lp_str + ca.ll_art_sr,
        lp_end + ca.ll_art_end,
        pr.lp_art + ca.ll_art_clip,
        pr.lp_art + ca.ll_art_bq,
        pr.lp_art + ca.ll_art_mq,
        pr.lp_art + ca.ll_art_nm,
        pr.lp_art + ca.ll_art_multi,
        lp_sh + ca.ll_art_shared,
        lp_ssd + ca.ll_art_ss_dmg,
        lp_sh_abs + ca.ll_art_shared_abs,
    };
    static constexpr FilterCode codes[17] = {
        FilterCode::PASS,
        FilterCode::LOW_EV,
        FilterCode::GERMLINE,
        FilterCode::GERMLINE,
        FilterCode::ARTIFACT_ORIENT,
        FilterCode::ARTIFACT_ORIENT,
        FilterCode::ARTIFACT_STRAND,
        FilterCode::ARTIFACT_STRAND,
        FilterCode::ARTIFACT_END,
        FilterCode::ARTIFACT_CLIP,
        FilterCode::ARTIFACT_BQ,
        FilterCode::ARTIFACT_MAPQ,
        FilterCode::ARTIFACT_MAPQ,
        FilterCode::ARTIFACT_MULTI,
        FilterCode::ARTIFACT_SHARED,
        FilterCode::ARTIFACT_DUP,
        FilterCode::ARTIFACT_SHARED,
    };

    double u_sym[17];
    for (int k = 0; k < 17; ++k) u_sym[k] = unnorm[k];
    if (u_sym[4] > u_sym[5]) std::swap(u_sym[4], u_sym[5]);
    if (u_sym[6] > u_sym[7]) std::swap(u_sym[6], u_sym[7]);
    double logZ = logsumexp_arr(u_sym, 17);
    double log_non_som = logsumexp_arr(u_sym + 1, 16);
    double post = std::isfinite(logZ) ? std::exp(std::clamp(unnorm[0] - logZ, -700.0, 0.0)) : 0.0;

    int best_i = 0;
    double best_v = unnorm[0];
    for (int i = 1; i < 17; ++i) {
        if (unnorm[i] > best_v) {
            best_v = unnorm[i];
            best_i = i;
        }
    }
    if (best_i == 0 && post < 0.5) {
        int bi2 = 1;
        for (int i = 2; i < 17; ++i) {
            if (unnorm[i] > unnorm[bi2]) bi2 = i;
        }
        best_i = bi2;
    }

    double ll_non_som = log_non_som - lp_non_som;
    out.ll_somatic = ll_som;
    out.ll_null = ca.ll_null;
    out.ll_germ = std::max(ca.ll_ghet, ca.ll_ghom);
    out.ll_art = ca.max_art;
    out.log_bf = std::isfinite(ll_som - ll_non_som) ? std::clamp(ll_som - ll_non_som, -1e6, 1e6) : -1e6;
    out.post = post;
    if (std::isfinite(logZ)) {
        out.post_orient = static_cast<float>(std::exp(std::clamp(logsumexp2(unnorm[4], unnorm[5]) - logZ, -700.0, 0.0)));
        out.post_strand = static_cast<float>(std::exp(std::clamp(logsumexp2(unnorm[6], unnorm[7]) - logZ, -700.0, 0.0)));
        out.post_end = static_cast<float>(std::exp(std::clamp(unnorm[8] - logZ, -700.0, 0.0)));
        out.post_shared = static_cast<float>(std::exp(std::clamp(unnorm[14] - logZ, -700.0, 0.0)));
        out.post_shared_abs = static_cast<float>(std::exp(std::clamp(unnorm[16] - logZ, -700.0, 0.0)));
    }
    out.filter = (post >= 0.5) ? FilterCode::PASS : codes[best_i];
    return out;
}

inline LocusScore score_from_cache(
    const SomaticLocusCache& ca,
    const std::array<double, kVafGrid>& lw_som,
    const ChannelLogPriors& pr,
    double* out_vaf_post = nullptr,
    const LocusPriorOverride* loc_pr = nullptr
) noexcept {
    if (!ca.valid) {
        LocusScore out;
        out.vaf_hat = ca.vaf_hat;
        out.log_bf = -50.0;
        out.post = 0.0;
        out.filter = FilterCode::LOW_EV;
        return out;
    }
    return score_from_cache_impl(ca, ca.l_dp.data(), ca.l_n_som.data(), ca.is_indel, ca.si, lw_som, pr, out_vaf_post, loc_pr);
}

// Fast exact tumor-only log-likelihoods (ll_som, ll_null, ll_art) from an existing SomaticLocusCache (zero lgamma calls).
inline void tumor_only_lls_from_cache(
    const SomaticLocusCache& ca,
    const std::array<double, kVafGrid>& lw_som,
    double& ll_som_out,
    double& ll_null_out,
    double& ll_art_out
) noexcept {
    if (!ca.valid) {
        ll_som_out = ll_null_out = ll_art_out = kNegInf;
        return;
    }
    const auto& lw_art = vaf_lw_art();
    std::array<double, kVafGrid> buf_som{}, buf_art_all{}, buf_art_ss{};
    for (int i = 0; i < kVafGrid; ++i) {
        buf_som[i] = lw_som[i] + ca.l_ss[i] + ca.l_dp[i];
        buf_art_all[i] = lw_art[i] + ca.l_ss[i] + ca.l_dp[i];
        buf_art_ss[i] = lw_art[i] + ca.l_ss[i] + ca.dup_ll_null;
    }
    double ll_y_null = ca.ss_ll_null + ca.dup_ll_null;
    double ll_y_som = logsumexp_arr(buf_som.data(), kVafGrid);
    double ll_y_art_all = logsumexp_arr(buf_art_all.data(), kVafGrid);
    double ll_y_art_ss = logsumexp_arr(buf_art_ss.data(), kVafGrid);
    ll_null_out = ll_y_null + ca.base_tail;
    ll_som_out = ll_y_som + ca.base_tail;
    double a_of1 = ll_y_art_ss + ca.base_tail + ca.d_of1;
    double a_of2 = ll_y_art_ss + ca.base_tail + ca.d_of2;
    double a_sf = ll_y_art_ss + ca.base_tail + ca.d_sf;
    double a_sr = ll_y_art_ss + ca.base_tail + ca.d_sr;
    double a_end = ll_y_art_all + ca.base_tail + ca.d_end;
    double a_clip = ll_y_art_all + ca.base_tail + ca.d_clip;
    double a_bq = ll_y_art_all + ca.base_tail + ca.d_bq;
    double a_mq = ll_y_art_all + ca.base_tail + ca.d_mq;
    double a_nm = ll_y_art_all + ca.base_tail + ca.d_nm;
    double a_multi = ll_y_art_ss + ca.base_tail + ca.d_multi;
    double a_ssd = ca.has_dup_tot ? (ll_y_art_ss + ca.base_tail + ca.d_disc) : kNegInf;
    double ma = a_of1;
    for (double v : {a_of2, a_sf, a_sr, a_end, a_clip, a_bq, a_mq, a_nm, a_multi, kNegInf, a_ssd}) {
        if (v > ma) ma = v;
    }
    ll_art_out = ma;
}

inline LocusScore score_somatic_locus(const LocusCounts& c, const ChannelModel& ch, double* out_vaf_post = nullptr) {
    SomaticLocusCache ca;
    build_somatic_cache(c, ch, ca);
    ChannelLogPriors pr = ChannelLogPriors::from(ch);
    return score_from_cache(ca, ch.lw_som, pr, out_vaf_post);
}

// Canonical log-spaced somatic VAF mean nodes shared by BMA VAF priors and calibration templates.
inline constexpr std::array<double, 9> kVafMuGrid = {
    0.005, 0.012, 0.025, 0.05, 0.10, 0.18, 0.30, 0.48, 0.70
};

// Shared 145-model Hierarchical-Bayes (D2c 2-component q-marginalized BMA) somatic VAF prior grid.
// Every q in {0.25, 0.50, 0.75, 1.00} is a convex mixture (1-q)*w_0 + q*w_m, so the extreme points of
// the 145-model convex hull are exactly the 37 base models (m = 0 plus q = 1.00).
struct BmaVafGrid {
    static constexpr int kNumMu = static_cast<int>(kVafMuGrid.size());  // Number of log-spaced mean nodes in the BMA Beta VAF-prior grid.
    static constexpr int kNumConc = 4;                                  // Number of log-spaced concentration nodes in the BMA Beta VAF-prior grid.
    static constexpr int kNumQ = 4;                                     // Canonical Uniform(0,1) mixing fractions q for (1-q)*Beta(0.7,1.4) + q*Beta(a_m,b_m).
    static constexpr int kNumVafModels = 1 + kNumMu * kNumConc * kNumQ; // Baseline Beta(0.7,1.4) plus 2-component clonal-peak + subclonal-tail grid (145).
    static constexpr int kNumBaseModels = 1 + kNumMu * kNumConc;        // Extreme-point count of the 145-model convex hull (37).
    static constexpr std::array<double, kNumConc> kVafConcGrid = {
        2.5, 6.0, 15.0, 40.0
    };
    static constexpr std::array<double, kNumQ> kVafQGrid = {
        0.25, 0.50, 0.75, 1.00
    };
    // Unit-information conjugate prior weight (dim = 2 for Beta alpha, beta).
    static constexpr double kVafPriorInfo = 2.0;

    std::array<std::array<double, kVafGrid>, kNumVafModels> lw_models{};
    std::array<std::array<double, kVafGrid>, kNumVafModels> w_models{};
    std::array<double, kNumVafModels> log_p0{};
    std::array<int, kNumBaseModels> base_idx{};

    BmaVafGrid() {
        lw_models[0] = make_vaf_logw(0.7, 1.4);
        std::array<double, kVafGrid> w0{};
        for (int g = 0; g < kVafGrid; ++g) w0[g] = std::exp(lw_models[0][g]);
        w_models[0] = w0;
        base_idx[0] = 0;
        int mi = 1;
        int bi = 1;
        for (int imu = 0; imu < kNumMu; ++imu) {
            for (int ic = 0; ic < kNumConc; ++ic) {
                double a_m = kVafMuGrid[imu] * kVafConcGrid[ic];
                double b_m = (1.0 - kVafMuGrid[imu]) * kVafConcGrid[ic];
                auto lwm = make_vaf_logw(a_m, b_m);
                for (int iq = 0; iq < kNumQ; ++iq) {
                    const double q = kVafQGrid[iq];
                    for (int g = 0; g < kVafGrid; ++g) {
                        const double wg = (1.0 - q) * w0[g] + q * std::exp(lwm[g]);
                        w_models[mi][g] = wg;
                        lw_models[mi][g] = std::log((wg > 1e-300) ? wg : 1e-300);
                    }
                    if (iq == kNumQ - 1) base_idx[bi++] = mi;
                    ++mi;
                }
            }
        }
        for (int m = 0; m < kNumVafModels; ++m) {
            double kl = 0.0;
            for (int g = 0; g < kVafGrid; ++g) {
                kl += w_models[0][g] * (lw_models[0][g] - lw_models[m][g]);
            }
            log_p0[m] = -kVafPriorInfo * ((kl > 0.0) ? kl : 0.0) - (m > 0 ? std::log(static_cast<double>(kNumQ)) : 0.0);
        }
    }
};

inline const BmaVafGrid& bma_vaf_grid() {
    static const BmaVafGrid g;
    return g;
}

// Shared symmetric tumor-only germline BAF templates covering diploid (0.50) through deep LOH (0.17).
struct SymBafTemplates {
    static constexpr int kNumSymBaf = 6;  // Exact kVafPts minor-BAF nodes covering diploid (0.50) through deep LOH (0.17).
    static constexpr std::array<double, kNumSymBaf> kSymBafGrid = {0.50, 0.42, 0.35, 0.28, 0.22, 0.17};
    std::array<std::array<double, kVafGrid>, kNumSymBaf> lw_baf{};
    SymBafTemplates() {
        for (int m = 0; m < kNumSymBaf; ++m) lw_baf[m] = make_sym_ghet_logw(kSymBafGrid[m]);
    }
};

inline const SymBafTemplates& sym_baf_templates() {
    static const SymBafTemplates t;
    return t;
}

// Exact, unconditionally sound per-VAF-node upper bound on l_n_som[g] across all tin in [0, 0.25].
// Proof: For fixed (k, n, kn > 0), f(p) = log_betabinom(k, n, kn*p, kn*(1-p)) equals
// const + sum_{j=0}^{k-1} log(kn*p + j) + sum_{j=0}^{n-k-1} log(kn*(1-p) + j) (and k*log(p) + (n-k)*log(1-p)
// in the Binomial limit kn > 1e12), so f''(p) < 0 everywhere on (0, 1) (strictly concave).
// For k == 0, f(p, kn) = sum_{j=0}^{n-1} log(1 - kn*p/(kn+j)) is strictly decreasing in both p and kn >= kap_n,
// so n_ll_null is the exact global maximum. For k > 0, golden-section search isolates the unique peak p* in [a, b]
// with interior point m in (a, b), and concavity unconditionally bounds max_{p in [a, b]} f(p) by the extrapolated
// secant lines through (a, m) and (m, b) with zero arbitrary tolerance constant.
inline void fill_normal_tin_ll_bounds(
    int32_t n_alt,
    int32_t n_dp,
    double e_n,
    double kap_n,
    double n_ll_null,
    double* out_ub
) noexcept {
    if (n_dp <= 0) {
        for (int g = 0; g < kVafGrid; ++g) out_ub[g] = 0.0;
        return;
    }
    if (n_alt <= 0) {
        for (int g = 0; g < kVafGrid; ++g) out_ub[g] = n_ll_null;
        return;
    }
    const double kn = (kap_n > 250.0) ? kap_n : 250.0;
    // Guard against IEEE-754 lgamma(kn + n) - lgamma(kn) cancellation jitter when kn > 1e8
    // without triggering log_betabinom's exact Binomial-limit branch (ab > 1e12 && ab > 1e8 * n).
    if (kn > 1.0e8 && !(kn > 1.0e12 && kn > 1.0e8 * static_cast<double>(n_dp))) {
        for (int g = 0; g < kVafGrid; ++g) out_ub[g] = 0.0;
        return;
    }
    const double lo = clamp_prob(e_n, 1e-6);
    const double hi_max = clamp_prob(e_n + 0.25 * kVafPts[kVafGrid - 1], 1e-6);
    auto eval = [&](double p) noexcept {
        return log_betabinom(n_alt, n_dp, kn * p, kn * (1.0 - p));
    };
    const double vlo = eval(lo);
    double p_left_bracket = lo;
    double v_star = (vlo > n_ll_null) ? vlo : n_ll_null;
    if (hi_max > lo) {
        const double inv_phi = 0.5 * (std::sqrt(5.0) - 1.0);
        double a = lo, b = hi_max;
        double fa = vlo;
        double fb = eval(b);
        double c = b - inv_phi * (b - a);
        double d = a + inv_phi * (b - a);
        double fc = eval(c);
        double fd = eval(d);
        for (int it = 0; it < 16; ++it) {
            if (fc < fd) {
                a = c; fa = fc;
                c = d; fc = fd;
                d = a + inv_phi * (b - a);
                fd = eval(d);
            } else {
                b = d; fb = fd;
                d = c; fd = fc;
                c = b - inv_phi * (b - a);
                fc = eval(c);
            }
        }
        p_left_bracket = a;
        const double m = (fc >= fd) ? c : d;
        const double fm = (fc >= fd) ? fc : fd;
        double ub = (fa > fb) ? fa : fb;
        if (fm > ub) ub = fm;
        if (b > m && m > a) {
            // Concave secant upper bound on [a, m] via line through (m, b) and on [m, b] via line through (a, m).
            const double s_l = (fm - fb) / (b - m);
            const double s_r = (fm - fa) / (m - a);
            const double ub_l = fm + ((s_l > 0.0) ? (s_l * (m - a)) : 0.0);
            const double ub_r = fm + ((s_r > 0.0) ? (s_r * (b - m)) : 0.0);
            if (ub_l > ub) ub = ub_l;
            if (ub_r > ub) ub = ub_r;
        } else {
            // Degenerate FP bracket: log probability is strictly <= 0.0.
            ub = 0.0;
        }
        if (!std::isfinite(ub) || ub > 0.0) ub = 0.0;
        if (ub > v_star) v_star = ub;
    }
    // For any g with hi_g <= p_left_bracket <= p*, f is strictly increasing on [lo, hi_g], so max is at hi_g.
    for (int g = 0; g < kVafGrid; ++g) {
        const double hi_g = clamp_prob(e_n + 0.25 * kVafPts[g], 1e-6);
        if (hi_g <= p_left_bracket) {
            double vg = eval(hi_g);
            double best_g = (n_ll_null > vlo) ? n_ll_null : vlo;
            if (vg > best_g) best_g = vg;
            out_ub[g] = best_g;
        } else {
            out_ub[g] = v_star;
        }
    }
}

// Exact mathematical upper bound on somatic posterior across the entire reachable
// TiN (tin in [0, 0.25]), EB-EM (pi_*, 145-model D2c BMA simplex lw_som, pi_sh_abs >= 1e-8),
// and tumor-only symmetric germline BAF simplex domain (for loci without LocusPriorOverride).
inline double somatic_post_upper_bound(
    const LocusCounts& c,
    const SomaticLocusCache& ca,
    const ChannelModel& ch,
    const BmaVafGrid& bma
) noexcept {
    if (!ca.valid) return 0.0;
    // Exact domain bounds matching scan_and_call_htslib EB-EM updates.
    constexpr double kPiSomHi = 2.0e-3;      // Upper bound of pi_som / pi_som_indel in EB-EM.
    constexpr double kPiArtLo = 1.0e-7;      // Lower bound of pi_art_orient/strand/end in EB-EM.
    constexpr double kPiArtShLo = 5.0e-7;    // Lower bound of pi_art_shared / pi_art_shared_indel in EB-EM.

    double ln_ub[kVafGrid];
    if (c.has_normal) {
        fill_normal_tin_ll_bounds(c.n_alt, c.n_dp, ca.e_n, ca.kap_n, ca.n_ll_null, ln_ub);
    } else {
        for (int g = 0; g < kVafGrid; ++g) ln_ub[g] = 0.0;
    }
    double l_ub[kVafGrid];
    for (int g = 0; g < kVafGrid; ++g) {
        l_ub[g] = ca.l_ss[g] + ca.l_dp[g] + ln_ub[g];
    }
    // Since exp(ll_y_som) is linear in the BMA model weights w_m, its global maximum over the 145-model
    // simplex is attained at one of the 37 extreme points (m = 0 or q = 1.00).
    double ll_y_som_ub = kNegInf;
    for (int bi = 0; bi < BmaVafGrid::kNumBaseModels; ++bi) {
        const int m = bma.base_idx[bi];
        double buf[kVafGrid];
        for (int g = 0; g < kVafGrid; ++g) buf[g] = bma.lw_models[m][g] + l_ub[g];
        double v = logsumexp_arr(buf, kVafGrid);
        if (v > ll_y_som_ub) ll_y_som_ub = v;
    }
    const double ll_som_ub = ll_y_som_ub + ca.base_tail;

    const double p_null_lo = 1.0 - kPiSomHi - ch.pi_germ_het - ch.pi_germ_hom;
    const double lp_null_lo = std::log((p_null_lo > 1e-6) ? p_null_lo : 1e-6);
    const double lp_som_hi = std::log(kPiSomHi);
    const double lp_ghet = std::log((ch.pi_germ_het > 1e-12) ? ch.pi_germ_het : 1e-12);
    const double lp_ghom = std::log((ch.pi_germ_hom > 1e-12) ? ch.pi_germ_hom : 1e-12);
    const double lp_art = std::log((ch.pi_art_base > 1e-12) ? ch.pi_art_base : 1e-12);
    const double lp_art_lo = std::log(kPiArtLo);
    const double lp_sh_lo = std::log(kPiArtShLo);
    const double lp_of1_lo = ca.is_indel ? lp_art
        : ((ch.log_prior_orient_f1r2[ca.si] > lp_art_lo) ? ch.log_prior_orient_f1r2[ca.si] : lp_art_lo);
    const double lp_of2_lo = ca.is_indel ? lp_art
        : ((ch.log_prior_orient_f2r1[ca.si] > lp_art_lo) ? ch.log_prior_orient_f2r1[ca.si] : lp_art_lo);
    const double lp_str_lo = ca.is_indel ? lp_art : lp_art_lo;
    const double lp_end_lo = ca.is_indel ? lp_art : lp_art_lo;

    // In tumor-only mode, ll_ghet is later replaced by a convex combination of SymBafTemplates;
    // the exact minimum over all 6 templates is a sound lower bound on ll_ghet.
    double ll_ghet_lo = ca.ll_ghet;
    if (!c.has_normal) {
        const auto& sbt = sym_baf_templates();
        for (int m = 0; m < SymBafTemplates::kNumSymBaf; ++m) {
            double vm = eval_to_ll_ghet_from_cache(ca, sbt.lw_baf[m]);
            if (vm < ll_ghet_lo) ll_ghet_lo = vm;
        }
    }

    // Note: H_shared_abs (17th hypothesis, pi_art_shared_abs >= 1e-8) depends on global mu_ltn_loc finalized
    // after all chunks finish; omitting it from l_base strictly lowers l_base and thus keeps p_som_ub sound.
    double l_base = lp_null_lo + ca.ll_null;
    const double cands[13] = {
        lp_ghet + ll_ghet_lo,
        lp_ghom + ca.ll_ghom,
        lp_of1_lo + ca.ll_art_of1,
        lp_of2_lo + ca.ll_art_of2,
        lp_str_lo + ca.ll_art_sf,
        lp_str_lo + ca.ll_art_sr,
        lp_end_lo + ca.ll_art_end,
        lp_art + ca.ll_art_clip,
        lp_art + ca.ll_art_bq,
        lp_art + ca.ll_art_mq,
        lp_art + ca.ll_art_nm,
        lp_art + ca.ll_art_multi,
        lp_sh_lo + ca.ll_art_shared,
    };
    for (double v : cands) {
        if (v > l_base) l_base = v;
    }
    if (!std::isfinite(l_base)) return 1.0;
    const double d = (lp_som_hi + ll_som_ub) - l_base;
    if (d >= 0.0) return 1.0 / (1.0 + std::exp(-d));
    const double ed = std::exp(d);
    return ed / (1.0 + ed);
}

// Compact EB-EM-only locus representation (176 B vs ~1,600 B for CandidateCall + SomaticLocusCache).
// Used strictly for EB-eligible loci whose worst-case somatic posterior is provably below the
// output emission floor (post < 0.05), with all non-somatic terms kept in exact IEEE-754 double.
struct CompactEbSite {
    double u_fixed = kNegInf;   // Paired: logsumexp(ghet, ghom, clip, bq, mq, nm, multi) - ll_null; TO: ghet folded post-BAF.
    double d_som_max = kNegInf; // max_g(l_ss[g] + l_n_som[g]) + base_tail - ll_null
    double d_of1 = kNegInf;     // ll_art_of1 - ll_null
    double d_of2 = kNegInf;     // ll_art_of2 - ll_null
    double d_str = kNegInf;     // logsumexp2(ll_art_sf, ll_art_sr) - ll_null
    double d_end = kNegInf;     // ll_art_end - ll_null
    double d_sh = kNegInf;      // ll_art_shared - ll_null
    double d_sh_abs = kNegInf;  // Initially ll_art_shared_abs_base - ll_null; finalized with log_negbin_pmf(n_alt, t_alt+0.5, p_tn).
    float d_som[kVafGrid]{};    // (l_ss[g] + l_n_som[g] + base_tail - ll_null) - d_som_max (<= 0)
    uint16_t n_alt = 0;         // Normal alt count for exact TiN and H_shared_abs finalization
    uint16_t n_dp = 0;          // Normal depth for exact TiN and H_shared_abs finalization
    uint16_t t_alt = 0;         // Tumor alt count for exact H_shared_abs finalization
    uint16_t td = 0;            // Tumor depth for exact indel detection probability if post >= 1e-4
    uint8_t si = 0;             // Substitution index 0..11
    uint8_t flags = 0;          // bit0: is_indel, bit1: is_del, bit2: has_normal, bit3: sh_elig
    uint16_t pad = 0;
};

inline void make_compact_eb_site(
    const LocusCounts& c,
    const SomaticLocusCache& ca,
    const ChannelLogPriors& pr0,
    int32_t t_alt,
    int32_t td,
    bool sh_elig,
    bool defer_to_ghet,
    CompactEbSite& out
) noexcept {
    const double ll0 = ca.ll_null;
    const double fixed_terms[7] = {
        defer_to_ghet ? kNegInf : (pr0.lp_ghet + (ca.ll_ghet - ll0)),
        pr0.lp_ghom + (ca.ll_ghom - ll0),
        pr0.lp_art  + (ca.ll_art_clip - ll0),
        pr0.lp_art  + (ca.ll_art_bq - ll0),
        pr0.lp_art  + (ca.ll_art_mq - ll0),
        pr0.lp_art  + (ca.ll_art_nm - ll0),
        pr0.lp_art  + (ca.ll_art_multi - ll0),
    };
    out.u_fixed = logsumexp_arr(fixed_terms, 7);
    out.d_of1 = ca.ll_art_of1 - ll0;
    out.d_of2 = ca.ll_art_of2 - ll0;
    out.d_str = logsumexp2(ca.ll_art_sf - ll0, ca.ll_art_sr - ll0);
    out.d_end = ca.ll_art_end - ll0;
    out.d_sh = std::isfinite(ca.ll_art_shared) ? (ca.ll_art_shared - ll0) : kNegInf;
    out.d_sh_abs = std::isfinite(ca.ll_art_shared_abs_base) ? (ca.ll_art_shared_abs_base - ll0) : kNegInf;

    double raw[kVafGrid];
    double mx = kNegInf;
    for (int g = 0; g < kVafGrid; ++g) {
        double v = (ca.l_ss[g] + ca.l_dp[g] + ca.l_n_som[g]) + ca.base_tail - ll0;
        raw[g] = v;
        if (v > mx) mx = v;
    }
    out.d_som_max = mx;
    for (int g = 0; g < kVafGrid; ++g) {
        double df = std::isfinite(mx) ? (raw[g] - mx) : -1e30;
        out.d_som[g] = static_cast<float>(df);
    }
    out.n_alt = static_cast<uint16_t>(c.n_alt);
    out.n_dp = static_cast<uint16_t>(c.n_dp);
    out.t_alt = static_cast<uint16_t>(t_alt);
    out.td = static_cast<uint16_t>(td);
    out.si = static_cast<uint8_t>(ca.si);
    out.flags = static_cast<uint8_t>(
        (c.is_indel ? 1u : 0u) |
        (c.is_del ? 2u : 0u) |
        (c.has_normal ? 4u : 0u) |
        (sh_elig ? 8u : 0u)
    );
    out.pad = 0;
}

inline void finalize_compact_eb_sh_abs(CompactEbSite& e, double p_tn) noexcept {
    if ((e.flags & 4u) == 0u || e.n_dp == 0 || !std::isfinite(e.d_sh_abs)) {
        e.d_sh_abs = kNegInf;
        return;
    }
    const int32_t n_alt_sh = (e.n_alt <= e.n_dp) ? static_cast<int32_t>(e.n_alt) : static_cast<int32_t>(e.n_dp);
    e.d_sh_abs += log_negbin_pmf(n_alt_sh, static_cast<double>(e.t_alt) + 0.5, p_tn);
}

inline void finalize_compact_eb_to_ghet(
    CompactEbSite& e,
    const std::array<double, kVafGrid>& lw_ghet,
    double lp_ghet
) noexcept {
    double buf[kVafGrid];
    for (int g = 0; g < kVafGrid; ++g) {
        buf[g] = lw_ghet[g] + static_cast<double>(e.d_som[g]);
    }
    const double d_ghet = e.d_som_max + logsumexp_arr(buf, kVafGrid);
    e.u_fixed = logsumexp2(e.u_fixed, lp_ghet + d_ghet);
}

inline void update_compact_eb_tin(CompactEbSite& e, const ChannelModel& ch) noexcept {
    if ((e.flags & 4u) == 0u || e.n_dp == 0) return;
    const double tin = std::clamp(ch.tin_fraction, 0.0, 0.25);
    if (tin <= 1e-6) return;
    const bool is_ind = (e.flags & 1u) != 0u;
    const bool is_del = (e.flags & 2u) != 0u;
    double e_n = 0.0, kap_n = 0.0;
    if (is_ind) {
        e_n = is_del ? ch.eps_del_n[0] : ch.eps_ins_n[0];
        double kap = is_del ? ch.kappa_del[0] : ch.kappa_ins[0];
        kap_n = (kap > 15.0) ? kap : 15.0;
    } else {
        e_n = std::clamp(ch.eps_n[e.si], 1e-4, 0.25);
        kap_n = ch.kappa_n[e.si];
    }
    const double n_ll_null = log_betabinom(e.n_alt, e.n_dp, kap_n * e_n, kap_n * (1.0 - e_n));
    const double kn = (kap_n > 250.0) ? kap_n : 250.0;
    double raw[kVafGrid];
    double mx = kNegInf;
    for (int g = 0; g < kVafGrid; ++g) {
        double pn = clamp_prob(e_n + tin * kVafPts[g], 1e-6);
        double ln_new = log_betabinom(e.n_alt, e.n_dp, kn * pn, kn * (1.0 - pn));
        double v = e.d_som_max + static_cast<double>(e.d_som[g]) + (ln_new - n_ll_null);
        raw[g] = v;
        if (v > mx) mx = v;
    }
    e.d_som_max = mx;
    for (int g = 0; g < kVafGrid; ++g) {
        double df = std::isfinite(mx) ? (raw[g] - mx) : -1e30;
        e.d_som[g] = static_cast<float>(df);
    }
}

inline void eval_compact_eb_site(
    const CompactEbSite& e,
    const std::array<double, kVafGrid>& lw_som,
    const ChannelLogPriors& pr,
    double& out_post,
    double& out_post_or,
    double& out_post_str,
    double& out_post_end,
    double& out_post_sh,
    double& out_post_sh_abs,
    double* out_vaf_post = nullptr
) noexcept {
    double buf[kVafGrid];
    for (int g = 0; g < kVafGrid; ++g) {
        buf[g] = lw_som[g] + static_cast<double>(e.d_som[g]);
    }
    const double lse_som = logsumexp_arr(buf, kVafGrid);
    const double d_som_val = e.d_som_max + lse_som;
    const bool is_ind = (e.flags & 1u) != 0u;
    const double lp_null = is_ind ? pr.lp_null_ind : pr.lp_null_snv;
    const double lp_som  = is_ind ? pr.lp_som_ind  : pr.lp_som_snv;
    const double lp_str  = is_ind ? pr.lp_art      : pr.lp_str_snv;
    const double lp_end  = is_ind ? pr.lp_art      : pr.lp_end_snv;
    const double lp_of1  = is_ind ? pr.lp_art      : pr.lp_of1[e.si];
    const double lp_of2  = is_ind ? pr.lp_art      : pr.lp_of2[e.si];
    const double lp_sh   = is_ind ? pr.lp_sh_ind   : pr.lp_sh_snv;
    const double lp_sh_abs = is_ind ? pr.lp_sh_abs_ind : pr.lp_sh_abs_snv;

    const double u[9] = {
        lp_som + d_som_val,
        lp_null,
        e.u_fixed,
        lp_of1 + e.d_of1,
        lp_of2 + e.d_of2,
        lp_str + e.d_str,
        lp_end + e.d_end,
        lp_sh  + e.d_sh,
        lp_sh_abs + e.d_sh_abs,
    };
    const double logZ = logsumexp_arr(u, 9);
    if (!std::isfinite(logZ)) {
        out_post = out_post_or = out_post_str = out_post_end = out_post_sh = out_post_sh_abs = 0.0;
        return;
    }
    auto to_p = [&](double lu) noexcept {
        double d = lu - logZ;
        return (d <= -700.0) ? 0.0 : ((d >= 0.0) ? 1.0 : std::exp(d));
    };
    out_post = to_p(u[0]);
    out_post_or = static_cast<double>(static_cast<float>(to_p(logsumexp2(u[3], u[4]))));
    out_post_str = static_cast<double>(static_cast<float>(to_p(u[5])));
    out_post_end = static_cast<double>(static_cast<float>(to_p(u[6])));
    out_post_sh = static_cast<double>(static_cast<float>(to_p(u[7])));
    out_post_sh_abs = static_cast<double>(static_cast<float>(to_p(u[8])));
    if (out_vaf_post) {
        for (int g = 0; g < kVafGrid; ++g) {
            double d = buf[g] - lse_som;
            out_vaf_post[g] = std::isfinite(lse_som)
                ? ((d <= -700.0) ? 0.0 : ((d >= 0.0) ? 1.0 : std::exp(d)))
                : 0.0;
        }
    }
}

}  // namespace solvus
