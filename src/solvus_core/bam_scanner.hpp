#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include "solvus_core/working_set.hpp"
#include "solvus_core/periodic_intervals.hpp"

#include "solvus_core/math_utils.hpp"
#include "solvus_core/models.hpp"
#include "solvus_core/vcf_priors.hpp"
#include "solvus_core/haplotype_realign.hpp"

#ifdef SOLVUS_HAVE_HTSLIB
#include <htslib/bgzf.h>
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include "solvus_core/indexed_records.hpp"
#include <htslib/sam.h>
#include "solvus_core/bam_sequence.hpp"
#endif

namespace solvus {

inline constexpr int kMaxSamMapq = 254;                // SAMv1 specification maximum valid MAPQ (255 denotes missing).
inline constexpr int kMaxPhredScore = 60;              // Standard Phred-scaled quality cap for collapsed/averaged calls.
inline constexpr int kMinMidMapq = 15;                 // Lower boundary of mid-MAPQ covariate bin in bin_mq (0..14 low, 15..34 mid).
inline constexpr int kDiscordantMapqCap = kMinMidMapq - 1; // Derived cap (14) keeping discordant pairs strictly in the low-MAPQ bin.
inline constexpr int kSuboptMapqSlope = 2;             // Empirical conservative MAPQ slope per (AS - XS) point (Karlin-Altschul 10*log10(e)*lambda = 6.01 for (+1, -4)).
inline constexpr int kMinNormalSnvBq = 10;             // Canonical Phred Q10 floor (P_err <= 0.1) for normal SNV pileup counting.
inline constexpr int kLongestPairedGap = 2500;          // Longest insertion or deletion the paired engine reads itself (gap::kLongestGap); longer ones are left to this scanner.
inline constexpr int kCalBuckets = 16;               // Equal-basepair calibration bucket count spanning the full target region.
inline constexpr int kNoiseTiles = 8;                  // Tiles per calibration bucket whose error dispersion is fitted on its own (at most 128 over the region).
inline constexpr uint64_t kMinCalChunkSites = 1000;    // Minimum interior normal sites in a chunk for per-chunk robust RT-BB pooling.
inline constexpr double kRtbbPriorKappa = 2500.0;      // Log-normal hyperprior median for kappa_sub (open C3 cliff in v0.5.0; moves tumor-only 131->142 at 0.5x/2x).
inline constexpr double kRtbbPriorSigma = 1.5;         // Log-normal hyperprior log-SD for kappa_sub (open C3 cliff in v0.5.0; moves calls at 0.5x/2x).
inline constexpr double kNormalKappaShare = 0.6;      // Concentration of the matched normal's errors relative to the tumor's.
inline constexpr double kKappaSearchLo = 10.0;         // Numerical lower search bound for log-normal MAP RT-BB optimization (outside +-3.6 sigma of prior).
inline constexpr double kKappaSearchHi = 1.0e8;        // Numerical upper search bound; MLEs reaching this limit take the exact Binomial PMF (kKappaBinomial).
inline constexpr double kKappaBinomial = 1.0e13;       // Exact Binomial-limit sentinel passed to log_betabinom (triggers log_binom_pmf when ab > 1e12).
inline constexpr double kRtbbChunkDf = 4.0;            // Student-t degrees of freedom for normal-chunk deviance IRLS (matches ploidy_hmm df = 4).
// kVafMuGrid is defined canonically in models.hpp.

// Map directed substitution (ref_idx, alt_idx) into the 6 canonical pyrimidine substitution classes:
// 0:C>A, 1:C>G, 2:C>T, 3:T>A, 4:T>C, 5:T>G.
inline int pyr6_idx(int r, int a) noexcept {
    int rr = r, aa = a;
    if (r == 0 || r == 2) { rr = 3 - r; aa = 3 - a; }
    if (rr == 1) return (aa == 0) ? 0 : ((aa == 2) ? 1 : 2);
    return (aa == 0) ? 3 : ((aa == 1) ? 4 : 5);
}

struct Interval {
    std::string chrom;
    int64_t start0 = 0;
    int64_t end0 = 0;
    int32_t seg_id = 0;
};

struct CandidateCall {
    std::string chrom;
    int64_t pos0 = 0;
    int32_t seg_id = 0;
    std::string ref;
    std::string alt;
    LocusCounts counts;
    LocusScore score;
};

struct HetSnpObs {
    int32_t seg_id = 0;
    int64_t pos0 = 0;
    int32_t t_dp = 0;
    int32_t t_alt = 0;
    int32_t n_dp = 0;
    int32_t n_alt = 0;
};

struct DepthBin {
    int32_t seg_id = 0;
    std::string chrom;
    int64_t start0 = 0;
    int64_t end0 = 0;
    uint32_t t_reads = 0;
    uint32_t n_reads = 0;
    uint32_t gc_bases = 0;
    uint32_t acgt_bases = 0;
};

struct ScanResult {
    ChannelModel channel;
    std::vector<CandidateCall> candidates;
    std::vector<HetSnpObs> het_snps;
    std::vector<DepthBin> depth_bins;
    int64_t total_bp = 0;
    int64_t callable_bp = 0;
    int64_t n_candidates_evaluated = 0;
    bool converged = true;
    int n_iter = 0;
    std::vector<std::string> warnings;
};


// Exact 2-component (Right-Truncated Beta-Binomial + pi_g * Bin(n, 0.5)) MAP over k in {0, 1, 2, 3},
// with weakly informative log-normal hyperprior centered at (mu0, kap0) and zero tail trimming.
// Returns (mu_map, kappa_map).
template <int NBins>
inline std::pair<double, double> fit_rtbb_map(
    const std::array<std::array<uint64_t, 4>, NBins>& hist,
    const std::array<uint64_t, NBins>& dpsum,
    const std::array<uint64_t, NBins>& sites,
    double pi_g,
    double mu0,
    double kap0,
    double mu_lo,
    double mu_hi,
    double kap_lo,
    double kap_hi,
    double sig_k,
    double sig_m
) noexcept {
    uint64_t tot_sites = 0;
    for (int bi = 0; bi < NBins; ++bi) tot_sites += sites[bi];
    if (tot_sites == 0) return {mu0, kap0};
    const double pg = clamp_prob(pi_g, 1e-12);
    const double log_1mp = std::log1p(-pg);
    const double log_pg = std::log(pg);
    const double lkap0 = std::log(kap0);
    const double lmu0 = std::log(mu0);
    const double lmu_lo = std::log(mu_lo);
    const double lmu_hi = std::log(mu_hi);
    const double lkap_lo = std::log(kap_lo);
    const double lkap_hi = std::log(kap_hi);
    int bin_n[NBins]{};
    double bin_lg[NBins][4]{};
    for (int bi = 0; bi < NBins; ++bi) {
        if (sites[bi] == 0) continue;
        int n = static_cast<int>(std::llround(static_cast<double>(dpsum[bi]) / static_cast<double>(sites[bi])));
        bin_n[bi] = n;
        for (int k = 0; k < 4; ++k) bin_lg[bi][k] = log_pg + log_binom_pmf(k, n, 0.5);
    }
    auto eval_ll = [&](double lmu, double lkap) noexcept -> double {
        const double mu = std::exp(lmu);
        const double kap = std::exp(lkap);
        const double tiny = 1e-300;
        const double a_r = kap * mu;
        const double b_r = kap * (1.0 - mu);
        const double a = (std::isfinite(a_r) && a_r > tiny) ? a_r : tiny;
        const double b = (std::isfinite(b_r) && b_r > tiny) ? b_r : tiny;
        const double ab = a + b;
        const double lg_a = std::lgamma(a);
        const double lg_b = std::lgamma(b);
        const double lg_ab = std::lgamma(ab);
        const double z_k = (lkap - lkap0) / sig_k;
        const double z_m = (lmu - lmu0) / sig_m;
        double ll = -0.5 * z_k * z_k - 0.5 * z_m * z_m;
        for (int bi = 0; bi < NBins; ++bi) {
            if (sites[bi] == 0) continue;
            const int n = bin_n[bi];
            const double t3 = (n > 0) ? (std::lgamma(static_cast<double>(n) + ab) - lg_ab) : 0.0;
            double lp[4];
            for (int k = 0; k < 4; ++k) {
                lp[k] = logsumexp2(log_1mp + log_betabinom_pre(k, n, a, b, ab, lg_a, lg_b, lg_ab, t3), bin_lg[bi][k]);
            }
            const double lz = logsumexp_arr(lp, 4);
            for (int k = 0; k < 4; ++k) {
                if (hist[bi][k] > 0) ll += static_cast<double>(hist[bi][k]) * (lp[k] - lz);
            }
        }
        return ll;
    };
    double best_ll = kNegInf, best_lmu = lmu0, best_lkap = lkap0;
    for (int im = 0; im <= 36; ++im) {
        const double lmu = lmu_lo + static_cast<double>(im) * ((lmu_hi - lmu_lo) / 36.0);
        for (int ik = 0; ik <= 32; ++ik) {
            const double lkap = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / 32.0);
            const double v = eval_ll(lmu, lkap);
            if (v > best_ll) { best_ll = v; best_lmu = lmu; best_lkap = lkap; }
        }
    }
    double sm = 0.20, sk = 0.20;
    for (int r = 0; r < 6; ++r) {
        for (int dm = -1; dm <= 1; ++dm) {
            for (int dk = -1; dk <= 1; ++dk) {
                if (dm == 0 && dk == 0) continue;
                const double cm = std::clamp(best_lmu + dm * sm, lmu_lo, lmu_hi);
                const double ck = std::clamp(best_lkap + dk * sk, lkap_lo, lkap_hi);
                const double v = eval_ll(cm, ck);
                if (v > best_ll) { best_ll = v; best_lmu = cm; best_lkap = ck; }
            }
        }
        sm *= 0.5;
        sk *= 0.5;
    }
    return {std::exp(best_lmu), std::exp(best_lkap)};
}

// Exact 3-component (Right-Truncated Beta-Binomial + pi_g * Bin(n, 0.5) + pi_sh * BB(n, 0.8, 3.0)) MAP
// over k in {0..5}, separating background locus-error overdispersion from shared/hotspot loci (H_art_shared)
// and germline heterozygotes without tail trimming. Returns (mu_map, kappa_map, pi_sh_map).
struct Rtbb3Fit {
    double mu = 1e-5;
    double kappa = 100.0;
    double pi_sh = 1e-5;
};

template <int NBins>
inline Rtbb3Fit fit_rtbb3_map(
    const std::array<std::array<uint64_t, 6>, NBins>& hist,
    const std::array<uint64_t, NBins>& dpsum,
    const std::array<uint64_t, NBins>& sites,
    double pi_g,
    double mu0,
    double kap0,
    double mu_lo,
    double mu_hi,
    double kap_lo,
    double kap_hi,
    double sig_k,
    double sig_m
) noexcept {
    constexpr int K = 6;
    uint64_t tot_sites = 0;
    for (int bi = 0; bi < NBins; ++bi) tot_sites += sites[bi];
    if (tot_sites == 0) return {mu0, kap0, 1e-5};
    const double pg = clamp_prob(pi_g, 1e-12);
    const double lpg = std::log(pg);
    const double lkap0 = std::log(kap0);
    const double lmu0 = std::log(mu0);
    const double lmu_lo = std::log(mu_lo);
    const double lmu_hi = std::log(mu_hi);
    const double lkap_lo = std::log(kap_lo);
    const double lkap_hi = std::log(kap_hi);
    const double lps_lo = std::log(1e-7);
    const double lps_hi = std::log(0.05);
    const double lps0 = std::log(1e-5);
    int active[NBins]{};
    int bin_n[NBins]{};
    int n_act = 0;
    double bin_lg[NBins][K]{};
    double bin_lsh[NBins][K]{};
    for (int bi = 0; bi < NBins; ++bi) {
        if (sites[bi] == 0) continue;
        int n = static_cast<int>(std::llround(static_cast<double>(dpsum[bi]) / static_cast<double>(sites[bi])));
        active[n_act] = bi;
        bin_n[n_act] = n;
        for (int k = 0; k < K; ++k) {
            bin_lg[n_act][k] = lpg + log_binom_pmf(k, n, 0.5);
            bin_lsh[n_act][k] = log_betabinom(k, n, 0.8, 3.0);
        }
        ++n_act;
    }
    double lbb_cache[NBins][K]{};
    auto fill_lbb = [&](double lmu, double lkap) noexcept {
        const double mu = std::exp(lmu);
        const double kap = std::exp(lkap);
        const double tiny = 1e-300;
        const double a_r = kap * mu;
        const double b_r = kap * (1.0 - mu);
        const double a = (std::isfinite(a_r) && a_r > tiny) ? a_r : tiny;
        const double b = (std::isfinite(b_r) && b_r > tiny) ? b_r : tiny;
        const double ab = a + b;
        const double lg_a = std::lgamma(a);
        const double lg_b = std::lgamma(b);
        const double lg_ab = std::lgamma(ab);
        for (int ai = 0; ai < n_act; ++ai) {
            const int n = bin_n[ai];
            const double t3 = (n > 0) ? (std::lgamma(static_cast<double>(n) + ab) - lg_ab) : 0.0;
            for (int k = 0; k < K; ++k) {
                lbb_cache[ai][k] = log_betabinom_pre(k, n, a, b, ab, lg_a, lg_b, lg_ab, t3);
            }
        }
    };
    auto eval_cached = [&](double lmu, double lkap, double lps) noexcept -> double {
        const double ps = std::exp(lps);
        const double lp0 = std::log(std::max(1e-9, 1.0 - pg - ps));
        const double z_k = (lkap - lkap0) / sig_k;
        const double z_m = (lmu - lmu0) / sig_m;
        const double z_p = (lps - lps0) / 3.0;
        double ll = -0.5 * z_k * z_k - 0.5 * z_m * z_m - 0.5 * z_p * z_p;
        for (int ai = 0; ai < n_act; ++ai) {
            const int bi = active[ai];
            double lp[K];
            for (int k = 0; k < K; ++k) {
                lp[k] = logsumexp2(logsumexp2(lp0 + lbb_cache[ai][k], bin_lg[ai][k]), lps + bin_lsh[ai][k]);
            }
            const double lz = logsumexp_arr(lp, K);
            for (int k = 0; k < K; ++k) {
                if (hist[bi][k] > 0) ll += static_cast<double>(hist[bi][k]) * (lp[k] - lz);
            }
        }
        return ll;
    };
    double best_ll = kNegInf, best_lmu = lmu0, best_lkap = lkap0, best_lps = lps0;
    for (int im = 0; im <= 18; ++im) {
        const double lmu = lmu_lo + static_cast<double>(im) * ((lmu_hi - lmu_lo) / 18.0);
        for (int ik = 0; ik <= 18; ++ik) {
            const double lkap = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / 18.0);
            fill_lbb(lmu, lkap);
            for (int ip = 0; ip <= 10; ++ip) {
                const double lps = lps_lo + static_cast<double>(ip) * ((lps_hi - lps_lo) / 10.0);
                const double v = eval_cached(lmu, lkap, lps);
                if (v > best_ll) { best_ll = v; best_lmu = lmu; best_lkap = lkap; best_lps = lps; }
            }
        }
    }
    double sm = 0.30, sk = 0.30, sp = 0.40;
    for (int r = 0; r < 5; ++r) {
        for (int dm = -1; dm <= 1; ++dm) {
            for (int dk = -1; dk <= 1; ++dk) {
                const double cm = std::clamp(best_lmu + dm * sm, lmu_lo, lmu_hi);
                const double ck = std::clamp(best_lkap + dk * sk, lkap_lo, lkap_hi);
                fill_lbb(cm, ck);
                for (int dp = -1; dp <= 1; ++dp) {
                    if (dm == 0 && dk == 0 && dp == 0) continue;
                    const double cp = std::clamp(best_lps + dp * sp, lps_lo, lps_hi);
                    const double v = eval_cached(cm, ck, cp);
                    if (v > best_ll) { best_ll = v; best_lmu = cm; best_lkap = ck; best_lps = cp; }
                }
            }
        }
        sm *= 0.5; sk *= 0.5; sp *= 0.5;
    }
    return {std::exp(best_lmu), std::exp(best_lkap), std::exp(best_lps)};
}

#ifdef SOLVUS_HAVE_HTSLIB

inline int safe_sam_itr_next(BamSequence& sequence, samFile* fp, IndexedRecords& itr, bam1_t* b) {
    int r = itr.next(fp, b);
    if (r < -1) throw std::runtime_error("Corrupt or truncated BAM record");
    if (r >= 0) sequence.decode(b);
    return r;
}

struct SamFileCloser {
    void operator()(samFile* f) const noexcept { if (f) sam_close(f); }
};
struct SamHdrCloser {
    void operator()(sam_hdr_t* h) const noexcept { if (h) sam_hdr_destroy(h); }
};
struct HtsIdxCloser {
    void operator()(hts_idx_t* x) const noexcept { if (x) hts_idx_destroy(x); }
};
struct FaiCloser {
    void operator()(faidx_t* f) const noexcept { if (f) fai_destroy(f); }
};
struct Bam1Closer {
    void operator()(bam1_t* b) const noexcept { if (b) bam_destroy1(b); }
};

using SamFilePtr = std::unique_ptr<samFile, SamFileCloser>;
using SamHdrPtr = std::unique_ptr<sam_hdr_t, SamHdrCloser>;
using HtsIdxPtr = std::unique_ptr<hts_idx_t, HtsIdxCloser>;
using HtsItrPtr = IndexedRecords;
using FaiPtr = std::unique_ptr<faidx_t, FaiCloser>;
using Bam1Ptr = std::unique_ptr<bam1_t, Bam1Closer>;

inline int seq4_to_idx(uint8_t code) noexcept {
    // htslib 4-bit encoding: =:0, A:1, C:2, G:4, T:8
    static constexpr int8_t kLut[16] = {-1, 0, 1, -1, 2, -1, -1, -1, 3, -1, -1, -1, -1, -1, -1, -1};
    return static_cast<int>(kLut[code & 15u]);
}

inline int64_t aux_read_int_unchecked(const uint8_t* s) noexcept {
    switch (static_cast<char>(*s)) {
        case 'c': { int8_t v; std::memcpy(&v, s + 1, 1); return static_cast<int64_t>(v); }
        case 'C': return static_cast<int64_t>(s[1]);
        case 's': { int16_t v; std::memcpy(&v, s + 1, 2); return static_cast<int64_t>(v); }
        case 'S': { uint16_t v; std::memcpy(&v, s + 1, 2); return static_cast<int64_t>(v); }
        case 'i': { int32_t v; std::memcpy(&v, s + 1, 4); return static_cast<int64_t>(v); }
        case 'I': { uint32_t v; std::memcpy(&v, s + 1, 4); return static_cast<int64_t>(v); }
        default: return 0;
    }
}

struct FastAuxTags {
    const uint8_t* mi = nullptr;
    const uint8_t* rx = nullptr;
    const uint8_t* as = nullptr;
    const uint8_t* xs = nullptr;
    std::size_t mi_len = 0;
    std::size_t rx_len = 0;
};

// Single-pass bounds-checked SAMv1 BAM aux scanner matching first-occurrence bam_aux_get semantics.
template <bool WantUmi, bool WantAsXs>
inline FastAuxTags scan_bam_aux_fast(const bam1_t* b) noexcept {
    FastAuxTags out;
    const uint8_t* p = bam_get_aux(b);
    const uint8_t* end = b->data + b->l_data;
    while (p && end - p >= 3) {
        const uint8_t t0 = p[0];
        const uint8_t t1 = p[1];
        const uint8_t* val = p + 2;
        const char ty = static_cast<char>(*val);
        const uint8_t* next = nullptr;
        std::size_t slen = 0;
        switch (ty) {
            case 'A': case 'c': case 'C':
                if (end - val < 2) return out;
                next = val + 2;
                break;
            case 's': case 'S':
                if (end - val < 3) return out;
                next = val + 3;
                break;
            case 'i': case 'I': case 'f':
                if (end - val < 5) return out;
                next = val + 5;
                break;
            case 'd':
                if (end - val < 9) return out;
                next = val + 9;
                break;
            case 'Z': case 'H': {
                const uint8_t* nul = static_cast<const uint8_t*>(std::memchr(val + 1, 0, static_cast<std::size_t>(end - (val + 1))));
                if (!nul) return out;
                slen = static_cast<std::size_t>(nul - (val + 1));
                next = nul + 1;
                break;
            }
            case 'B': {
                if (end - val < 6) return out;
                const char sub = static_cast<char>(val[1]);
                uint32_t cnt = 0;
                std::memcpy(&cnt, val + 2, 4);
                std::size_t elem = 0;
                if (sub == 'c' || sub == 'C') elem = 1;
                else if (sub == 's' || sub == 'S') elem = 2;
                else if (sub == 'i' || sub == 'I' || sub == 'f') elem = 4;
                else if (sub == 'd') elem = 8;
                else return out;
                if (cnt > static_cast<std::size_t>(end - (val + 6)) / elem) return out;
                next = val + 6 + static_cast<std::size_t>(cnt) * elem;
                break;
            }
            default:
                return out;
        }
        if constexpr (WantUmi) {
            if (!out.mi && t0 == 'M' && t1 == 'I') { out.mi = val; out.mi_len = slen; }
            else if (!out.rx && t0 == 'R' && t1 == 'X') { out.rx = val; out.rx_len = slen; }
        }
        if constexpr (WantAsXs) {
            if (!out.as && t0 == 'A' && t1 == 'S') out.as = val;
            else if (!out.xs && t0 == 'X' && t1 == 'S') out.xs = val;
        }
        if constexpr (WantUmi && WantAsXs) {
            if (out.mi && out.rx && out.as && out.xs) break;
        } else if constexpr (WantAsXs) {
            if (out.as && out.xs) break;
        } else if constexpr (WantUmi) {
            if (out.mi && out.rx) break;
        }
        p = next;
    }
    return out;
}

inline void decode_umi_from_aux(const FastAuxTags& tags, bool& has_mi, Hash128& prefix_h, uint8_t& mi_strand) noexcept {
    has_mi = false;
    mi_strand = 0;
    const uint8_t* aux = tags.mi;
    std::size_t len = tags.mi_len;
    if (!aux || (*aux != 'Z' && *aux != 'H')) {
        aux = tags.rx;
        len = tags.rx_len;
    }
    if (!aux || (*aux != 'Z' && *aux != 'H') || len == 0) return;
    const char* s = reinterpret_cast<const char*>(aux + 1);
    if (len >= 2 && s[len - 2] == '/' && (s[len - 1] == 'A' || s[len - 1] == 'B')) {
        mi_strand = (s[len - 1] == 'A') ? 1 : 2;
        len -= 2;
    }
    if (len == 0) return;
    has_mi = true;
    prefix_h = hash_bytes_128(s, len);
}

inline int effective_mapq_from_aux(const bam1_t* b, const uint8_t* as_tag, const uint8_t* xs_tag) noexcept {
    int mq = static_cast<int>(b->core.qual);
    if (as_tag && xs_tag) {
        int64_t gap = aux_read_int_unchecked(as_tag) - aux_read_int_unchecked(xs_tag);
        int64_t sub_mq64 = std::max<int64_t>(0, gap) * static_cast<int64_t>(kSuboptMapqSlope);
        int sub_mq = static_cast<int>(std::min<int64_t>(sub_mq64, kMaxSamMapq));
        if (sub_mq < mq) mq = sub_mq;
    }
    uint16_t fl = b->core.flag;
    if ((fl & BAM_FPAIRED) && !(fl & BAM_FPROPER_PAIR)) {
        bool mate_unmapped = (fl & BAM_FMUNMAP) != 0;
        bool diff_chr = (b->core.mtid != b->core.tid);
        bool same_strand = (((fl & BAM_FREVERSE) != 0) == ((fl & BAM_FMREVERSE) != 0));
        bool huge_ins = (std::abs(static_cast<int64_t>(b->core.isize)) > 2000);
        if (mate_unmapped || diff_chr || same_strand || huge_ins) {
            mq = std::min(mq, kDiscordantMapqCap);
        }
    }
    return std::clamp(mq, 0, kMaxSamMapq);
}

inline bool bam_has_qual(const uint8_t* qual, int32_t qlen) noexcept {
    return qlen > 0 && qual != nullptr && qual[0] != 0xff;
}

inline uint8_t bam_bq_at(const uint8_t* qual, int32_t idx, int32_t qlen, bool has_qual) noexcept {
    if (!has_qual || idx < 0 || idx >= qlen) return 0;
    uint8_t q = qual[idx];
    return (q == 0xff) ? 0 : q;
}

inline void parse_umi_tag(const bam1_t* b, bool& has_mi, Hash128& prefix_h, uint8_t& mi_strand) noexcept {
    auto tags = scan_bam_aux_fast<true, false>(b);
    decode_umi_from_aux(tags, has_mi, prefix_h, mi_strand);
}

inline bool is_f1r2_read(uint16_t flag) noexcept {
    bool is_rev = (flag & BAM_FREVERSE) != 0;
    if (!(flag & BAM_FPAIRED)) return !is_rev;
    bool is_r1 = (flag & BAM_FREAD1) != 0;
    bool is_r2 = (flag & BAM_FREAD2) != 0;
    return (is_r1 && !is_rev) || (is_r2 && is_rev);
}

inline uint8_t bin_end(int d) noexcept {
    if (d <= 3) return 0;
    if (d <= 11) return 1;
    return 2;
}

inline int effective_mapq(const bam1_t* b) noexcept {
    if (b->core.qual == 0) return 0;
    auto tags = scan_bam_aux_fast<false, true>(b);
    return effective_mapq_from_aux(b, tags.as, tags.xs);
}

inline int normal_raw_mapq(const bam1_t* b) noexcept {
    // METHOD.md section 1: matched-normal reads use raw MAPQ without AS==XS paralog downweighting.
    return std::clamp(static_cast<int>(b->core.qual), 0, kMaxSamMapq);
}

// MAPQ with AS-XS suboptimal gap adjustment, omitting the discordant-mate cap (used only for verified
// split-read SA alignments and discordant-pair evidence supporting structural deletions > kMaxIndelLen).
inline int effective_mapq_split(const bam1_t* b) noexcept {
    int mq = static_cast<int>(b->core.qual);
    if (mq == 0) return 0;
    auto tags = scan_bam_aux_fast<false, true>(b);
    if (tags.as && tags.xs) {
        int64_t gap = aux_read_int_unchecked(tags.as) - aux_read_int_unchecked(tags.xs);
        int64_t sub_mq64 = std::max<int64_t>(0, gap) * static_cast<int64_t>(kSuboptMapqSlope);
        int sub_mq = static_cast<int>(std::min<int64_t>(sub_mq64, kMaxSamMapq));
        if (sub_mq < mq) mq = sub_mq;
    }
    return std::clamp(mq, 0, kMaxSamMapq);
}

inline bool parse_sa_cigar_bounds(const char* p, int len, int& ref_len, int& q_start, int& q_end, int& aln_len) noexcept {
    ref_len = 0; aln_len = 0; q_start = 0; q_end = 0;
    if (!p || len <= 0) return false;
    constexpr int64_t kIntMax = std::numeric_limits<int>::max();
    int64_t ref_len64 = 0, aln_len64 = 0, lead = 0, trail = 0, q_tot = 0;
    bool seen_aln = false;
    int i = 0;
    while (i < len) {
        int64_t num = 0;
        if (p[i] < '0' || p[i] > '9') return false;
        while (i < len && p[i] >= '0' && p[i] <= '9') {
            if (num > 1000000) return false;
            num = num * 10 + (p[i] - '0');
            ++i;
        }
        if (i >= len || num <= 0) return false;
        char op = p[i++];
        if (op == 'S' || op == 'H') {
            if (q_tot > kIntMax - num) return false;
            q_tot += num;
            if (!seen_aln) lead += num;
            else trail += num;
        } else if (op == 'M' || op == '=' || op == 'X') {
            if (ref_len64 > kIntMax - num || q_tot > kIntMax - num || aln_len64 > kIntMax - num) return false;
            seen_aln = true; trail = 0;
            ref_len64 += num; q_tot += num; aln_len64 += num;
        } else if (op == 'I') {
            if (q_tot > kIntMax - num) return false;
            seen_aln = true; trail = 0;
            q_tot += num;
        } else if (op == 'D' || op == 'N') {
            if (ref_len64 > kIntMax - num) return false;
            seen_aln = true; trail = 0;
            ref_len64 += num;
        } else if (op != 'P') {
            return false;
        }
    }
    if (lead > kIntMax || q_tot - trail > kIntMax) return false;
    ref_len = static_cast<int>(ref_len64);
    aln_len = static_cast<int>(aln_len64);
    q_start = static_cast<int>(lead);
    q_end = static_cast<int>(q_tot - trail);
    return seen_aln && ref_len > 0 && q_end > q_start;
}

struct SvSaHit {
    int64_t anc = 0;
    int dlen = 0;
    int sa_mq = 0;
    int sa_nm = 0;
    int sa_aln = 0;
    int q_split = 0;
    int p_aln = 0;
};

// Extract pure same-chrom, same-strand structural deletion hits (kMaxIndelLen < dlen <= kMaxSvDelLen)
// from a soft-clipped primary read's SA:Z supplementary-alignment tag.

// Extract unsplit intra-read CIGAR structural deletions (min_len < dlen <= kMaxSvDelLen)
// for long reads (HiFi/ONT) whose deletions align as a single contiguous D operation rather than an SA split.
inline void extract_cigar_del_hits(
    const bam1_t* b,
    int min_len,
    std::vector<SvSaHit>& out
) {
    const uint32_t* cig = bam_get_cigar(b);
    const uint32_t nc = b->core.n_cigar;
    if (nc == 0) return;
    int64_t rp = b->core.pos;
    int qp = 0;
    const int mq = std::clamp(static_cast<int>(b->core.qual), 0, kMaxSamMapq);
    const int qlen = b->core.l_qseq;
    for (uint32_t ci = 0; ci < nc; ++ci) {
        const int op = bam_cigar_op(cig[ci]);
        const int ln = static_cast<int>(bam_cigar_oplen(cig[ci]));
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            rp += ln;
            qp += ln;
        } else if (op == BAM_CDEL) {
            if (ln > min_len && ln <= kMaxSvDelLen && rp > 0) {
                SvSaHit h;
                h.anc = rp - 1;
                h.dlen = ln;
                h.sa_mq = mq;
                h.sa_nm = 0;
                h.sa_aln = 0;
                h.q_split = qp;
                h.p_aln = qlen;
                out.push_back(h);
            }
            rp += ln;
        } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
            qp += ln;
        } else if (op == BAM_CREF_SKIP) {
            rp += ln;
        }
    }
}

inline void extract_sa_del_hits(
    const bam1_t* b,
    const char* target_chrom,
    size_t target_chrom_len,
    std::vector<SvSaHit>& out
) {
    out.clear();
    const uint8_t* sa_tag = bam_aux_get(b, "SA");
    if (!sa_tag) return;
    const char* sa = bam_aux2Z(sa_tag);
    if (!sa || !*sa) return;
    const uint32_t* cig = bam_get_cigar(b);
    uint32_t nc = b->core.n_cigar;
    if (nc == 0) return;
    int p_rlen = 0, p_aln = 0, p_lead = 0, p_trail = 0, p_qtot = 0, p_lead_s = 0, p_trail_s = 0;
    bool seen_aln = false;
    for (uint32_t ci = 0; ci < nc; ++ci) {
        int op = bam_cigar_op(cig[ci]);
        int ln = bam_cigar_oplen(cig[ci]);
        if (op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) {
            p_qtot += ln;
            if (!seen_aln) { p_lead += ln; if (op == BAM_CSOFT_CLIP) p_lead_s = ln; }
            else { p_trail += ln; if (op == BAM_CSOFT_CLIP) p_trail_s = ln; }
        } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            seen_aln = true; p_trail = 0; p_trail_s = 0;
            p_rlen += ln; p_qtot += ln; p_aln += ln;
        } else if (op == BAM_CINS) {
            seen_aln = true; p_trail = 0; p_trail_s = 0;
            p_qtot += ln;
        } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
            seen_aln = true; p_trail = 0; p_trail_s = 0;
            p_rlen += ln;
        }
    }
    if (!seen_aln || (p_lead_s < kMinClipLen && p_trail_s < kMinClipLen)) return;
    const int p_qs = p_lead;
    const int p_qe = p_qtot - p_trail;
    const int64_t p_rs = b->core.pos;
    const int64_t p_re = p_rs + p_rlen;
    const char p_strand = (b->core.flag & BAM_FREVERSE) ? '-' : '+';

    const char* cur = sa;
    while (*cur) {
        const char* semi = std::strchr(cur, ';');
        const char* end = semi ? semi : (cur + std::strlen(cur));
        const char* c1 = static_cast<const char*>(std::memchr(cur, ',', static_cast<size_t>(end - cur)));
        if (c1 && static_cast<size_t>(c1 - cur) == target_chrom_len
            && std::memcmp(cur, target_chrom, target_chrom_len) == 0) {
            const char* c2 = static_cast<const char*>(std::memchr(c1 + 1, ',', static_cast<size_t>(end - (c1 + 1))));
            const char* c3 = c2 ? static_cast<const char*>(std::memchr(c2 + 1, ',', static_cast<size_t>(end - (c2 + 1)))) : nullptr;
            const char* c4 = c3 ? static_cast<const char*>(std::memchr(c3 + 1, ',', static_cast<size_t>(end - (c3 + 1)))) : nullptr;
            const char* c5 = c4 ? static_cast<const char*>(std::memchr(c4 + 1, ',', static_cast<size_t>(end - (c4 + 1)))) : nullptr;
            if (c2 && c3 && c4 && c5 && (c3 - (c2 + 1)) == 1 && *(c2 + 1) == p_strand) {
                char* ep = nullptr;
                int64_t s_pos1 = std::strtoll(c1 + 1, &ep, 10);
                if (ep == c2 && s_pos1 >= 1) {
                    int s_rlen = 0, s_qs = 0, s_qe = 0, s_aln = 0;
                    if (parse_sa_cigar_bounds(c3 + 1, static_cast<int>(c4 - (c3 + 1)), s_rlen, s_qs, s_qe, s_aln)) {
                        int s_mq = std::clamp(static_cast<int>(std::strtol(c4 + 1, nullptr, 10)), 0, 254);
                        int s_nm = std::max(0, static_cast<int>(std::strtol(c5 + 1, nullptr, 10)));
                        int64_t s_rs = s_pos1 - 1;
                        int64_t s_re = s_rs + s_rlen;
                        int64_t l_re = 0, r_rs = 0;
                        int l_qs = 0, l_qe = 0, r_qs = 0, r_qe = 0, q_sp = 0;
                        bool ok_ord = false;
                        if (p_qs < s_qs && p_qe < s_qe && p_trail_s >= kMinClipLen) {
                            l_re = p_re; l_qs = p_qs; l_qe = p_qe;
                            r_rs = s_rs; r_qs = s_qs; r_qe = s_qe;
                            q_sp = std::max(0, b->core.l_qseq - p_trail_s - 1);
                            ok_ord = true;
                        } else if (s_qs < p_qs && s_qe < p_qe && p_lead_s >= kMinClipLen) {
                            l_re = s_re; l_qs = s_qs; l_qe = s_qe;
                            r_rs = p_rs; r_qs = p_qs; r_qe = p_qe;
                            q_sp = p_lead_s;
                            ok_ord = true;
                        }
                        if (ok_ord && l_qe <= r_qe - kMinSvQueryUnique && r_qs >= l_qs + kMinSvQueryUnique) {
                            int q_ov = l_qe - r_qs;
                            if (q_ov >= 0) {
                                int64_t dlen = r_rs - l_re + q_ov;
                                if (dlen > kMaxIndelLen && dlen <= kMaxSvDelLen && l_re >= 1) {
                                    out.push_back({l_re - 1, static_cast<int>(dlen), s_mq, s_nm, s_aln, q_sp, p_aln});
                                }
                            }
                        }
                    }
                }
            }
        }
        if (!semi) break;
        cur = semi + 1;
    }
}

inline uint8_t bin_clip(int d, bool has_any_clip) noexcept {
    if (d <= 8) return 0;
    if (has_any_clip) return 1;
    return 2;
}
inline uint8_t bin_bq(int q) noexcept {
    if (q < 15) return 0;
    if (q < 25) return 1;
    return 2;
}
inline uint8_t bin_mq(int m) noexcept {
    if (m < kMinMidMapq) return 0;
    if (m < 35) return 1;
    return 2;
}
inline uint8_t bin_nm(int excess_nm, int aligned_len) noexcept {
    const int eff = std::max(50, aligned_len);
    if (excess_nm * 25 >= eff) return 0;
    if (excess_nm * 75 >= eff * 2) return 1;
    return 2;
}

inline void attach_cram_reference(samFile* fp, const std::string& ref_fasta) {
    if (fp && !ref_fasta.empty() && hts_set_fai_filename(fp, ref_fasta.c_str()) != 0) {
        throw std::runtime_error("Failed to attach reference FASTA for CRAM decoding: " + ref_fasta);
    }
}

inline std::vector<std::pair<std::string, int64_t>> validate_and_list_contigs(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta
) {
    // Validate FASTA + index
    FaiPtr fai(fai_load_format(ref_fasta.c_str(), FAI_FASTA));
    if (!fai) {
        throw std::runtime_error("Failed to open reference FASTA or index: " + ref_fasta);
    }
    SamFilePtr tf(sam_open(tumor_bam.c_str(), "r"));
    if (!tf) throw std::runtime_error("Failed to open tumor BAM: " + tumor_bam);
    attach_cram_reference(tf.get(), ref_fasta);
    SamHdrPtr th(sam_hdr_read(tf.get()));
    if (!th || th->n_targets <= 0) throw std::runtime_error("Corrupt or empty tumor BAM header: " + tumor_bam);
    HtsIdxPtr ti(sam_index_load(tf.get(), tumor_bam.c_str()));
    if (!ti) throw std::runtime_error("Missing BAM index for tumor BAM: " + tumor_bam);

    if (!normal_bam.empty()) {
        SamFilePtr nf(sam_open(normal_bam.c_str(), "r"));
        if (!nf) throw std::runtime_error("Failed to open normal BAM: " + normal_bam);
        attach_cram_reference(nf.get(), ref_fasta);
        SamHdrPtr nh(sam_hdr_read(nf.get()));
        if (!nh || nh->n_targets <= 0) throw std::runtime_error("Corrupt or empty normal BAM header: " + normal_bam);
        HtsIdxPtr ni(sam_index_load(nf.get(), normal_bam.c_str()));
        if (!ni) throw std::runtime_error("Missing BAM index for normal BAM: " + normal_bam);
    }

    std::vector<std::pair<std::string, int64_t>> out;
    out.reserve(th->n_targets);
    for (int i = 0; i < th->n_targets; ++i) {
        const char* nm = sam_hdr_tid2name(th.get(), i);
        int64_t ln = static_cast<int64_t>(sam_hdr_tid2len(th.get(), i));
        if (nm && ln > 0) out.emplace_back(nm, ln);
    }
    return out;
}

inline std::string fetch_ref_upper(faidx_t* fai, const std::string& chrom, int64_t s0, int64_t e0) {
    if (e0 <= s0) return {};
    hts_pos_t len = 0;
    char* raw = faidx_fetch_seq64(fai, chrom.c_str(), static_cast<hts_pos_t>(s0), static_cast<hts_pos_t>(e0 - 1), &len);
    if (!raw || len <= 0) {
        if (raw) std::free(raw);
        return std::string(static_cast<size_t>(e0 - s0), 'N');
    }
    std::string out(static_cast<size_t>(e0 - s0), 'N');
    int64_t cp = std::min<int64_t>(len, e0 - s0);
    for (int64_t i = 0; i < cp; ++i) {
        char c = raw[i];
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
        out[static_cast<size_t>(i)] = c;
    }
    std::free(raw);
    return out;
}

inline uint8_t base_to_seq4(char c) noexcept {
    static constexpr std::array<uint8_t, 256> kLut = []() {
        std::array<uint8_t, 256> t{};
        t.fill(0);
        t[static_cast<std::size_t>('A')] = 1; t[static_cast<std::size_t>('a')] = 1;
        t[static_cast<std::size_t>('C')] = 2; t[static_cast<std::size_t>('c')] = 2;
        t[static_cast<std::size_t>('G')] = 4; t[static_cast<std::size_t>('g')] = 4;
        t[static_cast<std::size_t>('T')] = 8; t[static_cast<std::size_t>('t')] = 8;
        return t;
    }();
    return kLut[static_cast<unsigned char>(c)];
}

inline uint64_t load_u64_unaligned(const uint8_t* p) noexcept {
    uint64_t v = 0;
    std::memcpy(&v, p, sizeof(v));
    return v;
}

// True iff all 16 packed 4-bit bases in seq match ref (both strictly in {A=1, C=2, G=4, T=8}, no N/'='/IUPAC).
// Caller guarantees qidx is even, qidx + 16 <= qlen, and r_off + 16 <= rlen.
inline bool match16_exact_acgt(
    const uint8_t* seq, int32_t qidx,
    const uint8_t* ref_p0, const uint8_t* ref_p1, int64_t r_off
) noexcept {
    const uint64_t sw = load_u64_unaligned(seq + (qidx >> 1));
    const uint64_t rw = load_u64_unaligned(((r_off & 1) == 0 ? ref_p0 : ref_p1) + (r_off >> 1));
    if (sw != rw) return false;
    // Every valid ref nibble is in {1, 2, 4, 8}; invalid ('N') is 0. Detect any zero nibble.
    return (((rw - 0x1111111111111111ULL) & ~rw & 0x8888888888888888ULL) == 0ULL);
}

// True iff all 8 bytes lie in [lo, 127] (excludes low-Q and 0xff missing quality).
template <uint8_t Lo>
inline bool qual8_ge(uint64_t qw) noexcept {
    constexpr uint64_t kLo = static_cast<uint64_t>(Lo) * 0x0101010101010101ULL;
    return (((qw - kLo) | qw) & 0x8080808080808080ULL) == 0ULL;
}

// True iff all 8 bytes lie in [Lo, Hi] where Lo <= Hi <= 127.
template <uint8_t Lo, uint8_t Hi>
inline bool qual8_in(uint64_t qw) noexcept {
    constexpr uint64_t kLo = static_cast<uint64_t>(Lo) * 0x0101010101010101ULL;
    constexpr uint64_t kHi = static_cast<uint64_t>(127u - Hi) * 0x0101010101010101ULL;
    return (((qw - kLo) | (qw + kHi)) & 0x8080808080808080ULL) == 0ULL;
}

inline bool match8_exact_acgt(
    const uint8_t* seq, int32_t qidx,
    const uint8_t* ref_p0, const uint8_t* ref_p1, int64_t r_off
) noexcept {
    uint32_t sw = 0, rw = 0;
    std::memcpy(&sw, seq + (qidx >> 1), 4);
    std::memcpy(&rw, ((r_off & 1) == 0 ? ref_p0 : ref_p1) + (r_off >> 1), 4);
    if (sw != rw) return false;
    return (((rw - 0x11111111u) & ~rw & 0x88888888u) == 0u);
}

inline bool match4_exact_acgt(
    const uint8_t* seq, int32_t qidx,
    const uint8_t* ref_p0, const uint8_t* ref_p1, int64_t r_off
) noexcept {
    uint16_t sw = 0, rw = 0;
    std::memcpy(&sw, seq + (qidx >> 1), 2);
    std::memcpy(&rw, ((r_off & 1) == 0 ? ref_p0 : ref_p1) + (r_off >> 1), 2);
    if (sw != rw) return false;
    return (((static_cast<uint32_t>(rw) - 0x1111u) & ~static_cast<uint32_t>(rw) & 0x8888u) == 0u);
}

template <uint8_t Lo>
inline bool qual4_ge(const uint8_t* qual) noexcept {
    uint32_t qw = 0;
    std::memcpy(&qw, qual, 4);
    constexpr uint32_t kLo = static_cast<uint32_t>(Lo) * 0x01010101u;
    return (((qw - kLo) | qw) & 0x80808080u) == 0u;
}

inline void build_ref_packed(
    const std::string& ref,
    std::vector<uint8_t>& p0,
    std::vector<uint8_t>& p1
) {
    const std::size_t n = ref.size();
    const std::size_t pn = (n + 2) / 2 + 8;
    p0.assign(pn, 0);
    p1.assign(pn, 0);
    const char* rp = ref.data();
    uint8_t* o0 = p0.data();
    uint8_t* o1 = p1.data();
    for (std::size_t i = 0; i < n; i += 2) {
        const uint8_t b0 = base_to_seq4(rp[i]);
        const uint8_t b1 = (i + 1 < n) ? base_to_seq4(rp[i + 1]) : 0u;
        const uint8_t b2 = (i + 2 < n) ? base_to_seq4(rp[i + 2]) : 0u;
        o0[i >> 1] = static_cast<uint8_t>((b0 << 4) | b1);
        o1[i >> 1] = static_cast<uint8_t>((b1 << 4) | b2);
    }
}

inline void fetch_ref_and_idx(
    faidx_t* fai,
    const std::string& chrom,
    int64_t s0,
    int64_t e0,
    std::string& out,
    std::vector<int8_t>& out_idx
) {
    if (e0 <= s0) { out.clear(); out_idx.clear(); return; }
    const std::size_t n = static_cast<std::size_t>(e0 - s0);
    out.resize(n);
    out_idx.resize(n);
    hts_pos_t len = 0;
    char* raw = faidx_fetch_seq64(fai, chrom.c_str(), static_cast<hts_pos_t>(s0), static_cast<hts_pos_t>(e0 - 1), &len);
    char* op = out.data();
    int8_t* ip = out_idx.data();
    if (!raw || len <= 0) {
        if (raw) std::free(raw);
        std::memset(op, 'N', n);
        std::memset(ip, -1, n);
        return;
    }
    const std::size_t cp = static_cast<std::size_t>(std::min<int64_t>(len, e0 - s0));
    for (std::size_t i = 0; i < cp; ++i) {
        char c = raw[i];
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
        op[i] = c;
        ip[i] = static_cast<int8_t>(base_to_idx(c));
    }
    if (cp < n) {
        std::memset(op + cp, 'N', n - cp);
        std::memset(ip + cp, -1, n - cp);
    }
    std::free(raw);
}

inline int homopolymer_len(const std::string& ref, int64_t idx) noexcept {
    int64_t n = static_cast<int64_t>(ref.size());
    if (idx < 0 || idx >= n) return 1;
    auto run_at = [&](int64_t p) -> int {
        if (p < 0 || p >= n) return 1;
        char c = ref[static_cast<size_t>(p)];
        if (base_to_idx(c) < 0) return 1;
        int r = 1;
        for (int64_t j = p + 1; j < n && ref[static_cast<size_t>(j)] == c && r < 30; ++j) ++r;
        for (int64_t j = p - 1; j >= 0 && ref[static_cast<size_t>(j)] == c && r < 30; --j) ++r;
        return r;
    };
    return std::max({run_at(idx - 1), run_at(idx), run_at(idx + 1)});
}

// Unified tandem-repeat bin covering motif periods 1..6 (0=unique, 1=mild, 2=moderate, 3=long STR/homopolymer).
inline int tandem_repeat_bin(const std::string& ref, int64_t idx, int right_pad = 1) noexcept {
    int64_t n = static_cast<int64_t>(ref.size());
    int hp = homopolymer_len(ref, idx);
    if (hp < 12 && right_pad > 1) {
        for (int d = 2; d <= right_pad; ++d) {
            if (idx + d < n) hp = std::max(hp, homopolymer_len(ref, idx + d));
        }
    }
    if (hp >= 12) return 3;
    int max_span = 0;
    int64_t lo = std::max<int64_t>(0, idx - 1);
    int64_t hi = std::min<int64_t>(n - 1, idx + right_pad);
    for (int k = 2; k <= 6; ++k) {
        int64_t best_k = 0;
        for (int64_t seed = lo; seed <= hi; ++seed) {
            // Check both forward (left-edge/interior) and backward (right-edge) periodicity
            for (int dir = 0; dir < 2; ++dir) {
                int64_t a = (dir == 0) ? seed : (seed - k);
                int64_t b = a + k;
                if (a < 0 || b >= n || ref[static_cast<size_t>(a)] != ref[static_cast<size_t>(b)]) continue;
                int64_t l = a;
                while (l > 0 && a - l < 44 && ref[static_cast<size_t>(l - 1)] == ref[static_cast<size_t>(l - 1 + k)]) --l;
                int64_t r = b;
                while (r + 1 < n && r - b < 44 && ref[static_cast<size_t>(r + 1)] == ref[static_cast<size_t>(r + 1 - k)]) ++r;
                int64_t span = r - l + 1;
                if (span >= 3 * k && span > best_k) best_k = span;
            }
        }
        if (best_k > max_span) max_span = static_cast<int>(best_k);
    }
    if (hp >= 12 || max_span >= 18) return 3;
    if (hp >= 7 || max_span >= 12) return 2;
    if (hp >= 5 || max_span >= 8) return 1;
    return 0;
}

// Exact O(n) precomputation of tandem_repeat_bin(ref, start_idx + off, 1) and (..., 4) for off in [0, L).
inline void compute_repeat_bins_linear(
    const std::string& ref,
    const int8_t* ref_idx,
    int64_t start_idx,
    int64_t L,
    std::vector<uint8_t>& rb1,
    std::vector<uint8_t>& rb4,
    std::vector<uint8_t>& hp_bin,
    std::vector<uint8_t>& seed_bin
) {
    const int64_t n = static_cast<int64_t>(ref.size());
    rb1.resize(static_cast<std::size_t>(L));
    rb4.resize(static_cast<std::size_t>(L));
    if (L <= 0 || n <= 0) {
        std::fill(rb1.begin(), rb1.end(), uint8_t(0));
        std::fill(rb4.begin(), rb4.end(), uint8_t(0));
        return;
    }
    hp_bin.assign(static_cast<std::size_t>(n), 0);
    seed_bin.assign(static_cast<std::size_t>(n), 0);
    const char* rp = ref.data();
    // Homopolymer run lengths (matches homopolymer_len: base_to_idx >= 0, thresholds 5/7/12)
    periodic_intervals(rp, n, 1, 5, [&](int64_t a, int64_t b) {
        if (ref_idx[a] < 0) return;
        const auto r = b - a;
        std::memset(hp_bin.data() + a, r >= 12 ? 3 : r >= 7 ? 2 : 1, static_cast<std::size_t>(r));
    });
    // At least three periods span the two overlapping seed ranges.
    // Raw equality includes runs of ambiguous symbols here.
    for (int k = 2; k <= 6; ++k) {
        periodic_intervals(rp, n, k, std::max(3 * k, 8), [&](int64_t a, int64_t b) {
            const uint8_t score = b - a >= 18 ? 3 : b - a >= 12 ? 2 : 1;
            for (int64_t p = a; p < b; ++p) {
                auto& v = seed_bin[static_cast<std::size_t>(p)];
                v = std::max(v, score);
            }
        });
    }
    const uint8_t* sb = seed_bin.data();
    const uint8_t* hb = hp_bin.data();
    uint8_t* o1 = rb1.data();
    uint8_t* o4 = rb4.data();
    const bool interior_ok = (start_idx >= 1 && start_idx + L + 4 < n);
    if (interior_ok) {
        for (int64_t off = 0; off < L; ++off) {
            const int64_t p = start_idx + off;
            uint8_t h1 = std::max({hb[p - 1], hb[p], hb[p + 1]});
            uint8_t s1 = std::max({sb[p - 1], sb[p], sb[p + 1]});
            uint8_t b1 = std::max(h1, s1);
            o1[off] = b1;
            if (b1 == 3u) {
                o4[off] = 3u;
            } else {
                uint8_t h4 = std::max({hb[p + 2], hb[p + 3], hb[p + 4], hb[p + 5]});
                uint8_t s4 = std::max({sb[p + 2], sb[p + 3], sb[p + 4]});
                o4[off] = std::max(b1, std::max(h4, s4));
            }
        }
    } else {
        for (int64_t off = 0; off < L; ++off) {
            const int64_t idx = start_idx + off;
            auto get_h = [&](int64_t q) -> uint8_t { return (q >= 0 && q < n) ? hb[q] : 0u; };
            uint8_t h1 = std::max({get_h(idx - 1), get_h(idx), get_h(idx + 1)});
            uint8_t s1 = 0u;
            int64_t lo = std::max<int64_t>(0, idx - 1);
            int64_t hi1 = std::min<int64_t>(n - 1, idx + 1);
            for (int64_t q = lo; q <= hi1; ++q) if (sb[q] > s1) s1 = sb[q];
            uint8_t b1 = std::max(h1, s1);
            o1[off] = b1;
            uint8_t h4 = h1;
            for (int d = 2; d <= 4; ++d) {
                if (idx + d < n) h4 = std::max({h4, get_h(idx + d - 1), get_h(idx + d), get_h(idx + d + 1)});
            }
            uint8_t s4 = s1;
            int64_t hi4 = std::min<int64_t>(n - 1, idx + 4);
            for (int64_t q = hi1 + 1; q <= hi4; ++q) if (sb[q] > s4) s4 = sb[q];
            o4[off] = std::max(h4, s4);
        }
    }
}

// Canonical left-alignment & parsimonious trimming (Tan-Abecasis-Kang 2015).
inline void normalize_indel(
    const std::string& ref_slice,
    int64_t slice_start0,
    int64_t& pos0,
    std::string& ref_a,
    std::string& alt_a
) {
    while (!ref_a.empty() && !alt_a.empty() && ref_a.back() == alt_a.back()) {
        ref_a.pop_back();
        alt_a.pop_back();
        if (ref_a.empty() || alt_a.empty()) {
            if (pos0 <= slice_start0) {
                char pad = (pos0 >= slice_start0 && pos0 < slice_start0 + static_cast<int64_t>(ref_slice.size()))
                    ? ref_slice[static_cast<size_t>(pos0 - slice_start0)] : 'N';
                ref_a.insert(ref_a.begin(), pad);
                alt_a.insert(alt_a.begin(), pad);
                break;
            }
            --pos0;
            char left = ref_slice[static_cast<size_t>(pos0 - slice_start0)];
            ref_a.insert(ref_a.begin(), left);
            alt_a.insert(alt_a.begin(), left);
        }
    }
    while (ref_a.size() > 1 && alt_a.size() > 1 && ref_a.front() == alt_a.front()) {
        ref_a.erase(ref_a.begin());
        alt_a.erase(alt_a.begin());
        ++pos0;
    }
}

struct CalStats {
    uint64_t n_reads = 0;
    uint64_t n_reads_seq = 0;
    uint64_t n_reads_no_qual = 0;
    uint64_t n_n_reads_seq = 0;      // normal reads with a sequence, and those of them without base qualities
    uint64_t n_n_reads_no_qual = 0;
    uint64_t n_t_fdup = 0, n_t_r1_prop = 0, n_t_r1_dup_est = 0;
    uint64_t n_n_fdup = 0, n_n_r1_prop = 0, n_n_r1_dup_est = 0;
    uint64_t n_reads_mi = 0;
    uint64_t n_dup_pairs = 0;
    uint64_t n_ss_mols = 0;
    uint64_t t_cov_dpsum = 0;
    uint64_t t_call_sites = 0;

    std::array<uint64_t, 4> ref_f1r2{};
    std::array<uint64_t, 4> ref_f2r1{};
    std::array<uint64_t, 12> err_f1r2{};
    std::array<uint64_t, 12> err_f2r1{};
    // Empirical read-end (0:0..3, 1:4..11, 2:>=12) and interior q_eff-tier (0:20..29, 1:30..34, 2:35..39, 3:>=40) stats
    std::array<uint64_t, 3> ed_tot{};
    std::array<uint64_t, 3> ed_err{};
    std::array<uint64_t, 4> bq_tot{};
    std::array<uint64_t, 4> bq_err{};

    std::array<uint64_t, 4> n_ref_tot{};
    std::array<uint64_t, 12> n_err_tot{};
    // Log-spaced depth histogram bins over [25, 1000] for right-truncated Beta-Binomial fitting.
    static constexpr int kRtbbBins = 24;
    static constexpr int kRtbbSnvBins = 30;
    std::array<std::array<uint64_t, 4>, kRtbbSnvBins> n_rtbb_hist{};
    std::array<uint64_t, kRtbbSnvBins> n_rtbb_dpsum{};
    std::array<uint64_t, kRtbbSnvBins> n_rtbb_sites{};
    // Normal-only RT-BB histograms for repeat-bin SNVs (bins 1..3) and indels (bins 0..3).
    std::array<std::array<std::array<uint64_t, 4>, kRtbbBins>, 3> n_rtbb_rsnv_hist{};
    std::array<std::array<uint64_t, kRtbbBins>, 3> n_rtbb_rsnv_dpsum{};
    std::array<std::array<uint64_t, kRtbbBins>, 3> n_rtbb_rsnv_sites{};
    static constexpr int kRtbbIndK = 6;
    std::array<std::array<uint64_t, kRtbbIndK>, kRtbbSnvBins> t_rtbb_snv_hist{};
    std::array<std::array<std::array<uint64_t, kRtbbIndK>, kRtbbBins>, 3> t_rtbb_rsnv_hist{};
    std::array<std::array<std::array<uint64_t, kRtbbIndK>, kRtbbBins>, 4> n_rtbb_ins_hist{};
    std::array<std::array<std::array<uint64_t, kRtbbIndK>, kRtbbBins>, 4> n_rtbb_del_hist{};
    std::array<std::array<uint64_t, kRtbbBins>, 4> n_rtbb_ind_dpsum{};
    std::array<std::array<uint64_t, kRtbbBins>, 4> n_rtbb_ind_sites{};
    // Normal-masked (n_dp >= 15, n_alt == 0, rep_bin == 0) tumor 2D orientation-resolved histograms
    // per pyrimidine class (0..5) and log-spaced depth bin over [25, 1000]:
    // cells: 0:k=0, 1:k=1, 2:k=2_same, 3:k=2_mix, 4:k=3_same, 5:k=3_mix, ..., 10:k>=6_same, 11:k>=6_mix.
    static constexpr int kRtbbTumorBins = 12;
    static constexpr int kRtbbTumorCells = 12;
    std::array<std::array<std::array<uint64_t, kRtbbTumorCells>, kRtbbTumorBins>, 6> t_rtbb_hist{};
    std::array<std::array<uint64_t, kRtbbTumorBins>, 2> t_rtbb_dpsum{};
    std::array<std::array<uint64_t, kRtbbTumorBins>, 2> t_rtbb_sites{};
    // 4-bp binned proper-pair fragment-length histogram covering [0, 2000) bp (normal preferred, else tumor).
    static constexpr int kIsizeBins = 500; // Covers [0, 2000) bp at 4-bp resolution (matches kMaxSvDelLen).
    static constexpr int kIsizeBinWidth = 4;
    std::array<uint32_t, kIsizeBins> t_isize_hist{};
    std::array<uint32_t, kIsizeBins> n_isize_hist{};

    std::array<uint64_t, 4> rep_snv_tot{};
    std::array<uint64_t, 4> rep_snv_err{};
    std::array<uint64_t, 4> hp_tot{};
    std::array<uint64_t, 4> hp_ins{};
    std::array<uint64_t, 4> hp_del{};
    std::array<uint64_t, 4> hp_ins_long{};
    std::array<uint64_t, 4> hp_del_long{};
    std::array<uint64_t, 4> n_hp_tot{};
    std::array<uint64_t, 4> n_hp_ins{};
    std::array<uint64_t, 4> n_hp_del{};

    // Read-level 7-channel mismatch feature histogram (6 binary bits: f1r2, end_near, clip_near, mq_low, bq_low, nm_high)
    std::array<uint64_t, 64> mm_feat_hist{};
    std::array<uint64_t, 64> ref_feat_hist{};

    uint64_t dup_site_pairs = 0;
    uint64_t dup_site_alt_bg = 0;
    uint64_t dup_site_disc = 0;

    uint64_t bg_ref_f1r2 = 0;
    uint64_t bg_ref_fwd = 0;
    uint64_t bg_ref_tot = 0;

    // Callable-reference locus-geometry MoM accumulators (interior strand & 3-bin read-end)
    uint64_t str_m_sites = 0;
    uint64_t str_sum_n = 0;
    uint64_t str_sum_f = 0;
    double str_sum_f2_n = 0.0;
    uint64_t end_m_sites = 0;
    uint64_t end_sum_n = 0;
    std::array<uint64_t, 3> end_sum_c{};
    std::array<double, 3> end_sum_c2_n{};

    void add(const CalStats& o) {
        n_reads += o.n_reads;
        n_reads_seq += o.n_reads_seq;
        n_reads_no_qual += o.n_reads_no_qual;
        n_n_reads_seq += o.n_n_reads_seq;
        n_n_reads_no_qual += o.n_n_reads_no_qual;
        n_t_fdup += o.n_t_fdup; n_t_r1_prop += o.n_t_r1_prop; n_t_r1_dup_est += o.n_t_r1_dup_est;
        n_n_fdup += o.n_n_fdup; n_n_r1_prop += o.n_n_r1_prop; n_n_r1_dup_est += o.n_n_r1_dup_est;
        n_reads_mi += o.n_reads_mi;
        n_dup_pairs += o.n_dup_pairs;
        n_ss_mols += o.n_ss_mols;
        t_cov_dpsum += o.t_cov_dpsum;
        t_call_sites += o.t_call_sites;
        for (int i = 0; i < 4; ++i) {
            ref_f1r2[i] += o.ref_f1r2[i];
            ref_f2r1[i] += o.ref_f2r1[i];
            n_ref_tot[i] += o.n_ref_tot[i];
            bq_tot[i] += o.bq_tot[i];
            bq_err[i] += o.bq_err[i];
        }
        for (int i = 0; i < 3; ++i) {
            ed_tot[i] += o.ed_tot[i];
            ed_err[i] += o.ed_err[i];
        }
        for (int bi = 0; bi < kRtbbSnvBins; ++bi) {
            n_rtbb_dpsum[bi] += o.n_rtbb_dpsum[bi];
            n_rtbb_sites[bi] += o.n_rtbb_sites[bi];
            for (int k = 0; k < 4; ++k) n_rtbb_hist[bi][k] += o.n_rtbb_hist[bi][k];
            for (int k = 0; k < kRtbbIndK; ++k) t_rtbb_snv_hist[bi][k] += o.t_rtbb_snv_hist[bi][k];
        }
        for (int bi = 0; bi < kRtbbBins; ++bi) {
            for (int rb = 0; rb < 3; ++rb) {
                n_rtbb_rsnv_dpsum[rb][bi] += o.n_rtbb_rsnv_dpsum[rb][bi];
                n_rtbb_rsnv_sites[rb][bi] += o.n_rtbb_rsnv_sites[rb][bi];
                for (int k = 0; k < 4; ++k) n_rtbb_rsnv_hist[rb][bi][k] += o.n_rtbb_rsnv_hist[rb][bi][k];
                for (int k = 0; k < kRtbbIndK; ++k) t_rtbb_rsnv_hist[rb][bi][k] += o.t_rtbb_rsnv_hist[rb][bi][k];
            }
            for (int rb = 0; rb < 4; ++rb) {
                n_rtbb_ind_dpsum[rb][bi] += o.n_rtbb_ind_dpsum[rb][bi];
                n_rtbb_ind_sites[rb][bi] += o.n_rtbb_ind_sites[rb][bi];
                for (int k = 0; k < kRtbbIndK; ++k) {
                    n_rtbb_ins_hist[rb][bi][k] += o.n_rtbb_ins_hist[rb][bi][k];
                    n_rtbb_del_hist[rb][bi][k] += o.n_rtbb_del_hist[rb][bi][k];
                }
            }
        }
        for (int bi = 0; bi < kRtbbTumorBins; ++bi) {
            for (int ct = 0; ct < 2; ++ct) {
                t_rtbb_dpsum[ct][bi] += o.t_rtbb_dpsum[ct][bi];
                t_rtbb_sites[ct][bi] += o.t_rtbb_sites[ct][bi];
            }
            for (int pc = 0; pc < 6; ++pc) {
                for (int c = 0; c < kRtbbTumorCells; ++c) {
                    t_rtbb_hist[pc][bi][c] += o.t_rtbb_hist[pc][bi][c];
                }
            }
        }
        for (int i = 0; i < kIsizeBins; ++i) {
            t_isize_hist[i] += o.t_isize_hist[i];
            n_isize_hist[i] += o.n_isize_hist[i];
        }
        for (int i = 0; i < 12; ++i) {
            err_f1r2[i] += o.err_f1r2[i];
            err_f2r1[i] += o.err_f2r1[i];
            n_err_tot[i] += o.n_err_tot[i];
        }
        for (int i = 0; i < 4; ++i) {
            rep_snv_tot[i] += o.rep_snv_tot[i];
            rep_snv_err[i] += o.rep_snv_err[i];
            hp_tot[i] += o.hp_tot[i];
            hp_ins[i] += o.hp_ins[i];
            hp_del[i] += o.hp_del[i];
            hp_ins_long[i] += o.hp_ins_long[i];
            hp_del_long[i] += o.hp_del_long[i];
            n_hp_tot[i] += o.n_hp_tot[i];
            n_hp_ins[i] += o.n_hp_ins[i];
            n_hp_del[i] += o.n_hp_del[i];
        }
        for (int i = 0; i < 64; ++i) {
            mm_feat_hist[i] += o.mm_feat_hist[i];
            ref_feat_hist[i] += o.ref_feat_hist[i];
        }
        dup_site_pairs += o.dup_site_pairs;
        dup_site_alt_bg += o.dup_site_alt_bg;
        dup_site_disc += o.dup_site_disc;
        bg_ref_f1r2 += o.bg_ref_f1r2;
        bg_ref_fwd += o.bg_ref_fwd;
        bg_ref_tot += o.bg_ref_tot;
        str_m_sites += o.str_m_sites;
        str_sum_n += o.str_sum_n;
        str_sum_f += o.str_sum_f;
        str_sum_f2_n += o.str_sum_f2_n;
        end_m_sites += o.end_m_sites;
        end_sum_n += o.end_sum_n;
        for (int i = 0; i < 3; ++i) {
            end_sum_c[i] += o.end_sum_c[i];
            end_sum_c2_n[i] += o.end_sum_c2_n[i];
        }
    }
};

struct RawReadObs {
    Hash128 mol_h{};
    Hash128 qh{};
    int32_t allele = 0;   // SNV: 0..3 base idx; Indel: 0=ref, >=1 index into allele table
    uint8_t mi_strand = 0; // 0=none, 1=A, 2=B
    uint8_t has_mi = 0;
    uint8_t bq = 0;
    uint8_t mq = 0;
    uint8_t f1r2 = 0;
    uint8_t is_rev = 0;
    uint8_t end_b = 2;
    uint8_t clip_b = 2;
    uint8_t nm_b = 2;
    uint8_t is_r2 = 0;
    uint8_t no_qual = 0;
};

// Until all split alignments have been seen, observations of every
// breakpoint must stay in file order. Usually the molecule key is the
// read key. Store it once, then unpack just one site for the original
// sorting and consensus calculation. Do not identify or combine reads.
class BreakpointColumn {
    std::vector<uint8_t> data;
    std::size_t count = 0;
  public:
    void push_back(const RawReadObs& x) {
        const auto at = data.size();
        // Allele 3 is not a breakpoint label. Reserve it for an exact
        // full record if a producer supplies values outside these bins.
        if (x.allele < 0 || x.allele > 2 || x.mi_strand > 3 || x.end_b > 3 || x.clip_b > 3 || x.nm_b > 3 ||
            (x.has_mi | x.f1r2 | x.is_rev | x.is_r2 | x.no_qual) > 1) {
            data.resize(at + 1 + sizeof(x));
            data[at] = 3;
            std::memcpy(data.data() + at + 1, &x, sizeof(x));
        } else {
            const bool distinct = x.mol_h != x.qh;
            data.resize(at + 4 + sizeof(Hash128) * (1 + distinct));
            auto* p = data.data() + at;
            p[0] = static_cast<uint8_t>(x.allele | x.mi_strand << 2 | x.has_mi << 4 | x.f1r2 << 5 | x.is_rev << 6 | x.is_r2 << 7);
            p[1] = static_cast<uint8_t>(x.end_b | x.clip_b << 2 | x.nm_b << 4 | x.no_qual << 6 | distinct << 7);
            p[2] = x.bq;
            p[3] = x.mq;
            std::memcpy(p + 4, &x.qh, sizeof(x.qh));
            if (distinct) std::memcpy(p + 4 + sizeof(x.qh), &x.mol_h, sizeof(x.mol_h));
        }
        ++count;
    }
    void take(std::vector<RawReadObs>& out) {
        out.clear();
        out.reserve(count);
        auto* p = data.data();
        for (std::size_t i = 0; i < count; ++i) {
            auto& x = out.emplace_back();
            if (*p == 3) {
                std::memcpy(&x, p + 1, sizeof(x));
                p += 1 + sizeof(x);
                continue;
            }
            x.allele = *p & 3;
            x.mi_strand = (*p >> 2) & 3;
            x.has_mi = (*p >> 4) & 1;
            x.f1r2 = (*p >> 5) & 1;
            x.is_rev = (*p >> 6) & 1;
            x.is_r2 = *p >> 7;
            x.end_b = p[1] & 3;
            x.clip_b = (p[1] >> 2) & 3;
            x.nm_b = (p[1] >> 4) & 3;
            x.no_qual = (p[1] >> 6) & 1;
            x.bq = p[2];
            x.mq = p[3];
            std::memcpy(&x.qh, p + 4, sizeof(x.qh));
            const bool distinct = p[1] >> 7;
            if (distinct) std::memcpy(&x.mol_h, p + 4 + sizeof(x.qh), sizeof(x.mol_h));
            else x.mol_h = x.qh;
            p += 4 + sizeof(Hash128) * (1 + distinct);
        }
        release();
    }
    void release() {
        std::vector<uint8_t>().swap(data);
        count = 0;
    }
};

struct CollapsedObs {
    int32_t allele = 0;
    uint8_t bq = 0;
    uint8_t mq = 0;
    uint8_t f1r2 = 0;
    uint8_t is_rev = 0;
    uint8_t end_b = 2;
    uint8_t clip_b = 2;
    uint8_t nm_b = 2;
    uint8_t is_duplex = 0;
    uint8_t no_qual = 0;
};

struct LocusCollapsed {
    std::vector<CollapsedObs> obs;
    std::vector<int32_t> disc_alleles; // one entry per strand of each discordant pair
    int32_t n_dup_tot = 0;
};

inline void collapse_observations(std::vector<RawReadObs>& raw, int n_alleles, LocusCollapsed& out) {
    out.obs.clear();
    out.disc_alleles.clear();
    out.n_dup_tot = 0;
    if (raw.empty()) return;

    std::sort(raw.begin(), raw.end(), [](const RawReadObs& a, const RawReadObs& b) {
        if (a.has_mi != b.has_mi) return a.has_mi < b.has_mi;
        if (a.mol_h != b.mol_h) return a.mol_h < b.mol_h;
        if (a.mi_strand != b.mi_strand) return a.mi_strand < b.mi_strand;
        if (a.qh != b.qh) return a.qh < b.qh;
        if (a.is_r2 != b.is_r2) return a.is_r2 < b.is_r2;
        return a.allele < b.allele;
    });

    auto make_sscs = [&](size_t l, size_t r, CollapsedObs& res) -> bool {
        if (r - l == 1) {
            const auto& x = raw[l];
            res = {x.allele, x.bq, x.mq, x.f1r2, x.is_rev, x.end_b, x.clip_b, x.nm_b, 0, x.no_qual};
            return true;
        }
        // Small stack buffer for SNVs (n_alleles <= 4), vector fallback for indels
        double stack_w[16] = {0.0};
        std::vector<double> heap_w;
        double* w = stack_w;
        if (n_alleles > 16) {
            heap_w.assign(static_cast<size_t>(n_alleles), 0.0);
            w = heap_w.data();
        }
        double tot_w = 0.0;
        for (size_t i = l; i < r; ++i) {
            int al = raw[i].allele;
            if (al < 0 || al >= n_alleles) continue;
            double wi = std::max(1.0, static_cast<double>(raw[i].bq));
            w[al] += wi;
            tot_w += wi;
        }
        if (tot_w <= 0.0) return false;
        int best_a = 0;
        for (int a = 1; a < n_alleles; ++a) {
            if (w[a] > w[best_a]) best_a = a;
        }
        if (w[best_a] < 0.70 * tot_w) return false; // ambiguous family
        // Deterministic representative among supporting reads (highest BQ, then real BQ over QUAL='*', then lowest index)
        size_t rep = l;
        bool found_rep = false;
        uint8_t max_bq = 0, max_mq = 0, max_end = 0, max_clip = 0;
        uint8_t all_no_qual = 1;
        for (size_t i = l; i < r; ++i) {
            if (raw[i].allele != best_a) continue;
            if (!found_rep || raw[i].bq > max_bq || (raw[i].bq == max_bq && !raw[i].no_qual && raw[rep].no_qual)) {
                found_rep = true;
                max_bq = raw[i].bq;
                rep = i;
            }
            if (!raw[i].no_qual) all_no_qual = 0;
            if (raw[i].mq > max_mq) max_mq = raw[i].mq;
            if (raw[i].end_b > max_end) max_end = raw[i].end_b;
            if (raw[i].clip_b > max_clip) max_clip = raw[i].clip_b;
        }
        const auto& x = raw[rep];
        res = {best_a, std::min<uint8_t>(42, max_bq), max_mq, x.f1r2, x.is_rev, max_end, max_clip, x.nm_b, 0, all_no_qual};
        return true;
    };

    size_t i = 0;
    size_t n = raw.size();
    while (i < n) {
        size_t j = i + 1;
        while (j < n && raw[j].has_mi == raw[i].has_mi && raw[j].mol_h == raw[i].mol_h) ++j;
        if (!raw[i].has_mi) {
            // Overlapping mate pair collapse (same QNAME)
            if (j - i == 1) {
                const auto& x = raw[i];
                out.obs.push_back({x.allele, x.bq, x.mq, x.f1r2, x.is_rev, x.end_b, x.clip_b, x.nm_b, 0, x.no_qual});
            } else {
                // Usually 2 overlapping reads (R1 and R2)
                const auto& a = raw[i];
                const auto& b = raw[i + 1];
                if (j - i == 2 && a.allele != b.allele) {
                    int diff = static_cast<int>(a.bq) - static_cast<int>(b.bq);
                    if (diff >= 15) {
                        out.obs.push_back({a.allele, a.bq, a.mq, a.f1r2, a.is_rev, a.end_b, a.clip_b, a.nm_b, 0, a.no_qual});
                    } else if (diff <= -15) {
                        out.obs.push_back({b.allele, b.bq, b.mq, b.f1r2, b.is_rev, b.end_b, b.clip_b, b.nm_b, 0, b.no_qual});
                    }
                    // else discordant overlap -> discard
                } else {
                    CollapsedObs c{};
                    if (make_sscs(i, j, c)) {
                        if (j - i == 2 && a.allele == b.allele && a.is_rev != b.is_rev) {
                            c.nm_b = std::min(a.nm_b, b.nm_b);  // conservative (dirtier) mate mismatch bin
                        }
                        out.obs.push_back(c);
                    }
                }
            }
        } else {
            // UMI molecule: split by mi_strand (0, 1=A, 2=B)
            bool has_a = false, has_b = false;
            CollapsedObs ca{}, cb{};
            size_t k = i;
            while (k < j) {
                size_t k2 = k + 1;
                while (k2 < j && raw[k2].mi_strand == raw[k].mi_strand) ++k2;
                CollapsedObs cs{};
                if (make_sscs(k, k2, cs)) {
                    if (raw[k].mi_strand == 1) { has_a = true; ca = cs; }
                    else if (raw[k].mi_strand == 2) { has_b = true; cb = cs; }
                    else { out.obs.push_back(cs); }
                }
                k = k2;
            }
            if (has_a && has_b) {
                out.n_dup_tot += 1;
                if (ca.allele == cb.allele) {
                    CollapsedObs d = (ca.bq > cb.bq || (ca.bq == cb.bq && (!ca.no_qual || cb.no_qual))) ? ca : cb;
                    d.bq = std::min<uint8_t>(45, std::max(ca.bq, cb.bq));
                    d.mq = std::max(ca.mq, cb.mq);
                    d.end_b = std::max(ca.end_b, cb.end_b);
                    d.clip_b = std::max(ca.clip_b, cb.clip_b);
                    d.is_duplex = 1;
                    d.no_qual = static_cast<uint8_t>(ca.no_qual && cb.no_qual);
                    out.obs.push_back(d);
                } else {
                    out.disc_alleles.push_back(ca.allele);
                    out.disc_alleles.push_back(cb.allele);
                }
            } else if (has_a) {
                out.obs.push_back(ca);
            } else if (has_b) {
                out.obs.push_back(cb);
            }
        }
        i = j;
    }
}

// Infrastructure tile span and memory ceiling (powers of two) for tiled per-thread read caching.
// Keeps peak RSS strictly bounded with transparent htslib streaming fallback.
inline constexpr int64_t kTileBp = 8192;
inline constexpr int64_t kTileCarryPad = 256;
inline constexpr std::size_t kMaxTileCacheBytes = static_cast<std::size_t>(8u) * 1024u * 1024u;
inline constexpr std::size_t kMaxRealignBucketReads = 2048; // Power-of-two per-locus snapshot cap before streaming fallback.

inline std::size_t fast_qname_len(const bam1_t* b, const char* qn) noexcept {
    if (b->core.l_qname > b->core.l_extranul) {
        std::size_t l = static_cast<std::size_t>(b->core.l_qname - b->core.l_extranul - 1);
        if (qn[l] == '\0' && (l == 0 || qn[l - 1] != '\0')) return l;
    }
    return std::strlen(qn);
}

template <typename T>
inline void append_pod(std::vector<T>& v, const T* src, std::size_t n) {
    v.insert(v.end(), src, src + n);
}

struct CachedRead {
    int64_t pos = 0;
    int64_t rend = 0;
    Hash128 mih{};
    uint32_t cigar_off = 0;
    uint32_t seq_off = 0;
    uint32_t qual_off = 0;
    uint32_t qn_off = 0;
    int32_t qlen = 0;
    uint16_t n_cigar = 0;
    uint16_t flag = 0;
    uint16_t qn_len = 0;
    uint8_t mq = 0;
    uint8_t has_mi = 0;
    uint8_t mi_strand = 0;
    uint8_t has_qual = 0;
    uint8_t pad = 0;
};

struct ReadView {
    const uint32_t* cigar = nullptr;
    const uint8_t* seq = nullptr;
    const uint8_t* qual = nullptr;
    const char* qname = nullptr;
    const bam1_t* raw_bam = nullptr;
    int64_t pos = 0;
    int64_t rend = 0;
    Hash128 mih{};
    int32_t qlen = 0;
    uint32_t n_cigar = 0;
    uint16_t flag = 0;
    uint16_t qn_len = 0;
    uint8_t mq = 255; // 255 indicates lazy resolution via raw_bam
    uint8_t has_mi = 0;
    uint8_t mi_strand = 0;
    uint8_t has_qual = 0;

    inline uint8_t resolve_mq(bool is_tumor) const noexcept {
        if (mq != 255) return mq;
        return static_cast<uint8_t>(is_tumor ? effective_mapq(raw_bam) : normal_raw_mapq(raw_bam));
    }
};

// One owner for all payload bytes of a rolling cache or realignment pool.
// Each record starts at a CIGAR word boundary. The original byte charge
// includes a CachedRead per record, so even with up to three extra pad
// bytes, all of the payload fits in that same physical bound.
struct ReadTape {
    std::unique_ptr<uint32_t[]> arena;
    size_t allocated = 0, used = 0;
    static_assert(sizeof(CachedRead) >= alignof(uint32_t));
    static constexpr size_t align(size_t n) {
        return (n + sizeof(uint32_t) - 1) / sizeof(uint32_t) * sizeof(uint32_t);
    }
    void clear() noexcept { used = 0; }
    static void assign(CachedRead& r, size_t start) noexcept {
        r.cigar_off = static_cast<uint32_t>(start / sizeof(uint32_t));
        r.seq_off = static_cast<uint32_t>(start + sizeof(uint32_t) * r.n_cigar);
        r.qual_off = r.seq_off + (static_cast<uint32_t>(r.qlen) + 1) / 2;
        r.qn_off = r.qual_off + (r.has_qual ? static_cast<uint32_t>(r.qlen) : 0);
    }
    void put(size_t limit, CachedRead& r, const uint32_t* cigar,
             const uint8_t* seq, const uint8_t* qual, const char* name) {
        if (!arena || limit > allocated) {
            if (used || limit > UINT32_MAX) throw std::length_error("read tape capacity");
            // Do not zero or touch any page until it is first used.
            arena.reset(new uint32_t[align(limit) / sizeof(uint32_t)]);
            allocated = limit;
        }
        const auto start = align(used);
        const size_t length = static_cast<size_t>(r.qlen);
        const size_t size = sizeof(uint32_t) * r.n_cigar + (length + 1) / 2 +
                            (r.has_qual ? length : 0) + r.qn_len;
        if (start > limit || size > limit - start) throw std::length_error("read tape overflow");
        assign(r, start);
        auto* data = reinterpret_cast<uint8_t*>(arena.get());
        if (r.n_cigar) std::memcpy(arena.get() + r.cigar_off, cigar, sizeof(uint32_t) * r.n_cigar);
        if (r.qlen) std::memcpy(data + r.seq_off, seq, r.qual_off - r.seq_off);
        if (r.has_qual && r.qlen) std::memcpy(data + r.qual_off, qual, static_cast<size_t>(r.qlen));
        if (r.qn_len) std::memcpy(data + r.qn_off, name, r.qn_len);
        used = static_cast<size_t>(r.qn_off) + r.qn_len;
    }
    // The retained entries are visited in their original order, so a move
    // can only go towards the beginning and cannot destroy a future entry.
    size_t keep(CachedRead& r) noexcept {
        const auto from = static_cast<size_t>(r.cigar_off) * sizeof(uint32_t);
        const auto n = static_cast<size_t>(r.qn_off) + r.qn_len - from;
        const auto to = align(used);
        if (to != from && n) {
            auto* data = reinterpret_cast<uint8_t*>(arena.get());
            std::memmove(data + to, data + from, n);
            assign(r, to);
        }
        used = to + n;
        return n;
    }
    void view(const CachedRead& r, ReadView& rv) const noexcept {
        const auto* data = reinterpret_cast<const uint8_t*>(arena.get());
        rv.cigar = arena.get() + r.cigar_off;
        rv.seq = data + r.seq_off;
        rv.qual = r.has_qual ? data + r.qual_off : nullptr;
        rv.qname = reinterpret_cast<const char*>(data + r.qn_off);
    }
};

struct ChunkReadCache {
    int64_t start0 = 0;
    int64_t end0 = 0;
    int64_t max_dropped_rend = std::numeric_limits<int64_t>::min();
    bool truncated = false;
    bool active = false;
    std::size_t approx_bytes = 0;
    std::vector<CachedRead> reads;
    std::vector<int64_t> max_rend;
    ReadTape tape;

    void reset(int64_t s0, int64_t e0) noexcept {
        start0 = s0;
        end0 = e0;
        max_dropped_rend = std::numeric_limits<int64_t>::min();
        truncated = false;
        active = true;
        approx_bytes = 0;
        reads.clear();
        max_rend.clear();
        tape.clear();
    }

    inline void note_dropped(int64_t rend) noexcept {
        if (rend > max_dropped_rend) max_dropped_rend = rend;
    }

    void compact_keep_after(int64_t keep_after, int64_t cur_end0) {
        if (truncated || !active) {
            if (keep_after >= max_dropped_rend) {
                reset(keep_after, cur_end0);
            } else {
                active = false;
                truncated = true;
                end0 = cur_end0;
                reads.clear(); max_rend.clear(); tape.clear();
                approx_bytes = 0;
            }
            return;
        }
        // The retained reads are a subsequence in the same order as their
        // payload spans. Compact each vector leftward without a second cache.
        size_t nr = 0, payload = 0;
        tape.clear();
        const auto start = std::upper_bound(max_rend.begin(), max_rend.end(), keep_after);
        for (size_t i = static_cast<size_t>(start - max_rend.begin()); i < reads.size(); ++i) {
            CachedRead cr = reads[i];
            if (cr.rend <= keep_after) continue;
            payload += tape.keep(cr);
            reads[nr] = cr;
            max_rend[nr] = nr ? std::max(max_rend[nr - 1], cr.rend) : cr.rend;
            ++nr;
        }
        reads.resize(nr);
        max_rend.resize(nr);
        start0 = std::max(start0, keep_after);
        end0 = cur_end0;
        approx_bytes = nr * (sizeof(CachedRead) + sizeof(int64_t)) + payload;
    }

    inline bool covers(int64_t lo, int64_t hi) const noexcept {
        return active && !truncated && lo >= start0 && hi <= end0;
    }

    inline void push(
        int64_t pos, int64_t rend, uint16_t flag, int32_t qlen,
        const uint32_t* cigar, uint32_t n_cigar,
        const uint8_t* seq, const uint8_t* qual, bool has_qual,
        const char* qn, std::size_t qn_len, uint8_t mq,
        bool has_mi, const Hash128& mih, uint8_t mi_strand
    ) {
        if (truncated) { note_dropped(rend); return; }
        if (!reads.empty() && pos < reads.back().pos) {
            truncated = true;
            note_dropped(std::max(max_rend.back(), rend));
            reads.clear(); max_rend.clear(); tape.clear();
            approx_bytes = 0;
            return;
        }
        if (n_cigar > 65535u || qn_len > 65535u || qlen < 0) {
            truncated = true;
            note_dropped(max_rend.empty() ? rend : std::max(max_rend.back(), rend));
            reads.clear(); max_rend.clear(); tape.clear();
            approx_bytes = 0;
            return;
        }
        const std::size_t seq_bytes = static_cast<std::size_t>((qlen + 1) / 2);
        const std::size_t qual_bytes = has_qual ? static_cast<std::size_t>(qlen) : 0u;
        const std::size_t add_bytes = sizeof(CachedRead) + sizeof(int64_t)
            + static_cast<std::size_t>(n_cigar) * sizeof(uint32_t)
            + seq_bytes + qual_bytes + qn_len;
        if (approx_bytes + add_bytes > kMaxTileCacheBytes) {
            truncated = true;
            note_dropped(max_rend.empty() ? rend : std::max(max_rend.back(), rend));
            reads.clear(); max_rend.clear(); tape.clear();
            reads.shrink_to_fit(); max_rend.shrink_to_fit(); tape = ReadTape{};
            approx_bytes = 0;
            return;
        }
        CachedRead cr;
        cr.pos = pos;
        cr.rend = rend;
        cr.mih = mih;
        cr.qlen = qlen;
        cr.n_cigar = static_cast<uint16_t>(n_cigar);
        cr.flag = flag;
        cr.qn_len = static_cast<uint16_t>(qn_len);
        cr.mq = mq;
        cr.has_mi = static_cast<uint8_t>(has_mi);
        cr.mi_strand = mi_strand;
        cr.has_qual = static_cast<uint8_t>(has_qual);
        tape.put(kMaxTileCacheBytes, cr, cigar, seq, qual, qn);
        reads.push_back(cr);
        int64_t mr = max_rend.empty() ? rend : std::max(max_rend.back(), rend);
        max_rend.push_back(mr);
        approx_bytes += add_bytes;
    }

    inline ReadView view(std::size_t i) const noexcept {
        const CachedRead& cr = reads[i];
        ReadView rv;
        tape.view(cr, rv);
        rv.raw_bam = nullptr;
        rv.pos = cr.pos;
        rv.rend = cr.rend;
        rv.mih = cr.mih;
        rv.qlen = cr.qlen;
        rv.n_cigar = cr.n_cigar;
        rv.flag = cr.flag;
        rv.qn_len = cr.qn_len;
        rv.mq = cr.mq;
        rv.has_mi = cr.has_mi;
        rv.mi_strand = cr.mi_strand;
        rv.has_qual = cr.has_qual;
        return rv;
    }
};

inline bool read_view(bam1_t* b, bool check_umi, ReadView& rv) {
    const uint16_t fl = b->core.flag;
    if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) return false;
    bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
    if (check_umi) parse_umi_tag(b, has_mi, mih, mis);
    if (!has_mi && (fl & BAM_FDUP)) return false;
    const int32_t qlen = b->core.l_qseq;
    if (qlen <= 0) return false;
    const uint8_t* qual = bam_get_qual(b);
    const char* qn = bam_get_qname(b);
    rv.cigar = bam_get_cigar(b);
    rv.seq = bam_get_seq(b);
    rv.qual = qual;
    rv.qname = qn;
    rv.raw_bam = b;
    rv.pos = b->core.pos;
    rv.rend = bam_endpos(b);
    rv.mih = mih;
    rv.qlen = qlen;
    rv.n_cigar = b->core.n_cigar;
    rv.flag = fl;
    rv.qn_len = static_cast<uint16_t>(std::min<std::size_t>(std::strlen(qn), 65535u));
    rv.mq = 255;
    rv.has_mi = static_cast<uint8_t>(has_mi);
    rv.mi_strand = mis;
    rv.has_qual = static_cast<uint8_t>(bam_has_qual(qual, qlen));
    return true;
}

inline bool realignable(int length, int mq) noexcept {
    return length >= 25 && mq >= 20;
}

// Reuse reads in their original order across overlapping pileup pages and
// realignment requests. The right breakpoint can be visited out of order:
// retire only reads that end behind the left anchor. A view points into
// owned storage, never into the moving vector.
struct ReadSweep {
    // Pool only storage, never read data, between the paired iterators.
    // A dense interval can overlap much more than its worker's share of
    // reads while other workers need almost none. Borrow in BGZF-sized
    // pages. A miss switches back to streaming; no read is discarded.
    struct Lease {
        std::atomic<std::size_t>* free;
        std::size_t bytes = 0;
        explicit Lease(std::atomic<std::size_t>* pool) : free(pool) {}
        Lease(const Lease&) = delete;
        Lease& operator=(const Lease&) = delete;
        ~Lease() { if (free) free->fetch_add(bytes, std::memory_order_relaxed); }
        bool resize(std::size_t live) {
            if (!free) {
                if (live > kMaxTileCacheBytes) return false;
                bytes = live;
                return true;
            }
            constexpr std::size_t page = BGZF_MAX_BLOCK_SIZE;
            const std::size_t need = ((live + page - 1) / page) * page;
            if (need > bytes) {
                const std::size_t more = need - bytes;
                auto available = free->load(std::memory_order_relaxed);
                do {
                    if (available < more) return false;
                } while (!free->compare_exchange_weak(available, available - more, std::memory_order_relaxed));
            } else if (need < bytes) free->fetch_add(bytes - need, std::memory_order_relaxed);
            bytes = need;
            return true;
        }
    } lease;
    explicit ReadSweep(std::atomic<std::size_t>* pool) : lease(pool) {}

    struct Held {
        std::unique_ptr<uint8_t[]> storage;
        ReadView view;
        std::size_t bytes;
    };
    HtsItrPtr it;
    Bam1Ptr next;
    bool pending = false, eof = false;
    // Retiring reads also returns their slots. A vector would retain
    // each worker's peak capacity after its pages have been returned.
    std::deque<Held> live;
    std::size_t bytes = 0;

    // Pileup pages can overlap on long reads. A page of single-base
    // candidates can also run ahead of the next page of indels.
    int64_t retired = -1;
    void close() {
        it.reset();
        pending = eof = false;
        live.clear();
        bytes = 0;
        lease.resize(0);
    }
    template <bool realignment, typename Fn>
    bool visit(BamSequence& sequence, samFile* file, hts_idx_t* index, int tid, bool umi, bool tumor, int64_t first, int64_t last,
               int64_t lo, int64_t hi, Fn& body) {
        if (first < retired) close();
        if (lo < first || hi > last) {
            close();
            return false;
        }
        retired = first;
        if (!it) {
            it.reset(sam_itr_queryi(index, tid, first, last));
            if (!it) return false;
            eof = false;
        }
        std::erase_if(live, [&](const Held& x) {
            if (x.view.rend > first) return false;
            bytes -= x.bytes;
            return true;
        });
        lease.resize(bytes);
        for (const auto& x : live) {
            if (x.view.pos >= hi) return true;
            if (x.view.rend > lo && !body(x.view)) return true;
        }
        bool keep = true;
        while (!eof) {
            if (!pending) {
                if (!next) next.reset(bam_init1());
                if (!next) throw std::bad_alloc();
                if (safe_sam_itr_next(sequence, file, it, next.get()) < 0) {
                    eof = true;
                    break;
                }
                pending = true;
            }
            if (next->core.pos >= hi) break;
            pending = false;
            Held x{};
            auto& r = x.view;
            if (!read_view(next.get(), umi, r) || r.rend <= first) continue;
            r.mq = r.resolve_mq(tumor);
            if (realignment && !realignable(r.qlen, r.mq)) continue;
            if (r.rend > lo && !body(r)) {
                close();
                return true;
            }
            if (!keep) continue;
            // Raw tags can be much larger than the observation. The view
            // already has the mapping quality and molecule ID from them.
            const std::size_t size = static_cast<std::size_t>(bam_get_aux(next.get()) - next->data);
            x.bytes = sizeof(Held) + size;
            bytes += x.bytes;
            if (bytes > lease.bytes && !lease.resize(bytes)) {
                // Finish this window online. No partial cache can answer a
                // later request, which will start its own indexed iterator.
                live.clear();
                bytes = 0;
                lease.resize(0);
                keep = false;
                continue;
            }
            x.storage.reset(new uint8_t[size]);
            std::memcpy(x.storage.get(), next->data, size);
            bam1_t b = *next;
            b.data = x.storage.get();
            r.raw_bam = nullptr;
            r.qname = bam_get_qname(&b);
            r.cigar = bam_get_cigar(&b);
            r.seq = bam_get_seq(&b);
            r.qual = bam_get_qual(&b);
            live.push_back(std::move(x));
        }
        if (!keep) close();
        return true;
    }
};

// Iterate over all filtered reads overlapping [w_lo, w_hi) in exact BAM coordinate order.
// Callback returns true to continue, false to stop early.
template <typename Fn>
inline void for_each_read_window(
    BamSequence& sequence,
    const ChunkReadCache& cache,
    samFile* sf,
    hts_idx_t* idx,
    int qtid,
    bool check_umi,
    bam1_t* b,
    int64_t w_lo,
    int64_t w_hi,
    Fn&& fn
) {
    if (w_hi <= w_lo) return;
    if (cache.covers(w_lo, w_hi)) {
        const auto& reads = cache.reads;
        if (reads.empty()) return;
        auto it = std::upper_bound(cache.max_rend.begin(), cache.max_rend.end(), w_lo);
        std::size_t i = static_cast<std::size_t>(it - cache.max_rend.begin());
        const std::size_t n = reads.size();
        for (; i < n; ++i) {
            if (reads[i].pos >= w_hi) break;
            if (reads[i].rend <= w_lo) continue;
            if (!fn(cache.view(i))) break;
        }
        return;
    }
    if (!sf || !idx || qtid < 0) return;
    HtsItrPtr it(sam_itr_queryi(idx, qtid, static_cast<hts_pos_t>(w_lo), static_cast<hts_pos_t>(w_hi)));
    while (it && safe_sam_itr_next(sequence, sf, it, b) >= 0) {
        ReadView rv;
        if (!read_view(b, check_umi, rv)) continue;
        if (!fn(rv)) break;
    }
}

// A read can support many nearby breakpoints. Copy its payload at most
// once per source tile. The order of hits in every window, and its byte
// and record accounting before sharing, are unchanged.
struct RealignPool {
    std::vector<CachedRead> reads;
    ReadTape tape;
    std::vector<uint32_t> hits, saved;
    std::map<int64_t, std::pair<std::size_t, std::size_t>> ranges;
    std::size_t charged = 0, max_bytes = kMaxTileCacheBytes;
    bool overflowed = false;

    void clear() noexcept {
        reads.clear(); tape.clear();
        hits.clear(); saved.clear(); ranges.clear();
        charged = 0;
        overflowed = false;
    }

    void snapshot_window(int64_t pos0, const ChunkReadCache& src, int64_t w_lo, int64_t w_hi) {
        if (overflowed || ranges.contains(pos0) || !src.covers(w_lo, w_hi)) return;
        std::array<uint32_t, kMaxRealignBucketReads> selected;
        std::size_t count = 0, bytes = charged;
        auto it = std::upper_bound(src.max_rend.begin(), src.max_rend.end(), w_lo);
        for (size_t i = static_cast<size_t>(it - src.max_rend.begin()); i < src.reads.size(); ++i) {
            const CachedRead& cr = src.reads[i];
            if (cr.pos >= w_hi) break;
            if (cr.rend <= w_lo || !realignable(cr.qlen, cr.mq)) continue;
            if (count == selected.size()) return;
            selected[count++] = static_cast<uint32_t>(i);
            const auto length = static_cast<size_t>(cr.qlen);
            bytes += sizeof(CachedRead) + sizeof(uint32_t) * cr.n_cigar + (length + 1) / 2
                   + (cr.has_qual ? length : 0) + cr.qn_len;
        }
        if (bytes > max_bytes) {
            overflowed = true;
            return;
        }
        charged = bytes;
        const auto beg = hits.size();
        if (count) saved.resize(src.reads.size(), 0);
        for (size_t j = 0; j < count; ++j) {
            const size_t i = selected[j];
            if (!saved[i]) {
                const CachedRead& cr = src.reads[i];
                CachedRead copy = cr;
                const auto record = src.view(i);
                tape.put(max_bytes, copy, record.cigar, record.seq, record.qual, record.qname);
                reads.push_back(copy);
                saved[i] = static_cast<uint32_t>(reads.size());
            }
            hits.push_back(saved[i] - 1);
        }
        ranges.emplace(pos0, std::make_pair(beg, hits.size()));
    }

    inline ReadView view(std::size_t i) const noexcept {
        const CachedRead& cr = reads[hits[i]];
        ReadView rv;
        tape.view(cr, rv);
        rv.raw_bam = nullptr;
        rv.pos = cr.pos;
        rv.rend = cr.rend;
        rv.mih = cr.mih;
        rv.qlen = cr.qlen;
        rv.n_cigar = cr.n_cigar;
        rv.flag = cr.flag;
        rv.qn_len = cr.qn_len;
        rv.mq = cr.mq;
        rv.has_mi = cr.has_mi;
        rv.mi_strand = cr.mi_strand;
        rv.has_qual = cr.has_qual;
        return rv;
    }
};

struct NormIndelKey {
    int64_t pos0 = 0;
    std::string ref;
    std::string alt;
    bool operator<(const NormIndelKey& o) const {
        if (pos0 != o.pos0) return pos0 < o.pos0;
        if (ref != o.ref) return ref < o.ref;
        return alt < o.alt;
    }
    // Bases gained or lost: the length by which the paired engine and this scanner divide the events between them.
    int span() const noexcept { return std::abs(static_cast<int>(ref.size()) - static_cast<int>(alt.size())); }
};

// Fixed-block paged container eliminating std::vector doubling copies, shrink_to_fit reallocations,
// and per-thread glibc arena fragmentation on large candidate streams.
template <typename T, std::size_t kBlockElems>
class PagedVec {
    static_assert((kBlockElems & (kBlockElems - 1)) == 0 && kBlockElems > 0, "kBlockElems must be a power of 2");
    std::vector<std::unique_ptr<T[]>> blocks_;
    std::size_t n_ = 0;
    std::size_t cap0_ = 0;

public:
    PagedVec() = default;
    PagedVec(PagedVec&&) noexcept = default;
    PagedVec& operator=(PagedVec&&) noexcept = default;
    PagedVec(const PagedVec&) = delete;
    PagedVec& operator=(const PagedVec&) = delete;

    inline std::size_t size() const noexcept { return n_; }
    inline bool empty() const noexcept { return n_ == 0; }
    inline std::size_t capacity() const noexcept {
        return blocks_.empty() ? 0 : (cap0_ + (blocks_.size() - 1) * kBlockElems);
    }

    inline void push_back(const T& v) {
        if (n_ == 0) {
            cap0_ = std::min<std::size_t>(4, kBlockElems);
            blocks_.push_back(std::make_unique<T[]>(cap0_));
        } else if (n_ == cap0_ && cap0_ < kBlockElems) {
            const std::size_t nc = std::min<std::size_t>(cap0_ * 8, kBlockElems);
            auto nb = std::make_unique<T[]>(nc);
            std::copy_n(blocks_[0].get(), n_, nb.get());
            blocks_[0] = std::move(nb);
            cap0_ = nc;
        } else if ((n_ & (kBlockElems - 1)) == 0) {
            blocks_.push_back(std::make_unique<T[]>(kBlockElems));
        }
        blocks_.back()[n_ & (kBlockElems - 1)] = v;
        ++n_;
    }

    inline T& operator[](std::size_t i) noexcept {
        return blocks_[i / kBlockElems][i & (kBlockElems - 1)];
    }
    inline const T& operator[](std::size_t i) const noexcept {
        return blocks_[i / kBlockElems][i & (kBlockElems - 1)];
    }

    template <typename Fn>
    inline void for_each(Fn&& fn) const {
        const std::size_t nb = blocks_.size();
        for (std::size_t b = 0; b < nb; ++b) {
            const std::size_t cnt = (b + 1 < nb) ? kBlockElems : (n_ - b * kBlockElems);
            const T* p = blocks_[b].get();
            for (std::size_t i = 0; i < cnt; ++i) fn(p[i]);
        }
    }

    template <typename Fn>
    inline void for_each_mut(Fn&& fn) {
        const std::size_t nb = blocks_.size();
        for (std::size_t b = 0; b < nb; ++b) {
            const std::size_t cnt = (b + 1 < nb) ? kBlockElems : (n_ - b * kBlockElems);
            T* p = blocks_[b].get();
            for (std::size_t i = 0; i < cnt; ++i) fn(p[i]);
        }
    }

    // Iterate every element in order and release each block immediately after scanning it.
    template <typename Fn>
    inline void consume_and_free(Fn&& fn) {
        const std::size_t nb = blocks_.size();
        for (std::size_t b = 0; b < nb; ++b) {
            const std::size_t cnt = (b + 1 < nb) ? kBlockElems : (n_ - b * kBlockElems);
            T* p = blocks_[b].get();
            for (std::size_t i = 0; i < cnt; ++i) fn(p[i]);
            blocks_[b].reset();
        }
        std::vector<std::unique_ptr<T[]>>().swap(blocks_);
        n_ = 0;
        cap0_ = 0;
    }

    inline void clear() noexcept {
        std::vector<std::unique_ptr<T[]>>().swap(blocks_);
        n_ = 0;
        cap0_ = 0;
    }
};

// The fallback for a tile deeper than its read cache may have hundreds
// of adjacent candidates. Keep the read's identities and strand flags
// once, not once per covered base. A column stores increasing read numbers
// and the values that can vary along the read. Decode in the same file
// order as the direct path before sorting/collapsing one locus at a time.
class PileupColumns {
    struct Column {
        std::vector<uint8_t> bytes;
        size_t last = 0, count = 0;
    };
    std::vector<Column> columns;
    PagedVec<RawReadObs, 4096> rows;
    static void put(std::vector<uint8_t>& out, size_t x) {
        while (x >= 128) {
            out.push_back(static_cast<uint8_t>(128 | (x & 127)));
            x >>= 7;
        }
        out.push_back(static_cast<uint8_t>(x));
    }
    static size_t get(const uint8_t*& q) {
        size_t x = 0;
        unsigned shift = 0;
        do {
            x |= static_cast<size_t>(*q & 127) << shift;
            shift += 7;
        } while (*q++ & 128);
        return x;
    }
  public:
    explicit PileupColumns(size_t n) : columns(n) {}
    void add(size_t& read, size_t site, const RawReadObs& obs) {
        if (!read) {
            rows.push_back(obs);
            read = rows.size();
        }
        Column& c = columns[site];
        put(c.bytes, read - c.last);
        put(c.bytes, static_cast<size_t>(obs.allele));
        c.bytes.push_back(obs.bq);
        // bin_end, bin_clip and bin_nm each return one of 0, 1, 2.
        c.bytes.push_back(static_cast<uint8_t>(obs.end_b | (obs.clip_b << 2) | (obs.nm_b << 4) | (obs.no_qual << 6)));
        c.last = read;
        ++c.count;
    }
    std::vector<RawReadObs> take(size_t site) {
        std::vector<RawReadObs> out;
        if (columns.empty()) return out;
        Column& c = columns[site];
        out.reserve(c.count);
        const uint8_t* q = c.bytes.data();
        size_t read = 0;
        for (size_t i = 0; i < c.count; ++i) {
            read += get(q);
            RawReadObs x = rows[read - 1];
            x.allele = static_cast<int32_t>(get(q));
            x.bq = *q++;
            const uint8_t f = *q++;
            x.end_b = f & 3;
            x.clip_b = (f >> 2) & 3;
            x.nm_b = (f >> 4) & 3;
            x.no_qual = f >> 6;
            out.push_back(x);
        }
        c = {};
        return out;
    }
};

// Lossless compact SNV LocusCounts for fused calibration chunks (248 B vs 696 B for CandidateCall).
// Any locus with a count > 65535 or hplen > 255 falls back losslessly to DeferredChunk::deferred_overflow.
struct CompactDeferredSnv {
    static constexpr int kNumU16 = 118;  // Exact number of int32_t count fields in LocusCounts (incl. t_del_span).
    int64_t pos0 = 0;
    uint16_t cnt[kNumU16]{};
    uint8_t ref_idx = 0;
    uint8_t alt_idx = 0;
    uint8_t hplen = 1;
    uint8_t flags = 0;  // bits 0..1: rep_bin (0..3), bit 2: has_normal

    static inline bool pack(int64_t p0, const LocusCounts& c, CompactDeferredSnv& out) noexcept {
        if (c.is_indel || c.hplen < 0 || c.hplen > 255 || c.rep_bin < 0 || c.rep_bin > 3) return false;
        const int32_t vals[kNumU16] = {
            c.k_q[0], c.k_q[1], c.k_q[2], c.n_q[0], c.n_q[1], c.n_q[2],
            c.k_q3_f1r2, c.n_q3_f1r2, c.k_q3_f2r1, c.n_q3_f2r1,
            c.k_q3_f1_g[0], c.k_q3_f1_g[1], c.k_q3_f1_g[2], c.k_q3_f1_g[3], c.k_q3_f1_g[4], c.k_q3_f1_g[5], c.k_q3_f1_g[6], c.k_q3_f1_g[7], c.k_q3_f1_g[8],
            c.n_q3_f1_g[0], c.n_q3_f1_g[1], c.n_q3_f1_g[2], c.n_q3_f1_g[3], c.n_q3_f1_g[4], c.n_q3_f1_g[5], c.n_q3_f1_g[6], c.n_q3_f1_g[7], c.n_q3_f1_g[8],
            c.k_q3_f2_g[0], c.k_q3_f2_g[1], c.k_q3_f2_g[2], c.k_q3_f2_g[3], c.k_q3_f2_g[4], c.k_q3_f2_g[5], c.k_q3_f2_g[6], c.k_q3_f2_g[7], c.k_q3_f2_g[8],
            c.n_q3_f2_g[0], c.n_q3_f2_g[1], c.n_q3_f2_g[2], c.n_q3_f2_g[3], c.n_q3_f2_g[4], c.n_q3_f2_g[5], c.n_q3_f2_g[6], c.n_q3_f2_g[7], c.n_q3_f2_g[8],
            c.t_ss_ref, c.t_ss_alt, c.t_other_alt, c.t_del_span,
            c.t_alt_f1r2, c.t_alt_f2r1, c.t_ref_f1r2, c.t_ref_f2r1,
            c.t_alt_fwd, c.t_alt_rev, c.t_ref_fwd, c.t_ref_rev,
            c.t_alt_fwd_e[0], c.t_alt_fwd_e[1], c.t_alt_fwd_e[2],
            c.t_alt_rev_e[0], c.t_alt_rev_e[1], c.t_alt_rev_e[2],
            c.t_ref_fwd_e[0], c.t_ref_fwd_e[1], c.t_ref_fwd_e[2],
            c.t_ref_rev_e[0], c.t_ref_rev_e[1], c.t_ref_rev_e[2],
            c.n_ref_fwd, c.n_ref_rev,
            c.n_ref_fwd_e[0], c.n_ref_fwd_e[1], c.n_ref_fwd_e[2],
            c.n_ref_rev_e[0], c.n_ref_rev_e[1], c.n_ref_rev_e[2],
            c.n_end_ref[0], c.n_end_ref[1], c.n_end_ref[2],
            c.end_ref[0], c.end_ref[1], c.end_ref[2], c.end_alt[0], c.end_alt[1], c.end_alt[2],
            c.clip_ref[0], c.clip_ref[1], c.clip_ref[2], c.clip_alt[0], c.clip_alt[1], c.clip_alt[2],
            c.bq_ref[0], c.bq_ref[1], c.bq_ref[2], c.bq_alt[0], c.bq_alt[1], c.bq_alt[2],
            c.mq_ref[0], c.mq_ref[1], c.mq_ref[2], c.mq_alt[0], c.mq_alt[1], c.mq_alt[2],
            c.nm_ref[0], c.nm_ref[1], c.nm_ref[2], c.nm_alt[0], c.nm_alt[1], c.nm_alt[2],
            c.t_n_dup, c.t_k_dup, c.t_k_disc, c.t_n_dup_tot,
            c.n_dp, c.n_alt, c.n_nearby_indel
        };
        for (int i = 0; i < kNumU16; ++i) {
            if (vals[i] < 0 || vals[i] > 65535) return false;
            out.cnt[i] = static_cast<uint16_t>(vals[i]);
        }
        out.pos0 = p0;
        out.ref_idx = static_cast<uint8_t>(c.ref_idx);
        out.alt_idx = static_cast<uint8_t>(c.alt_idx);
        out.hplen = static_cast<uint8_t>(c.hplen);
        out.flags = static_cast<uint8_t>((c.rep_bin & 3) | (c.has_normal ? 4 : 0));
        return true;
    }

    inline void unpack(LocusCounts& c) const noexcept {
        c = LocusCounts{};
        c.is_indel = false;
        c.is_del = false;
        c.has_normal = (flags & 4u) != 0u;
        c.ref_idx = static_cast<int>(ref_idx);
        c.alt_idx = static_cast<int>(alt_idx);
        c.hplen = static_cast<int>(hplen);
        c.rep_bin = static_cast<int>(flags & 3u);
        c.indel_len = 1;
        int k = 0;
        for (int i = 0; i < 3; ++i) c.k_q[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.n_q[i] = cnt[k++];
        c.k_q3_f1r2 = cnt[k++]; c.n_q3_f1r2 = cnt[k++]; c.k_q3_f2r1 = cnt[k++]; c.n_q3_f2r1 = cnt[k++];
        for (int i = 0; i < 9; ++i) c.k_q3_f1_g[i] = cnt[k++];
        for (int i = 0; i < 9; ++i) c.n_q3_f1_g[i] = cnt[k++];
        for (int i = 0; i < 9; ++i) c.k_q3_f2_g[i] = cnt[k++];
        for (int i = 0; i < 9; ++i) c.n_q3_f2_g[i] = cnt[k++];
        c.t_ss_ref = cnt[k++]; c.t_ss_alt = cnt[k++]; c.t_other_alt = cnt[k++]; c.t_del_span = cnt[k++];
        c.t_alt_f1r2 = cnt[k++]; c.t_alt_f2r1 = cnt[k++]; c.t_ref_f1r2 = cnt[k++]; c.t_ref_f2r1 = cnt[k++];
        c.t_alt_fwd = cnt[k++]; c.t_alt_rev = cnt[k++]; c.t_ref_fwd = cnt[k++]; c.t_ref_rev = cnt[k++];
        for (int i = 0; i < 3; ++i) c.t_alt_fwd_e[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.t_alt_rev_e[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.t_ref_fwd_e[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.t_ref_rev_e[i] = cnt[k++];
        c.n_ref_fwd = cnt[k++]; c.n_ref_rev = cnt[k++];
        for (int i = 0; i < 3; ++i) c.n_ref_fwd_e[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.n_ref_rev_e[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.n_end_ref[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.end_ref[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.end_alt[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.clip_ref[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.clip_alt[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.bq_ref[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.bq_alt[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.mq_ref[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.mq_alt[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.nm_ref[i] = cnt[k++];
        for (int i = 0; i < 3; ++i) c.nm_alt[i] = cnt[k++];
        c.t_n_dup = cnt[k++]; c.t_k_dup = cnt[k++]; c.t_k_disc = cnt[k++]; c.t_n_dup_tot = cnt[k++];
        c.n_dp = cnt[k++]; c.n_alt = cnt[k++]; c.n_nearby_indel = cnt[k++];
    }
};

struct DeferredChunk {
    PagedVec<CompactDeferredSnv, 1024> deferred_snvs;
    std::vector<CandidateCall> deferred_overflow;
    std::map<std::pair<int64_t, int>, std::vector<RawReadObs>> t_sv_sa;
    std::map<NormIndelKey, LocusCounts> norm_indels;
    RealignPool ra_t_pool;
    RealignPool ra_n_pool;
    int tid = -1;
    int ntid = -1;
    void push_snv(int64_t pos0, const std::string& chrom, int32_t seg_id, const LocusCounts& lc) {
        CompactDeferredSnv cs;
        if (CompactDeferredSnv::pack(pos0, lc, cs)) {
            deferred_snvs.push_back(cs);
            return;
        }
        CandidateCall cc;
        cc.chrom = chrom;
        cc.pos0 = pos0;
        cc.seg_id = seg_id;
        cc.ref = std::string(1, idx_to_base(lc.ref_idx));
        cc.alt = std::string(1, idx_to_base(lc.alt_idx));
        cc.counts = lc;
        deferred_overflow.push_back(std::move(cc));
    }
    void clear() {
        deferred_snvs.clear();
        std::vector<CandidateCall>().swap(deferred_overflow);
        t_sv_sa.clear();
        norm_indels.clear();
        ra_t_pool = RealignPool{};
        ra_n_pool = RealignPool{};
        tid = ntid = -1;
    }
};

struct CalTumorSlot {
    uint16_t cnt[4];
    uint16_t f1[4];
    uint16_t f2[4];
    uint8_t tf1[4];
    uint8_t tf2[4];
    uint16_t ed_tot[3];
    uint16_t ed_err[3];
    uint32_t bq_tot[4];
    uint32_t bq_err[4];
    uint16_t ind_dp;
    uint16_t ins;
    uint16_t del;
    uint16_t ins_long;
    uint16_t del_long;
    int32_t d_f1_bt[3];
    int32_t d_f2_bt[3];
    int32_t d_ed_ref[2];
    int32_t d_q20_int;
    int32_t d_ov_cnt;
    uint16_t fwd_int;
    int32_t d_fwd_int;
};

struct CalNormalSlot {
    uint16_t cnt[4];
    uint16_t int_cnt[4];
    uint16_t ind_dp;
    uint16_t ins;
    uint16_t del;
    int32_t d_ref30_int;
    int32_t d_ref30_end;
    int32_t d_ov_cnt;
};

// Low bytes are usually the whole count. Allocate a high plane on the
// first carry and keep the old 16-bit saturating semantics at every depth.
struct BaseRing {
    std::vector<uint8_t> low, high;
    void reset(size_t slots) {
        low.assign(4 * slots, 0);
        high.clear();
    }
    inline void add(size_t i) {
        if (++low[i]) return;
        if (high.empty()) high.assign(low.size(), 0);
        if (++high[i] == 0) low[i] = high[i] = 255;
    }
    inline uint32_t operator[](size_t i) const {
        return low[i] + (high.empty() ? 0u : static_cast<uint32_t>(high[i]) << 8);
    }
    inline void clear_four(size_t start) {
        std::memset(low.data() + start, 0, 4);
        if (!high.empty()) std::memset(high.data() + start, 0, 4);
    }
    void expand(size_t first, size_t slots) {
        const size_t old = low.size() / 4;
        for (auto* v : {&low, &high}) {
            if (v->empty()) continue;
            std::vector<uint8_t> next(4 * slots);
            size_t pos = first;
            while (pos < first + old) {
                const size_t src = pos & (old - 1), dst = pos & (slots - 1);
                const size_t n = std::min({old - src, slots - dst, first + old - pos});
                std::memcpy(next.data() + dst * 4, v->data() + src * 4, 4 * n);
                pos += n;
            }
            v->swap(next);
        }
    }
};

// The only observable indel values here are zero through four, the clip
// tests need zero, one and at least two, and membership needs one bit.
struct PositionMarks {
    uint16_t indel : 3, deletion : 3, candidate : 1;
    uint16_t t_left : 2, t_right : 2, n_left : 2, n_right : 2;
};

struct ThreadScratch {
    void release_calibration() {
        std::vector<CalTumorSlot>().swap(cal_t_ring);
        std::vector<CalNormalSlot>().swap(cal_n_ring);
        std::vector<uint32_t>().swap(cal_t_packed);
        std::vector<uint8_t>().swap(rb1);
        std::vector<uint8_t>().swap(rb4);
        std::vector<uint8_t>().swap(hp_bin);
        std::vector<uint8_t>().swap(seed_bin);
    }
    std::string ref;
    std::vector<int8_t> ref_idx;
    std::vector<uint8_t> ref_p0, ref_p1;
    std::vector<uint8_t> rb1, rb4, hp_bin, seed_bin;
    // L2-resident calibration ring buffers (32768 slots = ~2.6 MB tumor, ~1.0 MB normal; dynamically grown only if read > 32 kb)
    std::vector<CalTumorSlot> cal_t_ring;
    std::vector<CalNormalSlot> cal_n_ring;
    std::vector<uint32_t> cal_t_packed;
    std::vector<uint16_t> feat_ev_buf;
    // Chunk-wide compact indel/clip/germline arrays (~7 MB)
    // Only positivity, the two-observation clip test, and the
    // four-observation tumor indel test consume these counters.
    std::vector<PositionMarks> event;
    std::vector<uint16_t> p_n_indel;
    std::vector<uint8_t> is_germ_alt;
    // L2-resident Pass-1 tiled ring arrays
    BaseRing r_t_cnt, r_t_clean;
    std::vector<uint8_t> r_t_hq_alt;
    std::vector<int32_t> r_t_dref_hi;
    BaseRing r_n_cnt, r_n_clean;
    std::vector<int32_t> r_n_dref_hi;
    std::vector<int32_t> snv_id, ind_id;
    ChunkReadCache t_win, n_win;
    RealignPool ra_t_pool, ra_n_pool;
    // Reusable micro-realignment buffers
    RealignScratch rsc;
    std::vector<uint64_t> seen_mol;
    std::vector<uint8_t> rseq, rqual, rh, ah;
    std::string cseq_buf;
};

// A BAM index cell can cover many disjoint targets. Walk its records once,
// lazily, retaining their original order and complete bytes for overlapping
// queries. With one cursor per worker and file, neither a second library nor
// a second worker can advance this iterator. Use htslib's own iterator for
// larger ranges and for CRAM. A full cache discards nothing: finish the
// current query directly, then start a new iterator at the next query.
class BamWindow {
    struct Row {
        bam1_t record;
        std::size_t offset;
        hts_pos_t end, high;
    };
    std::vector<Row> rows;
    std::vector<uint8_t> bytes;
    HtsItrPtr window;
    int contig = -1;
    hts_pos_t start = 0, limit = 0, from = 0, to = 0;
    std::size_t pos = 0;
    bool full = false, done = false;
    int64_t offset = -1;
  public:
    void query(samFile* file, hts_idx_t* index, int tid, hts_pos_t lo, hts_pos_t hi) {
        if (hi - lo > kTileBp || hts_get_format(file)->format != bam) {
            window.reset();
            return;
        }
        if (!window || tid != contig || lo < start || hi > limit || full) {
            contig = tid;
            start = lo;
            limit = std::max(hi, lo + (1 << 14));  // at least requested [lo, hi) and one BAI linear-index cell
            window.reset(sam_itr_queryi(index, tid, start, limit));
            rows.clear(); bytes.clear();
            done = full = false;
            offset = -1;
        }
        from = lo; to = hi;
        pos = static_cast<std::size_t>(std::upper_bound(rows.begin(), rows.end(), lo,
            [](hts_pos_t p, const Row& r) { return p < r.high; }) - rows.begin());
    }
    BamSequence sequence;
    int next(samFile* file, HtsItrPtr& original, bam1_t* b) {
        if (!window) return safe_sam_itr_next(sequence, file, original, b);
        while (pos < rows.size()) {
            const Row& r = rows[pos];
            if (r.record.core.pos >= to) return -1;
            ++pos;
            if (r.end <= from) continue;
            bam1_t copy = r.record;
            copy.data = bytes.data() + r.offset;
            if (!bam_copy1(b, &copy)) throw std::bad_alloc();
            return 0;
        }
        if (done) return -1;
        // A realignment outside the tile can have used the same file.
        BGZF* stream = file->fp.bgzf;
        if (offset >= 0 && bgzf_tell(stream) != offset && bgzf_seek(stream, offset, SEEK_SET) < 0)
            throw std::runtime_error("Cannot resume BAM iterator");
        for (;;) {
            const int rc = safe_sam_itr_next(sequence, file, window, b);
            offset = bgzf_tell(stream);
            if (rc < 0) { done = true; return rc; }
            const hts_pos_t end = bam_endpos(b);
            if (!full && bytes.size() + static_cast<std::size_t>(b->l_data) + (rows.size() + 1) * sizeof(Row) <= kMaxTileCacheBytes / 4) {
                const hts_pos_t high = rows.empty() ? end : std::max(end, rows.back().high);
                rows.push_back({*b, bytes.size(), end, high});
                rows.back().record.data = nullptr;
                bytes.insert(bytes.end(), b->data, b->data + b->l_data);
                pos = rows.size();
            } else {
                full = true;
            }
            if (b->core.pos >= to) return -1;
            if (end > from) return rc;
        }
    }
};

// A BAM coordinate index is read-only after loading. The iterator, header,
// decompression state and records still belong to the querying worker.
// A CRAM index is tied to the htslib handle, so it cannot be shared.
struct ScanIndices {
    struct Index {
        std::once_flag once;
        std::shared_ptr<hts_idx_t> saved;

        std::shared_ptr<hts_idx_t> open(samFile* f, const std::string& path) {
            auto load = [&] {
                return std::shared_ptr<hts_idx_t>(sam_index_load(f, path.c_str()), HtsIdxCloser{});
            };
            if (hts_get_format(f)->format != bam) return load();
            std::call_once(once, [&] { saved = load(); });
            return saved;
        }
    } tumor, normal;
};

struct ThreadHandles {
    std::atomic<std::size_t>* realign_capacity = nullptr;
    BamWindow t_stream, n_stream;
    SamFilePtr tf;
    SamHdrPtr th;
    std::shared_ptr<hts_idx_t> ti;
    SamFilePtr nf;
    SamHdrPtr nh;
    std::shared_ptr<hts_idx_t> ni;
    FaiPtr fai;
    Bam1Ptr b;
    Bam1Ptr b2;
    ThreadScratch sc;
    BamSequence& sequence(const samFile* file) {
        return file == tf.get() ? t_stream.sequence : n_stream.sequence;
    }
    bool score_snvs = true;  // false: single-base variants are called elsewhere

    void open(const std::string& tbam, const std::string& nbam, const std::string& ref, ScanIndices& indices) {
        tf.reset(sam_open(tbam.c_str(), "r"));
        if (!tf) throw std::runtime_error("Cannot open tumor BAM in worker");
        // Adjacent targets share compressed BAM index blocks. Keep a bounded
        // number of these blocks in each worker instead of inflating them for
        // every target. Cache misses still take the same htslib iterator.
        constexpr int cache_bytes = 32 * 65536;
        if (hts_get_format(tf.get())->format == bam) hts_set_cache_size(tf.get(), cache_bytes);
        attach_cram_reference(tf.get(), ref);
        th.reset(sam_hdr_read(tf.get()));
        ti = indices.tumor.open(tf.get(), tbam);
        if (!th || !ti) throw std::runtime_error("Cannot load tumor BAM index in worker");
        if (!nbam.empty()) {
            nf.reset(sam_open(nbam.c_str(), "r"));
            if (!nf) throw std::runtime_error("Cannot open normal BAM in worker");
            if (hts_get_format(nf.get())->format == bam) hts_set_cache_size(nf.get(), cache_bytes);
            attach_cram_reference(nf.get(), ref);
            nh.reset(sam_hdr_read(nf.get()));
            ni = indices.normal.open(nf.get(), nbam);
            if (!nh || !ni) throw std::runtime_error("Cannot open normal BAM in worker");
        }
        fai.reset(fai_load_format(ref.c_str(), FAI_FASTA));
        if (!fai) throw std::runtime_error("Cannot open FASTA in worker");
        t_stream.sequence = BamSequence(th.get(), fai.get());
        n_stream.sequence = BamSequence(nh.get(), fai.get());
        b.reset(bam_init1());
        b2.reset(bam_init1());
    }
};

// Streaming single-pass calibration accumulator shared by calibrate_chunk and fused process_chunk.
struct ChunkCalState {
    ThreadScratch* sc = nullptr;
    CalStats* st = nullptr;
    int64_t start0 = 0, end0 = 0, L = 0;
    int64_t rs0 = 0, rs_end = 0, ref_off0 = 0;
    int64_t cal_rs0 = 0, cal_rs_end = 0;
    const int8_t* ref_idx_p = nullptr;
    const uint8_t* ref_p0 = nullptr;
    const uint8_t* ref_p1 = nullptr;
    const uint8_t* rb1_p = nullptr;
    const uint8_t* rb4_p = nullptr;

    static constexpr std::size_t kInitRing = 16384; // Power-of-two initial L2-resident ring span (grows dynamically for long reads).
    std::size_t t_rsz = 0, t_rmask = 0;
    int64_t t_flush = 0;
    int32_t cur_f1_bt[3] = {0, 0, 0};
    int32_t cur_f2_bt[3] = {0, 0, 0};
    int32_t cur_ed_ref[2] = {0, 0};
    int32_t cur_q20_int = 0;
    int32_t cur_ov_cnt = 0;
    int32_t cur_fwd_int = 0;

    std::size_t n_rsz = 0, n_rmask = 0;
    int64_t n_flush = 0;
    int32_t cur_n_ref = 0, cur_n_end = 0, cur_n_ov = 0;
    bool n_init = false;
    int64_t dup_last_pos[2] = {-1, -1};
    std::vector<uint64_t> dup_pos_keys[2];
    std::unordered_set<uint64_t> dup_open_twins[2]; // QNAMEs of same-strand pos == mpos templates awaiting their second mate.
    inline void observe_dup_diag(int side, const bam1_t* b, bool has_mi) {
        if (has_mi) return;
        const uint16_t fl = b->core.flag;
        if (fl & BAM_FDUP) {
            if (side == 0) st->n_t_fdup += 1; else st->n_n_fdup += 1;
            return;
        }
        if ((fl & (BAM_FPAIRED | BAM_FPROPER_PAIR)) != (BAM_FPAIRED | BAM_FPROPER_PAIR)) return;
        // Count each template once from its leftmost mate, never by READ1/READ2. At pos == mpos the forward mate counts;
        // same-strand mates are interchangeable there (isize can be 0 on both): the first record counts, its QNAME drops the second.
        const bool rev = (fl & BAM_FREVERSE) != 0, mrev = (fl & BAM_FMREVERSE) != 0;
        const int64_t to_mate = (b->core.tid == b->core.mtid) ? (b->core.mpos - b->core.pos) : (b->core.mtid - b->core.tid);
        const bool twin = (to_mate == 0 && rev == mrev);
        if (to_mate < 0 || (to_mate == 0 && rev && !mrev)) return;
        if (twin) {
            const char* qn = bam_get_qname(b);
            const Hash128 qh = hash_bytes_128(qn, fast_qname_len(b, qn));
            if (!dup_open_twins[side].insert(qh.h1 ^ qh.h2).second) { dup_open_twins[side].erase(qh.h1 ^ qh.h2); return; }
        }
        if (side == 0) st->n_t_r1_prop += 1; else st->n_n_r1_prop += 1;
        const int64_t pos = b->core.pos;
        if (pos != dup_last_pos[side]) { dup_last_pos[side] = pos; dup_pos_keys[side].clear(); }
        if (dup_pos_keys[side].size() >= 128u) {
            if (side == 0) st->n_t_r1_dup_est += 1; else st->n_n_r1_dup_est += 1;
            return;
        }
        // F1R2 and F2R1 fragments now meet at the same pos, so the key keeps them apart (twins hold one of each).
        const uint32_t isz = static_cast<uint32_t>(twin ? std::abs(b->core.isize) : b->core.isize);
        const uint64_t key = (static_cast<uint64_t>(static_cast<uint32_t>(b->core.mpos)) << 32)
                           | ((isz << 3) | (uint32_t{rev} << 2) | (uint32_t{mrev} << 1) | uint32_t{!twin && is_f1r2_read(fl)});
        for (uint64_t k : dup_pos_keys[side]) {
            if (k == key) {
                if (side == 0) st->n_t_r1_dup_est += 1; else st->n_n_r1_dup_est += 1;
                return;
            }
        }
        dup_pos_keys[side].push_back(key);
    }
    bool collect_t_rtbb = false;

    std::vector<std::pair<uint64_t, uint8_t>> mi_sample;
    std::map<int64_t, std::vector<RawReadObs>> dup_probes;
    uint32_t dup_probes_seen = 0;
    int64_t t_mm_max_span = 0;
    std::unordered_set<uint64_t> t_ov_mm;

    void flush_dup_probes_before(int64_t limit_g) {
        if (dup_probes.empty()) return;
        CalStats& s_out = *st;
        LocusCollapsed lc;
        auto it = dup_probes.begin();
        while (it != dup_probes.end() && it->first < limit_g) {
            const int rb = static_cast<int>(ref_idx_p[it->first - rs0]);
            if (rb >= 0) {
                collapse_observations(it->second, 4, lc);
                if (lc.n_dup_tot > 0) {
                    s_out.dup_site_pairs += static_cast<uint64_t>(lc.n_dup_tot);
                    s_out.dup_site_disc += static_cast<uint64_t>(lc.disc_alleles.size() / 2);
                    int d_alt[4] = {0, 0, 0, 0};
                    for (const auto& o : lc.obs) {
                        if (o.is_duplex && o.allele != rb && o.allele >= 0 && o.allele < 4) d_alt[o.allele]++;
                    }
                    for (int a = 0; a < 4; ++a) if (a != rb && d_alt[a] == 1) s_out.dup_site_alt_bg += 1;
                }
            }
            it = dup_probes.erase(it);
        }
    }

    static inline uint32_t sat16(uint32_t v) noexcept { return (v < 65535u) ? v : 65535u; }

    static inline const std::array<uint8_t, 1001>& rtbb_snv_lut() noexcept {
        static const auto t = []() {
            std::array<uint8_t, 1001> out{};
            const double log8 = std::log(8.0), log25 = std::log(25.0), log_span = std::log(1000.0) - log25;
            for (int d = 8; d < 25; ++d) {
                out[static_cast<std::size_t>(d)] = static_cast<uint8_t>(
                    std::clamp(static_cast<int>(((std::log(static_cast<double>(d)) - log8) / (log25 - log8)) * 6), 0, 5));
            }
            for (int d = 25; d <= 1000; ++d) {
                out[static_cast<std::size_t>(d)] = static_cast<uint8_t>(
                    6 + std::clamp(static_cast<int>(((std::log(static_cast<double>(d)) - log25) / log_span) * CalStats::kRtbbBins),
                                   0, CalStats::kRtbbBins - 1));
            }
            return out;
        }();
        return t;
    }

    static inline const std::array<uint8_t, 1001>& rtbb_ind_lut() noexcept {
        static const auto t = []() {
            std::array<uint8_t, 1001> out{};
            const double log15 = std::log(15.0), log_span_ind = std::log(1000.0) - log15;
            for (int d = 15; d <= 1000; ++d) {
                out[static_cast<std::size_t>(d)] = static_cast<uint8_t>(
                    std::clamp(static_cast<int>(((std::log(static_cast<double>(d)) - log15) / log_span_ind) * CalStats::kRtbbBins),
                               0, CalStats::kRtbbBins - 1));
            }
            return out;
        }();
        return t;
    }

    void init(ThreadScratch& sc_, CalStats& st_, int64_t s0, int64_t e0, int64_t rs0_, bool init_normal, bool collect_t_rtbb_ = false) {
        sc = &sc_;
        st = &st_;
        start0 = s0; end0 = e0; L = e0 - s0;
        rs0 = rs0_;
        rs_end = rs0 + static_cast<int64_t>(sc->ref.size());
        ref_off0 = start0 - rs0;
        cal_rs0 = std::max<int64_t>(0, start0 - 256);
        cal_rs_end = std::min(rs_end, end0 + 256);
        ref_idx_p = sc->ref_idx.data();
        ref_p0 = sc->ref_p0.data();
        ref_p1 = sc->ref_p1.data();
        compute_repeat_bins_linear(sc->ref, ref_idx_p, ref_off0, L, sc->rb1, sc->rb4, sc->hp_bin, sc->seed_bin);
        rb1_p = sc->rb1.data();
        rb4_p = sc->rb4.data();
        t_rsz = kInitRing; t_rmask = t_rsz - 1;
        sc->cal_t_ring.assign(t_rsz, CalTumorSlot{});
        t_flush = 0;
        cur_f1_bt[0] = cur_f1_bt[1] = cur_f1_bt[2] = 0;
        cur_f2_bt[0] = cur_f2_bt[1] = cur_f2_bt[2] = 0;
        cur_ed_ref[0] = cur_ed_ref[1] = 0;
        cur_q20_int = 0; cur_ov_cnt = 0; cur_fwd_int = 0;
        dup_probes_seen = 0;
        dup_last_pos[0] = dup_last_pos[1] = -1;
        dup_pos_keys[0].clear(); dup_pos_keys[1].clear();
        dup_open_twins[0].clear(); dup_open_twins[1].clear();
        t_mm_max_span = 0;
        t_ov_mm.clear();
        n_init = init_normal;
        collect_t_rtbb = collect_t_rtbb_;
        if (init_normal) {
            n_rsz = kInitRing; n_rmask = n_rsz - 1;
            sc->cal_n_ring.assign(n_rsz, CalNormalSlot{});
            sc->cal_t_packed.assign(static_cast<std::size_t>(L), 0u);
            n_flush = 0;
            cur_n_ref = cur_n_end = cur_n_ov = 0;
        }
    }

    void grow_t_ring(int64_t need_off) {
        if (need_off < t_flush + static_cast<int64_t>(t_rsz) - 2) return;
        std::size_t nsz = t_rsz;
        while (static_cast<int64_t>(nsz) <= need_off - t_flush + 2) nsz <<= 1;
        std::vector<CalTumorSlot> nr(nsz, CalTumorSlot{});
        const std::size_t nmask = nsz - 1;
        for (int64_t off = t_flush; off < t_flush + static_cast<int64_t>(t_rsz); ++off) {
            nr[static_cast<std::size_t>(off) & nmask] = sc->cal_t_ring[static_cast<std::size_t>(off) & t_rmask];
        }
        sc->cal_t_ring.swap(nr);
        t_rsz = nsz; t_rmask = nmask;
    }

    void flush_t_to(int64_t target) {
        if (target > L) target = L;
        CalTumorSlot* __restrict__ ring = sc->cal_t_ring.data();
        CalStats& s_out = *st;
        for (; t_flush < target; ++t_flush) {
            CalTumorSlot& s = ring[static_cast<std::size_t>(t_flush) & t_rmask];
            cur_f1_bt[0] += s.d_f1_bt[0]; cur_f1_bt[1] += s.d_f1_bt[1]; cur_f1_bt[2] += s.d_f1_bt[2];
            cur_f2_bt[0] += s.d_f2_bt[0]; cur_f2_bt[1] += s.d_f2_bt[1]; cur_f2_bt[2] += s.d_f2_bt[2];
            cur_ed_ref[0] += s.d_ed_ref[0]; cur_ed_ref[1] += s.d_ed_ref[1];
            cur_q20_int += s.d_q20_int;
            cur_ov_cnt += s.d_ov_cnt;
            cur_fwd_int += s.d_fwd_int;
            const int rb = static_cast<int>(ref_idx_p[ref_off0 + t_flush]);
            if (rb >= 0) {
                const uint32_t af1 = static_cast<uint32_t>(cur_f1_bt[0] + cur_f1_bt[1] + cur_f1_bt[2]);
                const uint32_t af2 = static_cast<uint32_t>(cur_f2_bt[0] + cur_f2_bt[1] + cur_f2_bt[2]);
                const uint32_t aall = af1 + af2;
                const uint32_t aed0 = static_cast<uint32_t>(cur_ed_ref[0]);
                const uint32_t aed1 = static_cast<uint32_t>(cur_ed_ref[1]);
                const uint32_t aq20 = static_cast<uint32_t>(cur_q20_int);
                const uint32_t aov = static_cast<uint32_t>(cur_ov_cnt);
                const uint32_t tc = static_cast<uint32_t>(s.cnt[0]) + s.cnt[1] + s.cnt[2] + s.cnt[3] - s.cnt[rb] + sat16(s.cnt[rb] + aall + aed0 + aed1 + aq20 + aov);
                if (tc >= 5u) s_out.t_call_sites += 1;
                const uint32_t r1 = sat16(s.f1[rb] + af1);
                const uint32_t r2 = sat16(s.f2[rb] + af2);
                const uint32_t alt_tot = (static_cast<uint32_t>(s.f1[0]) + s.f1[1] + s.f1[2] + s.f1[3] - s.f1[rb])
                                       + (static_cast<uint32_t>(s.f2[0]) + s.f2[1] + s.f2[2] + s.f2[3] - s.f2[rb]);
                const uint32_t dp = r1 + r2 + alt_tot;
                if (n_init && rb1_p[static_cast<std::size_t>(t_flush)] == 0u) {
                    uint32_t t_alt_d = 0;
                    for (int a = 0; a < 4; ++a) if (a != rb) t_alt_d += static_cast<uint32_t>(s.tf1[a]) + static_cast<uint32_t>(s.tf2[a]);
                    const uint32_t t_ref_all = sat16(s.ed_tot[0] + aed0) + sat16(s.ed_tot[1] + aed1) + sat16(s.ed_tot[2] + aall)
                                             - std::min<uint32_t>(sat16(s.ed_tot[0] + aed0) + sat16(s.ed_tot[1] + aed1) + sat16(s.ed_tot[2] + aall),
                                                                  static_cast<uint32_t>(s.ed_err[0]) + s.ed_err[1] + s.ed_err[2]);
                    const uint32_t tidp = t_ref_all + t_alt_d;
                    if (tidp >= 25u && tidp <= 1000u) {
                        uint32_t pk = tidp;
                        int sh = 10;
                        for (int a = 0; a < 4; ++a) {
                            if (a == rb) continue;
                            const uint32_t k1 = static_cast<uint32_t>(s.tf1[a]);
                            const uint32_t k2 = static_cast<uint32_t>(s.tf2[a]);
                            const uint32_t ka = std::min<uint32_t>(6u, k1 + k2);
                            const uint32_t is_mix = (ka >= 2u && k1 > 0u && k2 > 0u) ? 1u : 0u;
                            pk |= ((ka | (is_mix << 3)) << sh);
                            sh += 4;
                        }
                        sc->cal_t_packed[static_cast<std::size_t>(t_flush)] = pk;
                    }
                }
                if (collect_t_rtbb) {
                    const std::size_t u = static_cast<std::size_t>(t_flush);
                    if (dp >= 8u && dp <= 1000u) {
                        const int rbin_cached = static_cast<int>(rb1_p[u]);
                        const int bi = static_cast<int>(rtbb_snv_lut()[dp]);
                        if (rbin_cached == 0) {
                            s_out.n_rtbb_dpsum[bi] += dp;
                            s_out.n_rtbb_sites[bi] += 1;
                            for (int a = 0; a < 4; ++a) {
                                if (a == rb) continue;
                                const uint32_t ka = static_cast<uint32_t>(s.f1[a]) + static_cast<uint32_t>(s.f2[a]);
                                if (ka < static_cast<uint32_t>(CalStats::kRtbbIndK)) s_out.t_rtbb_snv_hist[bi][ka] += 1;
                            }
                        } else {
                            if (bi >= 6) {
                                const int ridx = rbin_cached - 1, rbi = bi - 6;
                                s_out.n_rtbb_rsnv_dpsum[ridx][rbi] += dp;
                                s_out.n_rtbb_rsnv_sites[ridx][rbi] += 1;
                                for (int a = 0; a < 4; ++a) {
                                    if (a == rb) continue;
                                    const uint32_t ka = static_cast<uint32_t>(s.f1[a]) + static_cast<uint32_t>(s.f2[a]);
                                    if (ka < static_cast<uint32_t>(CalStats::kRtbbIndK)) s_out.t_rtbb_rsnv_hist[ridx][rbi][ka] += 1;
                                }
                            }
                        }
                    }
                }
                {
                    const uint32_t idp_t_all = sat16(s.ind_dp + aall + aed0 + aed1 + aq20);
                    if (idp_t_all >= 15u && idp_t_all <= 1000u) {
                        const int rbin_i = static_cast<int>(rb4_p[static_cast<std::size_t>(t_flush)]);
                        const int bi_i = static_cast<int>(rtbb_ind_lut()[idp_t_all]);
                        const uint32_t tins = static_cast<uint32_t>(s.ins) + static_cast<uint32_t>(s.ins_long);
                        const uint32_t tdel = static_cast<uint32_t>(s.del) + static_cast<uint32_t>(s.del_long);
                        if (collect_t_rtbb) {
                            s_out.n_rtbb_ind_dpsum[rbin_i][bi_i] += idp_t_all;
                            s_out.n_rtbb_ind_sites[rbin_i][bi_i] += 1;
                            if (tins < static_cast<uint32_t>(CalStats::kRtbbIndK)) s_out.n_rtbb_ins_hist[rbin_i][bi_i][tins] += 1;
                            if (tdel < static_cast<uint32_t>(CalStats::kRtbbIndK)) s_out.n_rtbb_del_hist[rbin_i][bi_i][tdel] += 1;
                        }
                    }
                }
                if (dp >= 10u && alt_tot * 20u < dp * 3u) {
                    const int rbin = static_cast<int>(rb1_p[static_cast<std::size_t>(t_flush)]);
                    s_out.rep_snv_tot[rbin] += dp;
                    s_out.rep_snv_err[rbin] += alt_tot;
                    if (rbin == 0) {
                        s_out.ref_f1r2[rb] += r1;
                        s_out.ref_f2r1[rb] += r2;
                        for (int a = 0; a < 4; ++a) {
                            if (a == rb) continue;
                            const int si = sub_idx(rb, a);
                            s_out.err_f1r2[si] += s.f1[a];
                            s_out.err_f2r1[si] += s.f2[a];
                        }
                        const uint32_t e0 = sat16(s.ed_tot[0] + aed0);
                        const uint32_t e1 = sat16(s.ed_tot[1] + aed1);
                        const uint32_t e2 = sat16(s.ed_tot[2] + aall);
                        s_out.ed_tot[0] += e0;
                        s_out.ed_tot[1] += e1;
                        s_out.ed_tot[2] += e2;
                        const uint32_t ref_int_tot = r1 + r2;
                        if (ref_int_tot >= 10u) {
                            const uint32_t ref_int_fwd = std::min(ref_int_tot, sat16(s.fwd_int + static_cast<uint32_t>(cur_fwd_int)));
                            s_out.str_m_sites += 1;
                            s_out.str_sum_n += ref_int_tot;
                            s_out.str_sum_f += ref_int_fwd;
                            s_out.str_sum_f2_n += (static_cast<double>(ref_int_fwd) * static_cast<double>(ref_int_fwd)) / static_cast<double>(ref_int_tot);
                        }
                        const uint32_t en = e0 + e1 + e2;
                        if (en >= 10u) {
                            s_out.end_m_sites += 1;
                            s_out.end_sum_n += en;
                            const uint32_t ec[3] = {e0, e1, e2};
                            const double den = static_cast<double>(en);
                            for (int b = 0; b < 3; ++b) {
                                s_out.end_sum_c[b] += ec[b];
                                s_out.end_sum_c2_n[b] += (static_cast<double>(ec[b]) * static_cast<double>(ec[b])) / den;
                            }
                        }
                        s_out.ed_err[0] += s.ed_err[0];
                        s_out.ed_err[1] += s.ed_err[1];
                        s_out.ed_err[2] += s.ed_err[2];
                        s_out.bq_tot[0] += static_cast<uint64_t>(s.bq_tot[0]) + aq20;
                        s_out.bq_tot[1] += static_cast<uint64_t>(s.bq_tot[1]) + static_cast<uint64_t>(cur_f1_bt[0] + cur_f2_bt[0]);
                        s_out.bq_tot[2] += static_cast<uint64_t>(s.bq_tot[2]) + static_cast<uint64_t>(cur_f1_bt[1] + cur_f2_bt[1]);
                        s_out.bq_tot[3] += static_cast<uint64_t>(s.bq_tot[3]) + static_cast<uint64_t>(cur_f1_bt[2] + cur_f2_bt[2]);
                        s_out.bq_err[0] += s.bq_err[0];
                        s_out.bq_err[1] += s.bq_err[1];
                        s_out.bq_err[2] += s.bq_err[2];
                        s_out.bq_err[3] += s.bq_err[3];
                    }
                    const uint32_t idp_t = sat16(s.ind_dp + aall + aed0 + aed1 + aq20);
                    const uint32_t ti_tot = static_cast<uint32_t>(s.ins) + static_cast<uint32_t>(s.ins_long);
                    const uint32_t td_tot = static_cast<uint32_t>(s.del) + static_cast<uint32_t>(s.del_long);
                    if (idp_t >= 10u && ti_tot * 5u < idp_t && td_tot * 5u < idp_t) {
                        const int rbin_i = static_cast<int>(rb4_p[static_cast<std::size_t>(t_flush)]);
                        s_out.hp_tot[rbin_i] += idp_t;
                        s_out.hp_ins[rbin_i] += s.ins;
                        s_out.hp_del[rbin_i] += s.del;
                        s_out.hp_ins_long[rbin_i] += s.ins_long;
                        s_out.hp_del_long[rbin_i] += s.del_long;
                    }
                }
            }
            s = CalTumorSlot{};
        }
        if (!dup_probes.empty()) flush_dup_probes_before(start0 + target);
    }

    void add_tumor_read(const bam1_t* b, bool has_mi, const Hash128& mih, uint8_t mis, int mq) {
        const int64_t rstart = b->core.pos;
        if (rstart >= end0) return;
        CalStats& s_out = *st;
        s_out.n_reads += 1;
        if (has_mi) {
            s_out.n_reads_mi += 1;
            if (mi_sample.size() < 200000) mi_sample.emplace_back(mih.h1 ^ mih.h2, mis);
        }
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) return;
        const uint8_t* __restrict__ seq = bam_get_seq(b);
        const uint8_t* __restrict__ qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        s_out.n_reads_seq += 1;
        if (!has_qual) s_out.n_reads_no_qual += 1;
        const uint16_t fl = b->core.flag;
        const uint32_t* __restrict__ cigar = bam_get_cigar(b);
        const uint32_t nc = b->core.n_cigar;
        const bool f1r2 = is_f1r2_read(fl);
        const bool is_rev = (fl & BAM_FREVERSE) != 0;
        if ((fl & BAM_FPROPER_PAIR) && mq >= 20 && b->core.mtid == b->core.tid && b->core.isize > 0
            && b->core.isize < CalStats::kIsizeBins * CalStats::kIsizeBinWidth
            && rstart >= start0 && rstart < end0) {
            ++s_out.t_isize_hist[static_cast<std::size_t>(b->core.isize / CalStats::kIsizeBinWidth)];
        }
        int64_t sc_left = -1, sc_right = -1, rtmp = rstart;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CSOFT_CLIP) { if (ci == 0) sc_left = rstart; else sc_right = rtmp; }
            else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CDEL || op == BAM_CREF_SKIP) rtmp += ln;
        }
        const int64_t off_s = rstart - start0;
        if (off_s - t_flush >= 1024) flush_t_to(off_s);
        const int64_t off_e = std::min(L, rtmp - start0);
        if (off_e >= t_flush + static_cast<int64_t>(t_rsz) - 2) {
            if (off_s > t_flush) flush_t_to(off_s);
            grow_t_ring(off_e);
        }
        Hash128 qh{};
        uint64_t qh64 = 0;
        bool has_qh64 = false;
        const bool is_pp_same = ((fl & BAM_FPROPER_PAIR) != 0) && (b->core.mtid == b->core.tid);
        if (has_mi) {
            const char* qn = bam_get_qname(b);
            qh = hash_bytes_128(qn, fast_qname_len(b, qn));
            qh64 = qh.h1 ^ qh.h2;
            has_qh64 = true;
        }
        int64_t ov_s = -1, ov_e = -1;
        if ((fl & BAM_FREAD2) && (fl & BAM_FPROPER_PAIR) && b->core.mtid == b->core.tid) { ov_s = b->core.mpos; ov_e = ov_s + qlen; }
        const bool has_ov = (ov_s >= 0 && rtmp > ov_s && rstart < ov_e);
        const bool has_sc = (sc_left >= 0 || sc_right >= 0);
        const uint8_t base_mask = static_cast<uint8_t>((f1r2 ? 1u : 0u) | (mq < 15 ? 8u : 0u));
        const bool mq1 = (mq >= 1), mq20 = (mq >= 20), mq30_fast = has_qual && (mq >= 30) && !has_mi;
        const int max_bt_idx = (mq < 35) ? 0 : ((mq < 40) ? 1 : 2);
        uint16_t ev_stack[512];
        uint16_t* ev_ptr = ev_stack;
        if (qlen > 512) { sc->feat_ev_buf.resize(static_cast<std::size_t>(qlen)); ev_ptr = sc->feat_ev_buf.data(); }
        int n_ev = 0, nm_tot = 0;
        uint64_t fast_bases = 0, fast_ov_bases = 0, fast_cov_only = 0;
        CalTumorSlot* __restrict__ ring = sc->cal_t_ring.data();
        const int32_t qm1 = qlen - 1;
        auto do_scalar = [&](int64_t g, int32_t qidx) {
            const int64_t off = g - start0;
            const int rb = static_cast<int>(ref_idx_p[ref_off0 + off]);
            const int qb = seq4_to_idx(bam_seqi(seq, qidx));
            if (qb < 0 || rb < 0) return;
            const bool is_mm = (rb != qb);
            if (is_mm) ++nm_tot;
            const int bq = has_qual ? ((qual[qidx] == 0xff) ? 0 : static_cast<int>(qual[qidx])) : 0;
            CalTumorSlot& s = ring[static_cast<std::size_t>(off) & t_rmask];
            if (s.cnt[qb] < 65535) ++s.cnt[qb];
            const bool is_r2_ov = has_ov && (g >= ov_s && g < ov_e);
            const int ed = (qidx < qm1 - qidx) ? qidx : (qm1 - qidx);
            if (!is_r2_ov) {
                if (bq >= 8 && mq1) s_out.t_cov_dpsum += 1;
                const int qeff = (bq < mq) ? bq : mq;
                if (qeff >= 20 && s.ind_dp < 65535) ++s.ind_dp;
                if (qeff >= 30) {
                    const int eb = bin_end(ed);
                    if (s.ed_tot[eb] < 65535) ++s.ed_tot[eb];
                    if (is_mm && s.ed_err[eb] < 65535) ++s.ed_err[eb];
                    if (eb == 2) {
                        uint16_t* ori = f1r2 ? s.f1 : s.f2;
                        if (ori[qb] < 65535) ++ori[qb];
                        if (!is_mm && !is_rev && s.fwd_int < 65535) ++s.fwd_int;
                        const int bt = (qeff < 35) ? 1 : ((qeff < 40) ? 2 : 3);
                        if (s.bq_tot[bt] < UINT32_MAX) ++s.bq_tot[bt];
                        if (is_mm && s.bq_err[bt] < UINT32_MAX) ++s.bq_err[bt];
                    }
                } else if (qeff >= 20 && ed > 11) {
                    if (s.bq_tot[0] < UINT32_MAX) ++s.bq_tot[0];
                    if (is_mm && s.bq_err[0] < UINT32_MAX) ++s.bq_err[0];
                }
            }
            if (n_init && !has_mi && is_mm && bq >= 30 && mq >= 30) {
                bool count_mm = true;
                if (is_pp_same) {
                    const int64_t mpos = b->core.mpos;
                    const bool may_ov_left = (rstart <= mpos && rtmp > mpos && g >= mpos);
                    const bool may_ov_right = (rstart > mpos && !t_ov_mm.empty() && (rstart - mpos) < t_mm_max_span);
                    if (may_ov_left || may_ov_right) {
                        if (!has_qh64) {
                            const char* qn = bam_get_qname(b);
                            const Hash128 htmp = hash_bytes_128(qn, fast_qname_len(b, qn));
                            qh64 = htmp.h1 ^ htmp.h2;
                            has_qh64 = true;
                        }
                        const uint64_t mm_key = splitmix64(qh64 ^ (static_cast<uint64_t>(g) * 0x9e3779b97f4a7c15ULL) ^ (static_cast<uint64_t>(qb) << 61));
                        if (t_ov_mm.erase(mm_key) > 0) {
                            count_mm = false;
                        } else if (may_ov_left) {
                            t_ov_mm.insert(mm_key);
                            if (rtmp - rstart > t_mm_max_span) t_mm_max_span = rtmp - rstart;
                        }
                    }
                }
                if (count_mm) {
                    uint8_t* tori = f1r2 ? s.tf1 : s.tf2;
                    if (tori[qb] < 255) ++tori[qb];
                }
            }
            if (!is_mm && bq >= 20 && mq20) {
                s_out.bg_ref_tot += 1;
                if (f1r2) s_out.bg_ref_f1r2 += 1;
                if (!is_rev) s_out.bg_ref_fwd += 1;
            }
            if (is_mm || ((g & 63) == 0)) {
                int cd = 999;
                if (has_sc) {
                    if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                    if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                }
                ev_ptr[n_ev++] = static_cast<uint16_t>(base_mask | (ed <= 5 ? 2u : 0u) | (cd <= 8 ? 4u : 0u) | (bq < 15 ? 16u : 0u) | (is_mm ? 64u : 0u));
            }
            if (has_mi && (g % 31 == 0)) {
                auto dit = dup_probes.find(g);
                if (dit != dup_probes.end() || dup_probes_seen < 4000u) {
                    if (dit == dup_probes.end()) {
                        dit = dup_probes.emplace(g, std::vector<RawReadObs>{}).first;
                        ++dup_probes_seen;
                    }
                    dit->second.push_back({mih, qh, qb, mis, 1, static_cast<uint8_t>(bq), static_cast<uint8_t>(mq),
                        static_cast<uint8_t>(f1r2), static_cast<uint8_t>(is_rev), 2, 2, 2,
                        static_cast<uint8_t>((fl & BAM_FREAD2) != 0), static_cast<uint8_t>(!has_qual)});
                }
            }
        };
        auto emit_g64 = [&](int64_t g_lo, int64_t g_hi, uint8_t end_bit) {
            const int64_t g64 = (g_lo + 63) & ~int64_t(63);
            if (g64 < g_hi) {
                int cd = 999;
                if (has_sc) {
                    if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g64 - sc_left)));
                    if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g64 - sc_right)));
                }
                ev_ptr[n_ev++] = static_cast<uint16_t>(base_mask | end_bit | (cd <= 8 ? 4u : 0u));
            }
        };
        int64_t rp = rstart; int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                const int64_t k_lim = std::min<int64_t>(ln, std::max<int32_t>(0, qlen - qp));
                const int64_t k_s = std::clamp<int64_t>(start0 - rp, 0, k_lim);
                const int64_t k_e = std::clamp<int64_t>(end0 - rp, k_s, k_lim);
                for (int64_t k = 0; k < k_s; ++k) {
                    const int64_t g = rp + k;
                    if (g >= cal_rs0 && g < cal_rs_end) {
                        const int rb = static_cast<int>(ref_idx_p[g - rs0]);
                        const int qb = seq4_to_idx(bam_seqi(seq, qp + static_cast<int32_t>(k)));
                        if (rb >= 0 && qb >= 0 && rb != qb) ++nm_tot;
                    }
                }
                int64_t k = k_s;
                if (mq30_fast && k_e - k_s >= 4) {
                    if ((qp + k) & 1) { do_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                    auto scan_end_span = [&](int64_t k_lim_end, int eb_idx) {
                        while (k < k_lim_end) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            if (qidx & 1) { do_scalar(rp + k, qidx); ++k; continue; }
                            const int64_t g = rp + k;
                            const bool no_ov8 = (!has_ov || g + 8 <= ov_s || g >= ov_e);
                            const bool in_ov8 = (has_ov && g >= ov_s && g + 8 <= ov_e);
                            if (k + 8 <= k_lim_end && (no_ov8 || in_ov8)) {
                                const uint64_t qw = load_u64_unaligned(qual + qidx);
                                if (no_ov8 && qual8_ge<30>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    const int64_t o = g - start0;
                                    ++ring[static_cast<std::size_t>(o) & t_rmask].d_ed_ref[eb_idx];
                                    --ring[static_cast<std::size_t>(o + 8) & t_rmask].d_ed_ref[eb_idx];
                                    fast_bases += 8;
                                    const int64_t g64 = (g + 63) & ~int64_t(63);
                                    if (g64 < g + 8) { const int32_t q64 = qidx + static_cast<int32_t>(g64 - g); emit_g64(g64, g64 + 1, (std::min(q64, qm1 - q64) <= 5) ? 2u : 0u); }
                                    k += 8; continue;
                                }
                                if (in_ov8 && qual8_ge<20>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    const int64_t o = g - start0;
                                    ++ring[static_cast<std::size_t>(o) & t_rmask].d_ov_cnt;
                                    --ring[static_cast<std::size_t>(o + 8) & t_rmask].d_ov_cnt;
                                    fast_ov_bases += 8;
                                    const int64_t g64 = (g + 63) & ~int64_t(63);
                                    if (g64 < g + 8) { const int32_t q64 = qidx + static_cast<int32_t>(g64 - g); emit_g64(g64, g64 + 1, (std::min(q64, qm1 - q64) <= 5) ? 2u : 0u); }
                                    k += 8; continue;
                                }
                            }
                            if (k + 4 <= k_lim_end && (!has_ov || g + 4 <= ov_s || g >= ov_e)) {
                                if (qual4_ge<30>(qual + qidx) && match4_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    const int64_t o = g - start0;
                                    ++ring[static_cast<std::size_t>(o) & t_rmask].d_ed_ref[eb_idx];
                                    --ring[static_cast<std::size_t>(o + 4) & t_rmask].d_ed_ref[eb_idx];
                                    fast_bases += 4;
                                    const int64_t g64 = (g + 63) & ~int64_t(63);
                                    if (g64 < g + 4) { const int32_t q64 = qidx + static_cast<int32_t>(g64 - g); emit_g64(g64, g64 + 1, (std::min(q64, qm1 - q64) <= 5) ? 2u : 0u); }
                                    k += 4; continue;
                                }
                            }
                            do_scalar(g, qidx); ++k;
                        }
                    };
                    if (qlen >= 24) {
                        const int64_t k_e0 = std::min(k_e, static_cast<int64_t>(4 - qp));
                        const int64_t k_e1 = std::min(k_e, static_cast<int64_t>(12 - qp));
                        if (k < k_e0) scan_end_span(k_e0, 0);
                        if (k < k_e1) scan_end_span(k_e1, 1);
                    }
                    const int64_t k_int_s = std::max(k, static_cast<int64_t>(12 - qp));
                    const int64_t k_int_e = std::min(k_e, static_cast<int64_t>(qm1 - 12 + 1 - qp));
                    if (k_int_e - k_int_s >= 4) {
                        while (k < k_int_s) { do_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                        if ((qp + k) & 1) { do_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                        int run_bt = -1; int64_t run_off_s = 0, ov_run_s = -1;
                        auto close_run = [&](int64_t oe) {
                            if (run_bt >= 0) {
                                if (f1r2) { ++ring[static_cast<std::size_t>(run_off_s) & t_rmask].d_f1_bt[run_bt]; --ring[static_cast<std::size_t>(oe) & t_rmask].d_f1_bt[run_bt]; }
                                else { ++ring[static_cast<std::size_t>(run_off_s) & t_rmask].d_f2_bt[run_bt]; --ring[static_cast<std::size_t>(oe) & t_rmask].d_f2_bt[run_bt]; }
                                if (!is_rev) { ++ring[static_cast<std::size_t>(run_off_s) & t_rmask].d_fwd_int; --ring[static_cast<std::size_t>(oe) & t_rmask].d_fwd_int; }
                                run_bt = -1;
                            }
                        };
                        auto close_ov = [&](int64_t oe) {
                            if (ov_run_s >= 0) { ++ring[static_cast<std::size_t>(ov_run_s) & t_rmask].d_ov_cnt; --ring[static_cast<std::size_t>(oe) & t_rmask].d_ov_cnt; ov_run_s = -1; }
                        };
                        auto handle_q8 = [&](int64_t g, int32_t qidx, uint64_t qw) {
                            const int64_t off = g - start0;
                            int bti = -1;
                            if (qual8_ge<40>(qw)) bti = 2;
                            else if (qual8_in<35, 39>(qw)) bti = 1;
                            else if (qual8_in<30, 34>(qw)) bti = 0;
                            if (bti >= 0) {
                                if (bti > max_bt_idx) bti = max_bt_idx;
                                if (bti != run_bt) { close_run(off); run_bt = bti; run_off_s = off; }
                            } else {
                                for (int j = 0; j < 8; ++j) {
                                    const uint8_t q = qual[qidx + j];
                                    int bj = (q >= 40) ? 2 : ((q >= 35) ? 1 : 0);
                                    if (bj > max_bt_idx) bj = max_bt_idx;
                                    if (bj != run_bt) { close_run(off + j); run_bt = bj; run_off_s = off + j; }
                                }
                            }
                        };
                        auto try8 = [&](int64_t g, int32_t qidx, uint64_t qw) -> bool {
                            if ((!has_ov || g + 8 <= ov_s || g >= ov_e) && qual8_ge<30>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                close_ov(g - start0); handle_q8(g, qidx, qw); fast_bases += 8; emit_g64(g, g + 8, 0u); return true;
                            }
                            if (has_ov && g >= ov_s && g + 8 <= ov_e && qual8_ge<20>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                close_run(g - start0); if (ov_run_s < 0) { ov_run_s = g - start0; } fast_ov_bases += 8; emit_g64(g, g + 8, 0u); return true;
                            }
                            return false;
                        };
                        while (k + 16 <= k_int_e) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const int64_t g = rp + k;
                            const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                            const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                            if ((!has_ov || g + 16 <= ov_s || g >= ov_e) && qual8_ge<30>(qw0) && qual8_ge<30>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                close_ov(g - start0); handle_q8(g, qidx, qw0); handle_q8(g + 8, qidx + 8, qw1); fast_bases += 16; emit_g64(g, g + 16, 0u); k += 16; continue;
                            }
                            if (has_ov && g >= ov_s && g + 16 <= ov_e && qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                close_run(g - start0); if (ov_run_s < 0) { ov_run_s = g - start0; } fast_ov_bases += 16; emit_g64(g, g + 16, 0u); k += 16; continue;
                            }
                            if (!try8(g, qidx, qw0)) { close_run(g - start0); close_ov(g - start0); for (int j = 0; j < 8; ++j) do_scalar(g + j, qidx + j); }
                            if (!try8(g + 8, qidx + 8, qw1)) { close_run(g + 8 - start0); close_ov(g + 8 - start0); for (int j = 8; j < 16; ++j) do_scalar(g + j, qidx + j); }
                            k += 16;
                        }
                        if (k + 8 <= k_int_e) { const int32_t qidx = qp + static_cast<int32_t>(k); if (try8(rp + k, qidx, load_u64_unaligned(qual + qidx))) k += 8; }
                        if (k + 4 <= k_int_e) {
                            const int32_t qidx = qp + static_cast<int32_t>(k); const int64_t g = rp + k;
                            if ((!has_ov || g + 4 <= ov_s || g >= ov_e) && qual4_ge<30>(qual + qidx) && match4_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                close_ov(g - start0);
                                const int64_t off = g - start0;
                                for (int j = 0; j < 4; ++j) {
                                    const uint8_t q = qual[qidx + j];
                                    int bj = (q >= 40) ? 2 : ((q >= 35) ? 1 : 0);
                                    if (bj > max_bt_idx) bj = max_bt_idx;
                                    if (bj != run_bt) { close_run(off + j); run_bt = bj; run_off_s = off + j; }
                                }
                                fast_bases += 4; emit_g64(g, g + 4, 0u); k += 4;
                            }
                        }
                        close_run(rp + k - start0); close_ov(rp + k - start0);
                    }
                    if (qlen >= 24 && k < k_e) {
                        const int64_t k_t0 = std::min(k_e, static_cast<int64_t>(qlen - 12 - qp));
                        while (k < k_t0) { do_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                        const int64_t k_t1 = std::min(k_e, static_cast<int64_t>(qlen - 4 - qp));
                        if (k < k_t1) scan_end_span(k_t1, 1);
                        if (k < k_e) scan_end_span(k_e, 0);
                    }
                } else if (has_qual && !has_mi && k_e - k_s >= 16) {
                    if ((qp + k) & 1) { do_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                    while (k + 16 <= k_e) {
                        const int32_t qidx = qp + static_cast<int32_t>(k); const int64_t g = rp + k;
                        if (qidx >= 12 && qm1 - (qidx + 15) >= 12) {
                            const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                            const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                            const bool no_ov16 = (!has_ov || g + 16 <= ov_s || g >= ov_e);
                            const bool in_ov16 = (has_ov && g >= ov_s && g + 16 <= ov_e);
                            if (mq < 20 && (no_ov16 || in_ov16) && qual8_ge<15>(qw0) && qual8_ge<15>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                const int64_t o = g - start0;
                                ++ring[static_cast<std::size_t>(o) & t_rmask].d_ov_cnt;
                                --ring[static_cast<std::size_t>(o + 16) & t_rmask].d_ov_cnt;
                                if (mq1 && no_ov16) fast_cov_only += 16;
                                emit_g64(g, g + 16, 0u); k += 16; continue;
                            }
                            if (mq20 && no_ov16 && qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                const int64_t o = g - start0;
                                ++ring[static_cast<std::size_t>(o) & t_rmask].d_q20_int;
                                --ring[static_cast<std::size_t>(o + 16) & t_rmask].d_q20_int;
                                fast_bases += 16; emit_g64(g, g + 16, 0u); k += 16; continue;
                            }
                        }
                        for (int j = 0; j < 16; ++j) do_scalar(g + j, qidx + j);
                        k += 16;
                    }
                }
                for (; k < k_e; ++k) do_scalar(rp + k, qp + static_cast<int32_t>(k));
                for (int64_t k2 = k_e; k2 < k_lim; ++k2) {
                    const int64_t g = rp + k2;
                    if (g >= cal_rs0 && g < cal_rs_end) {
                        const int rb = static_cast<int>(ref_idx_p[g - rs0]);
                        const int qb = seq4_to_idx(bam_seqi(seq, qp + static_cast<int32_t>(k2)));
                        if (rb >= 0 && qb >= 0 && rb != qb) ++nm_tot;
                    }
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                nm_tot += ln;
                const int64_t anc = rp - 1;
                if (mq >= 20 && anc >= start0 && anc < end0 && !(has_ov && anc >= ov_s && anc < ov_e)) {
                    int bq_sum = 0;
                    for (int j = 0; j < ln && qp + j < qlen; ++j) bq_sum += bam_bq_at(qual, qp + j, qlen, has_qual);
                    if (ln > 0 && bq_sum / ln >= 20) {
                        CalTumorSlot& s = ring[static_cast<std::size_t>(anc - start0) & t_rmask];
                        if (ln == 1) { if (s.ins < 65535) ++s.ins; } else { if (s.ins_long < 65535) ++s.ins_long; }
                    }
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                nm_tot += ln;
                const int64_t anc = rp - 1;
                const int anc_bq = (qp > 0) ? bam_bq_at(qual, qp - 1, qlen, has_qual) : 0;
                if (mq >= 20 && anc_bq >= 20 && anc >= start0 && anc < end0 && !(has_ov && anc >= ov_s && anc < ov_e)) {
                    CalTumorSlot& s = ring[static_cast<std::size_t>(anc - start0) & t_rmask];
                    if (ln == 1) { if (s.del < 65535) ++s.del; } else { if (s.del_long < 65535) ++s.del_long; }
                }
                rp += ln;
            } else if (op == BAM_CSOFT_CLIP) { qp += ln; }
            else if (op == BAM_CREF_SKIP) { rp += ln; }
        }
        if (fast_bases + fast_cov_only > 0) s_out.t_cov_dpsum += fast_bases + fast_cov_only;
        const uint64_t bg_add = fast_bases + fast_ov_bases;
        if (bg_add > 0) {
            s_out.bg_ref_tot += bg_add;
            if (f1r2) s_out.bg_ref_f1r2 += bg_add;
            if (!is_rev) s_out.bg_ref_fwd += bg_add;
        }
        const uint8_t nm_ref_bit = (bin_nm(nm_tot, qlen) < 2) ? 32u : 0u;
        const uint8_t nm_mm_bit = (bin_nm(std::max(0, nm_tot - 1), qlen) < 2) ? 32u : 0u;
        for (int ei = 0; ei < n_ev; ++ei) {
            const uint16_t ev = ev_ptr[ei];
            if (ev & 64u) s_out.mm_feat_hist[(ev & 31u) | nm_mm_bit] += 1;
            else s_out.ref_feat_hist[(ev & 31u) | nm_ref_bit] += 1;
        }
    }

    void grow_n_ring(int64_t need_off) {
        if (!n_init || need_off < n_flush + static_cast<int64_t>(n_rsz) - 2) return;
        std::size_t nsz = n_rsz;
        while (static_cast<int64_t>(nsz) <= need_off - n_flush + 2) nsz <<= 1;
        std::vector<CalNormalSlot> nr(nsz, CalNormalSlot{});
        const std::size_t nmask = nsz - 1;
        for (int64_t off = n_flush; off < n_flush + static_cast<int64_t>(n_rsz); ++off) {
            nr[static_cast<std::size_t>(off) & nmask] = sc->cal_n_ring[static_cast<std::size_t>(off) & n_rmask];
        }
        sc->cal_n_ring.swap(nr);
        n_rsz = nsz; n_rmask = nmask;
    }

    void flush_n_to(int64_t target) {
        if (!n_init) return;
        if (target > L) target = L;
        static const auto kBiSnv = []() {
            std::array<uint8_t, 1001> t{};
            const double log8 = std::log(8.0), log25 = std::log(25.0), log_span = std::log(1000.0) - log25;
            for (int d = 8; d < 25; ++d) t[static_cast<std::size_t>(d)] = static_cast<uint8_t>(std::clamp(static_cast<int>(((std::log(static_cast<double>(d)) - log8) / (log25 - log8)) * 6), 0, 5));
            for (int d = 25; d <= 1000; ++d) t[static_cast<std::size_t>(d)] = static_cast<uint8_t>(6 + std::clamp(static_cast<int>(((std::log(static_cast<double>(d)) - log25) / log_span) * CalStats::kRtbbBins), 0, CalStats::kRtbbBins - 1));
            return t;
        }();
        static const auto kBiInd = []() {
            std::array<uint8_t, 1001> t{};
            const double log15 = std::log(15.0), log_span_ind = std::log(1000.0) - log15;
            for (int d = 15; d <= 1000; ++d) t[static_cast<std::size_t>(d)] = static_cast<uint8_t>(std::clamp(static_cast<int>(((std::log(static_cast<double>(d)) - log15) / log_span_ind) * CalStats::kRtbbBins), 0, CalStats::kRtbbBins - 1));
            return t;
        }();
        static const auto kBiTum = []() {
            std::array<uint8_t, 1001> t{};
            const double log25 = std::log(25.0), log_span = std::log(1000.0) - log25;
            for (int d = 25; d <= 1000; ++d) t[static_cast<std::size_t>(d)] = static_cast<uint8_t>(std::clamp(static_cast<int>(((std::log(static_cast<double>(d)) - log25) / log_span) * CalStats::kRtbbTumorBins), 0, CalStats::kRtbbTumorBins - 1));
            return t;
        }();
        CalNormalSlot* __restrict__ ring = sc->cal_n_ring.data();
        CalStats& s_out = *st;
        for (; n_flush < target; ++n_flush) {
            CalNormalSlot& s = ring[static_cast<std::size_t>(n_flush) & n_rmask];
            cur_n_ref += s.d_ref30_int; cur_n_end += s.d_ref30_end; cur_n_ov += s.d_ov_cnt;
            const int rb = static_cast<int>(ref_idx_p[ref_off0 + n_flush]);
            if (rb >= 0) {
                const uint32_t add_r = static_cast<uint32_t>(cur_n_ref);
                const uint32_t add_end = static_cast<uint32_t>(cur_n_end);
                const uint32_t int_alt = static_cast<uint32_t>(s.int_cnt[0]) + s.int_cnt[1] + s.int_cnt[2] + s.int_cnt[3] - s.int_cnt[rb];
                const uint32_t idp = sat16(s.int_cnt[rb] + add_r) + int_alt;
                const std::size_t u = static_cast<std::size_t>(n_flush);
                if (idp >= 8u && idp <= 1000u) {
                    const int rbin_cached = static_cast<int>(rb1_p[u]);
                    const int bi = static_cast<int>(kBiSnv[idp]);
                    if (rbin_cached == 0) {
                        s_out.n_rtbb_dpsum[bi] += idp; s_out.n_rtbb_sites[bi] += 1;
                        for (int a = 0; a < 4; ++a) if (a != rb && s.int_cnt[a] < 4u) s_out.n_rtbb_hist[bi][s.int_cnt[a]] += 1;
                    } else {
                        if (bi >= 6) {
                            const int ridx = rbin_cached - 1, rbi = bi - 6;
                            s_out.n_rtbb_rsnv_dpsum[ridx][rbi] += idp; s_out.n_rtbb_rsnv_sites[ridx][rbi] += 1;
                            for (int a = 0; a < 4; ++a) if (a != rb && s.int_cnt[a] < 4u) s_out.n_rtbb_rsnv_hist[ridx][rbi][s.int_cnt[a]] += 1;
                        }
                    }
                }
                const uint32_t idp_n_all = sat16(s.ind_dp + add_r + add_end);
                if (idp_n_all >= 15u && idp_n_all <= 1000u) {
                    const int rbin_i = static_cast<int>(rb4_p[u]);
                    const int bi_i = static_cast<int>(kBiInd[idp_n_all]);
                    s_out.n_rtbb_ind_dpsum[rbin_i][bi_i] += idp_n_all; s_out.n_rtbb_ind_sites[rbin_i][bi_i] += 1;
                    if (s.ins < static_cast<uint32_t>(CalStats::kRtbbIndK)) s_out.n_rtbb_ins_hist[rbin_i][bi_i][s.ins] += 1;
                    if (s.del < static_cast<uint32_t>(CalStats::kRtbbIndK)) s_out.n_rtbb_del_hist[rbin_i][bi_i][s.del] += 1;
                }
                const uint32_t nref = sat16(s.cnt[rb] + add_r + add_end + static_cast<uint32_t>(cur_n_ov));
                const uint32_t alt = static_cast<uint32_t>(s.cnt[0]) + s.cnt[1] + s.cnt[2] + s.cnt[3] - s.cnt[rb];
                const uint32_t dp = nref + alt;
                if (dp >= 15u && alt == 0u) {
                    const uint32_t pk = sc->cal_t_packed[u];
                    if (pk != 0u) {
                        const uint32_t tidp = pk & 1023u;
                        const int bi_t = static_cast<int>(kBiTum[tidp]);
                        const int ct = (rb == 1 || rb == 2) ? 0 : 1;
                        s_out.t_rtbb_dpsum[ct][bi_t] += tidp;
                        s_out.t_rtbb_sites[ct][bi_t] += 1;
                        int sh = 10;
                        for (int a = 0; a < 4; ++a) {
                            if (a == rb) continue;
                            const uint32_t v4 = (pk >> sh) & 15u;
                            sh += 4;
                            const uint32_t ka = v4 & 7u;
                            const uint32_t mix = (v4 >> 3) & 1u;
                            const uint32_t cell = (ka <= 1u) ? ka : (2u + 2u * (ka - 2u) + mix);
                            s_out.t_rtbb_hist[pyr6_idx(rb, a)][bi_t][cell] += 1;
                        }
                    }
                }
                if (dp >= 10u && alt * 20u < dp * 3u) {
                    s_out.n_ref_tot[rb] += nref;
                    for (int a = 0; a < 4; ++a) if (a != rb) s_out.n_err_tot[sub_idx(rb, a)] += s.cnt[a];
                    if (idp_n_all >= 10u && static_cast<uint32_t>(s.ins) * 5u < idp_n_all && static_cast<uint32_t>(s.del) * 5u < idp_n_all) {
                        const int rbin_i = static_cast<int>(rb4_p[u]);
                        s_out.n_hp_tot[rbin_i] += idp_n_all; s_out.n_hp_ins[rbin_i] += s.ins; s_out.n_hp_del[rbin_i] += s.del;
                    }
                }
            }
            s = CalNormalSlot{};
        }
    }

    void add_normal_read(const bam1_t* b, int nmq, int64_t rend) {
        if (!n_init || nmq < 25) return;
        const int64_t rstart = b->core.pos;
        if (rstart >= end0) return;
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) return;
        const uint16_t fl = b->core.flag;
        if ((fl & BAM_FPROPER_PAIR) && b->core.mtid == b->core.tid && b->core.isize > 0
            && b->core.isize < CalStats::kIsizeBins * CalStats::kIsizeBinWidth
            && rstart >= start0 && rstart < end0) {
            ++st->n_isize_hist[static_cast<std::size_t>(b->core.isize / CalStats::kIsizeBinWidth)];
        }
        const int64_t off_s = rstart - start0;
        const int64_t flush_lim = std::min(off_s, t_flush);
        if (flush_lim - n_flush >= 1024) flush_n_to(flush_lim);
        const int64_t off_e = std::min(L, rend - start0);
        if (off_e >= n_flush + static_cast<int64_t>(n_rsz) - 2) {
            if (flush_lim > n_flush) flush_n_to(flush_lim);
            grow_n_ring(off_e);
        }
        int64_t ov_s = -1, ov_e = -1;
        if ((fl & BAM_FREAD2) && (fl & BAM_FPROPER_PAIR) && b->core.mtid == b->core.tid) { ov_s = b->core.mpos; ov_e = ov_s + qlen; }
        const bool has_ov = (ov_s >= 0 && rend > ov_s && rstart < ov_e);
        const uint8_t* __restrict__ seq = bam_get_seq(b);
        const uint8_t* __restrict__ qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        st->n_n_reads_seq += 1;
        if (!has_qual) st->n_n_reads_no_qual += 1;
        const bool nmq30_q = has_qual && (nmq >= 30);
        const int32_t qm1 = qlen - 1;
        CalNormalSlot* __restrict__ ring = sc->cal_n_ring.data();
        auto do_n_scalar = [&](int64_t g, int32_t qidx) {
            const int bq = has_qual ? ((qual[qidx] == 0xff) ? 0 : static_cast<int>(qual[qidx])) : 0;
            if (!has_qual || bq >= 20) {
                const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                if (qb >= 0) {
                    CalNormalSlot& s = ring[static_cast<std::size_t>(g - start0) & n_rmask];
                    if (s.cnt[qb] < 65535) ++s.cnt[qb];
                    if (nmq30_q && bq >= 30 && !(has_ov && g >= ov_s && g < ov_e)) {
                        if (s.ind_dp < 65535) ++s.ind_dp;
                        if (qidx >= 12 && qm1 - qidx >= 12 && s.int_cnt[qb] < 65535) ++s.int_cnt[qb];
                    }
                }
            }
        };
        const uint32_t* __restrict__ cigar = bam_get_cigar(b);
        const uint32_t nc = b->core.n_cigar;
        int64_t rp = rstart; int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                const int64_t k_lim = std::min<int64_t>(ln, std::max<int32_t>(0, qlen - qp));
                const int64_t k_s = std::clamp<int64_t>(start0 - rp, 0, k_lim);
                const int64_t k_e = std::clamp<int64_t>(end0 - rp, k_s, k_lim);
                int64_t k = k_s;
                auto scan_n_span = [&](int64_t k_lim_s, bool is_interior) {
                    while (k < k_lim_s && ((qp + k) & 1)) { do_n_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                    int64_t run_s = -1, ov_s_run = -1;
                    auto close_nr = [&](int64_t oe) {
                        if (run_s >= 0) {
                            if (is_interior) { ++ring[static_cast<std::size_t>(run_s) & n_rmask].d_ref30_int; --ring[static_cast<std::size_t>(oe) & n_rmask].d_ref30_int; }
                            else { ++ring[static_cast<std::size_t>(run_s) & n_rmask].d_ref30_end; --ring[static_cast<std::size_t>(oe) & n_rmask].d_ref30_end; }
                            run_s = -1;
                        }
                    };
                    auto close_no = [&](int64_t oe) {
                        if (ov_s_run >= 0) { ++ring[static_cast<std::size_t>(ov_s_run) & n_rmask].d_ov_cnt; --ring[static_cast<std::size_t>(oe) & n_rmask].d_ov_cnt; ov_s_run = -1; }
                    };
                    auto try_n8 = [&](int64_t g, int32_t qidx, uint64_t qw) -> bool {
                        if ((!has_ov || g + 8 <= ov_s || g >= ov_e) && qual8_ge<30>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            close_no(g - start0); if (run_s < 0) { run_s = g - start0; } return true;
                        }
                        if (has_ov && g >= ov_s && g + 8 <= ov_e && qual8_ge<20>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            close_nr(g - start0); if (ov_s_run < 0) { ov_s_run = g - start0; } return true;
                        }
                        return false;
                    };
                    while (k + 16 <= k_lim_s) {
                        const int32_t qidx = qp + static_cast<int32_t>(k); const int64_t g = rp + k;
                        const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                        const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                        if ((!has_ov || g + 16 <= ov_s || g >= ov_e) && qual8_ge<30>(qw0) && qual8_ge<30>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            close_no(g - start0); if (run_s < 0) { run_s = g - start0; } k += 16; continue;
                        }
                        if (has_ov && g >= ov_s && g + 16 <= ov_e && qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            close_nr(g - start0); if (ov_s_run < 0) { ov_s_run = g - start0; } k += 16; continue;
                        }
                        if (!try_n8(g, qidx, qw0)) { close_nr(g - start0); close_no(g - start0); for (int j = 0; j < 8; ++j) do_n_scalar(g + j, qidx + j); }
                        if (!try_n8(g + 8, qidx + 8, qw1)) { close_nr(g + 8 - start0); close_no(g + 8 - start0); for (int j = 8; j < 16; ++j) do_n_scalar(g + j, qidx + j); }
                        k += 16;
                    }
                    if (k + 8 <= k_lim_s) { const int32_t qidx = qp + static_cast<int32_t>(k); if (try_n8(rp + k, qidx, load_u64_unaligned(qual + qidx))) k += 8; }
                    if (k + 4 <= k_lim_s) {
                        const int32_t qidx = qp + static_cast<int32_t>(k); const int64_t g = rp + k;
                        if ((!has_ov || g + 4 <= ov_s || g >= ov_e) && qual4_ge<30>(qual + qidx) && match4_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            close_no(g - start0); if (run_s < 0) { run_s = g - start0; } k += 4;
                        }
                    }
                    close_nr(rp + k - start0); close_no(rp + k - start0);
                    while (k < k_lim_s) { do_n_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                };
                if (nmq30_q && k_e - k_s >= 4) {
                    const int64_t k_int_s = std::clamp<int64_t>(12 - qp, k_s, k_e);
                    const int64_t k_int_e = std::clamp<int64_t>(qm1 - 12 + 1 - qp, k_int_s, k_e);
                    if (k < k_int_s) scan_n_span(k_int_s, false);
                    if (k < k_int_e) scan_n_span(k_int_e, true);
                    if (k < k_e) scan_n_span(k_e, false);
                } else if (has_qual && k_e - k_s >= 16) {
                    if ((qp + k) & 1) { do_n_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                    int64_t ov_s_run = -1;
                    while (k + 16 <= k_e) {
                        const int32_t qidx = qp + static_cast<int32_t>(k); const int64_t g = rp + k;
                        const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                        const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                        if (qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            if (ov_s_run < 0) { ov_s_run = g - start0; } k += 16; continue;
                        }
                        if (ov_s_run >= 0) { ++ring[static_cast<std::size_t>(ov_s_run) & n_rmask].d_ov_cnt; --ring[static_cast<std::size_t>(g - start0) & n_rmask].d_ov_cnt; ov_s_run = -1; }
                        for (int j = 0; j < 16; ++j) do_n_scalar(g + j, qidx + j);
                        k += 16;
                    }
                    if (ov_s_run >= 0) { ++ring[static_cast<std::size_t>(ov_s_run) & n_rmask].d_ov_cnt; --ring[static_cast<std::size_t>(rp + k - start0) & n_rmask].d_ov_cnt; }
                }
                for (; k < k_e; ++k) do_n_scalar(rp + k, qp + static_cast<int32_t>(k));
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                const int64_t anc = rp - 1;
                if (nmq >= 30 && anc >= start0 && anc < end0 && !(has_ov && anc >= ov_s && anc < ov_e)) {
                    int bq_sum = 0;
                    for (int j = 0; j < ln && qp + j < qlen; ++j) bq_sum += bam_bq_at(qual, qp + j, qlen, has_qual);
                    if (ln > 0 && bq_sum / ln >= 30) { CalNormalSlot& s = ring[static_cast<std::size_t>(anc - start0) & n_rmask]; if (s.ins < 65535) ++s.ins; }
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                const int64_t anc = rp - 1;
                const int anc_bq = (qp > 0) ? bam_bq_at(qual, qp - 1, qlen, has_qual) : 0;
                if (nmq >= 30 && anc_bq >= 30 && anc >= start0 && anc < end0 && !(has_ov && anc >= ov_s && anc < ov_e)) {
                    CalNormalSlot& s = ring[static_cast<std::size_t>(anc - start0) & n_rmask]; if (s.del < 65535) ++s.del;
                }
                rp += ln;
            } else if (op == BAM_CSOFT_CLIP) { qp += ln; }
            else if (op == BAM_CREF_SKIP) { rp += ln; }
        }
    }

    void finish() {
        flush_t_to(L);
        flush_n_to(L);
        CalStats& s_out = *st;
        if (!mi_sample.empty()) {
            std::sort(mi_sample.begin(), mi_sample.end());
            std::size_t i = 0;
            while (i < mi_sample.size()) {
                std::size_t j = i + 1;
                while (j < mi_sample.size() && mi_sample[j].first == mi_sample[i].first) ++j;
                bool ha = false, hb = false;
                for (std::size_t k = i; k < j; ++k) { if (mi_sample[k].second == 1) ha = true; else if (mi_sample[k].second == 2) hb = true; }
                if (ha && hb) s_out.n_dup_pairs += 1; else s_out.n_ss_mols += 1;
                i = j;
            }
        }
        flush_dup_probes_before(std::numeric_limits<int64_t>::max());
        dup_probes.clear();
        mi_sample.clear();
        mi_sample.shrink_to_fit();
        t_ov_mm.clear();
    }
};

inline void calibrate_chunk(
    ThreadHandles& h,
    const Interval& iv,
    CalStats& st
) {
    int tid = sam_hdr_name2tid(h.th.get(), iv.chrom.c_str());
    if (tid < 0 || iv.end0 <= iv.start0) return;
    HtsItrPtr itr(sam_itr_queryi(h.ti.get(), tid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.end0)));
    if (!itr) return;
    const int ntid = (h.nf && h.ni) ? sam_hdr_name2tid(h.nh.get(), iv.chrom.c_str()) : -1;
    HtsItrPtr nitr(ntid >= 0 ? sam_itr_queryi(h.ni.get(), ntid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.end0)) : nullptr);
    // htslib CRAM iterators populate is_cram=1 with off==nullptr/n_off==0; never skip them.
    const bool t_has = itr->is_cram || (itr->off != nullptr && itr->n_off > 0);
    const bool n_has = nitr && (nitr->is_cram || (nitr->off != nullptr && nitr->n_off > 0));
    if (!t_has && !n_has) return;
    h.t_stream.query(h.tf.get(), h.ti.get(), tid, iv.start0, iv.end0);
    if (nitr) h.n_stream.query(h.nf.get(), h.ni.get(), ntid, iv.start0, iv.end0);
    constexpr int64_t kPad = 256;
    const int64_t rs0 = std::max<int64_t>(0, iv.start0 - kPad);
    fetch_ref_and_idx(h.fai.get(), iv.chrom, rs0, iv.end0 + kPad, h.sc.ref, h.sc.ref_idx);
    build_ref_packed(h.sc.ref, h.sc.ref_p0, h.sc.ref_p1);
    ChunkCalState cal;
    cal.init(h.sc, st, iv.start0, iv.end0, rs0, ntid >= 0, !(h.nf && h.ni));
    bam1_t* b = h.b.get();
    {
        while (h.t_stream.next(h.tf.get(), itr, b) >= 0) {
            const uint16_t fl = b->core.flag;
            if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
            bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
            const bool want_mq = (b->core.qual != 0);
            FastAuxTags tags = want_mq ? scan_bam_aux_fast<true, true>(b) : scan_bam_aux_fast<true, false>(b);
            decode_umi_from_aux(tags, has_mi, mih, mis);
            if (b->core.pos >= iv.start0 && b->core.pos < iv.end0) cal.observe_dup_diag(0, b, has_mi);
            if (!has_mi && (fl & BAM_FDUP)) continue;
            const int mq = want_mq ? effective_mapq_from_aux(b, tags.as, tags.xs) : 0;
            cal.add_tumor_read(b, has_mi, mih, mis, mq);
        }
    }
    if (ntid >= 0) {
        while (nitr && h.n_stream.next(h.nf.get(), nitr, b) >= 0) {
            const uint16_t fl = b->core.flag;
            if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
            if (b->core.qual < 25) continue;
            int nmq = 0;
            if (fl & BAM_FDUP) {
                FastAuxTags tags = scan_bam_aux_fast<true, true>(b);
                bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                decode_umi_from_aux(tags, has_mi, mih, mis);
                if (!has_mi) { if (b->core.pos >= iv.start0 && b->core.pos < iv.end0) cal.observe_dup_diag(1, b, false); continue; }
                nmq = effective_mapq_from_aux(b, tags.as, tags.xs);
            } else {
                if (b->core.pos >= iv.start0 && b->core.pos < iv.end0) {
                    bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                    parse_umi_tag(b, has_mi, mih, mis);
                    cal.observe_dup_diag(1, b, has_mi);
                }
                nmq = effective_mapq(b);
            }
            if (nmq < 25) continue;
            const uint32_t* cig = bam_get_cigar(b);
            const uint32_t nc = b->core.n_cigar;
            const int64_t rend = (nc == 1 && (bam_cigar_op(cig[0]) == BAM_CMATCH || bam_cigar_op(cig[0]) == BAM_CEQUAL || bam_cigar_op(cig[0]) == BAM_CDIFF))
                ? (b->core.pos + bam_cigar_oplen(cig[0])) : bam_endpos(b);
            cal.add_normal_read(b, nmq, rend);
        }
    }
    cal.finish();
}


// Exact 2D orientation-resolved (same vs mixed F1R2/F2R1) tumor-channel dispersion BMA.
// Compares H_same (kappa_t = kap_anchor) vs H_cross (kappa_t < kap_anchor) across pyrimidine classes
// [c_begin, c_end). Background noise is modeled as independent per-orientation Beta-Binomials
// k_1 ~ BB(n/2, mu_c, kappa_t) perp k_2 ~ BB(n/2, mu_c, kappa_t), which places excess overdispersion
// preferentially into single-orientation (same) pairs, whereas double-stranded somatic mutations
// (marginalized identically over kVafMuGrid[1..7] in both H_same and H_cross) split (k_1, k_2)
// binomially into same/mixed. Each unbounded scalar parameter (pi_s, kappa_t) pays symmetric
// 1-parameter Schwarz BIC (0.5 * log N).
inline double fit_rtbb_tumor_2d_bma(
    const double hist[6][CalStats::kRtbbTumorBins][CalStats::kRtbbTumorCells],
    const int bin_n[2][CalStats::kRtbbTumorBins],
    const bool bin_ok[2][CalStats::kRtbbTumorBins],
    int c_begin,
    int c_end,
    double kap_anchor
) noexcept {
    constexpr int B = CalStats::kRtbbTumorBins;
    constexpr int C = CalStats::kRtbbTumorCells;
    const double kap_hi = std::clamp(kap_anchor, kKappaSearchLo, kKappaSearchHi);
    const double lkn = std::log(kap_hi);
    const double lk_lo = std::log(kKappaSearchLo);
    if (lkn <= lk_lo + 1e-6) return kap_hi;

    int act_bi[6][B]{};
    int act_n[6][B]{};
    double act_tot[6][B]{};
    int n_act[6]{};
    double c1_class[6]{};
    double tot_class[6]{};
    double tot_all = 0.0;
    for (int c = c_begin; c < c_end; ++c) {
        const int ct = (c < 3) ? 0 : 1;
        for (int bi = 0; bi < B; ++bi) {
            if (!bin_ok[ct][bi]) continue;
            double s = 0.0;
            for (int j = 0; j < C; ++j) s += hist[c][bi][j];
            if (s <= 0.0) continue;
            const int ai = n_act[c]++;
            act_bi[c][ai] = bi;
            act_n[c][ai] = bin_n[ct][bi];
            act_tot[c][ai] = s;
            c1_class[c] += hist[c][bi][1];
            tot_class[c] += s;
        }
        tot_all += tot_class[c];
    }
    if (tot_all < static_cast<double>(kMinCalChunkSites)) return kap_hi;

    constexpr int kMuStart = 1;
    constexpr int kNumMu = 7;
    // Canonical somatic VAF templates: broad Beta(0.7, 1.4) + 7 kVafMuGrid[1..7] x {Beta(conc=6), point-mass} = 15.
    constexpr int kNumF = 1 + 2 * kNumMu;
    constexpr double kTinyP = 1e-300;
    constexpr double kLogTiny = -690.7755278982137;
    constexpr double kTailSwitch = 1e-6;
    static constexpr double kPowHalf[7] = {1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625};

    auto log_tail_bb = [&](int n, double a, double b, double psum) noexcept -> double {
        if (1.0 - psum > kTailSwitch) return std::log(1.0 - psum);
        const double ab = a + b;
        const double lg_a = std::lgamma(a), lg_b = std::lgamma(b), lg_ab = std::lgamma(ab);
        const double t3 = (n > 0) ? (std::lgamma(static_cast<double>(n) + ab) - lg_ab) : 0.0;
        const int k_hi = std::min(n, 24);
        double buf[20];
        int nb = 0;
        for (int k = 6; k <= k_hi; ++k) buf[nb++] = log_betabinom_pre(k, n, a, b, ab, lg_a, lg_b, lg_ab, t3);
        return (nb > 0) ? std::max(kLogTiny, logsumexp_arr(buf, nb)) : kLogTiny;
    };

    double som_lp[kNumF][2][B][C]{};
    double som_e1[kNumF][6]{};
    auto fill_som_from_p = [&](int fi, int ct, int bi, const double p[6], double p_tail) noexcept {
        som_lp[fi][ct][bi][0] = std::log(std::max(kTinyP, p[0]));
        som_lp[fi][ct][bi][1] = std::log(std::max(kTinyP, p[1]));
        for (int k = 2; k < 6; ++k) {
            const double ps = 2.0 * kPowHalf[k];
            som_lp[fi][ct][bi][2 + 2 * (k - 2)] = std::log(std::max(kTinyP, p[k] * ps));
            som_lp[fi][ct][bi][2 + 2 * (k - 2) + 1] = std::log(std::max(kTinyP, p[k] * (1.0 - ps)));
        }
        const double ps6 = 2.0 * kPowHalf[6];
        som_lp[fi][ct][bi][10] = std::log(std::max(kTinyP, p_tail * ps6));
        som_lp[fi][ct][bi][11] = std::log(std::max(kTinyP, p_tail * (1.0 - ps6)));
    };
    auto fill_som_beta = [&](int fi, const std::array<double, kVafGrid>& lw) noexcept {
        for (int ct = 0; ct < 2; ++ct) {
            for (int bi = 0; bi < B; ++bi) {
                if (!bin_ok[ct][bi]) continue;
                const int n = bin_n[ct][bi];
                double p[6]{};
                double psum = 0.0;
                for (int k = 0; k < 6; ++k) {
                    double buf[kVafGrid];
                    for (int g = 0; g < kVafGrid; ++g) buf[g] = lw[g] + log_binom_pmf(k, n, kVafPts[g]);
                    p[k] = std::exp(std::max(kLogTiny, logsumexp_arr(buf, kVafGrid)));
                    psum += p[k];
                }
                double p_tail = (1.0 - psum > kTailSwitch) ? (1.0 - psum) : 0.0;
                if (1.0 - psum <= kTailSwitch) {
                    const int k_hi = std::min(n, 24);
                    double gbuf[kVafGrid];
                    for (int g = 0; g < kVafGrid; ++g) {
                        double kbuf[20];
                        int nb = 0;
                        for (int k = 6; k <= k_hi; ++k) kbuf[nb++] = log_binom_pmf(k, n, kVafPts[g]);
                        gbuf[g] = lw[g] + ((nb > 0) ? std::max(kLogTiny, logsumexp_arr(kbuf, nb)) : kLogTiny);
                    }
                    p_tail = std::exp(std::max(kLogTiny, logsumexp_arr(gbuf, kVafGrid)));
                }
                fill_som_from_p(fi, ct, bi, p, p_tail);
            }
        }
    };
    auto fill_som_pm = [&](int fi, double f) noexcept {
        for (int ct = 0; ct < 2; ++ct) {
            for (int bi = 0; bi < B; ++bi) {
                if (!bin_ok[ct][bi]) continue;
                const int n = bin_n[ct][bi];
                double p[6]{};
                double psum = 0.0;
                for (int k = 0; k < 6; ++k) {
                    p[k] = std::exp(log_binom_pmf(k, n, f));
                    psum += p[k];
                }
                double p_tail = (1.0 - psum > kTailSwitch) ? (1.0 - psum) : 0.0;
                if (1.0 - psum <= kTailSwitch) {
                    const int k_hi = std::min(n, 24);
                    double buf[20];
                    int nb = 0;
                    for (int k = 6; k <= k_hi; ++k) buf[nb++] = log_binom_pmf(k, n, f);
                    p_tail = (nb > 0) ? std::exp(std::max(kLogTiny, logsumexp_arr(buf, nb))) : 0.0;
                }
                fill_som_from_p(fi, ct, bi, p, p_tail);
            }
        }
    };
    fill_som_beta(0, make_vaf_logw(0.7, 1.4));
    for (int im = 0; im < kNumMu; ++im) {
        const double f = kVafMuGrid[static_cast<std::size_t>(kMuStart + im)];
        fill_som_beta(1 + 2 * im, make_vaf_logw(f * 6.0, (1.0 - f) * 6.0));
        fill_som_pm(2 + 2 * im, f);
    }
    for (int fi = 0; fi < kNumF; ++fi) {
        for (int c = c_begin; c < c_end; ++c) {
            const int ct = (c < 3) ? 0 : 1;
            double e1 = 0.0;
            for (int ai = 0; ai < n_act[c]; ++ai) {
                e1 += act_tot[c][ai] * std::exp(som_lp[fi][ct][act_bi[c][ai]][1]);
            }
            som_e1[fi][c] = e1;
        }
    }

    const double log_n = std::log(std::max(2.0, tot_all));
    const double log_n_f = std::log(static_cast<double>(kNumF));
    const double mu_lo = 2e-6, mu_hi = 1e-2;

    auto fill_bg_ind = [&](int n, double mu, double kap, double lbg_out[C]) noexcept {
        const double a = std::max(kTinyP, kap * mu);
        const double b = std::max(kTinyP, kap * (1.0 - mu));
        const double ab = a + b;
        const double lg_a = std::lgamma(a), lg_b = std::lgamma(b), lg_ab = std::lgamma(ab);
        // Exact 50/50 equal-weight symmetry mixture of shared-locus BB(n) and independent-strand BB(n1) x BB(n2).
        const double t3 = std::lgamma(static_cast<double>(n) + ab) - lg_ab;
        double ps[6];
        double s_sh = 0.0;
        for (int k = 0; k < 6; ++k) {
            ps[k] = std::exp(log_betabinom_pre(k, n, a, b, ab, lg_a, lg_b, lg_ab, t3));
            s_sh += ps[k];
        }
        const double ps_t = std::exp(log_tail_bb(n, a, b, s_sh));
        const int n1 = n / 2;
        const int n2 = n - n1;
        const double t3_1 = std::lgamma(static_cast<double>(n1) + ab) - lg_ab;
        const double t3_2 = (n2 == n1) ? t3_1 : (std::lgamma(static_cast<double>(n2) + ab) - lg_ab);
        double p1[6], p2[6];
        double s1 = 0.0, s2 = 0.0;
        for (int k = 0; k < 6; ++k) {
            p1[k] = std::exp(log_betabinom_pre(k, n1, a, b, ab, lg_a, lg_b, lg_ab, t3_1));
            s1 += p1[k];
            p2[k] = (n2 == n1) ? p1[k] : std::exp(log_betabinom_pre(k, n2, a, b, ab, lg_a, lg_b, lg_ab, t3_2));
            s2 += p2[k];
        }
        const double p1_t = std::exp(log_tail_bb(n1, a, b, s1));
        const double p2_t = (n2 == n1) ? p1_t : std::exp(log_tail_bb(n2, a, b, s2));
        const double p00 = p1[0] * p2[0];
        const double p01 = p1[1] * p2[0] + p1[0] * p2[1];
        lbg_out[0] = std::log(std::max(kTinyP, 0.5 * ps[0] + 0.5 * p00));
        lbg_out[1] = std::log(std::max(kTinyP, 0.5 * ps[1] + 0.5 * p01));
        double lt6 = p00 + p01;
        for (int k = 2; k < 6; ++k) {
            const double fs = 2.0 * kPowHalf[k];
            const double same = p1[k] * p2[0] + p1[0] * p2[k];
            double mix = 0.0;
            for (int j = 1; j < k; ++j) mix += p1[j] * p2[k - j];
            lbg_out[2 + 2 * (k - 2)] = std::log(std::max(kTinyP, 0.5 * (ps[k] * fs) + 0.5 * same));
            lbg_out[2 + 2 * (k - 2) + 1] = std::log(std::max(kTinyP, 0.5 * (ps[k] * (1.0 - fs)) + 0.5 * mix));
            lt6 += same + mix;
        }
        const double fs6 = 2.0 * kPowHalf[6];
        const double ind6_same = p1_t * p2[0] + p1[0] * p2_t;
        const double ind6_tot = std::max(ind6_same, 1.0 - lt6);
        const double ind6_mix = std::max(0.0, ind6_tot - ind6_same);
        lbg_out[10] = std::log(std::max(kTinyP, 0.5 * (ps_t * fs6) + 0.5 * ind6_same));
        lbg_out[11] = std::log(std::max(kTinyP, 0.5 * (ps_t * (1.0 - fs6)) + 0.5 * ind6_mix));
    };

    auto score_kap = [&](double kap, bool is_cross) noexcept -> double {
        double den_c[6]{};
        // Precompute background log-probs at base mu_c (pi_s = 0) once per (kap, class, active bin)!
        double lbg_base[6][B][C]{};
        double ll_pi0 = 0.0;
        for (int c = c_begin; c < c_end; ++c) {
            double d = 0.0;
            for (int ai = 0; ai < n_act[c]; ++ai) {
                const double dn = static_cast<double>(act_n[c][ai]);
                d += act_tot[c][ai] * dn * (kap / (kap + dn - 1.0));
            }
            den_c[c] = d;
            const double mu0 = std::clamp(std::max(0.5, c1_class[c]) / std::max(1.0, d), mu_lo, mu_hi);
            for (int ai = 0; ai < n_act[c]; ++ai) {
                const int bi = act_bi[c][ai];
                fill_bg_ind(act_n[c][ai], mu0, kap, lbg_base[c][ai]);
                for (int j = 0; j < C; ++j) {
                    const double cnt = hist[c][bi][j];
                    if (cnt > 0.0) ll_pi0 += cnt * lbg_base[c][ai][j];
                }
            }
        }
        auto eval_pi_s = [&](double pi_s) noexcept -> double {
            const double p0_w = std::max(1e-9, 1.0 - pi_s);
            const double lp0 = std::log(p0_w);
            const double lps = std::log(pi_s);
            double f_lls[kNumF]{};
            for (int fi = 0; fi < kNumF; ++fi) {
                double ll_f = 0.0;
                for (int c = c_begin; c < c_end; ++c) {
                    const int ct = (c < 3) ? 0 : 1;
                    const double c1_sub = pi_s * som_e1[fi][c];
                    const double mu_f = std::clamp(std::max(0.5, c1_class[c] - c1_sub) / std::max(1.0, p0_w * den_c[c]), mu_lo, mu_hi);
                    const bool recompute = (c1_sub > 1e-4 * std::max(1.0, c1_class[c]));
                    for (int ai = 0; ai < n_act[c]; ++ai) {
                        const int bi = act_bi[c][ai];
                        double lbg_tmp[C];
                        const double* lbg_p = lbg_base[c][ai];
                        if (recompute) {
                            fill_bg_ind(act_n[c][ai], mu_f, kap, lbg_tmp);
                            lbg_p = lbg_tmp;
                        }
                        for (int j = 0; j < C; ++j) {
                            const double cnt = hist[c][bi][j];
                            if (cnt > 0.0) ll_f += cnt * logsumexp2(lp0 + lbg_p[j], lps + som_lp[fi][ct][bi][j]);
                        }
                    }
                }
                f_lls[fi] = ll_f;
            }
            return (logsumexp_arr(f_lls, kNumF) - log_n_f) - 0.5 * log_n;
        };
        // Exact continuous 1D profile-MLE over log(pi_s) in [log(1e-10), log(1e-2)] + pi_s = 0 boundary
        double best_pi = ll_pi0;
        const double lpi_lo = std::log(1e-10), lpi_hi = std::log(1e-2);
        constexpr int kPiCoarse = 33;  // Coarse log-grid points before 16-step golden-section (converged: 65 identical)
        const double dlpi = (lpi_hi - lpi_lo) / static_cast<double>(kPiCoarse - 1);
        double best_lpi = lpi_lo, best_pos = kNegInf;
        for (int pi_i = 0; pi_i < kPiCoarse; ++pi_i) {
            const double lpi = lpi_lo + static_cast<double>(pi_i) * dlpi;
            const double vp = eval_pi_s(std::exp(lpi));
            if (vp > best_pos) { best_pos = vp; best_lpi = lpi; }
        }
        double ga = std::max(lpi_lo, best_lpi - dlpi), gb = std::min(lpi_hi, best_lpi + dlpi);
        const double inv_phi = 0.6180339887498949;
        double gc = gb - inv_phi * (gb - ga), gd = ga + inv_phi * (gb - ga);
        double fc = eval_pi_s(std::exp(gc)), fd = eval_pi_s(std::exp(gd));
        for (int it = 0; it < 16; ++it) {
            if (fc < fd) { ga = gc; gc = gd; fc = fd; gd = ga + inv_phi * (gb - ga); fd = eval_pi_s(std::exp(gd)); }
            else { gb = gd; gd = gc; fd = fc; gc = gb - inv_phi * (gb - ga); fc = eval_pi_s(std::exp(gc)); }
        }
        best_pos = std::max({best_pos, fc, fd, eval_pi_s(std::exp(0.5 * (ga + gb)))});
        if (best_pos > best_pi) best_pi = best_pos;
        if (is_cross) {
            const double zk = (std::log(kap) - lkn) / kRtbbPriorSigma;
            best_pi -= 0.5 * log_n + 0.5 * zk * zk;
        }
        return best_pi;
    };

    const double s_same = score_kap(kap_hi, false);
    double best_cross = kNegInf;
    double best_lk = lkn;
    constexpr int kKapSteps = 12;
    for (int ik = 0; ik < kKapSteps; ++ik) {
        const double lk = lk_lo + (lkn - lk_lo) * (static_cast<double>(ik) / static_cast<double>(kKapSteps));
        const double v = score_kap(std::exp(lk), true);
        if (v > best_cross) { best_cross = v; best_lk = lk; }
    }
    double sk = (lkn - lk_lo) / static_cast<double>(kKapSteps);
    for (int r = 0; r < 4; ++r) {
        for (int dk : {-1, 1}) {
            const double ck = std::clamp(best_lk + dk * sk, lk_lo, lkn - 1e-4);
            const double v = score_kap(std::exp(ck), true);
            if (v > best_cross) { best_cross = v; best_lk = ck; }
        }
        sk *= 0.5;
    }
    const double diff = best_cross - s_same;
    const double w_cross = (diff >= 0.0)
        ? (1.0 / (1.0 + std::exp(-diff)))
        : (std::exp(diff) / (1.0 + std::exp(diff)));
    const double lk_bma = (1.0 - w_cross) * lkn + w_cross * best_lk;
    return (kap_anchor >= kKappaBinomial * 0.5 && std::exp(lk_bma) >= kKappaSearchHi * 0.99) ? kKappaBinomial : std::clamp(std::exp(lk_bma), kKappaSearchLo, kap_hi);
}

// Reference-site counts by depth and by reads that show another base, for one tile of the target region.
struct NoiseTally {
    std::array<uint64_t, CalStats::kRtbbSnvBins> n_rtbb_sites{}, n_rtbb_dpsum{};
    std::array<std::array<uint64_t, 4>, CalStats::kRtbbSnvBins> n_rtbb_hist{};
    std::array<std::array<uint64_t, CalStats::kRtbbIndK>, CalStats::kRtbbSnvBins> t_rtbb_snv_hist{};
    NoiseTally() = default;
    explicit NoiseTally(const CalStats& c)
        : n_rtbb_sites(c.n_rtbb_sites), n_rtbb_dpsum(c.n_rtbb_dpsum), n_rtbb_hist(c.n_rtbb_hist), t_rtbb_snv_hist(c.t_rtbb_snv_hist) {}
    void add_since(const CalStats& now, const NoiseTally& before) {
        for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) {
            n_rtbb_sites[bi] += now.n_rtbb_sites[bi] - before.n_rtbb_sites[bi];
            n_rtbb_dpsum[bi] += now.n_rtbb_dpsum[bi] - before.n_rtbb_dpsum[bi];
            for (int k = 0; k < 4; ++k) n_rtbb_hist[bi][k] += now.n_rtbb_hist[bi][k] - before.n_rtbb_hist[bi][k];
            for (int k = 0; k < CalStats::kRtbbIndK; ++k) t_rtbb_snv_hist[bi][k] += now.t_rtbb_snv_hist[bi][k] - before.t_rtbb_snv_hist[bi][k];
        }
    }
};

// Overdispersion of substitution errors, tile by tile. Tiles share a law, log kappa_c ~ N(m, s^2), whose centre has the
// log-normal hyperprior and whose spread s is the one that makes all tiles together likeliest (type-II maximum
// likelihood). A tile's own counts move it from the centre as far as they carry information: where all tiles are alike
// s is 0 and they are pooled, and a noisy stretch keeps its own kappa however many clean tiles surround it.
inline constexpr int kKappaGrid = 65;  // Points on log kappa over [kKappaSearchLo, kKappaSearchHi]: a step of 0.25.
using KappaProfile = std::vector<double>;  // log likelihood at every point; empty where nothing was counted
inline double log_kappa_at(int j) noexcept {
    return std::log(kKappaSearchLo) + (std::log(kKappaSearchHi) - std::log(kKappaSearchLo)) * static_cast<double>(j) / static_cast<double>(kKappaGrid - 1);
}

// max over x of f(x, log kappa) at every point of the grid, by pattern search from the neighbouring point's maximum.
template <std::size_t D, class F>
inline KappaProfile profile_over_kappa(double lkap0, std::array<double, D> x0, const std::array<double, D>& lo, const std::array<double, D>& hi, F&& f) {
    KappaProfile out(kKappaGrid);
    const double cell = log_kappa_at(1) - log_kappa_at(0);
    const int j0 = std::clamp(static_cast<int>(std::lround((lkap0 - log_kappa_at(0)) / cell)), 0, kKappaGrid - 1);
    auto climb = [&](std::array<double, D>& x, int j) {
        double best = f(x, log_kappa_at(j));
        for (double step = 0.5; step > 0.01;) {
            bool moved = false;
            for (std::size_t d = 0; d < D; ++d) {
                for (double dir : {-1.0, 1.0}) {
                    std::array<double, D> y = x;
                    y[d] = std::clamp(x[d] + dir * step, lo[d], hi[d]);
                    const double v = f(y, log_kappa_at(j));
                    if (v > best) { best = v; x = y; moved = true; }
                }
            }
            if (!moved) step *= 0.5;
        }
        out[static_cast<std::size_t>(j)] = best;
    };
    climb(x0, j0);
    auto x = x0;
    for (int j = j0 + 1; j < kKappaGrid; ++j) climb(x, j);
    x = x0;
    for (int j = j0 - 1; j >= 0; --j) climb(x, j);
    return out;
}

struct DispersionFit {
    double typical = kRtbbPriorKappa;  // geometric mean over the sites counted
    std::vector<double> kappa;         // of every tile; the law's centre where nothing was counted
};
inline DispersionFit fit_dispersion(const std::vector<KappaProfile>& tile, const std::vector<double>& sites) {
    constexpr int J = kKappaGrid;
    const double cell = log_kappa_at(1) - log_kappa_at(0);
    std::vector<std::array<double, J>> like;  // relative to the likeliest point
    std::vector<int> row(tile.size(), -1);
    for (std::size_t c = 0; c < tile.size(); ++c) {
        if (tile[c].empty()) continue;
        row[c] = static_cast<int>(like.size());
        const double top = *std::max_element(tile[c].begin(), tile[c].end());
        std::array<double, J> l{};
        for (int j = 0; j < J; ++j) l[static_cast<std::size_t>(j)] = std::exp(tile[c][static_cast<std::size_t>(j)] - top);
        like.push_back(l);
    }
    const std::size_t n = like.size();
    std::array<double, J> prior{};
    for (int j = 0; j < J; ++j) {
        const double z = (log_kappa_at(j) - std::log(kRtbbPriorKappa)) / kRtbbPriorSigma;
        prior[static_cast<std::size_t>(j)] = -0.5 * z * z;
    }
    // For one spread: weight of every centre, and every tile's mean log kappa under it
    auto under = [&](double s, std::array<double, J>& w, std::vector<double>* mean) {
        for (int m = 0; m < J; ++m) {
            std::array<double, J> g{};
            double sg = 0.0;
            for (int j = 0; j < J; ++j) {
                const double z = (j - m) * cell;
                sg += g[static_cast<std::size_t>(j)] = (s > 0.0) ? std::exp(-0.5 * z * z / (s * s)) : (j == m ? 1.0 : 0.0);
            }
            double lw = prior[static_cast<std::size_t>(m)];
            for (std::size_t c = 0; c < n; ++c) {
                double z = 0.0, zk = 0.0;
                for (int j = 0; j < J; ++j) {
                    const double v = g[static_cast<std::size_t>(j)] * like[c][static_cast<std::size_t>(j)];
                    z += v;
                    zk += v * log_kappa_at(j);
                }
                lw += std::log(std::max(z / sg, 1e-300));
                if (mean) (*mean)[c * J + static_cast<std::size_t>(m)] = z > 0.0 ? zk / z : log_kappa_at(m);
            }
            w[static_cast<std::size_t>(m)] = lw;
        }
        const double all = logsumexp_arr(w.data(), J);
        for (double& x : w) x = std::exp(x - all);
        return all;
    };
    double best = kNegInf, spread = 0.0;
    std::array<double, J> w{};
    for (int k = 0; k < J / 2; ++k) {
        const double v = under(k * cell, w, nullptr);
        if (v > best) { best = v; spread = k * cell; }
    }
    std::vector<double> mean(n * J);
    under(spread, w, &mean);
    double centre = 0.0;
    for (int m = 0; m < J; ++m) centre += w[static_cast<std::size_t>(m)] * log_kappa_at(m);
    DispersionFit out;
    out.kappa.assign(tile.size(), std::exp(centre));
    double sum = 0.0, all = 0.0;
    for (std::size_t c = 0; c < tile.size(); ++c) {
        if (row[c] < 0) continue;
        double lk = 0.0;
        for (int m = 0; m < J; ++m) lk += w[static_cast<std::size_t>(m)] * mean[static_cast<std::size_t>(row[c]) * J + static_cast<std::size_t>(m)];
        out.kappa[c] = std::exp(lk);
        sum += sites[c] * lk;
        all += sites[c];
    }
    if (all > 0.0) out.typical = std::exp(sum / all);
    return out;
}

template <class Tally>
inline double rtbb_snv_dp_lo(const Tally& cs) {
    uint64_t tot_dp_all = 0;
    for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) tot_dp_all += cs.n_rtbb_dpsum[bi];
    double med_dp = 25.0;
    if (tot_dp_all > 0) {
        uint64_t acc = 0, half = (tot_dp_all + 1) / 2;
        for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) {
            acc += cs.n_rtbb_dpsum[bi];
            if (acc >= half && cs.n_rtbb_sites[bi] > 0) {
                med_dp = static_cast<double>(cs.n_rtbb_dpsum[bi]) / static_cast<double>(cs.n_rtbb_sites[bi]);
                break;
            }
        }
    }
    return std::min(25.0, std::max(8.0, 0.65 * med_dp));
}

inline ChannelModel fit_channel_model(const CalStats& st, const std::vector<CalStats>* cal_parts = nullptr, bool has_normal = true,
                                      const std::vector<NoiseTally>* noise_tiles = nullptr, std::vector<double>* tile_kappa = nullptr) {
    ChannelModel ch;
    ch.has_umi = (st.n_reads > 0 && st.n_reads_mi * 20 >= st.n_reads);
    ch.tumor_no_qual = (st.n_reads_seq > 0 && st.n_reads_no_qual == st.n_reads_seq);
    ch.normal_no_qual = (st.n_n_reads_seq > 0 && st.n_n_reads_no_qual == st.n_n_reads_seq);
    ch.tumor_est_dup_rate = (st.n_t_r1_prop > 0) ? (static_cast<double>(st.n_t_r1_dup_est) / static_cast<double>(st.n_t_r1_prop)) : 0.0;
    ch.normal_est_dup_rate = (st.n_n_r1_prop > 0) ? (static_cast<double>(st.n_n_r1_dup_est) / static_cast<double>(st.n_n_r1_prop)) : 0.0;
    constexpr double kDiagUnmarkedDupRate = 0.03;
    ch.tumor_unmarked_dups = (!ch.has_umi && st.n_t_fdup == 0 && st.n_t_r1_prop >= 1000 && ch.tumor_est_dup_rate >= kDiagUnmarkedDupRate);
    ch.normal_unmarked_dups = (!ch.has_umi && st.n_n_fdup == 0 && st.n_n_r1_prop >= 1000 && ch.normal_est_dup_rate >= kDiagUnmarkedDupRate);
    ch.cal_dup_pairs = st.n_dup_pairs;
    ch.cal_ss_mols = st.n_ss_mols;
    ch.cal_disc_pairs = st.dup_site_disc;
    ch.duplex_detected = ch.has_umi && (st.n_dup_pairs >= 20) && (st.n_dup_pairs * 20 >= st.n_dup_pairs + st.n_ss_mols);
    if (st.bg_ref_tot > 0) {
        ch.bg_f1r2 = static_cast<double>(st.bg_ref_f1r2 + 5) / static_cast<double>(st.bg_ref_tot + 10);
        ch.bg_fwd = static_cast<double>(st.bg_ref_fwd + 5) / static_cast<double>(st.bg_ref_tot + 10);
    }
    if (st.str_m_sites > 0 && st.str_sum_n > st.str_m_sites) {
        const double dm = static_cast<double>(st.str_m_sites);
        const double dn = static_cast<double>(st.str_sum_n);
        const double dx = static_cast<double>(st.str_sum_f);
        const double p_s = clamp_prob((dx + 10.0) / (dn + 20.0), 0.05);
        const double pq = p_s * (1.0 - p_s);
        const double s_obs = st.str_sum_f2_n - (dx / dn) * dx;
        const double denom = pq * (dn - dm);
        const double rho_raw = (s_obs - dm * pq) / std::max(1.0, denom);
        const double w_site = dm / (dm + 5.0);
        const double rho = w_site * std::max(0.0, rho_raw) + (1.0 - w_site) * 0.2;
        ch.str_prior_p = p_s;
        ch.str_prior_t = (rho > 0.2) ? std::max(0.05, (1.0 - rho) / rho) : 4.0;
    }
    if (st.end_m_sites > 0 && st.end_sum_n > st.end_m_sites) {
        const double dm = static_cast<double>(st.end_m_sites);
        const double dn = static_cast<double>(st.end_sum_n);
        constexpr double pe0[3] = {0.0625, 0.1125, 0.825};
        double pe[3] = {0.0625, 0.1125, 0.825};
        double sum_p2 = 0.0, s_obs = 0.0;
        for (int b = 0; b < 3; ++b) {
            const double pb_raw = static_cast<double>(st.end_sum_c[b]) / dn;
            pe[b] = clamp_prob((static_cast<double>(st.end_sum_c[b]) + 20.0 * pe0[b]) / (dn + 20.0), 0.01);
            sum_p2 += pb_raw * pb_raw;
            s_obs += st.end_sum_c2_n[b] - pb_raw * static_cast<double>(st.end_sum_c[b]);
        }
        const double psum = pe[0] + pe[1] + pe[2];
        for (int b = 0; b < 3; ++b) ch.end_prior_p[b] = pe[b] / psum;
        const double one_m_p2 = std::max(1e-6, 1.0 - sum_p2);
        const double rho_raw = (s_obs - dm * one_m_p2) / std::max(1.0, one_m_p2 * (dn - dm));
        const double w_site = dm / (dm + 5.0);
        const double rho_e = w_site * std::max(0.0, rho_raw) + (1.0 - w_site) * 0.2;
        ch.end_prior_t = (rho_e > 1e-6) ? std::max(0.05, (1.0 - rho_e) / rho_e) : 1e6;
    }

    // Exact 2-component (Right-Truncated Beta-Binomial + pi_germ * Bin(n, 0.5)) MAP on k=0..3
    // computed strictly on the matched normal (interior ed >= 12, unique rep_bin == 0, overlap-deduped),
    // so kappa_sub / kappa_n are 100% invariant to tumor LOH and purity, with no null-tail trimming.
    // Every tile of the region has its own kappa, drawn from the law that all tiles share (fit_dispersion).
    double kap_sub_hat = kRtbbPriorKappa;
    double kap_n_hat = kNormalKappaShare * kRtbbPriorKappa;
    const std::vector<NoiseTally> whole{NoiseTally(st)};
    const std::vector<NoiseTally>& tiles = noise_tiles ? *noise_tiles : whole;
    if (tile_kappa) tile_kappa->assign(tiles.size(), kap_sub_hat);
    auto settle_dispersion = [&](const std::vector<KappaProfile>& tile_ll, const std::vector<double>& tile_sites) {
        DispersionFit fit = fit_dispersion(tile_ll, tile_sites);
        kap_sub_hat = fit.typical;
        kap_n_hat = kNormalKappaShare * fit.typical;
        if (tile_kappa) *tile_kappa = std::move(fit.kappa);
    };
    if (!has_normal) {
        // Tumor-only 3-component (Right-Truncated Beta-Binomial + pi_g * Bin(n, 0.5) + pi_sh * BB(n, 0.8, 3.0))
        // over k=0..5, so somatic variants, paralog hotspots, and germline hets are absorbed without dragging
        // background sequencing/FFPE dispersion down.
        const double pi_g = ch.pi_germ_het / 3.0;
        const double lpg = std::log(pi_g);
        const double lkap0 = std::log(kRtbbPriorKappa);
        const double lmu0 = std::log(6e-5);
        const double lps0 = std::log(1e-5);
        const double lmu_lo = std::log(1e-9), lmu_hi = std::log(1e-2);
        const double lkap_lo = std::log(kKappaSearchLo), lkap_hi = std::log(kKappaSearchHi);
        const double lps_lo = std::log(1e-7), lps_hi = std::log(0.05);
        constexpr int K3 = CalStats::kRtbbIndK;

        struct WtRtbb3 {
            double hist[CalStats::kRtbbSnvBins][K3]{};
            double dpsum[CalStats::kRtbbSnvBins]{};
            double sites[CalStats::kRtbbSnvBins]{};
            int bin_n[CalStats::kRtbbSnvBins]{};
            double bin_lg[CalStats::kRtbbSnvBins][K3]{};
            double bin_lsh[CalStats::kRtbbSnvBins][K3]{};
            double tot_sites = 0.0;
            void finalize(double lpg_v) {
                tot_sites = 0.0;
                for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) {
                    tot_sites += sites[bi];
                    if (sites[bi] <= 0.0) { bin_n[bi] = 0; continue; }
                    int n = std::max(1, static_cast<int>(std::llround(dpsum[bi] / sites[bi])));
                    bin_n[bi] = n;
                    for (int k = 0; k < K3; ++k) {
                        bin_lg[bi][k] = lpg_v + log_binom_pmf(k, n, 0.5);
                        bin_lsh[bi][k] = log_betabinom(k, n, 0.8, 3.0);
                    }
                }
            }
        };

        auto from_cal3 = [&](const auto& cs) -> WtRtbb3 {
            WtRtbb3 w;
            const double dp_lo = rtbb_snv_dp_lo(cs);
            for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) {
                if (cs.n_rtbb_sites[bi] == 0) continue;
                double mb = static_cast<double>(cs.n_rtbb_dpsum[bi]) / static_cast<double>(cs.n_rtbb_sites[bi]);
                if (mb < dp_lo) continue;
                w.sites[bi] = static_cast<double>(cs.n_rtbb_sites[bi]);
                w.dpsum[bi] = static_cast<double>(cs.n_rtbb_dpsum[bi]);
                for (int k = 0; k < K3; ++k) w.hist[bi][k] = static_cast<double>(cs.t_rtbb_snv_hist[bi][k]);
            }
            w.finalize(lpg);
            return w;
        };

        auto eval_ll3 = [&](const WtRtbb3& w, double lmu, double lkap, double lps) -> double {
            const double mu = std::exp(lmu);
            const double kap = std::exp(lkap);
            const double ps = std::exp(lps);
            const double lp0 = std::log(std::max(1e-9, 1.0 - pi_g - ps));
            const double tiny = 1e-300;
            const double a_r = kap * mu, b_r = kap * (1.0 - mu);
            const double a = (std::isfinite(a_r) && a_r > tiny) ? a_r : tiny;
            const double b = (std::isfinite(b_r) && b_r > tiny) ? b_r : tiny;
            const double ab = a + b;
            const double lg_a = std::lgamma(a), lg_b = std::lgamma(b), lg_ab = std::lgamma(ab);
            const double z_k = (lkap - lkap0) / kRtbbPriorSigma;
            const double z_m = (lmu - lmu0) / 2.0;
            const double z_p = (lps - lps0) / 3.0;
            double ll = -0.5 * z_k * z_k - 0.5 * z_m * z_m - 0.5 * z_p * z_p;
            for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) {
                if (w.sites[bi] <= 0.0) continue;
                const int n = w.bin_n[bi];
                const double t3 = std::lgamma(static_cast<double>(n) + ab) - lg_ab;
                double lp[K3];
                for (int k = 0; k < K3; ++k) {
                    lp[k] = logsumexp2(logsumexp2(lp0 + log_betabinom_pre(k, n, a, b, ab, lg_a, lg_b, lg_ab, t3), w.bin_lg[bi][k]), lps + w.bin_lsh[bi][k]);
                }
                const double lz = logsumexp_arr(lp, K3);
                for (int k = 0; k < K3; ++k) {
                    if (w.hist[bi][k] > 0.0) ll += w.hist[bi][k] * (lp[k] - lz);
                }
            }
            return ll;
        };

        auto fit_3d = [&](const WtRtbb3& w, double& best_lmu, double& best_lkap, double& best_lps) {
            double best_ll = kNegInf;
            best_lmu = lmu0; best_lkap = lkap0; best_lps = lps0;
            double lbb_c[CalStats::kRtbbSnvBins][K3]{};
            const int n_im3 = std::max(24, static_cast<int>(std::ceil((lmu_hi - lmu_lo) / 0.45)));
            const int n_ik3 = std::max(24, static_cast<int>(std::ceil((lkap_hi - lkap_lo) / 0.45)));
            for (int im = 0; im <= n_im3; ++im) {
                const double lmu = lmu_lo + static_cast<double>(im) * ((lmu_hi - lmu_lo) / static_cast<double>(n_im3));
                for (int ik = 0; ik <= n_ik3; ++ik) {
                    const double lkap = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / static_cast<double>(n_ik3));
                    const double mu = std::exp(lmu), kap = std::exp(lkap);
                    const double tiny = 1e-300;
                    const double a = std::max(tiny, kap * mu), b = std::max(tiny, kap * (1.0 - mu));
                    const double ab = a + b, lg_a = std::lgamma(a), lg_b = std::lgamma(b), lg_ab = std::lgamma(ab);
                    for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) {
                        if (w.sites[bi] <= 0.0) continue;
                        const int n = w.bin_n[bi];
                        const double t3 = std::lgamma(static_cast<double>(n) + ab) - lg_ab;
                        for (int k = 0; k < K3; ++k) lbb_c[bi][k] = log_betabinom_pre(k, n, a, b, ab, lg_a, lg_b, lg_ab, t3);
                    }
                    const double zk = (lkap - lkap0) / kRtbbPriorSigma, zm = (lmu - lmu0) / 2.0;
                    const double p_km = -0.5 * zk * zk - 0.5 * zm * zm;
                    for (int ip = 0; ip <= 10; ++ip) {
                        const double lps = lps_lo + static_cast<double>(ip) * ((lps_hi - lps_lo) / 10.0);
                        const double ps = std::exp(lps), lp0 = std::log(std::max(1e-9, 1.0 - pi_g - ps));
                        const double zp = (lps - lps0) / 3.0;
                        double ll = p_km - 0.5 * zp * zp;
                        for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) {
                            if (w.sites[bi] <= 0.0) continue;
                            double lp[K3];
                            for (int k = 0; k < K3; ++k) lp[k] = logsumexp2(logsumexp2(lp0 + lbb_c[bi][k], w.bin_lg[bi][k]), lps + w.bin_lsh[bi][k]);
                            const double lz = logsumexp_arr(lp, K3);
                            for (int k = 0; k < K3; ++k) if (w.hist[bi][k] > 0.0) ll += w.hist[bi][k] * (lp[k] - lz);
                        }
                        if (ll > best_ll) { best_ll = ll; best_lmu = lmu; best_lkap = lkap; best_lps = lps; }
                    }
                }
            }
            double sm = (lmu_hi - lmu_lo) / static_cast<double>(n_im3);
            double sk = (lkap_hi - lkap_lo) / static_cast<double>(n_ik3);
            double sp = (lps_hi - lps_lo) / 10.0;
            for (int r = 0; r < 10; ++r) {
                for (int dm = -1; dm <= 1; ++dm) {
                    for (int dk = -1; dk <= 1; ++dk) {
                        for (int dp = -1; dp <= 1; ++dp) {
                            if (dm == 0 && dk == 0 && dp == 0) continue;
                            double cm = std::clamp(best_lmu + dm * sm, lmu_lo, lmu_hi);
                            double ck = std::clamp(best_lkap + dk * sk, lkap_lo, lkap_hi);
                            double cp = std::clamp(best_lps + dp * sp, lps_lo, lps_hi);
                            double v = eval_ll3(w, cm, ck, cp);
                            if (v > best_ll) { best_ll = v; best_lmu = cm; best_lkap = ck; best_lps = cp; }
                        }
                    }
                }
                sm *= 0.5; sk *= 0.5; sp *= 0.5;
            }
        };

        // Likelihood of one tile at every kappa of the grid, its own error rate and shared-site rate refitted at each.
        auto profile3 = [&](const WtRtbb3& w, double lmu_i, double lkap_i, double lps_i) {
            return profile_over_kappa(lkap_i, std::array<double, 2>{lmu_i, lps_i}, std::array<double, 2>{lmu_lo, lps_lo},
                                      std::array<double, 2>{lmu_hi, lps_hi}, [&](const std::array<double, 2>& x, double lkap) {
                const double z = (lkap - lkap0) / kRtbbPriorSigma;
                return eval_ll3(w, x[0], lkap, x[1]) + 0.5 * z * z;
            });
        };
        const WtRtbb3 pooled = from_cal3(st);
        if (pooled.tot_sites > 0.0) {
            double best_lmu = lmu0, best_lkap = lkap0, best_lps = lps0;
            fit_3d(pooled, best_lmu, best_lkap, best_lps);
            std::vector<KappaProfile> tile_ll;
            std::vector<double> tile_sites;
            for (const NoiseTally& tl : tiles) {
                const WtRtbb3 w = from_cal3(tl);
                tile_ll.push_back(w.tot_sites > 0.0 ? profile3(w, best_lmu, best_lkap, best_lps) : KappaProfile{});
                tile_sites.push_back(w.tot_sites);
            }
            settle_dispersion(tile_ll, tile_sites);
        }
    } else {
        const double pi_g = ch.pi_germ_het / 3.0;
        const double log_1mp = std::log1p(-pi_g);
        const double log_pg = std::log(pi_g);
        const double lkap0 = std::log(kRtbbPriorKappa);
        const double lmu0 = std::log(6e-5);
        const double lmu_lo = std::log(1e-9), lmu_hi = std::log(1e-2);
        const double lmu_glo = std::log(1e-8), lmu_ghi = std::log(5e-3);
        const double lkap_lo = std::log(kKappaSearchLo), lkap_hi = std::log(kKappaSearchHi);

        struct WtRtbb {
            double hist[CalStats::kRtbbSnvBins][4]{};
            double dpsum[CalStats::kRtbbSnvBins]{};
            double sites[CalStats::kRtbbSnvBins]{};
            int bin_n[CalStats::kRtbbSnvBins]{};
            double bin_lg[CalStats::kRtbbSnvBins][4]{};
            double tot_sites = 0.0;
            void finalize(double log_pg_v) {
                tot_sites = 0.0;
                for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) {
                    tot_sites += sites[bi];
                    if (sites[bi] <= 0.0) { bin_n[bi] = 0; continue; }
                    int n = static_cast<int>(std::llround(dpsum[bi] / sites[bi]));
                    bin_n[bi] = std::max(1, n);
                    for (int k = 0; k < 4; ++k) bin_lg[bi][k] = log_pg_v + log_binom_pmf(k, bin_n[bi], 0.5);
                }
            }
        };

        auto from_cal = [&](const auto& cs) -> WtRtbb {
            WtRtbb w;
            const double dp_lo = rtbb_snv_dp_lo(cs);
            for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) {
                if (cs.n_rtbb_sites[bi] == 0) continue;
                double mb = static_cast<double>(cs.n_rtbb_dpsum[bi]) / static_cast<double>(cs.n_rtbb_sites[bi]);
                if (mb < dp_lo) continue;
                w.sites[bi] = static_cast<double>(cs.n_rtbb_sites[bi]);
                w.dpsum[bi] = static_cast<double>(cs.n_rtbb_dpsum[bi]);
                for (int k = 0; k < 4; ++k) w.hist[bi][k] = static_cast<double>(cs.n_rtbb_hist[bi][k]);
            }
            w.finalize(log_pg);
            return w;
        };

        auto eval_ll = [&](const WtRtbb& w, double lmu, double lkap, double prior_w) -> double {
            double mu = std::exp(lmu);
            double kap = std::exp(lkap);
            const double tiny = 1e-300;
            double a_r = kap * mu;
            double b_r = kap * (1.0 - mu);
            double a = (std::isfinite(a_r) && a_r > tiny) ? a_r : tiny;
            double b = (std::isfinite(b_r) && b_r > tiny) ? b_r : tiny;
            double ab = a + b;
            double lg_a = std::lgamma(a);
            double lg_b = std::lgamma(b);
            double lg_ab = std::lgamma(ab);
            double z_k = (lkap - lkap0) / kRtbbPriorSigma;
            double z_m = (lmu - lmu0) / 2.0;
            double ll = prior_w * (-0.5 * z_k * z_k - 0.5 * z_m * z_m);
            for (int bi = 0; bi < CalStats::kRtbbSnvBins; ++bi) {
                if (w.sites[bi] <= 0.0) continue;
                int n = w.bin_n[bi];
                double t3 = std::lgamma(static_cast<double>(n) + ab) - lg_ab;
                double lp[4];
                for (int k = 0; k < 4; ++k) {
                    lp[k] = logsumexp2(log_1mp + log_betabinom_pre(k, n, a, b, ab, lg_a, lg_b, lg_ab, t3), w.bin_lg[bi][k]);
                }
                double lz = logsumexp_arr(lp, 4);
                for (int k = 0; k < 4; ++k) {
                    if (w.hist[bi][k] > 0.0) ll += w.hist[bi][k] * (lp[k] - lz);
                }
            }
            return ll;
        };

        auto fit_2d = [&](const WtRtbb& w, double& best_lmu, double& best_lkap) {
            double best_ll = kNegInf;
            best_lmu = std::log(5e-5);
            best_lkap = lkap0;
            const int n_im2 = std::max(48, static_cast<int>(std::ceil((lmu_ghi - lmu_glo) / 0.15)));
            const int n_ik2 = std::max(48, static_cast<int>(std::ceil((lkap_hi - lkap_lo) / 0.25)));
            for (int im = 0; im <= n_im2; ++im) {
                double lmu = lmu_glo + static_cast<double>(im) * ((lmu_ghi - lmu_glo) / static_cast<double>(n_im2));
                for (int ik = 0; ik <= n_ik2; ++ik) {
                    double lkap = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / static_cast<double>(n_ik2));
                    double v = eval_ll(w, lmu, lkap, 1.0);
                    if (v > best_ll) { best_ll = v; best_lmu = lmu; best_lkap = lkap; }
                }
            }
            double sm = (lmu_ghi - lmu_glo) / static_cast<double>(n_im2);
            double sk = (lkap_hi - lkap_lo) / static_cast<double>(n_ik2);
            for (int r = 0; r < 12; ++r) {
                for (int dm = -1; dm <= 1; ++dm) {
                    for (int dk = -1; dk <= 1; ++dk) {
                        if (dm == 0 && dk == 0) continue;
                        double cm = std::clamp(best_lmu + dm * sm, lmu_lo, lmu_hi);
                        double ck = std::clamp(best_lkap + dk * sk, lkap_lo, lkap_hi);
                        double v = eval_ll(w, cm, ck, 1.0);
                        if (v > best_ll) { best_ll = v; best_lmu = cm; best_lkap = ck; }
                    }
                }
                sm *= 0.5; sk *= 0.5;
            }
        };

        // Likelihood of one tile at every kappa of the grid, its own error rate refitted at each.
        auto profile2 = [&](const WtRtbb& w, double lmu_i, double lkap_i) {
            return profile_over_kappa(lkap_i, std::array<double, 1>{lmu_i}, std::array<double, 1>{lmu_lo}, std::array<double, 1>{lmu_hi},
                                      [&](const std::array<double, 1>& x, double lkap) {
                const double z = (lkap - lkap0) / kRtbbPriorSigma;
                return eval_ll(w, x[0], lkap, 1.0) + 0.5 * z * z;
            });
        };
        const WtRtbb pooled = from_cal(st);
        if (pooled.tot_sites > 0.0) {
            double best_lmu = lmu0, best_lkap = lkap0;
            fit_2d(pooled, best_lmu, best_lkap);
            std::vector<KappaProfile> tile_ll;
            std::vector<double> tile_sites;
            for (const NoiseTally& tl : tiles) {
                const WtRtbb w = from_cal(tl);
                tile_ll.push_back(w.tot_sites > 0.0 ? profile2(w, best_lmu, best_lkap) : KappaProfile{});
                tile_sites.push_back(w.tot_sites);
            }
            settle_dispersion(tile_ll, tile_sites);
        }
    }

    // Normal-masked 2D orientation-resolved tumor-channel dispersion per pyrimidine class.
    // Skipped for UMI BAMs (which collapse PCR families by MI in Pass 1) and tumor-only runs.
    if (!ch.has_umi && has_normal) {
        double w_hist[6][CalStats::kRtbbTumorBins][CalStats::kRtbbTumorCells]{};
        double w_dp[2][CalStats::kRtbbTumorBins]{};
        double w_st[2][CalStats::kRtbbTumorBins]{};
        bool have_tum = false;
        if (cal_parts) {
            const double log_pg_t = -25.0;
            struct TumChunkSlice {
                std::size_t idx = 0;
                double hist4[CalStats::kRtbbTumorBins][4]{};
                double dpsum[CalStats::kRtbbTumorBins]{};
                double sites[CalStats::kRtbbTumorBins]{};
                int bin_n[CalStats::kRtbbTumorBins]{};
                double tot_sites = 0.0;
            };
            std::vector<TumChunkSlice> tc;
            for (std::size_t ci = 0; ci < cal_parts->size(); ++ci) {
                const auto& cp = (*cal_parts)[ci];
                uint64_t cs = 0;
                for (int bi = 0; bi < CalStats::kRtbbTumorBins; ++bi) cs += cp.t_rtbb_sites[0][bi] + cp.t_rtbb_sites[1][bi];
                if (cs < kMinCalChunkSites) continue;
                TumChunkSlice sl;
                sl.idx = ci;
                for (int bi = 0; bi < CalStats::kRtbbTumorBins; ++bi) {
                    const uint64_t st_bi = cp.t_rtbb_sites[0][bi] + cp.t_rtbb_sites[1][bi];
                    const uint64_t dp_bi = cp.t_rtbb_dpsum[0][bi] + cp.t_rtbb_dpsum[1][bi];
                    sl.sites[bi] = static_cast<double>(st_bi);
                    sl.dpsum[bi] = static_cast<double>(dp_bi);
                    sl.tot_sites += sl.sites[bi];
                    sl.bin_n[bi] = (st_bi > 0) ? std::max(1, static_cast<int>(std::llround(sl.dpsum[bi] / sl.sites[bi]))) : 0;
                    for (int pc = 0; pc < 6; ++pc) {
                        sl.hist4[bi][0] += static_cast<double>(cp.t_rtbb_hist[pc][bi][0]);
                        sl.hist4[bi][1] += static_cast<double>(cp.t_rtbb_hist[pc][bi][1]);
                        sl.hist4[bi][2] += static_cast<double>(cp.t_rtbb_hist[pc][bi][2] + cp.t_rtbb_hist[pc][bi][3]);
                        sl.hist4[bi][3] += static_cast<double>(cp.t_rtbb_hist[pc][bi][4] + cp.t_rtbb_hist[pc][bi][5]);
                    }
                }
                tc.push_back(sl);
            }
            if (tc.size() >= 3) {
                const double lkap0 = std::log(std::clamp(kap_sub_hat, kKappaSearchLo, kKappaSearchHi));
                const double lmu0 = std::log(6e-5);
                const double lmu_lo = std::log(1e-9), lmu_hi = std::log(1e-2);
                const double lkap_lo = std::log(kKappaSearchLo), lkap_hi = std::log(kKappaSearchHi);
                auto eval_t = [&](const TumChunkSlice& s, double lmu, double lkap) -> double {
                    const double mu = std::exp(lmu), kap = std::exp(lkap);
                    const double a = std::max(1e-300, kap * mu), b = std::max(1e-300, kap * (1.0 - mu));
                    const double ab = a + b, lga = std::lgamma(a), lgb = std::lgamma(b), lgab = std::lgamma(ab);
                    const double zk = (lkap - lkap0) / kRtbbPriorSigma, zm = (lmu - lmu0) / 2.0;
                    double ll = -0.5 * zk * zk - 0.5 * zm * zm;
                    for (int bi = 0; bi < CalStats::kRtbbTumorBins; ++bi) {
                        if (s.sites[bi] <= 0.0) continue;
                        const int n = s.bin_n[bi];
                        const double t3 = std::lgamma(static_cast<double>(n) + ab) - lgab;
                        double lp[4];
                        for (int k = 0; k < 4; ++k) lp[k] = logsumexp2(log_betabinom_pre(k, n, a, b, ab, lga, lgb, lgab, t3), log_pg_t);
                        const double lz = logsumexp_arr(lp, 4);
                        for (int k = 0; k < 4; ++k) if (s.hist4[bi][k] > 0.0) ll += s.hist4[bi][k] * (lp[k] - lz);
                    }
                    return ll;
                };
                auto fit_t2d = [&](const TumChunkSlice& s, double& bm, double& bk) {
                    double bv = kNegInf; bm = lmu0; bk = lkap0;
                    const int n_imt = std::max(24, static_cast<int>(std::ceil((lmu_hi - lmu_lo) / 0.40)));
                    const int n_ikt = std::max(24, static_cast<int>(std::ceil((lkap_hi - lkap_lo) / 0.50)));
                    for (int im = 0; im <= n_imt; ++im) {
                        const double lm = lmu_lo + static_cast<double>(im) * ((lmu_hi - lmu_lo) / static_cast<double>(n_imt));
                        for (int ik = 0; ik <= n_ikt; ++ik) {
                            const double lk = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / static_cast<double>(n_ikt));
                            const double v = eval_t(s, lm, lk);
                            if (v > bv) { bv = v; bm = lm; bk = lk; }
                        }
                    }
                    double sm = (lmu_hi - lmu_lo) / static_cast<double>(n_imt);
                    double sk = (lkap_hi - lkap_lo) / static_cast<double>(n_ikt);
                    for (int r = 0; r < 10; ++r) {
                        for (int dm = -1; dm <= 1; ++dm) for (int dk = -1; dk <= 1; ++dk) {
                            if (dm == 0 && dk == 0) continue;
                            const double cm = std::clamp(bm + dm * sm, lmu_lo, lmu_hi);
                            const double ck = std::clamp(bk + dk * sk, lkap_lo, lkap_hi);
                            const double v = eval_t(s, cm, ck);
                            if (v > bv) { bv = v; bm = cm; bk = ck; }
                        }
                        sm *= 0.5; sk *= 0.5;
                    }
                };
                auto fit_tmu = [&](const TumChunkSlice& s, double lm_i, double lk) -> double {
                    double bm = std::clamp(lm_i, lmu_lo, lmu_hi), bv = eval_t(s, bm, lk), step = 0.25;
                    for (int r = 0; r < 7; ++r) {
                        for (int d : {-1, 1}) {
                            const double cm = std::clamp(bm + d * step, lmu_lo, lmu_hi);
                            const double cv = eval_t(s, cm, lk);
                            if (cv > bv) { bv = cv; bm = cm; }
                        }
                        step *= 0.5;
                    }
                    return bm;
                };
                auto t_dev = [&](const TumChunkSlice& s, double lm, double lk) -> double {
                    const double mu = std::exp(lm), kap = std::exp(lk), a = kap * mu, b = kap * (1.0 - mu);
                    double obs[4]{}, exp_c[4]{};
                    for (int bi = 0; bi < CalStats::kRtbbTumorBins; ++bi) {
                        if (s.sites[bi] <= 0.0) continue;
                        const double m_bi = s.hist4[bi][0] + s.hist4[bi][1] + s.hist4[bi][2] + s.hist4[bi][3];
                        if (m_bi <= 0.0) continue;
                        double lp[4];
                        for (int k = 0; k < 4; ++k) lp[k] = logsumexp2(log_betabinom(k, s.bin_n[bi], a, b), log_pg_t);
                        const double lz = logsumexp_arr(lp, 4);
                        for (int k = 0; k < 4; ++k) { obs[k] += s.hist4[bi][k]; exp_c[k] += m_bi * std::exp(lp[k] - lz); }
                    }
                    double dev = 0.0;
                    for (int k = 0; k < 4; ++k) if (obs[k] > 0.0) dev += 2.0 * obs[k] * std::log(obs[k] / std::max(exp_c[k], 1e-12));
                    return std::max(0.0, dev);
                };
                const std::size_t nt = tc.size();
                std::vector<double> c_lm(nt), c_lk(nt), wts(nt, 1.0);
                std::vector<std::pair<double, double>> kw(nt);
                double tw = 0.0;
                for (std::size_t i = 0; i < nt; ++i) {
                    fit_t2d(tc[i], c_lm[i], c_lk[i]);
                    kw[i] = {c_lk[i], tc[i].tot_sites};
                    tw += tc[i].tot_sites;
                }
                std::sort(kw.begin(), kw.end());
                double acc = 0.0, cur_lk = kw[nt / 2].first;
                for (const auto& kv : kw) { acc += kv.second; if (acc >= 0.5 * tw) { cur_lk = kv.first; break; } }
                for (int it = 0; it < 8; ++it) {
                    TumChunkSlice pool;
                    for (std::size_t i = 0; i < nt; ++i) {
                        const double lmi = fit_tmu(tc[i], c_lm[i], cur_lk);
                        const double dev = t_dev(tc[i], lmi, cur_lk);
                        wts[i] = std::min(1.0, (kRtbbChunkDf + 2.0) / (kRtbbChunkDf + dev));
                        for (int bi = 0; bi < CalStats::kRtbbTumorBins; ++bi) {
                            pool.sites[bi] += wts[i] * tc[i].sites[bi];
                            pool.dpsum[bi] += wts[i] * tc[i].dpsum[bi];
                            for (int k = 0; k < 4; ++k) pool.hist4[bi][k] += wts[i] * tc[i].hist4[bi][k];
                        }
                    }
                    for (int bi = 0; bi < CalStats::kRtbbTumorBins; ++bi) {
                        pool.tot_sites += pool.sites[bi];
                        pool.bin_n[bi] = (pool.sites[bi] > 0.0) ? std::max(1, static_cast<int>(std::llround(pool.dpsum[bi] / pool.sites[bi]))) : 0;
                    }
                    if (pool.tot_sites <= 0.0) break;
                    double nlm = lmu0, nlk = cur_lk;
                    fit_t2d(pool, nlm, nlk);
                    const double diff = std::abs(nlk - cur_lk);
                    cur_lk = nlk;
                    if (diff < 1e-3) break;
                }
                for (std::size_t i = 0; i < nt; ++i) {
                    const double wc = wts[i];
                    const auto& cp = (*cal_parts)[tc[i].idx];
                    for (int bi = 0; bi < CalStats::kRtbbTumorBins; ++bi) {
                        for (int ct = 0; ct < 2; ++ct) {
                            w_dp[ct][bi] += wc * static_cast<double>(cp.t_rtbb_dpsum[ct][bi]);
                            w_st[ct][bi] += wc * static_cast<double>(cp.t_rtbb_sites[ct][bi]);
                        }
                        for (int pc = 0; pc < 6; ++pc) {
                            for (int j = 0; j < CalStats::kRtbbTumorCells; ++j) {
                                w_hist[pc][bi][j] += wc * static_cast<double>(cp.t_rtbb_hist[pc][bi][j]);
                            }
                        }
                    }
                }
                have_tum = true;
            }
        }
        if (!have_tum) {
            uint64_t ts = 0;
            for (int bi = 0; bi < CalStats::kRtbbTumorBins; ++bi) ts += st.t_rtbb_sites[0][bi] + st.t_rtbb_sites[1][bi];
            if (ts >= kMinCalChunkSites) {
                for (int bi = 0; bi < CalStats::kRtbbTumorBins; ++bi) {
                    for (int ct = 0; ct < 2; ++ct) {
                        w_dp[ct][bi] = static_cast<double>(st.t_rtbb_dpsum[ct][bi]);
                        w_st[ct][bi] = static_cast<double>(st.t_rtbb_sites[ct][bi]);
                    }
                    for (int pc = 0; pc < 6; ++pc) {
                        for (int j = 0; j < CalStats::kRtbbTumorCells; ++j) {
                            w_hist[pc][bi][j] = static_cast<double>(st.t_rtbb_hist[pc][bi][j]);
                        }
                    }
                }
                have_tum = true;
            }
        }
        if (have_tum) {
            int bin_n[2][CalStats::kRtbbTumorBins]{};
            bool bin_ok[2][CalStats::kRtbbTumorBins]{};
            for (int ct = 0; ct < 2; ++ct) {
                for (int bi = 0; bi < CalStats::kRtbbTumorBins; ++bi) {
                    if (w_st[ct][bi] <= 0.0) continue;
                    bin_n[ct][bi] = std::max(1, static_cast<int>(std::llround(w_dp[ct][bi] / w_st[ct][bi])));
                    bin_ok[ct][bi] = true;
                }
            }
            const double kap_pool = fit_rtbb_tumor_2d_bma(w_hist, bin_n, bin_ok, 0, 6, kap_sub_hat);
            ch.kappa_sub_tumor.fill(kap_pool);
        }
    }

    // Per-substitution orientation-resolved error rates & Beta-Binomial overdispersion
    for (int r = 0; r < 4; ++r) {
        double d1 = static_cast<double>(st.ref_f1r2[r]);
        double d2 = static_cast<double>(st.ref_f2r1[r]);
        double dn = static_cast<double>(st.n_ref_tot[r]);
        for (int a = 0; a < 4; ++a) {
            if (a == r) continue;
            int si = sub_idx(r, a);
            double e1 = (static_cast<double>(st.err_f1r2[si]) + 1.0) / (d1 + 10000.0);
            double e2 = (static_cast<double>(st.err_f2r1[si]) + 1.0) / (d2 + 10000.0);
            ch.eps_f1r2[si] = std::clamp(e1, 2.5e-5, 0.08);
            ch.eps_f2r1[si] = std::clamp(e2, 2.5e-5, 0.08);

            double en = (dn > 100.0)
                ? (static_cast<double>(st.n_err_tot[si]) + 1.0) / (dn + 10000.0)
                : 0.5 * (ch.eps_f1r2[si] + ch.eps_f2r1[si]);
            ch.eps_n[si] = std::clamp(en, 1.0e-4, 0.08);

            ch.kappa_sub[si] = kap_sub_hat;
            ch.kappa_n[si] = kap_n_hat;

            // Continuous orientation-damage prior boost (captures FFPE C>T/G>A and 8-oxoG G>T/C>A automatically)
            double min_e = std::min(ch.eps_f1r2[si], ch.eps_f2r1[si]);
            double ratio1 = ch.eps_f1r2[si] / std::max(min_e, 1e-4);
            double ratio2 = ch.eps_f2r1[si] / std::max(min_e, 1e-4);
            double exc1 = std::max(0.0, ch.eps_f1r2[si] - min_e);
            double exc2 = std::max(0.0, ch.eps_f2r1[si] - min_e);
            double base_lp = std::log(ch.pi_art_base);
            double boost1 = (d1 > 5000.0 && d2 > 5000.0)
                ? std::clamp(3.0 * std::log(std::max(1.0, ratio1)) + 1.5 * std::max(0.0, std::log10(std::max(1e-4, exc1) / 2e-4)), 0.0, 7.0)
                : 0.0;
            double boost2 = (d1 > 5000.0 && d2 > 5000.0)
                ? std::clamp(3.0 * std::log(std::max(1.0, ratio2)) + 1.5 * std::max(0.0, std::log10(std::max(1e-4, exc2) / 2e-4)), 0.0, 7.0)
                : 0.0;
            ch.log_prior_orient_f1r2[si] = base_lp + boost1;
            ch.log_prior_orient_f2r1[si] = base_lp + boost2;
        }
    }

    // Empirical read-end (0:0..3, 1:4..11, 2:>=12) error multipliers at q_eff >= 30 (monotone, shrunk toward {3.0, 1.4, 1.0})
    {
        const double int_tot = static_cast<double>(st.ed_tot[2]);
        const double int_err = static_cast<double>(st.ed_err[2]);
        const double base_r = (int_tot > 10000.0) ? std::max(3e-5, (int_err + 1.5) / (int_tot + 10000.0)) : 2e-4;
        const double ps_ed = 100000.0;
        double r0 = (static_cast<double>(st.ed_err[0]) + ps_ed * base_r * 3.0) / (static_cast<double>(st.ed_tot[0]) + ps_ed);
        double r1 = (static_cast<double>(st.ed_err[1]) + ps_ed * base_r * 1.4) / (static_cast<double>(st.ed_tot[1]) + ps_ed);
        double m1 = std::clamp(r1 / base_r, 1.0, 20.0);
        double m0 = std::clamp(r0 / base_r, m1, 20.0);
        ch.end_err_mult = {m0, m1, 1.0};
    }

    // Empirical interior q_eff-tier multipliers (30..34, 35..39, >=40) relative to pooled interior q_eff >= 30 mean,
    // plus empirical per-alt error rate for q_eff in 20..29.
    {
        const double q3_tot = static_cast<double>(st.bq_tot[1] + st.bq_tot[2] + st.bq_tot[3]);
        const double q3_err = static_cast<double>(st.bq_err[1] + st.bq_err[2] + st.bq_err[3]);
        const double base_q3 = (q3_tot > 10000.0) ? std::max(3e-5, (q3_err + 1.5) / (q3_tot + 10000.0)) : 2e-4;
        const double ps_bq = 100000.0;
        const double prior_m[3] = {2.5, 1.0, 0.6};
        double mults[3] = {1.0, 1.0, 1.0};
        for (int b = 0; b < 3; ++b) {
            double rb = (static_cast<double>(st.bq_err[b + 1]) + ps_bq * base_q3 * prior_m[b])
                      / (static_cast<double>(st.bq_tot[b + 1]) + ps_bq);
            mults[b] = std::clamp(rb / base_q3, 0.30, 25.0);
        }
        // Enforce monotone non-increasing error with higher base quality
        mults[1] = std::max(mults[1], mults[2]);
        mults[0] = std::max(mults[0], mults[1]);
        ch.bq_err_mult = {mults[0], mults[1], mults[2]};

        const double ps_q20 = 50000.0;
        double r20_tot = (static_cast<double>(st.bq_err[0]) + ps_q20 * 0.012)
                       / (static_cast<double>(st.bq_tot[0]) + ps_q20);
        ch.eps_q20 = std::clamp(r20_tot / 3.0, 2e-4, 0.05);
    }

    // Tandem-repeat-stratified SNV & indel calibration (0=unique, 1=mild, 2=moderate, 3=long STR/homopolymer)
    double base_snv_e = (st.rep_snv_tot[0] > 1000)
        ? std::max(2e-4, static_cast<double>(st.rep_snv_err[0] + 10) / static_cast<double>(st.rep_snv_tot[0] + 20000))
        : 6e-4;
    const double snv_m0[4] = {1.0, 2.0, 8.0, 25.0};
    // Conservative log-normal hyperprior centers for normal-only RT-BB MAP dispersion fitting.
    const double snv_k0[4] = {2500.0, 800.0, 60.0, 15.0};
    const double ind_p0_i[4] = {1.0e-5, 5.0e-5, 5.0e-4, 5.0e-3};
    const double ind_p0_d[4] = {1.2e-5, 6.0e-5, 6.0e-4, 6.0e-3};
    const double ind_k0_i[4] = {600.0, 140.0, 18.0, 5.0};
    const double ind_k0_d[4] = {550.0, 120.0, 16.0, 4.5};
    const double pseudo_rep[4] = {20000.0, 5000.0, 1500.0, 500.0};
    // Empirical indel Q30 error-rate floor (matched normal keeps a higher floor against single-read noise).
    constexpr double kIndelEpsFloor = 2.0e-6; // Empirical Q30 indel error floor (ablation: 1e-6/2e-6/5e-6).
    constexpr double kIndelEpsNormalFloor = 5.0e-5; // Matched-normal floor buffering single-read noise.
    const double pi_g_snv = ch.pi_germ_het / 3.0;
    const double pi_g_indel = 0.08 * ch.pi_germ_het;
    for (int h = 0; h < 4; ++h) {
        double stot = static_cast<double>(st.rep_snv_tot[h]);
        double ps = pseudo_rep[h];
        double er = (static_cast<double>(st.rep_snv_err[h]) + ps * base_snv_e * snv_m0[h]) / (stot + ps);
        ch.rep_snv_mult[h] = (h == 0) ? 1.0 : std::clamp(std::max(snv_m0[h] * 0.6, er / base_snv_e), 1.0, 80.0);
        if (h == 0 || h == 3) {
            // Bin 0 is covered by kappa_sub; bin 3 retains its conservative STR dispersion (15.0).
            ch.rep_snv_kappa[h] = (h == 0 && !has_normal) ? kap_sub_hat : snv_k0[h];
        } else if (!has_normal) {
            auto fr = fit_rtbb3_map<CalStats::kRtbbBins>(
                st.t_rtbb_rsnv_hist[h - 1], st.n_rtbb_rsnv_dpsum[h - 1], st.n_rtbb_rsnv_sites[h - 1],
                pi_g_snv, base_snv_e * snv_m0[h] / 3.0, snv_k0[h], 1.0e-6, 0.25, 2.0, 40000.0, 1.0, 2.0);
            ch.rep_snv_kappa[h] = fr.kappa;
        } else {
            auto [mu_s, k_s] = fit_rtbb_map<CalStats::kRtbbBins>(
                st.n_rtbb_rsnv_hist[h - 1], st.n_rtbb_rsnv_dpsum[h - 1], st.n_rtbb_rsnv_sites[h - 1],
                pi_g_snv, base_snv_e * snv_m0[h] / 3.0, snv_k0[h], 1.0e-6, 0.25, 2.0, 40000.0, 1.0, 2.0);
            (void)mu_s;
            ch.rep_snv_kappa[h] = k_s;
        }

        double dt = static_cast<double>(st.hp_tot[h]);
        double ei = (static_cast<double>(st.hp_ins[h]) + ps * ind_p0_i[h]) / (dt + ps);
        double ed = (static_cast<double>(st.hp_del[h]) + ps * ind_p0_d[h]) / (dt + ps);
        double ei_l = (static_cast<double>(st.hp_ins_long[h]) + ps * ind_p0_i[h]) / (dt + ps);
        double ed_l = (static_cast<double>(st.hp_del_long[h]) + ps * ind_p0_d[h]) / (dt + ps);
        ch.eps_ins[h] = std::clamp(ei, kIndelEpsFloor, 0.25);
        ch.eps_del[h] = std::clamp(ed, kIndelEpsFloor, 0.30);
        ch.eps_ins_long[h] = std::clamp(ei_l, kIndelEpsFloor, 0.25);
        ch.eps_del_long[h] = std::clamp(ed_l, kIndelEpsFloor, 0.30);
        double dn = static_cast<double>(st.n_hp_tot[h]);
        ch.eps_ins_n[h] = (dn > 100.0)
            ? std::clamp((static_cast<double>(st.n_hp_ins[h]) + ps * ind_p0_i[h]) / (dn + ps), kIndelEpsNormalFloor, 0.25)
            : std::max(kIndelEpsNormalFloor, ch.eps_ins[h]);
        ch.eps_del_n[h] = (dn > 100.0)
            ? std::clamp((static_cast<double>(st.n_hp_del[h]) + ps * ind_p0_d[h]) / (dn + ps), kIndelEpsNormalFloor, 0.30)
            : std::max(kIndelEpsNormalFloor, ch.eps_del[h]);
        auto fi = fit_rtbb3_map<CalStats::kRtbbBins>(
            st.n_rtbb_ins_hist[h], st.n_rtbb_ind_dpsum[h], st.n_rtbb_ind_sites[h],
            pi_g_indel, ind_p0_i[h], ind_k0_i[h], 1.0e-7, 0.25, 0.5, 40000.0, 1.5, 2.5);
        auto fd = fit_rtbb3_map<CalStats::kRtbbBins>(
            st.n_rtbb_del_hist[h], st.n_rtbb_ind_dpsum[h], st.n_rtbb_ind_sites[h],
            pi_g_indel, ind_p0_d[h], ind_k0_d[h], 1.0e-7, 0.25, 0.5, 40000.0, 1.5, 2.5);
        ch.kappa_ins[h] = fi.kappa;
        ch.kappa_del[h] = fd.kappa;
    }
    // Site-count-weighted PAVA isotonic projection across repeat bins 0..3 (non-decreasing error, non-increasing kappa).
    {
        auto pava_inc = [](std::array<double, 4>& v, const std::array<double, 4>& w) {
            double bv[4], bw[4]; int bl[4], br[4], nb = 0;
            for (int i = 0; i < 4; ++i) {
                bv[nb] = v[i]; bw[nb] = std::max(1.0, w[i]); bl[nb] = i; br[nb] = i; ++nb;
                while (nb >= 2 && bv[nb - 2] > bv[nb - 1]) {
                    double nw = bw[nb - 2] + bw[nb - 1];
                    bv[nb - 2] = (bv[nb - 2] * bw[nb - 2] + bv[nb - 1] * bw[nb - 1]) / nw;
                    bw[nb - 2] = nw; br[nb - 2] = br[nb - 1]; --nb;
                }
            }
            for (int b = 0; b < nb; ++b) for (int i = bl[b]; i <= br[b]; ++i) v[i] = bv[b];
        };
        std::array<double, 4> w_t{}, w_n{};
        for (int h = 0; h < 4; ++h) {
            w_t[h] = static_cast<double>(st.hp_tot[h]) + pseudo_rep[h];
            uint64_t ns = 0; for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) ns += st.n_rtbb_ind_sites[h][bi];
            w_n[h] = static_cast<double>(ns) + 100.0;
        }
        pava_inc(ch.eps_ins, w_t);
        pava_inc(ch.eps_del, w_t);
        pava_inc(ch.eps_ins_long, w_t);
        pava_inc(ch.eps_del_long, w_t);
        std::array<double, 4> nlk_i{}, nlk_d{};
        for (int h = 0; h < 4; ++h) { nlk_i[h] = -std::log(ch.kappa_ins[h]); nlk_d[h] = -std::log(ch.kappa_del[h]); }
        pava_inc(nlk_i, w_n);
        pava_inc(nlk_d, w_n);
        for (int h = 0; h < 4; ++h) { ch.kappa_ins[h] = std::exp(-nlk_i[h]); ch.kappa_del[h] = std::exp(-nlk_d[h]); }
    }
    // Empirical paired-end insert-size median and MAD-based sigma (normal preferred, else tumor).
    {
        uint64_t n_tot_is = 0, t_tot_is = 0;
        for (int i = 0; i < CalStats::kIsizeBins; ++i) {
            n_tot_is += st.n_isize_hist[i];
            t_tot_is += st.t_isize_hist[i];
        }
        const auto& ih = (n_tot_is >= 200) ? st.n_isize_hist : st.t_isize_hist;
        const uint64_t itot = (n_tot_is >= 200) ? n_tot_is : t_tot_is;
        if (itot >= 50) {
            uint64_t half = itot / 2, acc = 0;
            double med = 350.0;
            for (int i = 0; i < CalStats::kIsizeBins; ++i) {
                acc += ih[i];
                if (acc > half) { med = (i + 0.5) * CalStats::kIsizeBinWidth; break; }
            }
            std::array<uint32_t, CalStats::kIsizeBins> dev_h{};
            for (int i = 0; i < CalStats::kIsizeBins; ++i) {
                if (!ih[i]) continue;
                double x = (i + 0.5) * CalStats::kIsizeBinWidth;
                int db = std::clamp(static_cast<int>(std::abs(x - med) / CalStats::kIsizeBinWidth), 0, CalStats::kIsizeBins - 1);
                dev_h[static_cast<size_t>(db)] += ih[i];
            }
            acc = 0;
            double mad = 50.0;
            for (int i = 0; i < CalStats::kIsizeBins; ++i) {
                acc += dev_h[i];
                if (acc > half) { mad = (i + 0.5) * CalStats::kIsizeBinWidth; break; }
            }
            ch.isize_median = std::clamp(med, 80.0, 1500.0); // Physical paired-end short-read fragment span (bp).
            ch.isize_sigma = std::clamp(1.4826 * mad, 15.0, 400.0); // Robust Gaussian-equivalent MAD spread (bp).
        }
    }

    // Duplex / single-strand empirical error rate calibration
    if (st.dup_site_pairs > 0) {
        // Two independent strands can be discordant -> per-strand rate ~ disc / (2 * pairs)
        double ess = (static_cast<double>(st.dup_site_disc) + 2.0) / (2.0 * static_cast<double>(st.dup_site_pairs) + 1000.0);
        ch.eps_ss = std::clamp(ess, 1e-4, 0.05);
        double mu_dup = std::max(1e-7, (ch.eps_ss * ch.eps_ss) / 3.0);
        double beta_p = 0.05 / mu_dup;
        double edup = (static_cast<double>(st.dup_site_alt_bg) + 0.05) / (static_cast<double>(st.dup_site_pairs) + beta_p);
        ch.eps_dup = std::clamp(edup, 1e-7, 1e-3);
        ch.kappa_dup = 1e5;
    } else {
        double mean_e = 0.0;
        for (int i = 0; i < 12; ++i) mean_e += 0.5 * (ch.eps_f1r2[i] + ch.eps_f2r1[i]);
        ch.eps_ss = std::clamp(mean_e / 4.0, 2e-4, 0.05);
        ch.eps_dup = std::clamp((ch.eps_ss * ch.eps_ss) / 3.0, 1e-7, 1e-3);
    }

    return ch;
}

inline double fast_log_pos(uint32_t v) noexcept {
    static const std::array<double, 2048> tbl = []() {
        std::array<double, 2048> a{};
        a[0] = 0.0;
        for (std::size_t i = 1; i < a.size(); ++i) a[i] = std::log(static_cast<double>(i));
        return a;
    }();
    return (v < tbl.size()) ? tbl[v] : std::log(static_cast<double>(v));
}

// Output posterior emission floor matching bindings.cpp (PASS or post >= 0.05).
inline constexpr double kEmitPostMin = 0.05;  // Matches py_scan_somatic_htslib output filter (post >= 0.05).

// Auxiliary tumor-only covariate deltas stored strictly for TiN-eligible loci (< 0.3% of candidates).
struct TinAux {
    double ss_ll_null = 0.0;
    double dup_ll_null = 0.0;
    double d_of1 = 0.0, d_of2 = 0.0, d_sf = 0.0, d_sr = 0.0;
    double d_end = 0.0, d_clip = 0.0, d_bq = 0.0, d_mq = 0.0, d_nm = 0.0;
    double d_multi = 0.0, d_disc = 0.0;
};

// Tumor-only population-AF / PON metadata stored strictly for matched loci when germline_vcf or pon_vcf is given.
struct ToPrMeta {
    float germ_af = -1.0f;
    uint8_t in_germ = 0;
    uint8_t in_pon = 0;
    uint16_t pad = 0;
    LocusPriorOverride lpr{};
};

// Exact full-precision Tier-1 site representation (~456 B vs ~1,600 B for CandidateCall + SomaticLocusCache).
// Preserves exact IEEE-754 double values and exact left-to-right FP addition order ((lw_som + l_ss) + l_dp) + l_n_som.
struct CompactFullSite {
    static constexpr uint32_t kNoIdx = 0xffffffffu;  // Sentinel for absent optional auxiliary entry.
    int64_t pos0 = 0;
    uint32_t indel_idx = kNoIdx;     // Index into ChunkOut::indel_alleles for indels; kNoIdx for SNVs.
    uint32_t tin_idx = kNoIdx;       // Index into ChunkOut::tin_aux for TiN-eligible sites.
    uint32_t dup_idx = kNoIdx;       // Index into ChunkOut::dup_l_dp when t_n_dup > 0.
    uint32_t tin_nsom_idx = kNoIdx;  // Index into ChunkOut::tin_l_n_som when alpha_TiN > 1e-4.
    uint32_t to_pr_idx = kNoIdx;     // Index into ChunkOut::to_pr_meta for matched germline_vcf / pon_vcf loci.
    int32_t t_ss_ref = 0;
    int32_t t_ss_alt = 0;
    int32_t t_n_dup = 0;
    int32_t t_k_dup = 0;
    int32_t n_dp = 0;
    int32_t n_alt = 0;
    int32_t t_alt_f1r2 = 0;
    int32_t t_alt_f2r1 = 0;
    int32_t t_alt_fwd = 0;
    int32_t t_alt_rev = 0;
    uint8_t ref_idx = 0;
    uint8_t alt_idx = 0;
    uint8_t si = 0;
    uint8_t flags = 0;  // bit0:is_indel bit1:is_del bit2:has_normal bit3:has_dup_tot bit4:is_eb bit5:sh_elig bit6:to_upper_elig
    double vaf_hat = 0.0;
    double e_n = 0.0;
    double kap_n = 0.0;
    double n_ll_null = 0.0;
    double base_tail = 0.0;
    double ll_null = 0.0;
    double ll_ghet = 0.0;
    double ll_ghom = 0.0;
    double ll_art_of1 = 0.0, ll_art_of2 = 0.0, ll_art_sf = 0.0, ll_art_sr = 0.0;
    double ll_art_end = 0.0, ll_art_clip = 0.0, ll_art_bq = 0.0, ll_art_mq = 0.0;
    double ll_art_nm = 0.0, ll_art_multi = 0.0, ll_art_shared = kNegInf, ll_art_shared_abs = kNegInf, ll_art_ss_dmg = kNegInf;
    double max_art = kNegInf;
    std::array<double, kVafGrid> l_ss{};
};

struct ChunkOut {
    int64_t callable_bp = 0;
    int64_t n_cands_seen = 0;
    double log_tn_sum = 0.0;
    uint64_t log_tn_cnt = 0;
    uint64_t dup_p = 0;
    uint64_t dup_disc = 0;
    uint64_t dup_alt1 = 0;
    PagedVec<CompactEbSite, 1024> eb_sites;
    PagedVec<CompactFullSite, 512> full_sites;
    std::vector<std::pair<std::string, std::string>> indel_alleles;
    std::vector<TinAux> tin_aux;
    std::vector<ToPrMeta> to_pr_meta;
    std::vector<std::array<double, kVafGrid>> dup_l_dp;
    std::vector<std::array<double, kVafGrid>> tin_l_n_som;
    std::vector<CandidateCall> deferred_dup_cands;
    std::vector<HetSnpObs> het_snps;
    std::vector<DepthBin> depth_bins;

    void shrink_compact() {
        indel_alleles.shrink_to_fit();
        tin_aux.shrink_to_fit();
        to_pr_meta.shrink_to_fit();
        dup_l_dp.shrink_to_fit();
        deferred_dup_cands.shrink_to_fit();
    }
};

struct IngestCtx {
    const ChannelLogPriors* pr0 = nullptr;
    const BmaVafGrid* bma = nullptr;
    double to_max_nom_dp = 25.0;
    bool has_normal = false;
    bool need_dup_refine = false;
    const std::unordered_map<std::string, float>* gmap = nullptr;
    const std::unordered_map<std::string, float>* pmap = nullptr;
};

inline void ingest_candidate_compact(
    ChunkOut& out,
    const std::string& chrom,
    int32_t seg_id,
    int64_t pos0,
    const std::string* ref_str,
    const std::string* alt_str,
    const LocusCounts& c,
    const ChannelModel& ch,
    const IngestCtx& ictx,
    bool finalize_sh_abs_now = false
) {
    out.n_cands_seen += 1;
    if (c.t_n_dup_tot > 0) {
        out.dup_p += static_cast<uint64_t>(c.t_n_dup_tot);
        out.dup_disc += static_cast<uint64_t>(c.t_k_disc);
        if (c.t_k_dup == 1) out.dup_alt1 += 1;
    }
    if (ictx.need_dup_refine && (c.t_n_dup > 0 || c.t_n_dup_tot > 0)) {
        CandidateCall cc;
        cc.chrom = chrom;
        cc.pos0 = pos0;
        cc.seg_id = seg_id;
        cc.ref = ref_str ? *ref_str : std::string(1, idx_to_base(c.ref_idx));
        cc.alt = alt_str ? *alt_str : std::string(1, idx_to_base(c.alt_idx));
        cc.counts = c;
        out.deferred_dup_cands.push_back(std::move(cc));
        return;
    }

    SomaticLocusCache ca;
    build_somatic_cache(c, ch, ca);
    if (!ca.valid) return;

    const bool has_normal = ictx.has_normal;
    const int32_t t_alt = c.t_ss_alt + c.t_k_dup;
    const int32_t t_dp = t_alt + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
    // Exact v0.4.1 + tomode EB-EM eligibility filter.
    bool is_eb = (c.rep_bin == 0)
        && (c.mq_alt[2] > c.mq_alt[0] + c.mq_alt[1])
        && (t_dp >= 5)
        && (!has_normal || c.n_dp >= 5);
    if (!has_normal) {
        is_eb = is_eb
            && (static_cast<double>(t_dp) <= ictx.to_max_nom_dp)
            && (c.nm_alt[2] >= c.nm_alt[0] + c.nm_alt[1]);
    }
    const bool is_tin_elig = has_normal && !c.is_indel && c.rep_bin == 0 && (c.mq_alt[2] > c.mq_alt[0] + c.mq_alt[1]) && t_alt >= 6 && t_dp >= 20 && c.n_dp >= 15
        && (static_cast<double>(t_alt) >= 0.08 * static_cast<double>(t_dp))
        && (static_cast<double>(c.n_alt) <= 0.15 * static_cast<double>(c.n_dp));
    const bool is_to_upper_elig = !has_normal && !c.is_indel && c.rep_bin == 0
        && (c.mq_alt[2] > c.mq_alt[0] + c.mq_alt[1])
        && (t_dp >= 15) && (2 * t_alt >= t_dp);
    const bool sh_elig = (c.n_alt > 0 && (c.n_dp == 0 || c.n_alt * 20 < c.n_dp * 3));

    // Tumor-only population-AF / PON lookup (read-only on immutable maps).
    bool in_germ = false, in_pon = false;
    float germ_af = -1.0f;
    if (!has_normal && (ictx.gmap != nullptr || ictx.pmap != nullptr)) {
        std::string key;
        key.reserve(chrom.size() + 24);
        key.append(chrom).push_back('	');
        key.append(std::to_string(pos0 + 1)).push_back('	');
        if (ref_str) key.append(*ref_str); else key.push_back(idx_to_base(c.ref_idx));
        key.push_back('	');
        if (alt_str) key.append(*alt_str); else key.push_back(idx_to_base(c.alt_idx));
        if (ictx.gmap != nullptr) {
            auto it = ictx.gmap->find(key);
            if (it != ictx.gmap->end()) { in_germ = true; germ_af = it->second; }
        }
        if (ictx.pmap != nullptr && ictx.pmap->find(key) != ictx.pmap->end()) {
            in_pon = true;
        }
    }
    const bool has_to_pr = (in_germ || in_pon);
    const double p_ub = has_to_pr ? 1.0 : somatic_post_upper_bound(c, ca, ch, *ictx.bma);

    // Tier 0: provably dead (never enters EB-EM, TiN, UpperObs, or loc_pr, and provably post < 0.05 -> 0 B).
    if (!is_eb && !is_tin_elig && !is_to_upper_elig && !has_to_pr && p_ub < kEmitPostMin) return;

    // Tier 2: EB-EM-only locus (provably post < 0.05, non-TiN, non-UpperObs, non-loc_pr, non-duplex -> 176 B).
    if (is_eb && !is_tin_elig && !is_to_upper_elig && !has_to_pr && p_ub < kEmitPostMin
        && c.t_n_dup == 0 && c.t_n_dup_tot == 0
        && c.n_dp >= 0 && c.n_dp <= 65535
        && c.n_alt >= 0 && c.n_alt <= 65535
        && t_alt >= 0 && t_alt <= 65535
        && t_dp >= 0 && t_dp <= 65535) {
        CompactEbSite eb;
        make_compact_eb_site(c, ca, *ictx.pr0, t_alt, t_dp, sh_elig, !has_normal, eb);
        if (finalize_sh_abs_now && has_normal && c.n_dp > 0) {
            eb.d_sh_abs = std::isfinite(ca.ll_art_shared_abs) ? (ca.ll_art_shared_abs - ca.ll_null) : kNegInf;
        }
        out.eb_sites.push_back(eb);
        return;
    }

    // Tier 1: output-eligible, TiN-eligible, UpperObs, loc_pr, duplex, or ultra-deep locus (exact double cache).
    CompactFullSite fs;
    fs.pos0 = pos0;
    if (c.is_indel || (ref_str != nullptr && (ref_str->size() != 1 || alt_str == nullptr || alt_str->size() != 1))) {
        fs.indel_idx = static_cast<uint32_t>(out.indel_alleles.size());
        out.indel_alleles.emplace_back(
            ref_str ? *ref_str : std::string(1, idx_to_base(c.ref_idx)),
            alt_str ? *alt_str : std::string(1, idx_to_base(c.alt_idx))
        );
    }
    if (is_tin_elig) {
        fs.tin_idx = static_cast<uint32_t>(out.tin_aux.size());
        TinAux ta;
        ta.ss_ll_null = ca.ss_ll_null;
        ta.dup_ll_null = ca.dup_ll_null;
        ta.d_of1 = ca.d_of1; ta.d_of2 = ca.d_of2; ta.d_sf = ca.d_sf; ta.d_sr = ca.d_sr;
        ta.d_end = ca.d_end; ta.d_clip = ca.d_clip; ta.d_bq = ca.d_bq; ta.d_mq = ca.d_mq; ta.d_nm = ca.d_nm;
        ta.d_multi = ca.d_multi; ta.d_disc = ca.d_disc;
        out.tin_aux.push_back(ta);
    }
    if (has_to_pr) {
        fs.to_pr_idx = static_cast<uint32_t>(out.to_pr_meta.size());
        ToPrMeta pm;
        pm.germ_af = germ_af;
        pm.in_germ = in_germ ? 1 : 0;
        pm.in_pon = in_pon ? 1 : 0;
        out.to_pr_meta.push_back(pm);
    }
    if (c.t_n_dup > 0) {
        fs.dup_idx = static_cast<uint32_t>(out.dup_l_dp.size());
        out.dup_l_dp.push_back(ca.l_dp);
    }
    fs.t_ss_ref = c.t_ss_ref;
    fs.t_ss_alt = c.t_ss_alt;
    fs.t_n_dup = c.t_n_dup;
    fs.t_k_dup = c.t_k_dup;
    fs.n_dp = c.n_dp;
    fs.n_alt = c.n_alt;
    fs.t_alt_f1r2 = c.t_alt_f1r2;
    fs.t_alt_f2r1 = c.t_alt_f2r1;
    fs.t_alt_fwd = c.t_alt_fwd;
    fs.t_alt_rev = c.t_alt_rev;
    fs.ref_idx = static_cast<uint8_t>(c.ref_idx);
    fs.alt_idx = static_cast<uint8_t>(c.alt_idx);
    fs.si = static_cast<uint8_t>(ca.si);
    fs.flags = static_cast<uint8_t>(
        (c.is_indel ? 1u : 0u) |
        (c.is_del ? 2u : 0u) |
        (c.has_normal ? 4u : 0u) |
        (ca.has_dup_tot ? 8u : 0u) |
        (is_eb ? 16u : 0u) |
        (sh_elig ? 32u : 0u) |
        (is_to_upper_elig ? 64u : 0u)
    );
    fs.vaf_hat = ca.vaf_hat;
    fs.e_n = ca.e_n;
    fs.kap_n = ca.kap_n;
    fs.n_ll_null = ca.n_ll_null;
    fs.base_tail = ca.base_tail;
    fs.ll_null = ca.ll_null;
    fs.ll_ghet = ca.ll_ghet;
    fs.ll_ghom = ca.ll_ghom;
    fs.ll_art_of1 = ca.ll_art_of1; fs.ll_art_of2 = ca.ll_art_of2;
    fs.ll_art_sf = ca.ll_art_sf;   fs.ll_art_sr = ca.ll_art_sr;
    fs.ll_art_end = ca.ll_art_end; fs.ll_art_clip = ca.ll_art_clip;
    fs.ll_art_bq = ca.ll_art_bq;   fs.ll_art_mq = ca.ll_art_mq;
    fs.ll_art_nm = ca.ll_art_nm;   fs.ll_art_multi = ca.ll_art_multi;
    fs.ll_art_shared = ca.ll_art_shared;
    fs.ll_art_shared_abs = finalize_sh_abs_now ? ca.ll_art_shared_abs : ca.ll_art_shared_abs_base;
    fs.ll_art_ss_dmg = ca.ll_art_ss_dmg;
    double ma = fs.ll_art_of1;
    for (double v : {fs.ll_art_of2, fs.ll_art_sf, fs.ll_art_sr, fs.ll_art_end, fs.ll_art_clip,
                     fs.ll_art_bq, fs.ll_art_mq, fs.ll_art_nm, fs.ll_art_multi,
                     fs.ll_art_shared, fs.ll_art_ss_dmg}) {
        if (v > ma) ma = v;
    }
    if (finalize_sh_abs_now && fs.ll_art_shared_abs > ma) ma = fs.ll_art_shared_abs;
    fs.max_art = ma;
    fs.l_ss = ca.l_ss;
    out.full_sites.push_back(fs);
}

inline void finalize_compact_full_sh_abs(CompactFullSite& fs, double p_tn) noexcept {
    if ((fs.flags & 4u) == 0u || fs.n_dp <= 0 || !std::isfinite(fs.ll_art_shared_abs)) {
        fs.ll_art_shared_abs = kNegInf;
        return;
    }
    const int32_t t_alt = fs.t_ss_alt + fs.t_k_dup;
    const int32_t n_alt_sh = std::clamp(fs.n_alt, int32_t(0), std::max(int32_t(0), fs.n_dp));
    fs.ll_art_shared_abs += log_negbin_pmf(n_alt_sh, static_cast<double>(t_alt) + 0.5, p_tn);
    if (fs.ll_art_shared_abs > fs.max_art) fs.max_art = fs.ll_art_shared_abs;
}

inline double eval_to_ll_ghet_compact(
    const CompactFullSite& fs,
    const ChunkOut& co,
    const std::array<double, kVafGrid>& lw_ghet
) noexcept {
    const double* l_dp_p = (fs.dup_idx != CompactFullSite::kNoIdx) ? co.dup_l_dp[fs.dup_idx].data() : nullptr;
    std::array<double, kVafGrid> buf{};
    for (int i = 0; i < kVafGrid; ++i) {
        buf[i] = lw_ghet[i] + fs.l_ss[i] + (l_dp_p ? l_dp_p[i] : 0.0);
    }
    return logsumexp_arr(buf.data(), kVafGrid) + fs.base_tail;
}

inline LocusScore score_compact_full(
    const CompactFullSite& fs,
    const ChunkOut& co,
    const std::array<double, kVafGrid>& lw_som,
    const ChannelLogPriors& pr,
    double* out_vaf_post = nullptr
) noexcept {
    const double* l_dp_p = (fs.dup_idx != CompactFullSite::kNoIdx) ? co.dup_l_dp[fs.dup_idx].data() : nullptr;
    const double* l_ns_p = (fs.tin_nsom_idx != CompactFullSite::kNoIdx) ? co.tin_l_n_som[fs.tin_nsom_idx].data() : nullptr;
    const LocusPriorOverride* lpr = (fs.to_pr_idx != CompactFullSite::kNoIdx) ? &co.to_pr_meta[fs.to_pr_idx].lpr : nullptr;
    return score_from_cache_impl(fs, l_dp_p, l_ns_p, (fs.flags & 1u) != 0u, static_cast<int>(fs.si), lw_som, pr, out_vaf_post, lpr);
}

inline void tumor_only_lls_compact(
    const CompactFullSite& fs,
    const ChunkOut& co,
    const std::array<double, kVafGrid>& lw_som,
    double& ll_som_out,
    double& ll_null_out,
    double& ll_art_out
) noexcept {
    const auto& ta = co.tin_aux[fs.tin_idx];
    const auto& lw_art = vaf_lw_art();
    const double* l_dp_p = (fs.dup_idx != CompactFullSite::kNoIdx) ? co.dup_l_dp[fs.dup_idx].data() : nullptr;
    std::array<double, kVafGrid> buf_som{}, buf_art_all{}, buf_art_ss{};
    for (int i = 0; i < kVafGrid; ++i) {
        const double ld = l_dp_p ? l_dp_p[i] : 0.0;
        buf_som[i] = lw_som[i] + fs.l_ss[i] + ld;
        buf_art_all[i] = lw_art[i] + fs.l_ss[i] + ld;
        buf_art_ss[i] = lw_art[i] + fs.l_ss[i] + ta.dup_ll_null;
    }
    const double ll_y_null = ta.ss_ll_null + ta.dup_ll_null;
    const double ll_y_som = logsumexp_arr(buf_som.data(), kVafGrid);
    const double ll_y_art_all = logsumexp_arr(buf_art_all.data(), kVafGrid);
    const double ll_y_art_ss = logsumexp_arr(buf_art_ss.data(), kVafGrid);
    ll_null_out = ll_y_null + fs.base_tail;
    ll_som_out = ll_y_som + fs.base_tail;
    const bool has_dup_tot = (fs.flags & 8u) != 0u;
    const double a_of1 = ll_y_art_ss + fs.base_tail + ta.d_of1;
    const double a_of2 = ll_y_art_ss + fs.base_tail + ta.d_of2;
    const double a_sf = ll_y_art_ss + fs.base_tail + ta.d_sf;
    const double a_sr = ll_y_art_ss + fs.base_tail + ta.d_sr;
    const double a_end = ll_y_art_all + fs.base_tail + ta.d_end;
    const double a_clip = ll_y_art_all + fs.base_tail + ta.d_clip;
    const double a_bq = ll_y_art_all + fs.base_tail + ta.d_bq;
    const double a_mq = ll_y_art_all + fs.base_tail + ta.d_mq;
    const double a_nm = ll_y_art_all + fs.base_tail + ta.d_nm;
    const double a_multi = ll_y_art_ss + fs.base_tail + ta.d_multi;
    const double a_ssd = has_dup_tot ? (ll_y_art_ss + fs.base_tail + ta.d_disc) : kNegInf;
    double ma = a_of1;
    for (double v : {a_of2, a_sf, a_sr, a_end, a_clip, a_bq, a_mq, a_nm, a_multi, kNegInf, a_ssd}) {
        if (v > ma) ma = v;
    }
    ll_art_out = ma;
}

inline void update_compact_full_tin(CompactFullSite& fs, ChunkOut& co, const ChannelModel& ch) {
    if ((fs.flags & 4u) == 0u || fs.n_dp <= 0) return;
    const double tin = std::clamp(ch.tin_fraction, 0.0, 0.25);
    if (tin <= 1e-6) return;
    std::array<double, kVafGrid> lns{};
    const double kn = (fs.kap_n > 250.0) ? fs.kap_n : 250.0;
    for (int i = 0; i < kVafGrid; ++i) {
        const double pn = clamp_prob(fs.e_n + tin * kVafPts[i], 1e-6);
        lns[i] = log_betabinom(fs.n_alt, fs.n_dp, kn * pn, kn * (1.0 - pn));
    }
    fs.tin_nsom_idx = static_cast<uint32_t>(co.tin_l_n_som.size());
    co.tin_l_n_som.push_back(lns);
}

inline CandidateCall materialize_candidate(
    const CompactFullSite& fs,
    const ChunkOut& co,
    const Interval& iv,
    const LocusScore& sc
) {
    CandidateCall cc;
    cc.chrom = iv.chrom;
    cc.pos0 = fs.pos0;
    cc.seg_id = iv.seg_id;
    if (fs.indel_idx != CompactFullSite::kNoIdx) {
        cc.ref = co.indel_alleles[fs.indel_idx].first;
        cc.alt = co.indel_alleles[fs.indel_idx].second;
    } else {
        cc.ref = std::string(1, idx_to_base(fs.ref_idx));
        cc.alt = std::string(1, idx_to_base(fs.alt_idx));
    }
    cc.counts.is_indel = (fs.flags & 1u) != 0u;
    cc.counts.is_del = (fs.flags & 2u) != 0u;
    cc.counts.has_normal = (fs.flags & 4u) != 0u;
    cc.counts.ref_idx = fs.ref_idx;
    cc.counts.alt_idx = fs.alt_idx;
    cc.counts.t_ss_ref = fs.t_ss_ref;
    cc.counts.t_ss_alt = fs.t_ss_alt;
    cc.counts.t_n_dup = fs.t_n_dup;
    cc.counts.t_k_dup = fs.t_k_dup;
    cc.counts.n_dp = fs.n_dp;
    cc.counts.n_alt = fs.n_alt;
    cc.counts.t_alt_f1r2 = fs.t_alt_f1r2;
    cc.counts.t_alt_f2r1 = fs.t_alt_f2r1;
    cc.counts.t_alt_fwd = fs.t_alt_fwd;
    cc.counts.t_alt_rev = fs.t_alt_rev;
    cc.score = sc;
    return cc;
}

struct IndelTable {
    // allele 0 is reserved for "ref (no indel)"
    // entries encode (is_del, del_len, ins_seq)
    std::vector<std::string> keys; // "D:<len>" or "I:<seq>"
    int32_t intern(const std::string& key) {
        for (size_t i = 0; i < keys.size(); ++i) {
            if (keys[i] == key) return static_cast<int32_t>(i + 1);
        }
        if (keys.size() >= 64) return -1;
        keys.push_back(key);
        return static_cast<int32_t>(keys.size());
    }
};

inline void accumulate_norm_ref_geom(LocusCounts& lc, const CollapsedObs& o) noexcept {
    const int eb = std::min<int>(o.end_b, 2);
    lc.n_end_ref[eb]++;
    if (!o.is_duplex) {
        if (!o.is_rev) { lc.n_ref_fwd++; lc.n_ref_fwd_e[eb]++; }
        else { lc.n_ref_rev++; lc.n_ref_rev_e[eb]++; }
    }
}

inline void reset_tumor_cov_counts(LocusCounts& lc) noexcept {
    lc.k_q.fill(0);
    lc.n_q.fill(0);
    lc.k_q3_f1r2 = 0; lc.n_q3_f1r2 = 0;
    lc.k_q3_f2r1 = 0; lc.n_q3_f2r1 = 0;
    lc.k_q3_f1_g.fill(0); lc.n_q3_f1_g.fill(0);
    lc.k_q3_f2_g.fill(0); lc.n_q3_f2_g.fill(0);
    lc.t_ss_ref = 0; lc.t_ss_alt = 0;
    lc.t_alt_f1r2 = 0; lc.t_alt_f2r1 = 0;
    lc.t_ref_f1r2 = 0; lc.t_ref_f2r1 = 0;
    lc.t_alt_fwd = 0; lc.t_alt_rev = 0;
    lc.t_ref_fwd = 0; lc.t_ref_rev = 0;
    lc.t_alt_fwd_e.fill(0); lc.t_alt_rev_e.fill(0);
    lc.t_ref_fwd_e.fill(0); lc.t_ref_rev_e.fill(0);
    lc.end_ref.fill(0); lc.end_alt.fill(0);
    lc.clip_ref.fill(0); lc.clip_alt.fill(0);
    lc.bq_ref.fill(0); lc.bq_alt.fill(0);
    lc.mq_ref.fill(0); lc.mq_alt.fill(0);
    lc.nm_ref.fill(0); lc.nm_alt.fill(0);
    lc.t_n_dup = 0; lc.t_k_dup = 0;
}

inline void accumulate_cov_obs(LocusCounts& lc, const CollapsedObs& o, bool is_alt) noexcept {
    uint8_t qb = bin_bq(o.bq);
    uint8_t mb = bin_mq(o.mq);
    const int eb_str = std::min<int>(o.end_b, 2);
    if (is_alt) {
        lc.end_alt[o.end_b]++;
        lc.clip_alt[o.clip_b]++;
        lc.bq_alt[qb]++;
        lc.mq_alt[mb]++;
        lc.nm_alt[o.nm_b]++;
        if (!o.is_duplex) {
            lc.t_ss_alt++;
            if (o.f1r2) lc.t_alt_f1r2++; else lc.t_alt_f2r1++;
            if (!o.is_rev) { lc.t_alt_fwd++; lc.t_alt_fwd_e[eb_str]++; }
            else { lc.t_alt_rev++; lc.t_alt_rev_e[eb_str]++; }
            int qeff = std::min<int>(o.bq, o.mq);
            if (qeff < 10) { lc.k_q[0]++; lc.n_q[0]++; }
            else if (qeff < 20) { lc.k_q[1]++; lc.n_q[1]++; }
            else if (qeff < 30) { lc.k_q[2]++; lc.n_q[2]++; }
            else {
                int bt = (qeff < 35) ? 0 : ((qeff < 40) ? 1 : 2);
                int gi = bt * 3 + std::min<int>(o.end_b, 2);
                if (o.f1r2) { lc.k_q3_f1r2++; lc.n_q3_f1r2++; lc.k_q3_f1_g[gi]++; lc.n_q3_f1_g[gi]++; }
                else { lc.k_q3_f2r1++; lc.n_q3_f2r1++; lc.k_q3_f2_g[gi]++; lc.n_q3_f2_g[gi]++; }
            }
        } else {
            lc.t_k_dup++;
            lc.t_n_dup++;
        }
    } else {
        lc.end_ref[o.end_b]++;
        lc.clip_ref[o.clip_b]++;
        lc.bq_ref[qb]++;
        lc.mq_ref[mb]++;
        lc.nm_ref[o.nm_b]++;
        if (!o.is_duplex) {
            lc.t_ss_ref++;
            if (o.f1r2) lc.t_ref_f1r2++; else lc.t_ref_f2r1++;
            if (!o.is_rev) { lc.t_ref_fwd++; lc.t_ref_fwd_e[eb_str]++; }
            else { lc.t_ref_rev++; lc.t_ref_rev_e[eb_str]++; }
            int qeff = std::min<int>(o.bq, o.mq);
            if (qeff < 10) lc.n_q[0]++;
            else if (qeff < 20) lc.n_q[1]++;
            else if (qeff < 30) lc.n_q[2]++;
            else {
                int bt = (qeff < 35) ? 0 : ((qeff < 40) ? 1 : 2);
                int gi = bt * 3 + std::min<int>(o.end_b, 2);
                if (o.f1r2) { lc.n_q3_f1r2++; lc.n_q3_f1_g[gi]++; }
                else { lc.n_q3_f2r1++; lc.n_q3_f2_g[gi]++; }
            }
        } else {
            lc.t_n_dup++;
        }
    }
}

// Each normal tile already forms a disjoint sorted run. The offset fits 21 bits,
// the signed length code fits 11, followed by the original two 16-bit counts.
struct NormalIndelTile {
    static constexpr int64_t width = 2000000;
    static constexpr unsigned bits = 11;
    static_assert(width <= int64_t{1} << (32 - bits));
    static_assert(1000 + 500 < 1 << bits);
    int64_t start = 0, end = 0;
    std::vector<uint64_t> words;

    static constexpr uint64_t key(int64_t offset, uint32_t code) noexcept {
        return ((static_cast<uint64_t>(offset) << bits) | code) << 32;
    }
};

struct NormalContigData {
    std::vector<NormalIndelTile> tiles;
};

inline double germ_indel_keep_weight(const NormalContigData* npd, int64_t anc_pos, int32_t slen) noexcept {
    if (!npd || slen == 0 || slen < -500 || slen > 500) return 1.0;
    const auto& v = npd->tiles;
    const auto at = std::lower_bound(v.begin(), v.end(), anc_pos,
        [](const NormalIndelTile& tile, int64_t p) { return tile.end <= p; });
    if (at == v.end() || anc_pos < at->start) return 1.0;
    const uint32_t code = static_cast<uint32_t>(slen > 0 ? slen : 1000 - slen);
    const uint64_t key = NormalIndelTile::key(anc_pos - at->start, code);
    const auto i = std::lower_bound(at->words.begin(), at->words.end(), key);
    if (i == at->words.end() || (*i >> 32) != (key >> 32)) return 1.0;
    const double frac = static_cast<double>((*i >> 16) & 0xffffu) / static_cast<double>(*i & 0xffffu);
    return std::clamp(1.0 - 2.0 * frac, 0.0, 1.0);
}

// Fast CIGAR-only parallel tile scan of Normal BAM for allele-specific germline indels (zero faidx/seq/qual decoding!).
inline void prescan_normal_indel_tile(
    ThreadHandles& h,
    const std::string& chrom,
    int64_t t_lo,
    int64_t t_hi,
    std::vector<uint64_t>& out
) {
    if (!h.nf || !h.ni || !h.nh || t_hi <= t_lo) return;
    const int ntid = sam_hdr_name2tid(h.nh.get(), chrom.c_str());
    if (ntid < 0) return;
    const int64_t span = t_hi - t_lo;
    std::vector<int32_t> dp_diff(static_cast<std::size_t>(span + 1), 0);
    std::vector<uint64_t> ind_keys;
    ind_keys.reserve(16384);
    HtsItrPtr itr(sam_itr_queryi(h.ni.get(), ntid, static_cast<hts_pos_t>(t_lo), static_cast<hts_pos_t>(t_hi)));
    if (itr) {
        h.n_stream.query(h.nf.get(), h.ni.get(), ntid, t_lo, t_hi);
        while (h.n_stream.next(h.nf.get(), itr, h.b.get()) >= 0) {
            bam1_t* pb = h.b.get();
            const uint16_t fl = pb->core.flag;
            if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL)) continue;
            if (fl & BAM_FDUP) {
                const FastAuxTags ptags = scan_bam_aux_fast<true, false>(pb);
                if (!ptags.mi && !ptags.rx) continue;
            }
            if (static_cast<int>(pb->core.qual) < 5) continue;
            const uint32_t nc = pb->core.n_cigar;
            if (nc == 0) continue;
            const uint32_t* cig = bam_get_cigar(pb);
            int64_t rp = pb->core.pos;
            for (uint32_t ci = 0; ci < nc; ++ci) {
                const int op = bam_cigar_op(cig[ci]);
                const int ln = static_cast<int>(bam_cigar_oplen(cig[ci]));
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                    const int64_t seg_s = std::max<int64_t>(t_lo, rp);
                    const int64_t seg_e = std::min<int64_t>(t_hi, rp + ln);
                    if (seg_s < seg_e) {
                        dp_diff[static_cast<std::size_t>(seg_s - t_lo)] += 1;
                        dp_diff[static_cast<std::size_t>(seg_e - t_lo)] -= 1;
                    }
                    rp += ln;
                } else if (op == BAM_CINS) {
                    const int64_t anc = rp - 1;
                    if (anc >= t_lo && anc < t_hi && ln >= 1 && ln <= 500) {
                        ind_keys.push_back((static_cast<uint64_t>(anc - t_lo) << 16) | static_cast<uint64_t>(static_cast<uint16_t>(ln)));
                    }
                } else if (op == BAM_CDEL) {
                    const int64_t anc = rp - 1;
                    if (anc >= t_lo && anc < t_hi && ln >= 1 && ln <= 500) {
                        ind_keys.push_back((static_cast<uint64_t>(anc - t_lo) << 16) | static_cast<uint64_t>(static_cast<uint16_t>(1000 + ln)));
                    }
                    rp += ln;
                } else if (op == BAM_CREF_SKIP) {
                    rp += ln;
                }
                if (rp > t_hi) break;
            }
        }
    }
    if (!ind_keys.empty()) {
        std::sort(ind_keys.begin(), ind_keys.end());
        size_t used = 0;
        // Single linear prefix-sum sweep over dp_diff advancing only to sorted indel anchor positions!
        int64_t cur_u = -1;
        int32_t cur_dp = 0;
        std::size_t i = 0, n_k = ind_keys.size();
        while (i < n_k) {
            const uint64_t key = ind_keys[i];
            std::size_t j = i + 1;
            while (j < n_k && ind_keys[j] == key) ++j;
            const int64_t u = static_cast<int64_t>(key >> 16);
            while (cur_u < u) { ++cur_u; cur_dp += dp_diff[static_cast<std::size_t>(cur_u)]; }
            const uint16_t dp_u = static_cast<uint16_t>(std::clamp<int32_t>(cur_dp, 0, 65535));
            if (dp_u >= 4u) {
                const uint16_t cnt = static_cast<uint16_t>(std::min<std::size_t>(j - i, 65535u));
                const uint16_t code = static_cast<uint16_t>(key & 0xFFFFu);
                ind_keys[used++] = NormalIndelTile::key(u, code) | (static_cast<uint64_t>(cnt) << 16) | dp_u;
            }
            i = j;
        }
        ind_keys.resize(used);
        ind_keys.shrink_to_fit();
        out = std::move(ind_keys);
    }
}

inline void finish_chunk_post_ch(
    ThreadHandles& h,
    const Interval& iv,
    const ChannelModel& ch,
    const IngestCtx& ictx,
    bool has_normal,
    int tid,
    int ntid_chunk,
    const std::string& ref,
    int64_t rs0,
    std::map<std::pair<int64_t, int>, std::vector<RawReadObs>>& t_sv_sa,
    std::map<NormIndelKey, LocusCounts>& norm_indels,
    const RealignPool& ra_t_pool,
    const RealignPool& ra_n_pool,
    const NormalContigData* npd,
    ChunkOut& out
) {
    ThreadScratch& sc = h.sc;
    const int64_t rlen = static_cast<int64_t>(ref.size());
    bam1_t* b = h.b.get();
    LocusCollapsed t_lc, n_lc;
    ChunkReadCache empty_cache;
    auto accumulate_cov = [](LocusCounts& lc, const CollapsedObs& o, bool is_alt) { accumulate_cov_obs(lc, o, is_alt); };
    // 5. Discover and score structural deletions (kMaxIndelLen < dlen <= kMaxSvDelLen) from SA split alignments
    //    and concordant discordant-insert FR read pairs, strictly scoped to [iv.start0, iv.end0) chunk ownership
    //    and deduplicated per physical molecule before unified 16-hypothesis scoring.
    if (!t_sv_sa.empty()) {
        auto dedup_mol_obs = [](std::vector<RawReadObs>& v) {
            if (v.size() <= 1) return;
            auto prio = [](int32_t a) noexcept -> int { return (a == 1) ? 0 : ((a == 2) ? 1 : 2); };
            std::sort(v.begin(), v.end(), [&](const RawReadObs& a, const RawReadObs& c) {
                if (a.has_mi != c.has_mi) return a.has_mi < c.has_mi;
                if (a.mol_h != c.mol_h) return a.mol_h < c.mol_h;
                if (a.mi_strand != c.mi_strand) return a.mi_strand < c.mi_strand;
                return prio(a.allele) < prio(c.allele);
            });
            size_t w = 1;
            for (size_t i = 1; i < v.size(); ++i) {
                const auto& p = v[w - 1];
                const auto& c = v[i];
                if (c.has_mi == p.has_mi && c.mol_h == p.mol_h && c.mi_strand == p.mi_strand) continue;
                v[w++] = c;
            }
            v.resize(w);
        };
        struct SvWork {
            int64_t pos0 = 0;
            int dlen = 0;
            int64_t bp2 = 0;
            std::vector<RawReadObs> t_obs;
            std::vector<RawReadObs> n_obs;
        };
        std::vector<SvWork> sv_work;
        for (auto& kv : t_sv_sa) {
            dedup_mol_obs(kv.second);
            if (kv.second.size() < 2) continue; // require >= 2 distinct split-read molecules
            SvWork sw;
            sw.pos0 = kv.first.first;
            sw.dlen = kv.first.second;
            sw.bp2 = sw.pos0 + 1 + sw.dlen;
            sw.t_obs = std::move(kv.second);
            sv_work.push_back(std::move(sw));
        }
        if (!sv_work.empty()) {
            const int64_t isize_pad = std::clamp(
                static_cast<int64_t>(std::llround(ch.isize_median + 6.0 * ch.isize_sigma)),
                int64_t(400), int64_t(1500));
            const int64_t isize_disc_lo = static_cast<int64_t>(std::llround(ch.isize_median + std::max(200.0, 5.0 * ch.isize_sigma)));
            const int64_t isize_prop_hi = static_cast<int64_t>(std::llround(ch.isize_median + 4.0 * ch.isize_sigma));
            std::vector<std::pair<int64_t, int64_t>> sv_wins;
            for (const auto& sw : sv_work) {
                int64_t lo = std::max<int64_t>(0, sw.pos0 - isize_pad);
                int64_t hi = sw.bp2 + isize_pad;
                if (!sv_wins.empty() && lo <= sv_wins.back().second + 500) {
                    sv_wins.back().second = std::max(sv_wins.back().second, hi);
                } else {
                    sv_wins.emplace_back(lo, hi);
                }
            }
            auto scan_sv_bam = [&](samFile* sf, sam_hdr_t* hdr, hts_idx_t* idx, bool is_tumor) {
                if (!sf || !hdr || !idx) return;
                int qtid = sam_hdr_name2tid(hdr, iv.chrom.c_str());
                if (qtid < 0) return;
                std::vector<SvSaHit> hits;
                for (const auto& w : sv_wins) {
                    HtsItrPtr it(sam_itr_queryi(idx, qtid, static_cast<hts_pos_t>(w.first), static_cast<hts_pos_t>(w.second)));
                    while (it && safe_sam_itr_next(h.sequence(sf), sf, it, b) >= 0) {
                        uint16_t fl = b->core.flag;
                        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                        bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                        if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
                        if (!has_mi && (fl & BAM_FDUP)) continue;
                        int32_t ql = b->core.l_qseq;
                        uint32_t nc = b->core.n_cigar;
                        if (ql <= 0 || nc == 0) continue;
                        int64_t rstart = b->core.pos;
                        int64_t rend = bam_endpos(b);
                        const uint32_t* cig = bam_get_cigar(b);
                        uint32_t lci = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && nc > 1) ? 1u : 0u;
                        int lead_s = (bam_cigar_op(cig[lci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[lci])) : 0;
                        uint32_t rci = (bam_cigar_op(cig[nc - 1]) == BAM_CHARD_CLIP && nc > 1) ? (nc - 2u) : (nc - 1u);
                        int trail_s = (bam_cigar_op(cig[rci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[rci])) : 0;
                        const bool has_sc = (lead_s >= kMinClipLen || trail_s >= kMinClipLen);
                        const bool is_fr_left = ((fl & BAM_FPAIRED) != 0) && ((fl & BAM_FREVERSE) == 0)
                            && ((fl & BAM_FMREVERSE) != 0) && ((fl & BAM_FMUNMAP) == 0)
                            && (b->core.mtid == b->core.tid) && (b->core.isize > 0);
                        const int64_t tlen = static_cast<int64_t>(b->core.isize);
                        const int64_t mpos = static_cast<int64_t>(b->core.mpos);

                        // Normal SA split-read & intra-read long-deletion check
                        hits.clear();
                        if (!is_tumor && has_sc) {
                            extract_sa_del_hits(b, iv.chrom.c_str(), iv.chrom.size(), hits);
                        }
                        std::vector<SvSaHit> cigar_dels;
                        extract_cigar_del_hits(b, kLongestPairedGap, cigar_dels);
                        if (!is_tumor && !cigar_dels.empty()) {
                            hits.insert(hits.end(), cigar_dels.begin(), cigar_dels.end());
                        }

                        bool meta_ok = false;
                        Hash128 qh{}, mol_h{};
                        uint8_t f1r2 = 0, is_rev = 0, is_r2 = 0, mbq = 30, no_qual_f = 0;
                        int mq_std = 0, mq_sp = 0, nm_val = 0;
                        auto load_meta = [&]() {
                            if (meta_ok) return;
                            meta_ok = true;
                            const char* qn = bam_get_qname(b);
                            qh = hash_bytes_128(qn, std::strlen(qn));
                            mol_h = has_mi ? mih : qh;
                            f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
                            is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
                            is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
                            mq_std = is_tumor ? effective_mapq(b) : normal_raw_mapq(b);
                            mq_sp = is_tumor ? effective_mapq_split(b) : normal_raw_mapq(b);
                            const uint8_t* nm_tag = bam_aux_get(b, "NM");
                            nm_val = nm_tag ? std::max(0, static_cast<int>(bam_aux2i(nm_tag))) : 0;
                            const uint8_t* qq = bam_get_qual(b);
                            const bool has_q_sa = bam_has_qual(qq, ql);
                            no_qual_f = static_cast<uint8_t>(!has_q_sa);
                            int bs = 0;
                            for (int32_t j = 0; j < ql; ++j) bs += bam_bq_at(qq, j, ql, has_q_sa);
                            mbq = static_cast<uint8_t>(std::clamp(bs / ql, 0, kMaxPhredScore));
                        };

                        for (auto& sw : sv_work) {
                            if (rstart > sw.bp2 + 32) continue;
                            if (rend < sw.pos0 - isize_pad && (!is_fr_left || mpos < sw.pos0 - 32)) break;
                            auto& dst = is_tumor ? sw.t_obs : sw.n_obs;

                            // (a) Normal SA split read matching candidate within +-25 bp tolerance
                            if (!is_tumor && !hits.empty()) {
                                int best_mq = -1;
                                for (const auto& ht : hits) {
                                    int64_t np = ht.anc;
                                    if (np >= rs0 && np + ht.dlen < rs0 + rlen) {
                                        while (np > rs0 && ref[static_cast<size_t>(np - rs0)] == ref[static_cast<size_t>(np + ht.dlen - rs0)]) --np;
                                    }
                                    if ((std::abs(np - sw.pos0) <= 25 || std::abs(ht.anc - sw.pos0) <= 25)
                                        && std::abs(ht.dlen - sw.dlen) <= 25) {
                                        best_mq = std::max(best_mq, std::min(static_cast<int>(b->core.qual), ht.sa_mq));
                                    }
                                }
                                if (best_mq >= 0) {
                                    load_meta();
                                    dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), mbq,
                                        static_cast<uint8_t>(std::clamp(best_mq, 0, kMaxSamMapq)), f1r2, is_rev, 2, 2, 2, is_r2, no_qual_f});
                                    continue;
                                }
                            }

                            // (b) Normal soft-clip anchored directly at either deletion breakpoint (+-5 bp)
                            if (!is_tumor && has_sc) {
                                bool at_l = (trail_s >= kMinClipLen && std::abs(rend - (sw.pos0 + 1)) <= 5);
                                bool at_r = (lead_s >= kMinClipLen && std::abs(rstart - sw.bp2) <= 5);
                                if ((at_l || at_r) && static_cast<int>(b->core.qual) >= 5) {
                                    load_meta();
                                    dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), mbq,
                                        static_cast<uint8_t>(mq_sp), f1r2, is_rev, 2, 2, 2, is_r2, no_qual_f});
                                    continue;
                                }
                            }

                            // (c) Discordant FR read pair spanning [pos0, bp2) consistent with dlen
                            if (is_fr_left && rstart < sw.pos0 + 1 && rend <= sw.bp2 && mpos >= sw.bp2 - 15) {
                                const int64_t disc_hi = static_cast<int64_t>(std::llround(
                                    ch.isize_median + static_cast<double>(sw.dlen) + std::max(600.0, 10.0 * ch.isize_sigma)));
                                if (tlen >= isize_disc_lo && tlen <= disc_hi) {
                                    load_meta();
                                    if (mq_sp >= (is_tumor ? 20 : 5)) {
                                        // A spanning FR pair carries both a forward and reverse mate; assign strand symmetrically from mol_h.
                                        uint8_t pair_rev = static_cast<uint8_t>(mol_h.h1 & 1ULL);
                                        dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), mbq,
                                            static_cast<uint8_t>(mq_sp), f1r2, pair_rev, 2, 2, bin_nm(nm_val, ql), is_r2, no_qual_f});
                                        continue;
                                    }
                                }
                            }

                            // (d) Clean ref-spanning read crossing pos0 without a breakpoint-adjacent soft-clip
                            if (rstart <= sw.pos0 - 5 && rend >= sw.pos0 + 6) {
                                bool clip_at_bp = (trail_s >= kMinClipLen && std::abs(rend - (sw.pos0 + 1)) <= 5)
                                               || (lead_s >= kMinClipLen && std::abs(rstart - (sw.pos0 + 1)) <= 5);
                                bool del_at_bp = false;
                                for (const auto& dh : cigar_dels) {
                                    if (std::abs(dh.anc - sw.pos0) <= 50 || (dh.anc <= sw.pos0 && dh.anc + dh.dlen >= sw.pos0)) {
                                        del_at_bp = true;
                                        break;
                                    }
                                }
                                if (!clip_at_bp && !del_at_bp) {
                                    load_meta();
                                    int qidx = static_cast<int>(std::clamp<int64_t>(sw.pos0 - rstart, 0, ql - 1));
                                    int ed = std::min(qidx, ql - 1 - qidx);
                                    dst.push_back({mol_h, qh, 0, mis, static_cast<uint8_t>(has_mi), mbq,
                                        static_cast<uint8_t>(mq_std), f1r2, is_rev, bin_end(ed), bin_clip(999, has_sc), bin_nm(nm_val, ql), is_r2, no_qual_f});
                                    continue;
                                }
                            }

                            // (e) Proper FR pair whose inner gap strictly straddles pos0 (ref-supporting fragment)
                            if (is_fr_left && (fl & BAM_FPROPER_PAIR) && rend <= sw.pos0 && mpos > sw.pos0 && tlen <= isize_prop_hi) {
                                load_meta();
                                uint8_t pair_rev = static_cast<uint8_t>(mol_h.h1 & 1ULL);
                                dst.push_back({mol_h, qh, 0, mis, static_cast<uint8_t>(has_mi), mbq,
                                    static_cast<uint8_t>(mq_std), f1r2, pair_rev, 2, 2, bin_nm(nm_val, ql), is_r2, no_qual_f});
                            }
                        }
                    }
                }
            };
            scan_sv_bam(h.tf.get(), h.th.get(), h.ti.get(), true);
            if (has_normal && h.nf && h.ni) {
                scan_sv_bam(h.nf.get(), h.nh.get(), h.ni.get(), false);
            }
            for (auto& sw : sv_work) {
                if (sw.pos0 < rs0 || sw.pos0 + 1 + sw.dlen > rs0 + rlen) continue;
                std::string ra = ref.substr(static_cast<size_t>(sw.pos0 - rs0), static_cast<size_t>(1 + sw.dlen));
                std::string aa = ref.substr(static_cast<size_t>(sw.pos0 - rs0), 1);
                bool bases_ok = (base_to_idx(aa[0]) >= 0);
                for (size_t i = 0; i < ra.size() && bases_ok; ++i) {
                    if (base_to_idx(ra[i]) < 0) bases_ok = false;
                }
                if (!bases_ok) continue;
                int64_t npos = sw.pos0;
                normalize_indel(ref, rs0, npos, ra, aa);
                if (npos < iv.start0 || npos >= iv.end0) continue;
                NormIndelKey nk{npos, std::move(ra), std::move(aa)};
                if (norm_indels.find(nk) != norm_indels.end()) continue;
                dedup_mol_obs(sw.t_obs);
                collapse_observations(sw.t_obs, 2, t_lc);
                int ta = 0;
                for (const auto& o : t_lc.obs) if (o.allele == 1) ++ta;
                if (ta < 2) continue;
                LocusCounts lc;
                lc.is_indel = true;
                lc.is_del = true;
                lc.has_normal = has_normal;
                lc.hplen = homopolymer_len(ref, nk.pos0 - rs0);
                lc.rep_bin = tandem_repeat_bin(ref, nk.pos0 - rs0, 4);
                lc.indel_len = sw.dlen;
                lc.t_n_dup_tot = t_lc.n_dup_tot;
                if (has_normal) {
                    dedup_mol_obs(sw.n_obs);
                    collapse_observations(sw.n_obs, 2, n_lc);
                    int ndp = 0, nalt = 0;
                    for (const auto& o : n_lc.obs) {
                        if (o.allele == 0 || o.allele == 1) {
                            ++ndp;
                            if (o.allele == 0) accumulate_norm_ref_geom(lc, o);
                            if (o.allele == 1) ++nalt;
                        }
                    }
                    lc.n_dp = ndp;
                    lc.n_alt = nalt;
                    lc.n_nearby_indel = nalt;
                }
                for (const auto& o : t_lc.obs) {
                    if (o.allele == 1) accumulate_cov(lc, o, true);
                    else if (o.allele == 0) accumulate_cov(lc, o, false);
                }
                norm_indels.emplace(std::move(nk), std::move(lc));
            }
        }
    }

    // Surgical local haplotype micro-realignment for promising indel candidates (exact semi-global affine-gap Viterbi)
    {
        RealignScratch& rsc = sc.rsc;
        int ntid_ra = ntid_chunk;
        ReadSweep t_sweep(h.realign_capacity), n_sweep(h.realign_capacity);
        // The right breakpoint can lie one deletion length past the
        // anchor and its microhomology spans at most one more length.
        const int64_t last = norm_indels.empty() ? 0 : norm_indels.rbegin()->first.pos0 + 2 * kMaxIndelLen + 3;
        int64_t first = 0;
        const auto revisit = [&](bool tumor, int64_t lo, int64_t hi, auto&& body) {
            auto& sweep = tumor ? t_sweep : n_sweep;
            auto* file = tumor ? h.tf.get() : h.nf.get();
            auto* index = tumor ? h.ti.get() : h.ni.get();
            const int id = tumor ? tid : ntid_ra;
            if (!sweep.visit<true>(h.sequence(file), file, index, id, ch.has_umi, tumor, first, last, lo, hi, body))
                for_each_read_window(h.sequence(file), empty_cache, file, index, id, ch.has_umi, b, lo, hi, body);
        };
        for (auto& kv : norm_indels) {
            auto& lc = kv.second;
            if (lc.t_ss_alt + lc.t_k_dup < 2 || lc.t_k_dup > 0) continue;
            auto sc0 = score_somatic_locus(lc, ch);
            if (sc0.ll_somatic - sc0.ll_null < 3.5) continue;
            // Keep GERMLINE/ARTIFACT_SHARED candidates with t_alt >= 3 and low normal VAF (< 0.20) for realignment ahead of TiN EM.
            const bool clear_germ_n = (lc.n_dp >= 15 && lc.n_alt * 5 >= lc.n_dp);
            const bool skip_gs = (sc0.filter == FilterCode::GERMLINE || sc0.filter == FilterCode::ARTIFACT_SHARED)
                && (lc.t_ss_alt + lc.t_k_dup < 3 || clear_germ_n);
            if (sc0.post < 1e-4 && (skip_gs || sc0.filter == FilterCode::ARTIFACT_MAPQ || sc0.filter == FilterCode::LOW_EV)) continue;
            int64_t pos0 = kv.first.pos0;
            first = std::max<int64_t>(0, pos0 - 2);
            const std::string& ra = kv.first.ref;
            const std::string& aa = kv.first.alt;
            int idiff = std::abs(static_cast<int>(aa.size()) - static_cast<int>(ra.size()));
            if (idiff <= 0 || idiff > kMaxIndelLen) continue;
            const bool is_del_ra = (ra.size() > aa.size());
            const bool split_del = (is_del_ra && idiff >= kMinClipIndelLen);
            const bool split_ins = (!is_del_ra && idiff >= kMinClipIndelLen);
            int mhom_ra = 0;
            if (split_del && pos0 + 1 >= rs0) {
                while (mhom_ra < idiff && pos0 + 1 + mhom_ra + idiff < rs0 + rlen
                       && ref[static_cast<size_t>(pos0 + 1 + mhom_ra - rs0)] == ref[static_cast<size_t>(pos0 + 1 + idiff + mhom_ra - rs0)]) {
                    ++mhom_ra;
                }
            } else if (split_ins && pos0 + 1 >= rs0 && aa.size() >= static_cast<size_t>(idiff) + 1) {
                const size_t isz = static_cast<size_t>(idiff);
                while (mhom_ra < idiff && pos0 + 1 + mhom_ra < rs0 + rlen
                       && ref[static_cast<size_t>(pos0 + 1 + mhom_ra - rs0)] == aa[1 + (static_cast<size_t>(mhom_ra) % isz)]) {
                    ++mhom_ra;
                }
            }
            const int64_t rbp_base = split_del ? (pos0 + idiff) : pos0;
            const int64_t ah_shift = split_del ? -static_cast<int64_t>(idiff) : static_cast<int64_t>(idiff);
            const int64_t flank = std::max<int64_t>(200, static_cast<int64_t>(idiff) + mhom_ra + 120);
            int64_t h_beg = std::max(rs0, pos0 - flank);
            int64_t h_end = std::min(rs0 + rlen, pos0 + static_cast<int64_t>(ra.size()) + flank);
            if (pos0 < h_beg + 20 || pos0 + static_cast<int64_t>(ra.size()) + 20 > h_end) continue;
            std::string rh_s = ref.substr(static_cast<size_t>(h_beg - rs0), static_cast<size_t>(h_end - h_beg));
            size_t loff = static_cast<size_t>(pos0 - h_beg);
            std::string ah_s = rh_s.substr(0, loff) + aa + rh_s.substr(loff + ra.size());
            sc.rh.resize(rh_s.size());
            sc.ah.resize(ah_s.size());
            std::vector<uint8_t>& rh = sc.rh;
            std::vector<uint8_t>& ah = sc.ah;
            for (std::size_t i = 0; i < rh_s.size(); ++i) {
                int b_i = base_to_idx(rh_s[i]);
                rh[i] = (b_i >= 0) ? static_cast<uint8_t>(b_i) : 4u;
            }
            for (std::size_t i = 0; i < ah_s.size(); ++i) {
                int b_i = base_to_idx(ah_s[i]);
                ah[i] = (b_i >= 0) ? static_cast<uint8_t>(b_i) : 4u;
            }
            auto rh_hp = homopolymer_runs(rh_s);
            auto ah_hp = homopolymer_runs(ah_s);
            std::array<std::vector<uint8_t>, 2> nh{};
            std::array<std::vector<uint8_t>, 2> nh_hp{};
            int n_nh = 0;
            if (has_normal && h.nf && h.ni && ntid_ra >= 0) {
                auto norm_n_indel = [&](int64_t anc0, bool is_del_n, int dlen_n, const std::string& iseq_n, NormIndelKey& out_nk) -> bool {
                    if (anc0 < rs0 || anc0 >= rs0 + rlen) return false;
                    std::string nr, na;
                    if (is_del_n) {
                        if (dlen_n <= 0 || anc0 + 1 + dlen_n > rs0 + rlen) return false;
                        nr = ref.substr(static_cast<size_t>(anc0 - rs0), static_cast<size_t>(1 + dlen_n));
                        na = nr.substr(0, 1);
                    } else {
                        if (iseq_n.empty()) return false;
                        nr = ref.substr(static_cast<size_t>(anc0 - rs0), 1);
                        na = nr + iseq_n;
                    }
                    int64_t p_n = anc0;
                    normalize_indel(ref, rs0, p_n, nr, na);
                    out_nk = NormIndelKey{p_n, std::move(nr), std::move(na)};
                    return true;
                };
                std::map<NormIndelKey, int> n_comp_cnt;
                int n_tot_ra_n = 0;
                auto tally_n_ind = [&](const ReadView& rv) -> bool {
                    if (!realignable(rv.qlen, rv.resolve_mq(false))) return true;
                    ++n_tot_ra_n;
                    const uint32_t* cig = rv.cigar;
                    const uint32_t nc = rv.n_cigar;
                    const uint8_t* sq = rv.seq;
                    int64_t rp = rv.pos; int32_t qp = 0;
                    for (uint32_t ci = 0; ci < nc; ++ci) {
                        const int op = bam_cigar_op(cig[ci]);
                        const int ln = static_cast<int>(bam_cigar_oplen(cig[ci]));
                        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) { rp += ln; qp += ln; }
                        else if (op == BAM_CSOFT_CLIP) { qp += ln; }
                        else if (op == BAM_CREF_SKIP) { rp += ln; }
                        else if (op == BAM_CINS) {
                            if (ln > 0 && ln <= kMaxIndelLen && rp >= pos0 - 6 && rp <= pos0 + static_cast<int64_t>(ra.size()) + 16) {
                                std::string iseq(static_cast<size_t>(ln), 'N');
                                for (int j = 0; j < ln && qp + j < rv.qlen; ++j) {
                                    int ib = seq4_to_idx(bam_seqi(sq, qp + j));
                                    if (ib >= 0) iseq[static_cast<size_t>(j)] = idx_to_base(ib);
                                }
                                NormIndelKey cnk;
                                if (norm_n_indel(rp - 1, false, 0, iseq, cnk) && (cnk < kv.first || kv.first < cnk)) {
                                    n_comp_cnt[cnk] += 1;
                                }
                            }
                            qp += ln;
                        } else if (op == BAM_CDEL) {
                            if (ln > 0 && ln <= kMaxIndelLen && rp >= pos0 - 6 && rp <= pos0 + static_cast<int64_t>(ra.size()) + 16) {
                                NormIndelKey cnk;
                                if (norm_n_indel(rp - 1, true, ln, std::string{}, cnk) && (cnk < kv.first || kv.first < cnk)) {
                                    n_comp_cnt[cnk] += 1;
                                }
                            }
                            rp += ln;
                        }
                        if (rp > pos0 + static_cast<int64_t>(ra.size()) + 20) break;
                    }
                    return true;
                };
                auto npit = ra_n_pool.ranges.find(pos0);
                if (npit != ra_n_pool.ranges.end()) {
                    for (std::size_t ri_i = npit->second.first; ri_i < npit->second.second; ++ri_i) {
                        tally_n_ind(ra_n_pool.view(ri_i));
                    }
                } else {
                    revisit(false, std::max<int64_t>(0, pos0 - 2), pos0 + 3, tally_n_ind);
                }
                std::vector<std::pair<int, NormIndelKey>> top_n;
                for (const auto& nk_kv : n_comp_cnt) {
                    if (nk_kv.second >= 4 && nk_kv.second * 4 >= std::max(16, n_tot_ra_n)) top_n.emplace_back(nk_kv.second, nk_kv.first);
                }
                std::sort(top_n.begin(), top_n.end(), [](const auto& a, const auto& b_i) {
                    return a.first != b_i.first ? (a.first > b_i.first) : (a.second < b_i.second);
                });
                for (const auto& item : top_n) {
                    if (n_nh >= 2) break;
                    const auto& cnk = item.second;
                    const int64_t np0 = cnk.pos0;
                    if (np0 < h_beg + 8 || np0 + static_cast<int64_t>(cnk.ref.size()) > h_end - 8) continue;
                    std::string nh_s = rh_s.substr(0, static_cast<size_t>(np0 - h_beg)) + cnk.alt
                                     + rh_s.substr(static_cast<size_t>(np0 - h_beg + static_cast<int64_t>(cnk.ref.size())));
                    nh[n_nh].resize(nh_s.size());
                    for (size_t i = 0; i < nh_s.size(); ++i) {
                        int b_i = base_to_idx(nh_s[i]);
                        nh[n_nh][i] = (b_i >= 0) ? static_cast<uint8_t>(b_i) : 4u;
                    }
                    nh_hp[n_nh] = homopolymer_runs(nh_s);
                    ++n_nh;
                }
            }
            int band = realign_band_half(idiff);
            auto realign_bam = [&](samFile* sf, hts_idx_t* si_idx, int tid_use, bool is_tum,
                                   LocusCollapsed& out_lc, int32_t& out_ref, int32_t& out_alt) {
                out_ref = out_alt = 0;
                out_lc.obs.clear();
                out_lc.disc_alleles.clear();
                out_lc.n_dup_tot = 0;
                if (!sf || !si_idx || tid_use < 0) return;
                std::vector<RawReadObs> ra_raw;
                std::vector<uint8_t>& rseq = sc.rseq;
                std::vector<uint8_t>& rqual = sc.rqual;
                const RealignPool& pool = is_tum ? ra_t_pool : ra_n_pool;
                auto eval_region = [&](int64_t qbeg, int64_t qend, bool rbp_lclip_only) {
                    auto handle_ra = [&](const ReadView& rv) -> bool {
                        const int32_t ql = rv.qlen;
                        const int mq = static_cast<int>(rv.resolve_mq(is_tum));
                        if (!realignable(ql, mq)) return true;
                        const uint32_t* cig = rv.cigar;
                        const uint32_t nc = rv.n_cigar;
                        const uint32_t lsc_ci = (nc > 1 && bam_cigar_op(cig[0]) == BAM_CHARD_CLIP) ? 1u : 0u;
                        const int lead_sc = (nc > 0 && bam_cigar_op(cig[lsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[lsc_ci])) : 0;
                        const uint32_t rsc_ci = (nc > 1 && bam_cigar_op(cig[nc - 1]) == BAM_CHARD_CLIP) ? (nc - 2u) : (nc - 1u);
                        const int tail_sc = (nc > 0 && bam_cigar_op(cig[rsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[rsc_ci])) : 0;
                        int center_rh = 0, center_ah = 0;
                        if (rbp_lclip_only) {
                            if (lead_sc < kMinClipLen || rv.pos < rbp_base || rv.pos > rbp_base + 2 + mhom_ra) return true;
                            center_rh = static_cast<int>((rv.pos - lead_sc) - h_beg);
                            center_ah = static_cast<int>((rv.pos + ah_shift - lead_sc) - h_beg);
                        } else {
                            int64_t est_s = rv.pos - lead_sc;
                            int64_t est_e = rv.rend + tail_sc;
                            int64_t req_end = split_del ? (pos0 + 1) : (pos0 + static_cast<int64_t>(ra.size()));
                            if (pos0 < est_s + 2 || req_end > est_e - 2) return true;
                            center_rh = static_cast<int>(est_s - h_beg);
                            center_ah = (split_ins && lead_sc >= kMinClipLen && rv.pos >= pos0 && rv.pos <= pos0 + 2 + mhom_ra)
                                ? static_cast<int>((rv.pos + ah_shift - lead_sc) - h_beg)
                                : center_rh;
                        }
                        int q_lo = 0, q_hi = ql;
                        int eff_center_rh = center_rh, eff_center_ah = center_ah;
                        int q_anc_cigar = -1;
                        uint32_t ci_anc_cigar = 0; int64_t rp_anc_cigar = rv.pos; int32_t qp_anc_cigar = 0;
                        if (!rbp_lclip_only && (rv.pos < h_beg + 4 || rv.rend > h_end - 4)) {
                            const int64_t loc_pad = std::max<int64_t>(55, static_cast<int64_t>(idiff) + 35);
                            const int64_t r_lo_t = std::max(h_beg + 4, pos0 - loc_pad);
                            const int64_t r_hi_t = std::min(h_end - 4, pos0 + static_cast<int64_t>(ra.size()) + loc_pad);
                            int64_t rp_c = rv.pos; int qp_c = 0;
                            int q_lo_f = -1, q_hi_f = -1;
                            int64_t r_at_qlo = r_lo_t;
                            for (uint32_t ci = 0; ci < nc; ++ci) {
                                const int op = bam_cigar_op(cig[ci]);
                                const int ln = static_cast<int>(bam_cigar_oplen(cig[ci]));
                                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                                    if (q_lo_f < 0 && rp_c + ln > r_lo_t) {
                                        const int64_t off = std::max<int64_t>(0, r_lo_t - rp_c);
                                        q_lo_f = qp_c + static_cast<int>(off);
                                        r_at_qlo = rp_c + off;
                                    }
                                    if (q_anc_cigar < 0 && rp_c + ln > pos0) {
                                        q_anc_cigar = qp_c + static_cast<int>(std::max<int64_t>(0, pos0 - rp_c));
                                        ci_anc_cigar = ci; rp_anc_cigar = rp_c; qp_anc_cigar = qp_c;
                                    }
                                    if (rp_c < r_hi_t) {
                                        q_hi_f = qp_c + static_cast<int>(std::min<int64_t>(ln, r_hi_t - rp_c));
                                    }
                                    rp_c += ln; qp_c += ln;
                                } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                                    if (q_lo_f >= 0 && rp_c < r_hi_t) q_hi_f = qp_c + ln;
                                    qp_c += ln;
                                } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                                    if (q_lo_f < 0 && rp_c + ln > r_lo_t) { q_lo_f = qp_c; r_at_qlo = rp_c + ln; }
                                    if (q_anc_cigar < 0 && rp_c + ln > pos0) { q_anc_cigar = qp_c; ci_anc_cigar = ci; rp_anc_cigar = rp_c; qp_anc_cigar = qp_c; }
                                    rp_c += ln;
                                }
                                if (rp_c >= r_hi_t && q_anc_cigar >= 0) break;
                            }
                            if (q_lo_f < 0 || q_hi_f <= q_lo_f) return true;
                            q_lo = std::clamp(q_lo_f, 0, ql);
                            q_hi = std::clamp(q_hi_f, q_lo, ql);
                            eff_center_rh = static_cast<int>(r_at_qlo - h_beg) - q_lo;
                            eff_center_ah = eff_center_rh;
                            if (eff_center_rh + q_hi > static_cast<int>(rh.size()) - 4) q_hi = std::max(q_lo, static_cast<int>(rh.size()) - 4 - eff_center_rh);
                            if (eff_center_ah + q_hi > static_cast<int>(ah.size()) - 4) q_hi = std::max(q_lo, static_cast<int>(ah.size()) - 4 - eff_center_ah);
                        } else {
                            if (center_rh < 4) q_lo = std::max(q_lo, 4 - center_rh);
                            if (center_ah < 4) q_lo = std::max(q_lo, 4 - center_ah);
                            if (center_rh + q_hi > static_cast<int>(rh.size()) - 4) q_hi = std::max(q_lo, static_cast<int>(rh.size()) - 4 - center_rh);
                            if ((split_del || split_ins || rbp_lclip_only) && center_ah + q_hi > static_cast<int>(ah.size()) - 4) {
                                q_hi = std::max(q_lo, static_cast<int>(ah.size()) - 4 - center_ah);
                            }
                        }
                        const int sl = q_hi - q_lo;
                        if (sl < 20) return true;
                        rseq.resize(static_cast<std::size_t>(sl));
                        rqual.resize(static_cast<std::size_t>(sl));
                        const uint8_t* sq = rv.seq;
                        const uint8_t* qq = rv.qual;
                        const bool has_q = (rv.has_qual != 0);
                        for (int i = 0; i < sl; ++i) {
                            int bi = seq4_to_idx(bam_seqi(sq, q_lo + i));
                            rseq[static_cast<std::size_t>(i)] = (bi >= 0) ? static_cast<uint8_t>(bi) : 4u;
                            rqual[static_cast<std::size_t>(i)] = bam_bq_at(qq, q_lo + i, ql, has_q);
                        }
                        float sr = align_read_to_hap(rseq.data(), rqual.data(), sl, rh.data(), rh_hp.data(), static_cast<int>(rh.size()), eff_center_rh + q_lo, band, -6.9f, -1.386f, rsc);
                        for (int nj = 0; nj < n_nh; ++nj) {
                            float sn = align_read_to_hap(rseq.data(), rqual.data(), sl, nh[nj].data(), nh_hp[nj].data(), static_cast<int>(nh[nj].size()), eff_center_rh + q_lo, band, -6.9f, -1.386f, rsc);
                            if (sn > sr) sr = sn;
                        }
                        float sa = align_read_to_hap(rseq.data(), rqual.data(), sl, ah.data(), ah_hp.data(), static_cast<int>(ah.size()), eff_center_ah + q_lo, band, -6.9f, -1.386f, rsc);
                        if (std::abs(sa - sr) < 1.5f) return true;
                        if (rbp_lclip_only && sa <= sr) return true;
                        const int32_t al = (sa > sr) ? 1 : 0;
                        const uint16_t fl = rv.flag;
                        const Hash128 qh = hash_bytes_128(rv.qname, rv.qn_len);
                        const Hash128 mol_h = (rv.has_mi != 0) ? rv.mih : qh;
                        const uint8_t f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
                        const uint8_t is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
                        const uint8_t is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
                        // Compute exact base quality, read-end, soft-clip, and mismatch covariates at pos0
                        int q_anc = (q_anc_cigar >= 0) ? std::clamp(q_anc_cigar, 0, ql - 1) : std::clamp(static_cast<int>(pos0 - (rv.pos - lead_sc)), 0, ql - 1);
                        int bq_end = std::min(ql, q_anc + std::max(1, std::min(idiff, 8)));
                        int bq_sum = 0;
                        for (int qi = q_anc; qi < bq_end; ++qi) bq_sum += bam_bq_at(qq, qi, ql, has_q);
                        const uint8_t bq = static_cast<uint8_t>(std::clamp(bq_sum / std::max(1, bq_end - q_anc), 0, kMaxPhredScore));
                        const int ed = std::min(q_anc, ql - 1 - q_anc);
                        int cd = 999;
                        bool eff_clip = false;
                        if (lead_sc > 0 && !(al == 1 && (rbp_lclip_only || (rv.pos >= pos0 - 2 && rv.pos <= rbp_base + 2 + mhom_ra)))) {
                            cd = std::min(cd, static_cast<int>(std::abs(pos0 - rv.pos)));
                            eff_clip = true;
                        }
                        if (tail_sc > 0 && !(al == 1 && rv.rend >= pos0 - 2 && rv.rend <= pos0 + static_cast<int64_t>(ra.size()) + 2 + mhom_ra)) {
                            cd = std::min(cd, static_cast<int>(std::abs(pos0 - rv.rend)));
                            eff_clip = true;
                        }
                        double nm_tot_f = 0.0; int aln_len = 0;
                        if (is_tum) {
                            const int64_t nm_w_lo = std::max(rs0, pos0 - 150);
                            const int64_t nm_w_hi = std::min(rs0 + rlen, pos0 + 151);
                            uint32_t ci_s = 0; int64_t rp = rv.pos; int qp = 0;
                            if (q_anc_cigar >= 0) {
                                ci_s = ci_anc_cigar; rp = rp_anc_cigar; qp = qp_anc_cigar;
                                while (ci_s > 0 && rp > nm_w_lo) {
                                    --ci_s; const int op_b = bam_cigar_op(cig[ci_s]); const int ln_b = static_cast<int>(bam_cigar_oplen(cig[ci_s]));
                                    if (op_b == BAM_CMATCH || op_b == BAM_CEQUAL || op_b == BAM_CDIFF) { rp -= ln_b; qp -= ln_b; }
                                    else if (op_b == BAM_CINS || op_b == BAM_CSOFT_CLIP) { qp -= ln_b; }
                                    else if (op_b == BAM_CDEL || op_b == BAM_CREF_SKIP) { rp -= ln_b; }
                                }
                            }
                            for (uint32_t ci = ci_s; ci < nc; ++ci) {
                                const int op = bam_cigar_op(cig[ci]);
                                const int ln = static_cast<int>(bam_cigar_oplen(cig[ci]));
                                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                                    const int64_t ks = std::max<int64_t>(0, nm_w_lo - rp);
                                    const int64_t ke = std::min<int64_t>(ln, std::min<int64_t>(nm_w_hi - rp, std::max<int32_t>(0, ql - qp)));
                                    for (int64_t k = ks; k < ke; ++k) {
                                        const int64_t g = rp + k;
                                        const int rb_g = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
                                        const int qb_g = seq4_to_idx(bam_seqi(sq, qp + static_cast<int>(k)));
                                        if (rb_g >= 0 && qb_g >= 0 && qb_g != rb_g) nm_tot_f += 1.0;
                                        ++aln_len;
                                    }
                                    rp += ln; qp += ln;
                                } else if (op == BAM_CINS) {
                                    if (rp >= nm_w_lo && rp < nm_w_hi && std::abs(rp - pos0) > 2 + mhom_ra) nm_tot_f += static_cast<double>(ln) * germ_indel_keep_weight(npd, rp - 1, ln);
                                    qp += ln;
                                } else if (op == BAM_CDEL) {
                                    if (rp + ln > nm_w_lo && rp < nm_w_hi && std::abs(rp - pos0) > 2 + mhom_ra) nm_tot_f += static_cast<double>(ln) * germ_indel_keep_weight(npd, rp - 1, -ln);
                                    rp += ln;
                                } else if (op == BAM_CSOFT_CLIP) { qp += ln; }
                                else if (op == BAM_CREF_SKIP) { rp += ln; }
                                if (rp >= nm_w_hi) break;
                            }
                        }
                        ra_raw.push_back({mol_h, qh, al, rv.mi_strand, rv.has_mi, bq,
                                          static_cast<uint8_t>(std::clamp(mq, 0, kMaxSamMapq)),
                                          f1r2, is_rev, bin_end(ed), bin_clip(cd, eff_clip),
                                          bin_nm(static_cast<int>(std::lround(nm_tot_f)), std::max(1, aln_len)), is_r2, static_cast<uint8_t>(!has_q)});
                        return true;
                    };
                    if (!rbp_lclip_only) {
                        auto pit = pool.ranges.find(pos0);
                        if (pit != pool.ranges.end()) {
                            for (std::size_t ri_i = pit->second.first; ri_i < pit->second.second; ++ri_i) {
                                handle_ra(pool.view(ri_i));
                            }
                            return;
                        }
                    }
                    revisit(is_tum, std::max<int64_t>(0, qbeg), qend, handle_ra);
                };
                eval_region(pos0 - 2, pos0 + 3, false);
                if (split_del || split_ins) eval_region(rbp_base, rbp_base + 3 + mhom_ra, true);
                // Deduplicate exact same read record (qh, is_r2) if spanned both eval_region windows
                if (ra_raw.size() > 1) {
                    std::sort(ra_raw.begin(), ra_raw.end(), [](const RawReadObs& a, const RawReadObs& c) {
                        if (a.qh != c.qh) return a.qh < c.qh;
                        if (a.is_r2 != c.is_r2) return a.is_r2 < c.is_r2;
                        return a.allele > c.allele;
                    });
                    std::size_t w = 1;
                    for (std::size_t i = 1; i < ra_raw.size(); ++i) {
                        if (ra_raw[i].qh == ra_raw[w - 1].qh && ra_raw[i].is_r2 == ra_raw[w - 1].is_r2) continue;
                        ra_raw[w++] = ra_raw[i];
                    }
                    ra_raw.resize(w);
                }
                collapse_observations(ra_raw, 2, out_lc);
                for (const auto& o : out_lc.obs) {
                    if (o.allele == 1) ++out_alt;
                    else if (o.allele == 0) ++out_ref;
                }
            };
            int32_t tr = 0, ta = 0;
            realign_bam(h.tf.get(), h.ti.get(), tid, true, t_lc, tr, ta);
            const int32_t orig_t_dp = lc.t_ss_ref + lc.t_ss_alt;
            const int32_t orig_t_alt = lc.t_ss_alt;
            if (orig_t_dp > 0 && (tr + ta) * 10 >= orig_t_dp * 7) {
                // Only prune/rebuild when >= 70% of spanning molecules resolve unambiguously (prevents repeat survivorship bias)
                if (ta < orig_t_alt || tr > lc.t_ss_ref) {
                    reset_tumor_cov_counts(lc);
                    for (const auto& o : t_lc.obs) {
                        if (o.allele == 1) accumulate_cov(lc, o, true);
                        else if (o.allele == 0) accumulate_cov(lc, o, false);
                    }
                }
            }
            if (has_normal && ntid_ra >= 0) {
                int32_t nr = 0, na = 0;
                realign_bam(h.nf.get(), h.ni.get(), ntid_ra, false, n_lc, nr, na);
                if (nr + na >= 4) {
                    lc.n_dp = std::max(lc.n_dp, nr + na);
                    lc.n_alt = std::max(lc.n_alt, na);
                }
            }
        }
    }

    for (auto& kv : norm_indels) {
        if (kv.second.t_ss_alt + kv.second.t_k_dup < 2) continue;
        ingest_candidate_compact(
            out, iv.chrom, iv.seg_id, kv.first.pos0,
            &kv.first.ref, &kv.first.alt, kv.second,
            ch, ictx
        );
    }
    out.shrink_compact();
}

inline void process_chunk(
    ThreadHandles& h,
    const Interval& iv,
    const ChannelModel& ch,
    const IngestCtx* ictx,
    bool has_normal,
    ChunkOut& out,
    CalStats* cal_out = nullptr,
    DeferredChunk* deferred = nullptr,
    bool* n_saw_mi_out = nullptr,
    uint64_t* call_tdp_hist = nullptr,
    const NormalContigData* npd = nullptr
) {
    int tid = sam_hdr_name2tid(h.th.get(), iv.chrom.c_str());
    if (tid < 0) return;
    const int64_t L = iv.end0 - iv.start0;
    if (L <= 0) return;
    constexpr int64_t kPad = 512;
    constexpr int64_t kRightIndelPad = 260;
    const int64_t Lext = L + kRightIndelPad;
    const int64_t Lclip = Lext + kMaxIndelLen;
    const int64_t Lsv = Lext + kMaxSvDelLen;
    const int64_t rs0 = std::max<int64_t>(0, iv.start0 - kPad);
    ThreadScratch& sc = h.sc;
    fetch_ref_and_idx(h.fai.get(), iv.chrom, rs0, iv.start0 + Lsv + kPad, sc.ref, sc.ref_idx);
    build_ref_packed(sc.ref, sc.ref_p0, sc.ref_p1);
    const std::string& ref = sc.ref;
    const int8_t* __restrict__ ref_idx_p = sc.ref_idx.data();
    const uint8_t* __restrict__ ref_p0 = sc.ref_p0.data();
    const uint8_t* __restrict__ ref_p1 = sc.ref_p1.data();
    const int64_t rlen = static_cast<int64_t>(ref.size());
    const int64_t rs_end = rs0 + rlen;
    const int64_t ref_off0 = iv.start0 - rs0;
    const std::size_t Lu = static_cast<std::size_t>(L);
    const std::size_t Lextu = static_cast<std::size_t>(Lext);
    const std::size_t Lclipu = static_cast<std::size_t>(Lclip);

    // Depth bins (100 kb) for GC-corrected LRR
    constexpr int64_t kBinBp = 100000;
    const int n_bins = static_cast<int>((L + kBinBp - 1) / kBinBp);
    out.depth_bins.resize(static_cast<std::size_t>(n_bins));
    for (int bi = 0; bi < n_bins; ++bi) {
        auto& db = out.depth_bins[static_cast<std::size_t>(bi)];
        db.seg_id = iv.seg_id;
        db.chrom = iv.chrom;
        db.start0 = iv.start0 + static_cast<int64_t>(bi) * kBinBp;
        db.end0 = std::min(iv.end0, db.start0 + kBinBp);
        uint32_t gc = 0, acgt = 0;
        const int64_t g0 = db.start0 - rs0;
        const int64_t g1 = db.end0 - rs0;
        for (int64_t gi = g0; gi < g1; ++gi) {
            const int8_t rb = ref_idx_p[gi];
            if (rb >= 0) {
                ++acgt;
                if (rb == 1 || rb == 2) ++gc;
            }
        }
        db.gc_bases = gc;
        db.acgt_bases = acgt;
    }

    sc.event.assign(Lclipu, PositionMarks{});
    auto& marks = sc.event;
    uint16_t* __restrict__ n_indel = nullptr;
    if (has_normal) {
        sc.p_n_indel.assign(Lextu, 0);
        n_indel = sc.p_n_indel.data();
    }
    sc.is_germ_alt.assign(Lu, 255);
    std::vector<uint8_t>& is_germ_alt = sc.is_germ_alt;
    std::vector<int64_t> lclip_cands;
    // L2-resident power-of-two Pass-1 sliding ring buffers (dynamically resized for long reads)
    constexpr std::size_t kInitP1Ring = 16384;
    std::size_t t_rsz = kInitP1Ring, t_rmask = t_rsz - 1;
    sc.r_t_cnt.reset(t_rsz);
    sc.r_t_clean.reset(t_rsz);
    sc.r_t_hq_alt.assign(t_rsz, 0);
    sc.r_t_dref_hi.assign(t_rsz, 0);
    int64_t t_flush = 0;
    int32_t cur_t_ref_hi = 0;

    std::size_t n_rsz = has_normal ? kInitP1Ring : 0;
    std::size_t n_rmask = (n_rsz > 0) ? (n_rsz - 1) : 0;
    if (has_normal) {
        sc.r_n_cnt.reset(n_rsz);
        sc.r_n_clean.reset(n_rsz);
        sc.r_n_dref_hi.assign(n_rsz, 0);
    }
    int64_t n_flush = 0;
    int32_t cur_n_ref_hi = 0;
    int64_t n_germ_done = 0;
    int32_t cur_n_germ_ref = 0;

    auto grow_t_ring = [&](int64_t need_off) {
        if (need_off < t_flush + static_cast<int64_t>(t_rsz) - 2) return;
        std::size_t nsz = t_rsz;
        while (static_cast<int64_t>(nsz) <= need_off - t_flush + 2) nsz <<= 1;
        std::size_t nm = nsz - 1;
        sc.r_t_cnt.expand(t_flush, nsz);
        sc.r_t_clean.expand(t_flush, nsz);
        std::vector<uint8_t> nhq(nsz, 0);
        std::vector<int32_t> ndr(nsz, 0);
        for (int64_t off = t_flush; off < t_flush + static_cast<int64_t>(t_rsz); ++off) {
            std::size_t os = static_cast<std::size_t>(off) & t_rmask;
            std::size_t ns = static_cast<std::size_t>(off) & nm;
            nhq[ns] = sc.r_t_hq_alt[os];
            ndr[ns] = sc.r_t_dref_hi[os];
        }
        sc.r_t_hq_alt.swap(nhq); sc.r_t_dref_hi.swap(ndr);
        t_rsz = nsz; t_rmask = nm;
    };
    auto grow_n_ring = [&](int64_t need_off) {
        if (!has_normal || need_off < n_flush + static_cast<int64_t>(n_rsz) - 2) return;
        std::size_t nsz = n_rsz;
        while (static_cast<int64_t>(nsz) <= need_off - n_flush + 2) nsz <<= 1;
        std::size_t nm = nsz - 1;
        sc.r_n_cnt.expand(n_flush, nsz);
        sc.r_n_clean.expand(n_flush, nsz);
        std::vector<int32_t> ndr(nsz, 0);
        for (int64_t off = n_flush; off < n_flush + static_cast<int64_t>(n_rsz); ++off) {
            std::size_t os = static_cast<std::size_t>(off) & n_rmask;
            std::size_t ns = static_cast<std::size_t>(off) & nm;
            ndr[ns] = sc.r_n_dref_hi[os];
        }
        sc.r_n_dref_hi.swap(ndr);
        n_rsz = nsz; n_rmask = nm;
    };

    auto sat16 = [](uint32_t v) noexcept -> uint32_t { return (v < 65535u) ? v : 65535u; };

    sc.ra_t_pool.clear();
    sc.ra_n_pool.clear();
    // Bound deferred calibration realign pools to keep concurrent chunks within tight RSS.
    const std::size_t ra_cap = (deferred != nullptr) ? (static_cast<std::size_t>(256u) * 1024u) : kMaxTileCacheBytes;
    sc.ra_t_pool.max_bytes = ra_cap;
    sc.ra_n_pool.max_bytes = ra_cap;
    const bool use_umi = ch.has_umi || (cal_out != nullptr);
    sc.snv_id.assign(static_cast<std::size_t>(kTileBp), -1);
    sc.ind_id.assign(static_cast<std::size_t>(kTileBp), -1);

    std::map<std::pair<int64_t, int>, std::vector<RawReadObs>> t_sv_sa;
    std::vector<SvSaHit> sv_hits_buf;

    // Helpers shared across tiles
    auto accumulate_cov = [](LocusCounts& lc, const CollapsedObs& o, bool is_alt) { accumulate_cov_obs(lc, o, is_alt); };

    struct NormIndelRaw {
        bool is_del = false;
        bool has_ref_obs = false;
        int32_t t_alt_raw = 0;
        int32_t n_nearby_indel = 0;
        int32_t t_other_alt = 0;
        BreakpointColumn t_obs, n_obs;
    };
    struct SavedIndObs {
        IndelTable tbl;
        std::vector<RawReadObs> t_obs;
        std::vector<RawReadObs> n_obs;
    };
    auto make_norm_key = [&](int64_t anc, bool is_del, int dlen, const std::string& iseq, NormIndelKey& nk) -> bool {
        if (anc < rs0 || anc >= rs0 + rlen) return false;
        int64_t npos = anc;
        std::string ra, aa;
        if (is_del) {
            if (dlen < 1 || dlen > kMaxIndelLen || anc + 1 + dlen > rs0 + rlen) return false;
            ra = ref.substr(static_cast<std::size_t>(anc - rs0), static_cast<std::size_t>(1 + dlen));
            aa = ref.substr(static_cast<std::size_t>(anc - rs0), 1);
        } else {
            if (iseq.empty() || static_cast<int>(iseq.size()) > kMaxIndelLen) return false;
            ra = ref.substr(static_cast<std::size_t>(anc - rs0), 1);
            aa = ra + iseq;
        }
        for (char c : ra) if (base_to_idx(c) < 0) return false;
        for (char c : aa) if (base_to_idx(c) < 0) return false;
        if (ra == aa) return false;
        normalize_indel(ref, rs0, npos, ra, aa);
        if (npos < iv.start0 || npos >= iv.end0) return false;
        nk = {npos, std::move(ra), std::move(aa)};
        return true;
    };
    auto nearby_n_indel = [&](int64_t p0) -> int32_t {
        if (!has_normal) return 0;
        int32_t mx = 0;
        int64_t off = p0 - iv.start0;
        for (int d = -3; d <= 3; ++d) {
            if (off + d >= 0 && off + d < Lext) {
                mx = std::max<int32_t>(mx, static_cast<int32_t>(n_indel[static_cast<std::size_t>(off + d)]));
            }
        }
        return mx;
    };
    auto dedup_read_obs = [](std::vector<RawReadObs>& v) {
        if (v.size() <= 1) return;
        auto prio = [](int32_t a) noexcept -> int { return (a == 1) ? 0 : ((a == 2) ? 1 : 2); };
        std::sort(v.begin(), v.end(), [&](const RawReadObs& a, const RawReadObs& b_o) {
            if (a.has_mi != b_o.has_mi) return a.has_mi < b_o.has_mi;
            if (a.mol_h != b_o.mol_h) return a.mol_h < b_o.mol_h;
            if (a.mi_strand != b_o.mi_strand) return a.mi_strand < b_o.mi_strand;
            if (a.qh != b_o.qh) return a.qh < b_o.qh;
            if (a.is_r2 != b_o.is_r2) return a.is_r2 < b_o.is_r2;
            return prio(a.allele) < prio(b_o.allele);
        });
        std::size_t w = 1;
        for (std::size_t i = 1; i < v.size(); ++i) {
            const auto& p = v[w - 1];
            const auto& c = v[i];
            if (c.has_mi == p.has_mi && c.mol_h == p.mol_h && c.mi_strand == p.mi_strand
                && c.qh == p.qh && c.is_r2 == p.is_r2) continue;
            v[w++] = c;
        }
        v.resize(w);
    };
    // Helper computing nm_tot & aln_len with 64-bit packed-ref XOR fast path
    auto scan_local_nm_ci = [&](const uint8_t* seq, int32_t qlen, const uint32_t* cigar, uint32_t nc,
                                uint32_t ci_cur, int64_t rp_cur, int32_t qp_cur,
                                int64_t center_g, int64_t half_w, bool is_tumor, int32_t own_slen,
                                double& out_nm_f, int& out_aln, double& own_contrib) {
        out_nm_f = 0.0; out_aln = 0; own_contrib = 0.0;
        if (!is_tumor) return;
        const int64_t w_lo = std::max(rs0, center_g - half_w);
        const int64_t w_hi = std::min(rs0 + rlen, center_g + half_w + 1);
        uint32_t ci_s = ci_cur;
        int64_t rp_s = rp_cur;
        int32_t qp_s = qp_cur;
        while (ci_s > 0 && rp_s > w_lo) {
            --ci_s;
            const int op = bam_cigar_op(cigar[ci_s]);
            const int ln = static_cast<int>(bam_cigar_oplen(cigar[ci_s]));
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) { rp_s -= ln; qp_s -= ln; }
            else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) { qp_s -= ln; }
            else if (op == BAM_CDEL || op == BAM_CREF_SKIP) { rp_s -= ln; }
        }
        const uint8_t* germ_p = is_germ_alt.data();
        int64_t rp = rp_s; int32_t qp = qp_s;
        for (uint32_t ci = ci_s; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = static_cast<int>(bam_cigar_oplen(cigar[ci]));
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                const int64_t ks = std::max<int64_t>(0, w_lo - rp);
                const int64_t ke = std::min<int64_t>(ln, std::min<int64_t>(w_hi - rp, std::max<int32_t>(0, qlen - qp)));
                if (ks < ke) {
                    out_aln += static_cast<int>(ke - ks);
                    int64_t k = ks;
                    auto lnm_sc = [&](int64_t kk) {
                        const int64_t g = rp + kk;
                        const int rb = static_cast<int>(ref_idx_p[g - rs0]);
                        const int qb = seq4_to_idx(bam_seqi(seq, qp + static_cast<int32_t>(kk)));
                        if (rb >= 0 && qb >= 0 && qb != rb) {
                            const bool gmask = (g >= iv.start0 && g < iv.end0 && germ_p[static_cast<std::size_t>(g - iv.start0)] == static_cast<uint8_t>(qb));
                            if (!gmask) out_nm_f += 1.0;
                        }
                    };
                    if (k < ke && ((qp + k) & 1)) { lnm_sc(k); ++k; }
                    while (k + 16 <= ke) {
                        if (!match16_exact_acgt(seq, qp + static_cast<int32_t>(k), ref_p0, ref_p1, rp + k - rs0)) {
                            for (int j = 0; j < 16; ++j) lnm_sc(k + j);
                        }
                        k += 16;
                    }
                    for (; k < ke; ++k) lnm_sc(k);
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                if (rp >= w_lo && rp < w_hi) {
                    const int64_t anc_i = rp - 1;
                    const double kw = (is_tumor && has_normal) ? germ_indel_keep_weight(npd, anc_i, ln) : 1.0;
                    const double c_w = static_cast<double>(ln) * kw;
                    out_nm_f += c_w;
                    if (own_slen > 0 && anc_i == center_g && ln == own_slen) own_contrib = c_w;
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                if (rp + ln > w_lo && rp < w_hi) {
                    const int64_t anc_i = rp - 1;
                    const double kw = (is_tumor && has_normal) ? germ_indel_keep_weight(npd, anc_i, -ln) : 1.0;
                    const double c_w = static_cast<double>(ln) * kw;
                    out_nm_f += c_w;
                    if (own_slen < 0 && anc_i == center_g && -ln == own_slen) own_contrib = c_w;
                }
                rp += ln;
            } else if (op == BAM_CSOFT_CLIP) qp += ln;
            else if (op == BAM_CREF_SKIP) rp += ln;
            if (rp >= w_hi) break;
        }
    };
    [[maybe_unused]] auto scan_read_nm = [&](const uint8_t* seq, int32_t qlen_m, const uint32_t* cig, uint32_t nc, int64_t rstart,
                            bool is_tumor, int64_t& sc_left, int64_t& sc_right, bool& has_clip, int& nm_tot, int& aln_len) {
        sc_left = -1; sc_right = -1; has_clip = false; nm_tot = 0; aln_len = 0;
        const uint8_t* germ_p = is_germ_alt.data();
        int64_t rp = rstart;
        int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cig[ci]);
            const int ln = bam_cigar_oplen(cig[ci]);
            if (op == BAM_CSOFT_CLIP) {
                has_clip = true;
                if (ci == 0) sc_left = rstart;
                else sc_right = rp;
                qp += ln;
            } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                if (is_tumor && qlen_m > 0) {
                    const int64_t k_lim = std::min<int64_t>(ln, std::max<int32_t>(0, qlen_m - qp));
                    const int64_t k_s = std::clamp<int64_t>(rs0 - rp, 0, k_lim);
                    const int64_t k_e = std::clamp<int64_t>(rs_end - rp, k_s, k_lim);
                    int64_t k = k_s;
                    auto nm_scalar = [&](int64_t kk) {
                        const int64_t g = rp + kk;
                        const int rb = static_cast<int>(ref_idx_p[g - rs0]);
                        const int qb = seq4_to_idx(bam_seqi(seq, qp + static_cast<int32_t>(kk)));
                        if (rb >= 0 && qb >= 0) {
                            ++aln_len;
                            if (rb != qb) {
                                const bool gmask = (g >= iv.start0 && g < iv.end0 && germ_p[static_cast<std::size_t>(g - iv.start0)] == static_cast<uint8_t>(qb));
                                if (!gmask) ++nm_tot;
                            }
                        }
                    };
                    if (k < k_e && ((qp + k) & 1)) { nm_scalar(k); ++k; }
                    while (k + 16 <= k_e) {
                        if (match16_exact_acgt(seq, qp + static_cast<int32_t>(k), ref_p0, ref_p1, rp + k - rs0)) {
                            aln_len += 16;
                        } else {
                            for (int j = 0; j < 16; ++j) nm_scalar(k + j);
                        }
                        k += 16;
                    }
                    for (; k < k_e; ++k) nm_scalar(k);
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                const double kw = (is_tumor && has_normal) ? germ_indel_keep_weight(npd, rp - 1, ln) : 1.0;
                if (is_tumor) nm_tot += static_cast<int>(std::lround(static_cast<double>(ln) * kw));
                qp += ln;
            } else if (op == BAM_CDEL) {
                const double kw = (is_tumor && has_normal) ? germ_indel_keep_weight(npd, rp - 1, -ln) : 1.0;
                if (is_tumor) nm_tot += static_cast<int>(std::lround(static_cast<double>(ln) * kw));
                rp += ln;
            } else if (op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }
    };
    auto build_read_meta = [&](const ReadView& rv, bool is_tumor, bool& has_mi, Hash128& mih, uint8_t& mis,
                               Hash128& qh, Hash128& mol_h, uint8_t& mq, uint8_t& f1r2, uint8_t& is_rev, uint8_t& is_r2,
                               int64_t& sc_left, int64_t& sc_right, bool& has_clip, int& nm_tot, int& aln_len) {
        const uint16_t fl = rv.flag;
        has_mi = (rv.has_mi != 0); mih = rv.mih; mis = rv.mi_strand;
        mq = rv.resolve_mq(is_tumor);
        f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
        is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
        is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
        qh = hash_bytes_128(rv.qname, rv.qn_len);
        mol_h = has_mi ? mih : qh;
        scan_read_nm(rv.seq, rv.qlen, rv.cigar, rv.n_cigar, rv.pos, is_tumor, sc_left, sc_right, has_clip, nm_tot, aln_len);
    };

    std::map<NormIndelKey, LocusCounts> norm_indels;
    std::map<NormIndelKey, NormIndelRaw> raw_indels;
    std::vector<std::pair<NormIndelKey, RawReadObs>> pending_n_lclip;
    std::map<int64_t, SavedIndObs> saved_ind_obs;

    // Single-pass iterators with 1-read lookahead (zero redundant BGZF decode across Pass 1, Pass 2, lclip, realign)
    bam1_t* tb = h.b.get();
    bam1_t* nb = h.b2.get();
    Bam1Ptr fb_holder(bam_init1());
    bam1_t* fb = fb_holder.get(); // separate record for rare uncached streaming fallback while t_itr/n_itr hold lookahead
    HtsItrPtr t_itr(sam_itr_queryi(h.ti.get(), tid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.start0 + Lsv)));
    h.t_stream.query(h.tf.get(), h.ti.get(), tid, iv.start0, iv.start0 + Lsv);
    bool t_has = t_itr && (h.t_stream.next(h.tf.get(), t_itr, tb) >= 0);

    int ntid_chunk = -1;
    HtsItrPtr n_itr;
    bool n_has = false;
    if (has_normal && h.nf && h.ni) {
        ntid_chunk = sam_hdr_name2tid(h.nh.get(), iv.chrom.c_str());
        if (ntid_chunk >= 0) {
            n_itr.reset(sam_itr_queryi(h.ni.get(), ntid_chunk, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.start0 + Lclip)));
            h.n_stream.query(h.nf.get(), h.ni.get(), ntid_chunk, iv.start0, iv.start0 + Lclip);
            n_has = n_itr && (h.n_stream.next(h.nf.get(), n_itr, nb) >= 0);
        }
    }
    ChunkCalState cal_st;
    const bool do_cal = cal_out && t_itr;
    if (do_cal) cal_st.init(sc, *cal_out, iv.start0, iv.end0, rs0, ntid_chunk >= 0, !has_normal);
    bool local_n_saw_mi = false;
    sc.t_win.reset(iv.start0, iv.start0);
    sc.n_win.active = false;
    if (ntid_chunk >= 0) sc.n_win.reset(iv.start0, iv.start0);

    auto ingest_tumor_read = [&](bam1_t* b, int64_t& max_rend_out, bool push_cache) {
        const uint16_t fl = b->core.flag;
        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) return;
        bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
        int mq = 0;
        if (use_umi) {
            const bool want_mq = (b->core.qual != 0);
            FastAuxTags tags = want_mq ? scan_bam_aux_fast<true, true>(b) : scan_bam_aux_fast<true, false>(b);
            decode_umi_from_aux(tags, has_mi, mih, mis);
            if (do_cal && b->core.pos >= iv.start0 && b->core.pos < iv.end0) cal_st.observe_dup_diag(0, b, has_mi);
            if (!has_mi && (fl & BAM_FDUP)) return;
            mq = want_mq ? effective_mapq_from_aux(b, tags.as, tags.xs) : 0;
        } else {
            if (do_cal && b->core.pos >= iv.start0 && b->core.pos < iv.end0) cal_st.observe_dup_diag(0, b, false);
            if (fl & BAM_FDUP) return;
            mq = effective_mapq(b);
        }
        const int64_t rstart = b->core.pos;
        if (do_cal && rstart < iv.end0) cal_st.add_tumor_read(b, has_mi, mih, mis, mq);
        if (mq >= 25 && rstart >= iv.start0 && rstart < iv.end0) {
            const int bi = static_cast<int>((rstart - iv.start0) / kBinBp);
            out.depth_bins[static_cast<std::size_t>(bi)].t_reads += 1;
        }
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) return;
        const uint8_t* __restrict__ seq = bam_get_seq(b);
        const uint8_t* __restrict__ qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        const uint32_t* __restrict__ cigar = bam_get_cigar(b);
        const uint32_t nc = b->core.n_cigar;
        const int64_t rend_est = (nc == 1 && (bam_cigar_op(cigar[0]) == BAM_CMATCH || bam_cigar_op(cigar[0]) == BAM_CEQUAL || bam_cigar_op(cigar[0]) == BAM_CDIFF))
            ? (rstart + bam_cigar_oplen(cigar[0]))
            : bam_endpos(b);
        grow_t_ring(std::min(L, rend_est - iv.start0));
        auto& t_cnt = sc.r_t_cnt;
        auto& t_clean = sc.r_t_clean;
        uint8_t* __restrict__ t_hq = sc.r_t_hq_alt.data();
        int32_t* __restrict__ t_dr = sc.r_t_dref_hi.data();
        const bool mq30_q = has_qual && (mq >= 30);
        const bool mq1_q = has_qual && (mq >= 1);
        bool has_sv_clip = false, has_sv_cigar_del = false;
        int64_t rp = rstart;
        int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                const int64_t k_lim = std::min<int64_t>(ln, std::max<int32_t>(0, qlen - qp));
                const int64_t k_s = std::clamp<int64_t>(iv.start0 - rp, 0, k_lim);
                const int64_t k_e = std::clamp<int64_t>(iv.end0 - rp, k_s, k_lim);
                if (mq30_q) {
                    int64_t k = k_s;
                    auto t_sc = [&](int64_t kk) {
                        const int32_t qidx = qp + static_cast<int32_t>(kk);
                        const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                        if (qb < 0) return;
                        const int64_t off = rp + kk - iv.start0;
                        const std::size_t sl = static_cast<std::size_t>(off) & t_rmask;
                        const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                        t_cnt.add(idx4);
                        const uint8_t qr = qual[qidx];
                        const int bq = (qr == 0xff) ? 0 : static_cast<int>(qr);
                        if (bq >= 20) t_clean.add(idx4);
                        if (bq >= 8) {
                            const int8_t rb = ref_idx_p[ref_off0 + off];
                            if (rb >= 0 && qb != rb && t_hq[sl] < 2) ++t_hq[sl];
                        }
                    };
                    if (k_e - k_s >= 8) {
                        if ((qp + k) & 1) { t_sc(k); ++k; }
                        int64_t run_s = -1;
                        while (k + 16 <= k_e) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const int64_t g = rp + k;
                            const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                            const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                            if (qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                if (run_s < 0) run_s = g - iv.start0;
                                k += 16;
                                continue;
                            }
                            if (qual8_ge<20>(qw0) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                if (run_s < 0) run_s = g - iv.start0;
                            } else {
                                if (run_s >= 0) { ++t_dr[static_cast<std::size_t>(run_s) & t_rmask]; --t_dr[static_cast<std::size_t>(g - iv.start0) & t_rmask]; run_s = -1; }
                                for (int j = 0; j < 8; ++j) t_sc(k + j);
                            }
                            if (qual8_ge<20>(qw1) && match8_exact_acgt(seq, qidx + 8, ref_p0, ref_p1, g + 8 - rs0)) {
                                if (run_s < 0) run_s = g + 8 - iv.start0;
                            } else {
                                if (run_s >= 0) { ++t_dr[static_cast<std::size_t>(run_s) & t_rmask]; --t_dr[static_cast<std::size_t>(g + 8 - iv.start0) & t_rmask]; run_s = -1; }
                                for (int j = 8; j < 16; ++j) t_sc(k + j);
                            }
                            k += 16;
                        }
                        if (k + 8 <= k_e) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const int64_t g = rp + k;
                            if (qual8_ge<20>(load_u64_unaligned(qual + qidx)) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                if (run_s < 0) run_s = g - iv.start0;
                                k += 8;
                            }
                        }
                        if (k + 4 <= k_e) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const int64_t g = rp + k;
                            if (qual4_ge<20>(qual + qidx) && match4_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                if (run_s < 0) run_s = g - iv.start0;
                                k += 4;
                            }
                        }
                        if (run_s >= 0) {
                            ++t_dr[static_cast<std::size_t>(run_s) & t_rmask];
                            --t_dr[static_cast<std::size_t>(rp + k - iv.start0) & t_rmask];
                        }
                    }
                    for (; k < k_e; ++k) t_sc(k);
                } else if (mq1_q) {
                    for (int64_t k = k_s; k < k_e; ++k) {
                        const int32_t qidx = qp + static_cast<int32_t>(k);
                        const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                        if (qb < 0) continue;
                        const int64_t off = rp + k - iv.start0;
                        const std::size_t sl = static_cast<std::size_t>(off) & t_rmask;
                        const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                        t_cnt.add(idx4);
                        const uint8_t qr = qual[qidx];
                        const int bq = (qr == 0xff) ? 0 : static_cast<int>(qr);
                        if (bq >= 8) {
                            const int8_t rb = ref_idx_p[ref_off0 + off];
                            if (rb >= 0 && qb != rb && t_hq[sl] < 2) ++t_hq[sl];
                        }
                    }
                } else {
                    for (int64_t k = k_s; k < k_e; ++k) {
                        const int32_t qidx = qp + static_cast<int32_t>(k);
                        const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                        if (qb < 0) continue;
                        const std::size_t sl = static_cast<std::size_t>(rp + k - iv.start0) & t_rmask;
                        const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                        t_cnt.add(idx4);
                    }
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                const int64_t anc = rp - 1;
                if (mq >= 5 && anc >= iv.start0 && anc < iv.start0 + Lext && marks[anc - iv.start0].indel < 4) {
                    ++marks[anc - iv.start0].indel;
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                const int64_t anc = rp - 1;
                if (mq >= 5 && anc >= iv.start0 && anc < iv.start0 + Lext) {
                    if (marks[anc - iv.start0].indel < 4) ++marks[anc - iv.start0].indel;
                    if (!h.score_snvs && ln > kLongestPairedGap && marks[anc - iv.start0].deletion < 4) ++marks[anc - iv.start0].deletion;
                    if (ln > kLongestPairedGap && ln <= kMaxSvDelLen) has_sv_cigar_del = true;
                }
                rp += ln;
            } else if (op == BAM_CSOFT_CLIP) {
                if (ln >= kMinClipLen) {
                    const bool is_lead = (ci == 0) || (ci == 1 && bam_cigar_op(cigar[0]) == BAM_CHARD_CLIP);
                    const bool is_trail = (ci + 1 == nc) || (ci + 2 == nc && bam_cigar_op(cigar[ci + 1]) == BAM_CHARD_CLIP);
                    if (mq >= 5) {
                        if (is_lead && rp >= iv.start0 && rp < iv.start0 + Lclip && marks[static_cast<std::size_t>(rp - iv.start0)].t_left < 2) {
                            ++marks[static_cast<std::size_t>(rp - iv.start0)].t_left;
                        }
                        if (is_trail && rp - 1 >= iv.start0 && rp - 1 < iv.start0 + Lext && marks[static_cast<std::size_t>(rp - 1 - iv.start0)].t_right < 2) {
                            ++marks[static_cast<std::size_t>(rp - 1 - iv.start0)].t_right;
                        }
                    }
                    if (is_lead || is_trail) has_sv_clip = true;
                }
                qp += ln;
            } else if (op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }
        const int64_t rend = (rp > rstart) ? rp : (rstart + 1);
        if (rend > max_rend_out) max_rend_out = rend;
        if (push_cache) {
            const char* qn = bam_get_qname(b);
            sc.t_win.push(rstart, rend, fl, qlen, cigar, nc, seq, qual, has_qual,
                          qn, fast_qname_len(b, qn), static_cast<uint8_t>(mq), has_mi, mih, mis);
        }
        if (has_sv_clip || has_sv_cigar_del) {
            sv_hits_buf.clear();
            if (has_sv_clip) extract_sa_del_hits(b, iv.chrom.c_str(), iv.chrom.size(), sv_hits_buf);
            if (has_sv_cigar_del) extract_cigar_del_hits(b, kLongestPairedGap, sv_hits_buf);
            if (!sv_hits_buf.empty()) {
                int mq_sp = effective_mapq_split(b);
                const char* qn = bam_get_qname(b);
                Hash128 qh = hash_bytes_128(qn, std::strlen(qn));
                Hash128 mol_h = has_mi ? mih : qh;
                uint8_t f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
                uint8_t is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
                uint8_t is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
                const uint8_t* nm_tag = bam_aux_get(b, "NM");
                int p_nm = nm_tag ? std::max(0, static_cast<int>(bam_aux2i(nm_tag))) : 0;
                int bs = 0;
                for (int32_t j = 0; j < qlen; ++j) bs += bam_bq_at(qual, j, qlen, has_qual);
                uint8_t mbq = static_cast<uint8_t>(std::clamp(bs / qlen, 0, kMaxPhredScore));
                for (const auto& ht : sv_hits_buf) {
                    if (ht.anc < rs0 || ht.anc + 1 + ht.dlen > rs0 + rlen) continue;
                    int64_t npos = ht.anc;
                    while (npos > rs0 && ref[static_cast<std::size_t>(npos - rs0)] == ref[static_cast<std::size_t>(npos + ht.dlen - rs0)]) --npos;
                    if (npos < iv.start0 || npos >= iv.end0) continue;
                    uint8_t mq_u = static_cast<uint8_t>(std::clamp(std::min(mq_sp, ht.sa_mq), 0, kMaxSamMapq));
                    int ed = std::min(ht.q_split, std::max(0, qlen - 1 - ht.q_split));
                    const int eff_nm = (ht.sa_aln == 0) ? std::max(0, p_nm - ht.dlen) : (p_nm + ht.sa_nm);
                    uint8_t nmb = bin_nm(eff_nm, std::max(1, ht.p_aln + ht.sa_aln));
                    t_sv_sa[{npos, ht.dlen}].push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi),
                        mbq, mq_u, f1r2, is_rev, bin_end(ed), bin_clip(999, false), nmb, is_r2, static_cast<uint8_t>(!has_qual)});
                }
            }
        }
    };

    auto ingest_normal_read = [&](bam1_t* b) {
        const uint16_t fl = b->core.flag;
        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) return;
        const int raw_mq = std::clamp(static_cast<int>(b->core.qual), 0, kMaxSamMapq);
        bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
        int mq = raw_mq;
        if (use_umi) {
            if (raw_mq >= 25) {
                FastAuxTags tags = scan_bam_aux_fast<true, true>(b);
                decode_umi_from_aux(tags, has_mi, mih, mis);
                if (has_mi) local_n_saw_mi = true;
                if (do_cal && b->core.pos >= iv.start0 && b->core.pos < iv.end0) cal_st.observe_dup_diag(1, b, has_mi);
                if (!has_mi && (fl & BAM_FDUP)) return;
                mq = effective_mapq_from_aux(b, tags.as, tags.xs);
            } else {
                parse_umi_tag(b, has_mi, mih, mis);
                if (has_mi) local_n_saw_mi = true;
                if (!has_mi && (fl & BAM_FDUP)) return;
            }
        } else {
            if (do_cal && b->core.pos >= iv.start0 && b->core.pos < iv.end0) cal_st.observe_dup_diag(1, b, false);
            if (fl & BAM_FDUP) return;
            if (raw_mq >= 25) mq = effective_mapq(b);
        }
        const int64_t rstart = b->core.pos;
        if (mq >= 25 && rstart >= iv.start0 && rstart < iv.end0) {
            const int bi = static_cast<int>((rstart - iv.start0) / kBinBp);
            out.depth_bins[static_cast<std::size_t>(bi)].n_reads += 1;
        }
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) return;
        const uint8_t* __restrict__ seq = bam_get_seq(b);
        const uint8_t* __restrict__ qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        const uint32_t* __restrict__ cigar = bam_get_cigar(b);
        const uint32_t nc = b->core.n_cigar;
        const int64_t rend_est = (nc == 1 && (bam_cigar_op(cigar[0]) == BAM_CMATCH || bam_cigar_op(cigar[0]) == BAM_CEQUAL || bam_cigar_op(cigar[0]) == BAM_CDIFF))
            ? (rstart + bam_cigar_oplen(cigar[0]))
            : bam_endpos(b);
        if (do_cal && mq >= 25 && rstart < iv.end0) cal_st.add_normal_read(b, mq, rend_est);
        grow_n_ring(std::min(L, rend_est - iv.start0));
        auto& n_cnt = sc.r_n_cnt;
        auto& n_clean = sc.r_n_clean;
        int32_t* __restrict__ n_dr = sc.r_n_dref_hi.data();
        const bool raw_mq5 = (raw_mq >= 5);
        const bool mq30 = (mq >= 30);
        int64_t rp = rstart;
        int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                if (raw_mq5) {
                    const int64_t k_lim = std::min<int64_t>(ln, std::max<int32_t>(0, qlen - qp));
                    const int64_t k_s = std::clamp<int64_t>(iv.start0 - rp, 0, k_lim);
                    const int64_t k_e = std::clamp<int64_t>(iv.end0 - rp, k_s, k_lim);
                    if (has_qual && mq30) {
                        int64_t k = k_s;
                        auto n_sc = [&](int64_t kk) {
                            const int32_t qidx = qp + static_cast<int32_t>(kk);
                            const uint8_t qr = qual[qidx];
                            const int bq = (qr == 0xff) ? 0 : static_cast<int>(qr);
                            if (bq < 10) return;
                            const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                            if (qb < 0) return;
                            const std::size_t sl = static_cast<std::size_t>(rp + kk - iv.start0) & n_rmask;
                            const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                            n_cnt.add(idx4);
                            if (bq >= 20) n_clean.add(idx4);
                        };
                        if (k_e - k_s >= 8) {
                            if ((qp + k) & 1) { n_sc(k); ++k; }
                            int64_t run_s = -1;
                            while (k + 16 <= k_e) {
                                const int32_t qidx = qp + static_cast<int32_t>(k);
                                const int64_t g = rp + k;
                                const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                                const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                                if (qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    if (run_s < 0) run_s = g - iv.start0;
                                    k += 16;
                                    continue;
                                }
                                if (qual8_ge<20>(qw0) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    if (run_s < 0) run_s = g - iv.start0;
                                } else {
                                    if (run_s >= 0) { ++n_dr[static_cast<std::size_t>(run_s) & n_rmask]; --n_dr[static_cast<std::size_t>(g - iv.start0) & n_rmask]; run_s = -1; }
                                    for (int j = 0; j < 8; ++j) n_sc(k + j);
                                }
                                if (qual8_ge<20>(qw1) && match8_exact_acgt(seq, qidx + 8, ref_p0, ref_p1, g + 8 - rs0)) {
                                    if (run_s < 0) run_s = g + 8 - iv.start0;
                                } else {
                                    if (run_s >= 0) { ++n_dr[static_cast<std::size_t>(run_s) & n_rmask]; --n_dr[static_cast<std::size_t>(g + 8 - iv.start0) & n_rmask]; run_s = -1; }
                                    for (int j = 8; j < 16; ++j) n_sc(k + j);
                                }
                                k += 16;
                            }
                            if (k + 8 <= k_e) {
                                const int32_t qidx = qp + static_cast<int32_t>(k);
                                const int64_t g = rp + k;
                                if (qual8_ge<20>(load_u64_unaligned(qual + qidx)) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    if (run_s < 0) run_s = g - iv.start0;
                                    k += 8;
                                }
                            }
                            if (k + 4 <= k_e) {
                                const int32_t qidx = qp + static_cast<int32_t>(k);
                                const int64_t g = rp + k;
                                if (qual4_ge<20>(qual + qidx) && match4_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    if (run_s < 0) run_s = g - iv.start0;
                                    k += 4;
                                }
                            }
                            if (run_s >= 0) {
                                ++n_dr[static_cast<std::size_t>(run_s) & n_rmask];
                                --n_dr[static_cast<std::size_t>(rp + k - iv.start0) & n_rmask];
                            }
                        }
                        for (; k < k_e; ++k) n_sc(k);
                    } else if (has_qual) {
                        for (int64_t k = k_s; k < k_e; ++k) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const uint8_t qr = qual[qidx];
                            const int bq = (qr == 0xff) ? 0 : static_cast<int>(qr);
                            if (bq < 10) continue;
                            const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                            if (qb < 0) continue;
                            const std::size_t sl = static_cast<std::size_t>(rp + k - iv.start0) & n_rmask;
                            const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                            n_cnt.add(idx4);
                        }
                    } else {
                        for (int64_t k = k_s; k < k_e; ++k) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                            if (qb < 0) continue;
                            const std::size_t sl = static_cast<std::size_t>(rp + k - iv.start0) & n_rmask;
                            const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                            n_cnt.add(idx4);
                        }
                    }
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                const int64_t anc = rp - 1;
                if (raw_mq5 && anc >= iv.start0 && anc < iv.start0 + Lext && n_indel[anc - iv.start0] < 65535) {
                    ++n_indel[anc - iv.start0];
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                const int64_t anc = rp - 1;
                if (raw_mq5 && anc >= iv.start0 && anc < iv.start0 + Lext && n_indel[anc - iv.start0] < 65535) {
                    ++n_indel[anc - iv.start0];
                }
                rp += ln;
            } else if (op == BAM_CSOFT_CLIP) {
                if (ln >= kMinClipLen && raw_mq5) {
                    const bool is_lead = (ci == 0) || (ci == 1 && bam_cigar_op(cigar[0]) == BAM_CHARD_CLIP);
                    const bool is_trail = (ci + 1 == nc) || (ci + 2 == nc && bam_cigar_op(cigar[ci + 1]) == BAM_CHARD_CLIP);
                    if (is_lead && rp >= iv.start0 && rp < iv.start0 + Lclip && marks[static_cast<std::size_t>(rp - iv.start0)].n_left < 2) {
                        ++marks[static_cast<std::size_t>(rp - iv.start0)].n_left;
                    }
                    if (is_trail && rp - 1 >= iv.start0 && rp - 1 < iv.start0 + Lext && marks[static_cast<std::size_t>(rp - 1 - iv.start0)].n_right < 2) {
                        ++marks[static_cast<std::size_t>(rp - 1 - iv.start0)].n_right;
                    }
                }
                qp += ln;
            } else if (op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }
        const int64_t rend = (rp > rstart) ? rp : (rstart + 1);
        {
            const char* qn = bam_get_qname(b);
            sc.n_win.push(rstart, rend, fl, qlen, cigar, nc, seq, qual, has_qual,
                          qn, fast_qname_len(b, qn), static_cast<uint8_t>(raw_mq), has_mi, mih, mis);
        }
    };

    // Collect candidate positions from any ultra-deep tile that exceeds kMaxTileCacheBytes and stream them after iterators close.
    std::vector<int64_t> def_snv_cands, def_ind_cands, def_lclip_cands;
    LocusCollapsed t_lc, n_lc;
    std::vector<int64_t> tile_snv, tile_ind, tile_lclip, tile_all;
    std::vector<std::vector<RawReadObs>> t_snv_obs, n_snv_obs, t_ind_obs, n_ind_obs;
    std::vector<IndelTable> ind_tables;
    int64_t t_max_rend = iv.start0;

    // Retain the trailing evidence of a streaming tile only until the next
    // tile can settle its left-normalized indels. A deferred tile can be much
    // deeper; keep its positions, then reconstruct just those pileups that
    // turn out to supply the canonical anchor of a split allele.
    enum class Pileups { streaming, deferred, anchors };
    ReadSweep t_pile(h.realign_capacity), n_pile(h.realign_capacity);
    auto process_snv_ind_batch = [&](
        const std::vector<int64_t>& snv_cands,
        const std::vector<int64_t>& ind_cands,
        const ChunkReadCache& t_cache_use,
        const ChunkReadCache& n_cache_use,
        int64_t id_base,
        int64_t id_len_snv,
        int64_t id_len_ind,
        Pileups mode
    ) {
        tile_all.clear();
        tile_all.reserve(snv_cands.size() + ind_cands.size());
        tile_all.insert(tile_all.end(), snv_cands.begin(), snv_cands.end());
        tile_all.insert(tile_all.end(), ind_cands.begin(), ind_cands.end());
        std::sort(tile_all.begin(), tile_all.end());
        tile_all.erase(std::unique(tile_all.begin(), tile_all.end()), tile_all.end());
        if (tile_all.empty()) return;

        std::vector<std::pair<int64_t, int64_t>> fetch_wins;
        if (tile_all.size() <= 160 && !t_cache_use.active) {
            for (int64_t p : tile_all) {
                if (!fetch_wins.empty() && p <= fetch_wins.back().second + 250) {
                    fetch_wins.back().second = std::max(fetch_wins.back().second, p + 1);
                } else {
                    fetch_wins.emplace_back(p, p + 1);
                }
            }
        } else {
            fetch_wins.emplace_back(tile_all.front(), tile_all.back() + 1);
        }

        if (sc.snv_id.size() < static_cast<std::size_t>(id_len_snv)) sc.snv_id.assign(static_cast<std::size_t>(id_len_snv), -1);
        if (sc.ind_id.size() < static_cast<std::size_t>(id_len_ind)) sc.ind_id.assign(static_cast<std::size_t>(id_len_ind), -1);
        int32_t* snv_id_p = sc.snv_id.data();
        int32_t* ind_id_p = sc.ind_id.data();
        for (std::size_t i = 0; i < snv_cands.size(); ++i) snv_id_p[static_cast<std::size_t>(snv_cands[i] - id_base)] = static_cast<int32_t>(i);
        for (std::size_t i = 0; i < ind_cands.size(); ++i) ind_id_p[static_cast<std::size_t>(ind_cands[i] - id_base)] = static_cast<int32_t>(i);

        t_snv_obs.resize(snv_cands.size());
        for (auto& v : t_snv_obs) v.clear();
        n_snv_obs.resize(has_normal ? snv_cands.size() : 0);
        for (auto& v : n_snv_obs) v.clear();
        ind_tables.assign(ind_cands.size(), IndelTable{});
        t_ind_obs.resize(ind_cands.size());
        for (auto& v : t_ind_obs) v.clear();
        n_ind_obs.resize(has_normal ? ind_cands.size() : 0);
        for (auto& v : n_ind_obs) v.clear();
        const bool paged = mode != Pileups::streaming;
        const bool repeat = paged && (fetch_wins.size() > 1 ||
            (mode == Pileups::deferred && ((!def_snv_cands.empty() && tile_all.back() < def_snv_cands.back()) ||
                                         (!def_ind_cands.empty() && tile_all.back() < def_ind_cands.back()))));
        const size_t n_columns = paged ? snv_cands.size() + ind_cands.size() : 0;
        PileupColumns t_pages(n_columns), n_pages(has_normal ? n_columns : 0);

        auto collect_one = [&](const ChunkReadCache& cache, samFile* sf, hts_idx_t* idx, int qtid, bool is_tumor) {
            if (qtid < 0) return;
            const int64_t* ap_p = tile_all.data();
            const std::size_t ap_n = tile_all.size();
            for (const auto& w : fetch_wins) {
                std::size_t pos_cur = static_cast<std::size_t>(std::lower_bound(ap_p, ap_p + ap_n, w.first) - ap_p);
                auto observe = [&](const ReadView& rv) -> bool {
                    const int64_t rstart = rv.pos;
                    const int64_t rend = rv.rend;
                    const int64_t lo = (rstart > w.first) ? rstart : w.first;
                    const int64_t hi = (rend < w.second) ? rend : w.second;
                    if (lo >= hi) return true;
                    while (pos_cur < ap_n && ap_p[pos_cur] < lo) ++pos_cur;
                    if (pos_cur >= ap_n) return false;
                    if (ap_p[pos_cur] >= hi) return true;

                    const uint16_t fl = rv.flag;
                    const bool has_mi = (rv.has_mi != 0);
                    const Hash128 mih = rv.mih;
                    const uint8_t mis = rv.mi_strand;
                    const int32_t qlen = rv.qlen;
                    const uint8_t* seq = rv.seq;
                    const uint8_t* qual = rv.qual;
                    const bool has_qual = (rv.has_qual != 0);
                    const uint32_t* cigar = rv.cigar;
                    const uint32_t nc = rv.n_cigar;
                    const uint8_t mq = rv.resolve_mq(is_tumor);
                    const uint8_t f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
                    const uint8_t is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
                    const uint8_t is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
                    const Hash128 qh = hash_bytes_128(rv.qname, rv.qn_len);
                    const Hash128 mol_h = has_mi ? mih : qh;
                    size_t read = 0;
                    auto& pages = is_tumor ? t_pages : n_pages;

                    int64_t sc_left = -1, sc_right = -1;
                    bool has_clip = false;
                    bool full_nm_cached = false;
                    double full_nm_f = 0.0;
                    int full_aln_len = 0;
                    if (nc > 0) {
                        const uint32_t l0 = (nc > 1 && bam_cigar_op(cigar[0]) == BAM_CHARD_CLIP) ? 1u : 0u;
                        if (bam_cigar_op(cigar[l0]) == BAM_CSOFT_CLIP && bam_cigar_oplen(cigar[l0]) >= 3) { sc_left = rstart; has_clip = true; }
                        const uint32_t r0 = (nc > 1 && bam_cigar_op(cigar[nc - 1]) == BAM_CHARD_CLIP) ? (nc - 2u) : (nc - 1u);
                        if (bam_cigar_op(cigar[r0]) == BAM_CSOFT_CLIP && bam_cigar_oplen(cigar[r0]) >= 3) { sc_right = rv.rend; has_clip = true; }
                    }

                    int64_t rp = rstart;
                    int32_t qp = 0;
                    std::size_t ip = pos_cur;
                    for (uint32_t ci = 0; ci < nc; ++ci) {
                        const int op = bam_cigar_op(cigar[ci]);
                        const int ln = bam_cigar_oplen(cigar[ci]);
                        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                            const int64_t k_s = std::max<int64_t>(0, lo - rp);
                            const int64_t k_e = std::min<int64_t>(ln, hi - rp);
                            if (k_s < k_e) {
                                const int64_t seg_lo = rp + k_s;
                                const int64_t seg_hi = rp + k_e;
                                while (ip < ap_n && ap_p[ip] < seg_lo) ++ip;
                                while (ip < ap_n && ap_p[ip] < seg_hi) {
                                    const int64_t g = ap_p[ip];
                                    const int32_t k = static_cast<int32_t>(g - rp);
                                    const int64_t loff = g - id_base;
                                    if (loff >= 0 && loff < id_len_snv && qp + k < qlen) {
                                        const int32_t sid = snv_id_p[static_cast<std::size_t>(loff)];
                                        if (sid >= 0) {
                                            const int qb = seq4_to_idx(bam_seqi(seq, qp + k));
                                            if (qb >= 0) {
                                                const int rb = static_cast<int>(ref_idx_p[g - rs0]);
                                                const uint8_t bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                                                const int ed = std::min(qp + k, qlen - 1 - (qp + k));
                                                int cd = 999;
                                                if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                                                if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                                                double loc_nm_f = 0.0, own_c = 0.0; int loc_aln = 0;
                                                if (rv.pos >= g - 150 && rv.rend <= g + 151) {
                                                    if (!full_nm_cached) {
                                                        scan_local_nm_ci(seq, qlen, cigar, nc, ci, rp, qp, g, 150, is_tumor, 0, full_nm_f, full_aln_len, own_c);
                                                        full_nm_cached = true;
                                                    }
                                                    loc_nm_f = full_nm_f; loc_aln = full_aln_len;
                                                } else {
                                                    scan_local_nm_ci(seq, qlen, cigar, nc, ci, rp, qp, g, 150, is_tumor, 0, loc_nm_f, loc_aln, own_c);
                                                }
                                                const int ex_nm = std::max(0, static_cast<int>(std::lround(loc_nm_f)) - (qb != rb ? 1 : 0));
                                                RawReadObs obs{mol_h, qh, qb, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                                                    bin_end(ed), bin_clip(cd, has_clip), bin_nm(ex_nm, std::max(1, loc_aln)), is_r2, static_cast<uint8_t>(!has_qual)};
                                                if (paged) pages.add(read, static_cast<size_t>(sid), obs);
                                                else if (is_tumor) t_snv_obs[static_cast<std::size_t>(sid)].push_back(obs);
                                                else n_snv_obs[static_cast<std::size_t>(sid)].push_back(obs);
                                            }
                                        }
                                    }
                                    if (loff >= 0 && loff < id_len_ind && qp + k < qlen) {
                                        const int32_t iid = ind_id_p[static_cast<std::size_t>(loff)];
                                        if (iid >= 0) {
                                            int32_t ial = 0;
                                            uint8_t bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                                            bool resolved_rclip = false;
                                            int clip_mm = 0, clip_chk = 0;
                                            if (k == ln - 1 && ci + 1 < nc) {
                                                int nop = bam_cigar_op(cigar[ci + 1]);
                                                int nln = bam_cigar_oplen(cigar[ci + 1]);
                                                if (nop == BAM_CINS && nln >= 1 && nln <= kMaxIndelLen) {
                                                    if (qp + ln + nln > qlen) {
                                                        ial = -1;
                                                    } else {
                                                        std::string key = "I:";
                                                        key.reserve(2 + static_cast<std::size_t>(nln));
                                                        int bq_sum = 0; bool ok = true;
                                                        for (int j = 0; j < nln; ++j) {
                                                            int ib = seq4_to_idx(bam_seqi(seq, qp + ln + j));
                                                            if (ib < 0) { ok = false; break; }
                                                            key.push_back(idx_to_base(ib));
                                                            bq_sum += bam_bq_at(qual, qp + ln + j, qlen, has_qual);
                                                        }
                                                        if (ok) {
                                                            ial = ind_tables[static_cast<std::size_t>(iid)].intern(key);
                                                            bq = static_cast<uint8_t>(std::clamp(bq_sum / nln, 0, kMaxPhredScore));
                                                        }
                                                    }
                                                } else if (nop == BAM_CDEL && nln >= 1 && nln <= kMaxIndelLen) {
                                                    ial = ind_tables[static_cast<std::size_t>(iid)].intern("D:" + std::to_string(nln));
                                                } else if (nop == BAM_CSOFT_CLIP && nln >= kMinClipLen && mq >= 5
                                                           && (ci + 2 == nc || (ci + 3 == nc && bam_cigar_op(cigar[ci + 2]) == BAM_CHARD_CLIP))) {
                                                    if (qp + ln + nln > qlen) {
                                                        ial = -1;
                                                    } else {
                                                        sc.cseq_buf.assign(static_cast<std::size_t>(nln), 'N');
                                                        for (int j = 0; j < nln; ++j) {
                                                            int ib = seq4_to_idx(bam_seqi(seq, qp + ln + j));
                                                            if (ib >= 0) sc.cseq_buf[static_cast<std::size_t>(j)] = idx_to_base(ib);
                                                        }
                                                        auto hit = resolve_right_clip_indel(sc.cseq_buf.data(), nln, ref, (g + 1) - rs0);
                                                        if (hit.valid) {
                                                            std::string key; int bq_len = 0; bool ok = true;
                                                            if (hit.is_del) {
                                                                key = "D:" + std::to_string(hit.len);
                                                                bq_len = hit.checked;
                                                            } else {
                                                                for (int j = 0; j < hit.len; ++j) {
                                                                    if (sc.cseq_buf[static_cast<std::size_t>(j)] == 'N') { ok = false; break; }
                                                                }
                                                                if (ok) {
                                                                    key = "I:" + sc.cseq_buf.substr(0, static_cast<std::size_t>(hit.len));
                                                                    bq_len = hit.len + hit.checked;
                                                                }
                                                            }
                                                            if (ok) {
                                                                ial = ind_tables[static_cast<std::size_t>(iid)].intern(key);
                                                                if (ial > 0 && bq_len > 0) {
                                                                    int bq_sum = 0;
                                                                    for (int j = 0; j < bq_len; ++j) bq_sum += bam_bq_at(qual, qp + ln + j, qlen, has_qual);
                                                                    bq = static_cast<uint8_t>(std::clamp(bq_sum / bq_len, 0, 60));
                                                                    resolved_rclip = true;
                                                                    clip_mm = hit.checked - hit.matches;
                                                                    clip_chk = hit.checked;
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                            if (ial >= 0) {
                                                int ed = std::min(qp + k, qlen - 1 - (qp + k));
                                                int cd = 999; bool eff_clip = has_clip; int ex_nm = 0; int eff_aln = 1;
                                                if (resolved_rclip) {
                                                    if (sc_left >= 0) cd = static_cast<int>(std::abs(g - sc_left));
                                                    eff_clip = (sc_left >= 0);
                                                    double loc_nm_f = 0.0, own_c = 0.0; int loc_aln = 0;
                                                    scan_local_nm_ci(seq, qlen, cigar, nc, ci, rp, qp, g, 150, is_tumor, 0, loc_nm_f, loc_aln, own_c);
                                                    ex_nm = static_cast<int>(std::lround(loc_nm_f)) + clip_mm;
                                                    eff_aln = std::max(1, loc_aln) + clip_chk;
                                                } else {
                                                    int own_len = (ial > 0 && k == ln - 1 && ci + 1 < nc) ? bam_cigar_oplen(cigar[ci + 1]) : 0;
                                                    if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                                                    if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                                                    int32_t own_slen = 0;
                                                    if (own_len > 0 && ci + 1 < nc) {
                                                        const int nop2 = bam_cigar_op(cigar[ci + 1]);
                                                        own_slen = (nop2 == BAM_CINS) ? own_len : ((nop2 == BAM_CDEL) ? -own_len : 0);
                                                    }
                                                    double loc_nm_f = 0.0, own_c = 0.0; int loc_aln = 0;
                                                    scan_local_nm_ci(seq, qlen, cigar, nc, ci, rp, qp, g, 150, is_tumor, own_slen, loc_nm_f, loc_aln, own_c);
                                                    ex_nm = std::max(0, static_cast<int>(std::lround(loc_nm_f - own_c)));
                                                    eff_aln = std::max(1, loc_aln);
                                                }
                                                RawReadObs obs{mol_h, qh, ial, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                                                    bin_end(ed), bin_clip(cd, eff_clip), bin_nm(ex_nm, eff_aln), is_r2, static_cast<uint8_t>(!has_qual)};
                                                if (paged) pages.add(read, snv_cands.size() + static_cast<size_t>(iid), obs);
                                                else if (is_tumor) t_ind_obs[static_cast<std::size_t>(iid)].push_back(obs);
                                                else n_ind_obs[static_cast<std::size_t>(iid)].push_back(obs);
                                            }
                                        }
                                    }
                                    ++ip;
                                }
                            }
                            rp += ln; qp += ln;
                        } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                            qp += ln;
                        } else if (op == BAM_CDEL) {
                            const int64_t seg_lo = std::max(lo, rp);
                            const int64_t seg_hi = std::min(hi, rp + ln);
                            if (seg_lo < seg_hi) {
                                while (ip < ap_n && ap_p[ip] < seg_lo) ++ip;
                                while (ip < ap_n && ap_p[ip] < seg_hi) {
                                    const int64_t g = ap_p[ip];
                                    const int64_t loff = g - id_base;
                                    if (loff >= 0 && loff < id_len_snv) {
                                        const int32_t sid = snv_id_p[static_cast<std::size_t>(loff)];
                                        if (sid >= 0) {
                                            const int ed = std::min(qp, std::max(0, qlen - 1 - qp));
                                            int cd = 999;
                                            if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                                            if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                                            RawReadObs obs{mol_h, qh, 4, mis, static_cast<uint8_t>(has_mi), 30, mq, f1r2, is_rev,
                                                bin_end(ed), bin_clip(cd, has_clip), uint8_t(2), is_r2, 0};
                                            if (paged) pages.add(read, static_cast<size_t>(sid), obs);
                                            else if (is_tumor) t_snv_obs[static_cast<std::size_t>(sid)].push_back(obs);
                                            else n_snv_obs[static_cast<std::size_t>(sid)].push_back(obs);
                                        }
                                    }
                                    ++ip;
                                }
                            }
                            rp += ln;
                        } else if (op == BAM_CREF_SKIP) {
                            rp += ln;
                        }
                    }
                    return true;
                };
                auto& sweep = is_tumor ? t_pile : n_pile;
                if ((!repeat && !sweep.it) ||
                    !sweep.visit<false>(h.sequence(sf), sf, idx, qtid, use_umi, is_tumor, w.first, iv.start0 + Lext,
                                        w.first, w.second, observe))
                    for_each_read_window(h.sequence(sf), cache, sf, idx, qtid, use_umi, fb, w.first, w.second, observe);
            }
        };

        collect_one(t_cache_use, h.tf.get(), h.ti.get(), tid, true);
        if (has_normal && h.nf && h.ni) {
            collect_one(n_cache_use, h.nf.get(), h.ni.get(), ntid_chunk, false);
        }

        // Clear only touched slots in snv_id / ind_id
        for (int64_t p : snv_cands) snv_id_p[static_cast<std::size_t>(p - id_base)] = -1;
        for (int64_t p : ind_cands) ind_id_p[static_cast<std::size_t>(p - id_base)] = -1;

        // Build SNV CandidateCalls immediately (freeing t_snv_obs/n_snv_obs per tile)
        for (std::size_t sid = 0; sid < snv_cands.size(); ++sid) {
            const int64_t g = snv_cands[sid];
            const int rb = static_cast<int>(ref_idx_p[g - rs0]);
            if (rb < 0) continue;
            auto t_page = t_pages.take(sid);
            auto n_page = n_pages.take(sid);
            auto& t_column = paged ? t_page : t_snv_obs[sid];
            auto& n_column = paged || !has_normal ? n_page : n_snv_obs[sid];
            collapse_observations(t_column, 5, t_lc);
            int cnt_dup[4] = {0, 0, 0, 0};
            int cnt_all[4] = {0, 0, 0, 0};
            for (const auto& o : t_lc.obs) {
                if (o.allele >= 0 && o.allele < 4) {
                    cnt_all[o.allele]++;
                    if (o.is_duplex) cnt_dup[o.allele]++;
                }
            }
            int best_a = -1;
            for (int a = 0; a < 4; ++a) {
                if (a == rb) continue;
                if (best_a < 0 || cnt_dup[a] > cnt_dup[best_a]
                    || (cnt_dup[a] == cnt_dup[best_a] && cnt_all[a] > cnt_all[best_a])) {
                    best_a = a;
                }
            }
            if (best_a < 0 || cnt_all[best_a] < 2) continue;
            LocusCounts lc;
            lc.is_indel = false;
            lc.has_normal = has_normal;
            lc.ref_idx = rb;
            lc.alt_idx = best_a;
            lc.hplen = homopolymer_len(ref, g - rs0);
            lc.rep_bin = tandem_repeat_bin(ref, g - rs0);
            lc.t_n_dup_tot = t_lc.n_dup_tot;
            for (int32_t da : t_lc.disc_alleles) if (da == best_a) lc.t_k_disc++;
            int n_all[4] = {0, 0, 0, 0};
            int n_del_span = 0;
            if (has_normal) {
                collapse_observations(n_column, 5, n_lc);
                for (const auto& o : n_lc.obs) {
                    if (o.allele >= 0 && o.allele < 4 && (o.is_duplex || ((o.no_qual || o.bq >= kMinNormalSnvBq) && (o.mq >= 5 || o.allele != rb)))) {
                        n_all[o.allele]++;
                        if (o.allele == rb) accumulate_norm_ref_geom(lc, o);
                    } else if (o.allele == 4 && o.mq >= 5) {
                        ++n_del_span;
                    }
                }
                lc.n_dp = n_all[0] + n_all[1] + n_all[2] + n_all[3] + n_del_span;
                lc.n_alt = n_all[best_a];
            }
            for (const auto& o : t_lc.obs) {
                if (o.allele == best_a) {
                    accumulate_cov(lc, o, true);
                } else if (o.allele == rb) {
                    accumulate_cov(lc, o, false);
                } else if (o.allele == 4) {
                    if (o.mq >= 20) lc.t_del_span++;
                } else if (o.allele >= 0 && o.allele < 4) {
                    bool is_germ_other = has_normal && lc.n_dp >= 10 && n_all[o.allele] * 5 >= lc.n_dp;
                    if (!is_germ_other && o.bq >= 20 && o.mq >= 20) lc.t_other_alt++;
                }
            }
            if (deferred != nullptr) {
                deferred->push_snv(g, iv.chrom, iv.seg_id, lc);
            } else {
                ingest_candidate_compact(
                    out, iv.chrom, iv.seg_id, g,
                    nullptr, nullptr, lc,
                    ch, *ictx
                );
            }
        }

        // Ingest ind_cands: short indels -> norm_indels, long indels -> raw_indels
        for (std::size_t iid = 0; iid < ind_cands.size(); ++iid) {
            const auto& tbl = ind_tables[iid];
            if (tbl.keys.empty()) continue;
            const int64_t anc = ind_cands[iid];
            if (anc < rs0 || anc >= rs0 + rlen) continue;
            auto t_page = t_pages.take(snv_cands.size() + iid);
            auto n_page = n_pages.take(snv_cands.size() + iid);
            auto& t_column = paged ? t_page : t_ind_obs[iid];
            auto& n_column = paged || !has_normal ? n_page : n_ind_obs[iid];
            const int n_al = static_cast<int>(tbl.keys.size()) + 1;
            std::vector<int> t_raw_cnt(static_cast<std::size_t>(n_al), 0);
            for (const auto& o : t_column) {
                if (o.allele >= 0 && o.allele < n_al) ++t_raw_cnt[static_cast<std::size_t>(o.allele)];
            }
            bool has_short = false, has_long = false;
            for (int a = 1; a < n_al; ++a) {
                if (t_raw_cnt[static_cast<std::size_t>(a)] < 1) continue;
                const std::string& key = tbl.keys[static_cast<std::size_t>(a - 1)];
                int idiff_a = (key[0] == 'D') ? std::stoi(key.substr(2)) : static_cast<int>(key.size() - 2);
                if (idiff_a < kMinClipIndelLen) {
                    if (t_raw_cnt[static_cast<std::size_t>(a)] >= 2) has_short = true;
                } else {
                    has_long = true;
                }
            }
            if (mode == Pileups::anchors) {
                // collapse_observations sorts its argument. Repeat the same
                // permutation, including ties, before relabeling the alleles.
                if (t_column.empty()) continue;
                if (has_short) {
                    collapse_observations(t_column, n_al, t_lc);
                    if (has_normal) collapse_observations(n_column, n_al, n_lc);
                }
                saved_ind_obs[anc] = SavedIndObs{std::move(ind_tables[iid]), std::move(t_column),
                                                 has_normal ? std::move(n_column) : std::vector<RawReadObs>{}};
                continue;
            }
            if (has_short || has_long) {
                int32_t n_near_anc = nearby_n_indel(anc);
                if (has_short) {
                    collapse_observations(t_column, n_al, t_lc);
                    std::vector<int> n_al_cnt;
                    int n_dp_loc = 0, n_any_ind = n_near_anc;
                    if (has_normal) {
                        collapse_observations(n_column, n_al, n_lc);
                        n_al_cnt.assign(static_cast<std::size_t>(n_al), 0);
                        int n_nonref = 0;
                        for (const auto& o : n_lc.obs) {
                            if (o.allele >= 0 && o.allele < n_al) {
                                n_al_cnt[static_cast<std::size_t>(o.allele)]++;
                                n_dp_loc++;
                                if (o.allele > 0) ++n_nonref;
                            }
                        }
                        n_any_ind = std::max(n_any_ind, n_nonref);
                    }
                    std::vector<int> t_al_cnt(static_cast<std::size_t>(n_al), 0);
                    for (const auto& o : t_lc.obs) if (o.allele >= 0 && o.allele < n_al) t_al_cnt[static_cast<std::size_t>(o.allele)]++;
                    int tot_alt_ind = 0;
                    for (int a = 1; a < n_al; ++a) tot_alt_ind += t_al_cnt[static_cast<std::size_t>(a)];
                    for (int a = 1; a < n_al; ++a) {
                        if (t_al_cnt[static_cast<std::size_t>(a)] < 2) continue;
                        const std::string& key = tbl.keys[static_cast<std::size_t>(a - 1)];
                        bool is_del = (key[0] == 'D');
                        int dlen = is_del ? std::stoi(key.substr(2)) : 0;
                        std::string iseq = is_del ? std::string{} : key.substr(2);
                        int idiff_a = is_del ? dlen : static_cast<int>(iseq.size());
                        if (idiff_a >= kMinClipIndelLen) continue;
                        NormIndelKey nk;
                        if (!make_norm_key(anc, is_del, dlen, iseq, nk)) continue;
                        auto& lc = norm_indels[nk];
                        bool first = (lc.t_ss_alt + lc.t_k_dup == 0);
                        if (first) {
                            lc.is_indel = true;
                            lc.is_del = is_del;
                            lc.has_normal = has_normal;
                            lc.hplen = homopolymer_len(ref, nk.pos0 - rs0);
                            lc.rep_bin = tandem_repeat_bin(ref, nk.pos0 - rs0, 4);
                            lc.indel_len = std::max(1, std::abs(static_cast<int>(nk.alt.size()) - static_cast<int>(nk.ref.size())));
                            lc.t_n_dup_tot = t_lc.n_dup_tot;
                            lc.n_dp = n_dp_loc;
                            lc.n_alt = has_normal ? n_al_cnt[static_cast<std::size_t>(a)] : 0;
                            lc.n_nearby_indel = n_any_ind;
                            if (has_normal) {
                                for (const auto& no : n_lc.obs) {
                                    if (no.allele == 0) accumulate_norm_ref_geom(lc, no);
                                }
                            }
                            lc.t_other_alt = std::max(0, tot_alt_ind - t_al_cnt[static_cast<std::size_t>(a)]);
                            for (const auto& o : t_lc.obs) {
                                if (o.allele == a) accumulate_cov(lc, o, true);
                                else if (o.allele == 0) accumulate_cov(lc, o, false);
                            }
                        } else {
                            for (const auto& o : t_lc.obs) if (o.allele == a) accumulate_cov(lc, o, true);
                            if (has_normal) lc.n_alt += n_al_cnt[static_cast<std::size_t>(a)];
                        }
                        if (t_cache_use.active) {
                            const int64_t qbeg = std::max<int64_t>(0, nk.pos0 - 2);
                            sc.ra_t_pool.snapshot_window(nk.pos0, t_cache_use, qbeg, nk.pos0 + 3);
                            if (has_normal && n_cache_use.active) {
                                sc.ra_n_pool.snapshot_window(nk.pos0, n_cache_use, qbeg, nk.pos0 + 3);
                            }
                        }
                    }
                }
                if (has_long) {
                    for (int a = 1; a < n_al; ++a) {
                        if (t_raw_cnt[static_cast<std::size_t>(a)] < 1) continue;
                        const std::string& key = tbl.keys[static_cast<std::size_t>(a - 1)];
                        bool is_del = (key[0] == 'D');
                        int dlen = is_del ? std::stoi(key.substr(2)) : 0;
                        std::string iseq = is_del ? std::string{} : key.substr(2);
                        int idiff_a = is_del ? dlen : static_cast<int>(iseq.size());
                        if (idiff_a < kMinClipIndelLen) continue;
                        NormIndelKey nk;
                        if (!make_norm_key(anc, is_del, dlen, iseq, nk)) continue;
                        if (!h.score_snvs && nk.span() <= kLongestPairedGap) continue;
                        auto& ri = raw_indels[nk];
                        ri.is_del = is_del;
                        ri.t_alt_raw += t_raw_cnt[static_cast<std::size_t>(a)];
                        ri.n_nearby_indel = std::max(ri.n_nearby_indel, std::max(n_near_anc, nearby_n_indel(nk.pos0)));
                        const int64_t noff = nk.pos0 - iv.start0;
                        const bool canon_in_cands = (noff >= 0 && noff < Lext && marks[static_cast<std::size_t>(noff)].candidate != 0);
                        const bool copy_ref = !ri.has_ref_obs && (anc == nk.pos0 || !canon_in_cands);
                        if (copy_ref) ri.has_ref_obs = true;
                        for (const auto& o : t_column) {
                            if (o.allele == a) { RawReadObs c = o; c.allele = 1; ri.t_obs.push_back(c); }
                            else if (copy_ref && o.allele == 0) ri.t_obs.push_back(o);
                            else if (copy_ref && o.allele > 0) { RawReadObs c = o; c.allele = 2; ri.t_obs.push_back(c); }
                        }
                        if (has_normal) {
                            for (const auto& o : n_column) {
                                if (o.allele == a) { RawReadObs c = o; c.allele = 1; ri.n_obs.push_back(c); }
                                else if (copy_ref && o.allele == 0) ri.n_obs.push_back(o);
                                else if (copy_ref && o.allele > 0) { RawReadObs c = o; c.allele = 2; ri.n_obs.push_back(c); }
                            }
                        }
                        if (t_cache_use.active) {
                            const int64_t qbeg = std::max<int64_t>(0, nk.pos0 - 2);
                            sc.ra_t_pool.snapshot_window(nk.pos0, t_cache_use, qbeg, nk.pos0 + 3);
                            if (has_normal && n_cache_use.active) {
                                sc.ra_n_pool.snapshot_window(nk.pos0, n_cache_use, qbeg, nk.pos0 + 3);
                            }
                        }
                    }
                }
            }
            if (mode == Pileups::streaming && !t_column.empty()) {
                saved_ind_obs[anc] = SavedIndObs{std::move(ind_tables[iid]), std::move(t_column),
                                                 has_normal ? std::move(n_column) : std::vector<RawReadObs>{}};
            }
        }
    };

    auto scan_lclip_batch = [&](
        const std::vector<int64_t>& lc_pos,
        const ChunkReadCache& cache,
        samFile* sf, hts_idx_t* idx, int qtid,
        bool is_tumor
    ) {
        if (lc_pos.empty() || qtid < 0) return;
        auto handle_rv = [&](const ReadView& rv) -> bool {
            const int64_t rstart = rv.pos;
            const uint32_t* cig = rv.cigar;
            const uint32_t nc = rv.n_cigar;
            if (nc == 0) return true;
            const uint32_t sc_ci = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && nc > 1) ? 1u : 0u;
            if (bam_cigar_op(cig[sc_ci]) != BAM_CSOFT_CLIP) return true;
            const int slen = bam_cigar_oplen(cig[sc_ci]);
            if (slen < kMinClipLen) return true;
            const int32_t qlen = rv.qlen;
            if (qlen < slen) return true;
            const int mq_i = static_cast<int>(rv.resolve_mq(is_tumor));
            if (mq_i < 5) return true;
            const uint8_t* seq = rv.seq;
            const uint8_t* qual = rv.qual;
            const bool has_qual = (rv.has_qual != 0);
            sc.cseq_buf.assign(static_cast<std::size_t>(slen), 'N');
            for (int j = 0; j < slen; ++j) {
                int ib = seq4_to_idx(bam_seqi(seq, j));
                if (ib >= 0) sc.cseq_buf[static_cast<std::size_t>(j)] = idx_to_base(ib);
            }
            auto hit = resolve_left_clip_indel(sc.cseq_buf.data(), slen, ref, rstart - rs0);
            if (!hit.valid) return true;
            const int64_t anc = hit.is_del ? (rstart - hit.len - 1) : (rstart - 1);
            const std::string iseq = hit.is_del ? std::string{} : sc.cseq_buf.substr(static_cast<std::size_t>(slen - hit.len), static_cast<std::size_t>(hit.len));
            NormIndelKey nk;
            if (!make_norm_key(anc, hit.is_del, hit.is_del ? hit.len : 0, iseq, nk)) return true;
            if (!h.score_snvs && nk.span() <= kLongestPairedGap) return true;
            if (!is_tumor && !cache.active && raw_indels.find(nk) == raw_indels.end()) return true;
            bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
            Hash128 qh{}, mol_h{}; uint8_t mq = 0, f1r2 = 0, is_rev = 0, is_r2 = 0;
            int64_t sc_left = -1, sc_right = -1; bool has_clip = false; int nm_tot = 0, aln_len = 0;
            build_read_meta(rv, is_tumor, has_mi, mih, mis, qh, mol_h, mq, f1r2, is_rev, is_r2, sc_left, sc_right, has_clip, nm_tot, aln_len);
            const int bq_start = hit.is_del ? (slen - hit.checked) : (slen - hit.len - hit.checked);
            int bq_sum = 0;
            for (int j = std::max(0, bq_start); j < slen; ++j) bq_sum += bam_bq_at(qual, j, qlen, has_qual);
            const int bq_cnt = std::max(1, slen - std::max(0, bq_start));
            const uint8_t bq = static_cast<uint8_t>(std::clamp(bq_sum / bq_cnt, 0, 60));
            const int ed = std::min(slen, std::max(0, qlen - 1 - slen));
            const int cd = (sc_right >= 0) ? static_cast<int>(std::abs(rstart - sc_right)) : 999;
            const int ex_nm = nm_tot + (hit.checked - hit.matches);
            RawReadObs obs{mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                bin_end(ed), bin_clip(cd, sc_right >= 0), bin_nm(ex_nm, aln_len + hit.checked), is_r2, static_cast<uint8_t>(!has_qual)};
            if (is_tumor) {
                auto& ri = raw_indels[nk];
                ri.is_del = hit.is_del;
                ri.t_alt_raw += 1;
                ri.n_nearby_indel = std::max(ri.n_nearby_indel, nearby_n_indel(nk.pos0));
                ri.t_obs.push_back(obs);
                if (cache.active) {
                    const int64_t qbeg = std::max<int64_t>(0, nk.pos0 - 2);
                    sc.ra_t_pool.snapshot_window(nk.pos0, cache, qbeg, nk.pos0 + 3);
                }
            } else if (cache.active) {
                pending_n_lclip.emplace_back(std::move(nk), obs);
            } else {
                raw_indels[nk].n_obs.push_back(obs);
            }
            return true;
        };
        if (cache.covers(lc_pos.front(), lc_pos.back() + 1)) {
            const auto& reads = cache.reads;
            auto rit_beg = reads.begin();
            for (int64_t p : lc_pos) {
                auto it = std::lower_bound(rit_beg, reads.end(), p,
                    [](const CachedRead& cr, int64_t v) { return cr.pos < v; });
                rit_beg = it;
                for (; it != reads.end() && it->pos == p; ++it) {
                    handle_rv(cache.view(static_cast<std::size_t>(it - reads.begin())));
                }
            }
        } else {
            std::vector<std::pair<int64_t, int64_t>> wins;
            if (lc_pos.size() <= 160) {
                for (int64_t p : lc_pos) {
                    if (!wins.empty() && p <= wins.back().second + 250) wins.back().second = std::max(wins.back().second, p + 1);
                    else wins.emplace_back(p, p + 1);
                }
            } else {
                wins.emplace_back(lc_pos.front(), lc_pos.back() + 1);
            }
            for (const auto& w : wins) {
                for_each_read_window(h.sequence(sf), cache, sf, idx, qtid, use_umi, fb, w.first, w.second, [&](const ReadView& rv) -> bool {
                    if (rv.pos < w.first || rv.pos >= w.second) return true;
                    if (!std::binary_search(lc_pos.begin(), lc_pos.end(), rv.pos)) return true;
                    return handle_rv(rv);
                });
            }
        }
    };

    // Main kTileBp (8-kb) lock-step tiled streaming loop
    for (int64_t tile_s = iv.start0; tile_s < iv.start0 + Lclip; tile_s += kTileBp) {
        const int64_t tile_e = std::min(iv.start0 + Lclip, tile_s + kTileBp);
        const int64_t tile_e_L = std::min(iv.end0, tile_e);
        const int64_t tile_e_Lext = std::min(iv.start0 + Lext, tile_e);

        // (a) Advance tumor iterator past tile_e
        while (t_has && tb->core.pos < tile_e) {
            ingest_tumor_read(tb, t_max_rend, true);
            t_has = (h.t_stream.next(h.tf.get(), t_itr, tb) >= 0);
        }
        const int64_t t_frontier = t_has ? tb->core.pos : (iv.start0 + Lsv);
        sc.t_win.end0 = t_frontier;

        // (b) Advance normal iterator past max(tile_e + 4, t_max_rend) for is_germ_alt & nearby_n_indel
        int64_t n_frontier = iv.start0 + Lclip;
        if (ntid_chunk >= 0) {
            const int64_t n_target = std::max(tile_e + 4, t_max_rend);
            while (n_has && nb->core.pos < n_target) {
                ingest_normal_read(nb);
                n_has = (h.n_stream.next(h.nf.get(), n_itr, nb) >= 0);
            }
            n_frontier = n_has ? nb->core.pos : (iv.start0 + Lclip);
            sc.n_win.end0 = n_frontier;

            // Tags are valid up to the next normal alignment, but this ring
            // represents only [n_flush, n_flush + n_rsz). Every ingested
            // endpoint fits. Advancing farther would replay counts and part
            // of a reference-depth difference sequence across coverage gaps.
            const int64_t germ_lim = std::min({L, n_frontier - iv.start0,
                                               n_flush + static_cast<int64_t>(n_rsz)});
            const auto& n_cnt_p = sc.r_n_cnt;
            const int32_t* n_dr_p = sc.r_n_dref_hi.data();
            for (; n_germ_done < germ_lim; ++n_germ_done) {
                const std::size_t sl = static_cast<std::size_t>(n_germ_done) & n_rmask;
                cur_n_germ_ref += n_dr_p[sl];
                const int rb = static_cast<int>(ref_idx_p[ref_off0 + n_germ_done]);
                if (rb < 0) continue;
                const std::size_t s4 = sl * 4;
                const uint32_t nref = sat16(n_cnt_p[s4 + rb] + static_cast<uint32_t>(cur_n_germ_ref));
                uint32_t ndp_c = nref;
                int ga = -1; uint32_t gc = 0;
                for (int a = 0; a < 4; ++a) {
                    if (a == rb) continue;
                    const uint32_t c = n_cnt_p[s4 + a];
                    ndp_c += c;
                    if (c > gc) { gc = c; ga = a; }
                }
                if (ndp_c >= 12u && ga >= 0 && gc * 4u >= ndp_c) {
                    is_germ_alt[static_cast<std::size_t>(n_germ_done)] = static_cast<uint8_t>(ga);
                }
            }
        }

        // (d) Flush & zero tumor/normal rings over [tile_s, tile_e_L) while collecting candidates & het SNPs
        tile_snv.clear();
        tile_ind.clear();
        tile_lclip.clear();
        {
            auto& t_cnt_p = sc.r_t_cnt;
            auto& t_cl_p = sc.r_t_clean;
            uint8_t* t_hq_p = sc.r_t_hq_alt.data();
            int32_t* t_dr_p = sc.r_t_dref_hi.data();
            auto& n_cnt_p = sc.r_n_cnt;
            auto& n_cl_p = sc.r_n_clean;
            int32_t* n_dr_p = has_normal ? sc.r_n_dref_hi.data() : nullptr;
            const int64_t off_end_L = tile_e_L - iv.start0;
            for (; t_flush < off_end_L; ++t_flush) {
                const std::size_t ts = static_cast<std::size_t>(t_flush) & t_rmask;
                const std::size_t ts4 = ts * 4;
                cur_t_ref_hi += t_dr_p[ts];
                const uint32_t add_t = static_cast<uint32_t>(cur_t_ref_hi);
                uint32_t add_n = 0;
                std::size_t ns = 0, ns4 = 0;
                if (has_normal) {
                    ns = static_cast<std::size_t>(n_flush) & n_rmask;
                    ns4 = ns * 4;
                    cur_n_ref_hi += n_dr_p[ns];
                    add_n = static_cast<uint32_t>(cur_n_ref_hi);
                }
                const int rb = static_cast<int>(ref_idx_p[ref_off0 + t_flush]);
                if (rb >= 0) {
                    const uint32_t t_alt_sum = static_cast<uint32_t>(t_cnt_p[ts4]) + t_cnt_p[ts4 + 1] + t_cnt_p[ts4 + 2] + t_cnt_p[ts4 + 3] - t_cnt_p[ts4 + rb];
                    const uint32_t tdp_c = sat16(t_cnt_p[ts4 + rb] + add_t) + t_alt_sum;
                    uint32_t ndp_c = 10u;
                    uint32_t nalt_max = 0u;
                    if (has_normal) {
                        uint32_t n_alt_sum = 0u;
                        for (int a = 0; a < 4; ++a) {
                            if (a == rb) continue;
                            const uint32_t c = n_cnt_p[ns4 + a];
                            n_alt_sum += c;
                            if (c > nalt_max) nalt_max = c;
                        }
                        ndp_c = sat16(n_cnt_p[ns4 + rb] + add_n) + n_alt_sum;
                    }
                    if (tdp_c >= 5u && ndp_c >= 5u) { ++out.callable_bp; if (call_tdp_hist) ++call_tdp_hist[std::min<uint32_t>(tdp_c, 511u)]; }
                    if (has_normal && tdp_c > 0u && ndp_c > 0u) {
                        out.log_tn_sum += fast_log_pos(tdp_c) - fast_log_pos(ndp_c);
                        ++out.log_tn_cnt;
                    }
                    if (has_normal && marks[t_flush].indel == 0 && n_indel[t_flush] == 0) {
                        const uint32_t nref_cl = sat16(n_cl_p[ns4 + rb] + add_n);
                        int best_a = -1; uint32_t nalt = 0, noth = 0;
                        for (int a = 0; a < 4; ++a) {
                            if (a == rb) continue;
                            const uint32_t c = n_cl_p[ns4 + a];
                            if (c > nalt) { noth += nalt; nalt = c; best_a = a; }
                            else { noth += c; }
                        }
                        const uint32_t ndp = nref_cl + nalt + noth;
                        if (ndp >= 15u && best_a >= 0 && noth == 0 && nalt * 20u >= ndp * 7u && nalt * 20u <= ndp * 13u && nref_cl >= 5u
                            && (do_cal ? (cal_st.rb1_p[static_cast<std::size_t>(t_flush)] == 0u) : (tandem_repeat_bin(ref, ref_off0 + t_flush) == 0))) {
                            const uint32_t talt = t_cl_p[ts4 + best_a];
                            const uint32_t tdp = sat16(t_cl_p[ts4 + rb] + add_t) + talt;
                            if (tdp >= 8u) {
                                out.het_snps.push_back({iv.seg_id, iv.start0 + t_flush,
                                    static_cast<int32_t>(tdp), static_cast<int32_t>(talt),
                                    static_cast<int32_t>(ndp), static_cast<int32_t>(nalt)});
                            }
                        }
                    }
                    if (t_hq_p[ts] >= 2 && h.score_snvs) {
                        if (!(has_normal && ndp_c >= 15u && nalt_max * 10u >= ndp_c * 3u)) {
                            tile_snv.push_back(iv.start0 + t_flush);
                        }
                    }
                    const uint32_t ti_q = !h.score_snvs ? static_cast<uint32_t>(marks[t_flush].deletion) : static_cast<uint32_t>(marks[t_flush].indel);
                    if (ti_q + static_cast<uint32_t>(marks[static_cast<std::size_t>(t_flush)].t_right) >= 2u) {
                        const uint32_t ni_c = has_normal ? static_cast<uint32_t>(n_indel[t_flush]) : 0u;
                        if (!(has_normal && ndp_c >= 15u && ni_c * 10u >= ndp_c * 3u && ti_q < 4u)) {
                            marks[static_cast<std::size_t>(t_flush)].candidate = 1;
                            tile_ind.push_back(iv.start0 + t_flush);
                        }
                    }
                } else {
                    const uint32_t ti_q = !h.score_snvs ? static_cast<uint32_t>(marks[t_flush].deletion) : static_cast<uint32_t>(marks[t_flush].indel);
                    if (ti_q + static_cast<uint32_t>(marks[static_cast<std::size_t>(t_flush)].t_right) >= 2u) {
                        marks[static_cast<std::size_t>(t_flush)].candidate = 1;
                        tile_ind.push_back(iv.start0 + t_flush);
                    }
                }
                t_cnt_p.clear_four(ts4);
                t_cl_p.clear_four(ts4);
                t_hq_p[ts] = 0;
                t_dr_p[ts] = 0;
                if (has_normal) {
                    n_cnt_p.clear_four(ns4);
                    n_cl_p.clear_four(ns4);
                    n_dr_p[ns] = 0;
                    ++n_flush;
                }
            }
        }
        for (int64_t g = std::max(tile_s, iv.end0); g < tile_e_Lext; ++g) {
            const std::size_t u = static_cast<std::size_t>(g - iv.start0);
            const uint32_t ti_q = !h.score_snvs ? static_cast<uint32_t>(marks[u].deletion) : static_cast<uint32_t>(marks[u].indel);
            if (ti_q + static_cast<uint32_t>(marks[u].t_right) >= 2u) {
                marks[u].candidate = 1;
                tile_ind.push_back(g);
            }
        }
        for (int64_t g = tile_s; g < tile_e; ++g) {
            if (marks[static_cast<std::size_t>(g - iv.start0)].t_left >= 2) {
                tile_lclip.push_back(g);
                lclip_cands.push_back(g);
            }
        }

        // (e) Process tile candidates straight from t_win / n_win (or defer if tile cache truncated)
        const bool t_ok = sc.t_win.covers(tile_s, tile_e);
        const bool n_ok = (!has_normal || ntid_chunk < 0 || sc.n_win.covers(tile_s, tile_e));
        if (t_ok && n_ok) {
            if (!tile_snv.empty() || !tile_ind.empty()) {
                process_snv_ind_batch(tile_snv, tile_ind, sc.t_win, sc.n_win, tile_s, std::max<int64_t>(0, tile_e_L - tile_s), std::max<int64_t>(0, tile_e_Lext - tile_s), Pileups::streaming);
            }
            if (!tile_lclip.empty()) {
                scan_lclip_batch(tile_lclip, sc.t_win, h.tf.get(), h.ti.get(), tid, true);
                if (has_normal && ntid_chunk >= 0) {
                    scan_lclip_batch(tile_lclip, sc.n_win, h.nf.get(), h.ni.get(), ntid_chunk, false);
                    for (const auto& kv : raw_indels) {
                        const int64_t p0 = kv.first.pos0;
                        if (p0 >= tile_s - kTileCarryPad && p0 < tile_e) {
                            sc.ra_n_pool.snapshot_window(p0, sc.n_win, std::max<int64_t>(0, p0 - 2), p0 + 3);
                        }
                    }
                }
            }
        } else {
            def_snv_cands.insert(def_snv_cands.end(), tile_snv.begin(), tile_snv.end());
            def_ind_cands.insert(def_ind_cands.end(), tile_ind.begin(), tile_ind.end());
            def_lclip_cands.insert(def_lclip_cands.end(), tile_lclip.begin(), tile_lclip.end());
        }

        // (f) Compact t_win / n_win, retaining kTileCarryPad (256 bp) for cross-tile indel normalization realign snapshots
        // Source ordinals are local to one immutable tile. The ranges
        // already saved now refer only to the pool's own records.
        sc.ra_t_pool.saved.clear();
        sc.ra_n_pool.saved.clear();
        const int64_t keep_after = tile_e - kTileCarryPad;
        sc.t_win.compact_keep_after(keep_after, t_frontier);
        if (ntid_chunk >= 0) {
            sc.n_win.compact_keep_after(keep_after, n_frontier);
        }
        // Fulfill need_ref on any raw_indels whose canonical anchor is in saved_ind_obs before pruning
        for (auto& kv : raw_indels) {
            auto& ri = kv.second;
            if (ri.has_ref_obs) continue;
            auto sit = saved_ind_obs.find(kv.first.pos0);
            if (sit != saved_ind_obs.end()) {
                const auto& so = sit->second;
                int idiff = std::abs(static_cast<int>(kv.first.alt.size()) - static_cast<int>(kv.first.ref.size()));
                for (const auto& o : so.t_obs) {
                    if (o.allele == 0) ri.t_obs.push_back(o);
                    else if (o.allele > 0) { RawReadObs c = o; c.allele = 2; ri.t_obs.push_back(c); }
                }
                if (has_normal) {
                    const std::string target_key = ri.is_del ? ("D:" + std::to_string(idiff)) : ("I:" + kv.first.alt.substr(1));
                    for (const auto& o : so.n_obs) {
                        if (o.allele == 0) ri.n_obs.push_back(o);
                        else if (o.allele > 0 && static_cast<std::size_t>(o.allele - 1) < so.tbl.keys.size()) {
                            RawReadObs c = o;
                            c.allele = (so.tbl.keys[static_cast<std::size_t>(o.allele - 1)] == target_key) ? 1 : 2;
                            ri.n_obs.push_back(c);
                        }
                    }
                }
                ri.has_ref_obs = true;
            }
        }
        while (!saved_ind_obs.empty() && saved_ind_obs.begin()->first < tile_e - (kMaxIndelLen + 256)) {
            saved_ind_obs.erase(saved_ind_obs.begin());
        }
    }

    // Drain remaining tumor reads in [iv.start0 + Lclip, iv.start0 + Lsv) for SV SA split reads
    while (t_has) {
        ingest_tumor_read(tb, t_max_rend, false);
        t_has = (h.t_stream.next(h.tf.get(), t_itr, tb) >= 0);
    }
    t_itr.reset();
    n_itr.reset();
    if (do_cal) cal_st.finish();
    if (n_saw_mi_out) *n_saw_mi_out = local_n_saw_mi;
    // A cache remains useful while other genomic chunks are scheduled.
    sc.t_win.active = false;
    sc.n_win.active = false;

    // Rings enlarged to span a long alignment need not remain live on
    // every shorter interval. Yield cache pages to the indexed fallback.
    if (t_rsz > kInitP1Ring) {
        sc.r_t_cnt = BaseRing{};
        sc.r_t_clean = BaseRing{};
        std::vector<uint8_t>().swap(sc.r_t_hq_alt);
        std::vector<int32_t>().swap(sc.r_t_dref_hi);
    }
    if (n_rsz > kInitP1Ring) {
        sc.r_n_cnt = BaseRing{};
        sc.r_n_clean = BaseRing{};
        std::vector<int32_t>().swap(sc.r_n_dref_hi);
    }
    if (!def_snv_cands.empty() || !def_ind_cands.empty() || !def_lclip_cands.empty()) {
        sc.t_win = ChunkReadCache{};
        sc.n_win = ChunkReadCache{};
    }
    if (do_cal) sc.release_calibration();

    // Process any deferred ultra-deep tiles in bounded sub-batches using indexed htslib streaming
    // so ultra-deep/centromeric chunks never hold chunk-wide per-locus RawReadObs vectors simultaneously.
    ChunkReadCache empty_cache;
    constexpr std::size_t kDefBatchMax = 512;  // Infrastructure batch size bounding deferred per-locus observation RAM.
    if (!def_snv_cands.empty() || !def_ind_cands.empty()) {
        std::size_t si = 0, ii = 0;
        std::vector<int64_t> sub_snv, sub_ind;
        while (si < def_snv_cands.size() || ii < def_ind_cands.size()) {
            sub_snv.clear();
            sub_ind.clear();
            int64_t hi_pos = std::numeric_limits<int64_t>::max();
            if (si < def_snv_cands.size()) {
                std::size_t si_end = std::min(def_snv_cands.size(), si + kDefBatchMax);
                sub_snv.assign(def_snv_cands.begin() + static_cast<std::ptrdiff_t>(si),
                               def_snv_cands.begin() + static_cast<std::ptrdiff_t>(si_end));
                si = si_end;
                if (si < def_snv_cands.size()) hi_pos = sub_snv.back();
            }
            if (ii < def_ind_cands.size()) {
                std::size_t ii_end = ii;
                while (ii_end < def_ind_cands.size() && def_ind_cands[ii_end] <= hi_pos && (ii_end - ii) < kDefBatchMax) {
                    ++ii_end;
                }
                if (ii_end == ii && sub_snv.empty()) {
                    ii_end = std::min(def_ind_cands.size(), ii + kDefBatchMax);
                }
                sub_ind.assign(def_ind_cands.begin() + static_cast<std::ptrdiff_t>(ii),
                               def_ind_cands.begin() + static_cast<std::ptrdiff_t>(ii_end));
                ii = ii_end;
            }
            process_snv_ind_batch(sub_snv, sub_ind, empty_cache, empty_cache, iv.start0, L, Lext, Pileups::deferred);
        }
    }
    t_pile.close(); n_pile.close();
    std::vector<std::vector<RawReadObs>>().swap(t_snv_obs);
    std::vector<std::vector<RawReadObs>>().swap(n_snv_obs);
    std::vector<std::vector<RawReadObs>>().swap(t_ind_obs);
    std::vector<std::vector<RawReadObs>>().swap(n_ind_obs);
    std::vector<IndelTable>().swap(ind_tables);
    if (!def_lclip_cands.empty()) {
        scan_lclip_batch(def_lclip_cands, empty_cache, h.tf.get(), h.ti.get(), tid, true);
    }
    // Attach deferred normal left-clip observations strictly matching tumor-discovered raw_indels
    for (auto& kv : pending_n_lclip) {
        auto it = raw_indels.find(kv.first);
        if (it != raw_indels.end()) it->second.n_obs.push_back(kv.second);
    }
    if (!def_lclip_cands.empty() && has_normal && ntid_chunk >= 0 && !raw_indels.empty()) {
        scan_lclip_batch(def_lclip_cands, empty_cache, h.nf.get(), h.ni.get(), ntid_chunk, false);
    }
    if (!def_ind_cands.empty() && !raw_indels.empty()) {
        std::vector<int64_t> anchors;
        const auto flush = [&] {
            if (anchors.empty()) return;
            process_snv_ind_batch({}, anchors, empty_cache, empty_cache, iv.start0, L, Lext, Pileups::anchors);
            anchors.clear();
        };
        int64_t last = -1;
        for (const auto& [key, r] : raw_indels) {
            const int64_t p = key.pos0;
            if (r.has_ref_obs || r.t_alt_raw < 1 || p == last) continue;
            if (!std::binary_search(def_ind_cands.begin(), def_ind_cands.end(), p)) continue;
            last = p;
            anchors.push_back(p);
            if (anchors.size() == kDefBatchMax) flush();
        }
        flush();
    }
    t_pile.close(); n_pile.close();
    const bool no_snvs = (deferred != nullptr) ? (deferred->deferred_snvs.empty() && deferred->deferred_overflow.empty()) : (out.n_cands_seen == 0);
    if (no_snvs && norm_indels.empty() && raw_indels.empty() && t_sv_sa.empty()) return;

    bam1_t* b = h.b.get();
    // 3-4. Batched single-pass augmentation of split-read and canonical-anchor evidence for |idiff| >= kMinClipIndelLen
    if (!raw_indels.empty()) {
        struct AugTask {
            const NormIndelKey* nk = nullptr;
            NormIndelRaw* ri = nullptr;
            int idiff = 0;
            int mhom = 0;
            bool need_ref = false;
            bool do_left = false;
            bool need_cigar = false;
            bool do_right = false;
            int64_t rbp_lo = 0;
            int64_t rbp_hi = 0;
            int t_alt_cnt = 0;
            int t_oth_cnt = 0;
            int32_t t_n_dup_tot = 0;
            bool keep = false;
            std::vector<CollapsedObs> t_collapsed;
        };
        auto has_unseen_clip = [](const auto& cnt, int64_t base, int64_t lo, int64_t hi,
                                  const auto& already_seen) -> bool {

            for (int64_t p = lo; p <= hi; ++p) {
                int64_t o = p - base;
                if (o >= 0 && cnt(o) && !already_seen(p, o)) return true;
            }
            return false;
        };
        auto seen_ind = [&](int64_t, int64_t o) { return marks[static_cast<std::size_t>(o)].candidate != 0; };
        auto seen_lc = [&](int64_t p, int64_t) { return std::binary_search(lclip_cands.begin(), lclip_cands.end(), p); };

        std::vector<AugTask> tasks;
        tasks.reserve(raw_indels.size());
        std::vector<AugTask*> t_batch;
        for (auto& kv : raw_indels) {
            const auto& nk = kv.first;
            auto& ri = kv.second;
            if (ri.t_alt_raw < 1) continue;
            int idiff = std::abs(static_cast<int>(nk.alt.size()) - static_cast<int>(nk.ref.size()));
            bool need_ref = !ri.has_ref_obs;
            int64_t noff = nk.pos0 - iv.start0;
            if (need_ref && noff >= 0 && noff < Lext && marks[static_cast<std::size_t>(noff)].candidate != 0) {
                auto sit = saved_ind_obs.find(nk.pos0);
                if (sit != saved_ind_obs.end()) {
                    const auto& so = sit->second;
                    for (const auto& o : so.t_obs) {
                        if (o.allele == 0) ri.t_obs.push_back(o);
                        else if (o.allele > 0) { RawReadObs c = o; c.allele = 2; ri.t_obs.push_back(c); }
                    }
                    if (has_normal) {
                        const std::string target_key = ri.is_del ? ("D:" + std::to_string(idiff)) : ("I:" + nk.alt.substr(1));
                        for (const auto& o : so.n_obs) {
                            if (o.allele == 0) ri.n_obs.push_back(o);
                            else if (o.allele > 0 && static_cast<std::size_t>(o.allele - 1) < so.tbl.keys.size()) {
                                RawReadObs c = o;
                                c.allele = (so.tbl.keys[static_cast<std::size_t>(o.allele - 1)] == target_key) ? 1 : 2;
                                ri.n_obs.push_back(c);
                            }
                        }
                    }
                    need_ref = false;
                    ri.has_ref_obs = true;
                }
            }
            int mhom = 0;
            if (ri.is_del) {
                while (mhom < idiff && nk.pos0 + 1 >= rs0 && nk.pos0 + 1 + mhom + idiff < rs0 + rlen
                       && ref[static_cast<size_t>(nk.pos0 + 1 + mhom - rs0)] == ref[static_cast<size_t>(nk.pos0 + 1 + idiff + mhom - rs0)]) {
                    ++mhom;
                }
            } else if (!ri.is_del && idiff > 0 && nk.alt.size() >= static_cast<size_t>(idiff) + 1) {
                const size_t isz = static_cast<size_t>(idiff);
                while (mhom < idiff && nk.pos0 + 1 >= rs0 && nk.pos0 + 1 + mhom < rs0 + rlen
                       && ref[static_cast<size_t>(nk.pos0 + 1 + mhom - rs0)] == nk.alt[1 + (static_cast<size_t>(mhom) % isz)]) {
                    ++mhom;
                }
            }
            const bool allow_split = ri.is_del || (idiff >= kMinClipIndelLen);
            const int64_t rbp_lo = ri.is_del ? (nk.pos0 + idiff + 1) : (nk.pos0 + 1);
            const int64_t rbp_hi = rbp_lo + mhom;
            bool t_has_rc = allow_split && has_unseen_clip([&](int64_t off) { return off < Lext && marks[off].t_right; }, iv.start0, nk.pos0, nk.pos0 + mhom, seen_ind);
            bool t_has_lc = allow_split && has_unseen_clip([&](int64_t off) { return off < Lclip && marks[off].t_left; }, iv.start0, rbp_lo, rbp_hi, seen_lc);
            bool t_has_lone_ind = (noff >= 0 && noff < Lext && marks[static_cast<std::size_t>(noff)].indel > 0 && marks[static_cast<std::size_t>(noff)].candidate == 0);
            if (ri.t_alt_raw == 1 && !t_has_rc && !t_has_lc && !t_has_lone_ind) {
                ri.t_obs.release();
                ri.n_obs.release();
                continue;
            }
            AugTask tk;
            tk.nk = &nk;
            tk.ri = &ri;
            tk.idiff = idiff;
            tk.mhom = mhom;
            tk.need_ref = need_ref;
            tk.do_left = need_ref || t_has_rc || t_has_lone_ind;
            tk.need_cigar = t_has_lone_ind;
            tk.do_right = t_has_lc;
            tk.rbp_lo = rbp_lo;
            tk.rbp_hi = rbp_hi;
            tasks.push_back(tk);
        }
        for (auto& tk : tasks) {
            if (tk.do_left || tk.do_right) t_batch.push_back(&tk);
        }

        auto run_aug_batch = [&](samFile* sf, sam_hdr_t* hdr, hts_idx_t* idx, bool is_tumor, const std::vector<AugTask*>& batch) {
            if (batch.empty() || !sf || !hdr || !idx) return;
            int qtid = sam_hdr_name2tid(hdr, iv.chrom.c_str());
            if (qtid < 0) return;
            std::vector<AugTask*> ltasks, rtasks;
            std::vector<std::pair<int64_t, int64_t>> raw_wins;
            int max_lmhom = 0, max_rmhom = 0;
            for (AugTask* tk : batch) {
                if (tk->do_left) {
                    ltasks.push_back(tk);
                    max_lmhom = std::max(max_lmhom, tk->mhom);
                    raw_wins.emplace_back(tk->nk->pos0, tk->nk->pos0 + tk->mhom + 1);
                }
                if (tk->do_right) {
                    rtasks.push_back(tk);
                    max_rmhom = std::max(max_rmhom, tk->mhom);
                    raw_wins.emplace_back(tk->rbp_lo, tk->rbp_hi + 1);
                }
            }
            if (raw_wins.empty()) return;
            std::sort(ltasks.begin(), ltasks.end(), [](const AugTask* a, const AugTask* c) { return a->nk->pos0 < c->nk->pos0; });
            std::sort(rtasks.begin(), rtasks.end(), [](const AugTask* a, const AugTask* c) { return a->rbp_lo < c->rbp_lo; });
            std::sort(raw_wins.begin(), raw_wins.end());
            std::vector<std::pair<int64_t, int64_t>> wins;
            for (const auto& rw : raw_wins) {
                if (!wins.empty() && rw.first <= wins.back().second + 500) {
                    wins.back().second = std::max(wins.back().second, rw.second);
                } else {
                    wins.push_back(rw);
                }
            }
            if (wins.size() > 32) {
                int64_t lo = wins.front().first, hi = wins.back().second;
                wins.assign({{lo, hi}});
            }

            std::string& cseq = sc.cseq_buf;
            const ChunkReadCache& cache = empty_cache;
            for (const auto& w : wins) {
                for_each_read_window(h.sequence(sf), cache, sf, idx, qtid, use_umi, b, w.first, w.second, [&](const ReadView& rv) -> bool {
                    bool has_mi = (rv.has_mi != 0); Hash128 mih = rv.mih; uint8_t mis = rv.mi_strand;
                    const int32_t qlen = rv.qlen;
                    const uint32_t nc = rv.n_cigar;
                    if (qlen <= 0 || nc == 0) return true;
                    const int64_t rstart = rv.pos;
                    const int64_t rend = rv.rend;

                    // Quick range lookups on sorted left/right tasks
                    auto lit = std::lower_bound(ltasks.begin(), ltasks.end(), rstart - max_lmhom,
                        [](const AugTask* tk, int64_t v) { return tk->nk->pos0 < v; });
                    bool any_left = (lit != ltasks.end() && (*lit)->nk->pos0 < rend);

                    const uint32_t* cig = rv.cigar;
                    uint32_t lsc_ci = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && nc > 1) ? 1u : 0u;
                    int lead_slen = (bam_cigar_op(cig[lsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[lsc_ci])) : 0;
                    uint32_t rsc_ci = (bam_cigar_op(cig[nc - 1]) == BAM_CHARD_CLIP && nc > 1) ? (nc - 2u) : (nc - 1u);
                    int trail_slen = (bam_cigar_op(cig[rsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[rsc_ci])) : 0;

                    auto rit = (lead_slen >= kMinClipLen && !rtasks.empty())
                        ? std::lower_bound(rtasks.begin(), rtasks.end(), rstart - max_rmhom,
                            [](const AugTask* tk, int64_t v) { return tk->rbp_lo < v; })
                        : rtasks.end();
                    bool any_right = (rit != rtasks.end() && (*rit)->rbp_lo <= rstart);
                    if (!any_left && !any_right) return true;

                    // Lazy per-read metadata and soft-clip resolution (computed at most once per read)
                    bool meta_ready = false;
                    Hash128 qh{}, mol_h{}; uint8_t mq = 0, f1r2 = 0, is_rev = 0, is_r2 = 0;
                    int64_t sc_left = -1, sc_right = -1; bool has_clip = false; int nm_tot = 0, aln_len = 0;
                    auto ensure_meta = [&]() {
                        if (!meta_ready) {
                            build_read_meta(rv, is_tumor, has_mi, mih, mis, qh, mol_h, mq, f1r2, is_rev, is_r2, sc_left, sc_right, has_clip, nm_tot, aln_len);
                            meta_ready = true;
                        }
                    };
                    const uint8_t* seq = rv.seq;
                    const uint8_t* qual = rv.qual;
                    const bool has_qual = (rv.has_qual != 0);
                    int mq_cached = (rv.mq != 255) ? static_cast<int>(rv.mq) : -1;
                    auto get_mq = [&]() -> int {
                        if (mq_cached < 0) mq_cached = static_cast<int>(rv.resolve_mq(is_tumor));
                        return mq_cached;
                    };

                    if (any_right && get_mq() >= 5 && qlen >= lead_slen) {
                        bool lhit_done = false;
                        ClipIndelHit lhit{};
                        NormIndelKey lhit_nk{};
                        bool lhit_ok = false;
                        for (auto it2 = rit; it2 != rtasks.end() && (*it2)->rbp_lo <= rstart; ++it2) {
                            AugTask* tk = *it2;
                            if (rstart < tk->rbp_lo || rstart > tk->rbp_hi) continue;
                            if (!lhit_done) {
                                lhit_done = true;
                                cseq.assign(static_cast<size_t>(lead_slen), 'N');
                                for (int j = 0; j < lead_slen; ++j) {
                                    int ib = seq4_to_idx(bam_seqi(seq, j));
                                    if (ib >= 0) cseq[static_cast<size_t>(j)] = idx_to_base(ib);
                                }
                                lhit = resolve_left_clip_indel(cseq.data(), lead_slen, ref, rstart - rs0);
                                if (lhit.valid && lhit.checked >= 0) {
                                    const bool bounds_ok = lhit.is_del
                                        ? (lhit.checked <= lead_slen)
                                        : (lhit.len > 0 && lhit.len <= lead_slen && lhit.len + lhit.checked <= lead_slen);
                                    if (bounds_ok) {
                                        int64_t lanc = lhit.is_del ? (rstart - lhit.len - 1) : (rstart - 1);
                                        std::string liseq = lhit.is_del
                                            ? std::string{}
                                            : cseq.substr(static_cast<size_t>(lead_slen - lhit.len), static_cast<size_t>(lhit.len));
                                        lhit_ok = make_norm_key(lanc, lhit.is_del, lhit.is_del ? lhit.len : 0, liseq, lhit_nk);
                                    }
                                }
                            }
                            if (!lhit_ok || lhit.is_del != tk->ri->is_del || lhit.len != tk->idiff) continue;
                            if (lhit_nk.pos0 != tk->nk->pos0 || lhit_nk.ref != tk->nk->ref || lhit_nk.alt != tk->nk->alt) continue;
                            ensure_meta();
                            int bq_start = lhit.is_del ? (lead_slen - lhit.checked) : (lead_slen - lhit.len - lhit.checked);
                            int bqs = 0;
                            for (int j = bq_start; j < lead_slen; ++j) bqs += bam_bq_at(qual, j, qlen, has_qual);
                            int bq_cnt = std::max(1, lead_slen - bq_start);
                            uint8_t bq = static_cast<uint8_t>(std::clamp(bqs / bq_cnt, 0, 60));
                            int ed = std::min(lead_slen, std::max(0, qlen - 1 - lead_slen));
                            int cd = (sc_right >= 0) ? static_cast<int>(std::abs(rstart - sc_right)) : 999;
                            auto& dst = is_tumor ? tk->ri->t_obs : tk->ri->n_obs;
                            dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                                bin_end(ed), bin_clip(cd, sc_right >= 0), bin_nm(nm_tot + (lhit.checked - lhit.matches), aln_len + lhit.checked), is_r2, static_cast<uint8_t>(!has_qual)});
                        }
                    }

                    if (any_left) {
                        bool rhit_done = false;
                        ClipIndelHit rhit{};
                        NormIndelKey rhit_nk{};
                        bool rhit_ok = false;
                        int rhit_qpos = 0;
                        int64_t rhit_anc = rend - 1;
                        bool has_indel_op = false;
                        bool scanned_ops = false;
                        auto check_read_has_indel = [&]() -> bool {
                            if (!scanned_ops) {
                                scanned_ops = true;
                                for (uint32_t ci = 0; ci < nc; ++ci) {
                                    int op = bam_cigar_op(cig[ci]);
                                    if (op == BAM_CINS || op == BAM_CDEL) { has_indel_op = true; break; }
                                }
                            }
                            return has_indel_op;
                        };
                        for (auto it2 = lit; it2 != ltasks.end() && (*it2)->nk->pos0 < rend; ++it2) {
                            AugTask* tk = *it2;
                            const int64_t pos0 = tk->nk->pos0;
                            if (pos0 + tk->mhom < rstart) continue;
                            const bool want_rc = (trail_slen >= kMinClipLen && rhit_anc >= pos0 && rhit_anc <= pos0 + tk->mhom);
                            const bool want_rc_or_ref = tk->need_ref || (tk->need_cigar && check_read_has_indel()) || want_rc;
                            if (!want_rc_or_ref) continue;

                            int32_t matched_al = -1;
                            int32_t matched_qidx = 0;
                            uint8_t matched_bq = 0;
                            bool resolved_rc = false;
                            int own_len = 0;
                            int64_t matched_g = pos0;

                            if (want_rc && get_mq() >= 5) {
                                if (!rhit_done) {
                                    rhit_done = true;
                                    // Compute query offset of trailing soft-clip
                                    int32_t qp = 0;
                                    for (uint32_t ci = 0; ci < rsc_ci; ++ci) {
                                        int op = bam_cigar_op(cig[ci]);
                                        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                                            qp += bam_cigar_oplen(cig[ci]);
                                        }
                                    }
                                    rhit_qpos = qp;
                                    if (qp > 0 && qp + trail_slen <= qlen) {
                                        cseq.assign(static_cast<size_t>(trail_slen), 'N');
                                        for (int j = 0; j < trail_slen; ++j) {
                                            int ib = seq4_to_idx(bam_seqi(seq, qp + j));
                                            if (ib >= 0) cseq[static_cast<size_t>(j)] = idx_to_base(ib);
                                        }
                                        rhit = resolve_right_clip_indel(cseq.data(), trail_slen, ref, (rhit_anc + 1) - rs0);
                                        if (rhit.valid) {
                                            std::string iseq = rhit.is_del ? std::string{} : cseq.substr(0, static_cast<size_t>(rhit.len));
                                            rhit_ok = make_norm_key(rhit_anc, rhit.is_del, rhit.is_del ? rhit.len : 0, iseq, rhit_nk);
                                        }
                                    }
                                }
                                if (rhit_ok && rhit.is_del == tk->ri->is_del && rhit.len == tk->idiff
                                    && rhit_nk.pos0 == tk->nk->pos0 && rhit_nk.ref == tk->nk->ref && rhit_nk.alt == tk->nk->alt) {
                                    int bq_len = rhit.is_del ? rhit.checked : (rhit.len + rhit.checked);
                                    int bqs = 0;
                                    for (int j = 0; j < bq_len; ++j) bqs += bam_bq_at(qual, rhit_qpos + j, qlen, has_qual);
                                    matched_al = 1;
                                    matched_qidx = rhit_qpos - 1;
                                    matched_bq = static_cast<uint8_t>(std::clamp(bqs / std::max(1, bq_len), 0, 60));
                                    matched_g = rhit_anc;
                                    resolved_rc = true;
                                }
                            }
                            if (matched_al < 0 && (tk->need_ref || (tk->need_cigar && check_read_has_indel())) && pos0 >= rstart && pos0 < rend) {
                                int64_t rp = rstart;
                                int32_t qp = 0;
                                for (uint32_t ci = 0; ci < nc; ++ci) {
                                    int op = bam_cigar_op(cig[ci]);
                                    int ln = bam_cigar_oplen(cig[ci]);
                                    if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                                        if (pos0 >= rp && pos0 < rp + ln) {
                                            int32_t k = static_cast<int32_t>(pos0 - rp);
                                            if (qp + k >= qlen) break;
                                            if (tk->need_ref) matched_al = 0;
                                            matched_qidx = qp + k;
                                            matched_bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                                            if (k == ln - 1 && ci + 1 < nc) {
                                                int nop = bam_cigar_op(cig[ci + 1]);
                                                int nln = bam_cigar_oplen(cig[ci + 1]);
                                                if (nop == BAM_CDEL && tk->ri->is_del && nln == tk->idiff) {
                                                    matched_al = 1; own_len = nln;
                                                } else if (nop == BAM_CINS && !tk->ri->is_del && nln == tk->idiff && qp + ln + nln <= qlen) {
                                                    bool ok = true; int bqs = 0;
                                                    for (int j = 0; j < nln; ++j) {
                                                        int ib = seq4_to_idx(bam_seqi(seq, qp + ln + j));
                                                        if (ib < 0 || idx_to_base(ib) != tk->nk->alt[static_cast<size_t>(1 + j)]) { ok = false; break; }
                                                        bqs += bam_bq_at(qual, qp + ln + j, qlen, has_qual);
                                                    }
                                                    if (ok) { matched_al = 1; own_len = nln; matched_bq = static_cast<uint8_t>(std::clamp(bqs / nln, 0, 60)); }
                                                    else { matched_al = 2; own_len = nln; }
                                                } else if (nop == BAM_CDEL || nop == BAM_CINS) {
                                                    matched_al = 2; own_len = nln;
                                                }
                                            }
                                            break;
                                        }
                                        rp += ln; qp += ln;
                                    } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                                        qp += ln;
                                    } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                                        rp += ln;
                                    }
                                    if (rp > pos0) break;
                                }
                            }
                            if (matched_al >= 0) {
                                ensure_meta();
                                int ed = std::min(matched_qidx, std::max(0, qlen - 1 - matched_qidx));
                                int cd = 999; bool eff_clip = has_clip; int ex_nm = nm_tot; int eff_aln = aln_len;
                                if (resolved_rc) {
                                    if (sc_left >= 0) cd = static_cast<int>(std::abs(matched_g - sc_left));
                                    eff_clip = (sc_left >= 0);
                                    ex_nm = nm_tot + (rhit.checked - rhit.matches);
                                    eff_aln = aln_len + rhit.checked;
                                } else {
                                    if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(matched_g - sc_left)));
                                    if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(matched_g - sc_right)));
                                    ex_nm = std::max(0, nm_tot - own_len);
                                }
                                auto& dst = is_tumor ? tk->ri->t_obs : tk->ri->n_obs;
                                dst.push_back({mol_h, qh, matched_al, mis, static_cast<uint8_t>(has_mi), matched_bq, mq, f1r2, is_rev,
                                    bin_end(ed), bin_clip(cd, eff_clip), bin_nm(ex_nm, eff_aln), is_r2, static_cast<uint8_t>(!has_qual)});
                            }
                        }
                    }
                    return true;
                });
            }
        };

        run_aug_batch(h.tf.get(), h.th.get(), h.ti.get(), true, t_batch);

        std::vector<AugTask*> n_batch;
        std::vector<RawReadObs> raw;
        for (auto& tk : tasks) {
            tk.ri->t_obs.take(raw);
            dedup_read_obs(raw);
            collapse_observations(raw, 3, t_lc);
            int ta = 0, to = 0;
            for (const auto& o : t_lc.obs) {
                if (o.allele == 1) ++ta;
                else if (o.allele == 2) ++to;
            }
            if (ta < 2) {
                tk.ri->n_obs.release();
                continue;
            }
            tk.keep = true;
            tk.t_alt_cnt = ta;
            tk.t_oth_cnt = to;
            tk.t_n_dup_tot = t_lc.n_dup_tot;
            tk.t_collapsed = t_lc.obs;
            if (has_normal && h.nf && h.ni) {
                int64_t noff = tk.nk->pos0 - iv.start0;
                const bool allow_split = tk.ri->is_del || (tk.idiff >= kMinClipIndelLen);
                bool n_has_rc = allow_split && has_unseen_clip([&](int64_t off) { return off < Lext && marks[off].n_right; }, iv.start0, tk.nk->pos0, tk.nk->pos0 + tk.mhom, seen_ind);
                bool n_has_lc = allow_split && has_unseen_clip([&](int64_t off) { return off < Lclip && marks[off].n_left; }, iv.start0, tk.rbp_lo, tk.rbp_hi, seen_lc);
                bool n_has_lone_ind = (noff >= 0 && noff < Lext && n_indel[static_cast<std::size_t>(noff)] > 0 && marks[static_cast<std::size_t>(noff)].candidate == 0);
                tk.do_left = tk.need_ref || n_has_rc || n_has_lone_ind;
                tk.need_cigar = n_has_lone_ind;
                tk.do_right = n_has_lc;
                if (tk.do_left || tk.do_right) n_batch.push_back(&tk);
            }
        }
        if (has_normal && !n_batch.empty()) {
            run_aug_batch(h.nf.get(), h.nh.get(), h.ni.get(), false, n_batch);
        }

        for (auto& tk : tasks) {
            if (!tk.keep) continue;
            const auto& nk = *tk.nk;
            auto& ri = *tk.ri;
            LocusCounts lc;
            lc.is_indel = true;
            lc.is_del = ri.is_del;
            lc.has_normal = has_normal;
            lc.hplen = homopolymer_len(ref, nk.pos0 - rs0);
            lc.rep_bin = tandem_repeat_bin(ref, nk.pos0 - rs0, 4);
            lc.indel_len = std::max(1, std::abs(static_cast<int>(nk.alt.size()) - static_cast<int>(nk.ref.size())));
            lc.t_n_dup_tot = tk.t_n_dup_tot;
            lc.t_other_alt = std::max(ri.t_other_alt, tk.t_oth_cnt);
            if (has_normal) {
                ri.n_obs.take(raw);
                dedup_read_obs(raw);
                collapse_observations(raw, 3, n_lc);
                int n_dp_loc = 0, n_alt_loc = 0, n_nonref = 0;
                for (const auto& o : n_lc.obs) {
                    if (o.allele >= 0 && o.allele < 3) {
                        ++n_dp_loc;
                        if (o.allele == 0) accumulate_norm_ref_geom(lc, o);
                        if (o.allele == 1) ++n_alt_loc;
                        if (o.allele > 0) ++n_nonref;
                    }
                }
                lc.n_dp = n_dp_loc;
                lc.n_alt = n_alt_loc;
                lc.n_nearby_indel = std::max(ri.n_nearby_indel, n_nonref);
            }
            for (const auto& o : tk.t_collapsed) {
                if (o.allele == 1) accumulate_cov(lc, o, true);
                else if (o.allele == 0) accumulate_cov(lc, o, false);
            }
            norm_indels.emplace(nk, std::move(lc));
        }
    }
    raw_indels.clear();
    saved_ind_obs.clear();
    std::vector<std::pair<NormIndelKey, RawReadObs>>().swap(pending_n_lclip);

    if (deferred != nullptr) {
        deferred->deferred_overflow.shrink_to_fit();
        deferred->t_sv_sa = std::move(t_sv_sa);
        deferred->norm_indels = std::move(norm_indels);
        deferred->ra_t_pool = std::move(sc.ra_t_pool);
        deferred->ra_n_pool = std::move(sc.ra_n_pool);
        deferred->tid = tid;
        deferred->ntid = ntid_chunk;
        return;
    }
    finish_chunk_post_ch(h, iv, ch, *ictx, has_normal, tid, ntid_chunk, ref, rs0, t_sv_sa, norm_indels, sc.ra_t_pool, sc.ra_n_pool, npd, out);
}

// Safe htslib VCF/VCF.GZ loader for tumor-only population-AF (INFO/AF) and PON priors.
// Filters records to scanned interval bounds and trims shared allele suffixes/prefixes so
// multi-allelic and unnormalized indel records match SOLVUS left-aligned minimal alleles.
inline std::unordered_map<std::string, float> load_vcf_af_htslib(
    const std::string& vcf_path,
    const std::vector<Interval>& intervals
) {
    std::unordered_map<std::string, float> out;
    if (vcf_path.empty() || intervals.empty()) return out;
    std::unordered_map<std::string, std::pair<int64_t, int64_t>> chrom_span;
    for (const auto& iv : intervals) {
        auto it = chrom_span.find(iv.chrom);
        if (it == chrom_span.end()) {
            chrom_span.emplace(iv.chrom, std::make_pair(iv.start0 + 1, iv.end0));
        } else {
            it->second.first = std::min(it->second.first, iv.start0 + 1);
            it->second.second = std::max(it->second.second, iv.end0);
        }
    }
    struct HtsFileCloser { void operator()(htsFile* f) const noexcept { if (f) hts_close(f); } };
    std::unique_ptr<htsFile, HtsFileCloser> fp(hts_open(vcf_path.c_str(), "r"));
    if (!fp) throw std::runtime_error("Failed to open VCF: " + vcf_path);
    kstring_t ks = {0, 0, nullptr};
    auto free_ks = [&]() { if (ks.s) { std::free(ks.s); ks.s = nullptr; ks.l = ks.m = 0; } };
    auto upper_str = [](std::string_view sv) -> std::string {
        std::string s(sv);
        for (char& ch : s) if (ch >= 'a' && ch <= 'z') ch = static_cast<char>(ch - 'a' + 'A');
        return s;
    };
    auto parse_af_list = [](std::string_view info, const char* key, std::vector<float>& vals) -> bool {
        vals.clear();
        const std::size_t klen = std::strlen(key);
        std::size_t pos = 0;
        while (pos < info.size()) {
            std::size_t end = info.find(';', pos);
            if (end == std::string_view::npos) end = info.size();
            std::string_view tok = info.substr(pos, end - pos);
            if (tok.size() > klen && tok.substr(0, klen) == key && tok[klen] == '=') {
                std::string_view vstr = tok.substr(klen + 1);
                std::size_t vp = 0;
                while (vp <= vstr.size()) {
                    std::size_t ve = vstr.find(',', vp);
                    if (ve == std::string_view::npos) ve = vstr.size();
                    std::string item(vstr.substr(vp, ve - vp));
                    float fv = -1.0f;
                    if (!item.empty() && item != ".") {
                        char* ep = nullptr;
                        double d = std::strtod(item.c_str(), &ep);
                        if (ep != item.c_str() && std::isfinite(d) && d >= 0.0 && d <= 1.0) {
                            fv = static_cast<float>(d);
                        }
                    }
                    vals.push_back(fv);
                    if (ve == vstr.size()) break;
                    vp = ve + 1;
                }
                return true;
            }
            pos = (end == info.size()) ? end : (end + 1);
        }
        return false;
    };
    std::vector<float> af_vals;
    try {
        while (hts_getline(fp.get(), '\n', &ks) >= 0) {
            if (ks.l == 0 || ks.s[0] == '#') continue;
            std::string_view ln(ks.s, ks.l);
            // Parse first 8 tab-delimited columns: CHROM POS ID REF ALT QUAL FILTER INFO
            std::string_view cols[8]{};
            int ncol = 0;
            std::size_t p = 0;
            while (ncol < 8 && p <= ln.size()) {
                std::size_t t = ln.find('	', p);
                if (t == std::string_view::npos) t = ln.size();
                cols[ncol++] = ln.substr(p, t - p);
                if (t == ln.size()) break;
                p = t + 1;
            }
            if (ncol < 5) continue;
            std::string ch(cols[0]);
            auto sit = chrom_span.find(ch);
            if (sit == chrom_span.end()) continue;
            char* ep = nullptr;
            std::string pos_s(cols[1]);
            int64_t pos1 = std::strtoll(pos_s.c_str(), &ep, 10);
            if (ep == pos_s.c_str() || pos1 < sit->second.first - 64 || pos1 > sit->second.second + 64) continue;
            const std::string ref_full = upper_str(cols[3]);
            if (ref_full.empty()) continue;
            af_vals.clear();
            if (ncol >= 8 && !cols[7].empty() && cols[7] != ".") {
                if (!parse_af_list(cols[7], "AF", af_vals)) {
                    (void)parse_af_list(cols[7], "AF_popmax", af_vals);
                }
            }
            std::string_view alt_col = cols[4];
            std::size_t ap = 0;
            std::size_t aidx = 0;
            while (ap <= alt_col.size()) {
                std::size_t ae = alt_col.find(',', ap);
                if (ae == std::string_view::npos) ae = alt_col.size();
                std::string alt_a = upper_str(alt_col.substr(ap, ae - ap));
                if (!alt_a.empty() && alt_a != "*" && alt_a != ref_full) {
                    float af = (aidx < af_vals.size()) ? af_vals[aidx] : -1.0f;
                    // Insert exact representation
                    auto ins = [&](int64_t p1, const std::string& rf, const std::string& al) {
                        std::string k;
                        k.reserve(ch.size() + rf.size() + al.size() + 24);
                        k.append(ch).push_back('	');
                        k.append(std::to_string(p1)).push_back('	');
                        k.append(rf).push_back('	');
                        k.append(al);
                        auto it = out.find(k);
                        if (it == out.end() || af > it->second) out[std::move(k)] = af;
                    };
                    ins(pos1, ref_full, alt_a);
                    // Also insert right- and left-trimmed minimal allele representation
                    std::string rf = ref_full, al = alt_a;
                    int64_t p_norm = pos1;
                    while (rf.size() > 1 && al.size() > 1 && rf.back() == al.back()) {
                        rf.pop_back(); al.pop_back();
                    }
                    std::size_t ltrim = 0;
                    while (rf.size() - ltrim > 1 && al.size() - ltrim > 1 && rf[ltrim] == al[ltrim]) {
                        ++ltrim;
                    }
                    if (ltrim > 0) {
                        rf.erase(0, ltrim);
                        al.erase(0, ltrim);
                        p_norm += static_cast<int64_t>(ltrim);
                    }
                    if (p_norm != pos1 || rf != ref_full || al != alt_a) {
                        ins(p_norm, rf, al);
                    }
                }
                ++aidx;
                if (ae == alt_col.size()) break;
                ap = ae + 1;
            }
        }
    } catch (...) {
        free_ks();
        throw;
    }
    free_ks();
    return out;
}

// What the caller of single-base variants (snv_caller.hpp) found. The scan then leaves those variants alone and takes from it
// what its indels need to know: the allele fractions of somatic variants and the tumor's share of the normal.
struct KnownSnvs {
    std::array<double, kVafGrid> found{};  // somatic variants by allele fraction (kVafPts)
    double tumor_in_normal = 0.0;
};

inline ScanResult scan_and_call_htslib(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta,
    const std::vector<Interval>& intervals,
    int requested_threads,
    const std::string& germline_vcf = "",
    const std::string& pon_vcf = "",
    const KnownSnvs* known = nullptr
) {
    ScanResult res;
    if (intervals.empty()) return res;
    bool has_normal = !normal_bam.empty();

    // Pre-warm immutable lookup tables once before parallel regions.
    (void)lgamma_int_table();
    (void)vaf_lw_art();
    (void)vaf_lw_ghet_t();
    (void)vaf_lw_ghet_to();
    (void)vaf_lw_ghom();
    const BmaVafGrid& bma = bma_vaf_grid();
    const SymBafTemplates& sbt = sym_baf_templates();

    // Compute total span (determines fixed chunk size independent of thread count!)
    int64_t total_bp = 0;
    for (const auto& iv : intervals) {
        if (iv.end0 > iv.start0) total_bp += (iv.end0 - iv.start0);
    }
    res.total_bp = total_bp;
    int64_t chunk_bp = (total_bp <= 2000000) ? 100000 : 500000;

    std::vector<Interval> chunks;
    for (const auto& iv : intervals) {
        for (int64_t s = iv.start0; s < iv.end0; s += chunk_bp) {
            int64_t e = std::min(iv.end0, s + chunk_bp);
            chunks.push_back({iv.chrom, s, e, iv.seg_id});
        }
    }
    int n_chunks = static_cast<int>(chunks.size());
    int n_threads = std::min(effective_threads(requested_threads), std::max(1, n_chunks));
    (void)n_threads;

    // Tumor-only population-AF (--germline-vcf) & PON (--pon-vcf) maps (loaded once, read-only during scan, freed after scan).
    const bool to_has_germ = (!has_normal && !germline_vcf.empty());
    const bool to_has_pon = (!has_normal && !pon_vcf.empty());
    const bool to_use_loc_pr = (to_has_germ || to_has_pon);
    std::unordered_map<std::string, float> gmap;
    std::unordered_map<std::string, float> pmap;
    // Bounded-RAM: germline/PON VCFs are queried strictly for emitted candidate sites after scanning (O(n_candidates) RAM).

    // Deterministic full-region calibration: partition ALL chunks into up to kCalBuckets equal-bp buckets
    // so calibration uses 100% of the target region regardless of whether input is 1 chromosome or 250k BED intervals.
    int n_cal = std::min(n_chunks, kCalBuckets);
    std::vector<std::vector<int>> cal_buckets(static_cast<std::size_t>(n_cal));
    // Error dispersion is told tile by tile, kNoiseTiles of them to a bucket, so a noisy stretch is never averaged away.
    std::vector<NoiseTally> noise_tiles(static_cast<std::size_t>(n_cal * kNoiseTiles));
    std::vector<int> noise_tile(static_cast<std::size_t>(n_chunks), 0);
    std::vector<double> tile_kappa;
    std::vector<int> cal_idx(static_cast<std::size_t>(n_cal), -1);
    std::vector<int> cal_slot(static_cast<std::size_t>(n_chunks), -1);
    const bool use_fused_cal = (n_chunks <= kCalBuckets * 2);
    if (n_cal > 0) {
        int64_t cum_bp = 0;
        const int64_t denom_bp = std::max<int64_t>(1, total_bp);
        for (int ci = 0; ci < n_chunks; ++ci) {
            int bi = static_cast<int>((cum_bp * n_cal) / denom_bp);
            if (bi >= n_cal) bi = n_cal - 1;
            cal_buckets[static_cast<std::size_t>(bi)].push_back(ci);
            noise_tile[static_cast<std::size_t>(ci)] = std::min(static_cast<int>((cum_bp * n_cal * kNoiseTiles) / denom_bp), n_cal * kNoiseTiles - 1);
            cum_bp += std::max<int64_t>(0, chunks[static_cast<std::size_t>(ci)].end0 - chunks[static_cast<std::size_t>(ci)].start0);
        }
        if (known != nullptr) {
            for (auto& bkt : cal_buckets) {
                if (bkt.size() > 1) bkt.resize(1);
            }
        }
        // Keep fused single-pass calibration on the first chunk of each bucket when n_chunks is small (no defer blowup).
        if (use_fused_cal) {
            for (int bi = 0; bi < n_cal; ++bi) {
                if (!cal_buckets[static_cast<std::size_t>(bi)].empty()) {
                    const int ci0 = cal_buckets[static_cast<std::size_t>(bi)][0];
                    cal_idx[static_cast<std::size_t>(bi)] = ci0;
                    cal_slot[static_cast<std::size_t>(ci0)] = bi;
                }
            }
        }
    }
    ScanIndices indices;
    std::vector<CalStats> cal_parts(static_cast<std::size_t>(n_cal));
    std::vector<DeferredChunk> cal_deferred(static_cast<std::size_t>(n_cal));
    std::vector<uint8_t> cal_n_saw_mi(static_cast<std::size_t>(n_cal), 0);
    struct CalWorkItem { int bkt; int ci; bool fused; };
    std::vector<CalWorkItem> cal_work;
    for (int bi = 0; bi < n_cal; ++bi) {
        const auto& bkt = cal_buckets[static_cast<std::size_t>(bi)];
        for (std::size_t j = 0; j < bkt.size(); ++j) {
            const int ci = bkt[j];
            cal_work.push_back({bi, ci, use_fused_cal && j == 0 && cal_slot[static_cast<std::size_t>(ci)] == bi});
        }
    }
    const int n_cal_work = static_cast<int>(cal_work.size());
    std::vector<CalStats> cal_item_parts(static_cast<std::size_t>(n_cal_work));
    std::vector<uint8_t> cal_item_n_mi(static_cast<std::size_t>(n_cal_work), 0);
    std::vector<std::pair<uint64_t, int>> lpt_weights;
    std::array<uint64_t, 512> global_tdp_hist{};
    CalStats merged_cal;
    std::vector<ChunkOut> chunk_outs(static_cast<std::size_t>(n_chunks));
    std::vector<int> rem_chunks;
    std::string err_msg;
    bool cal_ok = true;
    bool cal_reusable = false;
    bool need_dup_refine = false;
    ChannelLogPriors pr0{};
    IngestCtx ictx{};
    double to_max_nom_dp = 25.0;
    (void)cal_ok;
    const ChannelModel empty_ch{};

    // Parallel CIGAR-only Normal germline-indel scan across merged [start - 200 bp, end + 200 bp) spans,
    // split into <= 2 Mb tiles so whole chromosomes scale across all OpenMP threads (~1-2 s) with zero redundant exome re-reads!
    std::unordered_map<std::string, NormalContigData> norm_prescan;
    if (has_normal && !chunks.empty()) {
        std::map<std::string, std::vector<std::pair<int64_t, int64_t>>> by_chr;
        for (const auto& ivc : chunks) {
            by_chr[ivc.chrom].emplace_back(std::max<int64_t>(0, ivc.start0 - 200), ivc.end0 + 200);
        }
        struct PreTile { std::string chrom; int64_t lo; int64_t hi; };
        constexpr int64_t kPreTileBp = NormalIndelTile::width;
        std::vector<PreTile> tiles;
        for (auto& kv : by_chr) {
            auto& v = kv.second;
            std::sort(v.begin(), v.end());
            int64_t cur_lo = v[0].first, cur_hi = v[0].second;
            auto emit_tiles = [&](int64_t lo, int64_t hi) {
                for (int64_t t = lo; t < hi; t += kPreTileBp) {
                    tiles.push_back({kv.first, t, std::min(hi, t + kPreTileBp)});
                }
            };
            for (std::size_t i = 1; i < v.size(); ++i) {
                if (v[i].first <= cur_hi) cur_hi = std::max(cur_hi, v[i].second);
                else { emit_tiles(cur_lo, cur_hi); cur_lo = v[i].first; cur_hi = v[i].second; }
            }
            emit_tiles(cur_lo, cur_hi);
            norm_prescan[kv.first] = NormalContigData{};
        }
        std::vector<std::vector<uint64_t>> tile_outs(tiles.size());
        std::string pre_err;
#ifdef _OPENMP
        const int pre_thr = std::max(1, std::min<int>(n_threads, static_cast<int>(tiles.size())));
        const int pre_block = std::clamp(static_cast<int>(tiles.size()) / (4 * pre_thr), 1, 16);
        #pragma omp parallel num_threads(pre_thr)
        {
            ThreadHandles pth;
            bool pok = false;
            try {
                pth.open(tumor_bam, normal_bam, ref_fasta, indices);
                pok = true;
            } catch (const std::exception& ex) {
                #pragma omp critical
                { if (pre_err.empty()) pre_err = ex.what(); }
            }
            #pragma omp for schedule(dynamic, pre_block)
            for (int ti = 0; ti < static_cast<int>(tiles.size()); ++ti) {
                if (!pok || !pre_err.empty()) continue;
                try {
                    prescan_normal_indel_tile(pth, tiles[static_cast<std::size_t>(ti)].chrom,
                        tiles[static_cast<std::size_t>(ti)].lo, tiles[static_cast<std::size_t>(ti)].hi,
                        tile_outs[static_cast<std::size_t>(ti)]);
                } catch (const std::exception& ex) {
                    #pragma omp critical
                    { if (pre_err.empty()) pre_err = ex.what(); }
                }
            }
        }
#else
        ThreadHandles pth;
        pth.open(tumor_bam, normal_bam, ref_fasta, indices);
        for (std::size_t ti = 0; ti < tiles.size(); ++ti) {
            prescan_normal_indel_tile(pth, tiles[ti].chrom, tiles[ti].lo, tiles[ti].hi, tile_outs[ti]);
        }
#endif
        if (!pre_err.empty()) throw std::runtime_error(pre_err);
        for (std::size_t ti = 0; ti < tiles.size(); ++ti) {
            const auto& tile = tiles[ti];
            norm_prescan.at(tile.chrom).tiles.push_back({tile.lo, tile.hi, std::move(tile_outs[ti])});
        }
    }
    auto get_npd = [&](const std::string& chrom) -> const NormalContigData* {
        if (!has_normal) return nullptr;
        auto it = norm_prescan.find(chrom);
        return (it != norm_prescan.end()) ? &it->second : nullptr;
    };

    auto init_post_cal_ctx = [&]() {
        pr0 = ChannelLogPriors::from(res.channel);
        need_dup_refine = res.channel.duplex_detected && (merged_cal.dup_site_pairs < 10000);
        const double to_n_bar = (merged_cal.t_call_sites > 0)
            ? std::max(2.0, static_cast<double>(merged_cal.t_cov_dpsum) / static_cast<double>(merged_cal.t_call_sites))
            : 30.0;
        to_max_nom_dp = std::max(25.0, 2.5 * to_n_bar);
        ictx.pr0 = &pr0;
        ictx.bma = &bma;
        ictx.to_max_nom_dp = to_max_nom_dp;
        ictx.has_normal = has_normal;
        ictx.need_dup_refine = need_dup_refine;
        ictx.gmap = to_has_germ ? &gmap : nullptr;
        ictx.pmap = to_has_pon ? &pmap : nullptr;
    };

    // The channel as it is at one chunk: everything learned from all of them, with the dispersion of its own tile.
    auto channel_at = [&](int ci) {
        ChannelModel ch = res.channel;
        const double kap = tile_kappa[static_cast<std::size_t>(noise_tile[static_cast<std::size_t>(ci)])];
        ch.kappa_sub.fill(kap);
        ch.kappa_n.fill(kNormalKappaShare * kap);
        if (!has_normal) ch.rep_snv_kappa[0] = kap;
        return ch;
    };

    auto run_finish_deferred = [&](ThreadHandles& th, int ci, int slot) {
        auto& def = cal_deferred[static_cast<std::size_t>(slot)];
        auto& co = chunk_outs[static_cast<std::size_t>(ci)];
        const auto& ivc = chunks[static_cast<std::size_t>(ci)];
        const ChannelModel here = channel_at(ci);
        LocusCounts lc_tmp;
        def.deferred_snvs.consume_and_free([&](const CompactDeferredSnv& ds) {
            ds.unpack(lc_tmp);
            ingest_candidate_compact(
                co, ivc.chrom, ivc.seg_id, ds.pos0,
                nullptr, nullptr, lc_tmp,
                here, ictx
            );
        });
        for (const auto& ov : def.deferred_overflow) {
            ingest_candidate_compact(
                co, ivc.chrom, ivc.seg_id, ov.pos0,
                &ov.ref, &ov.alt, ov.counts,
                here, ictx
            );
        }
        std::vector<CandidateCall>().swap(def.deferred_overflow);
        if (def.t_sv_sa.empty() && def.norm_indels.empty()) {
            co.shrink_compact();
            def.clear();
            return;
        }
        constexpr int64_t kPad = 512;
        constexpr int64_t kRightIndelPad = 260;
        const int64_t Lsv = (ivc.end0 - ivc.start0) + kRightIndelPad + kMaxSvDelLen;
        const int64_t rs0 = std::max<int64_t>(0, ivc.start0 - kPad);
        fetch_ref_and_idx(th.fai.get(), ivc.chrom, rs0, ivc.start0 + Lsv + kPad, th.sc.ref, th.sc.ref_idx);
        finish_chunk_post_ch(th, ivc, here, ictx, has_normal, def.tid, def.ntid, th.sc.ref, rs0,
                             def.t_sv_sa, def.norm_indels, def.ra_t_pool, def.ra_n_pool, get_npd(ivc.chrom), co);
        def.clear();
    };

#ifdef _OPENMP
    std::atomic<std::size_t> realign_capacity{static_cast<std::size_t>(n_threads) *
                                              (has_normal ? 2u : 1u) * kMaxTileCacheBytes};
    #pragma omp parallel num_threads(n_threads)
    {
        ThreadHandles th;
        th.realign_capacity = &realign_capacity;
        bool ok = true;
        try {
            th.open(tumor_bam, normal_bam, ref_fasta, indices);
            th.score_snvs = known == nullptr;
        } catch (const std::exception& ex) {
            ok = false;
            #pragma omp critical
            { if (err_msg.empty()) err_msg = ex.what(); }
        }
        std::array<uint64_t, 512> loc_tdp_hist{};
        #pragma omp for schedule(dynamic, 1)
        for (int wi = 0; wi < n_cal_work; ++wi) {
            if (!ok) continue;
            try {
                const auto& item = cal_work[static_cast<std::size_t>(wi)];
                if (item.fused) {
                    bool n_mi = false;
                    process_chunk(th, chunks[static_cast<std::size_t>(item.ci)], empty_ch, nullptr, has_normal,
                                  chunk_outs[static_cast<std::size_t>(item.ci)],
                                  &cal_item_parts[static_cast<std::size_t>(wi)],
                                  &cal_deferred[static_cast<std::size_t>(item.bkt)], &n_mi, loc_tdp_hist.data(), get_npd(chunks[static_cast<std::size_t>(item.ci)].chrom));
                    cal_item_n_mi[static_cast<std::size_t>(wi)] = static_cast<uint8_t>(n_mi);
                } else {
                    calibrate_chunk(th, chunks[static_cast<std::size_t>(item.ci)], cal_item_parts[static_cast<std::size_t>(wi)]);
                }
            } catch (const std::exception& ex) {
                #pragma omp critical
                { if (err_msg.empty()) err_msg = ex.what(); }
            }
        }
        #pragma omp single
        {
            if (err_msg.empty()) {
                bool any_n_mi = false;
                for (int wi = 0; wi < n_cal_work; ++wi) {
                    const auto& item = cal_work[static_cast<std::size_t>(wi)];
                    const NoiseTally before(cal_parts[static_cast<std::size_t>(item.bkt)]);
                    cal_parts[static_cast<std::size_t>(item.bkt)].add(cal_item_parts[static_cast<std::size_t>(wi)]);
                    noise_tiles[static_cast<std::size_t>(noise_tile[static_cast<std::size_t>(item.ci)])].add_since(
                        cal_parts[static_cast<std::size_t>(item.bkt)], before);
                    if (cal_item_n_mi[static_cast<std::size_t>(wi)]) cal_n_saw_mi[static_cast<std::size_t>(item.bkt)] = 1;
                }
                for (int i = 0; i < n_cal; ++i) {
                    merged_cal.add(cal_parts[static_cast<std::size_t>(i)]);
                    if (cal_n_saw_mi[static_cast<std::size_t>(i)]) any_n_mi = true;
                }
                res.channel = fit_channel_model(merged_cal, &cal_parts, has_normal, &noise_tiles, &tile_kappa);
                init_post_cal_ctx();
                // Fused calibration pass parsed MI/RX unconditionally; exact iff ch.has_umi is true OR zero MI/RX tags appeared.
                cal_reusable = use_fused_cal && (res.channel.has_umi || (merged_cal.n_reads_mi == 0 && !any_n_mi));
                if (!cal_reusable) {
                    for (int i = 0; i < n_cal; ++i) {
                        const int ci = cal_idx[static_cast<std::size_t>(i)];
                        if (ci >= 0) {
                            chunk_outs[static_cast<std::size_t>(ci)] = ChunkOut{};
                            cal_deferred[static_cast<std::size_t>(i)].clear();
                        }
                    }
                }
                // Collect remaining non-reusable chunks and apply deterministic LPT scheduling by BGZF byte span descending.
                rem_chunks.reserve(static_cast<std::size_t>(n_chunks));
                for (int ci = 0; ci < n_chunks; ++ci) {
                    if (!(cal_reusable && cal_slot[static_cast<std::size_t>(ci)] >= 0)) {
                        rem_chunks.push_back(ci);
                    }
                }
                if (ok && n_threads > 1 && static_cast<int>(rem_chunks.size()) > n_threads &&
                    total_bp / n_chunks >= kTileBp) {
                    lpt_weights.resize(rem_chunks.size());
                }
            } else {
                cal_ok = false;
            }
        }
        if (cal_ok && !lpt_weights.empty()) {
            auto span_bytes = [](hts_idx_t* idx, int qtid, int64_t s0, int64_t e0) -> uint64_t {
                if (!idx || qtid < 0) return 0;
                HtsItrPtr it(sam_itr_queryi(idx, qtid, static_cast<hts_pos_t>(s0), static_cast<hts_pos_t>(e0)));
                if (!it || !it->off || it->n_off <= 0) return 0;
                uint64_t tot = 0;
                for (int k = 0; k < it->n_off; ++k) {
                    uint64_t u = it->off[k].u >> 16;
                    uint64_t v = it->off[k].v >> 16;
                    if (v >= u) tot += (v - u);
                }
                return tot;
            };
            const int n_rem_w = static_cast<int>(rem_chunks.size());
            #pragma omp for schedule(dynamic, 16)
            for (int k = 0; k < n_rem_w; ++k) {
                const int ci = rem_chunks[static_cast<std::size_t>(k)];
                const auto& ivc = chunks[static_cast<std::size_t>(ci)];
                int qtt = sam_hdr_name2tid(th.th.get(), ivc.chrom.c_str());
                uint64_t w = span_bytes(th.ti.get(), qtt, ivc.start0, ivc.end0);
                if (has_normal && th.ni && th.nh) {
                    int qtn = sam_hdr_name2tid(th.nh.get(), ivc.chrom.c_str());
                    w += span_bytes(th.ni.get(), qtn, ivc.start0, ivc.end0);
                }
                if (w == 0) w = 1;
                lpt_weights[static_cast<std::size_t>(k)] = {w, ci};
            }
            #pragma omp single
            {
                std::sort(lpt_weights.begin(), lpt_weights.end(), [](const auto& a, const auto& c) {
                    if (a.first != c.first) return a.first > c.first;
                    return a.second < c.second;
                });
                for (std::size_t k = 0; k < rem_chunks.size(); ++k) rem_chunks[k] = lpt_weights[k].second;
            }
        }
        th.sc.release_calibration();
        if (!cal_reusable) loc_tdp_hist.fill(0);
        // Finalize and immediately free all fused calibration deferred buffers BEFORE scanning remaining chunks.
        #pragma omp for schedule(dynamic, 1)
        for (int slot = 0; slot < n_cal; ++slot) {
            if (!ok || !cal_ok || !cal_reusable) continue;
            const int ci = cal_idx[static_cast<std::size_t>(slot)];
            if (ci < 0) continue;
            try {
                run_finish_deferred(th, ci, slot);
            } catch (const std::exception& ex) {
                #pragma omp critical
                { if (err_msg.empty()) err_msg = ex.what(); }
            }
        }
        #pragma omp single
        { trim_heap_pages(); }
        const int n_rem = static_cast<int>(rem_chunks.size());
        const int schedule_block = total_bp / n_chunks < kTileBp ? 32 : 1;
        #pragma omp for schedule(dynamic, schedule_block)
        for (int oi = 0; oi < n_rem; ++oi) {
            if (!ok || !cal_ok) continue;
            const int i = rem_chunks[static_cast<std::size_t>(oi)];
            try {
                process_chunk(th, chunks[static_cast<std::size_t>(i)], channel_at(i), &ictx, has_normal,
                              chunk_outs[static_cast<std::size_t>(i)], nullptr, nullptr, nullptr, loc_tdp_hist.data(), get_npd(chunks[static_cast<std::size_t>(i)].chrom));
            } catch (const std::exception& ex) {
                #pragma omp critical
                { if (err_msg.empty()) err_msg = ex.what(); }
            }
        }
        #pragma omp critical
        {
            for (std::size_t b = 0; b < 512; ++b) global_tdp_hist[b] += loc_tdp_hist[b];
        }
    }
#else
    {
        ThreadHandles th;
        th.open(tumor_bam, normal_bam, ref_fasta, indices);
        th.score_snvs = known == nullptr;
        bool any_n_mi = false;
        for (int i = 0; i < n_cal; ++i) {
            const auto& bkt = cal_buckets[static_cast<std::size_t>(i)];
            for (std::size_t j = 0; j < bkt.size(); ++j) {
                const int ci = bkt[j];
                const NoiseTally before(cal_parts[static_cast<std::size_t>(i)]);
                if (use_fused_cal && j == 0 && cal_slot[static_cast<std::size_t>(ci)] == i) {
                    bool n_mi = false;
                    process_chunk(th, chunks[static_cast<std::size_t>(ci)], empty_ch, nullptr, has_normal,
                                  chunk_outs[static_cast<std::size_t>(ci)],
                                  &cal_parts[static_cast<std::size_t>(i)],
                                  &cal_deferred[static_cast<std::size_t>(i)], &n_mi, global_tdp_hist.data(), get_npd(chunks[static_cast<std::size_t>(ci)].chrom));
                    if (n_mi) any_n_mi = true;
                } else {
                    calibrate_chunk(th, chunks[static_cast<std::size_t>(ci)], cal_parts[static_cast<std::size_t>(i)]);
                }
                noise_tiles[static_cast<std::size_t>(noise_tile[static_cast<std::size_t>(ci)])].add_since(cal_parts[static_cast<std::size_t>(i)], before);
            }
            merged_cal.add(cal_parts[static_cast<std::size_t>(i)]);
        }
        res.channel = fit_channel_model(merged_cal, &cal_parts, has_normal, &noise_tiles, &tile_kappa);
        init_post_cal_ctx();
        cal_reusable = use_fused_cal && (res.channel.has_umi || (merged_cal.n_reads_mi == 0 && !any_n_mi));
        th.sc.release_calibration();
        if (!cal_reusable) global_tdp_hist.fill(0);
        if (cal_reusable) {
            for (int slot = 0; slot < n_cal; ++slot) {
                const int ci = cal_idx[static_cast<std::size_t>(slot)];
                if (ci >= 0) run_finish_deferred(th, ci, slot);
            }
            trim_heap_pages();
        } else {
            for (int slot = 0; slot < n_cal; ++slot) {
                const int ci = cal_idx[static_cast<std::size_t>(slot)];
                if (ci >= 0) {
                    chunk_outs[static_cast<std::size_t>(ci)] = ChunkOut{};
                    cal_deferred[static_cast<std::size_t>(slot)].clear();
                }
            }
        }
        for (int i = 0; i < n_chunks; ++i) {
            if (cal_reusable && cal_slot[static_cast<std::size_t>(i)] >= 0) continue;
            process_chunk(th, chunks[static_cast<std::size_t>(i)], channel_at(i), &ictx, has_normal,
                          chunk_outs[static_cast<std::size_t>(i)], nullptr, nullptr, nullptr, global_tdp_hist.data(), get_npd(chunks[static_cast<std::size_t>(i)].chrom));
        }
    }
#endif
    if (!err_msg.empty()) throw std::runtime_error(err_msg);
    std::vector<DeferredChunk>().swap(cal_deferred);
    std::vector<CalStats>().swap(cal_parts);
    std::vector<std::vector<int>>().swap(cal_buckets);
    trim_heap_pages();

    // Move het_snps and depth_bins in canonical chunk order, aggregate log_tn and duplex counters, and release per-chunk buffers.
    size_t tot_h = 0, tot_b = 0;
    int64_t total_cands_seen = 0;
    double tot_ltn_sum = 0.0;
    uint64_t tot_ltn_cnt = 0;
    uint64_t dup_p = merged_cal.dup_site_pairs;
    uint64_t dup_disc = merged_cal.dup_site_disc;
    uint64_t dup_alt1 = merged_cal.dup_site_alt_bg;
    for (const auto& co : chunk_outs) {
        tot_h += co.het_snps.size();
        tot_b += co.depth_bins.size();
        total_cands_seen += co.n_cands_seen;
        tot_ltn_sum += co.log_tn_sum;
        tot_ltn_cnt += co.log_tn_cnt;
        dup_p += co.dup_p;
        dup_disc += co.dup_disc;
        dup_alt1 += co.dup_alt1;
    }
    const double mu_ltn_global = (tot_ltn_cnt > 0) ? (tot_ltn_sum / static_cast<double>(tot_ltn_cnt)) : 0.0;
    res.het_snps.reserve(tot_h);
    res.depth_bins.reserve(tot_b);
    for (auto& co : chunk_outs) {
        for (auto& hs : co.het_snps) res.het_snps.push_back(hs);
        for (auto& db : co.depth_bins) res.depth_bins.push_back(std::move(db));
        std::vector<HetSnpObs>().swap(co.het_snps);
        std::vector<DepthBin>().swap(co.depth_bins);
        res.callable_bp += co.callable_bp;
        res.n_candidates_evaluated += co.n_cands_seen;
    }

    // Finalize 17th hypothesis (H_shared_abs) per chunk using exact global-shrunk mu_ltn_loc.
    if (has_normal && total_cands_seen > 0) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_chunks >= 2)
#endif
        for (int ci = 0; ci < n_chunks; ++ci) {
            auto& co = chunk_outs[static_cast<std::size_t>(ci)];
            if (co.eb_sites.empty() && co.full_sites.empty()) continue;
            const double mu_loc = (co.log_tn_sum + 20.0 * mu_ltn_global) / (static_cast<double>(co.log_tn_cnt) + 20.0);
            const double mu_use = std::isfinite(mu_loc) ? mu_loc : 0.0;
            const double p_tn = (mu_use >= 0.0)
                ? (1.0 / (1.0 + std::exp(-mu_use)))
                : (std::exp(mu_use) / (1.0 + std::exp(mu_use)));
            co.eb_sites.for_each_mut([&](CompactEbSite& eb) { finalize_compact_eb_sh_abs(eb, p_tn); });
            co.full_sites.for_each_mut([&](CompactFullSite& fs) { finalize_compact_full_sh_abs(fs, p_tn); });
        }
    }

    // Refine duplex error rate from candidate sites if calibration probes saw few duplex pairs
    if (need_dup_refine) {
        if (dup_p > 0) {
            res.channel.eps_ss = std::clamp((static_cast<double>(dup_disc) + 2.0) / (2.0 * static_cast<double>(dup_p) + 1000.0), 1e-4, 0.05);
            double mu_d = std::max(1e-7, (res.channel.eps_ss * res.channel.eps_ss) / 3.0);
            res.channel.eps_dup = std::clamp((static_cast<double>(dup_alt1) + 0.05) / (static_cast<double>(dup_p) + 0.05 / mu_d), 1e-7, 1e-3);
        }
        pr0 = ChannelLogPriors::from(res.channel);
        ictx.need_dup_refine = false;
        for (int ci = 0; ci < n_chunks; ++ci) {
            auto& co = chunk_outs[static_cast<std::size_t>(ci)];
            if (co.deferred_dup_cands.empty()) continue;
            const auto& ivc = chunks[static_cast<std::size_t>(ci)];
            const double mu_loc = (co.log_tn_sum + 20.0 * mu_ltn_global) / (static_cast<double>(co.log_tn_cnt) + 20.0);
            const ChannelModel here = channel_at(ci);
            for (auto& dc : co.deferred_dup_cands) {
                dc.counts.log_tn_loc = mu_loc;
                ingest_candidate_compact(
                    co, ivc.chrom, ivc.seg_id, dc.pos0,
                    &dc.ref, &dc.alt, dc.counts,
                    here, ictx, true
                );
            }
            std::vector<CandidateCall>().swap(co.deferred_dup_cands);
            co.shrink_compact();
        }
    }
    // Bounded-RAM candidate-only VCF query for barcoded tumor-only scanner mode (O(n_full_sites) RAM even on 700M gnomAD!)
    if (to_use_loc_pr) {
        std::vector<VcfPriorEntry> keys;
        for (int ci = 0; ci < n_chunks; ++ci) {
            auto& co = chunk_outs[static_cast<std::size_t>(ci)];
            const std::string& ch_s = chunks[static_cast<std::size_t>(ci)].chrom;
            co.full_sites.for_each([&](const CompactFullSite& fs) {
                std::string r_s = (fs.flags & 1u) ? co.indel_alleles[fs.indel_idx].first : std::string(1, idx_to_base(fs.ref_idx));
                std::string a_s = (fs.flags & 1u) ? co.indel_alleles[fs.indel_idx].second : std::string(1, idx_to_base(fs.alt_idx));
                keys.push_back({ch_s, fs.pos0, std::move(r_s), std::move(a_s), 0.f});
            });
        }
        VcfPriorTable scan_priors;
        if (to_has_germ) query_vcf_entries_for_keys(germline_vcf, keys, true, -1.0f, scan_priors.germ);
        if (to_has_pon) query_vcf_entries_for_keys(pon_vcf, keys, false, 1.0f, scan_priors.pon);
        for (int ci = 0; ci < n_chunks; ++ci) {
            auto& co = chunk_outs[static_cast<std::size_t>(ci)];
            const std::string& ch_s = chunks[static_cast<std::size_t>(ci)].chrom;
            co.full_sites.for_each_mut([&](CompactFullSite& fs) {
                std::string r_s = (fs.flags & 1u) ? co.indel_alleles[fs.indel_idx].first : std::string(1, idx_to_base(fs.ref_idx));
                std::string a_s = (fs.flags & 1u) ? co.indel_alleles[fs.indel_idx].second : std::string(1, idx_to_base(fs.alt_idx));
                const auto* ge = to_has_germ ? scan_priors.find_germ(ch_s, fs.pos0, r_s, a_s) : nullptr;
                const bool in_p = to_has_pon && scan_priors.has_pon(ch_s, fs.pos0, r_s, a_s);
                if (ge != nullptr || in_p) {
                    ToPrMeta pm;
                    pm.in_germ = (ge != nullptr) ? 1 : 0;
                    pm.in_pon = in_p ? 1 : 0;
                    pm.germ_af = (ge != nullptr) ? ge->af : -1.0f;
                    fs.to_pr_idx = static_cast<uint32_t>(co.to_pr_meta.size());
                    co.to_pr_meta.push_back(pm);
                }
            });
        }
    }

    // Update per-locus tumor-only Hardy-Weinberg / PON overrides only for matched Tier-1 sites.
    auto refresh_to_loc_priors = [&]() {
        if (!to_use_loc_pr) return;
        const double l_pon = std::log(0.5);
        for (int ci = 0; ci < n_chunks; ++ci) {
            auto& co = chunk_outs[static_cast<std::size_t>(ci)];
            if (co.to_pr_meta.empty()) continue;
            co.full_sites.for_each([&](const CompactFullSite& fs) {
                if (fs.to_pr_idx == CompactFullSite::kNoIdx) return;
                auto& pm = co.to_pr_meta[fs.to_pr_idx];
                const bool is_ind = (fs.flags & 1u) != 0u;
                const double pi_s = is_ind ? res.channel.pi_som_indel : res.channel.pi_som;
                double p_gh = res.channel.pi_germ_het;
                double p_gm = res.channel.pi_germ_hom;
                if (to_has_germ && pm.in_germ) {
                    const float af_raw = pm.germ_af;
                    if (af_raw >= 0.0f) {
                        const double af = std::clamp(static_cast<double>(af_raw), 0.0, 1.0);
                        p_gh = std::max(p_gh, 2.0 * af * (1.0 - af));
                        p_gm = std::max(p_gm, af * af);
                    } else {
                        p_gh = 0.50;
                        p_gm = 0.25;
                    }
                }
                const double p_null = std::max(1e-6, 1.0 - pi_s - p_gh - p_gm);
                auto& lp = pm.lpr;
                lp.active = (to_has_germ && pm.in_germ) || (to_has_pon && pm.in_pon);
                lp.in_pon = (pm.in_pon != 0);
                lp.lp_null = std::log(p_null);
                lp.lp_ghet = std::log(std::max(1e-12, p_gh));
                lp.lp_ghom = std::log(std::max(1e-12, p_gm));
                lp.lp_sh = l_pon;
            });
        }
    };

    // Tumor-only hierarchical single-state symmetric germline BAF BMA (chrom -> segment).
    if (!has_normal && total_cands_seen > 0) {
        constexpr int kNumSymBaf = SymBafTemplates::kNumSymBaf;
        const auto& lw_baf = sbt.lw_baf;
        const auto& lw_broad = vaf_lw_ghet_t();

        int32_t max_seg = 0;
        for (int ci = 0; ci < n_chunks; ++ci) {
            if (chunk_outs[static_cast<std::size_t>(ci)].n_cands_seen > 0) {
                if (chunks[static_cast<std::size_t>(ci)].seg_id > max_seg) max_seg = chunks[static_cast<std::size_t>(ci)].seg_id;
            }
        }
        const std::size_t n_segs_to = static_cast<std::size_t>(max_seg + 1);
        std::map<std::string, int> chrom_to_id;
        std::vector<int> seg_to_chr(n_segs_to, 0);
        for (int ci = 0; ci < n_chunks; ++ci) {
            if (chunk_outs[static_cast<std::size_t>(ci)].n_cands_seen == 0) continue;
            const auto& ivc = chunks[static_cast<std::size_t>(ci)];
            auto it = chrom_to_id.find(ivc.chrom);
            int cid = 0;
            if (it == chrom_to_id.end()) {
                cid = static_cast<int>(chrom_to_id.size());
                chrom_to_id.emplace(ivc.chrom, cid);
            } else {
                cid = it->second;
            }
            if (ivc.seg_id >= 0) seg_to_chr[static_cast<std::size_t>(ivc.seg_id)] = cid;
        }
        const std::size_t n_chrs_to = std::max<std::size_t>(1, chrom_to_id.size());

        struct UpperObs {
            int32_t seg_id;
            int chr_id;
            double wt;
            double ll_hom;
            double ll_out;
            std::array<double, kNumSymBaf> ll_m;
        };
        std::vector<std::vector<UpperObs>> chr_obs(n_chrs_to);
        std::vector<std::vector<UpperObs>> seg_obs(n_segs_to);
        for (int ci = 0; ci < n_chunks; ++ci) {
            const auto& co = chunk_outs[static_cast<std::size_t>(ci)];
            const int32_t seg_id = std::max<int32_t>(0, chunks[static_cast<std::size_t>(ci)].seg_id);
            const int chr_id = seg_to_chr[static_cast<std::size_t>(seg_id)];
            co.full_sites.for_each([&](const CompactFullSite& fs) {
                if ((fs.flags & 64u) == 0u) return;  // not UpperObs-eligible
                const double best_g = std::max(fs.ll_ghet, fs.ll_ghom);
                if (best_g <= fs.ll_null + 10.0) return;
                const double max_dir_art = std::max({fs.ll_art_of1, fs.ll_art_of2, fs.ll_art_sf, fs.ll_art_sr,
                                                     fs.ll_art_end, fs.ll_art_clip, fs.ll_art_bq, fs.ll_art_mq,
                                                     fs.ll_art_nm, fs.ll_art_multi, fs.ll_art_ss_dmg});
                if (best_g <= max_dir_art) return;
                const int32_t ta = fs.t_ss_alt + fs.t_k_dup;
                const int32_t td = ta + fs.t_ss_ref + (fs.t_n_dup - fs.t_k_dup);
                UpperObs uo{};
                uo.seg_id = seg_id;
                uo.chr_id = chr_id;
                uo.wt = (2 * ta == td) ? 0.5 : 1.0;
                uo.ll_hom = fs.ll_ghom;
                uo.ll_out = eval_to_ll_ghet_compact(fs, co, lw_broad);
                for (int m = 0; m < kNumSymBaf; ++m) uo.ll_m[m] = eval_to_ll_ghet_compact(fs, co, lw_baf[m]);
                chr_obs[static_cast<std::size_t>(uo.chr_id)].push_back(uo);
                seg_obs[static_cast<std::size_t>(uo.seg_id)].push_back(uo);
            });
        }

        const double l_w_het = std::log(0.65);
        const double l_w_hom = std::log(0.30);
        const double l_w_out = std::log(0.05);
        auto eval_bma_logpost = [&](const std::vector<UpperObs>& obs,
                                    const std::array<double, kNumSymBaf>& log_p0) -> std::array<double, kNumSymBaf> {
            std::array<double, kNumSymBaf> lp = log_p0;
            for (const auto& uo : obs) {
                const double hom_out = logsumexp2(l_w_hom + uo.ll_hom, l_w_out + uo.ll_out);
                for (int m = 0; m < kNumSymBaf; ++m) {
                    lp[m] += uo.wt * logsumexp2(l_w_het + uo.ll_m[m], hom_out);
                }
            }
            const double lz = logsumexp_arr(lp.data(), kNumSymBaf);
            for (int m = 0; m < kNumSymBaf; ++m) lp[m] -= lz;
            return lp;
        };

        const std::array<double, kNumSymBaf> base_lp = {0.0, -2.0, -2.0, -2.0, -2.0, -2.0};
        std::vector<std::array<double, kNumSymBaf>> lp_chr(n_chrs_to);
        for (std::size_t c = 0; c < n_chrs_to; ++c) {
            lp_chr[c] = eval_bma_logpost(chr_obs[c], base_lp);
        }
        std::vector<std::array<double, kVafGrid>> lw_ghet_seg(n_segs_to);
        for (std::size_t s = 0; s < n_segs_to; ++s) {
            const auto& lpc = lp_chr[static_cast<std::size_t>(seg_to_chr[s])];
            std::array<double, kNumSymBaf> seg_lp0{};
            constexpr double kSegJumpProb = 0.05; // Segment copy-number state transition probability from chromosome prior.
            const double l_stay = std::log1p(-kSegJumpProb);
            const double l_jump = std::log(kSegJumpProb / static_cast<double>(kNumSymBaf));
            for (int m = 0; m < kNumSymBaf; ++m) seg_lp0[m] = logsumexp2(l_stay + lpc[m], l_jump);
            const auto lps = eval_bma_logpost(seg_obs[s], seg_lp0);
            for (int g = 0; g < kVafGrid; ++g) {
                double buf[kNumSymBaf];
                for (int m = 0; m < kNumSymBaf; ++m) buf[m] = lps[m] + lw_baf[m][g];
                lw_ghet_seg[s][g] = logsumexp_arr(buf, kNumSymBaf);
            }
            const double lz = logsumexp_arr(lw_ghet_seg[s].data(), kVafGrid);
            for (int g = 0; g < kVafGrid; ++g) lw_ghet_seg[s][g] -= lz;
        }
        const double lp_ghet_ch = pr0.lp_ghet;
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_chunks >= 2)
#endif
        for (int ci = 0; ci < n_chunks; ++ci) {
            auto& co = chunk_outs[static_cast<std::size_t>(ci)];
            if (co.eb_sites.empty() && co.full_sites.empty()) continue;
            const std::size_t s = static_cast<std::size_t>(std::max<int32_t>(0, chunks[static_cast<std::size_t>(ci)].seg_id));
            const auto& lwg = lw_ghet_seg[s];
            co.full_sites.for_each_mut([&](CompactFullSite& fs) {
                fs.ll_ghet = eval_to_ll_ghet_compact(fs, co, lwg);
            });
            co.eb_sites.for_each_mut([&](CompactEbSite& eb) {
                finalize_compact_eb_to_ghet(eb, lwg, lp_ghet_ch);
            });
        }
        refresh_to_loc_priors();
    }

    // Empirical-Bayes EM for continuous Tumor-in-Normal (alpha_TiN in [0, 0.25])
    int n_iter = 1;
    if (has_normal && (known || total_cands_seen > 0)) {
        const ChannelLogPriors pr_init = ChannelLogPriors::from(res.channel);
        std::vector<std::pair<int, size_t>> tin_pool;
        for (int ci = 0; ci < n_chunks && !known; ++ci) {
            const auto& co = chunk_outs[static_cast<std::size_t>(ci)];
            for (size_t fi = 0; fi < co.full_sites.size(); ++fi) {
                const auto& fs = co.full_sites[fi];
                if (fs.tin_idx == CompactFullSite::kNoIdx) continue;
                LocusScore sc0 = score_compact_full(fs, co, res.channel.lw_som, pr_init);
                if (sc0.filter == FilterCode::PASS
                    || sc0.filter == FilterCode::ARTIFACT_SHARED
                    || sc0.filter == FilterCode::LOW_EV) {
                    double ll_som_to = kNegInf, ll_null_to = kNegInf, ll_art_to = kNegInf;
                    tumor_only_lls_compact(fs, co, res.channel.lw_som, ll_som_to, ll_null_to, ll_art_to);
                    if (ll_som_to - ll_null_to > 18.0 && ll_som_to - ll_art_to > 2.0) {
                        tin_pool.emplace_back(ci, fi);
                    }
                }
            }
        }
        if (known || tin_pool.size() >= 3) {
            // Contig-wide O(N log N) sort + O(N) two-pointer +-50 kb sliding window (region-split invariant).
            const double tin_e_unif = std::max(
                1.0,
                static_cast<double>(tin_pool.size()) * 100000.0
                    / std::max(100000.0, static_cast<double>(res.callable_bp))
            );
            struct TinOrd { size_t orig; int cid; int64_t pos0; };
            std::unordered_map<std::string, int> chrom_to_cid;
            std::vector<TinOrd> tin_ord;
            tin_ord.reserve(tin_pool.size());
            for (size_t i = 0; i < tin_pool.size(); ++i) {
                const auto& idx = tin_pool[i];
                const std::string& cname = chunks[static_cast<std::size_t>(idx.first)].chrom;
                auto it_c = chrom_to_cid.find(cname);
                int cid = (it_c != chrom_to_cid.end()) ? it_c->second : (chrom_to_cid[cname] = static_cast<int>(chrom_to_cid.size()));
                const int64_t p0 = chunk_outs[static_cast<std::size_t>(idx.first)].full_sites[idx.second].pos0;
                tin_ord.push_back({i, cid, p0});
            }
            std::sort(tin_ord.begin(), tin_ord.end(), [](const TinOrd& a, const TinOrd& b) {
                if (a.cid != b.cid) return a.cid < b.cid;
                if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
                return a.orig < b.orig;
            });
            std::vector<double> tin_w(tin_pool.size(), 1.0);
            size_t run_s = 0;
            while (run_s < tin_ord.size()) {
                size_t run_e = run_s + 1;
                while (run_e < tin_ord.size() && tin_ord[run_e].cid == tin_ord[run_s].cid) ++run_e;
                size_t lo = run_s, hi = run_s;
                for (size_t k = run_s; k < run_e; ++k) {
                    const int64_t pk = tin_ord[k].pos0;
                    while (lo < run_e && pk - tin_ord[lo].pos0 > 50000) ++lo;
                    while (hi < run_e && tin_ord[hi].pos0 - pk <= 50000) ++hi;
                    const int n_near = static_cast<int>(hi - lo);
                    tin_w[tin_ord[k].orig] = std::min(1.0, tin_e_unif / static_cast<double>(std::max(1, n_near)));
                }
                run_s = run_e;
            }
            double alpha = known ? std::clamp(known->tumor_in_normal, 0.0, 0.25) : 0.0;
            bool tin_conv = known != nullptr;
            for (int it = 0; it < 20 && !known; ++it) {
                ++n_iter;
                double num = 0.0;
                double den = 0.0;
                double unw_num = 0.0;
                double unw_den = 0.0;
                for (size_t i = 0; i < tin_pool.size(); ++i) {
                    const auto& idx = tin_pool[i];
                    const auto& fs = chunk_outs[static_cast<std::size_t>(idx.first)].full_sites[idx.second];
                    int32_t t_alt = fs.t_ss_alt + fs.t_k_dup;
                    int32_t t_dp = t_alt + fs.t_ss_ref + (fs.t_n_dup - fs.t_k_dup);
                    double f_t = static_cast<double>(t_alt) / static_cast<double>(t_dp);
                    double e_n = res.channel.eps_n[fs.si];
                    double pn = clamp_prob(e_n + std::max(alpha, 0.005) * f_t, 1e-6);
                    double ll_s = log_betabinom(fs.n_alt, fs.n_dp, 250.0 * pn, 250.0 * (1.0 - pn))
                                + std::log(res.channel.pi_som);
                    double ll_a = log_betabinom(fs.n_alt, fs.n_dp, 0.05 + 40.0 * f_t, 0.05 + 40.0 * (1.0 - f_t))
                                + std::log(res.channel.pi_art_shared);
                    double r_s = std::exp(ll_s - logsumexp2(ll_s, ll_a));
                    double excess = std::max(0.0, static_cast<double>(fs.n_alt) - static_cast<double>(fs.n_dp) * e_n);
                    const double rs_ex = r_s * excess;
                    const double rs_dp = r_s * static_cast<double>(fs.n_dp) * f_t;
                    num += tin_w[i] * rs_ex;
                    den += tin_w[i] * rs_dp;
                    unw_num += rs_ex;
                    unw_den += rs_dp;
                }
                double new_alpha = 0.0;
                if (unw_den > 50.0 && unw_num > 1.5) {
                    const double w_num = num / unw_num;
                    const double w_den = den / unw_den;
                    new_alpha = std::clamp((num - 1.0 * w_num) / (den + 40.0 * w_den), 0.0, 0.25);
                }
                if (std::abs(new_alpha - alpha) < 1e-5) { alpha = new_alpha; tin_conv = true; break; }
                alpha = new_alpha;
            }
            res.channel.tin_fraction = alpha;
            res.converged = res.converged && tin_conv;
            if (alpha > 1e-4) {
#ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_chunks >= 2)
#endif
                for (int ci = 0; ci < n_chunks; ++ci) {
                    auto& co = chunk_outs[static_cast<std::size_t>(ci)];
                    co.full_sites.for_each_mut([&](CompactFullSite& fs) { update_compact_full_tin(fs, co, res.channel); });
                    const ChannelModel here = channel_at(ci);
                    co.eb_sites.for_each_mut([&](CompactEbSite& eb) { update_compact_eb_tin(eb, here); });
                }
            }
        }
        // Release tumor-only TiN auxiliary buffers immediately after TiN EM completes.
        for (auto& co : chunk_outs) std::vector<TinAux>().swap(co.tin_aux);
    }

    // Joint Empirical-Bayes EM for SNV/indel mixture priors and Hierarchical-Bayes (145-model D2c BMA) somatic VAF prior.
    // Runs whenever callable_bp > 0 (including zero-candidate regions -> exact Jeffreys posterior mean).
    if (res.callable_bp > 0) {
        const double n0_pi = 2.0e6;
        const double n_call = static_cast<double>(res.callable_bp);
        constexpr int kNumVafModels = BmaVafGrid::kNumVafModels;
        auto binom_ge2 = [](double dn, double f) -> double {
            if (dn < 2.0) return 1.0;
            double lq = std::log1p(-f);
            double x = -dn * lq;
            double p1 = dn * f * std::exp((dn - 1.0) * lq);
            return std::clamp(-std::expm1(-x) - p1, 1e-12, 1.0);
        };
        const double a0_pi = 0.5;
        uint64_t hist_tot = 0;
        for (int d = 5; d < 512; ++d) hist_tot += global_tdp_hist[static_cast<std::size_t>(d)];
        std::array<double, kVafGrid> pdet_bar_g{};
        if (hist_tot > 0) {
            const double inv_ht = 1.0 / static_cast<double>(hist_tot);
            for (int g = 0; g < kVafGrid; ++g) {
                double s = 0.0;
                for (int d = 5; d < 512; ++d) {
                    const uint64_t cnt = global_tdp_hist[static_cast<std::size_t>(d)];
                    if (cnt > 0) s += static_cast<double>(cnt) * binom_ge2(static_cast<double>(d), kVafPts[g]);
                }
                pdet_bar_g[g] = std::clamp(s * inv_ht, 1e-12, 1.0);
            }
        }
        std::array<double, kNumVafModels> pdet_bar_m{};
        for (int m = 0; m < kNumVafModels; ++m) {
            double s = 0.0;
            for (int g = 0; g < kVafGrid; ++g) s += bma.w_models[m][g] * pdet_bar_g[g];
            pdet_bar_m[m] = std::clamp(s, 1e-12, 1.0);
        }

        double hp_all_sum = static_cast<double>(merged_cal.hp_tot[0] + merged_cal.hp_tot[1] + merged_cal.hp_tot[2] + merged_cal.hp_tot[3]);
        const double rb0_ind_frac = (hp_all_sum > 100.0) ? std::clamp(static_cast<double>(merged_cal.hp_tot[0]) / hp_all_sum, 0.5, 1.0) : 1.0;

        struct ChunkEbAcc {
            double sum_r_or = 0.0;
            double sum_r_str = 0.0;
            double sum_r_end = 0.0;
            double sum_r_sh = 0.0;
            double sum_r_sh_abs = 0.0;
            double sum_r_rb0 = 0.0;
            double sum_r_ind_rb0 = 0.0;
            double sum_r_ind_sh = 0.0;
            double sum_r_ind_sh_abs = 0.0;
            double sum_w_ind = 0.0;
            std::array<double, kNumVafModels> log_ev_delta{};
        };
        // Chunks without candidates contribute only zeros. Keep a compact
        // ordered list of the rest; in a fragmented target panel most
        // chunks need no model grid, nor a visit on any of the EM turns.
        std::vector<int> active;
        for (int ci = 0; ci < n_chunks; ++ci) {
            const auto& co = chunk_outs[static_cast<std::size_t>(ci)];
            if (!co.eb_sites.empty() || !co.full_sites.empty()) active.push_back(ci);
        }
        const int n_active = static_cast<int>(active.size());
        std::vector<ChunkEbAcc> chunk_accs(active.size());

        bool eb_conv = false;
        for (int it = 0; it < 100; ++it) {
            const auto lw_old = res.channel.lw_som;
            const ChannelLogPriors pr_old = ChannelLogPriors::from(res.channel);

#ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads) if(n_active >= 2)
#endif
            for (int j = 0; j < n_active; ++j) {
                const int ci = active[static_cast<std::size_t>(j)];
                ChunkEbAcc acc;
                const auto& co = chunk_outs[static_cast<std::size_t>(ci)];
                std::array<double, kVafGrid> vp{};
                std::array<double, kVafGrid> lvp_minus_old{};

                auto accum_bma_snv = [&](double r, int32_t td, const double* vp_p) {
                    if (td < 2) return;
                    int n_act = 0;
                    int act_idx[kVafGrid];
                    for (int g = 0; g < kVafGrid; ++g) {
                        if (vp_p[g] > 1e-250) {
                            lvp_minus_old[n_act] = std::log(vp_p[g]) - lw_old[g];
                            act_idx[n_act] = g;
                            ++n_act;
                        }
                    }
                    if (n_act == 0) return;
                    for (int m = 0; m < kNumVafModels; ++m) {
                        double mx = kNegInf;
                        for (int ai = 0; ai < n_act; ++ai) {
                            double tv = lvp_minus_old[ai] + bma.lw_models[m][act_idx[ai]];
                            if (tv > mx) mx = tv;
                        }
                        double s = 0.0;
                        for (int ai = 0; ai < n_act; ++ai) {
                            s += std::exp(lvp_minus_old[ai] + bma.lw_models[m][act_idx[ai]] - mx);
                        }
                        acc.log_ev_delta[m] += r * (mx + std::log(s));
                    }
                };
                auto accum_ind_w = [&](double ri, int32_t td, const double* vp_p) {
                    double dn = static_cast<double>(std::max<int32_t>(1, td));
                    for (int g = 0; g < kVafGrid; ++g) {
                        double q_det = 1.0;
                        if (td >= 2) {
                            double f = kVafPts[g];
                            double log_q = std::log1p(-f);
                            double p0 = std::exp(dn * log_q);
                            double p1 = dn * f * std::exp((dn - 1.0) * log_q);
                            q_det = std::clamp(1.0 - p0 - p1, 0.20, 1.0);
                        }
                        acc.sum_w_ind += (ri * vp_p[g]) / q_det;
                    }
                };

                co.eb_sites.for_each([&](const CompactEbSite& eb) {
                    double p_som = 0.0, p_or = 0.0, p_str = 0.0, p_end = 0.0, p_sh = 0.0, p_sh_abs = 0.0;
                    eval_compact_eb_site(eb, lw_old, pr_old, p_som, p_or, p_str, p_end, p_sh, p_sh_abs, nullptr);
                    const bool is_ind = (eb.flags & 1u) != 0u;
                    const bool sh_el = (eb.flags & 8u) != 0u;
                    if (is_ind) {
                        acc.sum_r_ind_rb0 += p_som;
                        if (sh_el) {
                            acc.sum_r_ind_sh += p_sh;
                            acc.sum_r_ind_sh_abs += p_sh_abs;
                        }
                        if (p_som >= 1e-4) {
                            eval_compact_eb_site(eb, lw_old, pr_old, p_som, p_or, p_str, p_end, p_sh, p_sh_abs, vp.data());
                            accum_ind_w(p_som, static_cast<int32_t>(eb.td), vp.data());
                        }
                    } else {
                        acc.sum_r_rb0 += p_som;
                        acc.sum_r_or += p_or;
                        acc.sum_r_str += p_str;
                        acc.sum_r_end += p_end;
                        if (sh_el) {
                            acc.sum_r_sh += p_sh;
                            acc.sum_r_sh_abs += p_sh_abs;
                        }
                        if (p_som >= 1e-4) {
                            eval_compact_eb_site(eb, lw_old, pr_old, p_som, p_or, p_str, p_end, p_sh, p_sh_abs, vp.data());
                            accum_bma_snv(p_som, static_cast<int32_t>(eb.td), vp.data());
                        }
                    }
                });
                co.full_sites.for_each([&](const CompactFullSite& fs) {
                    if ((fs.flags & 16u) == 0u) return;  // not EB-eligible
                    LocusScore sc = score_compact_full(fs, co, lw_old, pr_old, vp.data());
                    const bool is_ind = (fs.flags & 1u) != 0u;
                    const bool sh_el = (fs.flags & 32u) != 0u;
                    const int32_t td = (fs.t_ss_alt + fs.t_k_dup) + fs.t_ss_ref + (fs.t_n_dup - fs.t_k_dup);
                    if (is_ind) {
                        acc.sum_r_ind_rb0 += sc.post;
                        if (sh_el) {
                            acc.sum_r_ind_sh += static_cast<double>(sc.post_shared);
                            acc.sum_r_ind_sh_abs += static_cast<double>(sc.post_shared_abs);
                        }
                        if (sc.post >= 1e-4) accum_ind_w(sc.post, td, vp.data());
                    } else {
                        acc.sum_r_rb0 += sc.post;
                        acc.sum_r_or += static_cast<double>(sc.post_orient);
                        acc.sum_r_str += static_cast<double>(sc.post_strand);
                        acc.sum_r_end += static_cast<double>(sc.post_end);
                        if (sh_el) {
                            acc.sum_r_sh += static_cast<double>(sc.post_shared);
                            acc.sum_r_sh_abs += static_cast<double>(sc.post_shared_abs);
                        }
                        if (sc.post >= 1e-4) accum_bma_snv(sc.post, td, vp.data());
                    }
                });
                chunk_accs[static_cast<std::size_t>(j)] = acc;
            }

            // Canonical chunk-order reduction (strict 1t == Nt invariance).
            std::array<double, kNumVafModels> log_ev = bma.log_p0;
            double sum_r_or = 0.0, sum_r_str = 0.0, sum_r_end = 0.0, sum_r_sh = 0.0, sum_r_sh_abs = 0.0;
            double sum_r_rb0 = 0.0, sum_r_ind_rb0 = 0.0, sum_r_ind_sh = 0.0, sum_r_ind_sh_abs = 0.0, sum_w_ind = 0.0;
            for (const ChunkEbAcc& a : chunk_accs) {
                sum_r_or += a.sum_r_or;
                sum_r_str += a.sum_r_str;
                sum_r_end += a.sum_r_end;
                sum_r_sh += a.sum_r_sh;
                sum_r_sh_abs += a.sum_r_sh_abs;
                sum_r_rb0 += a.sum_r_rb0;
                sum_r_ind_rb0 += a.sum_r_ind_rb0;
                sum_r_ind_sh += a.sum_r_ind_sh;
                sum_r_ind_sh_abs += a.sum_r_ind_sh_abs;
                sum_w_ind += a.sum_w_ind;
                for (int m = 0; m < kNumVafModels; ++m) log_ev[m] += a.log_ev_delta[m];
            }
            if (known) for (int g = 0; g < kVafGrid; ++g) {
                sum_r_rb0 += known->found[g];
                for (int m = 0; m < kNumVafModels; ++m) log_ev[m] += known->found[g] * bma.lw_models[m][g];
            }

            for (int m = 0; m < kNumVafModels; ++m) {
                log_ev[m] -= (sum_r_rb0 + a0_pi) * std::log(n0_pi + n_call * pdet_bar_m[m]);
            }
            double lz_ev = logsumexp_arr(log_ev.data(), kNumVafModels);
            std::array<double, kNumVafModels> lpost_m{};
            for (int m = 0; m < kNumVafModels; ++m) lpost_m[m] = log_ev[m] - lz_ev;
            std::array<double, kVafGrid> lw_new{};
            for (int g = 0; g < kVafGrid; ++g) {
                double buf[kNumVafModels];
                for (int m = 0; m < kNumVafModels; ++m) buf[m] = lpost_m[m] + bma.lw_models[m][g];
                lw_new[g] = logsumexp_arr(buf, kNumVafModels);
            }
            double lz_w = logsumexp_arr(lw_new.data(), kVafGrid);
            double mean_v = 0.0, var_v = 0.0, p_det_bar = 0.0;
            for (int g = 0; g < kVafGrid; ++g) {
                lw_new[g] -= lz_w;
                double wg = std::exp(lw_new[g]);
                mean_v += wg * kVafPts[g];
                p_det_bar += wg * pdet_bar_g[g];
            }
            for (int g = 0; g < kVafGrid; ++g) {
                double wg = std::exp(lw_new[g]);
                double d = kVafPts[g] - mean_v;
                var_v += wg * d * d;
            }
            p_det_bar = std::clamp(p_det_bar, 1e-6, 1.0);
            double conc_v = std::clamp(mean_v * (1.0 - mean_v) / std::max(1e-6, var_v) - 1.0, 1.0, BmaVafGrid::kVafConcGrid.back());
            double new_a = mean_v * conc_v;
            double new_b = (1.0 - mean_v) * conc_v;

            // Jeffreys Gamma(0.5, n0_pi) posterior mean is strictly positive for any count (including zero); 1e-12 guards log(0) only.
            double new_pi = std::clamp((sum_r_rb0 + a0_pi) / (n_call * p_det_bar + n0_pi), 1.0e-12, 2.0e-3);
            double new_pi_or = std::clamp((0.5 * sum_r_or + 0.2) / (n_call + n0_pi), 1.0e-7, 2.0e-4);
            double new_pi_str = std::clamp((0.5 * sum_r_str + 0.2) / (n_call + n0_pi), 1.0e-7, 2.0e-4);
            double new_pi_end = std::clamp((sum_r_end + 0.2) / (n_call + n0_pi), 1.0e-7, 2.0e-4);
            double new_pi_sh = std::clamp((sum_r_sh + 1.0) / (n_call + n0_pi), 5.0e-7, 2.0e-4);
            double new_pi_sh_abs = std::clamp((sum_r_sh_abs + 0.02) / (n_call + n0_pi), 1.0e-8, 2.0e-4);
            double p_det_ind = (sum_w_ind > 1e-6) ? std::clamp(sum_r_ind_rb0 / sum_w_ind, 0.35, 1.0) : 1.0;
            double n_call_ind0 = n_call * rb0_ind_frac;
            double new_pi_ind = std::clamp((sum_r_ind_rb0 / p_det_ind + 3.0) / (n_call_ind0 + n0_pi), 1.0e-12, 2.0e-3);
            double new_pi_sh_ind = std::clamp((sum_r_ind_sh + 1.0) / (n_call + n0_pi), 5.0e-7, 5.0e-2);
            double new_pi_sh_abs_ind = std::clamp((sum_r_ind_sh_abs + 0.02) / (n_call + n0_pi), 1.0e-8, 5.0e-2);
            double dlp = std::abs(std::log(new_pi) - std::log(res.channel.pi_som));
            double dlpo = std::abs(std::log(new_pi_or) - std::log(res.channel.pi_art_orient));
            double dlpst = std::abs(std::log(new_pi_str) - std::log(res.channel.pi_art_strand));
            double dlpe = std::abs(std::log(new_pi_end) - std::log(res.channel.pi_art_end));
            double dlps = std::abs(std::log(new_pi_sh) - std::log(res.channel.pi_art_shared));
            double dlpi = std::abs(std::log(new_pi_ind) - std::log(res.channel.pi_som_indel));
            double dlpsi = std::abs(std::log(new_pi_sh_ind) - std::log(res.channel.pi_art_shared_indel));
            double dlw = 0.0;
            for (int g = 0; g < kVafGrid; ++g) dlw = std::max(dlw, std::abs(lw_new[g] - lw_old[g]));
            res.channel.pi_som = new_pi;
            res.channel.pi_art_orient = new_pi_or;
            res.channel.pi_art_strand = new_pi_str;
            res.channel.pi_art_end = new_pi_end;
            res.channel.pi_art_shared = new_pi_sh;
            res.channel.pi_art_shared_abs = new_pi_sh_abs;
            res.channel.pi_som_indel = new_pi_ind;
            res.channel.pi_art_shared_indel = new_pi_sh_ind;
            res.channel.pi_art_shared_abs_indel = new_pi_sh_abs_ind;
            res.channel.vaf_alpha = new_a;
            res.channel.vaf_beta = new_b;
            res.channel.lw_som = lw_new;
            refresh_to_loc_priors();
            if (dlp < 0.02 && dlpo < 0.05 && dlpst < 0.05 && dlpe < 0.05 && dlps < 0.05 && dlpi < 0.02 && dlpsi < 0.05 && dlw < 0.03) {
                eb_conv = true;
                break;
            }
            ++n_iter;
        }
        res.converged = res.converged && eb_conv;
    }

    // Final exact scoring of Tier-1 sites and materialization of emitted calls (PASS or post >= 0.05).
    const ChannelLogPriors pr_final = ChannelLogPriors::from(res.channel);
    for (int ci = 0; ci < n_chunks; ++ci) {
        auto& co = chunk_outs[static_cast<std::size_t>(ci)];
        co.eb_sites.clear();
        if (!co.full_sites.empty()) {
            const auto& ivc = chunks[static_cast<std::size_t>(ci)];
            const size_t base_out = res.candidates.size();
            co.full_sites.for_each([&](const CompactFullSite& fs) {
                LocusScore sc = score_compact_full(fs, co, res.channel.lw_som, pr_final);
                if (sc.filter != FilterCode::PASS && sc.post < kEmitPostMin) return;
                res.candidates.push_back(materialize_candidate(fs, co, ivc, sc));
            });
            std::sort(res.candidates.begin() + static_cast<std::ptrdiff_t>(base_out), res.candidates.end(),
                      [](const CandidateCall& a, const CandidateCall& b) {
                          if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
                          if (a.ref != b.ref) return a.ref < b.ref;
                          return a.alt < b.alt;
                      });
        }
        co = ChunkOut{};
    }
    std::vector<ChunkOut>().swap(chunk_outs);
    trim_heap_pages();

    res.n_iter = n_iter;
    return res;
}

// ---------------------------------------------------------------------------
// Read-backed normal micro-haplotype phasing & QNAME-deduplicated tumor counts
// ---------------------------------------------------------------------------
// Phases adjacent germline het SNPs strictly from the normal BAM using
// concordant paired-end fragments (>= kMicrohapMinLinks fragments, zero
// discordant), drops any cycle with a phase-parity conflict, then counts each
// tumor DNA fragment (QNAME) at most once per phase block so overlapping reads
// spanning multiple linked SNPs are never double-counted.

struct MicrohapResult {
    std::vector<int32_t> seg;
    std::vector<int32_t> t_dp;
    std::vector<int32_t> t_alt;
};

namespace detail_microhap {

inline constexpr int kMinMapq = 30;                 // Matches n_clean_cnt / t_clean_cnt MAPQ floor.
inline constexpr int kMinBq = 20;                   // Matches n_clean_cnt / t_clean_cnt Phred BQ floor.
inline constexpr int32_t kMinBlockDp = 8;           // Matches germline het-SNP minimum tumor depth floor.
inline constexpr int64_t kMaxSpanBp = 2'000'000;    // Target window span before splitting at a wide gap.
inline constexpr int64_t kSplitGapBp = 10'000;      // Gap threshold for bounded-memory window splits.
inline constexpr int64_t kHardSpanBp = 8'000'000;   // Hard window span cap for bounded per-thread RAM.
inline constexpr uint16_t kSkipFlags =
    BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY | BAM_FDUP;

struct FragObs {
    std::string qname;
    int32_t idx;
    uint8_t val;  // normal: base 0..3; tumor: haplotype bit (1=hap0, 2=hap1)
};

struct EdgeVote {
    int32_t u;
    int32_t v;
    uint8_t rel;  // 0=cis, 1=trans
};

struct Task {
    int32_t seg_id;
    std::string chrom;
    std::vector<int64_t> pos;
    std::vector<int32_t> raw_dp;
    std::vector<int32_t> raw_alt;
};

template <typename Fn>
inline void visit_clean_snp_bases(
    BamSequence& sequence,
    samFile* fp,
    hts_idx_t* idx,
    int tid,
    const std::vector<int64_t>& sorted_pos,
    bam1_t* b,
    Fn&& on_base
) {
    if (tid < 0 || sorted_pos.empty()) return;
    HtsItrPtr itr(sam_itr_queryi(
        idx, tid,
        static_cast<hts_pos_t>(sorted_pos.front()),
        static_cast<hts_pos_t>(sorted_pos.back() + 1)
    ));
    while (itr && safe_sam_itr_next(sequence, fp, itr, b) >= 0) {
        if (b->core.flag & kSkipFlags) continue;
        if (effective_mapq(b) < kMinMapq) continue;
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) continue;
        const uint8_t* qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        if (!has_qual) continue;
        const int64_t rs = b->core.pos;
        const int64_t re = bam_endpos(b);
        auto it_lo = std::lower_bound(sorted_pos.begin(), sorted_pos.end(), rs);
        if (it_lo == sorted_pos.end() || *it_lo >= re) continue;
        std::size_t cur = static_cast<std::size_t>(it_lo - sorted_pos.begin());
        const std::size_t n_pos = sorted_pos.size();
        const uint8_t* seq = bam_get_seq(b);
        const uint32_t* cigar = bam_get_cigar(b);
        const char* qn = bam_get_qname(b);
        int64_t rp = rs;
        int32_t qp = 0;
        for (uint32_t ci = 0; ci < b->core.n_cigar && cur < n_pos && sorted_pos[cur] < re; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int64_t ln = static_cast<int64_t>(bam_cigar_oplen(cigar[ci]));
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                const int64_t rend = rp + ln;
                while (cur < n_pos && sorted_pos[cur] < rp) ++cur;
                while (cur < n_pos && sorted_pos[cur] < rend) {
                    const int32_t qidx = qp + static_cast<int32_t>(sorted_pos[cur] - rp);
                    if (qidx >= 0 && qidx < qlen) {
                        if (static_cast<int>(bam_bq_at(qual, qidx, qlen, true)) >= kMinBq) {
                            const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                            if (qb >= 0) on_base(qn, static_cast<int32_t>(cur), static_cast<uint8_t>(qb));
                        }
                    }
                    ++cur;
                }
                rp = rend;
                qp += static_cast<int32_t>(ln);
            } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                qp += static_cast<int32_t>(ln);
            } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }
    }
}

inline void run_task(
    const Task& task,
    ThreadHandles& h,
    std::vector<int32_t>& out_dp,
    std::vector<int32_t>& out_alt
) {
    const std::size_t m = task.pos.size();
    auto emit_raw = [&]() {
        out_dp.insert(out_dp.end(), task.raw_dp.begin(), task.raw_dp.end());
        out_alt.insert(out_alt.end(), task.raw_alt.begin(), task.raw_alt.end());
    };
    if (m < 2) { emit_raw(); return; }
    const int ntid = sam_hdr_name2tid(h.nh.get(), task.chrom.c_str());
    const int ttid = sam_hdr_name2tid(h.th.get(), task.chrom.c_str());
    if (ntid < 0 || ttid < 0) { emit_raw(); return; }

    const int64_t s0 = task.pos.front();
    const int64_t e0 = task.pos.back() + 1;
    const std::string rseq = fetch_ref_upper(h.fai.get(), task.chrom, s0, e0);
    std::vector<int8_t> ref_b(m, -1);
    for (std::size_t i = 0; i < m; ++i) {
        const std::size_t off = static_cast<std::size_t>(task.pos[i] - s0);
        if (off < rseq.size()) ref_b[i] = static_cast<int8_t>(base_to_idx(rseq[off]));
    }

    // 1. Collect normal fragment base observations at germline het SNPs
    std::vector<FragObs> nobs;
    nobs.reserve(m * 16);
    std::vector<std::array<uint32_t, 4>> alt_cnt(m, {0, 0, 0, 0});
    visit_clean_snp_bases(
        h.n_stream.sequence, h.nf.get(), h.ni.get(), ntid, task.pos, h.b.get(),
        [&](const char* qn, int32_t li, uint8_t qb) {
            if (ref_b[static_cast<std::size_t>(li)] >= 0 && static_cast<int8_t>(qb) != ref_b[static_cast<std::size_t>(li)]) {
                ++alt_cnt[static_cast<std::size_t>(li)][qb];
            }
            nobs.push_back({qn, li, qb});
        }
    );
    std::vector<int8_t> alt_b(m, -1);
    for (std::size_t i = 0; i < m; ++i) {
        uint32_t best_c = 0;
        for (int a = 0; a < 4; ++a) {
            if (alt_cnt[i][static_cast<std::size_t>(a)] > best_c) {
                best_c = alt_cnt[i][static_cast<std::size_t>(a)];
                alt_b[i] = static_cast<int8_t>(a);
            }
        }
    }

    // 2. Build concordant cis/trans phase edges from normal fragments (sorted for determinism)
    std::sort(nobs.begin(), nobs.end(), [](const FragObs& a, const FragObs& b) {
        if (a.qname != b.qname) return a.qname < b.qname;
        if (a.idx != b.idx) return a.idx < b.idx;
        return a.val < b.val;
    });
    std::vector<EdgeVote> votes;
    std::vector<std::pair<int32_t, uint8_t>> uniq;
    for (std::size_t a = 0; a < nobs.size(); ) {
        std::size_t c = a + 1;
        while (c < nobs.size() && nobs[c].qname == nobs[a].qname) ++c;
        if (c - a >= 2) {
            uniq.clear();
            bool ok_frag = true;
            for (std::size_t k = a; k < c; ++k) {
                if (!uniq.empty() && uniq.back().first == nobs[k].idx) {
                    if (uniq.back().second != nobs[k].val) { ok_frag = false; break; }
                } else {
                    uniq.emplace_back(nobs[k].idx, nobs[k].val);
                }
            }
            if (ok_frag && uniq.size() >= 2) {
                for (std::size_t i = 0; i < uniq.size(); ++i) {
                    const int32_t ui = uniq[i].first;
                    const int8_t bu = static_cast<int8_t>(uniq[i].second);
                    const int gu = (bu == ref_b[static_cast<std::size_t>(ui)]) ? 0
                                 : (bu == alt_b[static_cast<std::size_t>(ui)] ? 1 : -1);
                    if (gu < 0) continue;
                    for (std::size_t j = i + 1; j < uniq.size(); ++j) {
                        const int32_t vi = uniq[j].first;
                        const int8_t bv = static_cast<int8_t>(uniq[j].second);
                        const int gv = (bv == ref_b[static_cast<std::size_t>(vi)]) ? 0
                                     : (bv == alt_b[static_cast<std::size_t>(vi)] ? 1 : -1);
                        if (gv < 0) continue;
                        votes.push_back({ui, vi, static_cast<uint8_t>(gu != gv)});
                    }
                }
            }
        }
        a = c;
    }
    nobs.clear();
    nobs.shrink_to_fit();

    // Keep running even when votes is empty so singleton SNPs are QNAME-deduplicated
    std::sort(votes.begin(), votes.end(), [](const EdgeVote& a, const EdgeVote& b) {
        if (a.u != b.u) return a.u < b.u;
        return a.v < b.v;
    });
    // Exact binomial phase-edge LLR vs 50/50 random/paralogous phasing at pair error rate e = 2 * 10^(-kMinBq/10)
    const double pair_err = 2.0 * std::pow(10.0, -0.1 * static_cast<double>(kMinBq));
    const double llr_maj = std::log((1.0 - pair_err) / 0.5);
    const double llr_min = std::log(pair_err / 0.5);
    struct StrongEdge {
        int32_t u;
        int32_t v;
        int32_t margin;
        int32_t maj;
        uint8_t rel;
    };
    std::vector<StrongEdge> edges;
    for (std::size_t a = 0; a < votes.size(); ) {
        std::size_t c = a + 1;
        int32_t cis = 0, trs = 0;
        while (c < votes.size() && votes[c].u == votes[a].u && votes[c].v == votes[a].v) ++c;
        for (std::size_t k = a; k < c; ++k) {
            if (votes[k].rel == 0) ++cis;
            else ++trs;
        }
        const int32_t maj = (cis >= trs) ? cis : trs;
        const int32_t mn = (cis >= trs) ? trs : cis;
        const double edge_llr = static_cast<double>(maj) * llr_maj + static_cast<double>(mn) * llr_min;
        if (maj >= 1 && edge_llr > 0.0) {
            edges.push_back({votes[a].u, votes[a].v, maj - mn, maj, static_cast<uint8_t>(trs > cis)});
        }
        a = c;
    }
    votes.clear();
    votes.shrink_to_fit();

    // 3. Deterministic strength-ordered Union-Find with parity (maximum-support conflict-free phasing forest)
    std::sort(edges.begin(), edges.end(), [](const StrongEdge& a, const StrongEdge& b) {
        if (a.margin != b.margin) return a.margin > b.margin;
        if (a.maj != b.maj) return a.maj > b.maj;
        if (a.u != b.u) return a.u < b.u;
        return a.v < b.v;
    });
    std::vector<int32_t> parent(m);
    std::vector<uint8_t> par(m, 0);
    for (std::size_t i = 0; i < m; ++i) parent[i] = static_cast<int32_t>(i);
    auto find_root = [&](int32_t x) -> std::pair<int32_t, uint8_t> {
        int32_t cur = x;
        uint8_t p = 0;
        while (parent[static_cast<std::size_t>(cur)] != cur) {
            p ^= par[static_cast<std::size_t>(cur)];
            cur = parent[static_cast<std::size_t>(cur)];
        }
        int32_t root = cur;
        // Path compression
        cur = x;
        uint8_t acc = p;
        while (parent[static_cast<std::size_t>(cur)] != root) {
            int32_t nxt = parent[static_cast<std::size_t>(cur)];
            uint8_t cur_p = par[static_cast<std::size_t>(cur)];
            parent[static_cast<std::size_t>(cur)] = root;
            par[static_cast<std::size_t>(cur)] = acc;
            acc ^= cur_p;
            cur = nxt;
        }
        return {root, p};
    };
    for (const auto& e : edges) {
        auto [ru, pu] = find_root(e.u);
        auto [rv, pv] = find_root(e.v);
        if (ru != rv) {
            if (ru < rv) {
                parent[static_cast<std::size_t>(rv)] = ru;
                par[static_cast<std::size_t>(rv)] = static_cast<uint8_t>(pu ^ pv ^ e.rel);
            } else {
                parent[static_cast<std::size_t>(ru)] = rv;
                par[static_cast<std::size_t>(ru)] = static_cast<uint8_t>(pu ^ pv ^ e.rel);
            }
        }
    }
    edges.clear();
    edges.shrink_to_fit();

    std::vector<int32_t> root_to_blk(m, -1);
    std::vector<int32_t> unit_id(m, -1);
    std::vector<uint8_t> phase(m, 0);
    int32_t n_units = 0;
    for (std::size_t i = 0; i < m; ++i) {
        if (ref_b[i] < 0 || alt_b[i] < 0) continue;
        auto [r, p] = find_root(static_cast<int32_t>(i));
        int32_t& bid = root_to_blk[static_cast<std::size_t>(r)];
        if (bid < 0) bid = n_units++;
        unit_id[i] = bid;
        phase[i] = p;
    }

    // 4. Count each tumor DNA fragment (QNAME) at most once per phase unit (blocks AND singletons!)
    std::vector<int64_t> p_scan;
    std::vector<int32_t> p_orig;
    p_scan.reserve(m);
    p_orig.reserve(m);
    for (std::size_t i = 0; i < m; ++i) {
        if (unit_id[i] >= 0) {
            p_scan.push_back(task.pos[i]);
            p_orig.push_back(static_cast<int32_t>(i));
        } else {
            out_dp.push_back(task.raw_dp[i]);
            out_alt.push_back(task.raw_alt[i]);
        }
    }
    if (p_scan.empty()) return;

    std::vector<FragObs> tobs;
    tobs.reserve(p_scan.size() * 16);
    visit_clean_snp_bases(
        h.t_stream.sequence, h.tf.get(), h.ti.get(), ttid, p_scan, h.b.get(),
        [&](const char* qn, int32_t bi, uint8_t qb) {
            const std::size_t oi = static_cast<std::size_t>(p_orig[static_cast<std::size_t>(bi)]);
            const int8_t bv = static_cast<int8_t>(qb);
            const int al = (bv == ref_b[oi]) ? 0 : (bv == alt_b[oi] ? 1 : -1);
            if (al < 0) return;
            const uint8_t hap = static_cast<uint8_t>(al) ^ phase[oi];
            tobs.push_back({qn, unit_id[oi], static_cast<uint8_t>(1u << hap)});
        }
    );
    std::sort(tobs.begin(), tobs.end(), [](const FragObs& a, const FragObs& b) {
        if (a.idx != b.idx) return a.idx < b.idx;
        return a.qname < b.qname;
    });
    std::vector<int32_t> h0(static_cast<std::size_t>(n_units), 0);
    std::vector<int32_t> h1(static_cast<std::size_t>(n_units), 0);
    for (std::size_t a = 0; a < tobs.size(); ) {
        std::size_t c = a + 1;
        uint8_t mask = tobs[a].val;
        while (c < tobs.size() && tobs[c].idx == tobs[a].idx && tobs[c].qname == tobs[a].qname) {
            mask |= tobs[c].val;
            ++c;
        }
        const std::size_t bi = static_cast<std::size_t>(tobs[a].idx);
        if (mask == 1u) ++h0[bi];
        else if (mask == 2u) ++h1[bi];
        a = c;
    }
    for (int32_t bi = 0; bi < n_units; ++bi) {
        const std::size_t u = static_cast<std::size_t>(bi);
        const int32_t tot = h0[u] + h1[u];
        if (tot >= kMinBlockDp) {
            out_dp.push_back(tot);
            out_alt.push_back(h1[u]);
        }
    }
}

}  // namespace detail_microhap

inline MicrohapResult collapse_microhaplotypes_htslib(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta,
    const std::vector<std::string>& seg_chroms,
    const int32_t* het_seg,
    const int64_t* het_pos,
    const int32_t* het_t_dp,
    const int32_t* het_t_alt,
    std::size_t n_het,
    int threads
) {
    MicrohapResult res;
    if (n_het == 0 || normal_bam.empty()) {
        res.seg.assign(het_seg, het_seg + n_het);
        res.t_dp.assign(het_t_dp, het_t_dp + n_het);
        res.t_alt.assign(het_t_alt, het_t_alt + n_het);
        return res;
    }
    const int32_t n_segs = static_cast<int32_t>(seg_chroms.size());
    std::vector<std::size_t> order(n_het);
    for (std::size_t i = 0; i < n_het; ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        if (het_seg[a] != het_seg[b]) return het_seg[a] < het_seg[b];
        return het_pos[a] < het_pos[b];
    });

    std::vector<detail_microhap::Task> tasks;
    for (std::size_t a = 0; a < n_het; ) {
        const int32_t sid = het_seg[order[a]];
        std::size_t c = a + 1;
        while (c < n_het && het_seg[order[c]] == sid) ++c;
        const std::string ch = (sid >= 0 && sid < n_segs) ? seg_chroms[static_cast<std::size_t>(sid)] : std::string{};
        std::size_t ws = a;
        for (std::size_t k = a + 1; k <= c; ++k) {
            bool split = (k == c);
            if (!split) {
                const int64_t span = het_pos[order[k]] - het_pos[order[ws]];
                const int64_t gap = het_pos[order[k]] - het_pos[order[k - 1]];
                if ((span >= detail_microhap::kMaxSpanBp && gap > detail_microhap::kSplitGapBp)
                    || span >= detail_microhap::kHardSpanBp) {
                    split = true;
                }
            }
            if (split) {
                detail_microhap::Task t;
                t.seg_id = sid;
                t.chrom = ch;
                const std::size_t cnt = k - ws;
                t.pos.reserve(cnt);
                t.raw_dp.reserve(cnt);
                t.raw_alt.reserve(cnt);
                for (std::size_t j = ws; j < k; ++j) {
                    const std::size_t oi = order[j];
                    t.pos.push_back(het_pos[oi]);
                    t.raw_dp.push_back(het_t_dp[oi]);
                    t.raw_alt.push_back(het_t_alt[oi]);
                }
                tasks.push_back(std::move(t));
                ws = k;
            }
        }
        a = c;
    }

    const std::size_t n_tasks = tasks.size();
    std::vector<std::vector<int32_t>> t_dp(n_tasks);
    ScanIndices indices;
    std::vector<std::vector<int32_t>> t_alt(n_tasks);
    std::string err_msg;
    std::atomic<bool> failed{false};

#ifdef _OPENMP
    const int nt = solvus::effective_threads(threads);
#pragma omp parallel num_threads(nt)
#else
    (void)threads;
#endif
    {
        ThreadHandles h;
        bool open_ok = false;
        try {
            h.open(tumor_bam, normal_bam, ref_fasta, indices);
            open_ok = true;
        } catch (const std::exception& ex) {
#ifdef _OPENMP
#pragma omp critical
#endif
            {
                if (!failed.load(std::memory_order_relaxed)) {
                    failed.store(true, std::memory_order_relaxed);
                    err_msg = ex.what();
                }
            }
        }
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (std::ptrdiff_t ti = 0; ti < static_cast<std::ptrdiff_t>(n_tasks); ++ti) {
            if (!open_ok || failed.load(std::memory_order_relaxed)) continue;
            try {
                const std::size_t u = static_cast<std::size_t>(ti);
                detail_microhap::run_task(tasks[u], h, t_dp[u], t_alt[u]);
            } catch (const std::exception& ex) {
#ifdef _OPENMP
#pragma omp critical
#endif
                {
                    if (!failed.load(std::memory_order_relaxed)) {
                        failed.store(true, std::memory_order_relaxed);
                        err_msg = ex.what();
                    }
                }
            }
        }
    }
    if (failed.load(std::memory_order_relaxed)) throw std::runtime_error(err_msg);

    std::size_t total = 0;
    for (std::size_t u = 0; u < n_tasks; ++u) total += t_dp[u].size();
    res.seg.reserve(total);
    res.t_dp.reserve(total);
    res.t_alt.reserve(total);
    for (std::size_t u = 0; u < n_tasks; ++u) {
        res.seg.insert(res.seg.end(), t_dp[u].size(), tasks[u].seg_id);
        res.t_dp.insert(res.t_dp.end(), t_dp[u].begin(), t_dp[u].end());
        res.t_alt.insert(res.t_alt.end(), t_alt[u].begin(), t_alt[u].end());
    }
    return res;
}

#endif  // SOLVUS_HAVE_HTSLIB

}  // namespace solvus
