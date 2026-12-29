#include "solvus_core/ploidy_hmm.hpp"
#include "solvus_core/math_utils.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace solvus::hmm {
using std::size_t;
using solvus::log_betabinom;
using solvus::logsumexp2;
constexpr double kLogHalf = -0.693147180559945309417;

namespace {

inline double emit_ll(int k, int n, double p, double conc) {
    if (conc <= 0.0 || conc >= 1.0e7) {
        return solvus::log_binom_pmf(k, n, p);
    }
    return log_betabinom(k, n, p * conc, (1.0 - p) * conc);
}


} // namespace

double phased_baf_loglik(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    size_t n,
    double p_major,
    double switch_err,
    double conc
) {
    if (n == 0) return 0.0;
    double pm = std::clamp(p_major, 0.5, 1.0 - 1.0e-12);
    double pmin = 1.0 - pm;
    double sw = std::clamp(switch_err, 1.0e-12, 0.5);
    double log_stay = std::log1p(-sw);
    double log_flip = std::log(sw);

    double total = 0.0;
    bool in_block = false;
    int64_t prev_ps = 0;
    double a0 = 0.0;
    double a1 = 0.0;

    for (size_t i = 0; i < n; ++i) {
        int d = dp[i];
        if (d <= 0) continue;
        int k = std::clamp(static_cast<int>(alt[i]), 0, d);
        int64_t blk = ps[i];
        int ph = (phase[i] != 0) ? 1 : 0;
        double e_maj = emit_ll(k, d, pm, conc);
        double e_min = emit_ll(k, d, pmin, conc);
        double e0 = (ph == 0) ? e_maj : e_min;
        double e1 = (ph == 0) ? e_min : e_maj;

        if (blk <= 0) {
            if (in_block) {
                total += logsumexp2(a0, a1);
                in_block = false;
            }
            total += logsumexp2(kLogHalf + e0, kLogHalf + e1);
        } else {
            if (!in_block || blk != prev_ps) {
                if (in_block) {
                    total += logsumexp2(a0, a1);
                }
                a0 = kLogHalf + e0;
                a1 = kLogHalf + e1;
                prev_ps = blk;
                in_block = true;
            } else {
                double na0 = logsumexp2(a0 + log_stay, a1 + log_flip) + e0;
                double na1 = logsumexp2(a1 + log_stay, a0 + log_flip) + e1;
                a0 = na0;
                a1 = na1;
            }
        }
    }
    if (in_block) {
        total += logsumexp2(a0, a1);
    }
    return total;
}

double unphased_baf_loglik(
    const int32_t* alt,
    const int32_t* dp,
    size_t n,
    double p_major,
    double conc
) {
    if (n == 0) return 0.0;
    double pm = std::clamp(p_major, 0.5, 1.0 - 1.0e-12);
    double pmin = 1.0 - pm;
    double total = 0.0;
    for (size_t i = 0; i < n; ++i) {
        int d = dp[i];
        if (d <= 0) continue;
        int k = std::clamp(static_cast<int>(alt[i]), 0, d);
        double e0 = emit_ll(k, d, pm, conc);
        double e1 = emit_ll(k, d, pmin, conc);
        total += logsumexp2(kLogHalf + e0, kLogHalf + e1);
    }
    return total;
}

std::vector<double> precompute_baf_table(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    bool is_phased,
    const int64_t* seg_offsets,
    size_t n_segs,
    const double* p_grid,
    size_t n_grid,
    double switch_err,
    double conc,
    int threads
) {
    std::vector<double> table(n_segs * n_grid, 0.0);
    if (!n_segs || !n_grid) return table;
    const int64_t start = seg_offsets[0], end = seg_offsets[n_segs];
    if (end <= start) return table;

    // The raw depth range need not be materialized. Index the observed
    // (depth, alternate) pairs; retain one key per input, in its original
    // order, because even the unphased sum is order-sensitive.
    const auto key = [&](int64_t i) {
        const int d = dp[i];
        return d <= 0 ? uint64_t{0} : (static_cast<uint64_t>(d) << 32) |
            static_cast<uint32_t>(std::clamp(static_cast<int>(alt[i]), 0, d));
    };
    const auto distinct = [](auto& x) {
        std::sort(x.begin(), x.end());
        x.erase(std::unique(x.begin(), x.end()), x.end());
    };
    const auto rank = [](const auto& x, auto k) {
        return static_cast<size_t>(std::lower_bound(x.begin(), x.end(), k) - x.begin());
    };
    std::vector<uint64_t> keys;
    keys.reserve(static_cast<size_t>(end - start));
    for (int64_t i = start; i < end; ++i)
        if (dp[i] > 0) keys.push_back(key(i));
    if (keys.empty()) return table;
    distinct(keys);
    std::vector<size_t> index(static_cast<size_t>(end - start));
    for (int64_t i = start; i < end; ++i)
        if (dp[i] > 0) index[static_cast<size_t>(i - start)] = rank(keys, key(i));

    struct Pair {
        size_t k, r, d;
        double comb;
    };
    std::vector<int32_t> terms;
    for (const uint64_t p : keys) {
        const int d = static_cast<int>(p >> 32), k = static_cast<int32_t>(p);
        terms.insert(terms.end(), {k, d - k, d});
    }
    distinct(terms);
    std::vector<Pair> pairs;
    pairs.reserve(keys.size());
    for (const uint64_t p : keys) {
        const int d = static_cast<int>(p >> 32), k = static_cast<int32_t>(p);
        const double comb = std::lgamma(d + 1.) - std::lgamma(k + 1.) - std::lgamma(d - k + 1.);
        pairs.push_back({rank(terms, k), rank(terms, d - k), rank(terms, d), comb});
    }
    std::vector<uint64_t>().swap(keys);

    const bool bb = std::isfinite(conc) && conc > 0.0 && conc < 1.0e7;
    const double sw = std::clamp(switch_err, 1.0e-12, 0.5);
    const double stay = std::log1p(-sw), flip = std::log(sw);
    const int nt = static_cast<int>(std::min(n_grid, static_cast<size_t>(solvus::effective_threads(threads))));
    struct Terms { double major, minor, total; };
    struct Emission { double major, minor; };
    struct Column {
        std::vector<Terms> factor;
        std::vector<Emission> values;
    };
    std::vector<Column> columns(static_cast<size_t>(nt));
    for (auto& x : columns) {
        x.factor.resize(terms.size());
        x.values.resize(pairs.size());
    }
    // One column per worker, not one copy per grid point. All copies of
    // the same observation have exactly the same emission at fixed p.
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (size_t g = 0; g < n_grid; ++g) {
#ifdef _OPENMP
        auto& column = columns[static_cast<size_t>(omp_get_thread_num())];
#else
        auto& column = columns[0];
#endif
        const double pm = std::clamp(p_grid[g], 0.5, 1.0 - 1e-12);
        auto& f = column.factor;
        if (bb) {
            const double a = pm * conc, b = (1 - pm) * conc;
            const auto lg = [](double z) {
#if defined(__GLIBC__)
                int sign;
                return ::lgamma_r(z, &sign);
#else
                return std::lgamma(z);
#endif
            };
            // A subnormal product pc can round to zero. In that domain
            // log Gamma(1 + pc) rounds to zero at the scale of log(pc).
            // Separate the first factor rather than changing either shape.
            const auto shape = [&](double x, double p) {
                if (x >= std::numeric_limits<double>::min()) return lg(x);
                return -(std::log(p) + std::log(conc));
            };
            const double la = shape(a, pm), lb = shape(b, 1 - pm), lab = shape(conc, 1);
            for (size_t j = 0; j < terms.size(); ++j) {
                const double n = terms[j];
                if (n == 0) f[j] = {};
                else f[j] = {lg(n + a) - la, lg(n + b) - lb, lg(n + conc) - lab};
            }
        } else {
            const double yes = std::log(pm), no = std::log1p(-pm);
            for (size_t j = 0; j < terms.size(); ++j)
                f[j] = {terms[j] * yes, terms[j] * no, 0};
        }
        auto& v = column.values;
        for (size_t j = 0; j < pairs.size(); ++j) {
            const auto [k, r, d, comb] = pairs[j];
            const double base = comb - f[d].total;
            if (is_phased) {
                v[j] = {base + f[k].major + f[r].minor, base + f[r].major + f[k].minor};
            } else if (pm == 0.5) {
                v[j].major = base + (bb ? f[k].major + f[r].minor : f[d].major);
            } else {
                const double u = f[k].major + f[r].minor, w = f[r].major + f[k].minor;
                v[j].major = base + logsumexp2(kLogHalf + u, kLogHalf + w);
            }
        }
        for (size_t s = 0; s < n_segs; ++s) {
            double sum = 0, a0 = 0, a1 = 0;
            int64_t prev = 0;
            for (int64_t i = seg_offsets[s]; i < seg_offsets[s + 1]; ++i) {
                if (dp[i] <= 0) continue;
                const auto e = v[index[static_cast<size_t>(i - start)]];
                if (!is_phased) {
                    sum += e.major;
                    continue;
                }
                const int64_t block = ps[i];
                const double u = phase[i] ? e.minor : e.major, w = phase[i] ? e.major : e.minor;
                if (block <= 0 || block != prev) {
                    if (prev > 0) sum += logsumexp2(a0, a1);
                    if (block > 0) {
                        a0 = kLogHalf + u;
                        a1 = kLogHalf + w;
                    } else sum += logsumexp2(kLogHalf + u, kLogHalf + w);
                } else {
                    const double left = logsumexp2(a0 + stay, a1 + flip) + u;
                    a1 = logsumexp2(a1 + stay, a0 + flip) + w;
                    a0 = left;
                }
                prev = block;
            }
            if (prev > 0) sum += logsumexp2(a0, a1);
            table[s * n_grid + g] = sum;
        }
    }
    return table;
}

double ploidy_segment_loglik(
    double lrr,
    const int32_t* alt,
    const int32_t* dp,
    size_t n_snps,
    double rho,
    double psi,
    int n_a,
    int n_b,
    double sigma_lrr,
    double delta_lrr,
    double conc
) {
    double r = std::clamp(rho, 0.0, 1.0);
    double p = std::clamp(psi, 0.5, 12.0);
    int na = std::max(n_a, n_b);
    int nb = std::min(n_a, n_b);
    double ct = static_cast<double>(na + nb);
    double denom_g = r * p + 2.0 * (1.0 - r);
    double denom_s = std::max(r * ct + 2.0 * (1.0 - r), 1.0e-3);
    double mu_lrr = std::log2(denom_s / std::max(denom_g, 1.0e-3)) + delta_lrr;
    double sig = std::max(sigma_lrr, 1.0e-3);
    double resid = lrr - mu_lrr;
    constexpr double df = 4.0;
    double ll_lrr = -0.5 * (df + 1.0) * std::log1p((resid * resid) / (df * sig * sig)) - std::log(sig);
    double p_maj = (r * static_cast<double>(na) + (1.0 - r)) / denom_s;
    double ll_baf = unphased_baf_loglik(alt, dp, n_snps, p_maj, conc);
    return ll_lrr + ll_baf;
}

} // namespace solvus
