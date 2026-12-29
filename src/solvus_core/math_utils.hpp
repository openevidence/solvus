#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace solvus {

constexpr double kNegInf = -std::numeric_limits<double>::infinity();
constexpr double kLog2Pi = 1.83787706640934548356;

inline int effective_threads(int requested) {
    int t = std::max(1, requested);
#ifdef _OPENMP
    int lim = omp_get_thread_limit();
    if (lim > 0 && t > lim) t = lim;
    int mx = omp_get_max_threads();
    if (mx > 0 && t > mx) t = mx;
    return t;
#else
    (void)t;
    return 1;
#endif
}

inline double clamp_prob(double p, double eps = 1e-12) {
    if (!std::isfinite(p)) return 0.5;
    if (p < eps) return eps;
    if (p > 1.0 - eps) return 1.0 - eps;
    return p;
}

inline double logsumexp2(double a, double b) {
    if (a == kNegInf) return b;
    if (b == kNegInf) return a;
    if (a < b) std::swap(a, b);
    return a + std::log1p(std::exp(b - a));
}

inline double logsumexp_arr(const double* xs, int n) {
    if (n <= 0) return kNegInf;
    double m = xs[0];
    for (int i = 1; i < n; ++i) {
        if (xs[i] > m) m = xs[i];
    }
    if (!std::isfinite(m)) return m;
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        s += std::exp(xs[i] - m);
    }
    return m + std::log(s);
}

// Infrastructure lookup table size (power of two) caching exact std::lgamma(double(n)) for integer arguments.
inline constexpr int64_t kLgammaIntTableSize = 16384;

inline const std::array<double, static_cast<std::size_t>(kLgammaIntTableSize)>& lgamma_int_table() noexcept {
    static const std::array<double, static_cast<std::size_t>(kLgammaIntTableSize)> tbl = []() {
        std::array<double, static_cast<std::size_t>(kLgammaIntTableSize)> t{};
        // A valid first lookup never evaluates the pole at zero. Keep the
        // same table value and let explicit pole requests go to libm.
        t[0] = std::numeric_limits<double>::infinity();
        for (int64_t i = 1; i < kLgammaIntTableSize; ++i) {
            t[static_cast<std::size_t>(i)] = std::lgamma(static_cast<double>(i));
        }
        return t;
    }();
    return tbl;
}

inline double lgamma_int(int64_t n) noexcept {
    if (n > 0 && n < kLgammaIntTableSize) {
        return lgamma_int_table()[static_cast<std::size_t>(n)];
    }
    return std::lgamma(static_cast<double>(n));
}

inline double log_binom_coeff(int64_t n, int64_t k) {
    if (k < 0 || k > n) return kNegInf;
    if (k == 0 || k == n) return 0.0;
    return lgamma_int(n + 1) - lgamma_int(k + 1) - lgamma_int(n - k + 1);
}

inline double log_binom_pmf(int64_t k, int64_t n, double p) {
    if (n < 0 || k < 0 || k > n) return kNegInf;
    if (n == 0) return 0.0;
    double pc = clamp_prob(p, 1e-15);
    if (p <= 0.0) return (k == 0) ? 0.0 : -1e6;
    if (p >= 1.0) return (k == n) ? 0.0 : -1e6;
    double res = log_binom_coeff(n, k);
    if (k > 0) res += static_cast<double>(k) * std::log(pc);
    if (k < n) res += static_cast<double>(n - k) * std::log1p(-pc);
    return res;
}

// Numerically stable log Beta-Binomial PMF.
// Avoids inf - inf when alpha or beta is extremely small (e.g. 1e-300) and k=0 or k=n.
inline double log_betabinom(int64_t k, int64_t n, double alpha, double beta) {
    if (n <= 0) return 0.0;
    if (k < 0) k = 0;
    if (k > n) k = n;
    const double tiny = 1e-300;
    double a = (std::isfinite(alpha) && alpha > tiny) ? alpha : tiny;
    double b = (std::isfinite(beta) && beta > tiny) ? beta : tiny;
    double ab = a + b;
    if (ab > 1e12 && ab > 1e8 * static_cast<double>(n)) {
        return log_binom_pmf(k, n, a / ab);
    }
    double dn = static_cast<double>(n);
    double dk = static_cast<double>(k);
    double dnr = static_cast<double>(n - k);
    double comb = 0.0;
    if (k > 0 && k < n) {
        comb = lgamma_int(n + 1) - (lgamma_int(k + 1) + lgamma_int(n - k + 1));
    }
    double t1 = (k > 0) ? (std::lgamma(dk + a) - std::lgamma(a)) : 0.0;
    double t2 = (k < n) ? (std::lgamma(dnr + b) - std::lgamma(b)) : 0.0;
    double t3 = std::lgamma(dn + ab) - std::lgamma(ab);
    double out = comb + (t1 + t2) - t3;
    if (!std::isfinite(out)) {
        return log_binom_pmf(k, n, a / ab);
    }
    return out;
}

// Exact log Beta-Binomial PMF reusing precomputed (a, b, ab, lgamma(a), lgamma(b), lgamma(ab)) and optional integer-ab lgamma.
inline double log_betabinom_pre(
    int64_t k, int64_t n,
    double a, double b, double ab,
    double lg_a, double lg_b, double lg_ab,
    double t3_pre = std::numeric_limits<double>::quiet_NaN()
) {
    if (n <= 0) return 0.0;
    if (k < 0) k = 0;
    if (k > n) k = n;
    double dn = static_cast<double>(n);
    if (ab > 1e12 && ab > 1e8 * dn) {
        return log_binom_pmf(k, n, a / ab);
    }
    double dk = static_cast<double>(k);
    double dnr = static_cast<double>(n - k);
    double comb = 0.0;
    if (k > 0 && k < n) {
        comb = lgamma_int(n + 1) - (lgamma_int(k + 1) + lgamma_int(n - k + 1));
    }
    double t1 = (k > 0) ? (std::lgamma(dk + a) - lg_a) : 0.0;
    double t2 = (k < n) ? (std::lgamma(dnr + b) - lg_b) : 0.0;
    double t3 = std::isnan(t3_pre) ? (std::lgamma(dn + ab) - lg_ab) : t3_pre;
    double out = comb + (t1 + t2) - t3;
    if (!std::isfinite(out)) {
        return log_binom_pmf(k, n, a / ab);
    }
    return out;
}

inline double log_dirmult3(int64_t c0, int64_t c1, int64_t c2,
                           double a0, double a1, double a2) {
    int64_t n = c0 + c1 + c2;
    if (n <= 0) return 0.0;
    const double tiny = 1e-12;
    a0 = std::max(a0, tiny);
    a1 = std::max(a1, tiny);
    a2 = std::max(a2, tiny);
    double as = a0 + a1 + a2;
    double res = lgamma_int(n + 1)
               - lgamma_int(c0 + 1)
               - lgamma_int(c1 + 1)
               - lgamma_int(c2 + 1)
               + std::lgamma(as) - std::lgamma(as + static_cast<double>(n));
    if (c0 > 0) res += std::lgamma(static_cast<double>(c0) + a0) - std::lgamma(a0);
    if (c1 > 0) res += std::lgamma(static_cast<double>(c1) + a1) - std::lgamma(a1);
    if (c2 > 0) res += std::lgamma(static_cast<double>(c2) + a2) - std::lgamma(a2);
    return res;
}

inline double log_norm_pdf(double x, double mu, double sigma) {
    double s = std::max(sigma, 1e-9);
    double z = (x - mu) / s;
    return -0.5 * (kLog2Pi + 2.0 * std::log(s) + z * z);
}

inline double phred_to_err(int q) {
    if (q <= 0) return 0.75;
    if (q > 60) q = 60;
    return std::pow(10.0, -0.1 * static_cast<double>(q));
}

inline int base_to_idx(char c) noexcept {
    static constexpr std::array<int8_t, 256> kLut = []() {
        std::array<int8_t, 256> t{};
        t.fill(-1);
        t[static_cast<std::size_t>('A')] = 0; t[static_cast<std::size_t>('a')] = 0;
        t[static_cast<std::size_t>('C')] = 1; t[static_cast<std::size_t>('c')] = 1;
        t[static_cast<std::size_t>('G')] = 2; t[static_cast<std::size_t>('g')] = 2;
        t[static_cast<std::size_t>('T')] = 3; t[static_cast<std::size_t>('t')] = 3;
        return t;
    }();
    return static_cast<int>(kLut[static_cast<unsigned char>(c)]);
}

inline char idx_to_base(int idx) {
    static constexpr char kBases[4] = {'A', 'C', 'G', 'T'};
    return (idx >= 0 && idx < 4) ? kBases[idx] : 'N';
}

inline int sub_idx(int r, int a) {
    if (r < 0 || r >= 4 || a < 0 || a >= 4 || r == a) return 0;
    return r * 3 + (a < r ? a : a - 1);
}

struct Hash128 {
    uint64_t h1 = 0;
    uint64_t h2 = 0;
    bool operator==(const Hash128& o) const noexcept { return h1 == o.h1 && h2 == o.h2; }
    bool operator!=(const Hash128& o) const noexcept { return !(*this == o); }
    bool operator<(const Hash128& o) const noexcept {
        return (h1 < o.h1) || (h1 == o.h1 && h2 < o.h2);
    }
};

inline uint64_t splitmix64(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline Hash128 hash_bytes_128(const char* data, std::size_t len) noexcept {
    uint64_t a = 14695981039346656037ULL ^ static_cast<uint64_t>(len);
    uint64_t b = 0xcbf29ce484222325ULL ^ (static_cast<uint64_t>(len) * 0x9e3779b97f4a7c15ULL);
    for (std::size_t i = 0; i < len; ++i) {
        uint8_t c = static_cast<uint8_t>(data[i]);
        a ^= c;
        a *= 1099511628211ULL;
        b ^= static_cast<uint64_t>(c) + 0x517cc1b727220a95ULL + (b << 6) + (b >> 2);
        b *= 0x100000001b3ULL;
    }
    return {splitmix64(a), splitmix64(b ^ 0x243f6a8885a308d3ULL)};
}

}  // namespace solvus
