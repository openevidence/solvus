#pragma once
// Somatic single-base calling against a matched normal, with a noise model learned from the pair itself.
//
// Every candidate allele (two or more credible molecules in either library) has exactly one explanation:
//   error      independent mistakes: each molecule errs at a rate fitted to what kind of read it is and to its sequence
//   context;
//              a locus is a little better or worse than average (Gamma, one shape per context group, same for both
//              libraries)
//   somatic    a fraction f of the tumour's molecules carries the allele, whatever kind of read they are
//   germline   heterozygous or homozygous, undersampled in the normal
//   artifact   a fraction f * m(kind of read) of the molecules shows the allele: one class per kind of read that
//   artifacts prefer
//              (low base quality, low mapping quality, read ends, ...), present in both libraries or in one of them
//   private    a clean event of the normal alone, and its mirror image in the tumour, which is not somatic either
// Each explanation has an intensity (events per callable base) at each fraction f. Intensities, preferences and shapes
// are fitted by EM.
//
// Who teaches what (the reason no labels and no per-assay settings are needed):
//   molecules that err alone at a site                 -> error rates: all of them, whatever their cause; events pay
//   for the lone errors they predict artifacts seen in both libraries, or in the normal -> what artifacts look like and
//   where they sit; never tumour-only events germline heterozygous sites                        -> how unevenly real
//   alleles spread over strands and read kinds (design effect),
//                                                         and how often a germline allele is lost in the tumour
//   private events of the normal                       -> how many private events of the tumour are not somatic
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif
#include <cstdint>
#include <cstring>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "solvus_core/listed.hpp"
#ifdef _OPENMP
#include <omp.h>
#define NOISE_OMP(...) _Pragma(#__VA_ARGS__)
#else
#define NOISE_OMP(...)
#endif

namespace solvus::noise {

// The sign is not used. Avoid updating a shared signgam from every
// worker. The return value is the same log absolute Gamma.
inline double gamma_log(double x) {
    static const auto kIntTable = [] {
        std::array<double, 65538> t{};
        for (size_t i = 1; i < t.size(); ++i) {
#if defined(__GLIBC__)
            int s = 0;
            t[i] = ::lgamma_r(static_cast<double>(i), &s);
#else
            t[i] = std::lgamma(static_cast<double>(i));
#endif
        }
        return t;
    }();
    if (x >= 1.0 && x <= 65537.0) {
        const auto ix = static_cast<uint32_t>(x);
        if (static_cast<double>(ix) == x) return kIntTable[ix];
    }
#if defined(__GLIBC__)
    int sign;
    return ::lgamma_r(x, &sign);
#else
    return std::lgamma(x);
#endif
}

inline int mark_reach() {
    return static_cast<int>(150);
}  // mismatches count for the bases so near to them
inline double callable_depth() {
    return 1;
}  // molecules of each library that a position needs to be examined
constexpr double kInherited = 1e-3;  // positions at which a person differs from the reference, one way or the other
// k of n molecules of the normal show an allele: is it likelier the person's own, on half of them or on all, than so
// many errors?
inline bool looks_inherited(double k, double n, double error) {
    if (k < 1) return false;
    const double e = std::clamp(error, 1e-6, .3), odds = std::log((1 - e) / e),
                 half = k * odds - n * std::log(2 * (1 - e)), all = (2 * k - n) * odds;
    return std::max(half, all) > -std::log(kInherited);
}
// and nothing against it: a share of half, or of all, not refuted by a thousand to one
inline bool may_be_inherited(double k, double n, double error) {
    if (!looks_inherited(k, n, error)) return false;
    const double f = k / n, best = (k > 0 ? k * std::log(f) : 0) + (k < n ? (n - k) * std::log1p(-f) : 0),
                 e = std::clamp(error, 1e-3, .3);
    return best - std::max(-n * std::log(2.0), k * std::log1p(-e) + (n - k) * std::log(e)) < -std::log(kInherited);
}
inline double prior_weight() {
    return 10;
}  // every learned rate, share and profile is held to what is expected of it as if by ten observations
inline double lone_share() {
    return .2;
}  // an allele on fewer molecules than this share is taken for errors before the first fit

// ---------------------------------------------------------------------------------------------------------------- read
// covariates
enum Axis { kBaseQ, kMapQ, kReadEnd, kClip, kPrivate, kLinked, kNear, kIndel, kOverlap, kStrand, kOrient, kAxes };
constexpr int kLevels[kAxes] = {8, 4, 3, 3, 5, 8, 4, 3, 2, 2, 2};
constexpr int kShift[kAxes] = {0, 3, 5, 7, 9, 12, 15, 17, 21, 20, 19};
constexpr int kBits[kAxes] = {3, 2, 2, 2, 3, 3, 2, 2, 1, 1, 1};
constexpr int kCodeBits = 22, kMaxLevels = 8;
inline int level(uint32_t code, int ax) {
    return std::min(kLevels[ax] - 1, static_cast<int>(code >> kShift[ax]) & ((1 << kBits[ax]) - 1));
}

// bases A C G T = 0..3; a substitution is ref * 3 + index of alt among the other bases
inline int substitution(int r, int a) {
    return r * 3 + (a > r ? a - 1 : a);
}
inline int pyrimidine_class(int r, int a) {  // the six strand-symmetric classes: C>A C>G C>T T>A T>C T>G
    if (r == 0 || r == 2) {
        r = 3 - r;
        a = 3 - a;
    }
    return r == 1 ? (a == 0 ? 0 : a == 2 ? 1 : 2) : (a == 0 ? 3 : a == 1 ? 4 : 5);
}
// sequence context in reading direction: the two bases on either side, or, next to a run of the alternative base, the
// run lengths before and after
constexpr int kRuns = 13, kContexts = 256 + kRuns * kRuns, kClasses6 = 6;
constexpr int kErrorKinds = 3 * kClasses6;  // context group x class: loci differ in how often they err, and by how much
                                            // depends on the kind of error
inline int error_kind(int group, int cls) {
    return group * kClasses6 + cls;
}
inline int run_bin(int n) {
    return n <= 9 ? n : n <= 11 ? 10 : n <= 14 ? 11 : 12;
}
inline int opposite(int c) {  // the same context read from the other strand
    return c < 256 ? (3 - (c & 3)) << 6 | (3 - (c >> 2 & 3)) << 4 | (3 - (c >> 4 & 3)) << 2 | (3 - (c >> 6))
                   : 256 + (c - 256) % kRuns * kRuns + (c - 256) / kRuns;
}
inline int context_group(int c) {  // 0 ordinary; next to a run of the alternative base of 3-6 (1) or 7 and more (2)
    if (c < 256) return 0;
    return std::max((c - 256) / kRuns, (c - 256) % kRuns) >= 7 ? 2 : 1;
}

// ----------------------------------------------------------------------------------------------------------------
// evidence The error rate of a molecule is kept to a sixteenth of an octave, much finer than it is known, so that
// whatever depends on it comes from tables.
constexpr int kRateSteps = 16, kRateBins = 30 * kRateSteps;  // from 2^-30 to 1
struct RateScale {
    double rate[kRateBins], log_rate[kRateBins];
    RateScale() {
        for (int b = 0; b < kRateBins; ++b) {
            log_rate[b] = (b - kRateBins) * std::log(2.0) / kRateSteps;
            rate[b] = std::exp(log_rate[b]);
        }
    }
};
inline const RateScale& rate_scale() {
    static const RateScale s;
    return s;
}
inline int rate_bin(double r) {
    return std::clamp(static_cast<int>(std::lround(std::log2(r) * kRateSteps)) + kRateBins, 0, kRateBins - 1);
}
// Molecules with a common covariate code are counted together. The two
// sorted lists per library (alternative, then reference) each start at zero.
// Store successive differences, with counts 1..3 in the low two bits and
// larger counts immediately following. The high bit of each byte marks a
// continuation. These bytes never leave this process.
using GroupBytes = std::vector<uint8_t>;
inline void append_number(GroupBytes& v, uint32_t x) {
    while (x >= 128) {
        v.push_back(static_cast<uint8_t>(x | 128));
        x >>= 7;
    }
    v.push_back(static_cast<uint8_t>(x));
}
inline void append_group(GroupBytes& v, uint32_t difference, uint32_t n) {
    append_number(v, (difference << 2) | std::min(n - 1, 3u));
    if (n >= 4) append_number(v, n - 4);
}
inline void add_groups(GroupBytes& v, std::vector<uint32_t>& code) {
    // Preserve the original ten-bit count boundaries: changing how a large
    // group is split would change the order of floating-point operations.
    constexpr size_t kMost = (1u << 10) - 1;
    std::sort(code.begin(), code.end());
    uint32_t previous = 0;
    for (size_t i = 0, j; i < code.size(); i = j) {
        for (j = i + 1; j < code.size() && code[j] == code[i]; ++j) {}
        for (size_t left = j - i, m; left > 0; left -= m) {
            m = std::min(left, kMost);
            append_group(v, code[i] - previous, static_cast<uint32_t>(m));
            previous = code[i];
        }
    }
    if (v.size() > UINT32_MAX) throw std::length_error("molecule groups exceed addressable window");
}
struct GroupReader {
    const uint8_t* data;
    uint32_t i, split, end, code = 0, n = 0;
    bool alt = false;
    GroupReader(const GroupBytes& v, const uint32_t* at) : data(v.data()), i(at[0]), split(at[1]), end(at[2]) {}
    uint32_t next_number() {
        uint32_t byte = data[i++], x = byte & 127u;
        for (int shift = 7; byte >= 128; shift += 7) {
            byte = data[i++];
            x |= (byte & 127u) << shift;
        }
        return x;
    }
    bool next() {
        if (i == end) return false;
        if (i == split) code = 0;
        alt = i < split;
        const uint32_t x = next_number();
        code += x >> 2;
        n = (x & 3u) + 1;
        if (n == 4) n += next_number();
        return true;
    }
    bool next_alt() { return i < split && next(); }
};
constexpr int kLocusCells =
    12 * 4;                      // (repeat class x share of reads with an indel nearby) x share of poorly mapped reads
constexpr int kDepthBins = 160;  // one per molecule up to 64, then 12 per doubling, up to 16,000
inline int place_reach() {
    return static_cast<int>(8);
}
constexpr int kPlaceBits =
    16;  // stretches of 65,536 bases; a region is a stretch with eight neighbours on either side (1.1 Mb)
struct Site {
    int32_t chrom = 0, pos = 0, place = 0, part = 0;  // place: stretch of the genome; part: of the groups
    uint8_t ref = 0, alt = 0, cls = 0, group = 0, cell = 0,
            copy = 0;  // copy: 0 / 1 / 2 the alternative sequence does not / does in 11 / does in 16 bases recur nearby
    uint8_t other = kNoOther;  // a base that is neither of the two and that the normal's copies carry
    static constexpr uint8_t kNoOther = 255;
    int16_t ctx[2] = {0, 0};  // context for forward and for reverse reads
    int k[2] = {0, 0}, r[2] = {0, 0}, o[2] = {0, 0},
        credible[2] = {
            0, 0};  // molecules with the alternative, reference, another base; credible alternatives (tumour, normal)
    uint32_t at[2][3] =
        {};  // where their groups begin: those with the alternative, those with the reference, those of the next site
    int fwd = 0, rev = 0, f1r2 = 0, f2r1 = 0;  // tumour alternative molecules by strand and orientation
    bool event[2] = {false, false};            // enough credible molecules in the library to be a candidate by itself
    int32_t seg = 0;                           // copy-number segment index
    float pop_af = -1.f;                       // population allele frequency from --germline-vcf (-1: unlisted)
    bool in_pon = false;                       // listed in --pon-vcf
};
struct Probe {  // a callable position drawn at random, whatever it shows: what kinds of molecules cover it
    uint8_t cell = 0;
    std::array<std::array<uint16_t, kMaxLevels>, kAxes> n{};
};
struct LibraryTables {
    std::vector<std::array<double, 16>>
        count;  // per covariate code of Evidence::code: molecules matching A C G T, then lone errors by substitution
    std::vector<double> ctx_bases,
        ctx_errors;  // [second read][substitution in reading direction][context][base quality]
    LibraryTables()
        : ctx_bases(static_cast<size_t>(24 * kContexts * 8), 0.0),
          ctx_errors(static_cast<size_t>(24 * kContexts * 8), 0.0) {}
};
constexpr size_t kDistances = 80;  // four per doubling, from 4 bases to 3 million
inline const std::array<double, kDistances>& distances() {
    static const auto table = [] {
        std::array<double, kDistances> t{};
        for (size_t i = 0; i < kDistances; ++i) t[i] = std::round(4 * std::exp2(static_cast<double>(i) / 4));
        return t;
    }();
    return table;
}
// of the molecules over a place, the share that also lies over one at any distance d from it, by the shares at
// distances()
inline double also_over(const std::array<double, kDistances>& shared, double d) {
    const auto at = std::lower_bound(distances().begin(), distances().end(), d);
    if (at == distances().end()) return 0;
    const size_t i = static_cast<size_t>(at - distances().begin());
    const double x = i ? distances()[i - 1] : 0, y = i ? shared[i - 1] : 1;
    return y + (shared[i] - y) * (d - x) / (*at - x);
}
inline double farthest(const std::array<double, kDistances>& shared) {
    double d = 0;
    for (size_t i = 0; i < kDistances; ++i)
        if (shared[i] > 0) d = distances()[i];
    return d;
}
inline int64_t genome_place(int64_t contig, int64_t pos) {
    return (contig << 40) + pos;
}

// An inherited allele that the normal does not show was missed by chance: all of its molecules came from the other
// chromosome. The nearest heterozygous places tell whether they did, for some of these molecules lie over them, too: if
// there some come from either chromosome, some of those here must show the allele. How many molecules two places so far
// apart have in common is counted when the reads are read; those that lie over this one only come from either
struct Split {
    int64_t at = 0;
    int side[2] = {0, 0};
    double sure = 0, wrong = 0;
};  // a place where the person's two chromosomes differ: how many of the normal's molecules show either allele, the
    // chance that it is one, and that a molecule shows the wrong allele there
constexpr int kFewSeen = 5;
// How much likelier than by the toss of a coin 0, 1, ... of n molecules over the place show an allele that one of the
// chromosomes has, as the nearest heterozygous place on either side tells: logarithms, the lower of both. splits: in
// the order of the genome; wrong: chance that a molecule shows the wrong allele here
inline std::array<double, kFewSeen> by_neighbours(const std::vector<Split>& splits,
                                                  const std::array<double, kDistances>& shared, double far,
                                                  int64_t from, int64_t to, int n, double wrong) {
    constexpr int kManyHere = 64, kManyThere = 200;
    std::array<double, kFewSeen> out{};
    if (n < 2 || n > kManyHere) return out;
    const auto binomial = [](int m, double p) {
        std::vector<double> v(static_cast<size_t>(m) + 1, 0.0);
        v[0] = 1;
        for (int x = 0; x < m; ++x)
            for (int y = x + 1; y-- > 0;) {
                v[static_cast<size_t>(y) + 1] += v[static_cast<size_t>(y)] * p;
                v[static_cast<size_t>(y)] *= 1 - p;
            }
        return v;
    };
    bool any = false;
    const auto ask = [&](const Split& h) {  // false: too far, or answered
        const double d = static_cast<double>(std::max(std::abs(h.at - from), std::abs(h.at - to)));
        if (d > far) return false;
        const int sides = h.side[0] + h.side[1];
        if ((h.at >= from && h.at <= to) || sides > kManyThere) return true;
        const double stay = also_over(shared, d), due = (1 - stay) * sides + 1e-9,
                     right = 1 - std::min(.5, wrong + h.wrong);
        // The independent Poisson probability depends on m, not which
        // combination of x, y and parental allele left m molecules over.
        double fresh[kManyHere + 1];
        for (int m = 0; m <= n; ++m)
            fresh[m] = std::exp(m * std::log(due) - due - gamma_log(m + 1.0));
        double got[kFewSeen] = {}, all = 0;
        for (int b = 0; b < 2; ++b) {  // the allele is on the chromosome of these molecules
            const std::vector<double> show = binomial(h.side[b], stay * right), other = binomial(h.side[1 - b], stay);
            for (int x = 0; x <= h.side[b] && x <= n; ++x)
                for (int y = 0; y <= h.side[1 - b] && x + y <= n; ++y) {
                    const int m = n - x - y;
                    const double p = show[static_cast<size_t>(x)] * other[static_cast<size_t>(y)] * fresh[m];
                    all += p;
                    double c = std::ldexp(p, -m);
                    for (int k = x; k < kFewSeen && k - x <= m; ++k) {
                        got[k] += c;
                        c *= static_cast<double>(m - (k - x)) / (k - x + 1);
                    }
                }
        }
        if (!(all > 0)) return false;
        double coin = std::ldexp(1.0, -n);
        for (int k = 0; k < kFewSeen && k <= n; ++k) {
            const double y = std::log(std::max(1e-30, 1 - h.sure + h.sure * got[k] / all / coin));
            double& to_ = out[static_cast<size_t>(k)];
            to_ = any ? std::min(to_, y) : y;
            coin *= static_cast<double>(n - k) / (k + 1);
        }
        any = true;
        return false;
    };
    const auto here =
        std::lower_bound(splits.begin(), splits.end(), from, [](const Split& h, int64_t p) { return h.at < p; });
    for (auto h = here; h != splits.end() && ask(*h); ++h);
    for (auto h = here; h != splits.begin() && ask(*--h););
    return out;
}
struct Evidence {
    bool has_normal = true;
    std::vector<double> seg_mu;       // per-segment major germline BAF in [0.50, 0.997]
    std::vector<uint8_t> seg_is_loh;  // per-segment pure LOH indicator
    std::vector<double> seg_dp;       // per-segment mean single-copy tumor depth
    double callable = 0;              // positions with molecules in both libraries
    std::array<int, 2> believed{};        // the lowest level of base quality whose bases count as support, by library
    std::array<double, 2> believed_rate{}; // effective error rate of believed bases, by library
    std::array<double, 2> error{};        // chance that a molecule shows a given wrong base
    std::array<double, 2> span{};   // positions from one end of a molecule to the other, on average, by library
    std::array<std::array<double, kDistances>, 2>
        shared{};  // of the molecules over a place, those that also lie over another one, by library and distance
    double also_over(size_t library, double d) const { return noise::also_over(shared[library], d); }
    std::vector<std::string> chroms;
    std::vector<Site> sites;
    std::vector<GroupBytes> groups;  // each group names a rank in code, by part of the genome
    std::vector<uint32_t> code;
    LibraryTables lib[2];  // code: every combination of covariates that occurs
    std::vector<double> depth =
        std::vector<double>(kDepthBins * kDepthBins, 0.0);  // callable positions by tumour and normal depth

    std::array<double, kLocusCells> cell_share{};
    std::array<std::array<double, 3>, 4>
        copy_share{};          // callable genome by locus cell; how often random alleles recur nearby, by repeat class
    std::vector<Probe> probe;  // about 20,000 of them
    std::vector<double> place;
    std::vector<int64_t> place_key;  // callable positions of every stretch, in order; chromosome * 2^20 + number
    std::array<std::array<uint8_t, kDepthBins>, 2>
        need{};  // credible molecules that make a candidate, by library and depth: two, or more where independent
                 // mistakes alone put two on many positions
    double het_excess[2][kAxes][2] =
        {};  // excess chi-square of each covariate at germline heterozygous sites, and its exposure
};
inline int depth_bin(uint32_t d) {
    return std::min(kDepthBins - 1, d < 64 ? static_cast<int>(d) : 64 + static_cast<int>(std::log2(d / 64.0) * 12.0));
}
inline double bin_depth(int b) {
    return b < 64 ? b : 64.0 * std::exp2((b - 63.5) / 12.0);
}

// ----------------------------------------------------------------------------------------------------------------
// numerics log and exp in plain arithmetic: loops over them become vector code, with the same result on every machine
#if defined(__GNUC__) || defined(__clang__)
#define NOISE_INLINE __attribute__((always_inline)) inline
#else
#define NOISE_INLINE inline
#endif
NOISE_INLINE double quick_log(double x) {  // x > 0, normal
    const uint64_t i = std::bit_cast<uint64_t>(x), e = (i + (0x3ff0000000000000ULL - 0x3fe6a09e667f3bcdULL)) >>
                                                       52;  // x = 2^(e - 1023) * m, m in [sqrt(1/2), sqrt(2))
    const double m = std::bit_cast<double>(i - (e << 52) + (1023ULL << 52)),
                 n = std::bit_cast<double>(e | 0x4330000000000000ULL) - 4503599627371519.0, f = m - 1, s = f / (2 + f),
                 z = s * s, h = .5 * f * f;
    const double r = z * (2. / 3 + z * (2. / 5 + z * (2. / 7 + z * (2. / 9 + z * (2. / 11)))));  // to 2e-11
    return n * 6.93147180369123816490e-01 - ((h - (s * (h + r) + n * 1.90821492927058770002e-10)) - f);
}
NOISE_INLINE void quick_log_vec_body(double* __restrict__ p, int n) {
    for (int i = 0; i < n; ++i) p[i] = quick_log(p[i]);
}
NOISE_INLINE void row_axpy_body(double* __restrict__ dst, const double* __restrict__ src, double alpha, int n) {
    for (int i = 0; i < n; ++i) dst[i] += alpha * src[i];
}
NOISE_INLINE double dot_body(const double* __restrict__ x, const double* __restrict__ y, int n) {  // in eight lanes, whatever the machine
    double lane[8] = {};
    int i = 0;
    for (; i + 8 <= n; i += 8)
        for (int l = 0; l < 8; ++l) lane[l] += x[i + l] * y[i + l];
    for (int l = 0; i < n; ++i, ++l) lane[l] += x[i] * y[i];
    return ((lane[0] + lane[4]) + (lane[1] + lane[5])) + ((lane[2] + lane[6]) + (lane[3] + lane[7]));
}
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
__attribute__((target("avx2"))) inline void quick_log_vec_avx2(double* __restrict__ p, int n) { quick_log_vec_body(p, n); }
__attribute__((target("avx2"))) inline void row_axpy_avx2(double* __restrict__ dst, const double* __restrict__ src, double alpha, int n) { row_axpy_body(dst, src, alpha, n); }
__attribute__((target("avx2"))) inline double dot_avx2(const double* __restrict__ x, const double* __restrict__ y, int n) { return dot_body(x, y, n); }
inline bool noise_has_avx2() {
    static const bool yes = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
    return yes;
}
inline void quick_log_vec(double* __restrict__ p, int n) { noise_has_avx2() ? quick_log_vec_avx2(p, n) : quick_log_vec_body(p, n); }
inline double dot(const double* x, const double* y, int n) { return noise_has_avx2() ? dot_avx2(x, y, n) : dot_body(x, y, n); }
inline void row_axpy(double* __restrict__ dst, const double* __restrict__ src, double alpha, int n) { noise_has_avx2() ? row_axpy_avx2(dst, src, alpha, n) : row_axpy_body(dst, src, alpha, n); }
#else
inline void quick_log_vec(double* __restrict__ p, int n) { quick_log_vec_body(p, n); }
inline double dot(const double* x, const double* y, int n) { return dot_body(x, y, n); }
inline void row_axpy(double* __restrict__ dst, const double* __restrict__ src, double alpha, int n) { row_axpy_body(dst, src, alpha, n); }
#endif
NOISE_INLINE double quick_exp(double x) {  // x <= 700; anything below -700 counts as -700
    const double y = x < -700 ? -700.0 : x, k = y * 1.44269504088896338700 + 6755399441055744.0,
                 n = k - 6755399441055744.0, r = (y - n * 6.93147180369123816490e-01) - n * 1.90821492927058770002e-10;
    const double p =
        1 + r * (1 + r * (1. / 2 +
                          r * (1. / 6 + r * (1. / 24 +
                                             r * (1. / 120 +
                                                  r * (1. / 720 + r * (1. / 5040 + r * (1. / 40320))))))));  // to 2e-10
    return p * std::bit_cast<double>((std::bit_cast<uint64_t>(k) + 1023) << 52);
}
NOISE_INLINE void quick_exp_shift_body(double* __restrict__ v, double peak, int n) {
    for (int g = 0; g < n; ++g) v[g] = quick_exp(v[g] - peak);
}
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
__attribute__((target("avx2,fma")))
inline void quick_exp_shift_avx2(double* __restrict__ v, double peak, int n) {
    const __m256d vpeak = _mm256_set1_pd(peak);
    const __m256d vmin = _mm256_set1_pd(-700.0);
    const __m256d inv_ln2 = _mm256_set1_pd(1.44269504088896338700);
    const __m256d magic = _mm256_set1_pd(6755399441055744.0);
    const __m256d ln2_hi = _mm256_set1_pd(6.93147180369123816490e-01);
    const __m256d ln2_lo = _mm256_set1_pd(1.90821492927058770002e-10);
    const __m256d one = _mm256_set1_pd(1.0);
    const __m256d c2 = _mm256_set1_pd(1.0 / 2.0), c3 = _mm256_set1_pd(1.0 / 6.0);
    const __m256d c4 = _mm256_set1_pd(1.0 / 24.0), c5 = _mm256_set1_pd(1.0 / 120.0);
    const __m256d c6 = _mm256_set1_pd(1.0 / 720.0), c7 = _mm256_set1_pd(1.0 / 5040.0), c8 = _mm256_set1_pd(1.0 / 40320.0);
    const __m256i bias = _mm256_set1_epi64x(1023);
    int g = 0;
    for (; g + 4 <= n; g += 4) {
        const __m256d x = _mm256_sub_pd(_mm256_loadu_pd(v + g), vpeak);
        const __m256d y = _mm256_max_pd(x, vmin);
        const __m256d k = _mm256_add_pd(_mm256_mul_pd(y, inv_ln2), magic);
        const __m256d fn = _mm256_sub_pd(k, magic);
        const __m256d r = _mm256_sub_pd(_mm256_sub_pd(y, _mm256_mul_pd(fn, ln2_hi)), _mm256_mul_pd(fn, ln2_lo));
        __m256d p = _mm256_add_pd(c7, _mm256_mul_pd(r, c8));
        p = _mm256_add_pd(c6, _mm256_mul_pd(r, p));
        p = _mm256_add_pd(c5, _mm256_mul_pd(r, p));
        p = _mm256_add_pd(c4, _mm256_mul_pd(r, p));
        p = _mm256_add_pd(c3, _mm256_mul_pd(r, p));
        p = _mm256_add_pd(c2, _mm256_mul_pd(r, p));
        p = _mm256_add_pd(one, _mm256_mul_pd(r, p));
        p = _mm256_add_pd(one, _mm256_mul_pd(r, p));
        const __m256i ki = _mm256_slli_epi64(_mm256_add_epi64(_mm256_castpd_si256(k), bias), 52);
        _mm256_storeu_pd(v + g, _mm256_mul_pd(p, _mm256_castsi256_pd(ki)));
    }
    for (; g < n; ++g) v[g] = quick_exp(v[g] - peak);
}
inline void quick_exp_shift_vec(double* __restrict__ v, double peak, int n) {
    noise_has_avx2() ? quick_exp_shift_avx2(v, peak, n) : quick_exp_shift_body(v, peak, n);
}
#else
inline void quick_exp_shift_vec(double* __restrict__ v, double peak, int n) { quick_exp_shift_body(v, peak, n); }
#endif
// sum in four lanes, so that the rounding does not depend on the vector width
NOISE_INLINE double lane_sum(const double* v, int n) {
    double s[4] = {0, 0, 0, 0};
    int i = 0;
    for (; i + 4 <= n; i += 4)
        for (int j = 0; j < 4; ++j) s[j] += v[i + j];
    for (; i < n; ++i) s[i & 3] += v[i];
    return (s[0] + s[1]) + (s[2] + s[3]);
}
inline double log_sum(const double* v, int n) {
    double m = -1e300, s = 0;
    for (int i = 0; i < n; ++i) m = std::max(m, v[i]);
    if (m < -1e299) return m;
    for (int i = 0; i < n; ++i) s += std::exp(v[i] - m);
    return m + std::log(s);
}
inline double digamma(double x) {
    double r = 0;
    while (x < 8) {
        r -= 1 / x;
        x += 1;
    }
    const double f = 1 / (x * x);
    return r + std::log(x) - .5 / x - f * (1 / 12. - f * (1 / 120. - f / 252.));
}
// log E[theta^k exp(-theta L)], theta ~ Gamma(a, a): k errors where L were expected, up to the product of the
// molecules' rates
inline double log_errors(double a, double k, double L) {
    return gamma_log(a + k) - gamma_log(a) + a * std::log(a) - (a + k) * std::log(a + L);
}
// The same k molecules, each either an error or a molecule leaked in from elsewhere, which is `odds` times as likely as
// a typical error: log of the gain over errors alone, sum over j leaked ones of C(k, j) odds^j E[theta^(k - j)
// exp(-theta L)] / E[theta^k exp(-theta L)]. Of an error's rate a part is the same everywhere, the rest goes with the
// place, theta. The product over k molecules of (their steady share + the rest times theta) is close to theta^(k - the
// sum of the steady shares). Leaked ones are on average a share p of all molecules, more at one place than at another:
// by a beta law, whose spread is given relative to p while p is small.
struct Leaked {
    double a = 1, b = 1, both_log = 0, clean_log = 0;
    std::array<double, 256> none{};  // none: by molecules that do not show it, log of the chance of so many
    void set(double p, double spread) {
        a = (1 - p) / (spread * spread);
        b = a * (1 - p) / p;
        both_log = gamma_log(a + b);
        clean_log = gamma_log(b);
        double x = 0;
        for (size_t r = 0; r < none.size(); ++r) {
            none[r] = x;
            x += std::log((b + static_cast<double>(r)) / (a + b + static_cast<double>(r)));
        }
    }
    double silent(double r) const {
        return r < 256 ? none[static_cast<size_t>(r)]
                       : gamma_log(b + r) - gamma_log(a + b + r) + both_log - clean_log;
    }
};
struct LeakGain {
    double log_gain, leaked;
};  // and the expected number of leaked ones
inline LeakGain leak_gain(double a, int k, double free, double L, double rate, const Leaked& q,
                          double r) {  // free: k less the sum of the steady shares; rate: of a typical error; r:
                                       // molecules that do not show it
    double term = 1, sum = 1, first = 0, scale = q.silent(r);
    if (!k) return {scale, 0};
    const double u = free / k, room = std::log(a + L), all = q.a + q.b + r;
    const auto next = [&](int j) {
        const double z = a + u * (k - j);
        return (k - j) * (q.a + j) / ((j + 1) * (all + j) * rate) * z / (z - u) *
               quick_exp(u * (room - quick_log(z + .5 - .5 * u)));
    };  // the term of j + 1 against that of j: Gamma(z - u) / Gamma(z) is exact where u is 1 or 0
    const bool falls = next(k - 1) < 1;
    for (int j = 0; j < k; ++j) {
        const double ratio = next(j);
        term *= ratio;
        sum += term;
        first += (j + 1) * term;
        if (sum > 1e200) {
            term *= 1e-200;
            sum *= 1e-200;
            first *= 1e-200;
            scale += 200 * std::log(10.0);
        }
        if (falls && ratio < 1 && term < 1e-14 * std::min(1.0, a) * sum) break;
    }
    return {scale + std::log(sum), first / sum};
}
// binomial likelihood of k in n at fraction p, averaged over a grid cell whose fraction varies by var
inline double log_binomial_cell(double k, double r, double p, double var) {
    const double n = k + r;
    if (n <= 0) return 0.0;
    const double top = (k > 0 ? k * std::log(k / n) : 0) + (r > 0 ? r * std::log(r / n) : 0),
                 l = k * std::log(p) + r * std::log1p(-p), t = 1.0 / (1.0 + n * var / (p * (1 - p)));
    return top + (l - top) * t + .5 * std::log(t);
}
template <class F>
double golden_max(F&& f, double lo, double hi, int steps) {
    const double g = (std::sqrt(5.0) - 1) / 2;
    double a = hi - g * (hi - lo), b = lo + g * (hi - lo), fa = f(a), fb = f(b);
    for (int i = 0; i < steps; ++i) {
        if (fa < fb) {
            lo = a;
            a = b;
            fa = fb;
            b = lo + g * (hi - lo);
            fb = f(b);
        } else {
            hi = b;
            b = a;
            fb = fa;
            a = hi - g * (hi - lo);
            fa = f(a);
        }
    }
    return .5 * (lo + hi);
}
// least-squares fit that never falls (dir > 0) or never rises (dir < 0)
inline void monotone(double* m, const double* w, int n, int dir) {
    if (!dir) return;
    std::vector<double> v, u;
    std::vector<int> c;
    for (int i = 0; i < n; ++i) {
        const int j = dir > 0 ? i : n - 1 - i;
        v.push_back(m[j]);
        u.push_back(w[j]);
        c.push_back(1);
        while (v.size() > 1 && v[v.size() - 2] > v.back()) {
            const size_t q = v.size() - 2;
            const double s = u[q] + u[q + 1];
            v[q] = (v[q] * u[q] + v[q + 1] * u[q + 1]) / s;
            u[q] = s;
            c[q] += c[q + 1];
            v.pop_back();
            u.pop_back();
            c.pop_back();
        }
    }
    int i = 0;
    for (size_t q = 0; q < v.size(); ++q)
        for (int z = 0; z < c[q]; ++z, ++i) m[dir > 0 ? i : n - 1 - i] = v[q];
}
// sums over blocks in a fixed order, so results do not depend on the number of threads
template <class T, class F>
T block_sum(int64_t n, [[maybe_unused]] int threads, const T& zero, F&& body, int64_t block = 1024) {
    const int64_t nb = (n + block - 1) / block;
    std::vector<T> part(static_cast<size_t>(nb), zero);
    T out = zero;
    const auto one = [&](int64_t b) { body(b * block, std::min(n, (b + 1) * block), part[static_cast<size_t>(b)]); };
#ifdef _OPENMP
    if (nb > 1 && threads > 1 && !omp_in_parallel()) {
        NOISE_OMP(omp parallel for schedule(dynamic, 1) num_threads(threads))
        for (int64_t b = 0; b < nb; ++b) one(b);
    } else
#endif
    {
        for (int64_t b = 0; b < nb; ++b) one(b);
    }
    for (auto& p : part) out += p;
    return out;
}
struct Sum {
    double v = 0;
    Sum& operator+=(const Sum& o) {
        v += o.v;
        return *this;
    }
};

// ----------------------------------------------------------------------------------------------------------------
// error rates
inline int strand_orient(uint32_t code) {
    return level(code, kOrient) + 2 * level(code, kStrand);
}
inline bool second_read(uint32_t code) {
    return level(code, kOrient) == level(code, kStrand);
}
constexpr double kQualityOfLevel[kMaxLevels] = {5, 12, 17, 22, 27, 32, 37, 41};  // a base quality typical of each level
struct ErrorRates {
    double by_strand[12][4] = {},
           by_level[kOverlap + 1][12][kMaxLevels] =
               {};  // log scale; base quality has one profile per substitution, other axes share one
    std::vector<double> joint, context;  // correction for quality x private x near x overlap; factor of the context
    double quality[2][12][8] = {};       // rate by base quality in context tables
    // The better half of the molecules errs at one low rate, whatever the place: errors made before sequencing. steady:
    // that rate by substitution, strand and orientation; steady_share: how much of all errors it is, by second read,
    // substitution in reading direction and base quality
    double steady[12][4] = {}, steady_share[2][12][8] = {};
    static int joint_cell(uint32_t c) {
        return level(c, kBaseQ) + 8 * (level(c, kPrivate) + 5 * (level(c, kNear) + 4 * level(c, kOverlap)));
    }
    std::vector<std::array<float, 12>> rate;  // of every combination of covariates, by substitution
    // A base of low quality was misread; a good one that is wrong was copied or damaged before it was read, and that
    // happens in other contexts. by_quality: what is left of the factor of a context at every base quality, by the base
    // on either side, or by how long the runs there are
    static constexpr int kNeighbours = 25;
    std::vector<double> by_quality;
    static int neighbours(int c) {
        const auto size = [](int n) {
            return n >= 7 ? 2 : n >= 3 ? 1 : 0;
        };
        return c < 256 ? c >> 2 & 15 : 16 + 3 * size((c - 256) / kRuns) + size((c - 256) % kRuns);
    }
    static size_t quality_cell(int row, int c, int q) {
        return static_cast<size_t>((row * kNeighbours + neighbours(c)) * 8 + q);
    }
    double context_factor(const Site& s, int base, bool rev, bool r2, int q) const {
        const int row = r2 * 12 + (rev ? substitution(3 - base, 3 - s.alt) : substitution(base, s.alt));
        return context[static_cast<size_t>(row * kContexts + s.ctx[rev])] *
               by_quality[quality_cell(row, s.ctx[rev], q)];
    }
    static double promised(int l) {
        return -std::log(10.0) * kQualityOfLevel[l] / 10 - std::log(3.0);
    }  // log error rate that a base quality promises
    void fit(const std::vector<uint32_t>& code, const std::vector<std::array<double, 16>>& count,
             const std::vector<double>& bases, const std::vector<double>& errors);
    // the same rates for another list of combinations; one that was never met has what its covariates say
    void carry_over(const std::vector<uint32_t>& from, const std::vector<uint32_t>& to) {
        std::vector<std::array<float, 12>> now(to.size());
        for (size_t i = 0; i < to.size(); ++i) {
            const uint32_t c = to[i];
            if (const auto it = std::lower_bound(from.begin(), from.end(), c); it != from.end() && *it == c) {
                now[i] = rate[static_cast<size_t>(it - from.begin())];
                continue;
            }
            double x = joint[static_cast<size_t>(joint_cell(c))];
            for (int ax = 1; ax <= kOverlap; ++ax) x += by_level[ax][0][level(c, ax)];
            for (int s = 0; s < 12; ++s)
                now[i][static_cast<size_t>(s)] = static_cast<float>(
                    std::exp(by_level[kBaseQ][s][level(c, kBaseQ)] + by_strand[s][strand_orient(c)] + x));
        }
        rate = std::move(now);
    }
};
inline double max_rate() {
    return 1.0 / 3;
}  // a base known to be wrong is one of three
inline void ErrorRates::fit(const std::vector<uint32_t>& code, const std::vector<std::array<double, 16>>& v,
                            const std::vector<double>& cb, const std::vector<double>& ce) {
    // Poisson counts of errors, rate = product of one effect per covariate; base quality and strand have one profile
    // per substitution, the others share one. Proportional fitting of the margins, one axis at a time. Every effect is
    // held to its prior mean as if by ten events: base quality to the error rate it promises, the others to none.
    const size_t n = code.size();
    if (joint.empty())
        for (int s = 0; s < 12; ++s)
            for (int l = 0; l < kMaxLevels; ++l) by_level[kBaseQ][s][l] = promised(l);
    double seen[kOverlap + 1][kMaxLevels] = {}, seen_q[12][8] = {}, seen_o[12][4] = {}, seen_j[320] = {};
    std::vector<double> shared(n, 1.0), expected(n);  // by code: product of the shared effects; errors expected
    for (size_t i = 0; i < n; ++i) {
        double all = 0;
        for (int s = 0; s < 12; ++s) {
            const double e = v[i][static_cast<size_t>(4 + s)];
            all += e;
            seen_q[s][level(code[i], kBaseQ)] += e;
            seen_o[s][strand_orient(code[i])] += e;
        }
        double x = 0;
        for (int ax = 1; ax <= kOverlap; ++ax) {
            seen[ax][level(code[i], ax)] += all;
            x += by_level[ax][0][level(code[i], ax)];
        }
        shared[i] = std::exp(x);
        seen_j[joint_cell(code[i])] += all;
    }
    const auto step = [](double& effect, double have, double want, double prior, double hold, double& move) {
        const double d = std::log((have + hold) / (want + hold * std::exp(effect - prior)));
        effect += d;
        if (want > 5) move = std::max(move, std::fabs(d));
        return d;
    };
    const double hold = prior_weight();
    const auto expect = [&] {
        double g[8][4][4];
        for (int q = 0; q < 8; ++q)
            for (int o = 0; o < 4; ++o)
                for (int r = 0; r < 4; ++r) {
                    g[q][o][r] = 0;
                    for (int s = 3 * r; s < 3 * r + 3; ++s)
                        g[q][o][r] += std::exp(by_level[kBaseQ][s][q] + by_strand[s][o]);
                }
        for (size_t i = 0; i < n; ++i) {
            const double* r = g[level(code[i], kBaseQ)][strand_orient(code[i])];
            expected[i] = shared[i] * (v[i][0] * r[0] + v[i][1] * r[1] + v[i][2] * r[2] + v[i][3] * r[3]);
        }
    };
    for (int it = 0; it < 200; ++it) {
        double move = 0;
        double base[8][4][4] = {};
        for (size_t i = 0; i < n; ++i) {
            double* b = base[level(code[i], kBaseQ)][strand_orient(code[i])];
            for (size_t r = 0; r < 4; ++r) b[r] += v[i][r] * shared[i];
        }
        for (int s = 0; s < 12; ++s)
            for (int turn = 0; turn < 4; ++turn) {
                for (int q = 0; q < 8; ++q) {
                    double e = 0;
                    for (int o = 0; o < 4; ++o)
                        e += base[q][o][s / 3] * std::exp(by_level[kBaseQ][s][q] + by_strand[s][o]);
                    step(by_level[kBaseQ][s][q], seen_q[s][q], e, promised(q), hold, move);
                }
                for (int o = 0; o < 4; ++o) {
                    double e = 0;
                    for (int q = 0; q < 8; ++q)
                        e += base[q][o][s / 3] * std::exp(by_level[kBaseQ][s][q] + by_strand[s][o]);
                    step(by_strand[s][o], seen_o[s][o], e, 0, hold, move);
                }
            }
        expect();
        for (int ax = 1; ax <= kOverlap; ++ax) {
            double e[kMaxLevels] = {}, f[kMaxLevels];
            for (size_t i = 0; i < n; ++i) e[level(code[i], ax)] += expected[i];
            for (int l = 0; l < kLevels[ax]; ++l) {
                f[l] = std::exp(step(by_level[ax][0][l], seen[ax][l], e[l], 0, hold, move));
                for (int s = 1; s < 12; ++s) by_level[ax][s][l] = by_level[ax][0][l];
            }
            for (size_t i = 0; i < n; ++i) {
                const double x = f[level(code[i], ax)];
                shared[i] *= x;
                expected[i] *= x;
            }
        }
        if (move < 1e-3) break;
    }
    {
        expect();
        double e[320] = {};
        for (size_t i = 0; i < n; ++i) e[joint_cell(code[i])] += expected[i];
        const double t = prior_weight();
        joint.resize(320);
        for (size_t q = 0; q < 320; ++q) joint[q] = std::log((seen_j[q] + t) / (e[q] + t));
        // last level: each combination of covariates has its own rates, held to those of the levels above
        double g[8][4][12], f[320];
        for (int q = 0; q < 8; ++q)
            for (int o = 0; o < 4; ++o)
                for (int s = 0; s < 12; ++s) g[q][o][s] = std::exp(by_level[kBaseQ][s][q] + by_strand[s][o]);
        for (size_t q = 0; q < 320; ++q) f[q] = std::exp(joint[q]);
        rate.resize(n);
        for (size_t i = 0; i < n; ++i) {
            const double *a = g[level(code[i], kBaseQ)][strand_orient(code[i])], x = shared[i] * f[joint_cell(code[i])];
            for (size_t s = 0; s < 12; ++s) {
                const double r = a[s] * x;
                rate[i][s] = static_cast<float>(r * (v[i][4 + s] + t) / (v[i][s / 3] * r + t));
            }
        }
    }
    {
        std::vector<std::pair<float, double>> kinds;
        for (int s = 0; s < 12; ++s)
            for (int o = 0; o < 4; ++o) {
                kinds.clear();
                double all = 0, seen_b = 0, sum = 0;
                for (size_t i = 0; i < n; ++i)
                    if (const double b = v[i][static_cast<size_t>(s / 3)]; b > 0 && strand_orient(code[i]) == o) {
                        kinds.emplace_back(rate[i][static_cast<size_t>(s)], b);
                        all += b;
                    }
                std::sort(kinds.begin(), kinds.end());
                for (const auto& [r, b] : kinds) {
                    const double x = std::min(b, .5 * all - seen_b);
                    if (x <= 0) break;
                    seen_b += x;
                    sum += x * r;
                }
                steady[s][o] = seen_b > 0 ? sum / seen_b : 0;
            }
        double part[2][12][8] = {}, whole[2][12][8] = {};
        for (size_t i = 0; i < n; ++i)
            for (int s = 0; s < 12; ++s)
                if (const double b = v[i][static_cast<size_t>(s / 3)]; b > 0) {
                    const bool rev = level(code[i], kStrand), r2 = second_read(code[i]);
                    const int r = s / 3, a = s % 3 + (s % 3 >= r), t = rev ? substitution(3 - r, 3 - a) : s,
                              q = level(code[i], kBaseQ);
                    const double x = rate[i][static_cast<size_t>(s)];
                    part[r2][t][q] += b * std::min(x, steady[s][strand_orient(code[i])]);
                    whole[r2][t][q] += b * x;
                }
        for (int r2 = 0; r2 < 2; ++r2)
            for (int s = 0; s < 12; ++s)
                for (int q = 0; q < 8; ++q)
                    steady_share[r2][s][q] = whole[r2][s][q] > 0 ? part[r2][s][q] / whole[r2][s][q] : 0;
    }
    const auto at = [](int r2, int s, int c, int q) {
        return (static_cast<size_t>(r2 * 12 + s) * kContexts + static_cast<size_t>(c)) * 8 + static_cast<size_t>(q);
    };
    // cb holds the molecules that match. Where a base quality is given to hardly any but wrong bases, the errors are most of what
    // was read with it, and a rate against the matching ones alone has no bound
    const auto tried = [&](size_t i) { return cb[i] + ce[i]; };
    std::vector<double> O(24 * kContexts, 0.0), X(24 * kContexts, 0.0), po(kContexts, 0.0), px(kContexts, 0.0);
    context.assign(24 * kContexts, 1.0);
    for (int r2 = 0; r2 < 2; ++r2)
        for (int s = 0; s < 12; ++s) {
            for (int q = 0; q < 8; ++q) {
                double a = .5, b = 1;
                for (int c = 0; c < kContexts; ++c) {
                    a += ce[at(r2, s, c, q)];
                    b += tried(at(r2, s, c, q));
                }
                quality[r2][s][q] = a / b;
            }
            for (int c = 0; c < kContexts; ++c) {
                const size_t i = static_cast<size_t>((r2 * 12 + s) * kContexts + c);
                for (int q = 0; q < 8; ++q) {
                    O[i] += ce[at(r2, s, c, q)];
                    X[i] += tried(at(r2, s, c, q)) * quality[r2][s][q];
                }
                if (c >= 256) {
                    po[static_cast<size_t>(c)] += O[i];
                    px[static_cast<size_t>(c)] += X[i];
                }
            }
        }
    for (int k = 0; k < 24; ++k)
        for (int c = 0; c < kContexts; ++c) {
            const size_t i = static_cast<size_t>(k * kContexts + c), j = static_cast<size_t>(c);
            const double t = prior_weight(), parent = c < 256 ? 1.0 : (po[j] + t) / (px[j] + t);
            context[i] = (O[i] + t * parent) / (X[i] + t);
        }
    std::vector<double> o(24 * kNeighbours * 8, 0.0), x(o.size(), 0.0);
    by_quality.resize(o.size());
    for (int row = 0; row < 24; ++row)
        for (int c = 0; c < kContexts; ++c)
            for (int q = 0; q < 8; ++q) {
                const size_t i = quality_cell(row, c, q), j = at(row / 12, row % 12, c, q);
                o[i] += ce[j];
                x[i] += tried(j) * quality[row / 12][row % 12][q] * context[static_cast<size_t>(row * kContexts + c)];
            }
    for (size_t i = 0; i < o.size(); ++i) by_quality[i] = (o[i] + prior_weight()) / (x[i] + prior_weight());
}

// probability that fewer than m molecules show, x expected
inline double fewer(double x, int m) {
    if (m <= 0) return 0;
    double sum = 0;
    if (x < m) {
        double term = std::exp(-x);
        for (int j = 0; j < m; term *= x / ++j) sum += term;
    } else {
        double term = std::exp((m - 1) * std::log(x) - x - gamma_log(m));
        for (int j = m - 1; j >= 0 && term > 0; term *= j-- / x) sum += term;
    }
    return sum;
}

// ---------------------------------------------------------------------------------------------------------------- the
// model
constexpr int kGrid = 25;  // allele fractions
constexpr double kF[kGrid] = {0.0005, 0.001, 0.002, 0.0035, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.045, 0.06, 0.08,
                              0.10,   0.13,  0.17,  0.22,   0.28,  0.35,   0.42, 0.50,  0.60, 0.72, 0.85,  0.96};
constexpr int kHalf = 20;  // kF[kHalf] is one half
static_assert(kF[kHalf] == .5);
using Spectrum = std::array<double, kGrid>;
constexpr int kStacks = 12,
              kMostMolecules =
                  1 << 14;  // doublings of the depth from the typical one; molecules up to which one copy is worked out
constexpr int kRow =
    (kGrid + 3) / 4 *
    4;  // a row of numbers, one per fraction, filled up to whole vectors; what fills it up has no weight
constexpr double kNone = -1e300;  // log of nothing
struct Row {
    alignas(32) double v[kRow];
    double& operator[](int g) { return v[g]; }
    double operator[](int g) const { return v[g]; }
};
template <class F>
Row row_of(F&& f, double fill = kNone) {
    Row r;
    for (int g = 0; g < kRow; ++g) r[g] = g < kGrid ? f(g) : fill;
    return r;
}

struct ArtifactClass {
    const char* name;
    int axis;
    int dir;
};  // dir: along the axis, artifacts never prefer the better read (-1: high levels are good)
constexpr int kShares = 9;  // share of a site's molecules that are of an artifact kind's bad sort, by octaves: none; up
                            // to 1/128, 1/64, ... 1/2, 1
constexpr int kNoiseClasses = 11, kVersions = 13;  // strand and orientation classes come in two mirror versions
constexpr ArtifactClass kClass[kNoiseClasses] = {
    {"PLAIN", -1, 0},       {"BQ", kBaseQ, -1},        {"MAPQ", kMapQ, -1},    {"END", kReadEnd, -1},
    {"CLIP", kClip, -1},    {"MISMATCH", kPrivate, 1}, {"CLUSTER", kNear, -1}, {"INDEL", kIndel, 1},
    {"STRAND", kStrand, 0}, {"ORIENT", kOrient, 0},    {"OVERLAP", kOverlap, 1}};
constexpr int kVersionClass[kVersions] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 8, 9, 9, 10};
constexpr bool kFlip[kVersions] = {false, false, false, false, false, false, false, false, false, true, false, true, false};
enum State { kBoth, kTumourOnly, kNormalOnly, kStates };
enum Explanation {
    kSomatic,
    kError,
    kHet,
    kHom,
    kPrivateN,
    kMirrorT,
    kArtBoth,
    kArtTumour,
    kArtNormal,
    kMosaic,
    kCopies,
    kYoung,
    kExplanations
};  // kMosaic: a real variant that a part of the cells of both samples has; kYoung: one of the many events in few cells
    // or few copies, of which the normal has as many

struct Fit {                               // summary of a fit, for reports
    std::array<double, kGrid> spectrum{};  // somatic variants found at each fraction, where the normal can tell
    double positions = 0;                  // at which either library can tell
    std::vector<std::pair<std::string, int64_t>>
        lost;                                 // stretches of which the normal has lost a copy: chromosome, start
    double heterozygous = 0, homozygous = 0;  // inherited alleles, for every position
    std::vector<std::array<double, 15>> trace;
    int iterations = 0;
    double somatic = 0, private_normal = 0, mosaic = 0, artifacts[3] = {0, 0, 0}, error_sites[3] = {0, 0, 0},
           expected_error_sites[3] = {0, 0, 0}, shape[kErrorKinds] = {};
    double log_evidence = 0, population = 1, young = 0, crowding = 0, crowded_regions = 0, even_private = 0,
           tumour_in_normal = 0, library_ratio = 0, library_scatter = 0, loss_odds = 0, uneven[2] = {}, typical = 0,
           stacked[kStacks] = {}, leak_odds = 0, leak_law[4] = {};
    double design[2][kAxes] = {};  // leak_law: how the tumour's part of the normal differs from place to place:
                                   // leak_spread, follows, usual_ratio, ratio_spread
};
struct Posterior {
    float p[kExplanations];
    float kind[kNoiseClasses];
    float own, young;
};  // own: molecules of the normal that are its own errors if the variant is somatic: the others are tumour DNA; young:
    // if the event is private to the normal, the chance that it is a young one

class NoiseField {
  public:
    NoiseField(const Evidence& e, int threads) : ev(&e), nt(std::max(1, threads)) {}
    std::vector<Posterior> run(
        int max_iterations = 1000);  // learns from the evidence, and judges it; a fit settles after 30 to 200 rounds
    std::vector<Posterior> judge(const Evidence& more);  // another part of the same genome, by what has been learned
    double usual_tumour_depth() const { return usual_tumour; }
    double unlisted_het_share() const { return list.overall.lacks_het; }
    double stack_rate_at(double d) const { return stack_of(d, 0.0).rate; }
    double het_rate_per_bp() const { return std::max(1e-9, std::exp(log_het)); }
    Fit fit;

  private:
    bool admitted = false;  // whether the somatic population takes part
    const Evidence* ev;
    int nt;
    double callable = 1;    // callable: positions of the part learned from; all rates are per callable position
    double leak = kNoLeak;  // share of the normal that is the tumour's DNA: a somatic allele at fraction f shows in the
                            // normal at f times that share; none until the data show it
    double leak_spread = .05;  // the share of one place is that times a factor of its own, more where the tumour has
                               // more copies: how far these are from each other, in logarithms
    struct Beside {
        double a = 1, free = 0, loose = 0, rate = 1;
        int k = 0;
        double r = 0, m_alone = 0, m_leaked = 0;
    };  // a somatic allele in the normal: what errors that look like it are like, molecules that show it and that do
        // not, and what the partners say if those that show it are errors, or leaked ones, which bring the partners
        // along
    // One place of the normal has more of the tumour's DNA than another: where the tumour has more copies, or more of
    // its molecules were read. How far that follows the depth of both libraries there is learned: 0 not at all, 1 in
    // proportion. Depths tell it as well as their number of molecules allows. By steps of kPlaceStep in the logarithm
    static constexpr int kPlaces = 41;
    static constexpr double kPlaceStep = .1;
    double follows = .5, usual_ratio = 0, ratio_spread = 0;
    void compare_depths();  // usual_ratio: logarithm of the tumour's depth over the normal's; ratio_spread: its
                            // variance from place to place, chance aside
    int place_of(double in_tumour, double in_normal) const {
        const double chance = 1 / (in_tumour + .5) + 1 / (in_normal + .5),
                     x = std::log((in_tumour + .5) / (in_normal + .5)) - usual_ratio;
        return std::clamp(
                   static_cast<int>(std::lround(follows * x * ratio_spread / (ratio_spread + chance) / kPlaceStep)),
                   -(kPlaces / 2), kPlaces / 2) +
               kPlaces / 2;
    }
    std::vector<Leaked> leaked_law;
    void spread_leak(double share, std::vector<Leaked>& law) const {  // by place and by share of the tumour's molecules
        law.resize(static_cast<size_t>(kPlaces * kGrid));
        const bool any = share > kNoLeak;
        NOISE_OMP(omp parallel for schedule(static) num_threads(nt) if (any))
        for (int p = any ? 0 : kPlaces / 2; p < (any ? kPlaces : kPlaces / 2 + 1); ++p)
            for (int g = 0; g < kGrid; ++g) {
                const double cell = width[static_cast<size_t>(g)] / kF[g];
                law[static_cast<size_t>(p * kGrid + g)].set(
                    std::clamp(share * std::exp(kPlaceStep * (p - kPlaces / 2)) * kF[g], 1e-9, .97),
                    std::sqrt(leak_spread * leak_spread + cell * cell / 12));
            }  // the fraction itself is known no better than the grid
    }
    static LeakGain leaked_there(const Beside& x, const Leaked& law) {
        LeakGain y = leak_gain(x.a, x.k, x.free, x.loose, x.rate, law, x.r);
        y.log_gain += x.m_alone + (x.k ? y.leaked / x.k * (x.m_leaked - x.m_alone) : 0.0);
        return y;
    }
    // Events of both samples on unequal shares, whatever they are, as find_leak learns them: how common they are at
    // every share of the tumour, and how far below it the normal's is
    static constexpr int kFaint = 24;
    struct Odd {
        double share[kFaint] = {}, shown[kFaint] = {}, dark[kFaint] = {}, mix[kGrid][kFaint] = {};
        Spectrum at{};
        std::array<Leaked, kFaint> law{};
    } odd;  // share: the normal's; shown, dark: chance that the normal shows it as no inherited allele would, and as
            // one might; mix: by share of the tumour
    double faintly(const Beside& x, double* by) const {
        for (int f = 0; f < kFaint; ++f)
            by[f] = leak_gain(x.a, x.k, x.free, x.loose, x.rate, odd.law[static_cast<size_t>(f)], x.r).log_gain;
        const double most = *std::max_element(by, by + kFaint);
        for (int f = 0; f < kFaint; ++f) by[f] = std::exp(by[f] - most);
        return most;
    }  // the normal's molecules at every share of its own, less the best
    double leak_odds = 0;
    bool find_leak();  // leak_odds: log odds that the normal has some of the tumour's DNA
    static constexpr double
        kNoLeak = 1e-6,
        kClustered = .037,
        kCrowded =
            .17;  // shares of somatic substitutions that lie in clusters, and of those the ones in clusters of more
                  // than two (2,583 cancer genomes, Bergstrom et al., Nature 2022: all but doublets and omikli)
    // learned
    Spectrum prior_n{};
    size_t lowest = 0;  // prior: of every fraction; prior_n: of what the normal's library can show, fractions from one
                        // molecule of its usual depth on
    Spectrum somatic{}, private_n{}, mirror{}, mosaic{}, young{}, het_t{}, het_n{}, neutral{};
    std::array<std::array<Spectrum, kNoiseClasses>, kStates> artifact{};  // events per callable base at each fraction
    std::array<double, kClasses6> spec_s{}, spec_n{}, spec_m{};
    std::array<std::array<std::array<double, kClasses6>, kNoiseClasses>, kStates>
        spec_a{};                              // share of each substitution class
    double prefer[kNoiseClasses][kMaxLevels];   // m: relative visibility of an artifact by read level
    double bq_pos[2][kMaxLevels];               // continuous monotone library-intrinsic BQ coordinate in [l, kLevels[kBaseQ]-1]
    double prefer_bq[2][kMaxLevels];            // log-linear interpolation of prefer[1] at bq_pos[w][l]
    double pref_at(int w, int k, int l) const { return k == 1 ? prefer_bq[w][l] : prefer[k][l]; }
    struct PlaceLaw {
        std::array<double, 12> repeat{};
        std::array<double, 4> mapping{};
        std::array<double, 3> copy{};
        double operator()(size_t cell, size_t j) const { return repeat[cell / 4] * mapping[cell % 4] * copy[j]; }
    };
    PlaceLaw places[2];  // where artifacts concentrate: reads that belong elsewhere, and all other kinds
    void fit_places(const double (*n)[3], const double* weight, PlaceLaw& law) const;
    std::array<double, kNoiseClasses> ratio{};
    ErrorRates rates[2];
    double shape[kErrorKinds], even[3];
    // Other mismatches on the molecules of an event. Any event may lie next to an inherited variant that the normal is
    // too shallow to show; and it may bring company of its own: a real one another real one, damage a burst of damage,
    // reads from elsewhere all that sets them apart. some: the chance of any; more: of one more after each
    enum { kReal, kDamage, kForeign, kNear };
    struct Company {
        double some, more;
    } company[4] = {{kClustered, kClustered}, {.3, .5}, {10. / 11, 10. / 11}, {.003, .3}};
    double somatic_near =
        0;  // and the chance that a somatic allele lies near by chance, on the same of the two chromosomes
    struct Met {
        double yes, no, own;
    };  // log of the chance of the company seen, and of none; share of the first that is the event's own
    double log_het = 0, log_hom = 0, loss = 0, design[2][kAxes] = {};
    // Where more copies than the person's two are stacked on one place, an inherited allele may be on any number of
    // them. One copy gives about as many molecules as either of the two gives at an ordinary place, so such an allele
    // shows at least about that many.
    double usual_tumour = 1;
    std::vector<float> beside;  // depth of the tumour at an ordinary place; beside: by site, what the nearest
                                // heterozygous place says of an inherited allele that the normal hardly shows
    static void share_out(const Spectrum& n, double weight, const Spectrum& room, Spectrum& rate);
    double few_own(double own) const;
    double typical = 1;
    std::vector<double> one_copy;
    double none_of_copy = 0;
    std::array<double, kDepthBins>
        log_ways{};  // depth of the normal at an ordinary place; chance that one copy gives at most so many of its
                     // molecules, or none; sum over all alleles, by depth
    std::array<double, kStacks> stacked{},
        stack_room{};  // variants per position, and positions, at 1, 2, 4, ... times the usual depth of both libraries,
                       // none at 1; in between by interpolation
    Spectrum count{};
    Row log_count;  // somatic events at every fraction, those expected included
    struct Work;
    void judge_by_others(Work& w) const;
    void tell_copies();
    double log_copies(int k, int n) const;
    struct Level {
        size_t from;
        double low, high, rate;
    };
    Level stack_of(double in_tumour, double in_normal) const {
        const double ratio = ev->has_normal ? std::min(in_tumour / usual_tumour, in_normal / typical) : (in_tumour / usual_tumour);
        const double x = std::log2(std::clamp(ratio, 1.0, std::exp2(kStacks - 1.001)));
        const size_t b = static_cast<size_t>(x);
        const double part = x - static_cast<double>(b), low = (1 - part) * stacked[b], high = part * stacked[b + 1];
        return {b, 1 - part, part, low + high};
    }  // by the library that is less deep: copies that the reference lacks add to both, more copies in the tumour and
       // chance to one
    double uneven[2] = {.1, .1};  // the normal's share of a heterozygous allele varies from place to place: log-odds
                                  // exponential on either side of even, with these scales, below and above
    std::array<double, 256> het_depth{};  // heterozygous alleles that teach, by molecules of the normal
    std::vector<std::array<double, kGrid>> unlike = std::vector<std::array<double, kGrid>>(
        256);  // chance that an allele at a share of the normal's molecules does not look inherited, by their number
    double like_het = 1,
           like_hom = 1;  // share of the genome where a heterozygous allele looks inherited, and a homozygous one
    void fit_uneven(Spectrum seen);
    std::array<double, kClasses6> spec_g{};
    const double kContrast = .05, kDrag = .9, kPrivateBases = 1e7,
                 kPrivateSpectrum = 10;  // a class prefers its bad reads 20 to 1 or more; an event that drags a partner
                                         // along does so in 9 molecules of 10; molecules needed to teach the model;
                                         // before any data, one clean private event of a normal per so many bases
    // fixed by the evidence
    Spectrum width{}, prior{}, log_hom_f{};
    std::array<double, kClasses6> bases6{};
    double cell_depth[kDepthBins], margin[2][kDepthBins],
        positions = 0, molecules_at[2] = {1, 1}, credible_share[2] = {1, 1}, level_share[2][kAxes][kMaxLevels] = {};
    double detect_s[2][kGrid], detect_m[kGrid];
    struct DepthCell {
        int t, n;
        double positions;
    };  // callable positions by depth in the two libraries, occupied cells only
    std::vector<DepthCell> depth_cells;
    struct Library {
        double stacked = 0;
        double sum_log = 0, expect = 0, linked_bg = .01, unlike = 0;
        int linked_n = 0, partners = 0;
        double steady = 0, even = 0;
    };  // per site and library: sum of log error rates of the alternative molecules; expected errors; as many of them
        // as good molecules make everywhere; and how many of the alternative molecules' errors are such
    Met meet(int kind, const double* silent, const Library& x, const Library* y = nullptr)
        const;  // silent: where no molecule shows a partner, how likely that is if there is one
    // An allele and its partner are on the same molecules, but one that ends between them shows only the one. The
    // partner lies anywhere within reach, the nearest of several nearer by, and how many molecules get so far was
    // counted when the reads were read
    static constexpr int kSpots = 12;
    double shows_one[2][kSpots] = {}, spot[kSpots] = {};
    void find_reach() {
        for (int i = 0; i < kSpots; ++i) {
            spot[i] = std::log(1 - (i + .5) / kSpots);
            for (int l = 0; l < 2; ++l) {
                const double q = std::clamp(
                    kDrag * ev->also_over(static_cast<size_t>(l), (i + .5) / kSpots * mark_reach()), 1 - kDrag, kDrag);
                shows_one[l][i] = std::log1p(-q);
            }
        }
    }
    // log chance that so many of an allele's molecules show a partner, in either library alone and in both; or, where
    // none does, that none shows the nearest of as many as an event of a kind brings: of reads from elsewhere it is
    // close by
    struct Ride {
        std::array<double, 3> drag;
        double silent[3][4], both[kSpots];
    };
    double quiet_without[4] = {};
    double nearest[4][kSpots] = {};  // both: at every distance, in both libraries
    void find_nearest() {
        for (int c = 0; c < 4; ++c) {
            const double more = company[c].more;
            const auto up_to = [&](double x) {
                return x / (1 - more * (1 - x));
            };
            for (int i = 0; i < kSpots; ++i)
                nearest[c][i] = std::log(up_to((i + 1.0) / kSpots) - up_to(static_cast<double>(i) / kSpots));
            quiet_without[c] = log_sum(nearest[c], kSpots);
        }
    }
    // log chance that just the molecules that do show a partner, one at every distance or one by chance
    void show(const int* k, const std::array<Library, 2>& L, double (&f)[3][kSpots]) const {
        std::fill(f[2], f[2] + kSpots, 0.0);
        for (int l = 0; l < 2; ++l) {
            const Library& x = L[static_cast<size_t>(l)];
            const int m = x.linked_n;
            const double none = std::log1p(-x.linked_bg);
            for (int i = 0; i < kSpots; ++i) {
                const double one = shows_one[l][i] + none;
                f[l][i] = (k[l] - m) * one + (m ? m * std::log1p(-std::exp(one)) : 0.0);
                f[2][i] += f[l][i];
            }
        }
    }
    Ride ride(const int* k, const std::array<Library, 2>& L) const {
        double f[3][kSpots];
        show(k, L, f);
        Ride out;
        std::copy(f[2], f[2] + kSpots, out.both);
        for (size_t t = 0; t < 3; ++t) {
            // If one library has no alternate molecules, its partner
            // likelihood is constant. The two-library case is then the
            // identical partner calculation for the other library.
            if (t == 2 && ((!k[0] && !L[0].linked_n) || (!k[1] && !L[1].linked_n))) {
                const size_t other = !k[0] && !L[0].linked_n;
                out.drag[t] = out.drag[other];
                std::copy_n(out.silent[other], 4, out.silent[t]);
                continue;
            }
            if (t < 2 && !k[t] && !L[t].linked_n) {
                out.drag[t] = 0;
                std::copy_n(quiet_without, 4, out.silent[t]);
                continue;
            }
            const int with = t < 2 ? L[t].linked_n : L[0].linked_n + L[1].linked_n,
                      partners = t < 2 ? L[t].partners : L[0].partners + L[1].partners;
            double w[kSpots];
            if (with) {
                const double more = static_cast<double>(partners) / with - 1;
                for (int i = 0; i < kSpots; ++i) {
                    w[i] = more * spot[i];
                    f[t][i] += w[i];
                }
                out.drag[t] = log_sum(f[t], kSpots) - log_sum(w, kSpots);
                std::fill(out.silent[t], out.silent[t] + 4, 0.0);
            } else {
                out.drag[t] = 0;
                for (int c = 0; c < 4; ++c) {
                    for (int i = 0; i < kSpots; ++i) w[i] = nearest[c][i] + f[t][i];
                    out.silent[t][c] = log_sum(w, kSpots);
                }
            }
        }
        return out;
    }
    // An inherited allele that the normal misses is missed with its chromosome. A heterozygous one next to it on the
    // same chromosome is missed, too, as far as the same molecules lie over both, and then it is a partner; where the
    // normal shows it, it is none. So how many partners there are depends on the normal's depth and on how far its
    // molecules reach. Logs: chance that there is none; that there are any and the nearest is at a distance; and for so
    // many of them: chance of the number, of the nearest one's distance, and that another is farther off
    static constexpr int kDeepest = 64, kFewest = 5;
    struct Missed {
        double none = 0, any[kSpots] = {}, count[8] = {}, at[kSpots] = {}, farther[kSpots] = {};
    };
    std::vector<Missed> missed;
    void find_missed();
    double as_missed(const Site& s, const std::array<Library, 2>& L, const double* both,
                     double plains) const;  // by the normal's molecules and those that show the allele
    std::array<double, 8> kin{};
    void find_kin();  // chances that an inherited allele has 0, 1, ..., 7 or more heterozygous others within reach of a
                      // read on the same chromosome
    std::vector<std::array<Library, 2>> lib;
    std::vector<Posterior> post;
    double linked_share = 0;
    std::vector<uint32_t> known;  // known: the combinations of covariates that `rates` lists; linked_share: of all
                                  // molecules without the alternative, those with another mismatch of their own
    struct Lone {
        int cls;
        uint32_t code;
        double errors, bases, rate;
    };
    std::vector<Lone> lone[2];
    double lone_scale[2] = {1, 1};
    std::array<double, kClasses6*(kNoiseClasses + 1) * kMaxLevels> not_errors[2] =
        {};  // rate of lone molecules with an alternative that artifacts and real variants leave, by class, kind of
             // event and read level
    struct Null {
        double w, e[2], c[2];
    };
    std::vector<Null> null_cells[kErrorKinds];

    struct Tally {
        std::array<double, kClasses6 * ErrorRates::kNeighbours> ctx_s{}, ctx_g{}, ctx_a{}, ctx_t{};
        Spectrum som{}, found{}, priv{}, both_t{}, mos{}, het{}, half{};
        std::array<std::array<Spectrum, kNoiseClasses>, kStates> art{};
        std::array<double, kClasses6> cls_s{}, cls_n{}, cls_m{}, cls_g{};
        std::array<std::array<std::array<double, kClasses6>, kNoiseClasses>, kStates> cls_a{};
        double num[kNoiseClasses][kMaxLevels] = {}, den[kNoiseClasses][kMaxLevels] = {}, locus[2][kLocusCells][3] = {},
               available[kNoiseClasses][kShares] = {}, some_n[4] = {}, some_d[4] = {}, more_n[4] = {}, more_d[4] = {},
               stack[kStacks] = {}, errors[3] = {}, hom = 0, gain = 0, som_all = 0;
        Tally& operator+=(const Tally& o) {
            for (size_t i = 0; i < ctx_s.size(); ++i) {
                ctx_s[i] += o.ctx_s[i];
                ctx_g[i] += o.ctx_g[i];
                ctx_a[i] += o.ctx_a[i];
                ctx_t[i] += o.ctx_t[i];
            }
            auto add_spec = [](Spectrum& a, const Spectrum& b) {
                for (size_t i = 0; i < a.size(); ++i) a[i] += b[i];
            };
            add_spec(som, o.som); add_spec(found, o.found); add_spec(priv, o.priv);
            add_spec(both_t, o.both_t); add_spec(mos, o.mos); add_spec(het, o.het); add_spec(half, o.half);
            for (int s = 0; s < kStates; ++s)
                for (int c = 0; c < kNoiseClasses; ++c) add_spec(art[s][c], o.art[s][c]);
            for (int k = 0; k < kClasses6; ++k) {
                cls_s[k] += o.cls_s[k]; cls_n[k] += o.cls_n[k]; cls_m[k] += o.cls_m[k]; cls_g[k] += o.cls_g[k];
                for (int s = 0; s < kStates; ++s)
                    for (int c = 0; c < kNoiseClasses; ++c) cls_a[s][c][k] += o.cls_a[s][c][k];
            }
            for (int c = 0; c < kNoiseClasses; ++c) {
                for (int l = 0; l < kMaxLevels; ++l) { num[c][l] += o.num[c][l]; den[c][l] += o.den[c][l]; }
                for (int j = 0; j < kShares; ++j) available[c][j] += o.available[c][j];
            }
            for (int l = 0; l < 2; ++l)
                for (int c = 0; c < kLocusCells; ++c)
                    for (int j = 0; j < 3; ++j) locus[l][c][j] += o.locus[l][c][j];
            for (int i = 0; i < 4; ++i) {
                some_n[i] += o.some_n[i]; some_d[i] += o.some_d[i];
                more_n[i] += o.more_n[i]; more_d[i] += o.more_d[i];
            }
            for (int i = 0; i < kStacks; ++i) stack[i] += o.stack[i];
            for (int i = 0; i < 3; ++i) errors[i] += o.errors[i];
            hom += o.hom; gain += o.gain; som_all += o.som_all;
            return *this;
        }
    };
    // log joint of every explanation of a site; within each, the weight of every fraction relative to the heaviest one
    struct Work {
        Row real[7], leaked, says, half, art[kStates][kVersions], show[2][kVersions], silent[2][kVersions];
        Ride shown;  // partner likelihoods used again by tally
        double z[kExplanations], peak[kExplanations], total, others;
        struct Alt {
            double n;
            uint32_t code;
            double rate;
            int bin;
        };
        std::vector<Alt> alt[2];
        Beside beside;  // of a somatic allele; says: what everything but the normal's molecules that show it says of
                        // one at every fraction
        double convinces, neither;  // how much better any event explains the tumour's molecules than errors do; what an
                                    // event of both libraries that is of no known kind says of the rest
        double all[2][kAxes][kMaxLevels];  // molecules by level of each covariate
        double both, one,
            two;  // what a heterozygous allele shows in the normal: how much likelier that is made by knowing that the
                  // normal has both copies, or has kept only this one (logarithms); chance that it has both
        int share[kNoiseClasses];  // how many of the molecules are of each kind's bad sort
        double as_new = 0, as_artifact[kVersions] = {};  // how well the tumour's molecules fit a new allele, and an artifact of every kind
    };
    enum Real { rSomatic, rHet, rHom, rPrivate, rMirror, rMosaic, rYoung };  // of Work::real
    // logarithms that change once per round
    Row kFraction, cell_width, log_prefer[kNoiseClasses][kMaxLevels], log_prefer_bq[2][kMaxLevels], log_somatic, log_private, log_mirror, log_mosaic,
        log_young, log_hom_row, log_het_t, log_het_n, log_artifact[kStates][kNoiseClasses];
    std::vector<Row> log_het_seg;
    Listed list;  // without a normal
    static int64_t place_of(const Site& s) { return static_cast<int64_t>(s.chrom) << 32 | s.pos; }
    bool lost_copy(const Site& s) const {
        const auto i = static_cast<size_t>(std::max<int32_t>(0, s.seg));
        return i < ev->seg_is_loh.size() && ev->seg_is_loh[i];
    }
    AsInherited as_inherited(const Site& s) const {
        const auto i = static_cast<size_t>(std::max<int32_t>(0, s.seg));
        return solvus::as_inherited(s.k[0], s.r[0], i < ev->seg_mu.size() ? std::clamp(ev->seg_mu[i], .5, .95) : .5,
                                    std::clamp(ev->error[0], 1e-4, .05), lost_copy(s));
    }
    // Within a class of substitutions, how often events occur in a sequence context against how often that context
    // does: by the base on either side, or how long the runs there are, on the strand that has the pyrimidine
    static constexpr int kChannels = kClasses6 * ErrorRates::kNeighbours;
    using ByChannel = std::array<double, kChannels>;
    static int channel_of(const Site& s) {
        return pyrimidine_class(s.ref, s.alt) * ErrorRates::kNeighbours +
               ErrorRates::neighbours(s.ctx[s.ref == 0 || s.ref == 2]);
    }
    ByChannel room[2] = {}, err_at[2] = {}, log_ctx_s{}, log_ctx_g{}, log_ctx_a[kStates] = {};
    void fit_contexts(
        const ByChannel& somatic_seen, const ByChannel& inherited,
        const ByChannel& artifacts, const ByChannel& of_tumour);  // room: bases of either library by context; err_at: errors of its good ones
    double log_spec_s[kClasses6], log_spec_n[kClasses6], log_spec_m[kClasses6], log_spec_g[kClasses6],
        log_spec_a[kStates][kNoiseClasses][kClasses6], log_place[2][kLocusCells][3];
    static constexpr size_t kPartners = 7;
    using Partners = std::array<float, kPartners>;  // molecules with 1, 2, ..., 7 or more other mismatches
    // Molecules beside an allele have so many other mismatches (those that have any; held to what is usual as if by
    // ten); its own have `mean`. If that is more: log of how much likelier the most likely tilt of the others' law
    // makes it, for every molecule
    static double tilted(const Partners& by, const Partners& usual, double mean) {
        double p[kPartners], n = 0, m = 0, at = 0;
        for (size_t z = 0; z < kPartners; ++z) {
            n += by[z];
            m += usual[z] + 1;
        }
        for (size_t z = 0; z < kPartners; ++z) {
            p[z] = (by[z] + prior_weight() * (usual[z] + 1) / m) / (n + prior_weight());
            at += p[z] * static_cast<double>(z + 1);
        }
        if (mean <= at) return 0;
        const auto sum = [&](double t, double& tilt) {
            double s = 0, u = 0;
            for (size_t z = 0; z < kPartners; ++z) {
                const double y = p[z] * std::exp(t * (static_cast<double>(z + 1) - mean));
                s += y;
                u += y * static_cast<double>(z + 1);
            }
            tilt = u / s;
            return std::log(s);
        };
        double lo = 0, hi = 60, there = 0;
        for (int i = 0; i < 40; ++i) {
            const double mid = .5 * (lo + hi);
            sum(mid, there);
            (there < mean ? lo : hi) = mid;
        }
        return -sum(.5 * (lo + hi), there);
    }
    static double per_cluster(const Library& x, const Library* y = nullptr) {
        const double m = x.linked_n + (y ? y->linked_n : 0);
        return m > 0 ? m / (m + x.partners + (y ? y->partners : 0)) : 1.0;
    }
    // what a molecule that shows the allele adds, by error rate, by kind and level of the read, and by fraction: log of
    // P(it shows the allele) / P(it does not carry the event)
    static constexpr int kFirstRow[kNoiseClasses + 1] = {0, 1, 9, 13, 16, 19, 24, 28, 31, 33, 35, 37};
    std::vector<Row> gain;
    std::vector<Row> gain_bq[2];
    int rate_used[2] = {0, kRateBins - 1};
    void prepare();
    // A byte for every level of every covariate, 44 of them in six words: adding the words of a molecule counts it
    // under all of its levels at once
    static constexpr int kFirstLane[kAxes + 1] = {0, 8, 12, 15, 18, 23, 31, 35, 38, 40, 42, 44};
    using Lanes = std::array<uint64_t, 6>;
    std::vector<Lanes> lanes;
    void count_levels(GroupReader g, double (*n)[kMaxLevels]) const;
    // an artifact of bad reads needs bad reads: how much more often a kind is met where a given share of the molecules
    // is of its bad sort
    double availability[kNoiseClasses][kShares], cell_weight[kLocusCells];
    static int share_bin(double bad, double n) {
        return bad < .5
                   ? 0
                   : std::clamp(kShares - 1 + static_cast<int>(std::ceil(std::log2(bad / n) - 1e-9)), 1, kShares - 1);
    }
    double best_visibility(int k) const { return prefer[k][kClass[k].dir > 0 ? 0 : kLevels[kClass[k].axis] - 1]; }
    void fit_availability(const double (*n)[kShares]);
    std::array<double, 3> regions{};
    std::vector<double> log_region;  // the tumour's mirror images of private events around a stretch, relative to one
                                     // for each private event of the normal
    double regions_seen = 0;
    void fit_regions(double seen, bool learn = true);
    void report(const Tally& t);
    std::vector<double> gone;
    // Of every site and library, how many molecules are at each level of each axis: in one, two or four bytes each, whatever the
    // largest needs. levels_at_: where they begin, and which of the three (the lowest two bits)
    std::vector<uint8_t> levels_;
    std::vector<uint64_t> levels_at_;
    void read_levels(size_t which, double (*n)[kMaxLevels]) const;
    double whole = 1;
    void find_losses();
    void ask_neighbours(
        const std::vector<std::pair<int64_t, size_t>>& at,
        const std::vector<float>& sure);  // gone: by stretch, chance that the normal has lost one of the person's two
                                          // copies; whole: share of the callable genome where it has not

    double relative(const std::array<double, kClasses6>& s, int c) const {
        return s[static_cast<size_t>(c)] * callable / std::max(1.0, bases6[static_cast<size_t>(c)]);
    }
    // of either library, by the share z of the molecules that a chromosome has: how common it is, and the chance of its
    // label and of the other; and for an event on it at fraction g, how common z is then, and the chance of either
    // label on a molecule without the allele, against as much without regard to chromosomes
    double credit(int w, int ax, double k, double r) const {
        return ax < 0 || k <= 0
                   ? 1.0
                   : 1.0 / (1.0 + design[w][ax] * std::max(0.0, 2.0 / (1.0 / k + 1.0 / std::max(1.0, r)) - 1.0));
    }  // what n molecules are worth when real alleles are unevenly spread
    void detection(double hT, double hN, int state, double* out) const;
    void others_silent(double hT, double hN, int state, int w, double* out) const;
    double visibility(int k, int w) const;
    std::vector<uint8_t> like_inherited =
        std::vector<uint8_t>(256 * 256, 0);  // [molecules of the normal][of them with the allele]
    static bool may_be(int k, int n) {  // would an inherited allele show itself on as few or as many molecules as this
                                        // once in a thousand times, or more often? Errors do not come into it
        const double e = 1e-3, x = k, y = n - k,
                     best = (k > 0 ? x * std::log(x / n) : 0.0) + (k < n ? y * std::log(y / n) : 0.0),
                     half = -n * std::log(2.0), all = x * std::log1p(-e) + y * std::log(e);
        return std::max(half, all) - best > std::log(kInherited);
    }
    bool inherited_like(int k, int n) const {
        return n < 256 ? like_inherited[static_cast<size_t>(n * 256 + k)] != 0 : may_be_inherited(k, n, ev->error[ev->has_normal ? 1 : 0]);
    }
    static constexpr int kFine = 97;
    std::array<double, kFine> odd_share{};  // chance that an allele at a share f of the normal's molecules does not
                                            // look inherited: f from 1e-4 to 1, 24 steps per tenfold
    double unclear(double f) const { return read_off(odd_share, f); }
    std::array<double, kFine>
        told_share{};  // chance that at a share f of the normal's molecules it is clear that the allele is not
                       // inherited: neither does it look so, nor would an inherited one be missed that often
    static double read_off(const std::array<double, kFine>& v, double f) {
        const double x = std::clamp((std::log10(std::max(f, 1e-9)) + 4) * 24, 0.0, kFine - 1.0);
        const size_t i = std::min<size_t>(static_cast<size_t>(x), kFine - 2);
        return v[i] + (x - static_cast<double>(i)) * (v[i + 1] - v[i]);
    }
    double told(double f) const { return read_off(told_share, f); }
    void tell_inherited();
    void setup();
    double others(int w, int cls, uint32_t code) const;
    void fit_rates(bool first);
    void rate_sites();
    void lay_out();
    std::array<double, 32> context_factors(const Site& s, int base, int w) const;
    // How often each molecule of a site is misread as the alternative. What errs is the person's own base: where the normal
    // carries another one than the reference, a molecule has that one with the chance of its share
    struct Misread {
        const ErrorRates* rates;
        size_t n = 1, change[2] = {0, 0};
        double share[2] = {1, 0};
        std::array<double, 32> factor[2];
        double rate(uint32_t group, size_t at, size_t k) const { return std::min(max_rate(), rates->rate[group][change[k]] * factor[k][at]); }
        double operator()(uint32_t group, size_t at) const { return n == 1 ? rate(group, at, 0) : share[0] * rate(group, at, 0) + share[1] * rate(group, at, 1); }
        double steady(uint32_t group, size_t at, size_t end) const {
            double sum = 0;
            for (size_t k = 0; k < n; ++k) sum += share[k] * std::min(rate(group, at, k), rates->steady[change[k]][end] * factor[k][at]);
            return sum;
        }
    };
    Misread misread(const Site& s, int w) const;
    void expected_nulls();
    int largest_need() const;
    double null_mass(const Null& c, double a, double e, int most) const;
    double expected_errors(int kind, double a, double e) const;
    void explain(const Site& s, const std::array<Library, 2>& L, Work& w) const;
    void explain_wide(const Site& s, const std::array<Library, 2>& L, Work& w) const;
    void explain_body(const Site& s, const std::array<Library, 2>& L, Work& w) const;
    void tally(const Site& s, const std::array<Library, 2>& L, const Work& w, double weight, Posterior& q,
               Tally& t) const;
    static constexpr int kTurns = 4;
    std::vector<uint8_t> alive;
    std::vector<Tally> said;
    std::vector<Work> scratch;
    template <class Index> Tally site_sum(size_t n, const Index& index);
    Tally visit_in_turn(int round);
    Tally visit();
    void maximise(const Tally& t, int iteration);
    void fit_germline(const Tally& t, bool looked = true);
    void fit_mosaic(const Tally& t);
    void fit_shapes();
};

// probability that an event at each fraction makes a candidate of its site, through either library (or the one that
// carries it)
inline void NoiseField::detection(double hT, double hN, int state, double* out) const {
    for (int g = 0; g < kGrid; ++g) {
        double q[2][kDepthBins], s = 0;
        for (size_t d = 0; d < kDepthBins; ++d)
            for (size_t w = 0; w < 2; ++w)
                if (margin[w][d] > 0) q[w][d] = fewer(cell_depth[d] * kF[g] * (w ? hN : hT), ev->need[w][d]);
        if (state != kBoth) {
            const int w = state == kNormalOnly;
            for (int d = 0; d < kDepthBins; ++d)
                if (margin[w][d] > 0) s += margin[w][d] * q[w][d];
        } else
            for (const DepthCell& c : depth_cells) s += c.positions * q[0][c.t] * q[1][c.n];
        out[g] = std::clamp(1.0 - s / positions, 1e-9, 1.0);
    }
}
// probability that a molecule of library w showing the event sits at a site that is no candidate: the others that show
// it are too few
inline void NoiseField::others_silent(double hT, double hN, int state, int w, double* out) const {
    for (int g = 0; g < kGrid; ++g) {
        double q[2][kDepthBins], a = 0, b = 0;
        for (size_t d = 0; d < kDepthBins; ++d) {
            if (margin[0][d] + margin[1][d] <= 0) continue;
            q[0][d] = state == kNormalOnly
                          ? 1.0
                          : fewer(std::max(0.0, cell_depth[d] - (w == 0)) * kF[g] * hT, ev->need[0][d] - (w == 0));
            q[1][d] = state == kTumourOnly
                          ? 1.0
                          : fewer(std::max(0.0, cell_depth[d] - (w == 1)) * kF[g] * hN, ev->need[1][d] - (w == 1));
        }
        for (const DepthCell& c : depth_cells) {
            const double x = c.positions * cell_depth[w ? c.n : c.t];
            b += x;
            a += x * q[0][c.t] * q[1][c.n];
        }
        out[g] = b > 0 ? a / b : 0;
    }
}

// share of a library's molecules, credible ones only, in which an artifact of class k at fraction 1 would show
inline double NoiseField::visibility(int k, int w) const {
    if (!k) return credible_share[w];
    double h = 0;
    const int ax = kClass[k].axis;
    for (int x = 0; x < kLevels[ax]; ++x)
        h += level_share[w][ax][x] * (k >= 8 ? .5 * (prefer[k][0] + prefer[k][1]) : pref_at(w, k, x));
    return h;
}
// Events per base at every fraction, from those seen there (n: with what is expected beforehand, prior_weight() or so many
// events in all) and the bases in which one would be seen. What cannot be seen was not found absent: it is as common as
// the events at the other fractions make it. So, with one event known beforehand, and for the total L of all rates,
//     rate[g] = n[g] / (room[g] + (weight - 1) / L),   L = sum of rate[g].
// Where everything can be seen this is L = (seen + 1) / room, shared out by n; where nothing can, L times the spectrum
// expected beforehand. The right side is concave in L and steeper than it at zero: there is one such L, found from above
inline void NoiseField::share_out(const Spectrum& n, double weight, const Spectrum& room, Spectrum& rate) {
    double L = 0;
    for (size_t g = 0; g < kGrid; ++g) L += n[g] / room[g];
    for (int it = 0; it < 100; ++it) {
        double sum = 0, slope = 0;
        for (size_t g = 0; g < kGrid; ++g) {
            const double all = room[g] + (weight - 1) / L, r = n[g] / all;
            sum += r;
            slope += r / all * (weight - 1) / (L * L);
        }
        const double step = (L - sum) / (1 - slope);
        L -= step;
        if (step < 1e-12 * L) break;
    }
    for (size_t g = 0; g < kGrid; ++g) rate[g] = std::max(1e-300, n[g] / (room[g] + (weight - 1) / L));
}
inline void NoiseField::setup() {
    for (int g = 0; g < kGrid; ++g)
        width[static_cast<size_t>(g)] =
            (g + 1 < kGrid ? .5 * (kF[g] + kF[g + 1]) : 1.0) - (g ? .5 * (kF[g] + kF[g - 1]) : 0.0);
    const auto beta_on_grid = [&](double a, double b) {
        Spectrum w{};
        double top = -1e300, s = 0;
        for (int g = 0; g < kGrid; ++g)
            top = std::max(top, w[static_cast<size_t>(g)] = (a - 1) * std::log(kF[g]) + (b - 1) * std::log1p(-kF[g]));
        for (int g = 0; g < kGrid; ++g)
            s += w[static_cast<size_t>(g)] =
                std::exp(w[static_cast<size_t>(g)] - top) * std::max(1e-6, width[static_cast<size_t>(g)]);
        for (double& x : w) x /= s;
        return w;
    };
    prior = beta_on_grid(.5, .5);
    const Spectrum hom = beta_on_grid(40, 1.2);
    for (int g = 0; g < kGrid; ++g)
        log_hom_f[static_cast<size_t>(g)] = std::log(std::max(1e-300, hom[static_cast<size_t>(g)]));
    for (int d = 0; d < kDepthBins; ++d) {
        cell_depth[d] = bin_depth(d);
        margin[0][d] = margin[1][d] = 0;
    }
    positions = 0;
    depth_cells.clear();
    for (int i = 0; i < kDepthBins; ++i)
        for (int j = 0; j < kDepthBins; ++j) {
            const double m = ev->depth[static_cast<size_t>(i * kDepthBins + j)];
            if (m <= 0) continue;
            margin[0][i] += m;
            margin[1][j] += m;
            positions += m;
            depth_cells.push_back({i, j, m});
        }
    positions = std::max(1.0, positions);
    // The usual depth of a library is the one that half of its molecules see. Not half of the places: most of an exome
    // read without the list of its targets is hardly covered. A fraction of less than one molecule in the usual depth of
    // the normal is none that its private events are told at
    for (int w = 0; w < (ev->has_normal ? 2 : 1); ++w) {
        double below = 0, all = 0;
        for (int d = 0; d < kDepthBins; ++d) all += margin[w][d] * cell_depth[d];
        int d = 0;
        while (d + 1 < kDepthBins && (below += margin[w][d] * cell_depth[d]) < .5 * all) ++d;
        (w ? typical : usual_tumour) = std::max(1.0, cell_depth[d]);
        molecules_at[w] = std::max(1.0, all);
        if (w)
            while (lowest + 1 < static_cast<size_t>(kHalf) && kF[lowest] * cell_depth[d] < 1) ++lowest;
    }
    if (!ev->has_normal) {
        typical = usual_tumour;
        molecules_at[1] = 0.0;
        whole = 1.0;
        for (const Site& s : ev->sites)
            if (s.k[0] + s.r[0] >= 12 && s.copy == 0 && !s.in_pon) list.add(place_of(s), as_inherited(s), lost_copy(s), s.pop_af >= 0.f);
        list.settle();
    }
    // The tumour's prior has no lowest fraction: a rare allele that the usual depth cannot show, a deeper place can.
    // How much each fraction is seen of comes from all depths, by detection()
    prior_n = prior;
    {
        double b = 0;
        for (size_t g = 0; g < kGrid; ++g) {
            if (g < lowest) prior_n[g] = 0;
            b += prior_n[g];
        }
        for (size_t g = 0; g < kGrid; ++g) prior_n[g] /= b;
    }
    tell_inherited();
    tell_copies();
    if (ev->has_normal) {
        find_kin();
        find_reach();
        find_missed();
    } else {
        kin = {1.0, 0, 0, 0, 0, 0, 0, 0};
        find_reach();
    }
    // design effect: composition evidence is worth 1 / (1 + rho H) of its face value, H the harmonic mean of the
    // molecules with and without the allele
    for (int ax = 0; ax < kAxes; ++ax) {
        const auto& t = ev->het_excess[0][ax];
        const auto& n = ev->het_excess[1][ax];
        const double x = 200;
        design[1][ax] = std::max(0.0, n[0] / (n[1] + x));
        design[0][ax] = std::max(0.0, (t[0] + x * design[1][ax]) / (t[1] + x));
    }
    // composition of the sequenced bases
    for (int w = 0; w < 2; ++w) {
        double all = 0, good = 0;
        const auto& t = ev->lib[w];
        for (size_t i = 0; i < ev->code.size(); ++i) {
            const double x = t.count[i][0] + t.count[i][1] + t.count[i][2] + t.count[i][3];
            all += x;
            if (level(ev->code[i], kBaseQ) < ev->believed[static_cast<size_t>(w)]) continue;
            good += x;
            for (int ax = 0; ax < kAxes; ++ax) level_share[w][ax][level(ev->code[i], ax)] += x;
        }
        all = std::max(1.0, all);
        credible_share[w] = good / all;
        for (auto& a : level_share[w])
            for (double& x : a) x /= all;
        double s_bq = 0, upper_bq = 0;
        for (int j = 0; j < kLevels[kBaseQ]; ++j) s_bq += level_share[w][kBaseQ][j];
        for (int j = kLevels[kBaseQ] - 1; j >= 0; --j) {
            const double y = s_bq > 0 ? std::max(static_cast<double>(j), (kLevels[kBaseQ] - 1) * (1.0 - upper_bq))
                                      : static_cast<double>(j);
            bq_pos[w][j] = y;
            if (s_bq > 0) upper_bq += level_share[w][kBaseQ][j] / s_bq;
        }
        for (int j = kLevels[kBaseQ]; j < kMaxLevels; ++j) bq_pos[w][j] = static_cast<double>(j);
    }
    {
        double gc = 0, at = 0;
        for (const auto& c : ev->lib[0].count) {
            at += c[0] + c[3];
            gc += c[1] + c[2];
        }
        const double f = gc / std::max(1.0, gc + at);
        for (size_t c = 0; c < kClasses6; ++c) bases6[c] = (c < 3 ? f : 1 - f) * callable;
    }
    // starting point: ten somatic events in the sample; one artifact in both libraries, one in either alone, of any
    // kind; one private event per 10 Mb
    detection(credible_share[0], 0, kTumourOnly, detect_s[0]);
    detection(0, credible_share[1], kNormalOnly, detect_s[1]);
    detection(credible_share[0], credible_share[1], kBoth, detect_m);
    for (size_t g = 0; g < kGrid; ++g)
        neutral[g] =
            width[g] /
            (kF[g] * kF[g]);  // variants that arise while cells multiply: as many are above a fraction f as 1 / f
    fit_mosaic(Tally{});
    double shown = 0;
    for (size_t g = 0; g < kGrid; ++g) shown += prior[g] * detect_s[0][g];
    for (size_t g = 0; g < kGrid; ++g) {
        count[g] = 10 * prior[g];
        somatic[g] = count[g] / (callable * shown);
        mirror[g] = ev->has_normal ? std::max(1e-300, prior[g] / ((callable + kPrivateBases) * std::max(1e-12, detect_s[1][g]))) : 0.0;
        for (auto& a : artifact)
            for (auto& b : a) b[g] = prior[g] / (kNoiseClasses * callable * std::max(detect_s[0][g], 1e-3));
    }
    {
        double room = 0;
        for (size_t g = 0; g < kGrid; ++g)
            room += neutral[g] * (ev->has_normal
                                      ? (callable * unclear(kF[g]) + kPrivateBases) * std::max(1e-12, detect_s[1][g])
                                      : callable * std::max(1e-3, detect_s[0][g]));
        for (size_t g = 0; g < kGrid; ++g) {
            young[g] = neutral[g] / std::max(1e-30, room);
            private_n[g] = (ev->has_normal ? prior_n[g] / ((callable + kPrivateBases) * std::max(1e-12, detect_s[1][g])) : 0.0) + young[g];
        }
    }
    fit_germline(Tally{}, false);
    double b = 0;
    for (double x : bases6) b += x;
    for (size_t c = 0; c < kClasses6; ++c) {
        spec_s[c] = spec_n[c] = spec_m[c] = bases6[c] / b;
        for (auto& s : spec_a)
            for (auto& k : s) k[c] = bases6[c] / b;
    }
    for (PlaceLaw& p : places) {
        p.repeat.fill(1);
        p.mapping.fill(1);
        p.copy.fill(1);
    }
    ratio.fill(1);
    std::fill(&availability[0][0], &availability[0][0] + kNoiseClasses * kShares, 1.0);
    std::fill(cell_weight, cell_weight + kLocusCells, 1.0);
    // artifacts are first thought to fade evenly from the worst kind of read to the best
    for (int k = 0; k < kNoiseClasses; ++k)
        for (int l = 0; l < kMaxLevels; ++l) {
            const int n = k ? kLevels[kClass[k].axis] : 1, good = kClass[k].dir > 0 ? n - 1 - l : l;
            prefer[k][l] = k && l < n ? std::pow(kContrast, static_cast<double>(good) / (n - 1)) : 1.0;
            if (k == 1 && l == kMaxLevels - 1) {
                for (int w = 0; w < 2; ++w)
                    for (int j = 0; j < kMaxLevels; ++j) {
                        const double y = bq_pos[w][j];
                        const int i0 = std::min(kLevels[kBaseQ] - 2, std::max(0, static_cast<int>(std::floor(y))));
                        const double a = std::clamp(y - i0, 0.0, 1.0);
                        prefer_bq[w][j] = j < kLevels[kBaseQ]
                            ? std::exp((1.0 - a) * std::log(std::max(1e-12, prefer[1][i0])) + a * std::log(std::max(1e-12, prefer[1][i0 + 1])))
                            : prefer[1][j];
                    }
            }
        }
    lay_out();
    std::fill(shape, shape + kErrorKinds, 1.0);
    std::fill(even, even + 3, .5);
    fit_rates(true);
    expected_nulls();
}
// what every site of the evidence needs before it can be judged
inline void NoiseField::lay_out() {
    lanes.assign(ev->code.size(), Lanes{});
    for (size_t i = 0; i < ev->code.size(); ++i)
        for (int ax = 0; ax < kAxes; ++ax) {
            const int l = kFirstLane[ax] + level(ev->code[i], ax);
            lanes[i][static_cast<size_t>(l / 8)] |= uint64_t{1} << (l % 8 * 8);
        }
    // per site: background share of molecules that carry a linked event
    lib.assign(ev->sites.size(), {});
    levels_at_.assign(2 * ev->sites.size() + 1, 0);
    NOISE_OMP(omp parallel for schedule(static) num_threads(nt))
    for (size_t i = 0; i < 2 * ev->sites.size(); ++i) {
        const Site& s = ev->sites[i / 2];
        uint64_t all = 0;
        for (GroupReader g(ev->groups[static_cast<size_t>(s.part)], s.at[i % 2]); g.next();) all += g.n;
        levels_at_[i] = all < 1 << 8 ? 0 : all < 1 << 16 ? 1 : 2;
    }
    uint64_t end = 0;
    for (uint64_t& x : levels_at_) {
        const uint64_t bytes = static_cast<uint64_t>(kFirstLane[kAxes]) << x;
        x |= end;
        end += bytes;
    }
    levels_.resize(end);
    NOISE_OMP(omp parallel for schedule(static) num_threads(nt))
    for (size_t i = 0; i < 2 * ev->sites.size(); ++i) {
        const Site& s = ev->sites[i / 2];
        double n[kAxes][kMaxLevels] = {};
        count_levels(GroupReader(ev->groups[static_cast<size_t>(s.part)], s.at[i % 2]), n);
        const uint64_t at = levels_at_[i] & ~uint64_t{3}, wide = levels_at_[i] & 3;
        for (int ax = 0; ax < kAxes; ++ax)
            for (int l = 0; l < kLevels[ax]; ++l) {
                const auto x = static_cast<uint32_t>(n[ax][l]);
                for (uint64_t b = 0; b < uint64_t{1} << wide; ++b) levels_[at + (static_cast<uint64_t>(kFirstLane[ax] + l) << wide) + b] = static_cast<uint8_t>(x >> (8 * b));
            }
    }
    post.assign(ev->sites.size(), Posterior{});
    double lk = 0, all = 0;
    Partners usual{};
    for (size_t i = 0; i < ev->sites.size(); ++i)
        for (int w = 0; w < 2; ++w) {
            Library& L = lib[i][static_cast<size_t>(w)];
            const Site& s = ev->sites[i];
            GroupReader g(ev->groups[static_cast<size_t>(s.part)], s.at[w]);
            Partners by{};
            while (g.next())
                if (const int z = level(ev->code[g.code], kLinked); z > 0) {
                    if (g.alt) {
                        L.linked_n += static_cast<int>(g.n);
                        L.partners += static_cast<int>(g.n) * z;
                    } else
                        by[static_cast<size_t>(std::min<int>(z, kPartners) - 1)] += static_cast<float>(g.n);
                }
            double r = 0;
            for (size_t z = 0; z < kPartners; ++z) {
                r += by[z];
                usual[z] += by[z];
            }
            L.linked_bg = r;
            lk += r;
            all += s.r[w];
        }
    if (linked_share <= 0) linked_share = (lk + 1) / (all + 100);
    const int64_t n_sites_lay = static_cast<int64_t>(ev->sites.size());
    const int sl = ev->has_normal ? 1 : 0;
    NOISE_OMP(omp parallel for schedule(static) num_threads(nt))
    for (int64_t idx = 0; idx < n_sites_lay; ++idx) {
        const size_t i = static_cast<size_t>(idx);
        const Site& s = ev->sites[i];
        post[i].p[kError] = 1;
        for (int w = 0; w < 2; ++w) {
            Library& L = lib[i][static_cast<size_t>(w)];
            if (L.linked_n) {
                Partners by{};
                GroupReader g(ev->groups[static_cast<size_t>(s.part)], s.at[w]);
                while (g.next())
                    if (!g.alt)
                        if (const int z = level(ev->code[g.code], kLinked); z > 0)
                            by[static_cast<size_t>(std::min<int>(z, kPartners) - 1)] += static_cast<float>(g.n);
                L.unlike = L.linked_n * tilted(by, usual, static_cast<double>(L.partners) / L.linked_n);
            } else {
                L.unlike = 0;
            }
            L.linked_bg = std::clamp(
                (L.linked_bg + prior_weight() * linked_share) / (s.r[w] + prior_weight()), 1e-4, .95);
        }
        const int n = s.k[sl] + s.r[sl];
        if (n > 0)
            lib[i][static_cast<size_t>(sl)].stacked =
                log_copies(s.k[sl], n) - log_ways[static_cast<size_t>(depth_bin(static_cast<uint32_t>(n)))];
    }
}

// how much more often than average molecules err at a site, by strand and orientation
inline int factor_at(uint32_t code) {
    return strand_orient(code) + 4 * level(code, kBaseQ);
}
inline std::array<double, 32> NoiseField::context_factors(const Site& s, int base, int w) const {  // by factor_at
    std::array<double, 32> f;
    for (int q = 0; q < 8; ++q)
        for (int so = 0; so < 4; ++so) {
            const bool ori = so & 1, rev = so >> 1;
            f[static_cast<size_t>(so + 4 * q)] = rates[w].context_factor(s, base, rev, ori == rev, q);
        }
    return f;
}
inline NoiseField::Misread NoiseField::misread(const Site& s, int w) const {
    Misread m;
    m.rates = &rates[w];
    m.change[0] = static_cast<size_t>(substitution(s.ref, s.alt));
    m.factor[0] = context_factors(s, s.ref, w);
    if (s.other != Site::kNoOther && s.o[w] > 0) {
        m.n = 2;
        m.share[1] = std::min(1., static_cast<double>(s.o[w]) / s.r[w]);
        m.share[0] = 1 - m.share[1];
        m.change[1] = static_cast<size_t>(substitution(s.other, s.alt));
        m.factor[1] = context_factors(s, s.other, w);
    }
    return m;
}
// what the rates say of the sites: errors expected among their molecules, and how likely the ones with the alternative
// are to have erred
inline void NoiseField::rate_sites() {
    const RateScale& scale = rate_scale();
    int lowest = kRateBins - 1, highest = 0;
    const int64_t n = static_cast<int64_t>(ev->sites.size());
    NOISE_OMP(omp parallel for schedule(static) num_threads(nt) reduction(min : lowest) reduction(max : highest))
    for (int64_t i = 0; i < n; ++i) {
        const size_t at = static_cast<size_t>(i);
        const Site& s = ev->sites[at];
        for (int w = 0; w < 2; ++w) {
            const Misread misread_ = misread(s, w);
            Library& L = lib[at][static_cast<size_t>(w)];
            L.sum_log = L.expect = L.steady = L.even = 0;
            GroupReader g(ev->groups[static_cast<size_t>(s.part)], s.at[w]);
            while (g.next()) {
                const uint32_t code = ev->code[g.code];
                const auto x = static_cast<size_t>(factor_at(code));
                const double r = misread_(g.code, x), c = misread_.steady(g.code, x, static_cast<size_t>(strand_orient(code)));
                L.expect += r * g.n;
                L.steady += c * g.n;
                if (g.alt) L.even += c / r * g.n;
                if (g.alt) {
                    const int b = rate_bin(r);
                    lowest = std::min(lowest, b);
                    highest = std::max(highest, b);
                    L.sum_log += g.n * scale.log_rate[b];
                }
            }
        }
    }
    rate_used[0] = std::min(lowest, highest);
    rate_used[1] = highest;
}
inline void NoiseField::read_levels(size_t which, double (*n)[kMaxLevels]) const {
    const uint8_t* p = levels_.data() + (levels_at_[which] & ~uint64_t{3});
    const auto read = [&](auto one) {
        for (int ax = 0; ax < kAxes; ++ax)
            for (int l = 0; l < kMaxLevels; ++l) {
                if (l < kLevels[ax]) std::memcpy(&one, p + static_cast<size_t>(kFirstLane[ax] + l) * sizeof(one), sizeof(one));
                n[ax][l] = l < kLevels[ax] ? static_cast<double>(one) : 0;
            }
    };
    const auto wide = levels_at_[which] & 3;
    wide == 0 ? read(uint8_t{}) : wide == 1 ? read(uint16_t{}) : read(uint32_t{});
}
inline void NoiseField::count_levels(GroupReader g, double (*n)[kMaxLevels]) const {
    uint32_t count[8 * std::tuple_size_v<Lanes>] = {};
    Lanes sum{};
    uint32_t room = 255;
    const auto empty = [&] {
        for (int l = 0; l < kFirstLane[kAxes]; ++l)
            count[l] += static_cast<uint32_t>(sum[static_cast<size_t>(l / 8)] >> (l % 8 * 8)) & 255u;
        sum = Lanes{};
        room = 255;
    };
    while (g.next()) {
        uint32_t left = g.n;
        if (left >= 256u) {
            const uint32_t bulk = left & ~255u;
            const uint32_t c = ev->code[g.code];
            for (int ax = 0; ax < kAxes; ++ax) count[kFirstLane[ax] + level(c, ax)] += bulk;
            left &= 255u;
        }
        if (left > 0) {
            if (left > room) empty();
            const Lanes& x = lanes[g.code];
            for (size_t i = 0; i < x.size(); ++i) sum[i] += x[i] * left;
            room -= left;
        }
    }
    empty();
    for (int ax = 0; ax < kAxes; ++ax)
        for (int l = 0; l < kMaxLevels; ++l) n[ax][l] = l < kLevels[ax] ? count[kFirstLane[ax] + l] : 0;
}

inline double NoiseField::others(int w, int cls, uint32_t code) const {
    const auto at = [&](int k, int l) {
        return not_errors[w][static_cast<size_t>((cls * (kNoiseClasses + 1) + k) * kMaxLevels + l)];
    };
    double sum = at(kNoiseClasses, 0) + at(0, 0);
    for (int k = 1; k < kNoiseClasses; ++k) sum += at(k, level(code, kClass[k].axis));
    return sum;
}
// error rates from molecules that err alone, each counted for the share the error process deserves, and from candidate
// sites explained as errors
inline void NoiseField::fit_rates(bool first) {
    NOISE_OMP(omp parallel for schedule(static, 1) num_threads(std::min(2, nt)))
    for (int w = 0; w < 2; ++w) {
        const LibraryTables& t = ev->lib[w];
        std::vector<std::array<double, 16>> count = t.count;
        std::vector<double> ce = t.ctx_errors;
        // what artifacts and real variants explain of the lone errors is no error of the error process; the tables by
        // context, which know only the base quality, lose the same share at each quality
        if (!first) {
            double all[24][8] = {}, left[24][8] = {};
            for (size_t i = 0; i < ev->code.size(); ++i) {
                const uint32_t code = ev->code[i];
                for (int s = 0; s < 12; ++s) {
                    double& e = count[i][static_cast<size_t>(4 + s)];
                    if (e <= 0) continue;
                    const int r = s / 3, a = s % 3 + (s % 3 >= r), c = pyrimidine_class(r, a);
                    const double own =
                        std::min(max_rate(), static_cast<double>(rates[w].rate[i][static_cast<size_t>(s)]));
                    const int row = second_read(code) * 12 + s, q = level(code, kBaseQ);
                    all[row][q] += e;
                    e *= own / (own + others(w, c, code));
                    left[row][q] += e;
                }
            }
            for (size_t row = 0; row < 24; ++row)
                for (size_t q = 0; q < 8; ++q)
                    if (all[row][q] > 0)
                        for (size_t c = 0; c < kContexts; ++c)
                            ce[(row * kContexts + c) * 8 + q] *= left[row][q] / all[row][q];
        }
        for (size_t i = 0; i < ev->sites.size(); ++i) {
            const Site& s = ev->sites[i];
            const double p = static_cast<double>(post[i].p[kError]);
            if (post[i].p[kError] < 1e-4 || s.other != Site::kNoOther) continue;
            if (first) {
                const int dn = s.k[1] + s.r[1] + s.o[1], d = s.k[w] + s.r[w] + s.o[w];
                if (looks_inherited(s.k[1], dn, ev->error[1]) || (s.k[w] >= lone_share() * d && s.k[w] >= 3)) continue;
            }  // before any fit: not what looks like an event
            GroupReader g(ev->groups[static_cast<size_t>(s.part)], s.at[w]);
            const int forward = substitution(s.ref, s.alt), reverse = substitution(3 - s.ref, 3 - s.alt);
            while (g.next_alt()) {
                const uint32_t code = ev->code[g.code];
                const bool rev = level(code, kStrand);
                const double x = p * g.n;
                count[g.code][static_cast<size_t>(4 + forward)] += x;
                ce[(static_cast<size_t>(second_read(code) * 12 + (rev ? reverse : forward)) * kContexts +
                    static_cast<size_t>(s.ctx[rev])) *
                       8 +
                   static_cast<size_t>(level(code, kBaseQ))] += x;
            }
        }
        rates[w].fit(ev->code, count, t.ctx_bases, ce);
    }
    rate_sites();
    for (int w = 0; w < 2; ++w) {
        auto& v = lone[w];
        const LibraryTables& t = ev->lib[w];
        v.clear();
        double bases = 0, mean = 0, want = 0;
        for (size_t i = 0; i < ev->code.size(); ++i)
            for (int s = 0; s < 12; ++s) {
                const double b = t.count[i][static_cast<size_t>(s / 3)], e = t.count[i][static_cast<size_t>(4 + s)];
                if (b <= 0 && e <= 0) continue;
                const int r = s / 3, a = s % 3 + (s % 3 >= r);
                v.push_back({pyrimidine_class(r, a), ev->code[i], e, b,
                             std::min(max_rate(), static_cast<double>(rates[w].rate[i][static_cast<size_t>(s)]))});
                bases += b;
            }
        for (int d = 0; d < kDepthBins; ++d) mean += margin[w][d] * cell_depth[d] / positions;
        for (double x : bases6) want += x * mean;
        lone_scale[w] = want / std::max(1.0, bases);
    }
}

// error sites to expect: rate cells of the callable genome (24 per context group), three alternative alleles per
// position
inline void NoiseField::tell_inherited() {
    for (int n = 1; n < 256; ++n)
        for (int k = 1; k <= n; ++k)
            like_inherited[static_cast<size_t>(n * 256 + k)] = may_be_inherited(k, n, ev->error[ev->has_normal ? 1 : 0]);
    for (int n = 0; n < 256; ++n)
        for (size_t g = 0; g < kGrid; ++g) {
            double odd = 0, p = kF[g], term = std::exp(n * std::log1p(-p));
            const bool turn = p > .5;
            if (turn) {
                p = 1 - p;
                term = std::exp(n * std::log1p(-p));
            }  // from the end that has the larger term
            for (int j = 0; j <= n; term *= p / (1 - p) * (n - j) / (j + 1), ++j)
                if (!inherited_like(turn ? n - j : j, n)) odd += term;
            unlike[static_cast<size_t>(n)][g] = std::clamp(odd, 0.0, 1.0);
        }
    odd_share.fill(ev->has_normal ? 0.0 : 1.0);
    told_share.fill(ev->has_normal ? 0.0 : 1.0);
    if (ev->has_normal)
    for (int d = 0; d < kDepthBins; ++d) {
        if (margin[1][d] <= 0) continue;
        const int n = static_cast<int>(std::lround(cell_depth[d]));
        for (int i = 0; i < kFine; ++i) {
            const double f = std::min(.9999, std::pow(10.0, -4 + i / 24.0)), odds = f / (1 - f);
            const int mode = static_cast<int>(n * f);
            const double top = std::exp(gamma_log(n + 1.0) - gamma_log(mode + 1.0) - gamma_log(n - mode + 1.0) +
                                        mode * std::log(f) + (n - mode) * std::log1p(-f));
            double like = 0, maybe = 0, p = top;
            for (int k = mode; k <= n && p > 1e-15; p *= odds * (n - k) / (k + 1), ++k) {
                like += p * inherited_like(k, n);
                maybe += p * (inherited_like(k, n) || may_be(k, n));
            }
            p = top;
            for (int k = mode; k > 0 && p > 1e-15;) {
                p *= k / (odds * (n - k + 1));
                --k;
                like += p * inherited_like(k, n);
                maybe += p * (inherited_like(k, n) || may_be(k, n));
            }
            odd_share[static_cast<size_t>(i)] += margin[1][d] / positions * std::clamp(1 - like, 0.0, 1.0);
            told_share[static_cast<size_t>(i)] += margin[1][d] / positions * std::clamp(1 - maybe, 0.0, 1.0);
        }
    }
}
// how evenly the normal shows the two alleles of a person: seen holds the sites that look inherited, by share; those
// that do not are made up for, by depth
inline void NoiseField::fit_uneven(Spectrum seen) {
    const auto log_odds = [](double f) {
        return f <= 0 ? -1e9 : f >= 1 ? 1e9 : std::log(f / (1 - f));
    };
    const auto cells = [&](double low, double high) {
        Spectrum w{};
        for (size_t g = 0; g < kGrid; ++g) {
            const double a = log_odds(g ? .5 * (kF[g - 1] + kF[g]) : 0),
                         b = log_odds(g + 1 < kGrid ? .5 * (kF[g] + kF[g + 1]) : 1);
            w[g] = std::max(1e-300, ((a < 0 ? low * (std::exp(std::min(b, 0.0) / low) - std::exp(a / low)) : 0) +
                                     (b > 0 ? high * (std::exp(-std::max(a, 0.0) / high) - std::exp(-b / high)) : 0)) /
                                        (low + high));
        }
        return w;
    };
    const Spectrum usual = cells(.1, .1), now = cells(uneven[0], uneven[1]);
    for (size_t n = 0; n < 256; ++n)
        if (het_depth[n] > 0) {
            double like = 0;
            for (size_t g = 0; g < kGrid; ++g) like += now[g] * (1 - unlike[n][g]);
            if (like > 1e-6)
                for (size_t g = 0; g < kGrid; ++g) seen[g] += het_depth[n] * now[g] * unlike[n][g] / like;
        }
    for (size_t g = 0; g < kGrid; ++g) seen[g] += prior_weight() * usual[g];
    for (int turn = 0; turn < 3; ++turn)
        for (int side = 0; side < 2; ++side)
            uneven[side] = std::exp(golden_max(
                [&](double x) {
                    const double s = std::exp(x);
                    const Spectrum w = cells(side ? uneven[0] : s, side ? s : uneven[1]);
                    double sum = 0;
                    for (size_t g = 0; g < kGrid; ++g) sum += seen[g] * std::log(w[g]);
                    return sum;
                },
                std::log(.005), std::log(3.0), 24));
    het_n = cells(uneven[0], uneven[1]);
    like_het = like_hom = 0;
    const int ml = ev->has_normal ? 1 : 0;
    for (int d = 0; d < kDepthBins; ++d)
        if (margin[ml][d] > 0) {
            const size_t n = static_cast<size_t>(std::min(255L, std::lround(cell_depth[d])));
            for (size_t g = 0; g < kGrid; ++g) like_het += margin[ml][d] / positions * het_n[g] * (1 - unlike[n][g]);
            like_hom += margin[ml][d] / positions * (n > 0);
        }
}
// the law of an allele's molecules among stacked copies, from the depths that the normal's molecules see: every
// callable position is one place where two copies share the molecules
inline void NoiseField::tell_copies() {
    one_copy.assign(kMostMolecules, 0.0);
    const int sl_cp = ev->has_normal ? 1 : 0;
    for (int d = 0; d < kDepthBins; ++d) {
        if (margin[sl_cp][d] <= 0) continue;
        const double m = .5 * cell_depth[d], share = margin[sl_cp][d] * cell_depth[d] / std::max(1.0, molecules_at[sl_cp]),
                     reach = 8 * std::sqrt(m) + 8;
        const int lo = std::max(0, static_cast<int>(m - reach)),
                  hi = std::min(kMostMolecules - 1, static_cast<int>(m + reach));
        for (int k = lo; k <= hi; ++k)
            one_copy[static_cast<size_t>(k)] += share * std::exp(k * std::log(m) - m - gamma_log(k + 1.0));
    }
    none_of_copy = std::exp(-.5 * typical);
    double all = 0;
    for (double x : one_copy) all += x;
    double sum = 0;
    const double inv_all = 1.0 / std::max(1e-300, all);
    for (double& x : one_copy) x = sum += x * inv_all;
    for (int d = 0; d < kDepthBins; ++d) {
        const int n = std::max(1, static_cast<int>(std::lround(cell_depth[d])));
        double ways = 0;
        for (int k = 0; k <= n; ++k)
            ways += std::exp(log_copies(k, n) + gamma_log(n + 1.0) - gamma_log(k + 1.0) - gamma_log(n - k + 1.0));
        log_ways[static_cast<size_t>(d)] = std::log(std::max(1e-300, ways));
    }
    stack_room.fill(0);
    for (const DepthCell& c : depth_cells) {
        const Level l = stack_of(cell_depth[c.t], ev->has_normal ? cell_depth[c.n] : cell_depth[c.t]);
        stack_room[l.from] += l.low * c.positions;
        stack_room[l.from + 1] += l.high * c.positions;
    }
    stacked.fill(kInherited);
    stacked[0] = 0;
}
// log of the chance of just these k of n molecules, before it is divided by the sum over k: rare alleles are more
// common, as one over the number of copies that have them, and both alleles have a copy at least
inline double NoiseField::log_copies(int k, int n) const {
    const auto at_most = [&](int m) {
        return std::max(1e-300, m < kMostMolecules ? one_copy[static_cast<size_t>(m)] : 1.0);
    };
    const int r = n - k;
    const double w = k && r ? (1.0 / k + 1.0 / r) * at_most(k) * at_most(r) : none_of_copy * at_most(n);
    return std::log(w) - gamma_log(n + 1.0) + gamma_log(k + 1.0) + gamma_log(r + 1.0);
}
inline void NoiseField::fit_contexts(const ByChannel& somatic_seen, const ByChannel& inherited,
                                     const ByChannel& artifacts, const ByChannel& of_tumour) {
    constexpr size_t n = ErrorRates::kNeighbours;
    using Factor = std::array<double, n>;
    for (size_t first = 0; first < static_cast<size_t>(kChannels); first += n) {
        Factor share, flat;
        flat.fill(1);
        double all = 0;
        for (size_t j = 0; j < n; ++j) all += share[j] = room[0][first + j] + room[1][first + j] + 1e-3;
        for (double& x : share) x /= all;  // of the positions of this class
        const auto even_out = [&](Factor f) {
            double s = 0;
            for (size_t j = 0; j < n; ++j) s += share[j] * f[j];
            for (double& x : f) x /= s;
            return f;
        };  // one on average over the class's positions
        const auto learn = [&](const Factor& usual, const ByChannel& seen) {
            double s = 0;
            for (size_t j = 0; j < n; ++j) s += seen[first + j];
            Factor f;
            for (size_t j = 0; j < n; ++j)
                f[j] = usual[j] * (seen[first + j] + prior_weight()) / (s * share[j] * usual[j] + prior_weight());
            return even_out(f);
        };
        Factor err[2];
        for (int w = 0; w < 2; ++w) {
            for (size_t j = 0; j < n; ++j)
                err[w][j] = std::max(1e-12, err_at[w][first + j] / std::max(1.0, room[w][first + j]));
            err[w] = even_out(err[w]);
        }
        Factor both;
        for (size_t j = 0; j < n; ++j) both[j] = std::sqrt(err[0][j] * err[1][j]);
        both = even_out(both);
        const Factor own = learn(ev->has_normal ? both : err[0], artifacts), g = learn(flat, inherited), s = learn(g, somatic_seen);
        Factor a[kStates];
        a[kBoth] = own;
        for (int st : {kTumourOnly, kNormalOnly}) {
            for (size_t j = 0; j < n; ++j) a[st][j] = err[st == kNormalOnly][j] * own[j] / both[j];
            a[st] = even_out(a[st]);
        }  // those of both libraries and of the normal alone tell what lone errors do not
        if (ev->has_normal) a[kTumourOnly] = learn(a[kTumourOnly], of_tumour);  // its own artifacts besides
        for (size_t j = 0; j < n; ++j) {
            log_ctx_g[first + j] = std::log(g[j]);
            log_ctx_s[first + j] = std::log(s[j]);
            for (int st = 0; st < kStates; ++st) log_ctx_a[st][first + j] = std::log(a[st][j]);
        }
    }
}
inline void NoiseField::expected_nulls() {
    double all = 0;
    for (auto& c : null_cells) c.clear();
    for (int w = 0; w < 2; ++w) {
        room[w].fill(0);
        err_at[w].fill(0);
    }
    double usual[2][24][8] =
        {};  // base qualities of a substitution's bases: what a context that was hardly met is taken to have
    for (int w = 0; w < 2; ++w)
        for (size_t row = 0; row < 24; ++row) {
            double s = 0;
            for (size_t c = 0; c < static_cast<size_t>(kContexts); ++c)
                for (size_t b = 0; b < 8; ++b) {
                    const double n = ev->lib[w].ctx_bases[(row * kContexts + c) * 8 + b];
                    usual[w][row][b] += n;
                    s += n;
                }
            for (double& x : usual[w][row]) x = s > 0 ? x / s : .125;
        }
    for (int s = 0; s < 12; ++s)
        for (int c = 0; c < kContexts; ++c) {
            const int r = s / 3, a = s % 3 + (s % 3 >= r);
            Null x{0, {0, 0}, {0, 0}};
            for (int w = 0; w < 2; ++w) {
                double d = 0, e = 0, m = 0, few = 0;
                for (const auto& [s1, c1] :
                     {std::pair{s, c},
                      std::pair{substitution(3 - r, 3 - a),
                                opposite(c)}})  // molecules of either strand cover a position, each with its own rate
                    for (int r2 = 0; r2 < 2; ++r2) {
                        const size_t k = static_cast<size_t>((r2 * 12 + s1) * kContexts + c1);
                        for (int b = 0; b < 8; ++b) {
                            const double n = ev->lib[w].ctx_bases[k * 8 + static_cast<size_t>(b)];
                            d += n;
                            if (b >= ev->believed[static_cast<size_t>(w)]) {
                                const double y = n * rates[w].quality[r2][s1][b] * rates[w].context[k] *
                                                 rates[w].by_quality[ErrorRates::quality_cell(r2 * 12 + s1, c1, b)];
                                e += y;
                                m += y * rates[w].steady_share[r2][s1][b];
                                few += .25 * usual[w][r2 * 12 + s1][b] * rates[w].quality[r2][s1][b] *
                                       rates[w].context[k] *
                                       rates[w].by_quality[ErrorRates::quality_cell(r2 * 12 + s1, c1, b)];
                            }
                        }
                    }
                x.w += d;
                if (d > 0) x.e[w] = e / d, x.c[w] = m / d;
                const size_t ch = static_cast<size_t>(pyrimidine_class(r, a) * ErrorRates::kNeighbours +
                                                      ErrorRates::neighbours(r == 1 || r == 3 ? c : opposite(c)));
                room[w][ch] += d + 1;
                err_at[w][ch] += e + few;
            }
            all += x.w;
            if (x.w > 0) null_cells[error_kind(context_group(c), pyrimidine_class(r, a))].push_back(x);
        }
    constexpr int kCells = 8;  // each kind in eight cells of like rates
    for (auto& v : null_cells) {
        double sum = 0, c = 0;
        for (auto& x : v) {
            x.w *= 3 / std::max(1.0, all);
            sum += x.w;
        }
        std::sort(v.begin(), v.end(), [](const Null& a, const Null& b) { return a.e[0] + a.e[1] < b.e[0] + b.e[1]; });
        std::vector<Null> z(kCells, Null{0, {0, 0}, {0, 0}});
        for (auto& x : v) {
            c += x.w;
            Null& q = z[static_cast<size_t>(std::min(kCells - 1, static_cast<int>(c / sum * kCells * .999999)))];
            q.w += x.w;
            for (int w = 0; w < 2; ++w) q.e[w] += x.w * x.e[w], q.c[w] += x.w * x.c[w];
        }
        v.clear();
        for (auto& q : z)
            if (q.w > 0) {
                for (int w = 0; w < 2; ++w) q.e[w] /= q.w, q.c[w] /= q.w;
                v.push_back(q);
            }
    }
}
inline int NoiseField::largest_need() const {
    int most = 0;
    for (const DepthCell& d : depth_cells)
        for (int w = 0; w < 2; ++w)
            most = std::max<int>(most, ev->need[static_cast<size_t>(w)][static_cast<size_t>(w ? d.n : d.t)]);
    return most;
}
inline double NoiseField::null_mass(const Null& c, double a, double e, int most) const {
    std::vector<double> at_most(static_cast<size_t>(2 * kDepthBins * most));
    double s = 0;
    // gamma(a + k) / gamma(a), over a power of a number that keeps it at one or less and within a double's range
    const double scale = a + 2 * most;
    std::vector<double> rising(static_cast<size_t>(2 * most + 1)), with_y(static_cast<size_t>(most) + 1);
    rising[0] = 1;
    for (size_t k = 1; k < rising.size(); ++k) rising[k] = rising[k - 1] * (a + static_cast<double>(k) - 1) / scale;
    // steady errors: chance of at most so many, by library and depth
    for (int w = 0; w < 2; ++w)
        for (int d = 0; d < kDepthBins; ++d)
            if (margin[w][d] > 0) {
                const double x = cell_depth[d] * e * c.c[w];
                double term = std::exp(-x), sum = 0;
                for (int i = 0; i < most; term *= x / ++i)
                    at_most[static_cast<size_t>((w * kDepthBins + d) * most + i)] = sum += term;
            }
    for (const DepthCell& d : depth_cells) {
        const double x = cell_depth[d.t] * std::max(0.0, c.e[0] - e * c.c[0]),
                     y = cell_depth[d.n] * std::max(0.0, c.e[1] - e * c.c[1]), S = a + x + y;
        const int m = ev->need[0][static_cast<size_t>(d.t)],
                  n = ev->need[1][static_cast<size_t>(d.n)];
        const double *ft = &at_most[static_cast<size_t>(d.t * most)],
                     *fn = &at_most[static_cast<size_t>((kDepthBins + d.n) * most)];
        // too few in both libraries: negative binomial over i < m, j < n, and no more steady ones than are left
        const double step_x = x / S * scale, step_y = y / S * scale, top = std::min(n - 1.0, std::floor(step_y)),
                     half = top > 0 ? .5 * (top * std::log(step_y) - gamma_log(top + 1)) : 0;  // the largest power of the one library, in both halves
        double few = 0, up_x = std::exp(a * std::log(a / S) + half), up_y = std::exp(-half);
        for (int j = 0; j < n; up_y *= step_y / ++j) with_y[static_cast<size_t>(j)] = up_y * fn[n - 1 - j];
        for (int i = 0; i < m; up_x *= step_x / ++i) few += up_x * ft[m - 1 - i] * dot(&rising[static_cast<size_t>(i)], with_y.data(), n);
        s += d.positions * (1 - few);
    }
    return c.w * s / positions;
}
inline double NoiseField::expected_errors(int kind, double a, double e) const {
    const auto& v = null_cells[kind];
    const int most = largest_need();
    return callable * block_sum(static_cast<int64_t>(v.size()), nt, Sum{},
                                [&](int64_t lo, int64_t hi, Sum& out) {
                                    for (int64_t q = lo; q < hi; ++q)
                                        out.v += null_mass(v[static_cast<size_t>(q)], a, e, most);
                                }, 1).v;
}

inline void NoiseField::prepare() {
    kFraction = row_of([](int g) { return kF[g]; }, .5);
    cell_width = row_of([&](int g) { return width[static_cast<size_t>(g)]; }, 0.0);
    const auto logs = [](const Spectrum& x) {
        return row_of([&](int g) { return std::log(x[static_cast<size_t>(g)]); });
    };
    log_somatic = logs(somatic);
    log_count = logs(count);
    log_private = logs(private_n);
    log_mirror = logs(mirror);
    log_mosaic = logs(mosaic);
    log_young = logs(young);
    log_het_t = logs(het_t);
    log_het_n = logs(het_n);
    if (!ev->has_normal) {
        const auto log_odds_fn = [](double f) { return f <= 0 ? -1e9 : f >= 1 ? 1e9 : std::log(f / (1 - f)); };
        const auto lap_mass = [](double a, double b, double center, double s_l, double s_r) {
            const double u = a - center, v = b - center;
            return std::max(1e-300, ((u < 0 ? s_l * (std::exp(std::min(v, 0.0) / s_l) - std::exp(u / s_l)) : 0) +
                                     (v > 0 ? s_r * (std::exp(-std::max(u, 0.0) / s_r) - std::exp(-v / s_r)) : 0)) /
                                        (s_l + s_r));
        };
        const size_t n_seg = std::max<size_t>(1, ev->seg_mu.size());
        log_het_seg.resize(n_seg);
        const double sl = std::clamp(uneven[0], .03, .35), sr = std::clamp(uneven[1], .03, .35);
        for (size_t si = 0; si < n_seg; ++si) {
            const double mu = si < ev->seg_mu.size() ? std::clamp(ev->seg_mu[si], .5, .997) : .5;
            const bool is_loh = si < ev->seg_is_loh.size() && ev->seg_is_loh[si] != 0;
            const double center = is_loh ? log_odds_fn(.995) : log_odds_fn(mu);
            Spectrum sp{};
            double tot_sp = 0;
            for (size_t g = 0; g < kGrid; ++g) {
                const double a = log_odds_fn(g ? .5 * (kF[g - 1] + kF[g]) : 0),
                             b = log_odds_fn(g + 1 < kGrid ? .5 * (kF[g] + kF[g + 1]) : 1);
                sp[g] = is_loh ? lap_mass(a, b, center, sl, sr)
                               : (.5 * lap_mass(a, b, center, sl, sr) + .5 * lap_mass(a, b, -center, sr, sl));
                tot_sp += sp[g];
            }
            for (size_t g = 0; g < kGrid; ++g) sp[g] = std::max(1e-300, .999 * (sp[g] / std::max(1e-300, tot_sp)) + .001 * prior[g]);
            log_het_seg[si] = logs(sp);
        }
    }
    log_hom_row = row_of([&](int g) { return log_hom_f[static_cast<size_t>(g)]; });
    for (int st = 0; st < kStates; ++st)
        for (int k = 0; k < kNoiseClasses; ++k)
            log_artifact[st][k] = row_of([&](int g) {
                return std::log(artifact[static_cast<size_t>(st)][static_cast<size_t>(k)][static_cast<size_t>(g)]) +
                       (k >= 8 ? std::log(.5) : 0.0);
            });
    for (int k = 0; k < kNoiseClasses; ++k)
        for (int l = 0; l < kMaxLevels; ++l)
            log_prefer[k][l] = row_of([&](int g) { return std::log1p(-std::min(.999, kF[g] * prefer[k][l])); }, 0.0);
    for (int w = 0; w < 2; ++w) {
        for (int l = 0; l < kMaxLevels; ++l) {
            if (l < kLevels[kBaseQ]) {
                const double y = bq_pos[w][l];
                const int i0 = std::min(kLevels[kBaseQ] - 2, std::max(0, static_cast<int>(std::floor(y))));
                const double a = std::clamp(y - i0, 0.0, 1.0);
                prefer_bq[w][l] = std::exp((1.0 - a) * std::log(std::max(1e-12, prefer[1][i0])) +
                                           a * std::log(std::max(1e-12, prefer[1][i0 + 1])));
            } else {
                prefer_bq[w][l] = prefer[1][l];
            }
            log_prefer_bq[w][l] = row_of([&](int g) { return std::log1p(-std::min(.999, kF[g] * prefer_bq[w][l])); }, 0.0);
        }
        gain_bq[w].resize(static_cast<size_t>(kRateBins * kLevels[kBaseQ]));
    }
    gain.resize(static_cast<size_t>(kRateBins * kFirstRow[kNoiseClasses]));
    const RateScale& scale = rate_scale();
    NOISE_OMP(omp parallel for schedule(static) num_threads(nt))
    for (int b = rate_used[0]; b <= rate_used[1]; ++b) {
        for (int k = 0; k < kNoiseClasses; ++k)
            for (int l = kFirstRow[k]; l < kFirstRow[k + 1]; ++l) {
                Row& r = gain[static_cast<size_t>(b * kFirstRow[kNoiseClasses] + l)];
                const Row& q = log_prefer[k][l - kFirstRow[k]];
                const double m = prefer[k][l - kFirstRow[k]], e = scale.rate[b];
                for (int g = 0; g < kRow; ++g) {
                    const double f = std::min(.999, (g < kGrid ? kF[g] : .5) * m);
                    r[g] = quick_log(f + (1 - f) * e) - q[g];
                }
                for (int g = kGrid; g < kRow; ++g) r[g] = 0;
            }
        for (int w = 0; w < 2; ++w)
            for (int l = 0; l < kLevels[kBaseQ]; ++l) {
                Row& r = gain_bq[w][static_cast<size_t>(b * kLevels[kBaseQ] + l)];
                const Row& q = log_prefer_bq[w][l];
                const double m = prefer_bq[w][l], e = scale.rate[b];
                for (int g = 0; g < kRow; ++g) {
                    const double f = std::min(.999, (g < kGrid ? kF[g] : .5) * m);
                    r[g] = quick_log(f + (1 - f) * e) - q[g];
                }
                for (int g = kGrid; g < kRow; ++g) r[g] = 0;
            }
    }
    for (int c = 0; c < kClasses6; ++c) {
        log_spec_s[c] = std::log(relative(spec_s, c));
        log_spec_n[c] = std::log(relative(spec_n, c));
        log_spec_m[c] = std::log(relative(spec_m, c));
        log_spec_g[c] = std::log(relative(spec_g, c));
        for (int st = 0; st < kStates; ++st)
            for (int k = 0; k < kNoiseClasses; ++k)
                log_spec_a[st][k][c] = std::log(relative(spec_a[static_cast<size_t>(st)][static_cast<size_t>(k)], c));
    }
    for (size_t q = 0; q < kLocusCells; ++q)
        for (size_t j = 0; j < 3; ++j)
            for (int i = 0; i < 2; ++i) log_place[i][q][j] = std::log(places[i](q, j));
    {
        constexpr double kDensest = 1e-3;
        double real = 0;
        for (double x : somatic) real += x;
        const double chance = .5 * (2.0 * mark_reach() + 1) * std::min(kDensest, real);
        somatic_near = std::min(.5, chance);
        company[kReal] = {std::min(.5, kClustered + chance), std::min(.5, kCrowded + chance)};
    }  // clustered with another, or by chance next to one, on the same of the two chromosomes. The most mutated tumours
       // have about one somatic variant in a thousand bases; where more seem to be, they are something else
    find_nearest();
    spread_leak(leak, leaked_law);
}

inline void NoiseField::find_kin() {
    std::vector<std::pair<int64_t, double>>
        at;  // place; how many heterozygous ones on the same chromosome it stands for. Where copies are stacked,
             // alleles of many chromosomes lie together: not told from there
    std::array<double, 256> weight{};
    for (int n = 1; n < 256; ++n) {
        double shown = 0;
        for (int k = 0; k <= n; ++k)
            if (inherited_like(k, n))
                shown += std::exp(gamma_log(n + 1.0) - gamma_log(k + 1.0) - gamma_log(n - k + 1.0) -
                                  n * std::log(2.0));
        weight[static_cast<size_t>(n)] = std::min(1.0, .5 / std::max(1e-9, shown));
    }
    for (const Site& s : ev->sites)
        if (const int k = s.k[1], n = k + s.r[1]; inherited_like(k, n) && n <= 2 * typical)
            at.push_back({(static_cast<int64_t>(s.chrom) << 32) + s.pos, s.r[1] * std::log(100.0) < n * std::log(2.0)
                                                                             ? 0.0
                                                                         : n < 256 ? weight[static_cast<size_t>(n)]
                                                                                   : .5});
    std::sort(at.begin(), at.end());
    const double seen = static_cast<double>(at.size()) + prior_weight();
    kin = {};
    kin[0] = .7 * prior_weight() / seen;
    for (int j = 1; j < 8; ++j)
        kin[static_cast<size_t>(j)] = .3 * prior_weight() / seen * (j < 7 ? 1.0 / (j * (j + 1)) : 1.0 / 7);
    for (size_t i = 0; i < at.size(); ++i) {  // a heterozygous neighbour is on the same chromosome half of the time; a
                                              // shallow normal shows only a part of them
        std::array<double, 8> n{};
        n[0] = 1;
        for (const int step : {-1, 1})
            for (size_t j = i + static_cast<size_t>(step);
                 j < at.size() && std::abs(at[j].first - at[i].first) <= mark_reach(); j += static_cast<size_t>(step)) {
                const double here = at[j].second;
                for (size_t m = 8; m-- > 0;) n[m] = (m == 7 ? n[7] : n[m] * (1 - here)) + (m ? n[m - 1] * here : 0);
            }
        for (size_t m = 0; m < 8; ++m) kin[m] += n[m] / seen;
    }
}

inline void NoiseField::find_missed() {
    missed.assign(static_cast<size_t>(kDeepest * kFewest), {});
    for (int n = 0; n < kDeepest; ++n) {
        int least = 0;
        while (least <= n && !inherited_like(least, n))
            ++least;  // so many molecules make an allele look inherited; if none do, all are missed
        for (int k = 0; k < kFewest; ++k) {
            Missed& o = missed[static_cast<size_t>(n * kFewest + k)];
            double v[kSpots], all = 0;
            for (int i = 0; i < kSpots; ++i) {
                const double over = std::clamp(ev->also_over(1, (i + .5) / kSpots * mark_reach()), 1e-6, 1 - 1e-6),
                             fresh = .5 * n * (1 - over);
                double p = least > n;  // fresh: molecules of the same chromosome that lie over the other place only
                if (least <= n)
                    for (int j = 0; j <= k; ++j) {
                        double term = std::exp(-fresh), sum = 0;
                        for (int x = 0; x < least - j; ++x) {
                            sum += term;
                            term *= fresh / (x + 1);
                        }
                        p += std::exp(gamma_log(k + 1.0) - gamma_log(j + 1.0) - gamma_log(k - j + 1.0) +
                                      j * std::log(over) + (k - j) * std::log1p(-over)) *
                             std::min(1.0, sum);
                    }
                all += v[i] = std::clamp(p, 1e-9, 1.0) / kSpots;
            }
            const auto without = [&](double x) {
                double y = 0;
                for (int j = 0; j < 8; ++j) y += kin[static_cast<size_t>(j)] * std::pow(1 - x, j);
                return y;
            };  // chance that none is where a share x of them would be
            double so_far = 0, before = 1;
            for (int i = 0; i < kSpots; ++i) {
                so_far += v[i];
                const double now = without(std::min(1.0, so_far));
                o.any[i] = std::log(std::max(1e-300, before - now));
                before = now;
                o.at[i] = std::log(v[i]);
                o.farther[i] = std::log(std::max(1e-300, all - so_far + .5 * v[i]));
            }
            o.none = std::log(std::max(1e-300, before));
            for (int c = 1; c < 8; ++c) {
                double y = 0;
                for (int j = c; j < 8; ++j)
                    y += kin[static_cast<size_t>(j)] *
                         std::exp(gamma_log(j + 1.0) - gamma_log(static_cast<double>(c)) -
                                  gamma_log(j - c + 1.0)) *
                         std::pow(std::max(0.0, 1 - all), j - c);
                o.count[c] = std::log(std::max(1e-300, y));
            }
        }
    }
}
// log chance of the partners that an inherited allele's molecules show where the normal misses it
inline double NoiseField::as_missed(const Site& s, const std::array<Library, 2>& L, const double* both,
                                    double plains) const {
    const Missed& o =
        missed[static_cast<size_t>(std::min(kDeepest - 1, s.k[1] + s.r[1]) * kFewest + std::min(kFewest - 1, s.k[1]))];
    const int m = L[0].linked_n + L[1].linked_n;
    double w[kSpots];
    const int c =
        m ? std::clamp(static_cast<int>(static_cast<double>(L[0].partners + L[1].partners) / m + .5), 1, 7) : 0;
    for (int i = 0; i < kSpots; ++i) w[i] = both[i] + (m ? o.count[c] + o.at[i] + (c - 1) * o.farther[i] : o.any[i]);
    const double way[2] = {log_sum(w, kSpots), o.none + plains};
    return log_sum(way, 2);
}
inline NoiseField::Met NoiseField::meet(int kind, const double* silent, const Library& x, const Library* y) const {
    const int m = x.linked_n + (y ? y->linked_n : 0);
    const double more = m ? static_cast<double>(x.partners + (y ? y->partners : 0)) / m - 1 : 0;
    const auto log_chance = [&](int k) {
        const Company& c = company[k];
        return m ? std::log(std::max(1e-300, c.some * (1 - c.more))) + more * std::log(std::max(1e-300, c.more))
                 : std::log(std::max(1e-300, c.some)) + silent[k];
    };
    const double log_near = log_chance(kNear),
                 log_own =
                     kind == kNear
                         ? kNone
                         : log_chance(kind) + (m && kind != kReal ? std::log(more + 2) : 0.0);  // a burst is one event at several sites
    const double both_v[2] = {log_near, log_own};
    const double log_total = log_sum(both_v, 2);
    const double own_share = kind == kNear ? 0.0 : std::exp(std::clamp(log_own - log_total, -700.0, 0.0));
    return {log_total,
            std::log1p(-std::min(.999, company[kNear].some + (kind == kNear ? 0 : company[kind].some))),
            own_share};
}

// v + log(1 - exp(v0 - v)): the likelihood v without the part v0 in which none of the molecules came from the event; an
// event explains a site only if at least one did
NOISE_INLINE void seen_row(const Row& v, const Row& v0, Row& out) {
    Row x;
    for (int g = 0; g < kRow; ++g) x[g] = v0[g] - v[g];
    int near = kRow;
    while (near > 0 && x[near - 1] < -7) --near;  // the larger the fraction, the less likely that none did
    near = (near + 3) & ~3;
    if (near > 0) {
        alignas(32) double d[kRow];
        for (int g = 0; g < near; ++g) d[g] = x[g] < -1e-9 ? x[g] : -1e-9;
        quick_exp_shift_vec(d, 0.0, near);
        for (int g = 0; g < near; ++g) d[g] = 1.0 - d[g];
        quick_log_vec(d, near);
        for (int g = 0; g < near; ++g) out[g] = x[g] < -1e-9 ? v[g] + d[g] : kNone;
    }
    for (int g = near; g < kRow; ++g) {
        const double e = quick_exp(x[g]);
        out[g] = v[g] - e * (1 + e * (1. / 2 + e * (1. / 3)));
    }  // to 2e-13
}
NOISE_INLINE double row_max(const Row& r) {
    double m[4] = {kNone, kNone, kNone, kNone};
    for (int g = 0; g < kRow; g += 4)
        for (int j = 0; j < 4; ++j) m[j] = r[g + j] > m[j] ? r[g + j] : m[j];
    return std::max(std::max(m[0], m[1]), std::max(m[2], m[3]));
}
// log of the sum of exp(v) over some rows; leaves exp(v - peak) in them
NOISE_INLINE double sum_rows(Row* r, int rows, double& peak, bool any = true) {
    if (!any) {
        for (int i = 0; i < rows; ++i)
            for (int g = 0; g < kRow; ++g) r[i][g] = 0;
        return peak = kNone;
    }
    double top[kVersions], sum = 0;
    peak = kNone;
    for (int i = 0; i < rows; ++i) {
        top[i] = row_max(r[i]);
        peak = std::max(peak, top[i]);
    }
    for (int i = 0; i < rows; ++i) {
        if (top[i] < peak - 40) {
            for (int g = 0; g < kRow; ++g) r[i][g] = 0;
            continue;
        }
        quick_exp_shift_vec(r[i].v, peak, kRow);
        sum += lane_sum(r[i].v, kRow);
    }
    return peak < -1e299 ? peak : peak + std::log(sum);
}
// log joint of every explanation of one site
NOISE_INLINE void NoiseField::explain_body(const Site& s, const std::array<Library, 2>& L, Work& w) const {
    const int c = s.cls;
    const double a = shape[error_kind(s.group, c)];
    double n[2], k[2], r[2], err[2], plain[2], free[2], loose[2], fixed[2];
    w.shown = ride(s.k, L);
    const Ride& shown = w.shown;
    const auto& drag = shown.drag;
    const auto& quiet = shown.silent;
    for (int l = 0; l < 2; ++l) {
        const Library& x = L[static_cast<size_t>(l)];
        k[l] = s.k[l];
        r[l] = s.r[l];
        n[l] = k[l] + r[l];
        const double e = even[s.group];
        free[l] = std::max(0.0, k[l] - e * x.even);
        loose[l] = std::max(0.0, x.expect - e * x.steady);
        fixed[l] = e * x.steady;
        err[l] = x.sum_log + log_errors(a, free[l], loose[l]) - fixed[l];
        // molecules that also carry a second event: an event may drag its partner along, errors do not
        const double m = x.linked_n, b = x.linked_bg;
        plain[l] = m * std::log(b) + (k[l] - m) * std::log1p(-b);
        w.alt[l].clear();
        GroupReader g(ev->groups[static_cast<size_t>(s.part)], s.at[l]);
        read_levels(2 * static_cast<size_t>(&s - ev->sites.data()) + static_cast<size_t>(l), w.all[l]);
        const Misread misread_ = misread(s, l);
        while (g.next_alt()) {
            const uint32_t code = ev->code[g.code];
            const double rate = misread_(g.code, static_cast<size_t>(factor_at(code)));
            w.alt[l].push_back({static_cast<double>(g.n), code, rate, rate_bin(rate)});
        }
    }
    const auto mark = [](const Met& c, double x, double y) {
        const double v[2] = {c.yes + x, c.no + y};
        return log_sum(v, 2);
    };
    const double drags = drag[2], plains = plain[0] + plain[1];
    // another somatic allele near by chance, on the same chromosome (or as many as there are partners): any share of
    // the tumour's molecules carries both, and none of the normal's. That is as likely beside a somatic allele as
    // beside an inherited one
    const double by_chance = (L[0].linked_n ? static_cast<double>(L[0].partners) / L[0].linked_n : 1) *
                                 std::log(std::max(1e-300, somatic_near)) +
                             gamma_log(L[0].linked_n + 1.0) + gamma_log(k[0] - L[0].linked_n + 1) -
                             gamma_log(k[0] + 2) + plain[1];
    const auto or_by_chance = [&](double x) {
        const double way[2] = {x, by_chance};
        return log_sum(way, 2);
    };
    const double m_som = or_by_chance(mark(meet(kReal, quiet[0], L[0]), drag[0], plain[0] - L[0].unlike) + plain[1]),
                 m_private = mark(meet(kReal, quiet[1], L[1]), drag[1], plain[1] - L[1].unlike) + plain[0],
                 m_mosaic = mark(meet(kReal, quiet[2], L[0], &L[1]), drags, plains - L[0].unlike - L[1].unlike),
                 m_kin = !ev->has_normal
                             ? m_som
                             : or_by_chance(inherited_like(s.k[1], s.k[1] + s.r[1])
                                                ? mark(meet(kNear, quiet[2], L[0], &L[1]), drags, plains)
                                                : as_missed(s, L, shown.both, plains));
    // or the normal's molecules that show it have partners as often as the tumour's that do: they are those of one
    // chromosome, whose number is not that of all others
    const double often = (L[0].linked_n + .5) / (k[0] + 1),
                 as_tumour = by_chance - plain[1] + L[1].linked_n * std::log(often) +
                             (k[1] - L[1].linked_n) * std::log1p(-often),
                 germ[2] = {m_kin, as_tumour}, m_germ = (!ev->has_normal || k[1] <= 0) ? m_kin : log_sum(germ, 2);
    const double m_plain = mark(meet(kForeign, quiet[2], L[0], &L[1]), drags, plains),
                 m_plain_n = mark(meet(kForeign, quiet[1], L[1]), drag[1], plain[1]) + plain[0];
    const double m_art[kStates] = {mark(meet(kDamage, quiet[2], L[0], &L[1]), drags, plains),
                                   mark(meet(kDamage, quiet[0], L[0]), drag[0], plain[0]) + plain[1],
                                   mark(meet(kDamage, quiet[1], L[1]), drag[1], plain[1]) + plain[0]};
    const double linked = L[0].linked_n + L[1].linked_n, seen_all = k[0] + k[1],
                 way[3] = {m_plain, m_mosaic,
                           gamma_log(linked + 1) + gamma_log(seen_all - linked + 1) - gamma_log(seen_all + 2)},
                 m_any =
                     log_sum(way, 3) -
                     std::log(
                         3.0);  // partners as foreign reads have them, as a real event does, or on any part of the
                                // molecules, as where copies lie on top of each other, each with differences of its own
    // likelihood of the molecules of either library, for an event of every kind at every fraction, and of an event that
    // none of them came from
    double seen_by[kVersions] = {};
    double code[2] = {};
    for (int l = 0; l < 2; ++l) {
        if (n[l] <= 0) {
            for (int v = 0; v < kVersions; ++v)
                for (int g = 0; g < kRow; ++g) w.show[l][v][g] = w.silent[l][v][g] = 0;
            continue;
        }
        const double top =
                         (k[l] > 0 ? k[l] * std::log(k[l] / n[l]) : 0) + (r[l] > 0 ? r[l] * std::log(r[l] / n[l]) : 0),
                     mean = L[static_cast<size_t>(l)].expect / n[l];
        double honest = L[static_cast<size_t>(l)].expect;  // errors expected of the molecules that show the reference
        for (const auto& q : w.alt[l]) honest -= q.n * q.rate;
        double slopes[kVersions], worth[kVersions];
        for (int v = 0; v < kVersions; ++v) {
            const int cls = kVersionClass[v], ax = kClass[cls].axis;
            Row& shows = w.show[l][v];
            Row silent;
            double m = 0;
            for (int g = 0; g < kRow; ++g) silent[g] = 0;
            for (int x = 0; x < (ax < 0 ? 1 : kLevels[ax]); ++x) {
                const int y = kFlip[v] ? 1 - x : x;
                const double t = ax < 0 ? n[l] : w.all[l][ax][x];
                if (t <= 0) continue;
                m += t * (cls == 1 ? prefer_bq[l][x] : prefer[cls][y]);
                const Row& q = cls == 1 ? log_prefer_bq[l][x] : log_prefer[cls][y];
                row_axpy(silent.v, q.v, t, kRow);
            }
            seen_by[v] += m;
            for (int g = 0; g < kRow; ++g) shows[g] = silent[g] - honest;
            for (const auto& q : w.alt[l]) {
                const int x = ax < 0 ? 0 : level(q.code, ax);
                const Row& add = cls == 1
                    ? gain_bq[l][static_cast<size_t>(q.bin * kLevels[kBaseQ] + x)]
                    : gain[static_cast<size_t>(q.bin * kFirstRow[kNoiseClasses] + kFirstRow[cls] + (kFlip[v] ? 1 - x : x))];
                row_axpy(shows.v, add.v, q.n, kRow);
            }
            // The copy likelihood reads the correction at just one fraction.
            if (!v && (n[1] > 0 || !ev->has_normal)) {
                const double f = (k[l] + .5) / (n[l] + 1);
                int g = 0;
                while (g + 1 < kGrid && std::abs(kF[g + 1] - f) < std::abs(kF[g] - f)) ++g;
                double p = kFraction[g] + (1 - kFraction[g]) * mean;
                p = p < 1e-9 ? 1e-9 : p > .999 ? .999 : p;
                code[l] = shows[g] - k[l] * quick_log(p) - r[l] * quick_log(1 - p);
            }
            for (int g = 0; g < kRow; ++g) w.silent[l][v][g] = silent[g] + err[l];
            slopes[v] = m / n[l];
            worth[v] = credit(l, ax, k[l], r[l]);
        }
        // Separate the indexed gathers from the repeated independent
        // logarithms. Work through an observation in its original order.
        alignas(32) double prob[3 * kRow];
        Row attenuate;
        double prev_slope = -1.0;
        const bool zero_k = (k[l] == 0.0);
        for (int v = 0; v < kVersions; ++v) {
            Row& out = w.show[l][v];
            if (slopes[v] != prev_slope) {
                prev_slope = slopes[v];
                for (int g = 0; g < kRow; ++g) {
                    const double f = kFraction[g] * slopes[v];
                    double p = f + (1 - f) * mean;
                    p = p < 1e-9 ? 1e-9 : p > .999 ? .999 : p;
                    const double W = cell_width[g] * slopes[v];
                    prob[g] = p;
                    prob[g + kRow] = 1 - p;
                    prob[g + 2 * kRow] = attenuate[g] = 1.0 / (1.0 + n[l] * (W * W / 12) / (p * (1 - p)));
                }
                if (zero_k) quick_log_vec(prob + kRow, 2 * kRow);
                else quick_log_vec(prob, 3 * kRow);
            }
            if (zero_k) {
                for (int g = 0; g < kRow; ++g) {
                    const double b = r[l] * prob[g + kRow];
                    out[g] = (out[g] - b) * worth[v] + b * attenuate[g] + .5 * prob[g + 2 * kRow];
                }
            } else {
                for (int g = 0; g < kRow; ++g) {
                    const double b = k[l] * prob[g] + r[l] * prob[g + kRow];
                    out[g] = (out[g] - b) * worth[v] + top + (b - top) * attenuate[g] + .5 * prob[g + 2 * kRow];
                }
            }
        }
    }
    // a heterozygous allele is on about half of the normal's molecules, a homozygous one on nearly all
    Row all_copies;
    double unused;
    double both_n = 0, hom_n = 0, half_n = 0;
    if (ev->has_normal) {
        for (int g = 0; g < kRow; ++g) all_copies[g] = log_hom_row[g] + w.show[1][0][g];
        for (int g = 0; g < kRow; ++g) w.half[g] = log_het_n[g] + w.show[1][0][g];
        both_n = sum_rows(&w.half, 1, unused) +
                 (beside.empty() ? 0.0 : static_cast<double>(beside[static_cast<size_t>(&s - ev->sites.data())]));
        hom_n = sum_rows(&all_copies, 1, unused);
        const double lost = gone.empty() ? 0.0 : gone[static_cast<size_t>(s.place)];
        half_n = both_n;  // where the normal has lost a copy, on all of its molecules or on none
        if (lost > 0) {
            const double way[3] = {both_n + std::log1p(-std::min(lost, 1 - 1e-12)), hom_n + std::log(.5 * lost),
                                   err[1] + std::log(.5 * lost)};
            half_n = log_sum(way, 3);
        }
        w.both = both_n - half_n;
        w.one = hom_n - half_n;
        w.two = (1 - lost) * std::exp(std::min(700.0, w.both));
    } else {
        for (int g = 0; g < kRow; ++g) w.half[g] = 0;
        w.both = w.one = 0;
        w.two = 1;
    }
    // tumour DNA in the normal
    Row leaked;
    for (int g = 0; g < kRow; ++g) leaked[g] = m_som;
    if (s.event[0]) {
        const double either[2] = {m_mosaic, as_tumour};
        w.beside = {a,      free[1], loose[1], k[1] > 0 ? std::exp(L[1].sum_log / k[1]) : 1.0,
                    s.k[1], r[1],    m_som,    log_sum(either, 2)};
        const int place = leak > kNoLeak ? place_of(s.k[0] + s.r[0], s.k[1] + s.r[1]) : kPlaces / 2;
        for (int g = 0; g < kGrid; ++g) {
            const LeakGain x = leaked_there(w.beside, leaked_law[static_cast<size_t>(place * kGrid + g)]);
            leaked[g] = x.log_gain;
            w.leaked[g] = x.leaked;
        }
    }
    const size_t ch = static_cast<size_t>(channel_of(s));
    for (int v = 0; v < kVersions; ++v) {
        const int cls = kVersionClass[v];
        double here = log_place[cls > 0][s.cell][s.copy];
        if (cls > 0 && kClass[cls].dir) {
            const double good = best_visibility(cls), all = n[0] + n[1];
            w.share[cls] = share_bin((seen_by[v] - good * all) / (1 - good), all);
            here += std::log(availability[cls][w.share[cls]]);
        }
        const double base[kStates] = {
            log_spec_a[kBoth][cls][c] + log_ctx_a[kBoth][ch] + here + (v ? m_art[kBoth] : m_plain),
            log_spec_a[kTumourOnly][cls][c] + log_ctx_a[kTumourOnly][ch] + here + m_art[kTumourOnly] + err[1],
            log_spec_a[kNormalOnly][cls][c] + log_ctx_a[kNormalOnly][ch] + here + (v ? m_art[kNormalOnly] : m_plain_n) +
                err[0]};
        Row two, none, x;
        for (int g = 0; g < kRow; ++g) {
            two[g] = w.show[0][v][g] + w.show[1][v][g];
            none[g] = w.silent[0][v][g] + w.silent[1][v][g];
        }
        seen_row(two, none, x);
        const double can = v || !inherited_like(s.k[1], s.k[1] + s.r[1])
                               ? 0
                               : kNone;  // reads in order, and as many as an inherited allele has: then it is one
        for (int g = 0; g < kRow; ++g) w.art[kBoth][v][g] = x[g] + log_artifact[kBoth][cls][g] + base[kBoth] + can;
        if (!v)
            for (int g = 0; g < kRow; ++g)
                w.real[rMosaic][g] = log_mosaic[g] + x[g] + log_spec_m[c] + log_ctx_g[ch] + m_mosaic;
        if (k[0] > 0) seen_row(w.show[0][v], w.silent[0][v], x);
        double fits = kNone;
        for (int g = 0; g < kGrid && k[0] > 0; ++g) fits = std::max(fits, x[g]);
        w.as_artifact[v] = fits + here + m_art[kTumourOnly] - plain[1];
        if (k[0] <= 0)
            ;  // no event of a library that does not show it
        else if (v)
            for (int g = 0; g < kRow; ++g)
                w.art[kTumourOnly][v][g] = x[g] + log_artifact[kTumourOnly][cls][g] + base[kTumourOnly];
        else {
            const double real_t = err[1] + log_spec_n[c] + log_ctx_g[ch] + m_som +
                                  (log_region.empty() ? 0.0 : log_region[static_cast<size_t>(s.place)]),
                         som = err[1] + log_spec_s[c] + log_ctx_s[ch],
                         young_t = err[1] + log_spec_n[c] + log_ctx_g[ch] + m_som;
            const Met alien = meet(kForeign, quiet[0], L[0]);
            const double stray = here + drag[0] + std::log(std::max(1e-300, alien.own)) + alien.yes + few_own(r[0]),
                         elsewhere = err[1] + log_spec_a[kTumourOnly][0][c] + log_ctx_a[kTumourOnly][ch] + stray + plain[1];  // reads that belong elsewhere: nothing else is wrong with them, but their mismatches
                                // come in bursts, and they come beside the tumour's own
            w.as_new = fits + m_som - plain[1];
            w.as_artifact[0] = fits + stray;
            w.convinces = fits + m_som - plain[1] - err[0] - plain[0];
            w.neither = m_any + log_spec_a[kBoth][0][c] + log_ctx_a[kBoth][ch] - log_spec_s[c] - log_ctx_s[ch];
            for (int g = 0; g < kRow; ++g) {
                w.says[g] = x[g] + som;
                w.real[rSomatic][g] = log_somatic[g] + w.says[g] + leaked[g];
                w.real[rMirror][g] = log_mirror[g] + x[g] + real_t;
                w.real[rYoung][g] = log_young[g] + x[g] + young_t;
                w.art[kTumourOnly][0][g] = log_artifact[kTumourOnly][0][g] + x[g] + elsewhere;
            }
        }
        if (k[1] <= 0) continue;
        seen_row(w.show[1][v], w.silent[1][v], x);
        for (int g = 0; g < kRow; ++g)
            w.art[kNormalOnly][v][g] = x[g] + log_artifact[kNormalOnly][cls][g] + base[kNormalOnly] + can;
        if (!v)
            for (int g = 0; g < kRow; ++g)
                w.real[rPrivate][g] = log_private[g] + x[g] + log_spec_n[c] + log_ctx_g[ch] + err[0] + m_private;
    }
    double eff_log_het = log_het, eff_log_hom = log_hom;
    if (!ev->has_normal) {
        const size_t si_l = ev->seg_is_loh.empty() ? 0 : static_cast<size_t>(std::clamp<int32_t>(s.seg, 0, static_cast<int32_t>(ev->seg_is_loh.size()) - 1));
        const bool seg_loh = !ev->seg_is_loh.empty() && ev->seg_is_loh[si_l] != 0;
        if (s.pop_af >= 0.f) {
            const double q = std::clamp(static_cast<double>(s.pop_af), 1e-12, 1.0 - 1e-12);
            eff_log_het = std::log(std::clamp((seg_loh ? 1.0 : 2.0) * q * (1.0 - q), 1e-12, .5));
            eff_log_hom = std::log(std::clamp(q * q, 1e-15, .99));
        } else {
            const Listed::Share& share = list.at(place_of(s));
            eff_log_het += (seg_loh ? std::log(.5) : 0.0) + std::log(share.lacks_het);
            eff_log_hom += std::log(share.lacks_hom);
        }
    }
    const double het = eff_log_het + log_spec_g[c] + log_ctx_g[ch] + half_n + m_germ,
                 hom = eff_log_hom + log_spec_g[c] + log_ctx_g[ch] + hom_n + m_germ;
    const Row& het_shape = (!ev->has_normal && !log_het_seg.empty())
                               ? log_het_seg[static_cast<size_t>(std::clamp<int32_t>(
                                     s.seg, 0, static_cast<int32_t>(log_het_seg.size()) - 1))]
                               : log_het_t;
    const bool pop_common = !ev->has_normal && s.pop_af >= .005f;
    for (int g = 0; g < kRow; ++g) {
        const double hs = (pop_common && g < kGrid)
                              ? std::log(.97 * std::exp(het_shape[g]) + .03 * std::max(1e-30, prior[static_cast<size_t>(g)]))
                              : het_shape[g];
        w.real[rHet][g] = hs + w.show[0][0][g] + het;
        w.real[rHom][g] = log_hom_row[g] + w.show[0][0][g] + hom;
        if (!ev->has_normal && s.in_pon) w.art[kTumourOnly][0][g] += 35.0;
    }
    w.z[kError] = L[0].sum_log + L[1].sum_log + log_errors(a, free[0] + free[1], loose[0] + loose[1]) - fixed[0] -
                  fixed[1] + plain[0] + plain[1];
    w.peak[kError] = 0;
    const bool in[2] = {k[0] > 0, k[1] > 0};
    w.z[kSomatic] = sum_rows(&w.real[rSomatic], 1, w.peak[kSomatic], in[0]);
    w.z[kMirrorT] = sum_rows(&w.real[rMirror], 1, w.peak[kMirrorT], ev->has_normal && in[0]);
    w.z[kYoung] = sum_rows(&w.real[rYoung], 1, w.peak[kYoung], in[0]);
    w.z[kPrivateN] = sum_rows(&w.real[rPrivate], 1, w.peak[kPrivateN], ev->has_normal && in[1]);
    w.z[kArtBoth] = sum_rows(w.art[kBoth], kVersions, w.peak[kArtBoth], ev->has_normal);
    w.z[kArtTumour] = sum_rows(w.art[kTumourOnly], kVersions, w.peak[kArtTumour], in[0]);
    w.z[kArtNormal] = sum_rows(w.art[kNormalOnly], kVersions, w.peak[kArtNormal], ev->has_normal && in[1]);
    w.z[kHet] = sum_rows(&w.real[rHet], 1, w.peak[kHet]);
    w.z[kHom] = sum_rows(&w.real[rHom], 1, w.peak[kHom]);
    w.z[kMosaic] = sum_rows(&w.real[rMosaic], 1, w.peak[kMosaic], ev->has_normal);
    // inherited, on some of the copies stacked here: the tumour has the normal's odds, times what a change in the
    // number of copies does to them, as heterozygous sites show it
    w.z[kCopies] = kNone;
    w.peak[kCopies] = 0;
    if (n[1] > 0) {
        double stack = L[1].stacked;
        Row x;
        double unused_peak;
        stack += code[1];
        if (n[0] > 0) {
            stack += code[0];
            const double odds = (k[1] + .5) / (r[1] + .5), loose = 1 / (k[1] + .5) + 1 / (r[1] + .5),
                         mean = L[0].expect / n[0],
                         top = (k[0] > 0 ? k[0] * std::log(k[0] / n[0]) : 0) +
                               (r[0] > 0 ? r[0] * std::log(r[0] / n[0]) : 0);
            for (int g = 0; g < kRow; ++g) {
                const double f = kFraction[g], o = odds * f / (1 - f), W = cell_width[g] / (f * (1 - f));
                double p = o / (1 + o);
                p += (1 - p) * mean;
                p = p < 1e-9 ? 1e-9 : p > .999 ? .999 : p;
                const double t = 1.0 / (1.0 + n[0] * (W * W / 12 + loose) * p * (1 - p));
                x[g] =
                    log_het_t[g] + top + (k[0] * quick_log(p) + r[0] * quick_log(1 - p) - top) * t + .5 * quick_log(t);
            }
            stack += sum_rows(&x, 1, unused_peak);
        }
        w.z[kCopies] = stack + std::log(std::max(1e-300, stack_of(n[0], n[1]).rate)) + log_spec_g[c] +
                       log_ctx_g[static_cast<size_t>(channel_of(s))] + m_any;
    } else if (!ev->has_normal && n[0] > 0 &&
               (n[0] >= 1.35 * usual_tumour || L[0].partners > 0 || s.copy > 0 || (s.cell % 4) > 0)) {
        const double stack = L[0].stacked + code[0];
        w.z[kCopies] = stack + std::log(std::max(1e-300, stack_of(n[0], n[0]).rate)) + log_spec_g[c] +
                       log_ctx_g[static_cast<size_t>(channel_of(s))] + m_any;
    }
    w.total = log_sum(w.z, kExplanations);
    judge_by_others(w);
}
// What a site itself has taught about the somatic rate must not decide it. With L the weight of a fraction against all
// other explanations, and S the events counted there, this site's own share p among them, the share it gets from the
// other sites is p = L / (Q + L / S), where Q = 1 / (1 - sum of p): one unknown, between 1 and what it would be with
// its own share.
inline void NoiseField::judge_by_others(Work& w) const {
    w.others = log_sum(w.z + 1, kExplanations - 1);
    const double others = w.others, most = w.total - others;
    if (!(most > 1e-3)) return;
    double y[kGrid], p[kGrid] = {}, lo = 0, hi = most;
    const double up = w.peak[kSomatic] - others;
    for (int g = 0; g < kGrid; ++g)
        y[g] = w.real[rSomatic][g] > 0 ? log_count[g] - up - std::log(w.real[rSomatic][g]) : 1e300;
    for (int i = 0; i < 60 && hi - lo > 1e-9 * (1 + hi); ++i) {
        const double q = .5 * (lo + hi);
        double sum = 0;
        for (int g = 0; g < kGrid; ++g)
            if (y[g] < 1e299) sum += p[g] = count[static_cast<size_t>(g)] / (1 + std::exp(std::min(700.0, q + y[g])));
        (sum > -std::expm1(-q) ? lo : hi) = q;
    }
    const double q = .5 * (lo + hi);
    w.z[kSomatic] = q > 0 ? others + q + std::log(std::max(1e-300, -std::expm1(-q))) : kNone;
    w.total = others + q;
    w.peak[kSomatic] = w.total;
    for (int g = 0; g < kGrid; ++g) w.real[rSomatic][g] = p[g];
}
// The same arithmetic, four numbers at a time where the processor can: the results are identical.
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
__attribute__((target("avx2"))) inline void NoiseField::explain_wide(const Site& s, const std::array<Library, 2>& L,
                                                                     Work& w) const {
    explain_body(s, L, w);
}
inline void NoiseField::explain(const Site& s, const std::array<Library, 2>& L, Work& w) const {
    static const bool wide = __builtin_cpu_supports("avx2");
    wide ? explain_wide(s, L, w) : explain_body(s, L, w);
}
#else
inline void NoiseField::explain(const Site& s, const std::array<Library, 2>& L, Work& w) const {
    explain_body(s, L, w);
}
#endif

inline void NoiseField::tally(const Site& s, const std::array<Library, 2>& L, const Work& w, double weight,
                              Posterior& q, Tally& t) const {
    double p[kExplanations], by_class[kNoiseClasses] = {};
    // An unadmitted somatic population takes nothing from the others.
    const double rest = admitted ? w.total : w.others;
    for (int e = 0; e < kExplanations; ++e) {
        p[e] = std::exp(w.z[e] - (e == kSomatic ? w.total : rest));
        q.p[e] = e == kSomatic && !admitted ? 0.0f : static_cast<float>(p[e]);
        p[e] *= weight;
    }
    bool to_germ_like = false, to_bal_het = false;
    double to_odd_w = 1.0;
    if (!ev->has_normal && s.k[0] + s.r[0] > 0) {
        const bool lost = lost_copy(s), known = s.pop_af >= .005f || s.in_pon;
        const AsInherited as = as_inherited(s);
        to_germ_like = known || std::max(as.het, as.hom) > .01 || 10 * s.k[0] >= 9 * (s.k[0] + s.r[0]);
        to_odd_w = known ? 0.0 : list.at(place_of(s)).surely_new(as, lost);
        const auto i = static_cast<size_t>(std::max<int32_t>(0, s.seg));
        to_bal_het = !lost && (i >= ev->seg_mu.size() || ev->seg_mu[i] <= .525) && inherited_like(s.k[0], s.k[0] + s.r[0]) && s.r[0] > 0;
    }
    const bool deep = s.k[0] + s.r[0] >= callable_depth() && (!ev->has_normal || s.k[1] + s.r[1] >= callable_depth()),
               plain_sight = ev->has_normal ? inherited_like(s.k[1], s.k[1] + s.r[1]) : to_germ_like,
               odd = !plain_sight,
               telling = ev->has_normal ? !may_be(s.k[1], s.k[1] + s.r[1]) : !to_germ_like;  // telling: neither does it look inherited, nor would an
                                                            // inherited allele be missed that often
    const size_t c = s.cls;
    const auto scale = [&](int e) {
        return w.peak[e] < -1e299 ? 0.0 : weight * std::exp(w.peak[e] - (e == kSomatic ? w.total : rest));
    };
    const double w_b = per_cluster(L[0], &L[1]), w_t = per_cluster(L[0]), w_n = per_cluster(L[1]),
                 whole_cluster[kStates] = {
                     w_b, w_t,
                     w_n};  // sites on the same molecules are one event: what is learned about events counts it once
    for (int st = 0; st < kStates; ++st) {
        if (p[kArtBoth + st] < 1e-12 * weight) continue;
        const double u = scale(kArtBoth + st);
        for (int v = 0; v < kVersions; ++v) {
            const int k = kVersionClass[v], ax = kClass[k].axis;
            const size_t kk = static_cast<size_t>(k), ss = static_cast<size_t>(st);
            double art_w = !deep ? 0.0 : (k > 0 ? 1.0 : (ev->has_normal ? (odd ? 1.0 : 0.0) : to_odd_w));
            // Without a normal nothing proves an artifact but its own marks. All of them tell how many there are, but only those that a
            // new allele would explain less well tell what they look like: learned from the others too, a kind of artifact comes to look
            // like the tumour's variants, and takes all of them where these are the most of what is seen
            const double proof = ev->has_normal ? 1.0 : -std::expm1(std::min(0.0, w.as_new - w.as_artifact[v]));
            const bool teaches = art_w > 0.0;
            const double* x = w.art[st][v].v;
            const double r = u * lane_sum(x, kGrid);
            const double rw = art_w * r;
            if (teaches)
                for (int g = 0; g < kGrid; ++g) t.art[ss][kk][static_cast<size_t>(g)] += art_w * u * x[g] * whole_cluster[st];
            by_class[k] += r;
            const bool learn_art = !ev->has_normal || st != kTumourOnly;
            if (teaches && learn_art) t.locus[k > 0][s.cell][s.copy] += rw * whole_cluster[st];
            if (teaches) {
                t.cls_a[ss][kk][c] += rw;
                if (learn_art) t.ctx_a[static_cast<size_t>(channel_of(s))] += rw;
                else if (k > 0) t.ctx_t[static_cast<size_t>(channel_of(s))] += rw;
            }
            if (teaches && learn_art && k > 0 && kClass[k].dir) t.available[k][w.share[k]] += rw;
            if (!teaches || r < 1e-3 || ax < 0 || !learn_art)
                continue;  // what artifacts look like is learned where they are proven: in both libraries or in the
                           // normal (or from tumor artifacts when tumor-only)
            double xf[kGrid];
            for (int g = 0; g < kGrid; ++g) xf[g] = x[g] * kF[g];
            const double f = u * lane_sum(xf, kGrid) / r, taught = ev->has_normal ? r : rw * proof;
            for (int l = st == kNormalOnly; l < (ev->has_normal ? 2 : 1); ++l) {
                if (k == 1) {
                    for (int z = 0; z < kLevels[ax]; ++z) {
                        const double pos = bq_pos[l][z];
                        const int i0 = std::min(kLevels[kBaseQ] - 2, std::max(0, static_cast<int>(std::floor(pos))));
                        const double a = std::clamp(pos - i0, 0.0, 1.0);
                        const double add = taught * std::min(.999, f * prefer_bq[l][z]) * w.all[l][ax][z];
                        t.den[1][i0] += (1.0 - a) * add;
                        t.den[1][i0 + 1] += a * add;
                    }
                    for (const auto& g : w.alt[l]) {
                        const int z = level(g.code, ax);
                        const double pos = bq_pos[l][z];
                        const int i0 = std::min(kLevels[kBaseQ] - 2, std::max(0, static_cast<int>(std::floor(pos))));
                        const double a = std::clamp(pos - i0, 0.0, 1.0);
                        const double m = std::min(.999, f * prefer_bq[l][z]);
                        const double add = taught * g.n * m / (m + (1 - m) * g.rate);
                        t.num[1][i0] += (1.0 - a) * add;
                        t.num[1][i0 + 1] += a * add;
                    }
                } else {
                    for (int z = 0; z < kLevels[ax]; ++z) {
                        const int y = kFlip[v] ? 1 - z : z;
                        t.den[k][y] += taught * std::min(.999, f * prefer[k][y]) * w.all[l][ax][z];
                    }
                    for (const auto& g : w.alt[l]) {
                        const int z = level(g.code, ax), y = kFlip[v] ? 1 - z : z;
                        const double m = std::min(.999, f * prefer[k][y]);
                        t.num[k][y] += taught * g.n * m / (m + (1 - m) * g.rate);
                    }
                }
            }
        }
    }
    for (int k = 0; k < kNoiseClasses; ++k) q.kind[k] = static_cast<float>(by_class[k] / weight);
    q.young = 0;
    if (!deep) return;
    t.errors[s.group] += p[kError];
    if (const Level l = stack_of(s.k[0] + s.r[0], ev->has_normal ? (s.k[1] + s.r[1]) : (s.k[0] + s.r[0])); l.rate > 0) {
        t.stack[l.from] += p[kCopies] * l.low * stacked[l.from] / l.rate;
        t.stack[l.from + 1] += p[kCopies] * l.high * stacked[l.from + 1] / l.rate;
    }
    if (s.event[0]) {
        const double gw = ev->has_normal ? 1.0 : to_odd_w;
        if (gw > 0.0) t.gain += gw * weight * std::log1p(std::exp(std::min(700.0, w.z[kSomatic] - w.others)));
    }
    double plain[2];
    const Ride& shown = w.shown;
    const auto& drag = shown.drag;
    const auto& quiet = shown.silent;
    for (int l = 0; l < 2; ++l) {
        const int k = s.k[l], m = L[static_cast<size_t>(l)].linked_n;
        const double b = L[static_cast<size_t>(l)].linked_bg;
        plain[l] = m * std::log(b) + (k - m) * std::log1p(-b);
    }
    // sites on the same molecules are one event: what is learned about events counts it once
    const double germ = p[kHet] + p[kHom], drags = drag[2], plains = plain[0] + plain[1];
    const auto learn = [&](int kind, double prob, double x, double y, const Library& a, const Library* b) {
        if (prob < 1e-6 * weight) return;
        const Met met = meet(kind, quiet[b ? 2 : &a == &L[1]], a, b);
        const double share = kind == kNear ? 1 : per_cluster(a, b), more = 1 / per_cluster(a, b) - 2,
                     r = prob * (kind == kNear ? 1 : met.own) /
                         (1 + std::exp(std::clamp(met.no + y - met.yes - x, -700.0, 700.0)));
        t.some_n[kind] += r * share;
        t.some_d[kind] += prob - r + r * share;
        if (more >= 0) {
            t.more_n[kind] += r * share * more;
            t.more_d[kind] += r * share;
        }
    };
    const auto of_plain = [&](int e, int st) {
        return w.art[st][0].v[0] >= 0 ? scale(e) * lane_sum(w.art[st][0].v, kGrid) : 0.0;
    };
    if (plain_sight) learn(kNear, germ, drags, plains, L[0], &L[1]);
    {
        const double fw = ev->has_normal ? (odd ? 1.0 : 0.0) : to_odd_w;
        if (fw > 0.0) {
            learn(kForeign, fw * of_plain(kArtBoth, kBoth), drags, plains, L[0], &L[1]);
            learn(kForeign, fw * of_plain(kArtTumour, kTumourOnly), drag[0], plain[0], L[0], nullptr);
        }
    }
    learn(kDamage, std::max(0.0, p[kArtBoth] - of_plain(kArtBoth, kBoth)), drags, plains, L[0], &L[1]);
    learn(kDamage, p[kArtNormal], drag[1], plain[1], L[1], nullptr);
    if (plain_sight || !ev->has_normal) {
        const double u = scale(kHet), all_half = lane_sum(w.half.v, kGrid);
        for (int g = 0; g < kGrid; ++g) {
            t.het[static_cast<size_t>(g)] += u * w.real[rHet][g];
            if (ev->has_normal)
                t.half[static_cast<size_t>(g)] += p[kHet] * w.two * w.half[g] / all_half;
            else if (to_bal_het)
                t.half[static_cast<size_t>(g)] += u * w.real[rHet][g];
        }
        t.hom += p[kHom];
        t.cls_g[c] += germ;
        t.ctx_g[static_cast<size_t>(channel_of(s))] += germ;
    }
    if (s.event[0]) {
        const double us = scale(kSomatic), um = scale(kMirrorT),
                     both_copies = gone.empty() ? 1.0 : 1 - gone[static_cast<size_t>(s.place)],
                     som_w = ev->has_normal ? ((odd && telling) ? 1.0 : 0.0) : to_odd_w;
        double strays = 0, sum = 0;
        for (int g = 0; g < kGrid; ++g) {
            const double x = som_w > 0.0
                                 ? som_w * us * w.real[rSomatic][g] * both_copies
                                 : 0.0;  // whatever may be inherited teaches nothing about somatic variants
            strays += w.real[rSomatic][g] * w.leaked[g];
            sum += w.real[rSomatic][g];
            t.som[static_cast<size_t>(g)] += x;
            t.found[static_cast<size_t>(g)] += us * w.real[rSomatic][g];
            if (ev->has_normal ? odd : (som_w > 0.0)) t.som_all += (ev->has_normal ? 1.0 : som_w) * us * w.real[rSomatic][g] * both_copies;
            t.both_t[static_cast<size_t>(g)] += (admitted ? x : 0.0) + um * w.real[rMirror][g];
        }
        if (som_w > 0.0) {
            t.cls_s[c] += som_w * p[kSomatic] * both_copies;
            t.ctx_s[static_cast<size_t>(channel_of(s))] += som_w * p[kSomatic] * both_copies;
        }
        q.own = static_cast<float>(sum > 0 ? std::max(0.0, s.k[1] - strays / sum) : s.k[1]);
    }
    if (!ev->has_normal && to_odd_w > 0.0 && s.event[0]) {
        // Normalize against w.total once somatic is admitted so real clonal/subclonal somatic SNVs never inflate kYoung (t.priv)
        const double y_den = admitted ? w.total : rest;
        const double uy = w.peak[kYoung] < -1e299 ? 0.0 : to_odd_w * weight * std::exp(w.peak[kYoung] - y_den);
        const double py = to_odd_w * std::exp(w.z[kYoung] - y_den);
        for (size_t g = 0; g < kGrid; ++g) t.priv[g] += uy * w.real[rYoung][g];
        t.cls_n[c] += py;
    }
    if (odd && s.event[1]) {
        const double u = scale(kPrivateN);
        double all = 0, few = 0;
        for (size_t g = 0; g < kGrid; ++g) {
            const double x = u * w.real[rPrivate][g];
            t.priv[g] += x;
            all += x;
            few += x * young[g] / private_n[g];
        }
        q.young = all > 0 ? static_cast<float>(few / all) : 0.0f;
        t.cls_n[c] += p[kPrivateN];
    }
    {
        const double mw = ev->has_normal ? (odd ? 1.0 : 0.0) : to_odd_w;
        if (mw > 0.0) {
            const double u = mw * scale(kMosaic);
            for (int g = 0; g < kGrid; ++g) t.mos[static_cast<size_t>(g)] += u * w.real[rMosaic][g];
            t.cls_m[c] += mw * p[kMosaic];
        }
    }
}

// germline alleles, in plain sight or not
inline void NoiseField::fit_germline(const Tally& t, bool looked) {
    het_depth.fill(0);
    if (looked) {
        for (size_t i = 0; i < ev->sites.size(); ++i) {
            const Site& s = ev->sites[i];
            const int hl = ev->has_normal ? 1 : 0;
            const int n = s.k[hl] + s.r[hl];
            if (n < 256 && inherited_like(s.k[hl], n))
                het_depth[static_cast<size_t>(n)] += static_cast<double>(post[i].p[kHet]);
        }
    }
    fit_uneven(t.half);
    double all = 0, classed = 0, b6 = 0;
    for (double x : t.het) all += x;
    for (size_t g = 0; g < kGrid; ++g) het_t[g] = (t.het[g] + prior_weight() * prior[g]) / (all + prior_weight());
    {
        double gone = 0;
        for (size_t g = 0; kF[g] < .04; ++g) gone += t.het[g];
        const double p = (gone + .005 * prior_weight()) / (all + prior_weight());
        loss = p / (1 - p);
    }  // heterozygous alleles that the tumour has lost
    {
        const double span = looked ? callable : 0, few = prior_weight() / kInherited;
        log_het = std::log((all + prior_weight()) / (span * (whole * like_het + .5 * (1 - whole) * like_hom) + few));
        log_hom = std::log((t.hom + prior_weight()) / (span * like_hom + few));
    }  // held to what is usual as if by ten of them
    for (size_t c = 0; c < kClasses6; ++c) {
        classed += t.cls_g[c];
        b6 += bases6[c];
    }
    for (size_t c = 0; c < kClasses6; ++c)
        spec_g[c] = (t.cls_g[c] + prior_weight() * bases6[c] / b6) / (classed + prior_weight());
}

// how many real variants a part of the cells of both samples has
inline void NoiseField::fit_mosaic(const Tally& t) {
    double met = 0;
    fit.mosaic = 0;
    for (size_t g = 0; g < kGrid; ++g) {
        fit.mosaic += t.mos[g];
        met += neutral[g] * detect_m[g] * unclear(kF[g]);
    }
    for (size_t g = 0; g < kGrid; ++g) mosaic[g] = (fit.mosaic + 1) / (callable * met) * neutral[g];
}

// How the tumour's depth over the normal's differs from place to place, by all molecules' places
inline void NoiseField::compare_depths() {
    struct Ratio {
        double x, weight, chance;
    };
    std::vector<Ratio> all;
    double sum = 0;
    for (const DepthCell& c : depth_cells) {
        const double t = cell_depth[c.t], n = cell_depth[c.n];
        if (t <= 0 || n <= 0) continue;
        all.push_back({std::log((t + .5) / (n + .5)), c.positions * (t + n), 1 / (t + .5) + 1 / (n + .5)});
        sum += all.back().weight;
    }
    if (all.empty()) return;
    const auto middle = [&](auto&& of) {
        std::sort(all.begin(), all.end(), [&](const Ratio& a, const Ratio& b) { return of(a) < of(b); });
        double below = 0;
        for (const Ratio& r : all)
            if ((below += r.weight) >= .5 * sum) return of(r);
        return of(all.back());
    };
    usual_ratio = middle([](const Ratio& r) { return r.x; });
    const double off = 1.4826 * middle([this](const Ratio& r) { return std::abs(r.x - usual_ratio); }),
                 chance = middle([](const Ratio& r) { return r.chance; });
    ratio_spread = std::max(0.0, off * off - chance);
}
// How much of the normal is the tumour's DNA. Learned from round to round it would not be found: in a deep normal a
// somatic allele then shows on so many molecules that none looks somatic until that share is known. So once everything
// has settled all shares are tried, each with the rates that go best with it: those of somatic variants, and of
// whatever else would claim an event of both libraries: artifacts, variants of some cells, stacked copies. Every place
// counts where the tumour's molecules alone would convince in a typical tumour. What the normal has to say there is of
// three kinds:
// - No inherited allele would show like this, or be missed like this. Then the somatic explanation competes with all
// others.
// - The allele may be inherited. Others may hide among those: as many are due there as the share and the rates say, and
// there are only as many places as there are.
// - Both libraries show it and nothing else explains it, whatever it is. How far apart the shares of both are in such
// events is learned without a leak: the farther, the rarer. Only a leak makes many of one distance and fewer of either
// side of it. Beforehand one normal in twenty has some of the tumour's DNA, any share alike. Returned: whether the
// share has changed
inline bool NoiseField::find_leak() {
    constexpr double kTypicalRate = 1e-6, kUncommon = .05;  // somatic variants of a typical tumour, by position
    constexpr int kAbove = 6, kApart = kAbove + kFaint;
    constexpr double kFaintest = 3e-4, kStep = .35;  // the normal's shares by steps of kStep in their logarithm, and
                                                     // how far below the tumour's: from kAbove steps above on
    constexpr int kRivals = 3;
    constexpr int kRival[kRivals] = {kArtBoth, kMosaic, kCopies};
    // The fit revisits each event many times. Keep only the interval of
    // fractions accepted by the likelihood calculation below. The other
    // library contributes a second curve only when it shows the allele.
    struct Told {
        double weight, base, rival[kRivals];
        int from, to;
        size_t offset;
        int width() const { return to - from; }
    };
    struct Curves {
        Beside beside;
        int deep[2];
        const double* says;
    };
    struct Page {
        std::vector<Told> events;
        std::vector<Curves> curves;
        std::vector<double> data;
    };
    constexpr size_t step_size = 4096;
    std::vector<Page> pages((ev->sites.size() + step_size - 1) / step_size);
    struct List {
        Spectrum alike{};
        double outside[kRivals] = {}, all[kRivals] = {};
        List& operator+=(const List& o) {
            for (size_t g = 0; g < kGrid; ++g) alike[g] += o.alike[g];
            for (int c = 0; c < kRivals; ++c) {
                outside[c] += o.outside[c];
                all[c] += o.all[c];
            }
            return *this;
        }
    };  // events of the rivals, outside the places that count here and in all
    for (int f = 0; f < kFaint; ++f) {
        const double share = odd.share[f] = std::min(.97, kFaintest * std::exp(kStep * f));
        odd.law[static_cast<size_t>(f)].set(share, .2);  // wide enough to leave no gap between two of them
        double none[2] = {};
        for (int d = 0; d < kDepthBins; ++d)
            if (margin[1][d] > 0)
                none[may_be(0, static_cast<int>(std::lround(cell_depth[d])))] +=
                    margin[1][d] / positions * std::exp(cell_depth[d] * std::log1p(-share));
        odd.shown[f] = std::max(0.0, told(share) - none[0]);
        odd.dark[f] = std::max(0.0, 1 - told(share) - none[1]);
    }
    compare_depths();
    prepare();
    const List all_told = block_sum(
        static_cast<int64_t>(ev->sites.size()), nt, List{},
        [&](int64_t lo, int64_t hi, List& own) {
            Page& page = pages[static_cast<size_t>(lo) / step_size];
            Work w;
            for (int64_t i = lo; i < hi; ++i) {
                const size_t j = static_cast<size_t>(i);
                const Site& s = ev->sites[j];
                const int all = s.k[1] + s.r[1];
                explain(s, lib[j], w);
                double claimed[kRivals];
                for (int c = 0; c < kRivals; ++c) {
                    claimed[c] = std::exp(w.z[kRival[c]] - w.total);
                    own.all[c] += claimed[c];
                    own.outside[c] += claimed[c];
                }
                if (!s.event[0] || !all) continue;
                const double both_copies = gone.empty() ? 1.0 : 1 - gone[static_cast<size_t>(s.place)];
                if (inherited_like(s.k[1], all) ||
                    may_be(s.k[1], all)) {  // of these only their number at every share of the tumour's molecules
                                            // counts, if they are as a heterozygous allele is
                    if (s.k[1] * std::log1p(-1e-3) + s.r[1] * std::log(1e-3) > -all * std::log(2.0)) continue;
                    if (!s.k[1] && w.convinces + std::log(kTypicalRate) < 0) continue;
                    double y[kGrid], top = -1e300, sum = 0;
                    for (int g = 0; g < kGrid; ++g)
                        top = std::max(top, y[g] = s.k[0] * std::log(kF[g]) + s.r[0] * std::log1p(-kF[g]));
                    for (double& x : y) sum += x = std::exp(x - top);
                    for (size_t g = 0; g < kGrid; ++g) own.alike[g] += both_copies * y[g] / sum;
                    continue;
                }
                if (w.convinces + std::log(kTypicalRate) < 0) continue;
                const double rest = log_sum(w.z + 1, kExplanations - 1);
                double top = -1e300;
                for (int g = 0; g < kGrid; ++g) top = std::max(top, w.says[g]);
                Told x{};
                x.weight = both_copies;
                x.from = kGrid;
                x.base = 1;
                for (int c = 0; c < kRivals; ++c) {
                    x.base -= x.rival[c] = std::exp(w.z[kRival[c]] - rest);
                    own.outside[c] -= x.weight * claimed[c];
                }
                x.base = std::max(x.base, 1e-12);
                for (int g = 0; g < kGrid; ++g) {
                    if (w.says[g] < top - 14) continue;
                    x.from = std::min(x.from, g);
                    x.to = g + 1;
                }
                if (x.to < x.from) x.from = x.to;
                x.offset = page.data.size();
                for (int g = x.from; g < x.to; ++g) page.data.push_back(w.says[g] - rest);
                if (s.k[1] > 0) {
                    double by[kFaint];
                    const double most = faintly(w.beside, by);
                    for (int g = x.from; g < x.to; ++g)
                        page.data.push_back(std::exp(std::min(600.0, (w.says[g] - rest) + w.neither + most)));
                    page.data.insert(page.data.end(), by, by + kFaint);
                }
                page.events.push_back(x);
                page.curves.push_back({w.beside, {s.k[0] + s.r[0], all}, nullptr});
            }
        },
        step_size);
    // Each page is now immutable. Join just the descriptors, leaving
    // the arrays in their original allocations. The observed ordering
    // defines the subsequent 256-event sums.
    size_t events = 0, cells = 0;
    for (const Page& page : pages) events += page.events.size();
    std::vector<Told> v;
    std::vector<Curves> curves;
    v.reserve(events);
    curves.reserve(events);
    for (Page& page : pages) {
        for (size_t j = 0; j < page.events.size(); ++j) {
            Told x = page.events[j];
            Curves q = page.curves[j];
            if (!page.data.empty()) q.says = page.data.data() + x.offset;
            x.offset = cells;
            cells += static_cast<size_t>(x.width());
            v.push_back(x);
            curves.push_back(q);
        }
        std::vector<Told>().swap(page.events);
        std::vector<Curves>().swap(page.curves);
    }
    const Spectrum& alike = all_told.alike;
    const int64_t m = static_cast<int64_t>(v.size());
    const double before = leak;
    if (v.empty()) {
        leak = kNoLeak;
        return leak != before;
    }
    // events of no known kind: how common they are at every share of the tumour, and how far below it the normal's is
    const auto usual = [](int b) {
        return std::exp(-kStep / 1.5 * std::abs(b - kAbove));
    };  // by which nothing can be told: 1.5 apart on average
    int bins[kGrid][kFaint];
    for (int g = 0; g < kGrid; ++g)
        for (int f = 0; f < kFaint; ++f)
            bins[g][f] = static_cast<int>(std::lround(std::log(kF[g] / odd.share[f]) / kStep)) + kAbove;
    const auto apart_at = [&](int g, int f) { return bins[g][f]; };
    Spectrum hidden_odd{};
    double apart[kApart], room_odd = 1;
    for (int b = 0; b < kApart; ++b) apart[b] = usual(b);
    odd.at = prior;
    std::vector<double> un(v.size());
    const auto lay_odd = [&] {
        room_odd = 1e4;
        for (int g = 0; g < kGrid; ++g) {
            double sum = 0;
            for (int f = 0; f < kFaint; ++f) {
                const int b = apart_at(g, f);
                sum += odd.mix[g][f] = b >= 0 && b < kApart ? apart[b] : 0.0;
            }
            double seen = 0, hides = 0;
            for (int f = 0; f < kFaint; ++f) {
                odd.mix[g][f] /= std::max(1e-300, sum);
                seen += odd.mix[g][f] * odd.shown[f];
                hides += odd.mix[g][f] * odd.dark[f];
            }
            const double there = callable * odd.at[static_cast<size_t>(g)] * detect_s[0][static_cast<size_t>(g)];
            hidden_odd[static_cast<size_t>(g)] = there * hides;
            room_odd += there * (seen + hides);
        }
        NOISE_OMP(omp parallel for schedule(static) num_threads(nt))
        for (int64_t i = 0; i < m; ++i) {
            const Told& x = v[static_cast<size_t>(i)];
            double z = 0;
            const Curves& h = curves[static_cast<size_t>(i)];
            if (h.beside.k > 0)
                for (int g = x.from; g < x.to; ++g) {
                    const double* other = h.says + x.width();
                    const double* by = other + x.width();
                    double y = 0;
                    for (int f = 0; f < kFaint; ++f) y += odd.mix[g][f] * by[f];
                    z += odd.at[static_cast<size_t>(g)] * other[g - x.from] * y;
                }
            un[static_cast<size_t>(i)] = z;
        }
    };
    // rates of somatic variants by share, of events of no known kind, and of the rivals against those of the fit
    constexpr int kRates = kGrid + 1 + kRivals;
    using Rates = std::array<double, kRates>;
    Rates now;
    std::copy(somatic.begin(), somatic.end(), now.begin());
    now[kGrid] = 1 / callable;
    std::fill(now.begin() + kGrid + 1, now.end(), 1.0);
    Spectrum room, seen{};
    for (size_t g = 0; g < kGrid; ++g) room[g] = callable * whole * detect_s[0][g] + 1e4;
    struct Part {
        Rates seen{};
        double gain = 0, apart[kApart] = {};
        Spectrum odd{};
        Part& operator+=(const Part& o) {
            for (size_t c = 0; c < kRates; ++c) seen[c] += o.seen[c];
            for (size_t g = 0; g < kGrid; ++g) odd[g] += o.odd[g];
            for (int b = 0; b < kApart; ++b) apart[b] += o.apart[b];
            gain += o.gain;
            return *this;
        }
    };
    std::vector<double> y(cells);
    std::vector<Leaked> law;
    double hidden[kGrid] = {};
    // log likelihood of all these places with some rates, which are then moved to what the places say
    const auto turn = [&](Rates& p, bool learn) {
        const Part all = block_sum(
            m, nt, Part{},
            [&](int64_t lo, int64_t hi, Part& o) {
                for (int64_t i = lo; i < hi; ++i) {
                    const Told& x = v[static_cast<size_t>(i)];
                    double part[kRates], z = x.base;
                    for (int g = x.from; g < x.to; ++g) z += part[g] = p[static_cast<size_t>(g)] * y[x.offset + static_cast<size_t>(g - x.from)];
                    z += part[kGrid] = p[kGrid] * un[static_cast<size_t>(i)];
                    for (int c = 0; c < kRivals; ++c)
                        z += part[kGrid + 1 + c] = p[static_cast<size_t>(kGrid + 1 + c)] * x.rival[c];
                    o.gain += x.weight * std::log(z);
                    const double q = x.weight / z;
                    for (int g = x.from; g < x.to; ++g) o.seen[static_cast<size_t>(g)] += q * part[g];
                    for (size_t c = kGrid; c < kRates; ++c) o.seen[c] += q * part[c];
                    if (learn && part[kGrid] > 1e-9 * z) {
                        const double* other = curves[static_cast<size_t>(i)].says + x.width();
                        const double* by = other + x.width();
                        for (int g = x.from; g < x.to; ++g)
                            for (int f = 0; f < kFaint; ++f)
                                if (const double c = q * p[kGrid] * odd.at[static_cast<size_t>(g)] * other[g - x.from] *
                                                     odd.mix[g][f] * by[f];
                                    c > 0) {
                                    o.odd[static_cast<size_t>(g)] += c;
                                    o.apart[apart_at(g, f)] += c;
                                }
                    }
                }
            },
            256);
        double sum = all.gain - p[kGrid] * room_odd, odds = all.seen[kGrid];
        for (size_t g = 0; g < kGrid; ++g) {
            const double due = p[g] * room[g] * hidden[g], due_odd = p[kGrid] * hidden_odd[g];
            sum -= p[g] * room[g];
            seen[g] = all.seen[g];
            if (alike[g] > 0) {
                sum += alike[g] * std::log1p((due + due_odd) / alike[g]);
                const double part = alike[g] / (alike[g] + due + due_odd);
                seen[g] += part * due;
                odds += part * due_odd;
            }
        }
        Spectrum n, rate;
        for (size_t g = 0; g < kGrid; ++g) n[g] = seen[g] + prior_weight() * prior[g];
        share_out(n, prior_weight(), room, rate);
        std::copy(rate.begin(), rate.end(), p.begin());
        for (int c = 0; c < kRivals; ++c) {
            double& often = p[static_cast<size_t>(kGrid + 1 + c)];
            const double others = std::max(0.0, all_told.outside[c]) + 1;
            sum += others * std::log(often) - (all_told.all[c] + 1) * often;
            often = (others + all.seen[static_cast<size_t>(kGrid + 1 + c)]) / (all_told.all[c] + 1);
        }
        if (learn) {
            double weight[kApart], n[kApart], falls[kApart], all_n = 0, of = 0;
            for (int b = 0; b < kApart; ++b) of += usual(b);
            for (int b = 0; b < kApart; ++b) {
                weight[b] = 1e-3;
                for (int g = 0; g < kGrid; ++g)
                    for (int f = 0; f < kFaint; ++f)
                        if (apart_at(g, f) == b)
                            weight[b] +=
                                odd.at[static_cast<size_t>(g)] * detect_s[0][static_cast<size_t>(g)] * odd.shown[f];
                n[b] = (all.apart[b] + prior_weight() * usual(b) / of) / weight[b];
            }
            std::copy(n, n + kApart, falls);
            monotone(falls + kAbove, weight + kAbove, kApart - kAbove, -1);
            monotone(n, weight, kAbove + 1, 1);
            for (int b = 0; b < kApart; ++b) all_n += apart[b] = b < kAbove ? std::min(n[b], falls[kAbove]) : falls[b];
            for (double& x : apart) x /= all_n;
            double s = 0;
            for (size_t g = 0; g < kGrid; ++g)
                s += odd.at[g] = (all.odd[g] + prior_weight() * prior[g]) / (all.seen[kGrid] + prior_weight());
            for (double& x : odd.at) x /= s;
            lay_odd();
        }
        p[kGrid] = (odds + 1) / room_odd;
        return sum;
    };
    // the best log likelihood with some share. Two explanations that are nearly as good as each other settle slowly, so
    // steps are drawn out as far as the last two of them say
    constexpr int kMostTurns = 300;
    constexpr double kSettled = .01;
    const auto with = [&](double share) {
        spread_leak(share, law);
        for (int g = 0; g < kGrid; ++g) hidden[g] = std::max(0.0, 1 - told(share * kF[g]));
        NOISE_OMP(omp parallel for schedule(dynamic, 16) num_threads(nt))
        for (int64_t i = 0; i < m; ++i) {
            const Told& x = v[static_cast<size_t>(i)];
            const Curves& h = curves[static_cast<size_t>(i)];
            const int place = share > kNoLeak ? place_of(h.deep[0], h.deep[1]) : kPlaces / 2;
            for (int g = x.from; g < x.to; ++g)
                y[x.offset + static_cast<size_t>(g - x.from)] = std::exp(std::min(
                    600.0, h.says[g - x.from] + leaked_there(h.beside, law[static_cast<size_t>(place * kGrid + g)]).log_gain));
        }
    };
    const auto gain = [&](double share) {
        with(share);
        double last = turn(now, false);
        for (int turns = 0; turns < kMostTurns; turns += 3) {
            const Rates a = now;
            turn(now, false);
            const Rates b = now;
            const double plain = turn(now, false);
            double first = 0, change = 0;
            for (size_t c = 0; c < kRates; ++c) {
                const double w = c < kGrid    ? b[c] * room[c]
                                 : c == kGrid ? b[c] * room_odd
                                              : b[c] * (all_told.all[c - kGrid - 1] + 1),
                             d = std::log(b[c] / a[c]), e = std::log(now[c] / b[c]) - d;
                first += w * d * d;
                change += w * e * e;
            }
            const double far = change > 0 ? std::clamp(std::sqrt(first / change), 1.0, 256.0) : 1.0;
            Rates x;
            for (size_t c = 0; c < kRates; ++c) {
                const double d = std::log(b[c] / a[c]), e = std::log(now[c] / b[c]) - d;
                x[c] = std::max(1e-300, a[c] * std::exp(std::clamp(2 * far * d + far * far * e, -50.0, 50.0)));
            }
            const double drawn = turn(x, false);
            if (drawn > plain) now = x;
            const double reached = std::max(drawn, plain);
            if (reached - last < kSettled) return reached;
            last = reached;
        }
        return last;
    };
    const auto learn_odd = [&](double share) {
        with(share);
        lay_odd();
        double last = -1e300;
        for (int turns = 0; turns < kMostTurns; ++turns) {
            const double z = turn(now, true);
            if (turns > 10 && std::abs(z - last) < kSettled) break;
            last = z;
        }
    };
    learn_odd(before);
    constexpr double kLeastSpread = .05;
    constexpr int kTried = 48;
    const double lowest_tried = std::log(5e-4), step = (std::log(.5) - lowest_tried) / (kTried - 1);
    double best = before;
    if (before <= kNoLeak) {
        leak_spread = std::sqrt(
            kLeastSpread * kLeastSpread + .25 * ratio_spread +
            step * step / 12);  // half of what the depths differ, for it is not known yet how far the share follows
                                // them: from not at all to in proportion; and the step to the next share
        double says[kTried], most = -1e300, none = gain(kNoLeak);
        best = kNoLeak;
        for (int i = kTried - 1; i >= 0; --i) {
            const double share = std::exp(lowest_tried + i * step), z = says[i] = gain(share);
            if (z > most) {
                most = z;
                best = share;
            }
        }
        none = std::max(none,
                        gain(kNoLeak));  // the same from where the least share has left the rates: two ways to the best
        // Identical-sample / shared-paralog null (VAF_N == VAF_T, share = 1.0): genuine TiN must beat BOTH
        // zero contamination (kNoLeak) AND equal-frequency shared variants (1.0) so unbedded off-target paralogs
        // cannot pin leak at the 0.50 ceiling.
        none = std::max(none, gain(1.0));
        leak_odds = log_sum(says, kTried) - std::log(static_cast<double>(kTried)) - none +
                    std::log(kUncommon / (1 - kUncommon));
        if (leak_odds <= 0) best = kNoLeak;
        if (best <= kNoLeak) return false;
    }
    for (int turns = 0; turns < 2; ++turns) {
        const double at = std::log(best);
        best =
            std::min(.5, std::exp(golden_max([&](double z) { return gain(std::exp(z)); }, at - step, at + step, 10)));
        if (turns) break;
        if (ratio_spread > 0)
            follows = golden_max(
                [&](double z) {
                    follows = z;
                    return gain(best);
                },
                0.0, 1.0, 10);
        leak_spread = std::exp(golden_max(
            [&](double z) {
                leak_spread = std::exp(z);
                return gain(best);
            },
            std::log(kLeastSpread), std::log(.7), 10));
    }
    leak = best;
    learn_odd(leak);
    if (before > kNoLeak) return std::fabs(std::log(leak / before)) > .01;
    std::copy(now.begin(), now.begin() + kGrid, somatic.begin());
    for (size_t g = 0; g < kGrid; ++g) count[g] = seen[g] + prior_weight() * prior[g];
    for (auto& kind : artifact[kBoth])
        for (double& x : kind)
            x = std::max(1e-300, x * now[kGrid + 1]);  // much of what the rivals claimed was not theirs
    for (double& x : mosaic) x *= now[kGrid + 2];
    for (double& x : stacked) x *= now[kGrid + 3];
    return true;
}

inline void NoiseField::maximise(const Tally& t, int iteration) {
    fit_germline(t);
    // ---- lone errors: each is shared among the explanations that predict it, and every explanation pays for the lone
    // errors it predicts ----
    using ByClass = std::array<std::array<Spectrum, kNoiseClasses>, kStates>;
    ByClass got{}, due{};
    Spectrum got_s{}, due_s{}, got_n{}, due_n{};
    const auto mean_pref = [&](int lib_w, int k, int l) {
        return k == 0 ? 1.0 : k >= 8 ? .5 * (prefer[k][0] + prefer[k][1]) : pref_at(lib_w, k, l);
    };
    const auto absent = [](int st, int w) {
        return (st == kTumourOnly && w == 1) || (st == kNormalOnly && w == 0);
    };
    for (int w = 0; w < (ev->has_normal ? 2 : 1); ++w) {
        double alone_s[kGrid];
        others_silent(1, 1, w ? kNormalOnly : kTumourOnly, w, alone_s);
        std::vector<std::array<double, kGrid>> alone(static_cast<size_t>(kStates * kNoiseClasses));
        NOISE_OMP(omp parallel for schedule(dynamic, 1) num_threads(nt))
        for (int i = 0; i < kStates * kNoiseClasses; ++i) {
            const int st = i / kNoiseClasses, k = i % kNoiseClasses;
            if (absent(st, w)) continue;
            double h[2] = {1, 1};
            if (k)
                for (int l = 0; l < 2; ++l) {
                    double a = 0, b = 0;
                    for (int x = 0; x < kLevels[kClass[k].axis]; ++x) {
                        a += level_share[l][kClass[k].axis][x] * mean_pref(l, k, x);
                        b += level_share[l][kClass[k].axis][x];
                    }
                    h[l] = a / std::max(1e-9, b);
                }
            others_silent(h[0], h[1], st, w, alone[static_cast<size_t>(i)].data());
        }
        constexpr int K = kNoiseClasses + 1, cells = kClasses6 * K * kMaxLevels;
        std::array<double, cells> rate{};
        const auto at = [](int c, int k, int l) {
            return static_cast<size_t>((c * K + k) * kMaxLevels + l);
        };
        for (int c = 0; c < kClasses6; ++c) {
            for (size_t g = 0; g < kGrid; ++g)
                rate[at(c, kNoiseClasses, 0)] += kF[g] * alone_s[g] *
                                                 (w ? private_n[g] * relative(spec_n, c)
                                                    : (admitted ? somatic[g] * relative(spec_s, c) : 0.0) +
                                                          (mirror[g] + young[g]) * relative(spec_n, c));
            for (int k = 0; k < kNoiseClasses; ++k) {
                double x = 0;
                for (int st = 0; st < kStates; ++st) {
                    if (absent(st, w)) continue;
                    double y = 0;
                    for (size_t g = 0; g < kGrid; ++g)
                        y += artifact[static_cast<size_t>(st)][static_cast<size_t>(k)][g] * kF[g] *
                             alone[static_cast<size_t>(st * kNoiseClasses + k)][g];
                    x += y * relative(spec_a[static_cast<size_t>(st)][static_cast<size_t>(k)], c);
                }
                for (int l = 0; l < (k ? kLevels[kClass[k].axis] : 1); ++l) rate[at(c, k, l)] = x * mean_pref(w, k, l);
            }
        }
        not_errors[w] = rate;
        struct Share {
            std::array<double, cells> got{}, due{};
            Share& operator+=(const Share& o) {
                for (size_t i = 0; i < cells; ++i) {
                    got[i] += o.got[i];
                    due[i] += o.due[i];
                }
                return *this;
            }
        };
        const auto& v = lone[w];
        const Share s = block_sum(
            static_cast<int64_t>(v.size()), nt, Share{},
            [&](int64_t lo, int64_t hi, Share& o) {
                for (int64_t i = lo; i < hi; ++i) {
                    const Lone& q = v[static_cast<size_t>(i)];
                    double sum = q.rate + rate[at(q.cls, kNoiseClasses, 0)] + rate[at(q.cls, 0, 0)];
                    for (int k = 1; k < kNoiseClasses; ++k) sum += rate[at(q.cls, k, level(q.code, kClass[k].axis))];
                    const double z = q.errors / sum;
                    for (int k = 0; k <= kNoiseClasses; ++k) {
                        const size_t j = at(q.cls, k, k == 0 || k == kNoiseClasses ? 0 : level(q.code, kClass[k].axis));
                        o.got[j] += z;
                        o.due[j] += q.bases;
                    }
                }
            },
            4096);
        for (int c = 0; c < kClasses6; ++c) {
            const size_t j = at(c, kNoiseClasses, 0);
            for (size_t g = 0; g < kGrid; ++g) {
                const double u = lone_scale[w] * kF[g] * alone_s[g] * relative(w ? spec_n : spec_s, c);
                (w ? got_n : got_s)[g] += u * s.got[j];
                (w ? due_n : due_s)[g] += u * s.due[j];
            }
            for (int st = 0; st < kStates; ++st)
                for (int k = 0; k < kNoiseClasses; ++k) {
                    if (absent(st, w)) continue;
                    double a = 0, b = 0;
                    for (int l = 0; l < (k ? kLevels[kClass[k].axis] : 1); ++l) {
                        a += mean_pref(w, k, l) * s.got[at(c, k, l)];
                        b += mean_pref(w, k, l) * s.due[at(c, k, l)];
                    }
                    const size_t ss = static_cast<size_t>(st), kk = static_cast<size_t>(k);
                    const double r = relative(spec_a[ss][kk], c);
                    for (size_t g = 0; g < kGrid; ++g) {
                        const double u = lone_scale[w] * kF[g] * alone[ss * kNoiseClasses + kk][g] * r;
                        got[ss][kk][g] += u * a;
                        due[ss][kk][g] += u * b;
                    }
                }
        }
    }
    // ---- does the sample hold a somatic population at all? log Bayes factor of some rate and spectrum against none
    // ----
    if (!admitted) {
        double gain = t.gain, total = 0, price = 0, p_sum = 0;
        size_t lo_g = 0;
        while (lo_g + 1 < static_cast<size_t>(kHalf) && kF[lo_g] * usual_tumour < 1) ++lo_g;
        for (size_t g = lo_g; g < kGrid; ++g) {
            gain += somatic[g] * (got_s[g] - callable * detect_s[0][g] - due_s[g]);
            total += t.som[g] + somatic[g] * got_s[g];
            p_sum += prior[g];
        }
        const double pt = digamma(total + 1);
        price += gamma_log(total + 1);
        for (size_t g = lo_g; g < kGrid; ++g) {
            const double r = t.som[g] + somatic[g] * got_s[g],
                         a = std::max(1e-3, p_sum > 0 ? prior[g] / p_sum : prior[g]);
            price += gamma_log(a) - gamma_log(a + r) + r * (digamma(a + r) - pt);
        }
        fit.log_evidence = gain - price + .5 * std::log(2 * M_PI / std::max(1.0, total)) -
                           std::log(std::max(1.0, std::log(1e-4 * callable)));
        fit.population = 1 / (1 + std::exp(-std::clamp(fit.log_evidence, -500.0, 500.0)));
    }
    // ---- intensities ----
    fit.somatic = fit.private_normal = 0;
    double tumour_only = 0, private_seen = 0;
    Spectrum own_n{};
    for (double x : t.both_t) tumour_only += x;
    double somatic_seen = 0;
    for (size_t g = 0; g < kGrid; ++g) {
        fit.somatic += t.som[g];
        fit.private_normal += t.priv[g];
        somatic_seen += count[g] = t.som[g] + somatic[g] * got_s[g];
    }
    // How common somatic variants are is told by places where the normal would show an inherited allele. The other
    // places can lower that number, never raise it: there an inherited allele may have been missed. It is held as if by
    // one event to one in ten thousand bases, about the highest of any tumour, its spectrum to what is expected of it
    // as if by ten; count: events at every fraction, those expected included
    double held = 1;
    {
        double all = 0, clear = 0, events = 0, lone_events = 0;
        for (size_t g = 0; g < kGrid; ++g) {
            const double n = count[g] + prior_weight() * prior[g], e = callable * whole * detect_s[0][g];
            events += n;
            all += n * (e * unclear(leak * kF[g]) + due_s[g] + 1e4);
            clear += n * (e * told(leak * kF[g]) + due_s[g] + 1e4);
            lone_events += somatic[g] * got_s[g];
        }
        const double told_rate = (somatic_seen + 1) / (clear / events),
                     all_rate = (t.som_all + lone_events + 1) / (all / events);
        held *= std::min(1.0, all_rate / told_rate);
    }
    {
        Spectrum room;
        for (size_t g = 0; g < kGrid; ++g) {
            count[g] += prior_weight() * prior[g];
            room[g] = callable * whole * detect_s[0][g] * told(leak * kF[g]) + due_s[g] + 1e4;
        }
        share_out(count, prior_weight(), room, somatic);
        for (double& x : somatic) x = std::max(1e-300, x * held);
    }
    // The normal's private events: the smaller the fraction, the more of them, but no more than by the law of growth,
    // which has as many above a fraction f as A / f. Against that law their number never falls with the fraction (most
    // likely such spectrum, one event added). What follows the law from the smallest fraction on are young events, in
    // few cells or few copies; the tumour, grown and copied alike, has as many, and what it shows of that sort is no
    // news
    {
        struct Pool {
            double seen, room;
            int n;
        };
        std::vector<Pool> pool;
        double all = 0;
        size_t y_lo = lowest;
        if (!ev->has_normal) {
            const double min_k = std::max(2.0, static_cast<double>(ev->need[0][static_cast<size_t>(depth_bin(static_cast<uint32_t>(std::max(1.0, usual_tumour))))]));
            y_lo = 0;
            while (y_lo + 1 < static_cast<size_t>(kHalf) && kF[y_lo] * usual_tumour < .95 * min_k) ++y_lo;
        }
        const auto seen_at = [&](size_t g) {
            return ev->has_normal ? ((callable * unclear(kF[g]) + kPrivateBases) * detect_s[1][g] + due_n[g])
                                  : ((callable + kPrivateBases) * detect_s[0][g] + due_s[g]);
        };
        for (size_t g = y_lo; g < kGrid; ++g) all += neutral[g] * seen_at(g);
        for (size_t g = y_lo; g < kGrid; ++g) {
            const double room = neutral[g] * seen_at(g);
            const double missed = ev->has_normal ? (private_n[g] * got_n[g]) : (young[g] * got_s[g]);
            pool.push_back({t.priv[g] + missed + room / std::max(1e-30, all), room, 1});
            while (pool.size() > 1 &&
                   pool[pool.size() - 2].seen * pool.back().room > pool.back().seen * pool[pool.size() - 2].room) {
                const Pool y = pool.back();
                pool.pop_back();
                pool.back().seen += y.seen;
                pool.back().room += y.room;
                pool.back().n += y.n;
            }
        }
        const double A = pool.front().seen / pool.front().room;
        private_seen = 0;
        size_t g = 0;
        for (; g < y_lo; ++g) {
            own_n[g] = 0;
            private_n[g] = A * neutral[g];
        }
        for (const Pool& y : pool)
            for (int i = 0; i < y.n; ++i, ++g) {
                const double r = y.seen / y.room;
                own_n[g] = std::max(0.0, r - A) * neutral[g] * seen_at(g);
                private_seen += own_n[g];
                private_n[g] = r * neutral[g];
            }
        fit.young = 0;
        for (g = 0; g < kGrid; ++g) {
            young[g] = A * neutral[g];
            fit.young += young[g] * callable * (ev->has_normal ? detect_s[1][g] : detect_s[0][g]);
        }
    }
    // The others have mirror images in the tumour, as many, plus one, at fractions known from the normal's as far as
    // those are many
    if (ev->has_normal) {
        Spectrum n, room;
        for (size_t g = 0; g < kGrid; ++g) {
            n[g] = own_n[g] + kPrivateSpectrum * (tumour_only > 1 ? t.both_t[g] / tumour_only : prior[g]);
            room[g] = (callable + kPrivateBases) * detect_s[1][g] + due_n[g];
        }
        share_out(n, kPrivateSpectrum, room, mirror);
    } else {
        mirror.fill(0.0);
    }
    fit_mosaic(t);
    fit_regions(private_seen);
    const double J = prior_weight();
    double b6 = 0;
    for (double x : bases6) b6 += x;
    const auto smooth = [&](const std::array<double, kClasses6>& n, const std::array<double, kClasses6>& parent) {
        double s = 0;
        for (double x : n) s += x;
        std::array<double, kClasses6> o{};
        for (size_t c = 0; c < kClasses6; ++c) o[c] = (n[c] + J * parent[c]) / (s + J);
        return o;
    };
    std::array<double, kClasses6> flat{};
    for (size_t c = 0; c < kClasses6; ++c) flat[c] = bases6[c] / b6;
    spec_s = smooth(t.cls_s, flat);
    spec_n = smooth(t.cls_n, flat);
    spec_m = smooth(t.cls_m, flat);
    fit_contexts(t.ctx_s, t.ctx_g, t.ctx_a, t.ctx_t);
    for (size_t st = 0; st < kStates; ++st) {
        auto n = t.cls_a[st];
        if (ev->has_normal && st == kTumourOnly)
            for (size_t k = 0; k < kNoiseClasses; ++k)
                for (size_t c = 0; c < kClasses6; ++c) n[k][c] = t.cls_a[kBoth][k][c] + t.cls_a[kNormalOnly][k][c];
        std::array<double, kClasses6> all{};
        for (const auto& k : n)
            for (size_t c = 0; c < kClasses6; ++c) all[c] += k[c];
        const auto pool = smooth(all, flat);
        for (size_t k = 0; k < kNoiseClasses; ++k) {
            // Which bases its artifacts change is learned from the tumour's library too. Held to those of the normal's, a kind that
            // only the tumour's library makes would be told from new alleles, whose changes are learned, by the wrong bases
            if (ev->has_normal && st == kTumourOnly && k > 0)
                for (size_t c = 0; c < kClasses6; ++c) n[k][c] += t.cls_a[st][k][c];
            spec_a[st][k] = smooth(n[k], pool);
        }
    }
    for (size_t b = 1; b < kStacks; ++b) stacked[b] = (t.stack[b] + 1) / (stack_room[b] + 1 / kInherited);
    {
        const Company usual[4] = {{}, {.3, .5}, {10. / 11, 10. / 11}, {.003, .3}};
        for (int k = kDamage; k <= kNear; ++k)
            company[k] = {
                (t.some_n[k] + prior_weight() * usual[k].some) / (t.some_d[k] + prior_weight()),
                (t.more_n[k] + prior_weight() * usual[k].more) / (t.more_n[k] + t.more_d[k] + prior_weight())};
    }
    // ---- what artifacts look like: relative visibility by read level, never better for the better read; a class
    // prefers its bad reads at least 20 to 1 ----
    if (iteration >= 2)
        for (int k = 1; k < kNoiseClasses; ++k) {
            const int n = kLevels[kClass[k].axis], dir = kClass[k].dir;
            double w[kMaxLevels], top = 0;
            double* m = prefer[k];
            for (int l = 0; l < n; ++l) {
                m[l] = std::clamp(m[l] * (t.num[k][l] + prior_weight()) / (t.den[k][l] + prior_weight()), 1e-5, 1e5);
                w[l] = t.den[k][l] / std::max(1e-9, m[l]) + 1e-3;
            }
            monotone(m, w, n, dir);
            for (int l = 0; l < n; ++l) top = std::max(top, m[l]);
            for (int l = 0; l < n; ++l) m[l] /= top;
            if (dir == 0 && m[0] < m[1]) std::swap(m[0], m[1]);
            double& good = m[dir < 0 ? n - 1 : dir > 0 ? 0 : 1];
            good = std::min(good, kContrast);
        }
    ByClass exposure{}, events{};
    for (int st : {kBoth, kNormalOnly, kTumourOnly}) {
        const size_t ss = static_cast<size_t>(st);
        fit.artifacts[st] = 0;
        NOISE_OMP(omp parallel for schedule(dynamic, 1) num_threads(nt))
        for (int k = 0; k < kNoiseClasses; ++k) {
            double pd[kGrid];
            detection(visibility(k, 0), visibility(k, 1), st, pd);
            const size_t kk = static_cast<size_t>(k);
            for (size_t g = 0; g < kGrid; ++g) {
                exposure[ss][kk][g] =
                    callable * pd[g] *
                        (st == kTumourOnly || k > 0 ? 1.0 : std::max(.001, unclear(kF[g] * visibility(0, 1)))) +
                    due[ss][kk][g];
                events[ss][kk][g] =
                    t.art[ss][kk][g] + 1 * prior[g] / (3 * kNoiseClasses) + artifact[ss][kk][g] * got[ss][kk][g];
            }
        }
        for (const auto& k : t.art[ss])
            for (double x : k) fit.artifacts[st] += x;
    }
    // an allele at a position holds at most one event, so there are no more than three per base: most likely
    // intensities under that limit
    {
        const auto fill = [&](double limit) {
            double sum = 0;
            for (size_t st : {static_cast<size_t>(kBoth), static_cast<size_t>(kNormalOnly)})
                for (size_t k = 0; k < kNoiseClasses; ++k)
                    for (size_t g = 0; g < kGrid; ++g)
                        sum += (artifact[st][k][g] = events[st][k][g] / (exposure[st][k][g] + limit)) *
                               (st == kNormalOnly ? 1 + ratio[k] : 1.0);
            return sum;
        };
        if (fill(0) > 3) {
            double lo = 0, hi = callable;
            while (fill(hi) > 3) hi *= 2;
            for (int i = 0; i < 60; ++i) {
                const double mid = .5 * (lo + hi);
                (fill(mid) > 3 ? lo : hi) = mid;
            }
            fill(hi);
            fit.crowding = hi / callable;
            for (auto& a : exposure[kTumourOnly])
                for (double& x : a) x += hi;
        } else
            fit.crowding = 0;
    }
    // Reads from elsewhere in the tumour alone: from another person or, where the tumour has more copies, from another
    // place. They come beside the tumour's own: the larger their share, the fewer such alleles, never more. Without
    // that law a crowd of somatic variants on all molecules would teach that reads from elsewhere may be all there is
    {
        struct Pool {
            double seen, room;
            int n;
        };
        std::vector<Pool> pool;
        for (size_t g = 0; g < kGrid; ++g) {
            pool.push_back({events[kTumourOnly][0][g], std::max(1e-300, exposure[kTumourOnly][0][g] * width[g]), 1});
            while (pool.size() > 1 &&
                   pool.back().seen * pool[pool.size() - 2].room > pool[pool.size() - 2].seen * pool.back().room) {
                const Pool y = pool.back();
                pool.pop_back();
                pool.back().seen += y.seen;
                pool.back().room += y.room;
                pool.back().n += y.n;
            }
        }
        size_t g = 0;
        for (const Pool& y : pool)
            for (int i = 0; i < y.n; ++i, ++g)
                artifact[kTumourOnly][0][g] = std::max(1e-300, y.seen / y.room * width[g]);
    }
    for (size_t g = 0; g < kGrid; ++g)
        artifact[kNormalOnly][0][g] =
            std::max(1e-300, artifact[kBoth][0][g] * loss);  // a clean germline allele of both libraries, lost in the
                                                             // tumour as often as heterozygous sites are
    // tumour-only artifacts: as many as in the normal, times a factor common to the library; kinds scatter around it by an
    // amount read off the kinds themselves (Paule-Mandel). Without a normal library, learned directly from exposure.
    if (!ev->has_normal) {
        for (size_t k = 1; k < kNoiseClasses; ++k)
            for (size_t g = 0; g < kGrid; ++g)
                artifact[kTumourOnly][k][g] = std::max(1e-300, events[kTumourOnly][k][g] / std::max(1.0, exposure[kTumourOnly][k][g]));
    } else {
        double r[kNoiseClasses], e[kNoiseClasses], x[kNoiseClasses], v[kNoiseClasses], mu = 0;
        for (size_t k = 1; k < kNoiseClasses; ++k) {
            r[k] = e[k] = 0;
            double m = 0;
            for (size_t g = 0; g < kGrid; ++g) {
                r[k] += t.art[kTumourOnly][k][g] + artifact[kTumourOnly][k][g] * got[kTumourOnly][k][g];
                e[k] += artifact[kNormalOnly][k][g] * exposure[kTumourOnly][k][g];
                m += t.art[kNormalOnly][k][g] + artifact[kNormalOnly][k][g] * got[kNormalOnly][k][g];
            }
            x[k] = std::log((r[k] + .5) / (e[k] + .5));
            v[k] = 1 / (r[k] + .5) + 1 / (m + .5);
        }
        const auto spread = [&](double t2) {
            double sw = 0, sx = 0, q = 0;
            for (int k = 1; k < kNoiseClasses; ++k) {
                sw += 1 / (v[k] + t2);
                sx += x[k] / (v[k] + t2);
            }
            mu = sx / sw;
            for (int k = 1; k < kNoiseClasses; ++k) q += (x[k] - mu) * (x[k] - mu) / (v[k] + t2);
            return q - (kNoiseClasses - 2);
        };
        double lo = 0, hi = spread(0) > 0 ? 30 : 0;
        for (int i = 0; i < 50 && hi > 0; ++i) {
            const double mid = .5 * (lo + hi);
            (spread(mid) > 0 ? lo : hi) = mid;
        }
        const double t2 = .5 * (lo + hi) + 1e-4;
        spread(t2);
        fit.library_ratio = mu;
        fit.library_scatter = std::sqrt(t2);
        for (size_t k = 1; k < kNoiseClasses; ++k) {
            double l = std::log(ratio[k]);
            for (int i = 0; i < 60; ++i) {
                const double q = std::exp(l);
                l += std::clamp((r[k] - q * e[k] - (l - mu) / t2) / (q * e[k] + 1 / t2), -1.0, 1.0);
            }
            ratio[k] = std::exp(l);
            // their fractions: as in the normal, by one event, and as found here
            for (size_t g = 0; g < kGrid; ++g) {
                const double found = t.art[kTumourOnly][k][g] + artifact[kTumourOnly][k][g] * got[kTumourOnly][k][g], usual = artifact[kNormalOnly][k][g] / std::max(1e-300, e[k]);
                artifact[kTumourOnly][k][g] = std::max(1e-300, ratio[k] * e[k] * (found / std::max(1e-300, exposure[kTumourOnly][k][g]) + usual) / (r[k] + 1));
            }
        }
    }
    // ---- where artifacts sit: repeat class with nearby indels, poorly mapped neighbourhood, copied sequence; learned
    // from proven artifacts ----
    {
        double even[kLocusCells];
        std::fill(even, even + kLocusCells, 1.0);
        fit_places(t.locus[0], even, places[0]);
        fit_places(t.locus[1], cell_weight, places[1]);
    }
    if (iteration >= 2) fit_availability(t.available);
    for (int g = 0; g < 3; ++g) fit.error_sites[g] = t.errors[g];
}

// events per callable base by repeat class, mapping and copies, one factor after the other; each is held to 1, an even
// spread, as if by ten events
inline void NoiseField::fit_places(const double (*n)[3], const double* weight, PlaceLaw& law) const {
    double total = 0, all = 0;
    for (size_t c = 0; c < kLocusCells; ++c)
        for (size_t j = 0; j < 3; ++j) total += n[c][j];
    const auto share = [&](size_t c, size_t j) {
        return ev->cell_share[c] * weight[c] * ev->copy_share[c / 12][j] * law(c, j);
    };
    for (int sweep = 0; sweep < 6; ++sweep)
        for (int f = 0; f < 3; ++f) {
            double o[12] = {}, e[12] = {}, sum = 0;
            double* v = f == 0 ? law.repeat.data() : f == 1 ? law.mapping.data() : law.copy.data();
            for (size_t c = 0; c < kLocusCells; ++c)
                for (size_t j = 0; j < 3; ++j) {
                    const size_t i = f == 0 ? c / 4 : f == 1 ? c % 4 : j;
                    const double x = share(c, j);
                    o[i] += n[c][j];
                    e[i] += x / v[i];
                    sum += x;
                }
            for (int i = 0; i < (f == 0 ? 12 : f == 1 ? 4 : 3); ++i)
                v[i] = (o[i] + prior_weight()) / (total * e[i] / sum + prior_weight());
        }
    for (size_t c = 0; c < kLocusCells; ++c)
        for (size_t j = 0; j < 3; ++j) all += share(c, j);
    for (double& x : law.repeat) x /= all;
}

inline void NoiseField::fit_availability(const double (*n)[kShares]) {
    if (ev->probe.empty()) return;
    const double few = prior_weight();
    double all = 0, of_kind[kNoiseClasses] = {};
    for (int k = 1; k < kNoiseClasses; ++k)
        for (int b = 0; b < kShares; ++b) {
            of_kind[k] += n[k][b];
            all += n[k][b];
        }
    std::vector<std::array<uint8_t, kNoiseClasses>> bin(ev->probe.size());
    for (int k = 1; k < kNoiseClasses; ++k) {
        if (!kClass[k].dir) continue;
        const int ax = kClass[k].axis;
        const double good = best_visibility(k);
        double due[kShares] = {}, sum = 0;
        for (size_t i = 0; i < ev->probe.size(); ++i) {
            const Probe& p = ev->probe[i];
            double h = 0, m = 0;
            for (int l = 0; l < kLevels[ax]; ++l) {
                const double x = p.n[static_cast<size_t>(ax)][static_cast<size_t>(l)];
                m += x;
                h += x * (molecules_at[0] * pref_at(0, k, l) + molecules_at[1] * pref_at(1, k, l)) / (molecules_at[0] + molecules_at[1]);
            }
            const int b = bin[i][static_cast<size_t>(k)] =
                static_cast<uint8_t>(share_bin((h - good * m) / (1 - good), m));
            const double x = places[1].repeat[p.cell / 4] * places[1].mapping[p.cell % 4];
            due[b] += x;
            sum += x;
        }
        // more bad reads never make an artifact of bad reads less likely: neighbouring shares that say otherwise are
        // pooled
        struct Pool {
            double events, due;
            int last;
        } pool[kShares];
        int pools = 0;
        for (int b = 0; b < kShares; ++b) {
            const double x = (due[b] + .5 * sum / static_cast<double>(ev->probe.size())) /
                             (sum * (1 + .5 * kShares / static_cast<double>(ev->probe.size())));
            pool[pools++] = {n[k][b] + few * x, x, b};
            for (; pools > 1 &&
                   pool[pools - 1].events * pool[pools - 2].due <= pool[pools - 2].events * pool[pools - 1].due;
                 --pools)
                pool[pools - 2] = {pool[pools - 2].events + pool[pools - 1].events,
                                   pool[pools - 2].due + pool[pools - 1].due, pool[pools - 1].last};
        }
        for (int p = 0, b = 0; p < pools; ++p)
            for (; b <= pool[p].last; ++b) availability[k][b] = pool[p].events / ((of_kind[k] + few) * pool[p].due);
    }
    double seen[kLocusCells] = {},
           weight[kLocusCells] = {};  // what availability already explains of the differences between places
    for (size_t i = 0; i < ev->probe.size(); ++i) {
        double x = all > 0 ? 0 : 1;
        for (size_t k = 1; k < kNoiseClasses; ++k)
            if (kClass[k].dir && all > 0) x += of_kind[k] / all * availability[k][bin[i][k]];
        seen[ev->probe[i].cell] += 1;
        weight[ev->probe[i].cell] += x;
    }
    for (int c = 0; c < kLocusCells; ++c) cell_weight[c] = (weight[c] + few) / (seen[c] + few);
}

// The normal's private events are of two kinds. Mutations of its own cells are spread evenly; their like in the tumour
// are somatic. Others crowd in certain regions, near centromeres above all, where one sample holds copies of a sequence
// that the other lacks; those have mirror images in the tumour that are not somatic. A region is ordinary (one even
// rate) or crowded (a rate of its own, exponential around a mean); the even rate, the share of crowded regions and
// their mean rate are the most likely ones.
inline void NoiseField::fit_regions(double seen, bool learn) {
    const size_t n = ev->place.size();
    if (n < 2 || (!learn && regions[0] <= 0)) return;
    regions_seen = seen;
    std::vector<double> events(n, 0.0), sum_e(n + 1, 0.0), sum_b(n + 1, 0.0), e(n), b(n),
        crowded(n);  // e: events of a region; b: its share of the callable genome
    for (size_t i = 0; i < ev->sites.size(); ++i)
        if (const Site& s = ev->sites[i]; s.event[1])
            events[static_cast<size_t>(s.place)] +=
                static_cast<double>(post[i].p[kPrivateN]) * (1 - static_cast<double>(post[i].young));
    for (size_t i = 0; i < n; ++i) {
        sum_e[i + 1] = sum_e[i] + events[i];
        sum_b[i + 1] = sum_b[i] + ev->place[i];
    }
    for (size_t i = 0, lo = 0, hi = 0; i < n; ++i) {
        while (ev->place_key[lo] < ev->place_key[i] - place_reach()) ++lo;
        while (hi < n && ev->place_key[hi] <= ev->place_key[i] + place_reach()) ++hi;
        e[i] = sum_e[hi] - sum_e[lo];
        b[i] = (sum_b[hi] - sum_b[lo] + 1) / (callable + 1);
    }
    if (regions[0] <= 0) regions = {seen + 1e-3, .1, 10 * (seen + 1e-3)};  // later rounds go on from the last one
    double &even = regions[0], &share = regions[1],
           &mean = regions[2];  // events in a genome that is all ordinary, share of crowded regions, events in a genome
                                // that is all crowded (on average)
    std::vector<double> ways(n);
    for (size_t i = 0; i < n; ++i) ways[i] = gamma_log(e[i] + 1);
    struct Moments {
        double ne = 0, be = 0, nc = 0, bc = 0, k = 0;
        Moments& operator+=(const Moments& o) {
            ne += o.ne;
            be += o.be;
            nc += o.nc;
            bc += o.bc;
            k += o.k;
            return *this;
        }
    };
    for (int round = 0; round < 1000; ++round) {
        const double odds = std::log((1 - share) / share), rate = std::log(even / mean),
                     before[3] = {even, share, mean};
        const Moments m = block_sum(static_cast<int64_t>(n), nt, Moments{}, [&](int64_t lo, int64_t hi, Moments& o) {
            for (int64_t j = lo; j < hi; ++j) {
                const size_t i = static_cast<size_t>(j);
                const double M = mean * b[i];  // ordinary: Poisson; crowded: Poisson with an exponential rate
                const double p = crowded[i] =
                    1 /
                    (1 + std::exp(std::clamp(odds + e[i] * rate - even * b[i] - ways[i] + (e[i] + 1) * std::log1p(M),
                                             -700.0, 700.0)));
                o.ne += (1 - p) * e[i];
                o.be += (1 - p) * b[i];
                o.nc += p * (e[i] + 1) * M / (1 + M);
                o.bc += p * b[i];
                o.k += p;
            }
        });
        if (!learn) break;
        even = (m.ne + 1e-3) / (m.be + 1e-3);
        mean = std::max(even, (m.nc + 1e-3) / (m.bc + 1e-6));
        share = std::clamp(m.k / static_cast<double>(n), 1e-6, .5);
        if (std::max({std::fabs(std::log(even / before[0])), std::fabs(std::log(share / before[1])),
                      std::fabs(std::log(mean / before[2]))}) < 1e-3)
            break;
    }
    fit.crowded_regions = share;
    fit.even_private = even;
    log_region.assign(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        const double M = mean * b[i];
        log_region[i] = std::log((crowded[i] * (e[i] + 1) * M / (1 + M) / b[i] + 1) / (seen + 1));
    }
}

// Molecules from elsewhere come beside a place's own. The tumour has at least one copy of nearly every place, so of its
// own molecules half of the usual depth is due, or more: log of the chance of so few. In about one place of a hundred
// it has none
inline double NoiseField::few_own(double own) const {
    constexpr double kNoCopy = .01;
    const double due = .5 * usual_tumour;
    if (own >= due) return 0;
    double term = std::exp(-due), sum = term;
    for (int i = 1; i <= static_cast<int>(own); ++i) sum += term *= due / i;
    return std::log(kNoCopy + (1 - kNoCopy) * std::min(1.0, sum));
}

// Where the person is heterozygous, for by_neighbours: what the normal shows there
inline void NoiseField::ask_neighbours(const std::vector<std::pair<int64_t, size_t>>& at,
                                       const std::vector<float>& sure) {
    const auto error = [&](size_t i) {
        return 3 * lib[i][1].expect / std::max(1, ev->sites[i].k[1] + ev->sites[i].r[1]);
    };
    beside.assign(ev->sites.size(), 0.f);
    std::vector<Split> splits;
    for (const auto& [key, i] : at)
        if (const Site& s = ev->sites[i]; sure[i] >= .5f)
            splits.push_back({key, {s.k[1], s.r[1]}, static_cast<double>(sure[i]), error(i)});
    if (splits.empty()) return;
    const double far = farthest(ev->shared[1]);
    block_sum(static_cast<int64_t>(ev->sites.size()), nt, 0.0, [&](int64_t lo, int64_t hi, double&) {
        for (int64_t q = lo; q < hi; ++q) {
            const size_t i = static_cast<size_t>(q);
            const Site& s = ev->sites[i];
            const int k = s.k[1], n = k + s.r[1];
            if (k >= kFewSeen || inherited_like(k, n) || s.k[0] < 2) continue;
            const int64_t key = genome_place(s.chrom, s.pos);
            beside[i] = static_cast<float>(
                by_neighbours(splits, ev->shared[1], far, key, key, n, error(i) + 1e-3)[static_cast<size_t>(k)]);
        }
    });
}

// Where a normal has lost one of the person's two copies, as cell lines do and blood sometimes, a heterozygous allele
// is on all of its molecules or on none; one that is on none looks somatic. The losses show at the others: the normal
// has only one allele where the tumour has both. A chromosome is a chain of stretches in one of three states: the
// normal has both copies; there is nothing heterozygous (one copy, or two that are alike); the normal has lost one of
// two. In the last two as many alleles are on all of the normal's molecules; what tells them apart is the tumour. Only
// alleles that the normal shows have a say, so no crowd of somatic variants can pass for a loss.
inline void NoiseField::find_losses() {
    const size_t n = ev->place.size();
    if (!n) return;
    std::vector<std::array<double, 3>> stretch(n), ahead(n);  // log likelihood of what is seen in a stretch, by state
    const double many = std::exp(log_het), alike = std::log(.5) + log_het - log_hom;
    // Alleles on the same molecules have one vote together: by chance all of them may come from one chromosome. Each
    // counts by the share of its molecules that it does not have in common with others
    std::vector<std::pair<int64_t, size_t>> at;
    for (size_t i = 0; i < ev->sites.size(); ++i)
        if (const Site& s = ev->sites[i]; inherited_like(s.k[1], s.k[1] + s.r[1]))
            at.push_back({(static_cast<int64_t>(s.chrom) << 40) + s.pos, i});
    std::sort(at.begin(), at.end());
    const double span = std::max(1.0, ev->span[1]);
    std::vector<float> own(ev->sites.size(), 0.f);
    {
        std::vector<double> sum(at.size() + 1, 0.0);
        const int64_t base = at.empty() ? 0 : at[0].first;
        for (size_t i = 0; i < at.size(); ++i) sum[i + 1] = sum[i] + static_cast<double>(at[i].first - base);
        for (size_t i = 0, lo = 0, hi = 0; i < at.size(); ++i) {
            const double x = static_cast<double>(at[i].first - base);
            while (static_cast<double>(at[lo].first - base) <= x - span) ++lo;
            while (hi < at.size() && static_cast<double>(at[hi].first - base) < x + span) ++hi;
            const double left = static_cast<double>(i - lo), right = static_cast<double>(hi - i - 1),
                         apart = x * left - (sum[i] - sum[lo]) + (sum[hi] - sum[i + 1]) - x * right;
            own[at[i].second] = static_cast<float>(1 / (1 + left + right - apart / span));
        }
    }
    const double alone =
        1 /
        (1 +
         span * static_cast<double>(at.size()) /
             std::max(1.0, callable));  // the same for what is expected: how many of the alleles stand for themselves
    std::vector<float> sure(ev->sites.size(), 0.f);  // chance that an allele is a heterozygous one
    std::vector<std::array<float, 3>> vote(
        ev->sites
            .size());  // how much likelier an allele is made by each state, before its density is known (logarithms)
    block_sum(static_cast<int64_t>(ev->sites.size()), nt, 0.0, [&](int64_t lo, int64_t hi, double&) {
        Work w;
        for (int64_t j = lo; j < hi; ++j) {
            const size_t i = static_cast<size_t>(j);
            const Site& s = ev->sites[i];
            vote[i] = {0, 0, 0};
            if (!(own[i] > 0)) continue;
            explain(s, lib[i], w);
            sure[i] = static_cast<float>(std::exp(std::min(0.0, w.z[kHet] - w.total)));
            const double het = w.z[kHet];
            w.z[kHet] = kNone;
            const double others = log_sum(w.z, kExplanations);
            vote[i] = {static_cast<float>(het + w.both - others), static_cast<float>(w.z[kHom] + alike - others),
                       static_cast<float>(het + w.one + std::log(.5) - others)};
        }
    });
    ask_neighbours(at, sure);
    // A person's alleles are dense where the two copies parted long ago, and few where they did so lately. That time is
    // exponential where people mate at random; every stretch has its own
    constexpr int kTimes = 40;
    double ago[kTimes], chance[kTimes], total = 0;
    for (int t = 0; t < kTimes; ++t) {
        ago[t] = std::log(1e-4) + (t + .5) * std::log(1e5) / kTimes;
        total += chance[t] = std::exp(ago[t] - std::exp(ago[t]));
    }
    std::vector<size_t> begin(n + 1, 0), of(at.size());
    for (const auto& a : at) ++begin[static_cast<size_t>(ev->sites[a.second].place) + 1];
    std::partial_sum(begin.begin(), begin.end(), begin.begin());
    {
        std::vector<size_t> next(begin.begin(), begin.end() - 1);
        for (const auto& a : at) of[next[static_cast<size_t>(ev->sites[a.second].place)]++] = a.second;
    }
    block_sum(static_cast<int64_t>(n), nt, 0.0, [&](int64_t lo, int64_t hi, double&) {
        for (int64_t j = lo; j < hi; ++j) {
            const size_t i = static_cast<size_t>(j);
            const double due[3] = {alone * many * like_het * ev->place[i], .5 * alone * many * like_hom * ev->place[i],
                                   .5 * alone * many * like_hom * ev->place[i]};
            double x[3][kTimes];
            for (size_t b = 0; b < 3; ++b)
                for (int t = 0; t < kTimes; ++t) {
                    double y = std::log(chance[t] / total) - std::exp(ago[t]) * due[b];
                    for (size_t k = begin[i]; k < begin[i + 1]; ++k) {
                        const double v = static_cast<double>(vote[of[k]][b]) + ago[t];
                        if (v > -20) y += static_cast<double>(own[of[k]]) * (v > 40 ? v : std::log1p(std::exp(v)));
                    }
                    x[b][t] = y;
                }
            for (size_t b = 0; b < 3; ++b) stretch[i][b] = log_sum(x[b], kTimes);
        }
    });
    // about once in ten million bases the state is drawn anew: nothing heterozygous in a tenth of a genome, one copy
    // lost by the normal in a ten-thousandth
    constexpr double kShare[3] = {.9, .0999, 1e-4}, kDrawn = 1e7;
    const auto anew = [&](size_t i) {
        return -std::expm1(-std::ldexp(static_cast<double>(ev->place_key[i] - ev->place_key[i - 1]), kPlaceBits) /
                           kDrawn);
    };
    gone.assign(n, 0.0);
    double all = 0, some = 0;
    for (size_t from = 0, to; from < n; from = to) {
        for (to = from; to < n && ev->place_key[to] >> 20 == ev->place_key[from] >> 20; ++to)
            for (size_t b = 0; b < 3; ++b) {
                if (to == from) {
                    ahead[to][b] = std::log(kShare[b]) + stretch[to][b];
                    continue;
                }
                const double q = anew(to), x[2] = {ahead[to - 1][b] + std::log1p(-q),
                                                   log_sum(ahead[to - 1].data(), 3) + std::log(q * kShare[b])};
                ahead[to][b] = log_sum(x, 2) + stretch[to][b];
            }
        std::array<double, 3> back{};
        for (size_t i = to; i-- > from;) {
            double x[3];
            for (size_t b = 0; b < 3; ++b) x[b] = ahead[i][b] + back[b];
            const double p = std::exp(x[2] - log_sum(x, 3));
            gone[i] = p < 1e-9 ? 0 : p;
            if (i == from) break;
            const double q = anew(i);
            for (size_t b = 0; b < 3; ++b) x[b] = back[b] + stretch[i][b] + std::log(kShare[b]);
            const double any = log_sum(x, 3) + std::log(q);
            for (size_t b = 0; b < 3; ++b) {
                const double y[2] = {any, back[b] + stretch[i][b] + std::log1p(-q)};
                back[b] = log_sum(y, 2);
            }
        }
    }
    for (size_t i = 0; i < n; ++i) {
        all += ev->place[i];
        some += ev->place[i] * gone[i];
    }
    whole = all > 0 ? 1 - some / all : 1;
}

// Simultaneous independent one-dimensional searches. The two comparisons
// and the tie convention at each point are the same as in golden_max.
template<size_t N, class F>
std::array<double, N> independent_max(F&& score, double low, double high, int steps) {
    const double g = (std::sqrt(5.0) - 1) / 2;
    std::array<double, N> lo, hi, a, b, next;
    lo.fill(low); hi.fill(high);
    a.fill(high - g * (high - low));
    b.fill(low + g * (high - low));
    auto fa = score(a), fb = score(b);
    for (int i = 0; i < steps; ++i) {
        std::array<bool, N> right;
        for (size_t j = 0; j < N; ++j) {
            right[j] = fa[j] < fb[j];
            if (right[j]) {
                lo[j] = a[j];
                a[j] = b[j];
                fa[j] = fb[j];
                next[j] = b[j] = lo[j] + g * (hi[j] - lo[j]);
            } else {
                hi[j] = b[j];
                b[j] = a[j];
                fb[j] = fa[j];
                next[j] = a[j] = hi[j] - g * (hi[j] - lo[j]);
            }
        }
        const auto value = score(next);
        for (size_t j = 0; j < N; ++j) (right[j] ? fb[j] : fa[j]) = value[j];
    }
    for (size_t j = 0; j < N; ++j) next[j] = .5 * (lo[j] + hi[j]);
    return next;
}

// how unequal loci are in their error rate: the shape that best explains the error sites seen, given how many should be
// seen
inline void NoiseField::fit_shapes() {
    struct Case {
        double k, even, expect, steady, probability;
    };
    // Two single-library measurements suffice. The pooled one is their
    // sum, and the fourth scales the normal's constant share by part.
    struct Seen {
        struct One { double k, even, expect, steady; } normal, tumour;
        double own, part, now[4], log_p[4], log_z;
        uint8_t mask;
        bool has_z;
        One counts(size_t j) const {
            if (j == 0) return {tumour.k + normal.k, tumour.even + normal.even,
                                tumour.expect + normal.expect, tumour.steady + normal.steady};
            if (j == 1) return normal;
            if (j == 2) return tumour;
            return {own, normal.even * part, normal.expect, normal.steady};
        }
    };
    const auto cases = [&](size_t i) -> std::array<Case, 4> {
        const auto& s = ev->sites[i];
        const auto& l = lib[i];
        const float* p = post[i].p;
        const double own = post[i].own, part = s.k[1] > 0 ? own / s.k[1] : 0;
        // Errors in both libraries, only normal, only tumour, and normal
        // beside leaked tumour DNA. Preserve the sums of float posteriors.
        return {{{static_cast<double>(s.k[0] + s.k[1]), l[0].even + l[1].even,
                  l[0].expect + l[1].expect, l[0].steady + l[1].steady, p[kError]},
                 {static_cast<double>(s.k[1]), l[1].even, l[1].expect, l[1].steady,
                  p[kMirrorT] + p[kYoung] + p[kArtTumour]},
                 {static_cast<double>(s.k[0]), l[0].even, l[0].expect, l[0].steady, p[kPrivateN] + p[kArtNormal]},
                 {own, l[1].even * part, l[1].expect, l[1].steady, p[kSomatic]}}};
    };
    struct Table {
        double a, head;
        std::vector<double> rise;  // log Gamma(a + 1 + k) / Gamma(a + 1), by eighths of k
        Table(double a_, double largest)
            : a(a_), head(a_ * std::log(a_)),
              rise(std::min<size_t>(4096, static_cast<size_t>(8 * largest) + 2)) {
            const double first = gamma_log(a + 1);
            for (size_t i = 0; i < rise.size(); ++i) rise[i] = gamma_log(a + 1 + static_cast<double>(i) / 8) - first;
        }
        double operator()(double k, double expect) const {
            const double x = 8 * k;
            const size_t i = static_cast<size_t>(x);
            const double up = i + 1 < rise.size() ? rise[i] + (x - static_cast<double>(i)) * (rise[i + 1] - rise[i])
                                                  : gamma_log(a + 1 + k) - gamma_log(a + 1);
            return up + quick_log(a / (a + k)) + head - (a + k) * quick_log(a + expect);
        }
    };
    const auto chance = [](const Table& t, const auto& q, double e) {
        return t(std::max(0.0, q.k - e * q.even), std::max(0.0, q.expect - e * q.steady)) - e * q.steady;
    };
    // Only one group of observations needs to be materialized at a time.
    std::array<std::vector<uint32_t>, kErrorKinds> seen_idx;
    std::array<double, kErrorKinds> largest{};
    double weight[3] = {}, mean[3] = {};
    for (size_t i = 0; i < ev->sites.size(); ++i) {
        const Site& s = ev->sites[i];
        const float* p = post[i].p;
        if (s.k[0] + s.r[0] < callable_depth() || (ev->has_normal && s.k[1] + s.r[1] < callable_depth()) || 1.0 - p[kHet] - p[kHom] <= 1e-6)
            continue;
        const int e = error_kind(s.group, s.cls);
        seen_idx[static_cast<size_t>(e)].push_back(static_cast<uint32_t>(i));
        weight[s.group] += p[kError];
        mean[s.group] += p[kError] * std::log(shape[e]);
        for (const Case& q : cases(i)) largest[e] = std::max({largest[e], q.k, q.k - q.even});
    }
    for (int group = 0; group < 3; ++group) {
        const int first = group * kClasses6;
        const auto cells = null_cells + first;
        if (std::all_of(cells, cells + kClasses6, [](const auto& v) { return v.empty(); })) continue;
        std::array<std::vector<Seen>, kClasses6> gseen;
        for (int j = 0; j < kClasses6; ++j) {
            const int k = first + j;
            const auto& idxv = seen_idx[static_cast<size_t>(k)];
            if (idxv.empty()) continue;
            auto& vk = gseen[static_cast<size_t>(j)];
            vk.resize(idxv.size());
            const Table old(shape[k], largest[k]);
            const double ek = even[group];
            NOISE_OMP(omp parallel for schedule(static) num_threads(nt))
            for (int64_t ii = 0; ii < static_cast<int64_t>(vk.size()); ++ii) {
                Seen& x = vk[static_cast<size_t>(ii)];
                const auto u = cases(idxv[static_cast<size_t>(ii)]);
                x.normal = {u[1].k, u[1].even, u[1].expect, u[1].steady};
                x.tumour = {u[2].k, u[2].even, u[2].expect, u[2].steady};
                x.own = u[3].k;
                x.part = x.normal.k > 0 ? x.own / x.normal.k : 0;
                const double z = std::max(0.0, 1.0 - u[0].probability - u[1].probability - u[2].probability - u[3].probability);
                x.has_z = (z > 0.0);
                x.log_z = x.has_z ? std::log(z) : 0.0;
                uint8_t m = 0;
                for (size_t qj = 0; qj < 4; ++qj) {
                    x.now[qj] = chance(old, u[qj], ek);
                    if (u[qj].probability > 0.0) {
                        m |= static_cast<uint8_t>(1u << qj);
                        x.log_p[qj] = std::log(u[qj].probability);
                    }
                }
                x.mask = m;
            }
        }
        // Lay out independent cells and whole observation blocks from all
        // classes together. Only the order of evaluation is free to change,
        // not the order of any reduction.
        constexpr size_t block = 1024;  // as in block_sum
        struct Item { size_t j, from; };
        std::vector<Item> work;
        std::array<size_t, kClasses6> start{}, split{}, end{};
        std::array<std::optional<Table>, kClasses6> scales;
        for (size_t j = 0; j < kClasses6; ++j) {
            if (cells[j].empty()) continue;
            start[j] = work.size();
            for (size_t n = 0; n < cells[j].size(); ++n) work.push_back({j, n});
            split[j] = work.size();
            for (size_t i = 0; i < gseen[j].size(); i += block) work.push_back({j, i});
            end[j] = work.size();
        }
        const int most = largest_need();
        std::vector<double> score(work.size());
        using Points = std::array<double, kClasses6>;
        const auto evaluate = [&](const Points& a, double e) {
            // Reuse all rise tables while the shared even rate changes.
            for (size_t j = 0; j < kClasses6; ++j)
                if (!cells[j].empty() && (!scales[j] || scales[j]->a != a[j]))
                    scales[j].emplace(a[j], largest[first + j]);
            NOISE_OMP(omp parallel for schedule(dynamic, 1) num_threads(nt))
            for (size_t item = 0; item < work.size(); ++item) {
                const auto [j, from] = work[item];
                const Table& now = *scales[j];
                double sum = 0;
                if (item < split[j]) {
                    sum += null_mass(cells[j][from], a[j], e, most);
                } else {
                    const auto& v = gseen[j];
                    const size_t hi = std::min(v.size(), from + block);
                    for (size_t i = from; i < hi; ++i) {
                        const Seen& q = v[i];
                        double lp_terms[5];
                        int n_terms = 0;
                        if (q.has_z) lp_terms[n_terms++] = q.log_z;
                        for (size_t k = 0; k < 4; ++k)
                            if (q.mask & (1u << k))
                                lp_terms[n_terms++] = q.log_p[k] + (chance(now, q.counts(k), e) - q.now[k]);
                        sum += n_terms > 0 ? log_sum(lp_terms, n_terms) : std::log(1e-300);
                    }
                }
                score[item] = sum;
            }
            Points out{};
            for (size_t j = 0; j < kClasses6; ++j) {
                if (cells[j].empty()) continue;
                double expected = 0, observed = 0;
                for (size_t i = start[j]; i < split[j]; ++i) expected += score[i];
                for (size_t i = split[j]; i < end[j]; ++i) observed += score[i];
                out[j] = observed - callable * expected;
            }
            return out;
        };
        const double centre = mean[group] / (weight[group] + prior_weight());
        const auto proposal = independent_max<kClasses6>([&](const Points& x) {
            Points a{};
            for (size_t j = 0; j < kClasses6; ++j) a[j] = std::exp(x[j]);
            auto values = evaluate(a, even[group]);
            for (size_t j = 0; j < kClasses6; ++j)
                values[j] = values[j] - (x[j] - centre) * (x[j] - centre) / 2 - x[j] * x[j] / 8;
            return values;
        }, std::log(.02), std::log(1e4), 14);
        Points fitted{};
        for (size_t j = 0; j < kClasses6; ++j)
            if (!cells[j].empty()) fitted[j] = shape[first + j] = std::exp(proposal[j]);
        even[group] = golden_max([&](double x) {
            const auto values = evaluate(fitted, x);
            double total = 0;
            for (size_t j = 0; j < kClasses6; ++j)
                if (!cells[j].empty()) total += values[j];
            return total;
        }, 0.0, 1.0, 14);
    }
}

// Preserve the 1024-site sums and the order of every addition. On a long
// region, keep only a few such sums per worker. When there are not enough
// blocks for all workers, compute a strip of independent likelihoods in
// parallel, then tally each block in its original order.
template <class Index>
inline NoiseField::Tally NoiseField::site_sum(size_t n, const Index& index) {
    constexpr size_t block = 1024;
    const size_t blocks = (n + block - 1) / block;
    Tally total{};
    if (!blocks) return total;
    const size_t workers = static_cast<size_t>(nt);
    std::vector<Tally> part(std::min(blocks, 4 * workers));
    const auto add = [&](size_t j, const Work& w, Tally& t) {
        tally(ev->sites[j], lib[j], w, 1.0, post[j], t);
    };
    if (blocks >= workers) {
        for (size_t base = 0; base < blocks; base += part.size()) {
            const size_t count = std::min(part.size(), blocks - base);
            NOISE_OMP(omp parallel for schedule(dynamic, 1) num_threads(nt))
            for (size_t b = 0; b < count; ++b) {
                Work w;
                Tally& t = part[b];
                t = {};
                const size_t first = (base + b) * block, last = std::min(n, first + block);
                for (size_t i = first; i < last; ++i) {
                    const size_t j = index(i);
                    if (j >= ev->sites.size()) continue;
                    explain(ev->sites[j], lib[j], w);
                    add(j, w, t);
                }
            }
            for (size_t b = 0; b < count; ++b) total += part[b];
        }
    } else {
        const size_t width = std::min(std::min(block, n), 16 * workers / blocks);
        if (scratch.size() < width * blocks) scratch.resize(width * blocks);
        NOISE_OMP(omp parallel num_threads(nt)) {
            for (size_t offset = 0; offset < std::min(block, n); offset += width) {
                const size_t len = std::min(block - offset, width);
                NOISE_OMP(omp for schedule(dynamic, 1))
                for (size_t k = 0; k < blocks * len; ++k) {
                    const size_t i = k / len * block + offset + k % len;
                    if (i >= n) continue;
                    const size_t j = index(i);
                    if (j < ev->sites.size()) explain(ev->sites[j], lib[j], scratch[k]);
                }
                NOISE_OMP(omp for)
                for (size_t b = 0; b < blocks; ++b) {
                    const size_t first = b * block + offset, last = std::min(n, first + len);
                    for (size_t i = first; i < last; ++i) {
                        const size_t j = index(i);
                        if (j < ev->sites.size()) add(j, scratch[b * len + (i - first)], part[b]);
                    }
                }
            }
        }
        for (const Tally& t : part) total += t;
    }
    return total;
}

// A round of its own for every site is not needed. Sites that may hold an event of one library alone are judged in
// every round; of all others, which only tell how artifacts and errors look, a quarter is, in turn, and what the other
// quarters said last still counts (an incremental expectation step: Neal and Hinton 1998). Where a site belongs is told
// by its last posterior when its quarter is judged
inline NoiseField::Tally NoiseField::visit_in_turn(int round) {
    prepare();
    const int64_t n = static_cast<int64_t>(ev->sites.size());
    if (round == 0) {
        alive.assign(ev->sites.size(), 0);
        said.assign(kTurns, Tally{});
    }
    Tally all{};
    for (int b = 0; b < kTurns; ++b)
        if (round < kTurns || round % kTurns == b) {
            if (round >= kTurns)
                for (size_t j = static_cast<size_t>(b); j < ev->sites.size(); j += kTurns) {
                    const Posterior& q = post[j];
                    alive[j] = q.p[kSomatic] + q.p[kPrivateN] + q.p[kMirrorT] + q.p[kYoung] > 1e-3f;
                }
            said[static_cast<size_t>(b)] = site_sum(static_cast<size_t>((n - b + kTurns - 1) / kTurns), [&](size_t i) {
                const size_t j = i * kTurns + static_cast<size_t>(b);
                return alive[j] ? ev->sites.size() : j;
            });
        }
    std::vector<size_t> own;
    for (size_t j = 0; j < alive.size(); ++j)
        if (alive[j]) own.push_back(j);
    if (!own.empty()) all += site_sum(own.size(), [&](size_t i) { return own[i]; });
    for (const Tally& t : said) all += t;
    return all;
}
inline NoiseField::Tally NoiseField::visit() {  // expectation step
    prepare();
    return site_sum(ev->sites.size(), [](size_t j) { return j; });
}
inline std::vector<Posterior> NoiseField::run(int max_iterations) {
    callable = std::max(1.0, ev->callable);
    fit.positions = callable;
    if (ev->sites.empty() || ev->callable < 1) return post;
    setup();
    // First without a somatic population; then with it, until the number of somatic variants settles
    constexpr int kCycle = 8;
    const int kWatch = static_cast<int>(24), kSettle = kCycle;  // every update has its turn within a cycle; rounds
                                                                // before it is let in, and at least after that
    std::vector<double> found;                                  // the number of somatic variants, round by round
    // It has settled if it hardly moved within a cycle, or if it moves in circles: its average over the last third of
    // the rounds since they were let in is then that of the third before
    const auto settled = [&](int since) {
        const double near = 1e-3 * 1 * found.back() + .05;
        const auto end = found.end();
        const auto [low, high] = std::minmax_element(end - std::min<std::ptrdiff_t>(kCycle, std::ssize(found)), end);
        if (*high - *low < near) return true;
        const int third = since / 3;
        return third >= 2 * kCycle && std::fabs(std::accumulate(end - third, end, 0.0) -
                                                std::accumulate(end - 2 * third, end - third, 0.0)) < third * near;
    };
    for (int it = 0, since = 0, asked = 0; it < max_iterations; ++it, ++since) {
        const Tally t = visit_in_turn(it);
        fit.iterations = it + 1;
        maximise(t, it);
        if (it % 4 == 3) fit_shapes();
        if (it == 3 || it % 8 == 7) {
            fit_rates(false);
            expected_nulls();
            prepare();
            if (ev->has_normal) find_losses();
        }
        const double now = std::accumulate(t.som.begin(), t.som.end(), 0.0);
        found.push_back(now);
        {
            const auto sm = [](const auto& v) {
                double x = 0;
                for (double y : v) x += y;
                return x;
            };
            double ar[3] = {0, 0, 0};
            for (int st = 0; st < 3; ++st)
                for (const auto& k_ : t.cls_a[static_cast<size_t>(st)]) ar[st] += sm(k_);
            fit.trace.push_back({double(it), 1 + 2 * double(admitted), now, fit.log_evidence, ar[0], ar[1], ar[2],
                                 t.errors[0], t.errors[1], t.errors[2], shape[2], shape[8], shape[14], sm(t.priv),
                                 double(ev->sites.size())});
        }
        if (!admitted) {
            if (it + 1 >= kWatch) {
                admitted = true;
                since = -1;
                if (!ev->has_normal) {
                    for (size_t g = 0; g < kGrid; ++g)
                        somatic[g] = std::max(somatic[g], 25.0 / (static_cast<double>(kGrid) * callable * std::max(1e-3, detect_s[0][g])));
                }
            }
            continue;
        }
        if (since >= kSettle && settled(since)) {
            if (ev->has_normal && asked < 6 && find_leak()) {
                ++asked;
                since = 0;
                continue;
            }
            break;
        }
    }
    admitted = true;
    rate_sites();
    prepare();
    if (ev->has_normal) find_losses();
    // Two-component hierarchical BMA after M1 converges unhandicapped: mix the converged somatic
    // population M1 (weight pop_w) with a conservative sporadic single-variant baseline M0.
    // If find_leak() confirmed tumor-in-normal contamination (leak_odds > 0), refresh fit.log_evidence
    // so strong TiN tumors are not shrunk by a stale pre-TiN log_evidence.
    {
        if (leak > kNoLeak && leak_odds > 0) fit.log_evidence = std::max(fit.log_evidence, leak_odds);
        const double pop_w = 1.0 / (1.0 + std::exp(-std::clamp(fit.log_evidence + std::log(prior_weight()), -500.0, 500.0)));
        fit.population = pop_w;
        for (size_t g = 0; g < kGrid; ++g) {
            const double denom = callable * whole * detect_s[0][g] * told(leak * kF[g]) + 1e4;
            const double m0_rate = 1e-3 / (static_cast<double>(kGrid) * denom);
            somatic[g] = std::max(1e-300, pop_w * somatic[g] + (1.0 - pop_w) * m0_rate);
        }
    }
    fit.somatic = fit.private_normal = 0;
    std::fill(fit.artifacts, fit.artifacts + 3, 0.0);
    std::fill(fit.error_sites, fit.error_sites + 3, 0.0);
    report(visit());
    for (int e = 0; e < kErrorKinds; ++e)
        if (!null_cells[e].empty())
            fit.expected_error_sites[e / kClasses6] += expected_errors(e, shape[e], even[e / kClasses6]);
    std::copy(shape, shape + kErrorKinds, fit.shape);
    fit.loss_odds = loss;
    fit.uneven[0] = uneven[0];
    fit.uneven[1] = uneven[1];
    fit.typical = typical;
    for (size_t b_ = 0; b_ < kStacks; ++b_) fit.stacked[b_] = stacked[b_];
    fit.tumour_in_normal = leak;
    fit.leak_odds = leak_odds;
    fit.leak_law[0] = leak_spread;
    fit.leak_law[1] = follows;
    fit.leak_law[2] = usual_ratio;
    fit.leak_law[3] = ratio_spread;
    for (int w = 0; w < 2; ++w)
        for (int ax = 0; ax < kAxes; ++ax) fit.design[w][ax] = design[w][ax];
    known = ev->code;
    // The reporter owns this part. lay_out() builds the next one from scratch.
    decltype(lib)().swap(lib);
    decltype(levels_)().swap(levels_);
    decltype(levels_at_)().swap(levels_at_);
    return std::move(post);
}
// The rest of a large genome: what has been learned stays as it is. How crowded a region is depends on the private
// events found there, so the sites are judged three times
inline std::vector<Posterior> NoiseField::judge(const Evidence& more) {
    if (rates[0].joint.empty() || more.sites.empty() || more.callable < 1) return {};
    for (ErrorRates& r : rates) r.carry_over(known, more.code);
    known = more.code;
    ev = &more;
    lay_out();
    log_region.assign(ev->place.size(), 0.0);
    gone.clear();
    beside.clear();
    whole = 1;
    rate_sites();
    prepare();
    if (ev->has_normal) find_losses();
    // Only normal events contribute to the two regional updates. Of
    // these, the ones without an alternative in the tumour do not have a
    // mirror term, the sole term depending on the region: their entry is
    // identical on the second pass. Keep the complete final visit below.
    if (ev->place.size() >= 2 && regions[0] > 0) {
        prepare();
        for (int round = 0; round < 2; ++round) {
            NOISE_OMP(omp parallel num_threads(nt)) {
                Work w;
                Tally unused{};
                NOISE_OMP(omp for schedule(dynamic, 256))
                for (size_t i = 0; i < ev->sites.size(); ++i) {
                    const Site& s = ev->sites[i];
                    if (!s.event[1] || (round && !s.k[0])) continue;
                    explain(s, lib[i], w);
                    tally(s, lib[i], w, 1.0, post[i], unused);
                }
            }
            fit_regions(regions_seen, false);
        }
    }
    report(visit());
    for (double& x : fit.expected_error_sites) x *= (fit.positions + more.callable) / fit.positions;
    fit.positions += more.callable;
    decltype(lib)().swap(lib);
    decltype(levels_)().swap(levels_);
    decltype(levels_at_)().swap(levels_at_);
    return std::move(post);
}
// what a part of the genome holds, for the report
inline void NoiseField::report(const Tally& t) {
    for (size_t g = 0; g < kGrid; ++g) {
        fit.spectrum[g] += t.som[g];
        fit.somatic += t.found[g];
        fit.private_normal += t.priv[g];
    }
    for (size_t st = 0; st < kStates; ++st)
        for (const auto& kind : t.art[st])
            for (double x : kind) fit.artifacts[st] += x;
    for (int g = 0; g < 3; ++g) fit.error_sites[g] += t.errors[g];
    fit.heterozygous = std::exp(log_het);
    fit.homozygous = std::exp(log_hom);
    for (size_t i = 0; i < gone.size(); ++i)
        if (gone[i] > .5)
            fit.lost.push_back({ev->chroms[static_cast<size_t>(ev->place_key[i] >> 20)],
                                (ev->place_key[i] & ((int64_t{1} << 20) - 1)) << kPlaceBits});
}

}  // namespace solvus::noise
