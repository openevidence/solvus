#pragma once
// The laws by which molecules err, places differ between people and tumours change them.
//
// A molecule shows an inherited allele with odds against every change: those of the kind of repeat, its copies and the
// molecule's trust. How far single places stray from that is told by gap_spread.hpp.
#include <memory>
#include <span>

#include "solvus_core/gap_reads.hpp"

namespace solvus::gap {

// ---------------------------------------------------------------------------------------------------- numbers
#if defined(__x86_64__) && defined(__GLIBC__) && defined(__GNUC__) && !defined(__clang__)
#define GAP_WIDE __attribute__((target_clones("avx512f", "avx2", "default")))
#else
#define GAP_WIDE
#endif
#define GAP_INLINE __attribute__((always_inline)) inline

constexpr double kNo = -1e300;  // logarithm of zero
inline double log_sum(double a, double b) {
    if (a < b) std::swap(a, b);
    return b < kNo / 10 ? a : a + std::log1p(std::exp(b - a));
}
GAP_INLINE float quick_log(float x) {  // of a positive, normal number
    int32_t i;
    std::memcpy(&i, &x, 4);
    int32_t e = (i >> 23) - 127;
    i = (i & 0x7fffff) | 0x3f800000;
    float m;
    std::memcpy(&m, &i, 4);
    const bool high = m > 1.41421356f;
    m = high ? m * .5f : m;
    const float fe = static_cast<float>(high ? e + 1 : e);
    m -= 1.f;
    const float z = m * m;
    float y = ((((((((7.0376836292E-2f * m - 1.1514610310E-1f) * m + 1.1676998740E-1f) * m - 1.2420140846E-1f) * m + 1.4249322787E-1f) * m - 1.6668057665E-1f) * m + 2.0000714765E-1f) * m - 2.4999993993E-1f) * m + 3.3333331174E-1f) * m * z;
    y += -2.12194440e-4f * fe - .5f * z;
    return m + y + .693359375f * fe;
}
GAP_INLINE float quick_exp(float x) {
    x = x < -87.f ? -87.f : x;
    const float n = static_cast<float>(static_cast<int32_t>(x * 1.44269504f - .5f));
    x -= n * .693359375f;
    x += n * 2.12194440e-4f;
    float y = ((((1.9875691500E-4f * x + 1.3981999507E-3f) * x + 8.3334519073E-3f) * x + 4.1665795894E-2f) * x + 1.6666665459E-1f) * x + 5.0000001201E-1f;
    y = y * x * x + x + 1.f;
    const int32_t i = (static_cast<int32_t>(n) + 127) << 23;
    float s;
    std::memcpy(&s, &i, 4);
    return y * s;
}
// Neighbours that are out of order share their weighted mean
inline void put_in_order(std::span<double> f, std::span<const double> weight, bool falling) {
    struct Pool {
        double mean, weight;
        size_t n;
    };
    std::vector<Pool> pool;
    for (size_t i = 0; i < f.size(); ++i) {
        pool.push_back({f[i], weight[i], 1});
        while (pool.size() > 1 && (falling ? pool[pool.size() - 2].mean < pool.back().mean : pool[pool.size() - 2].mean > pool.back().mean)) {
            const Pool b = pool.back();
            pool.pop_back();
            Pool& a = pool.back();
            a.mean = (a.mean * a.weight + b.mean * b.weight) / (a.weight + b.weight);
            a.weight += b.weight;
            a.n += b.n;
        }
    }
    size_t i = 0;
    for (const Pool& p : pool)
        for (size_t k = 0; k < p.n; ++k) f[i++] = p.mean;
}

// ---------------------------------------------------------------------------------------------------- changes of a repeat
constexpr int kMostUnits = 8, kSame = kMostUnits + 1, kPartLost = 2 * kSame + 1, kPartGained = 2 * kSame + 2, kSteps = 2 * kSame + 3;
// one to eight units less or more, nine and more, and changes by no whole number of units
inline int step_of(int size, int unit) { return size % unit ? (size < 0 ? kPartLost : kPartGained) : std::clamp(size / unit, -kSame, kSame) + kSame; }
inline bool is_loss(int step) { return step < kSame || step == kPartLost; }
constexpr double kTail = 1.7;  // power by which sizes fall off where a step stands for many
inline float size_within(int size, int unit) {  // share of one size among those of its step
    static const auto table = [] {
        double all = 0, long_ones = 0;
        for (int j = 1; j < 100000; ++j) (j < kSame ? all : long_ones) += std::pow(j, -kTail);
        all += long_ones;
        std::array<std::array<float, 512>, kLongestUnit + 1> t{};
        for (int u = 1; u <= kLongestUnit; ++u)
            for (int x = 1; x < 512; ++x)
                t[static_cast<size_t>(u)][static_cast<size_t>(x)] = static_cast<float>(x % u ? std::pow(x, -kTail) / all : x / u > kMostUnits ? std::pow(x / u, -kTail) / long_ones : 1);
        return t;
    }();
    return table[static_cast<size_t>(unit)][static_cast<size_t>(std::min(511, std::abs(size)))];
}

// How large gaps are: whole units of a repeat mixed with any size, each counted and drawn by the weight of ten events to
// a power law, or to the law of inherited gaps for new ones. Sizes above four are told apart by that law alone: what is
// counted is how many fall between one step and the next, each a third larger than the last
struct Sizes {
    static constexpr int kAny = 1000, kWhole = 40, kShort = 60;  // kShort: up to here new gaps start out from the sizes of inherited ones, beyond from a power law of their own
    double power_whole = 2.5, power_any = kTail;
    std::array<double, kKinds> any{};  // share of the gaps in a repeat that are of any size
    double p_any[2][kAny + 1] = {}, p_whole[kKinds][2][kWhole + 1] = {}, tail_any = 0, tail_whole[kKinds] = {};
    double norm_any = 0, norm_whole = 0;
    struct Counts {
        double any[2][kAny + 1] = {}, whole[kKinds][2][kWhole + 1] = {}, sum_any = 0, log_any = 0, sum_whole = 0, log_whole = 0, squares = 0;  // squares: of the weights, which tell how many gaps were looked at
        std::array<double, kKinds> of_any{}, all{};
    } count;

    Sizes() {
        any.fill(.1);
        any[kPlain] = 1;
        norm_any = zeta(power_any);
        norm_whole = zeta(power_whole);
        fill(nullptr, 1);
    }
    double log_any_size(int size) const {
        const int k = std::abs(size);
        return k <= kAny ? p_any[size < 0][k] : -M_LN2 - power_any * std::log(static_cast<double>(k)) - norm_any + tail_any;
    }
    double log_whole_size(int size, int unit, int kind) const {
        if (size % unit) return kNo;
        const int k = std::abs(size / unit);
        return k <= kWhole ? p_whole[kind][size < 0][k] : -M_LN2 - power_whole * std::log(static_cast<double>(k)) - norm_whole + tail_whole[kind];
    }
    double log_p(int size, int unit, int kind) const {
        const double share = any[static_cast<size_t>(kind)], a = std::log(share) + log_any_size(size);
        return share >= 1 || size % unit ? a : log_sum(std::log1p(-share) + log_whole_size(size, unit, kind), a);
    }
    void see(int size, int unit, int kind, double w) {
        const auto k = static_cast<size_t>(kind);
        const double a = std::log(any[k]) + log_any_size(size), r = std::exp(a - log_p(size, unit, kind));
        const int n = std::abs(size), up = size < 0;
        count.sum_any += w * r;
        count.log_any += w * r * std::log(static_cast<double>(n));
        if (n <= kAny) count.any[up][n] += w * r;
        if (r < 1) {
            count.sum_whole += w * (1 - r);
            count.log_whole += w * (1 - r) * std::log(static_cast<double>(n / unit));
            if (n / unit <= kWhole) count.whole[kind][up][n / unit] += w * (1 - r);
        }
        count.of_any[k] += w * r;
        count.all[k] += w;
        count.squares += w * w;
    }
    void learn(const Sizes* prior) {  // from what was seen, with five gaps that follow the prior
        double all = 0;
        for (double x : count.all) all += x;
        const double one = all > 0 ? count.squares / all : 1, kPrior = 5 * one;  // the weight of one gap
        const double e0 = prior ? prior->power_whole : 2.5, a0 = prior ? prior->power_any : kTail;
        power_whole = power_of((count.log_whole + kPrior * mean_log(e0)) / (count.sum_whole + kPrior));
        power_any = power_of((count.log_any + kPrior * mean_log(a0)) / (count.sum_any + kPrior));
        for (size_t k = 0; k < kPlain; ++k) any[k] = std::clamp((count.of_any[k] + kPrior * (prior ? prior->any[k] : .1)) / (count.all[k] + kPrior), 1e-3, .999);
        norm_any = zeta(power_any);
        norm_whole = zeta(power_whole);
        fill(prior, one);
        count = {};
    }

  private:
    static double zeta(double e) {  // logarithm of the sum of k^-e
        double s = 0;
        for (int k = 1; k < 200; ++k) s += std::pow(k, -e);
        return std::log(s + std::pow(199.5, 1 - e) / (e - 1));
    }
    static double mean_log(double e) {
        double a = 0, b = 0;
        for (int k = 1; k < 400; ++k) {
            const double w = std::pow(k, -e);
            a += w * std::log(static_cast<double>(k));
            b += w;
        }
        return a / b;
    }
    static double power_of(double mean) {
        double low = 1.2, high = 8;
        for (int i = 0; i < 40; ++i) {
            const double e = .5 * (low + high);
            (mean_log(e) > mean ? low : high) = e;
        }
        return .5 * (low + high);
    }
    void fill(const Sizes* prior, double one) {
        const double drawn = 10 * one;
        const auto draw = [&](const auto& n, auto& p, int most, double total, auto&& base) {
            for (int from = 1, to; from <= most; from = to) {
                to = std::min(most + 1, from < 5 ? from + 1 : from + (from + 1) / 3);
                double seen = 0, expected = 0;
                for (int k = from; k < to; ++k) {
                    seen += n[k];
                    expected += std::exp(base(k));
                }
                const double shift = std::log((seen / expected + drawn) / (total + drawn));
                for (int k = from; k < to; ++k) p[k] = base(k) + shift;
            }
        };
        double total = 0;
        for (const auto& s : count.any)
            for (double x : s) total += x;
        for (int s = 0; s < 2; ++s) draw(count.any[s], p_any[s], kAny, total, [&](int k) { return prior && k <= kShort ? prior->p_any[s][k] : -M_LN2 - power_any * std::log(static_cast<double>(k)) - norm_any; });
        tail_any = std::log(drawn / (total + drawn));
        for (int c = 0; c < kPlain; ++c) {
            total = 0;
            for (const auto& s : count.whole[c])
                for (double x : s) total += x;
            for (int s = 0; s < 2; ++s) draw(count.whole[c][s], p_whole[c][s], kWhole, total, [&](int k) { return prior ? prior->p_whole[c][s][k] : -M_LN2 - power_whole * std::log(static_cast<double>(k)) - norm_whole; });
            tail_whole[c] = std::log(drawn / (total + drawn)) + (prior ? prior->tail_whole[c] : 0);
        }
    }
};

// ---------------------------------------------------------------------------------------------------- laws
constexpr int kTiers = 16, kAverage = kTiers;  // of trust, from the least on; the average over a library's molecules

template <class T>
struct Table {  // of several dimensions
    std::vector<size_t> dim;
    std::vector<T> v;
    Table(std::initializer_list<int> d, T x) {
        size_t n = 1;
        for (int k : d) {
            dim.push_back(static_cast<size_t>(k));
            n *= static_cast<size_t>(k);
        }
        v.assign(n, x);
    }
    template <class... I>
    size_t at(I... i) const {
        size_t k = 0, d = 0;
        ((k = k * dim[d++] + static_cast<size_t>(i)), ...);
        for (; d < dim.size(); ++d) k *= dim[d];
        return k;
    }
    template <class... I>
    T* operator()(I... i) { return &v[at(i...)]; }
    template <class... I>
    const T* operator()(I... i) const { return &v[at(i...)]; }
};

constexpr int kShares = 16;  // of the copies that carry an allele
constexpr double kShare[kShares] = {.01, .018, .03, .05, .08, .12, .18, .25, .33, .42, .52, .63, .75, .87, .95, .997};
// How often molecules at one place show the same long gap by mistake: joined in the library, or misplaced by the aligner
constexpr int kMistakes = 8;
constexpr double kMistake[kMistakes] = {1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2};
constexpr int kKin = 8 * 5;  // looks without the distance to the end of the alignment
inline int kin_of(int look) { return look % 8 + 8 * (look / 32); }

struct Laws {
    Table<float> odds{{2, kContexts, kCopies, kTiers + 1, kSteps}, 0.f};  // of every change against none
    Table<float> log_all{{2, kContexts, kCopies, kTiers + 1}, 0.f};       // logarithm of one and all odds
    Table<double> usage{{2, kKinds, kTiers}, 0.};   // share of the molecules in each tier
    double junk[2][kKin], junk_errors = .1;  // misplaced molecules, and their errors
    double looks[2][kKin], strange[2][kKin];        // how common each look is among all molecules, and among those
    double born[kKinds][kCopies], turnover[kKinds][kCopies];  // how often an inherited copy differs from the reference; expected changes
    double favour[kKinds][kCopies];                 // new gaps against inherited ones
    Table<double> usual{{2, kKinds, kCopies, kSteps}, 0.};  // how often molecules of a library show every change, on average over them and both strands
    double both_alike = .5;                         // chance that a person's two copies carry the same change
    Sizes inherited, fresh;
    double wrong_label[3] = {.02, .01, .003}, no_labels = .01;
    double hidden[kShares];                         // chance that a second place of the genome is mapped here and has this share in the normal
    double rate = 1e-3, long_rate = 1e-3, prior_rate = 1e-3;          // new gaps for every inherited one; what the single bases say
    double leak = 0;                                // share of the tumour's DNA in the normal, as the single bases tell
    double spliced = 0;                             // molecules without an intron for every long deletion, if new ones were as common as inherited ones
    double mistake[kElsewhere][kMistakes];          // places with such a gap for every position of the genome, by how many reads there belong to no one place and by how often molecules show it
    double share[kShares], alike[2][kShares], damage[kShares];

    Laws() {
        for (auto& a : junk) std::fill(a, a + kKin, 1e-3);
        for (auto& a : looks) std::fill(a, a + kKin, 1. / kKin);
        for (auto& a : strange) std::fill(a, a + kKin, 1. / kKin);
        for (int c = 0; c < kKinds; ++c) {
            std::fill(favour[c], favour[c] + kCopies, 1.);
            for (int n = 0; n < kCopies; ++n) born[c][n] = c == kPlain ? 1e-4 : std::min(.6, 3e-4 * std::exp(.4 * (n - 2)));
        }
        std::fill(share, share + kShares, 1. / kShares);
        for (auto& a : mistake) std::fill(a, a + kMistakes, 1e-9);
        std::fill(hidden, hidden + kShares, 1e-3 / kShares);
        for (auto& a : alike) std::fill(a, a + kShares, 1e-4 / kShares);
        std::fill(damage, damage + kShares, 1e-7 / kShares);
        settle_turnover();
    }
    void settle_turnover() {  // changes back and forth hide one another in a repeat that changes by steps
        for (int c = 0; c < kKinds; ++c)
            for (int n = 0; n < kCopies; ++n) turnover[c][n] = .5 * (1 / ((1 - born[c][n]) * (1 - born[c][n])) - 1);
    }
    double fresh_rate(int kind, int copies) const { return favour[kind][copies] * turnover[kind][copies]; }

    void tabulate() {  // odds of the average molecule, and the sums over all changes
        std::fill(usual.v.begin(), usual.v.end(), 0.);
        for (int w = 0; w < 2; ++w)
            for (int x = 0; x < kContexts; ++x)
                for (int n = 0; n < kCopies; ++n) {
                    float* average = odds(w, x, n, kAverage);
                    const double* u = usage(w, x / 2);
                    for (int k = 0; k < kSteps; ++k) {
                        double sum = 0;
                        for (int q = 0; q < kTiers; ++q) sum += u[q] * static_cast<double>(odds(w, x, n, q)[k]);
                        average[k] = static_cast<float>(sum);
                    }
                    for (int q = 0; q <= kTiers; ++q) {
                        double sum = 0;
                        for (int k = 0; k < kSteps; ++k) sum += k == kSame ? 0 : static_cast<double>(odds(w, x, n, q)[k]);
                        *log_all(w, x, n, q) = static_cast<float>(std::log1p(sum));
                        for (int k = 0; k < kSteps && q == kAverage; ++k) usual(w, x / 2, n)[k] += .5 * static_cast<double>(average[k]) / (1 + sum);
                    }
                }
    }
};

// What the places tell about the laws. Counted in millionths, so that the order of addition does not matter
struct Counts {
    static constexpr double kPart = 1 << 20;
    static int64_t whole(double x) { return static_cast<int64_t>(std::llrint(x * kPart)); }
    static double part(int64_t x) { return static_cast<double>(x) / kPart; }
    Table<int64_t> changed{{2, kContexts, kCopies, kTiers, kSteps}, 0}, same{{2, kContexts, kCopies, kTiers}, 0};  // molecules
    int64_t junk[2][kKin][2] = {}, junk_errors[2] = {};  // junk molecules and all; their errors and bases
    int64_t split = 0, unlabelled = 0;                   // places with two alleles, those where labels mean nothing
    void add_tables(const Counts& o, int64_t part, int64_t parts) {  // one of so many parts of either
        const auto add = [&](std::vector<int64_t>& to, const std::vector<int64_t>& from) {
            const int64_t n = static_cast<int64_t>(to.size());
            for (int64_t i = n * part / parts; i < n * (part + 1) / parts; ++i) to[static_cast<size_t>(i)] += from[static_cast<size_t>(i)];
        };
        add(changed.v, o.changed.v);
        add(same.v, o.same.v);
    }
    void add_rest(const Counts& o) {
        for (int l = 0; l < 2; ++l)
            for (int k = 0; k < kKin; ++k)
                for (int i = 0; i < 2; ++i) junk[l][k][i] += o.junk[l][k][i];
        for (int i = 0; i < 2; ++i) junk_errors[i] += o.junk_errors[i];
        split += o.split;
        unlabelled += o.unlabelled;
    }
    Counts as_the_normal() const {  // as if the tumour's molecules had erred as those of the normal do
        Counts c = *this;
        for (std::vector<int64_t>* v : {&c.changed.v, &c.same.v}) std::copy(v->begin() + static_cast<ptrdiff_t>(v->size() / 2), v->end(), v->begin());
        return c;
    }
};

// A place in the sample stands for many. How much is known is told by the places looked at, not by those they stand for:
// counts are divided by the number of places for which one stands where molecules show a gap, or where an allele stands out
struct Stands {
    double gap[kKinds][kCopies], allele[kKinds][kCopies];
    Stands() {
        for (auto& k : gap) std::fill(k, k + kCopies, 1.);
        for (auto& k : allele) std::fill(k, k + kCopies, 1.);
    }
};

// Odds of every change by the number of copies and by trust. They change smoothly from one number of copies to the next, on a
// curve of the library and strand that is drawn to the one of the kind of repeat, and this to that of all repeats: where few
// repeats are alike, or none, the others tell what to expect
class Learner {
  public:
    static void odds(Laws& law, const Counts& t, const Stands& for_, [[maybe_unused]] int threads) {
        std::vector<Curve> of_all(kSteps);  // every change, all repeats together
        for (int k = 0; k < kSteps; ++k) {
            if (k == kSame) continue;
            double seen[kCopies] = {}, chances[kCopies] = {}, a = .02, b = 20;
            for (int x = 0; x < 2 * kPlain; ++x)
                for (int w = 0; w < 2; ++w)
                    for (int n = 0; n < kCopies; ++n)
                        for (int q = 0; q < kTiers; ++q) {
                            seen[n] += Counts::part(t.changed(w, x, n, q)[k]) / for_.gap[x / 2][n];
                            chances[n] += Counts::part(*t.same(w, x, n, q)) / for_.gap[x / 2][n];
                        }
            for (int n = 0; n < kCopies; ++n) {
                a += seen[n];
                b += chances[n];
            }
            Curve flat;
            flat.fill(std::log(a / b));
            of_all[static_cast<size_t>(k)] = curve(seen, chances, flat, kLikeOthers);
        }
        NOISE_OMP(omp parallel for num_threads(threads) schedule(dynamic, 1))
        for (int cell = 0; cell < kKinds * kSteps; ++cell) {
            const int kind = cell / kSteps, k = cell % kSteps;
            if (k == kSame) continue;
            struct Of {  // one library, read on one strand
                double seen[kCopies][kTiers], chances[kCopies][kTiers], trust[kTiers];
                Curve level;
            };
            std::array<Of, 4> of;
            double a = .02, b = 20;
            for (size_t w = 0; w < 4; ++w) {
                std::fill(of[w].trust, of[w].trust + kTiers, 1.);
                for (int n = 0; n < kCopies; ++n)
                    for (int q = 0; q < kTiers; ++q) {
                        a += of[w].seen[n][q] = Counts::part(t.changed(static_cast<int>(w) / 2, 2 * kind + static_cast<int>(w) % 2, n, q)[k]) / for_.gap[kind][n];
                        b += of[w].chances[n][q] = Counts::part(*t.same(static_cast<int>(w) / 2, 2 * kind + static_cast<int>(w) % 2, n, q)) / for_.gap[kind][n];
                    }
            }
            Curve start = of_all[static_cast<size_t>(k)];
            if (kind == kPlain) start.fill(std::log(a / b));
            for (int it = 0; it < 6; ++it) {
                double seen[5][kCopies] = {}, chances[5][kCopies] = {};
                for (size_t w = 0; w < 4; ++w)
                    for (int n = 0; n < kCopies; ++n) {
                        for (int q = 0; q < kTiers; ++q) {
                            seen[w][n] += of[w].seen[n][q];
                            chances[w][n] += of[w].chances[n][q] * of[w].trust[q];
                        }
                        seen[4][n] += seen[w][n];
                        chances[4][n] += chances[w][n];
                    }
                const Curve of_kind = curve(seen[4], chances[4], start, kLikeOthers);
                double u[kTiers], v[kTiers];
                std::fill(u, u + kTiers, 1.);
                std::fill(v, v + kTiers, 1.);
                for (size_t w = 0; w < 4; ++w) {
                    of[w].level = curve(seen[w], chances[w], of_kind, kLikeKind);
                    for (int q = 0; q < kTiers; ++q)
                        for (int n = 0; n < kCopies; ++n) {
                            u[q] += of[w].seen[n][q];
                            v[q] += of[w].chances[n][q] * std::exp(of[w].level[static_cast<size_t>(n)]);
                        }
                }
                for (Of& o : of)
                    for (int q = 0; q < kTiers; ++q) {
                        double x = 3, y = 3 * v[q] / u[q];
                        for (int n = 0; n < kCopies; ++n) {
                            x += o.seen[n][q];
                            y += o.chances[n][q] * std::exp(o.level[static_cast<size_t>(n)]);
                        }
                        o.trust[q] = x / y;
                    }
            }
            for (size_t w = 0; w < 4; ++w)
                for (int n = 0; n < kCopies; ++n)
                    for (int q = 0; q < kTiers; ++q) {  // trust may tell more in long repeats than in short ones
                        const Of& o = of[w];
                        double x = 3, y = 3 / o.trust[q];
                        for (int m = std::max(0, n - 6); m <= std::min(kCopies - 1, n + 6); ++m) {
                            const double near = std::exp(-.125 * (m - n) * (m - n));
                            x += near * o.seen[m][q];
                            y += near * o.chances[m][q] * std::exp(o.level[static_cast<size_t>(m)]);
                        }
                        const double before = std::exp(o.level[static_cast<size_t>(n)]) * x / y;
                        law.odds(static_cast<int>(w) / 2, 2 * kind + static_cast<int>(w) % 2, n, q)[k] = static_cast<float>(std::clamp((o.seen[n][q] + 3) / (o.chances[n][q] + 3 / before), 1e-8, 50.));
                    }
        }
    }

    using Curve = std::array<double, kCopies>;
    static constexpr double kLikeOthers = .05, kLikeKind = .2;  // how strongly a curve is drawn to another one, at every number of copies
    static constexpr double kBend = 11;                         // and how little it bends away from it
    static double cost(const Curve& u, const Curve& start, double pull) {  // of being away: a logarithm of likelihood
        double sum = 0;
        for (size_t n = 0; n < kCopies; ++n) {
            sum += pull * std::pow(u[n] - start[n], 2);
            if (n && n + 1 < kCopies) sum += kBend * std::pow(u[n - 1] - start[n - 1] - 2 * (u[n] - start[n]) + u[n + 1] - start[n + 1], 2);
        }
        return .5 * sum;
    }
    // Logarithm of a rate over the copies: what was seen and the chances for it, on a curve that runs alongside `start`: it
    // bends away from it slowly
    static Curve curve(const double* seen, const double* chances, const Curve& start, double pull) {
        double m[kCopies][5];  // the equations of a step, a band about the diagonal and the right side
        Curve u = start;
        const auto away = [&](int n) { return u[static_cast<size_t>(n)] - start[static_cast<size_t>(n)]; };
        for (int it = 0; it < 60; ++it) {
            for (auto& r : m) std::fill(r, r + 5, 0.);
            for (int n = 0; n < kCopies; ++n) {
                const double e = chances[n] * std::exp(u[static_cast<size_t>(n)]);
                m[n][0] += e + pull;
                m[n][3] += seen[n] - e - pull * away(n);
            }
            for (int n = 1; n + 1 < kCopies; ++n) {
                static constexpr double kTurn[3] = {1, -2, 1};
                const double d = away(n - 1) - 2 * away(n) + away(n + 1);
                for (int i = 0; i < 3; ++i) {
                    for (int j = i; j < 3; ++j) m[n - 1 + i][j - i] += kBend * kTurn[i] * kTurn[j];
                    m[n - 1 + i][3] -= kBend * kTurn[i] * d;
                }
            }
            for (int i = 0; i < kCopies; ++i)  // symmetric, two places above the diagonal
                for (int j = 1; j < 3 && i + j < kCopies; ++j) {
                    const double f = m[i][j] / m[i][0];
                    for (int k = j; k < 3; ++k) m[i + j][k - j] -= f * m[i][k];
                    m[i + j][3] -= f * m[i][3];
                }
            double most = 0;
            for (int i = kCopies - 1; i >= 0; --i) {
                double y = m[i][3];
                for (int j = 1; j < 3 && i + j < kCopies; ++j) y -= m[i][j] * m[i + j][4];
                m[i][4] = y / m[i][0];
                most = std::max(most, std::fabs(m[i][4]));
            }
            const double step = std::min(1., 1 / std::max(most, 1e-12));
            for (int n = 0; n < kCopies; ++n) u[static_cast<size_t>(n)] += step * m[n][4];
            if (most < 1e-6) break;
        }
        return u;
    }
};

}  // namespace solvus::gap
