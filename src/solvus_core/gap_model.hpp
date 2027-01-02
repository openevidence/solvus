#pragma once
// Which changes of length in a tumour are new.
//
// At every place each inherited copy of the chromosome carries one allele, and each molecule shows the allele of its
// copy or errs. Explanations that are compared, every sum over what is not known taken in full:
//   inherited   both libraries show the two inherited alleles, and err at a repeat as often as is usual or more often than that;
//               or the normal has lost one of them
//   new         a share of the tumour's copies of one chromosome carries a further allele
//   hidden      a second place of the genome is mapped here and brings its allele into both libraries
//   alike       what looks like a new allele is found in both libraries at one share, whatever its cause
// How often each happens is learned from all places at once. The shares of new alleles are told by the single bases.
#include "solvus_core/gap_places.hpp"
#include <deque>
#include "solvus_core/gap_spread.hpp"

namespace solvus::gap {

// ---------------------------------------------------------------------------------------------------- sums
// Logarithm of the product of p over molecules, n of them in each group
GAP_WIDE inline double add_up(const float* p, const float* n, int groups) {
    float s[16] = {};
    int i = 0;
    for (; i + 16 <= groups; i += 16)
        for (int j = 0; j < 16; ++j) s[j] += n[i + j] * quick_log(std::max(p[i + j], 1e-30f));
    float t = 0;
    for (; i < groups; ++i) t += n[i] * quick_log(std::max(p[i], 1e-30f));
    for (float x : s) t += x;
    return static_cast<double>(t);
}
// The same of p + share * q for every share: the greatest of them, and the others against it
struct ByShare {
    double peak = kNo;
    std::array<double, kShares> at{};
};
GAP_WIDE inline ByShare add_up(const float* p, const float* q, const float* n, int groups) {
    alignas(64) float share[kShares], sum[kShares];
    for (int k = 0; k < kShares; ++k) {
        share[k] = static_cast<float>(kShare[k]);
        sum[k] = 0;
    }
    for (int i = 0; i < groups; ++i)
        for (int k = 0; k < kShares; ++k) sum[k] += n[i] * quick_log(std::max(p[i] + share[k] * q[i], 1e-30f));
    float most = sum[0];
    for (float x : sum) most = std::max(most, x);
    for (float& x : sum) x = quick_exp(x - most);
    ByShare out;
    out.peak = static_cast<double>(most);
    for (size_t k = 0; k < kShares; ++k) out.at[k] = static_cast<double>(sum[k]);
    return out;
}
inline void add_to(ByShare& to, double log_w, const std::array<double, kShares>& x) {
    if (log_w > to.peak) {
        const double f = to.peak > kNo / 10 ? std::exp(to.peak - log_w) : 0;
        for (double& y : to.at) y *= f;
        to.peak = log_w;
    }
    const double f = std::exp(log_w - to.peak);
    for (size_t k = 0; k < kShares; ++k) to.at[k] += f * x[k];
}
inline double log_under(const ByShare& x, const double* law) {  // logarithm of the sum, each share as often as the law says
    double sum = 0;
    for (size_t k = 0; k < kShares; ++k) sum += law[k] * x.at[k];
    return sum > 0 && x.peak > kNo / 10 ? x.peak + std::log(sum) : kNo;
}

// How likely the cells of a tumour have a copy of a chromosome that makes up this share of both: the other one is there so
// many times, and how often that is so falls with the square of the number
inline double present(double share) { return share < .5 ? share * share / ((1 - share) * (1 - share)) : 1; }

// ---------------------------------------------------------------------------------------------------- verdicts
struct Verdict {  // on a site: logarithms of the likelihood times what is known beforehand
    double inherited = kNo;                     // nothing new; the normal may have lost an allele
    double uneven = kNo;                        // of that, where molecules err at a repeat more often than is usual
    ByShare fresh, hidden, alike[2], damage;
    double sister = kNo;                        // the allele of the other copy: as likely as any new one, but the person had it
    double spliced = kNo;                       // molecules copied from messenger RNA lack an intron
    std::array<double, kMistakes> mistake = none();  // molecules show the same long gap by mistake, by how often they do
    int elsewhere = 0;                          // see Window
    bool long_gap = false;                      // window carries a >50 bp event
    static std::array<double, kMistakes> none() {
        std::array<double, kMistakes> x;
        x.fill(kNo);
        return x;
    }
    double normal_inherited = kNo;              // the first and the third as the normal alone sees them
    ByShare normal_hidden;
    double hidden_chance = 0;                   // that a second place, if mapped here, differs from this one
    bool more = false;                          // whether molecules show more than the likeliest inherited alleles
    int pair[2] = {0, 0};                       // these
    int own[2] = {0, 0}, changed = -1, to = 0;  // for the likeliest new allele: the inherited ones, which of them has changed, into what
};

inline size_t size_kind(size_t n, size_t m) { return static_cast<size_t>(std::min(7, static_cast<int>(std::bit_width(n > m ? n - m : m - n)) - 1)); }  // by powers of two

struct Hints {  // what the single bases of the same pair tell
    bool has_normal = true;
    std::array<double, 8> unlisted{1, 1, 1, 1, 1, 1, 1, 1};  // without a normal: share of the inherited gaps that no list tells, by size; see size_kind
    double rate = 0;                         // new bases for every inherited one
    double leak = 0;                         // share of the tumour's DNA in the normal
    double spliced = 0;                      // places where molecules lack an intron, from the gaps themselves
    std::vector<double> fraction, found;     // allele fractions, and how many new bases have each
    std::vector<Span> lost;                  // where the normal has lost one of the two copies
    std::vector<Span> tumor_loh;             // tumor-only pure LOH segments
};

constexpr double kChangedBase = 1e-3;  // chance of a biological base change beside a gap
constexpr double kCopiesDiffer = 2.5;  // by how much more two places of the genome differ than two people

// ---------------------------------------------------------------------------------------------------- what is known beforehand
// The laws applied to one site: what each molecule shows if it comes from an allele, and how likely alleles are
class Beforehand {
  public:
    Laws law;
    Spread spread;
    std::array<double, 8> unlisted{1, 1, 1, 1, 1, 1, 1, 1};  // see Hints
    double unlisted_share(const Site& s, int a) const {
        const size_t n = s.allele[static_cast<size_t>(a)].size(), m = s.allele[0].size();
        return n == m ? 1 : unlisted[size_kind(n, m)];
    }

    template <class F>
    static double sum_over_repeats(const Text& t, F&& f) {
        double sum = t.slots() * f(static_cast<int>(kPlain), 1);
        for (const Repeat& r : t.repeats) sum += f(static_cast<int>(r.kind), static_cast<int>(r.copies));
        return sum;
    }
    double chance_of_new(const Site& s) const {  // new gaps on one copy, if they were as common as inherited ones
        return s.lost ? 0 : sum_over_repeats(s.allele[0], [&](int c, int n) { return law.fresh_rate(c, n); });
    }
    double chance_outside(const Site& s) const { return s.lost ? 0 : s.allele[0].slots() * law.fresh_rate(kPlain, 1); }  // of them outside of repeats

    // ---- log-likelihood of a molecule's group under an allele, in double so that wide long-read windows do not underflow
    double log_junk_of(const Site& s, const Group& g, const EditView& d) const {
        if (!s.window->stands_out) return -1e6;
        const double e = law.junk_errors;
        if (d.n < 0) {
            const EditView& d0 = s.from(0, g.text);
            const int ev = std::max(static_cast<int>(d.events), static_cast<int>(d0.events));
            const int sp = std::max(static_cast<int>(d.spread), static_cast<int>(d0.spread));
            return std::max(-1e6, std::log(std::max(1e-300, law.junk[g.library][g.kin])) +
                                  s.allele[0].size() * std::log1p(-e) +
                                  ev * std::log(std::max(1e-300, e / 8)) - kTail * static_cast<double>(sp));
        }
        return std::max(-1e6, std::log(std::max(1e-300, law.junk[g.library][g.kin])) +
                              s.allele[0].size() * std::log1p(-e) +
                              d.events * std::log(std::max(1e-300, e / 8)) - kTail * static_cast<double>(d.spread));
    }
    double log_shown_by(const Site& s, int a, size_t i, int repeat = -1, int bases = 0) const {
        const Text& t = s.allele[static_cast<size_t>(a)];
        const Group& g = s.group[i];
        const EditView& d = s.from(a, g.text);
        const double lj = log_junk_of(s, g, d);
        if (d.n < 0) return lj;
        const uint8_t* q = s.trust(i, a);
        double z = t.slots() * static_cast<double>(*law.log_all(g.library, 2 * kPlain + g.reverse, 1, kAverage));
        double log_c = std::log(std::max(1e-300, s.window->stands_out ? 1 - law.junk[g.library][g.kin] : 1.0));
        for (size_t k = 0; k < t.repeats.size(); ++k)
            if (const uint8_t n = s.copies(g, a, k); !(n & Site::kPartOfAnother))
                z += static_cast<double>(*law.log_all(g.library, t.repeats[k].context[g.reverse], n, q[k]));
        const auto change = [&](const Change& x, int j) {
            const Slip e = slip_of(s, a, x, g, q, j);
            const double fac = x.size ? static_cast<double>(size_within(x.size, e.unit) * law.odds(g.library, e.context, e.copies, e.tier)[e.step]) : kChangedBase;
            log_c += std::log(std::max(1e-300, fac));
        };
        bool met = repeat < 0;
        for (int j = 0; j < d.n; ++j) {
            Change x = d.change[static_cast<size_t>(j)];
            if (repeat >= 0 && x.repeat == repeat) {
                met = true;
                x.size = static_cast<int16_t>(x.size - bases);
                if (!x.size) continue;
            }
            change(x, j);
        }
        if (!met) change({static_cast<int16_t>(repeat), 0, static_cast<int16_t>(-bases), 0}, 0);
        return log_sum(log_c - z, lj);
    }
    double log_likelihood(const Site& s, int a, size_t i, int repeat = -1, int bases = 0) const {
        const double lp = log_shown_by(s, a, i, repeat, bases);
        return a && s.group[i].inside ? log_sum(lp, log_shown_by(s, 0, i)) - M_LN2 : lp;
    }
    float likelihood(const Site& s, int a, size_t i, int repeat = -1, int bases = 0) const {
        return static_cast<float>(std::exp(std::clamp(log_likelihood(s, a, i, repeat, bases), -80.0, 0.0)));
    }
    struct Slip {
        int context, copies, unit, tier, step;
    };
    static Slip slip_of(const Site& s, int a, const Change& x, const Group& g, const uint8_t* trust, int number) {
        const Text& t = s.allele[static_cast<size_t>(a)];
        if (x.repeat < 0) return {2 * kPlain + g.reverse, 1, 1, trust[t.repeats.size() + static_cast<size_t>(number)], x.size ? step_of(x.size, 1) : kSame};
        const Repeat& r = t.repeats[static_cast<size_t>(x.repeat)];
        return {r.context[g.reverse], s.copies(g, a, static_cast<size_t>(x.repeat)) & ~Site::kPartOfAnother, r.unit, trust[x.repeat], step_of(x.size, r.unit)};
    }

    // ---- how likely alleles are
    // What changes an allele at one place changes it at another one nearby in one case of fifty: that is no second event
    static constexpr double kNearby = .02;
    double log_differs(const Site& s, int a, int b) const {  // that an inherited copy shows b where another shows a, one change after the other
        const auto born = [&](int c, int n) { return law.born[c][n]; };
        if (a == b) return std::log1p(-std::min(.75, sum_over_repeats(s.allele[static_cast<size_t>(a)], born)));
        const auto way = [&](int x, int y) {
            const EditView& d = s.between(x, y);
            if (d.n < 0) return -25. - 2 * d.events;
            const Text& t = s.allele[static_cast<size_t>(x)];
            double sum = 0;
            int gaps = 0;
            for (int j = 0; j < d.n; ++j) {
                gaps += d.change[static_cast<size_t>(j)].size != 0;
                const Change& c = d.change[static_cast<size_t>(j)];
                sum += log_change(t, c, law.inherited, born, c.repeat < 0 ? 1 : t.repeats[static_cast<size_t>(c.repeat)].copies);
            }
            return gaps > 1 ? sum + (gaps - 1) * std::log1p(kNearby / sum_over_repeats(t, born)) : sum;
        };
        return log_sum(way(a, b), way(b, a)) - M_LN2;  // either may be the older one
    }
    // Chance of a new allele b on a copy that carries a, for a rate of one
    double log_new(const Site& s, int a, int b) const {
        const Text& t = s.allele[static_cast<size_t>(a)];
        const EditView& d = s.between(a, b);
        if (d.n <= 0) return kNo;
        const auto rate = [&](int c, int n) { return law.fresh_rate(c, n); };
        double sum = 0;
        int gaps = 0;
        for (int j = 0; j < d.n; ++j) {
            gaps += d.change[static_cast<size_t>(j)].size != 0;
            const Change& x = d.change[static_cast<size_t>(j)];
            sum += log_change(t, x, law.fresh, rate, x.repeat < 0 ? 1 : s.most_copies(a, static_cast<size_t>(x.repeat)));
        }
        return gaps ? sum + (gaps - 1) * std::log(kNearby / sum_over_repeats(t, rate)) : kNo;
    }
    // How often molecules of a library from allele a are usually read as allele b; of errors, too, one seldom comes alone
    double log_usual(const Site& s, int a, int b, int library) const {
        const Text& t = s.allele[static_cast<size_t>(a)];
        const EditView& d = s.between(a, b);
        double sum = 0;
        int gaps = 0;
        for (int j = 0; j < d.n; ++j) {
            const Change& x = d.change[static_cast<size_t>(j)];
            gaps += x.size != 0;
            const Repeat outside, &r = x.repeat < 0 ? outside : t.repeats[static_cast<size_t>(x.repeat)];
            sum += std::log(x.size ? 1e-100 + static_cast<double>(size_within(x.size, r.unit)) * law.usual(library, r.kind, x.repeat < 0 ? 1 : s.most_copies(a, static_cast<size_t>(x.repeat)))[step_of(x.size, r.unit)] : kChangedBase);
        }
        const auto any = [&](int kind, int copies) {
            const double* u = law.usual(library, kind, copies);
            return std::accumulate(u, u + kSteps, 0.);
        };
        return gaps > 1 ? sum + (gaps - 1) * std::log1p(kNearby / std::max(1e-12, sum_over_repeats(t, any))) : sum;
    }

    // ---- logarithms of likelihood and prior together
    double rate_of(const Verdict& v) const { return v.long_gap ? law.long_rate : law.rate; }
    double as_new(const Verdict& v) const { return log_under(v.fresh, law.share) + std::log(rate_of(v)); }
    double as_hidden(const Verdict& v) const { return log_under(v.hidden, law.hidden); }
    // Long gaps are found in both libraries, for whatever cause, as much more rarely than short ones as they are new more rarely
    double as_alike(const Verdict& v) const { return log_sum(log_under(v.alike[0], law.alike[0]), log_under(v.alike[1], law.alike[1])) + std::log(rate_of(v) / law.rate); }
    double as_damage(const Verdict& v) const { return log_under(v.damage, law.damage); }
    double log_damage_change(const Site& s, int a, int b) const {
        const EditView& d = s.between(a, b);
        if (d.n <= 0) return kNo;
        double sum = 0;
        int gaps = 0;
        for (int j = 0; j < d.n; ++j) {
            const Change& x = d.change[static_cast<size_t>(j)];
            gaps += x.size != 0;
            sum += x.size ? std::log(law.turnover[static_cast<int>(kPlain)][1]) + law.inherited.log_p(x.size, 1, kPlain) : std::log(kChangedBase / 3.);
        }
        return gaps ? sum + (gaps - 1) * std::log(kNearby / std::max(1e-12, s.allele[static_cast<size_t>(a)].slots() * law.turnover[static_cast<int>(kPlain)][1])) : kNo;
    }
    double as_sister(const Verdict& v) const { return v.sister + std::log(rate_of(v)); }
    double as_spliced(const Verdict& v) const { return law.spliced > 0 ? v.spliced + std::log(law.spliced) : kNo; }
    double as_mistake(const Verdict& v) const {
        double sum = kNo;
        for (size_t k = 0; k < kMistakes; ++k) sum = log_sum(sum, v.mistake[k] + std::log(law.mistake[v.elsewhere][k]));
        return sum;
    }
    double as_noise(const Verdict& v) const { return log_sum(log_sum(log_sum(log_sum(as_hidden(v), as_alike(v)), as_damage(v)), as_spliced(v)), as_mistake(v)); }
    double as_old(const Verdict& v) const { return log_sum(log_sum(v.inherited, as_sister(v)), as_noise(v)); }
    double log_odds(const Verdict& v) const { return v.changed < 0 ? kNo : as_new(v) - as_old(v); }  // that the likeliest new allele is one
    bool has_normal = true;
    double posterior(const Verdict& v) const { return v.changed < 0 ? 0 : 1 / (1 + std::exp(std::clamp(-log_odds(v), -700., 700.))); }

  protected:
    template <class F>
    static double log_change(const Text& t, const Change& x, const Sizes& sizes, F&& rate, int copies) {
        if (!x.size) return std::log(kChangedBase / 3);
        if (x.repeat < 0) return std::log(rate(static_cast<int>(kPlain), 1)) + sizes.log_p(x.size, 1, kPlain);
        const Repeat& r = t.repeats[static_cast<size_t>(x.repeat)];
        return std::log(rate(static_cast<int>(r.kind), copies)) + sizes.log_p(x.size, r.unit, r.kind);
    }
};

// ---------------------------------------------------------------------------------------------------- one site
struct Already {  // a new allele that the tumour has, and on which copy of the chromosome
    int copy = 0, to = 0;
};

class Case {  // a site under every explanation
  public:
    Verdict verdict;

    // may_be_more: whether anything can be new, hidden or alike. own, already: the inherited alleles and the new ones, if some are
    // known; then the question is what else is new
    Case(const Beforehand& known, const Site& s, bool may_be_more, const int* own = nullptr, const std::vector<Already>& already = {}) : known_(known), law_(known.law), s_(s), w_(scratch()), ng_(s.group.size()), n_tumour_(s.first[2]), n_normal_(static_cast<int>(s.group.size()) - s.first[2]), alleles_(static_cast<int>(s.allele.size())), no_labels_(s.no_labels()), already_(already) {
        count();
        if (own) {
            differs_.assign(static_cast<size_t>(alleles_) * static_cast<size_t>(alleles_), 1);
            pair_.push_back({{own[0], own[1]}});
        } else {
            pairs();
        }
        origins();
        two_alleles();
        one_more(may_be_more);
        if (shift_t_ != 0.0 || shift_n_ != 0.0) {
            const double sa = shift_t_ + shift_n_;
            for (Pair& q : pair_)
                for (int z = 0; z < kConfigs; ++z) {
                    if (q.tumour[at(z)] > kNo / 10) q.tumour[at(z)] += shift_t_;
                    if (q.normal[at(z)] > kNo / 10) q.normal[at(z)] += shift_n_;
                }
            const auto add_s = [](double& v, double d) { if (v > kNo / 10) v += d; };
            add_s(verdict.inherited, sa);
            add_s(verdict.uneven, sa);
            add_s(verdict.sister, sa);
            add_s(verdict.spliced, sa);
            add_s(verdict.fresh.peak, sa);
            add_s(verdict.hidden.peak, sa);
            add_s(verdict.damage.peak, sa);
            add_s(verdict.alike[0].peak, sa);
            add_s(verdict.alike[1].peak, sa);
            for (double& m : verdict.mistake) add_s(m, sa);
            add_s(verdict.normal_inherited, shift_n_);
            add_s(verdict.normal_hidden.peak, shift_n_);
        }
    }

    // What the site tells about the laws, as far as nothing is new
    void teach(Counts& told) const {
        const double all = log_sum(known_.as_old(verdict), known_.as_new(verdict));
        for (const Pair& q : pair_)
            for (int z = 0; z < kConfigs; ++z) {
                if (!counts(q, z)) continue;
                const double weight = std::exp(q.log_p + log_origin(q, z) + q.tumour[at(z)] + q.normal[at(z)] + q.uneven[at(z)] - all);
                if (!q.same() && !no_labels_) {
                    told.split += Counts::whole(s_.weight * weight);
                    if (z >= 2) told.unlabelled += Counts::whole(s_.weight * weight);
                }
                if (weight >= 1e-3 && !s_.window->long_gap) teach_noise(q, z, s_.weight * weight, told);
            }
    }

  private:
    static constexpr int kConfigs = 4;  // labels that mean something or nothing, two values of the tumour's share for each
    struct Pair {                       // of inherited alleles
        int a[2] = {0, 0};
        double log_p = 0, all = kNo, of_normal = kNo;  // its chance; that times the likelihood, and times that of the normal alone
        std::array<double, kConfigs> tumour{}, normal{}, uneven{};  // log likelihoods; how much likelier all is if a repeat has its own measure
        bool same() const { return a[0] == a[1]; }
    };
    struct Scratch {
        std::vector<float> like, n, to_first, to_second, p, q, r, s, at, by, now[2], then[2];
        std::vector<double> log_ll, log_scale;
        std::vector<std::array<int, 3>> after_keys;
        std::deque<std::vector<float>> after_pool;
    };
    static Scratch& scratch() {
        static thread_local Scratch w;
        return w;
    }

    const Beforehand& known_;
    const Laws& law_;
    const Site& s_;
    Scratch& w_;
    const size_t ng_;
    const int n_tumour_, n_normal_, alleles_;
    const bool no_labels_;
    const std::vector<Already> already_;
    std::vector<double> part_[2];                 // of the tumour's molecules of either copy: that of the inherited allele, and of each new one
    std::vector<std::array<double, 6>> count_;    // molecules that show an allele, by library and copy
    std::vector<Pair> pair_;
    std::vector<double> differs_;
    double log_z_[kConfigs] = {};
    using ByExcess = std::array<double, Spread::kMore>;
    struct Excess {  // of one change: more molecules show it than is usual, of both copies if they have the same place
        int repeat[2] = {-1, -1}, bases = 0;  // in a repeat: which one of the allele of each copy, and what comes to it
        int to[2] = {-1, -1};                 // of any other kind: what is shown instead of the allele of each copy
        Spread::Chance chance;
        std::vector<float> at;       // what molecules of the two alleles show after that change
        double both = 0, alone = 0;  // logarithms of how much likelier both libraries are than by the usual measure, and the normal alone
    };
    std::vector<Excess> excess_;
    std::vector<int> order_;                                   // those that make the molecules likelier, the likeliest first
    // after_keys & pointer-stable after_pool live in thread-local Scratch
    double likeliest_ = kNo;
    double shift_t_ = 0.0, shift_n_ = 0.0;

    static size_t at(int z) { return static_cast<size_t>(z); }
    bool used(int z) const { return log_z_[z] > kNo / 10; }
    // with two alleles alike the origin of the molecules does not matter: the first configuration stands for all
    bool alike(const Pair& q) const { return q.same() && already_.empty(); }
    bool counts(const Pair& q, int z) const {
        if (!used(z)) return false;
        for (int y = 0; y < z && alike(q); ++y)
            if (used(y)) return false;
        return true;
    }
    double log_origin(const Pair& q, int z) const {
        double x = log_z_[z];
        for (int y = z + 1; y < kConfigs && alike(q); ++y)
            if (used(y)) x = log_sum(x, log_z_[y]);
        return x;
    }
    double differ(int a, int b) {
        double& x = differs_[static_cast<size_t>(a * alleles_ + b)];
        if (x > 0) x = known_.log_differs(s_, a, b);
        return x;
    }
    const float* like(int a) {
        return &w_.like[static_cast<size_t>(a) * ng_];
    }

    void count() {
        w_.n.resize(ng_);
        w_.p.resize(ng_);
        w_.q.resize(ng_);
        w_.r.resize(ng_);
        w_.s.resize(ng_);
        w_.by.resize(ng_);
        w_.like.resize(static_cast<size_t>(alleles_) * ng_);
        w_.log_ll.resize(static_cast<size_t>(alleles_) * ng_);
        w_.log_scale.assign(ng_, -1e300);
        w_.after_keys.clear();
        for (int a = 0; a < alleles_; ++a) {
            double* row = &w_.log_ll[static_cast<size_t>(a) * ng_];
            for (size_t i = 0; i < ng_; ++i) {
                const double ll = known_.log_likelihood(s_, a, i);
                row[i] = ll;
                if (ll > w_.log_scale[i]) w_.log_scale[i] = ll;
            }
        }
        shift_t_ = shift_n_ = 0.0;
        for (size_t i = 0; i < ng_; ++i) {
            w_.log_scale[i] = w_.log_scale[i] < -45.0 ? (w_.log_scale[i] + 20.0) : 0.0;
            if (w_.log_scale[i] != 0.0)
                (i < static_cast<size_t>(n_tumour_) ? shift_t_ : shift_n_) += static_cast<double>(s_.group[i].n) * w_.log_scale[i];
        }
        for (int a = 0; a < alleles_; ++a) {
            const double* row = &w_.log_ll[static_cast<size_t>(a) * ng_];
            float* x = &w_.like[static_cast<size_t>(a) * ng_];
            for (size_t i = 0; i < ng_; ++i) x[i] = static_cast<float>(std::exp(std::clamp(row[i] - w_.log_scale[i], -82.0, 0.0)));
        }
        count_.assign(static_cast<size_t>(alleles_), {});
        for (size_t i = 0; i < ng_; ++i) {
            const Group& g = s_.group[i];
            w_.n[i] = g.n;
            if (const int a = s_.allele_of[g.text]; a >= 0) count_[static_cast<size_t>(a)][static_cast<size_t>(g.library * 3 + g.copy)] += static_cast<double>(g.n);
        }
    }

    // The inherited alleles that a copy of the chromosome may carry
    std::vector<int> candidates(int c) const {
        std::vector<int> v;
        const auto put = [&](int a) {
            if (v.size() < 10 && std::find(v.begin(), v.end(), a) == v.end()) v.push_back(a);
        };
        const auto top = [&](int l, int copy, double least, size_t most) {
            std::vector<std::pair<double, int>> x;
            for (int a = 0; a < alleles_; ++a)
                if (const double n = count_[static_cast<size_t>(a)][static_cast<size_t>(l * 3 + copy)]; n > 0) x.push_back({-n, a});
            std::sort(x.begin(), x.end());
            for (size_t i = 0; i < x.size() && i < most; ++i)
                if (!i || -x[i].first >= least * s_.depth[l][copy]) put(x[i].second);
        };
        top(1, c, kWorthACopy, 3);
        top(0, c, kWorthACopy, 2);
        if (s_.depth[1][c]) put(s_.middle[1][c]);
        if (s_.depth[0][c]) put(s_.middle[0][c]);
        top(1, 0, kWorthACopy, 3);
        top(0, 0, kWorthACopy, 2);
        if (!s_.depth[1][c] && !s_.depth[0][c] && s_.depth[0][0]) put(s_.middle[0][0]);
        for (const int l : {1, 0})
            for (const int a : s_.either[l])
                if (a >= 0) put(a);
        if (v.empty()) {
            top(1, 3 - c, .25, 2);
            top(0, 3 - c, .3, 1);
            put(0);
        }
        return v;
    }
    void pairs() {
        differs_.assign(static_cast<size_t>(alleles_) * static_cast<size_t>(alleles_), 1);
        const std::vector<int> first = candidates(1), second = no_labels_ ? first : candidates(2);
        for (int a : first)
            for (int b : second) {
                if (no_labels_ && b < a) continue;
                Pair p;
                p.a[0] = a;
                p.a[1] = b;
                const double la = differ(0, a), lb = differ(0, b);
                if (a == b)
                    p.log_p = la + std::log(law_.both_alike + (1 - law_.both_alike) * std::exp(la));
                else  // the second copy comes from the reference or from the first one, whichever is likelier
                    p.log_p = log_sum(la + log_sum(lb, differ(a, b)), lb + log_sum(la, differ(b, a))) - 2 * M_LN2 + std::log(1 - law_.both_alike) + (no_labels_ ? M_LN2 : 0);
                p.log_p += std::log(known_.unlisted_share(s_, a)) + (a == b ? 0 : std::log(known_.unlisted_share(s_, b)));
                pair_.push_back(p);
            }
    }

    // How likely each copy is the origin of a molecule, given its label
    void origins() {
        w_.to_first.resize(kConfigs * ng_);
        w_.to_second.resize(kConfigs * ng_);
        for (int z = 0; z < kConfigs; ++z) {
            const Shares& x = z < 2 ? s_.labelled : s_.unlabelled;
            log_z_[z] = z % 2 < x.n && x.log_weight[z % 2] > -14 ? x.log_weight[z % 2] : kNo;
            if (!used(z)) continue;
            for (size_t i = 0; i < ng_; ++i) {
                const Group& g = s_.group[i];
                const double p = g.library ? s_.normal_share : x.at[z % 2], e = z < 2 ? law_.wrong_label[g.votes] : .5;
                const double a = (g.copy == 0 ? 1 : g.copy == 1 ? 1 - e : e) * p, b = (g.copy == 0 ? 1 : g.copy == 2 ? 1 - e : e) * (1 - p);
                w_.to_first[at(z) * ng_ + i] = static_cast<float>(a / (a + b));
                w_.to_second[at(z) * ng_ + i] = static_cast<float>(b / (a + b));
            }
        }
    }
    const float* toward(int copy, int z) const { return &(copy ? w_.to_second : w_.to_first)[at(z) * ng_]; }
    double log_kept(int copy, int z) const {  // of the tumour's copies, twice the share of this one
        if (no_labels_) return 0;
        const double share = z < 2 ? s_.labelled.at[z] : s_.unlabelled.at[z - 2];
        return std::log(2 * std::clamp(copy ? 1 - share : share, .002, .998));
    }
    // Changes arise on copies that tumour cells have. If this one is rarer than the other, either cells have lost it, and then
    // what is left of it is not theirs, or they have the other one that many times: the more, the less often
    double log_present(int copy, int z) const {
        const double share = z < 2 ? s_.labelled.at[z] : s_.unlabelled.at[z - 2];
        return std::log(present(std::clamp(copy ? 1 - share : share, .002, .998)));
    }
    void nothing_more(const Pair& q, int z) {  // p: what molecules show if there are two alleles, and the new ones that are known
        if (!already_.empty()) parts(q, z);
        const float *a = now(q, 0), *b = now(q, 1), *f = toward(0, z), *g = toward(1, z);
        for (size_t i = 0; i < ng_; ++i) w_.p[i] = f[i] * a[i] + g[i] * b[i];
    }
    // What molecules of a copy show: in the tumour some of them carry new alleles
    const float* now(const Pair& q, int copy) { return already_.empty() ? like(q.a[copy]) : w_.now[copy].data(); }
    template <class F>
    const float* mixed(std::vector<float>& to, int copy, const float* own, F&& of) {  // of(new allele): what its molecules show
        to.resize(ng_);
        const auto n_tumour = static_cast<size_t>(n_tumour_);
        const auto leak = static_cast<float>(law_.leak), new_share = static_cast<float>(1 - part_[copy][0]);
        for (size_t i = 0; i < ng_; ++i) to[i] = own[i] * (1.f - (i < n_tumour ? 1.f : leak) * new_share);
        for (size_t k = 0; k < already_.size(); ++k) {
            if (already_[k].copy != copy) continue;
            const float *x = of(already_[k].to), part = static_cast<float>(part_[copy][k + 1]);
            for (size_t i = 0; i < ng_; ++i) to[i] += (i < n_tumour ? 1.f : leak) * part * x[i];
        }
        return to.data();
    }
    void parts(const Pair& q, int z) {  // the likeliest ones
        for (int c = 0; c < 2; ++c) {
            const auto here = static_cast<double>(std::count_if(already_.begin(), already_.end(), [&](const Already& x) { return x.copy == c; }));
            part_[c].assign(already_.size() + 1, 0.);
            part_[c][0] = 1 / (1 + here);
            for (size_t k = 0; k < already_.size(); ++k) part_[c][k + 1] = already_[k].copy == c ? 1 / (1 + here) : 0;
        }
        for (int it = 0; it < 30; ++it) {
            for (int c = 0; c < 2; ++c) mixed(w_.now[c], c, like(q.a[c]), [&](int a) { return like(a); });
            std::vector<double> sum[2];
            for (int c = 0; c < 2; ++c) {
                sum[c].assign(already_.size() + 1, 0.);
                const float* t = toward(c, z);
                for (size_t k = 0; k <= already_.size(); ++k) {
                    if (part_[c][k] <= 0) continue;
                    const float* x = like(k ? already_[k - 1].to : q.a[c]);
                    for (size_t i = 0; i < static_cast<size_t>(n_tumour_); ++i) sum[c][k] += part_[c][k] * static_cast<double>(w_.n[i] * t[i] * x[i] / std::max(1e-30f, toward(0, z)[i] * w_.now[0][i] + toward(1, z)[i] * w_.now[1][i]));
                }
                const double all = std::accumulate(sum[c].begin(), sum[c].end(), 0.);
                for (size_t k = 0; k <= already_.size() && all > 0; ++k) part_[c][k] = sum[c][k] / all;
            }
        }
        for (int c = 0; c < 2; ++c) mixed(w_.now[c], c, like(q.a[c]), [&](int a) { return like(a); });
    }

    void two_alleles() {
        double lost = kNo;
        for (Pair& q : pair_) {
            for (int z = 0; z < kConfigs; ++z) {
                if (!counts(q, z)) continue;
                nothing_more(q, z);
                q.tumour[at(z)] = add_up(w_.p.data(), w_.n.data(), n_tumour_);
                q.normal[at(z)] = add_up(w_.p.data() + n_tumour_, w_.n.data() + n_tumour_, n_normal_);
                for (int y = z + 1; y < kConfigs && alike(q); ++y) {
                    q.tumour[at(y)] = q.tumour[at(z)];
                    q.normal[at(y)] = q.normal[at(z)];
                }
                const double log_w = q.log_p + log_origin(q, z) + q.normal[at(z)];
                q.of_normal = log_sum(q.of_normal, log_w);
                q.all = log_sum(q.all, log_w + q.tumour[at(z)]);
            }
            verdict.normal_inherited = log_sum(verdict.normal_inherited, q.of_normal);
            verdict.inherited = log_sum(verdict.inherited, q.all);
            if (!s_.lost || !q.same()) continue;
            for (const int b : s_.fresh) {  // the tumour still has the copy that the normal has lost: its allele looks new
                if (b == q.a[0]) continue;
                const float *x = like(b), *y = like(q.a[0]);
                for (size_t i = 0; i < static_cast<size_t>(n_tumour_); ++i) w_.q[i] = x[i] - y[i];
                const ByShare t = add_up(y, w_.q.data(), w_.n.data(), n_tumour_);
                lost = log_sum(lost, q.of_normal + differ(q.a[0], b) + t.peak + std::log(std::accumulate(t.at.begin(), t.at.end(), 0.) / kShares));
            }
        }
        verdict.inherited = log_sum(verdict.inherited, lost);
    }

    // ---- one more allele on one of the copies: in the tumour, in both libraries at one share, or from another place of the genome
    void one_more(bool of_any_origin) {  // or by errors alone
        struct Other {
            int allele;
            bool may_be_new;
        };
        std::vector<Other> other;
        for (const int a : s_.fresh) other.push_back({a, true});
        const double normal = s_.depth[1][0] + s_.depth[1][1] + s_.depth[1][2];
        for (int a = 0; a < alleles_; ++a) {
            const auto& c = count_[static_cast<size_t>(a)];
            if (c[3] + c[4] + c[5] >= std::max(3., .12 * normal) && std::find(s_.fresh.begin(), s_.fresh.end(), a) == s_.fresh.end()) other.push_back({a, false});
        }
        likeliest_ = verdict.inherited;
        const double changes = Beforehand::sum_over_repeats(s_.allele[0], [&](int c, int n) { return law_.born[c][n]; });
        verdict.elsewhere = s_.window->elsewhere;
        verdict.long_gap = s_.window->long_gap;
        verdict.hidden_chance = 1 - std::exp(-kCopiesDiffer * Beforehand::sum_over_repeats(s_.allele[0], [&](int c, int n) { return law_.turnover[c][n]; }));
        const double log_changes = std::log(std::min(.75, changes)), log_hidden = std::log(verdict.hidden_chance / 2);
        double best_of_normal = kNo, greatest = kNo, likeliest = kNo;
        for (const Pair& q : pair_) best_of_normal = std::max(best_of_normal, q.of_normal);
        std::vector<More> more;
        for (Pair& q : pair_) {
            if (known_.has_normal && law_.leak <= 0 && q.of_normal < best_of_normal - 16) continue;  // the normal does not have these alleles
            const bool twice = no_labels_ && alike(q);        // either copy may be the one
            more.clear();
            excess_.clear();
            const auto has_gap = [&](int x, int y) {
                const EditView diff = s_.between(x, y);
                return diff.n < 0 || std::any_of(diff.change.begin(), diff.change.begin() + diff.n, [](const Change& c) { return c.size != 0; });
            };
            for (int of = 0; of < (twice ? 1 : 2); ++of)
                for (const auto& [b, may_be_new] : other) {
                    if (b == q.a[of] || !has_gap(q.a[of], b) || std::any_of(already_.begin(), already_.end(), [&](const Already& x) { return x.to == b; })) continue;
                    More m;
                    m.of = of;
                    m.to = b;
                    m.sister = b == q.a[1 - of];
                    m.may_be_new = may_be_new;
                    m.log_new = known_.log_new(s_, q.a[of], b);
                    for (const Already& x : already_)  // it may have come from another new one
                        if (x.copy == of) m.log_new = log_sum(m.log_new, known_.log_new(s_, x.to, b));
                    m.log_hidden = log_hidden - M_LN2 + (!has_gap(0, b) ? (b == 0 ? 0 : differ(0, b)) : log_sum(differ(0, b), differ(q.a[of], b)) - log_changes);
                    const EditView d = s_.between(q.a[of], b);
                    m.outside = std::any_of(d.change.begin(), d.change.begin() + std::max<int>(0, d.n), [](const Change& c) { return c.size && c.repeat < 0; });
                    if (d.n == 1 && d.change[0].size && d.change[0].repeat >= 0)
                        m.excess = excess_of(q, of, d.change[0]);
                    else if (d.n > 0 && !m.sister && !s_.window->long_gap)
                        m.excess = excess_of(q, of, b);
                    const int intron = static_cast<int>(s_.allele[static_cast<size_t>(q.a[of])].s.size()) - static_cast<int>(s_.allele[static_cast<size_t>(b)].s.size());
                    m.log_spliced = intron >= kLeastIntron ? std::log(law_.turnover[kPlain][1]) + law_.inherited.log_any_size(-intron) + log_intron(s_.allele[static_cast<size_t>(q.a[of])].s, s_.allele[static_cast<size_t>(b)].s) : kNo;
                    more.push_back(m);
                }
            for (int z = 0; z < kConfigs; ++z) {
                if (!used(z)) continue;
                nothing_more(q, z);
                if (counts(q, z)) err_more(q, z);
                for (More& m : more)
                    if (of_any_origin) see(q, z, m, q.log_p + (twice ? M_LN2 : 0) + log_z_[z]);
            }
            if (q.all > likeliest) {
                likeliest = q.all;
                std::copy(q.a, q.a + 2, verdict.pair);
            }
            for (const More& m : more) {
                if (m.sister) {
                    verdict.sister = log_sum(verdict.sister, m.as_new);
                } else if (m.as_new > greatest) {
                    greatest = m.as_new;
                    std::copy(q.a, q.a + 2, verdict.own);
                    verdict.changed = m.of;
                    verdict.to = m.to;
                }
            }
        }
        verdict.more = !other.empty();
    }

    struct More {
        int of = 0, to = 0;                                  // the copy that carries it, the allele
        bool sister = false, may_be_new = false, outside = false;  // the allele of the other copy; whether the tumour shows it; no change of a repeat
        int excess = -1;                                     // the same change as an error
        double log_new = kNo, log_hidden = kNo, log_spliced = kNo;  // chance of the change as a new one, of the allele of another place of the genome, and of an intron
        double as_new = kNo;                                 // what it comes to as a new one
    };

    // ---- places at which molecules err by a measure of their own
    int excess_of(const Pair& q, int of, const Change& x) {  // number of the change of this copy's allele among those of both
        for (size_t k = 0; k < excess_.size(); ++k)
            if (excess_[k].repeat[of] == x.repeat && excess_[k].bases == x.size) return static_cast<int>(k);
        const Text &here = s_.allele[static_cast<size_t>(q.a[of])], &other = s_.allele[static_cast<size_t>(q.a[1 - of])];
        const Repeat& r = here.repeats[static_cast<size_t>(x.repeat)];
        Excess e;
        e.repeat[of] = x.repeat;
        e.repeat[1 - of] = q.same() ? x.repeat : counterpart(here, r, other);
        e.bases = x.size;
        e.chance = known_.spread.at_repeat(r.kind, s_.most_copies(q.a[of], static_cast<size_t>(x.repeat)), step_of(x.size, r.unit));
        excess_.push_back(std::move(e));
        return static_cast<int>(excess_.size()) - 1;
    }
    int excess_of(const Pair& q, int of, int to) {
        for (size_t k = 0; k < excess_.size(); ++k)
            if (excess_[k].to[of] == to) return static_cast<int>(k);
        Excess e;
        e.to[of] = to;
        if (q.same()) e.to[1 - of] = to;
        e.chance = known_.spread.of_other(known_.log_usual(s_, q.a[of], to, 0), known_.log_usual(s_, q.a[of], to, 1));
        excess_.push_back(std::move(e));
        return static_cast<int>(excess_.size()) - 1;
    }
    static int counterpart(const Text& of, const Repeat& x, const Text& in) {  // the same repeat in another allele, -1 if it has none
        const int longer = in.size() - of.size();
        for (size_t k = 0; k < in.repeats.size(); ++k) {
            const Repeat& y = in.repeats[k];
            if (y.unit == x.unit && y.context[0] == x.context[0] && std::min(std::abs(y.from - x.from), std::abs(y.to - x.to - longer)) < x.unit) return static_cast<int>(k);
        }
        return -1;
    }
    static ByExcess with_none(const ByShare& x, double none, double& top) {  // likelihoods by excess, none first, against the greatest
        top = std::max(none, x.peak);
        ByExcess y;
        y[0] = std::exp(none - top);
        for (size_t k = 0; k < kShares; ++k) y[k + 1] = x.at[k] * std::exp(x.peak - top);
        return y;
    }
    const float* after(int allele, int repeat, int bases) {
        if (repeat < 0) return like(allele);
        const std::array<int, 3> key{allele, repeat, bases};
        for (size_t k = 0; k < w_.after_keys.size(); ++k)
            if (w_.after_keys[k] == key) return w_.after_pool[k].data();
        const size_t idx = w_.after_keys.size();
        w_.after_keys.push_back(key);
        if (idx >= w_.after_pool.size()) w_.after_pool.emplace_back();
        std::vector<float>& x = w_.after_pool[idx];
        x.resize(ng_);
        for (size_t i = 0; i < ng_; ++i)
            x[i] = static_cast<float>(std::exp(std::clamp(known_.log_likelihood(s_, allele, i, repeat, bases) - w_.log_scale[i], -82.0, 15.0)));
        return x.data();
    }
    const float* shown(const Pair& q, const Excess& e, int copy) {
        const float* own = e.to[copy] >= 0 ? like(e.to[copy]) : after(q.a[copy], e.repeat[copy], e.bases);
        return already_.empty() ? own : mixed(w_.then[copy], copy, own, [&](int a) { return beside(q, e, copy, a); });
    }
    const float* beside(const Pair& q, const Excess& e, int copy, int allele) {  // the same change of another allele
        const int from = e.repeat[copy] < 0 ? 1 - copy : copy;
        if (e.repeat[from] < 0) return like(allele);
        const Text& there = s_.allele[static_cast<size_t>(q.a[from])];
        return after(allele, counterpart(there, there.repeats[static_cast<size_t>(e.repeat[from])], s_.allele[static_cast<size_t>(allele)]), e.bases);
    }
    // How much likelier the molecules are by this excess than by p, which it changes to the likeliest shares; and what the
    // tumour and the normal then tell. Or by that of the normal, where the tumour's molecules tell nothing of theirs
    struct Likelier {
        double both = 0, alone = 0;
        void operator+=(const Likelier& x) {
            both += x.both;
            alone += x.alone;
        }
    };
    Likelier err_more(const Excess& e, const float* at, std::vector<float>& p, double& tumour, double& normal, bool of_normal_only = false) {
        for (size_t i = 0; i < ng_; ++i) w_.by[i] = at[i] - p[i];
        double top[2];
        const auto n_tumour = static_cast<size_t>(n_tumour_);
        ByExcess in_tumour;
        const ByExcess in_normal = with_none(add_up(p.data() + n_tumour, w_.by.data() + n_tumour, w_.n.data() + n_tumour, n_normal_), normal, top[1]);
        if (of_normal_only) {
            in_tumour.fill(1);
            top[0] = tumour;
        } else {
            in_tumour = with_none(add_up(p.data(), w_.by.data(), w_.n.data(), n_tumour_), tumour, top[0]);
        }
        double both = 1e-300, alone = 1e-300, most[2] = {0, 0};
        size_t best[2] = {0, 0};
        ByExcess of_normal{};
        for (size_t i = 0; i < Spread::kMore; ++i) {
            double of_row = 0;
            for (size_t j = 0; j < Spread::kMore; ++j) {
                const double x = e.chance(i, j) * in_normal[j];
                of_row += x;
                of_normal[j] += x * in_tumour[i];
            }
            alone += of_row;
            both += of_row *= in_tumour[i];
            if (of_row > most[0]) {
                most[0] = of_row;
                best[0] = i;
            }
        }
        for (size_t j = 0; j < Spread::kMore; ++j)
            if (of_normal[j] > most[1]) {
                most[1] = of_normal[j];
                best[1] = j;
            }
        if (of_normal_only) best[0] = 0;
        const Likelier x{std::max(0., top[0] - tumour + top[1] - normal + std::log(both)), std::max(0., top[1] - normal + std::log(alone))};
        if (x.both > 0) {
            for (size_t i = 0; i < ng_; ++i)
                if (const size_t k = best[i >= n_tumour]) p[i] += static_cast<float>(kShare[k - 1]) * w_.by[i];
            tumour = top[0] + std::log(std::max(1e-300, in_tumour[best[0]]));
            normal = top[1] + std::log(std::max(1e-300, in_normal[best[1]]));
        }
        return x;
    }
    void err_more(Pair& q, int z) {  // on top of p: each change by itself, then one after the other
        const float *f = toward(0, z), *g = toward(1, z);
        order_.clear();
        for (size_t k = 0; k < excess_.size(); ++k) {
            Excess& e = excess_[k];
            const float *a = shown(q, e, 0), *b = shown(q, e, 1);
            e.at.resize(ng_);
            for (size_t i = 0; i < ng_; ++i) e.at[i] = f[i] * a[i] + g[i] * b[i];
            w_.s = w_.p;
            double tumour = q.tumour[at(z)], normal = q.normal[at(z)];
            const Likelier x = err_more(e, e.at.data(), w_.s, tumour, normal);
            e.both = x.both;
            e.alone = x.alone;
            if (std::max(e.both, e.alone) > .01) order_.push_back(static_cast<int>(k));
        }
        std::sort(order_.begin(), order_.end(), [&](int a, int b) { return std::pair(-excess_[static_cast<size_t>(a)].both, a) < std::pair(-excess_[static_cast<size_t>(b)].both, b); });
        Likelier sum;
        if (order_.size() == 1) {
            sum = {excess_[static_cast<size_t>(order_[0])].both, excess_[static_cast<size_t>(order_[0])].alone};
        } else if (!order_.empty()) {
            w_.s = w_.p;
            double tumour = q.tumour[at(z)], normal = q.normal[at(z)];
            for (const int k : order_) sum += err_more(excess_[static_cast<size_t>(k)], excess_[static_cast<size_t>(k)].at.data(), w_.s, tumour, normal);
        }
        q.uneven[at(z)] = sum.both;
        const double log_w = q.log_p + log_origin(q, z), all = log_w + q.tumour[at(z)] + q.normal[at(z)];
        likeliest_ = std::max(likeliest_, all + sum.both);
        if (sum.both > 0) {
            const double more = all + sum.both + std::log1p(-std::exp(-sum.both));  // on top of what the usual measure gives
            q.all = log_sum(q.all, more);
            verdict.uneven = log_sum(verdict.uneven, more);
            verdict.inherited = log_sum(verdict.inherited, more);
        }
        if (sum.alone > 0) verdict.normal_inherited = log_sum(verdict.normal_inherited, log_w + q.normal[at(z)] + sum.alone + std::log1p(-std::exp(-sum.alone)));
    }
    // The same beside one more allele. It is in the tumour, and in the normal if its likelihoods are given, at the likeliest
    // share; else the normal may show the same change by mistake
    Likelier err_more_beside(const Pair& q, int z, const More& m, const ByShare& tumour, const ByShare* normal, double log_w, const ByShare* leaked = nullptr, size_t k_leaked = 0) {
        double most = 0;
        for (const int k : order_) most += k != m.excess ? excess_[static_cast<size_t>(k)].both : normal ? 0 : excess_[static_cast<size_t>(k)].alone;
        const size_t k_t = leaked ? k_leaked : static_cast<size_t>(std::max_element(tumour.at.begin(), tumour.at.end()) - tumour.at.begin());
        const size_t k_n = normal ? static_cast<size_t>(std::max_element(normal->at.begin(), normal->at.end()) - normal->at.begin()) : 0;
        double in_tumour = tumour.peak + std::log(std::max(1e-300, tumour.at[k_t]));
        double in_normal = normal ? normal->peak + std::log(std::max(1e-300, normal->at[k_n])) : leaked ? leaked->peak + std::log(std::max(1e-300, leaked->at[k_t])) : q.normal[at(z)];
        if (most <= 0 || log_w + in_tumour + in_normal + most < likeliest_ - 16) return {};
        const auto s_t = static_cast<float>(kShare[k_t]);
        const float of_q[2] = {s_t, normal ? static_cast<float>(kShare[k_n]) : leaked ? s_t : 0.f};
        const float of_at[2] = {s_t, normal ? static_cast<float>(kShare[k_n]) : leaked ? static_cast<float>(law_.leak) * s_t : 0.f};
        const float* t = toward(m.of, z);
        const auto n_tumour = static_cast<size_t>(n_tumour_);
        for (size_t i = 0; i < ng_; ++i) w_.s[i] = w_.p[i] + of_q[i >= n_tumour] * w_.q[i];
        Likelier sum;
        for (const int k : order_) {
            const bool own = k == m.excess;
            if (own && normal) continue;
            const Excess& e = excess_[static_cast<size_t>(k)];
            const float *x = beside(q, e, m.of, m.to), *y = shown(q, e, m.of);
            w_.at.resize(ng_);
            for (size_t i = 0; i < ng_; ++i) w_.at[i] = e.at[i] + of_at[i >= n_tumour] * t[i] * (x[i] - y[i]);
            sum += err_more(e, w_.at.data(), w_.s, in_tumour, in_normal, own);
        }
        return sum;
    }
    // How much likelier a gap of these bases is among introns than among long deletions
    static double log_intron(std::string_view from, std::string_view to) {
        const int gone = static_cast<int>(from.size()) - static_cast<int>(to.size());
        if (gone < kLeastIntron) return kNo;
        const auto alike = [&](auto a, auto b) { return static_cast<int>(std::mismatch(b, b + static_cast<ptrdiff_t>(to.size()), a).first - b); };
        const int before = alike(from.begin(), to.begin()), behind = alike(from.rbegin(), to.rbegin()), first = static_cast<int>(to.size()) - behind, ways = before - first + 1;
        return ways > 0 && ways <= kWays && ends_like_intron(from, first, before + gone, gone) ? -std::log(ends_by_chance(ways)) : kNo;
    }
    void see(const Pair& q, int z, More& m, double log_w) {  // on top of p
        const float *x = like(m.to), *y = now(q, m.of), *t = toward(m.of, z);
        for (size_t i = 0; i < ng_; ++i) w_.q[i] = t[i] * (x[i] - y[i]);
        const auto on_top = [&](const std::vector<float>& of, bool of_normal) { return add_up(w_.p.data() + (of_normal ? n_tumour_ : 0), of.data() + (of_normal ? n_tumour_ : 0), w_.n.data() + (of_normal ? n_tumour_ : 0), of_normal ? n_normal_ : n_tumour_); };
        const ByShare tumour = on_top(w_.q, false), normal = on_top(w_.q, true);
        const double kept = log_kept(m.of, z);
        if (s_.window->long_gap && !(m.of && q.same())) by_mistake(x, log_w + q.uneven[at(z)]);
        const auto beside = err_more_beside(q, z, m, tumour, &normal, log_w + std::max(m.log_hidden, m.log_new));
        // molecules of another place may look the way misplaced ones do, unlike the others here. But those of one place look like
        // each other: what the first of them tells, the next ones only repeat
        constexpr double kPlaceLikeAll = 10;  // molecules: how much places are alike in the looks of what belongs to them
        std::array<std::array<double, kKin>, 2> here{}, there{};
        double all[2] = {kPlaceLikeAll, kPlaceLikeAll}, others[2] = {0, 0};
        for (size_t i = 0; i < ng_; ++i) {
            const size_t l = s_.group[i].library, k = s_.group[i].kin;
            const bool old = x[i] <= w_.p[i];
            (old ? here : there)[l][k] += static_cast<double>(w_.n[i]);
            (old ? all : others)[l] += static_cast<double>(w_.n[i]);
        }
        const auto each = [](double a, double b, double n) {  // log of a (a + 1) ... over b (b + 1) ..., n factors each, for one of the n
            return n > 1 ? (noise::gamma_log(a + n) - noise::gamma_log(a) - noise::gamma_log(b + n) + noise::gamma_log(b)) / n : std::log(a / b);
        };
        std::array<std::array<float, kKin>, 2> odds{};
        for (size_t i = 0; i < ng_; ++i) {
            const size_t l = s_.group[i].library, k = s_.group[i].kin;
            float& r = odds[l][k];
            if (r <= 0) r = static_cast<float>(std::exp(each(all[l], kPlaceLikeAll, others[l]) + each(kPlaceLikeAll * law_.strange[l][k], here[l][k] + kPlaceLikeAll * law_.looks[l][k], there[l][k])));
            w_.r[i] = t[i] * (x[i] * r - y[i]);
        }
        const ByShare tumour_there = on_top(w_.r, false), normal_there = on_top(w_.r, true);
        std::array<double, kShares> both, with, looking;
        // the copy elsewhere keeps its number, or changes it by some: its share in the tumour goes with that in the normal, but
        // for the copies that the tumour has kept of this chromosome, within about two steps
        const double kept_par = s_.window->elsewhere > 0 ? 0.0 : std::max(kept, -M_LN2);
        for (int k = 0; k < kShares; ++k) {
            const double lo_k = log_odds_of(k), target = lo_k - kept_par;
            const double inv_2sig2 = 0.5 * (kShare[k] + 0.12) / std::max(kShare[k], 0.015);
            double weights[kShares], w_all = 0, w_alk[kShares], w_alk_all = 0;
            for (int j = 0; j < kShares; ++j) {
                w_all += weights[j] = std::exp(-std::pow(log_odds_of(j) - target, 2));
                w_alk_all += w_alk[j] = std::exp(-inv_2sig2 * std::pow(log_odds_of(j) - lo_k, 2));
            }
            double sum = 0, sum_there = 0, sum_alk = 0;
            for (int j = 0; j < kShares; ++j) {
                const double w = weights[j] / w_all;
                sum += w * tumour.at[static_cast<size_t>(j)];
                sum_there += w * tumour_there.at[static_cast<size_t>(j)];
                sum_alk += (w_alk[j] / w_alk_all) * tumour.at[static_cast<size_t>(j)];
            }
            with[static_cast<size_t>(k)] = normal.at[static_cast<size_t>(k)] * sum;
            looking[static_cast<size_t>(k)] = normal_there.at[static_cast<size_t>(k)] * sum_there;
            both[static_cast<size_t>(k)] = normal.at[static_cast<size_t>(k)] * sum_alk;
        }
        const double as_hidden = log_w + m.log_hidden - M_LN2;
        add_to(verdict.hidden, as_hidden + beside.both + tumour.peak + normal.peak, with);
        add_to(verdict.hidden, as_hidden + beside.both + tumour_there.peak + normal_there.peak, looking);
        add_to(verdict.normal_hidden, as_hidden + beside.alone + normal.peak, normal.at);
        add_to(verdict.normal_hidden, as_hidden + beside.alone + normal_there.peak, normal_there.at);
        if (m.log_new < kNo / 10) return;
        if (!m.sister) add_to(verdict.alike[m.outside], log_w + m.log_new + beside.both + tumour.peak + normal.peak, both);
        if (!m.sister) on_one_strand(q, z, m, tumour, x, log_w);
        if (!m.may_be_new) return;
        const auto at_any = [](const ByShare& x) { return x.peak + std::log(std::accumulate(x.at.begin(), x.at.end(), 0.) / kShares); };
        if (m.log_spliced > kNo / 10) verdict.spliced = log_sum(verdict.spliced, log_w + m.log_spliced + beside.both + at_any(tumour) + log_sum(q.normal[at(z)], at_any(normal)) - M_LN2);
        ByShare fresh = tumour, leaked{};
        double in_normal = q.normal[at(z)];
        if (law_.leak > 0) {  // the normal has a little of it, too
            for (size_t i = static_cast<size_t>(n_tumour_); i < ng_; ++i) w_.q[i] *= static_cast<float>(law_.leak);
            leaked = on_top(w_.q, true);
            in_normal = leaked.peak;
            for (size_t k = 0; k < kShares; ++k) fresh.at[k] *= leaked.at[k];
        }
        const auto k_best = static_cast<size_t>(std::max_element(fresh.at.begin(), fresh.at.end()) - fresh.at.begin());
        const double as_new = log_w + m.log_new + log_present(m.of, z);
        log_w = as_new + tumour.peak + in_normal + err_more_beside(q, z, m, tumour, nullptr, as_new, law_.leak > 0 ? &leaked : nullptr, k_best).both;
        if (!m.sister) add_to(verdict.fresh, log_w, fresh.at);
        double sum = 1e-300;
        for (size_t k = 0; k < kShares; ++k) sum += law_.share[k] * fresh.at[k];
        m.as_new = log_sum(m.as_new, log_w + std::log(sum));
    }
    // What only one strand of the tumour's molecules shows, damage before the library was made or a strand that folded back on
    // itself while it was copied, is no allele: one that is in the DNA is on both strands. How often there is such a thing is learned
    void on_one_strand(const Pair& q, int z, const More& m, const ByShare& tumour, const float* x, double log_w) {
        bool shown[2] = {false, false};
        for (int i = 0; i < n_tumour_; ++i)
            if (x[i] > w_.p[static_cast<size_t>(i)]) shown[s_.group[static_cast<size_t>(i)].reverse] = true;
        if (shown[0] == shown[1]) return;
        // A strand that folds back loses or doubles a piece of itself: hundreds of bases that were not there before come from elsewhere
        if (s_.window->long_gap && s_.allele[static_cast<size_t>(m.to)].size() > s_.allele[static_cast<size_t>(q.a[m.of])].size()) return;
        const double log_change = known_.log_damage_change(s_, q.a[m.of], m.to);
        if (log_change < kNo / 10) return;
        const auto k_best = static_cast<size_t>(std::max_element(tumour.at.begin(), tumour.at.end()) - tumour.at.begin());
        const double base = log_w + log_change + q.normal[at(z)] + err_more_beside(q, z, m, tumour, nullptr, log_w + log_change, nullptr, k_best).both - M_LN2;
        for (int i = 0; i < n_tumour_; ++i)
            w_.r[static_cast<size_t>(i)] = shown[s_.group[static_cast<size_t>(i)].reverse] ? x[i] - w_.p[static_cast<size_t>(i)] : 0.f;
        const ByShare one = add_up(w_.p.data(), w_.r.data(), w_.n.data(), n_tumour_);
        add_to(verdict.damage, base + one.peak, one.at);
    }
    // Molecules of either library show a long gap by mistake, in both about as often, within a factor of three or so. Mistakes of
    // any size are as likely
    void by_mistake(const float* x, double log_w) {
        std::array<double, kMistakes> of[2] = {};
        for (size_t i = 0; i < ng_; ++i)
            for (size_t k = 0; k < kMistakes; ++k) of[s_.group[i].library][k] += static_cast<double>(w_.n[i]) * std::log(static_cast<double>(w_.p[i]) + kMistake[k] * static_cast<double>(x[i] - w_.p[i]));
        for (size_t k = 0; k < kMistakes; ++k) {
            double sum = kNo, all = 0;
            for (size_t j = 0; j < kMistakes; ++j) {
                const double d = static_cast<double>(j) - static_cast<double>(k), near = std::exp(-.5 * d * d);
                sum = log_sum(sum, of[0][j] + std::log(near));
                all += near;
            }
            verdict.mistake[k] = log_sum(verdict.mistake[k], log_w + of[1][k] + sum - std::log(all) - std::log(2. * Sizes::kAny));
        }
    }
    static double log_odds_of(int k) {
        static const auto table = [] {
            std::array<double, kShares> t;
            for (size_t j = 0; j < kShares; ++j) t[j] = std::log(kShare[j] / (1 - kShare[j]));
            return t;
        }();
        return table[static_cast<size_t>(k)];
    }
    // Changes that molecules show, those that show none, and those that do not belong here, given two inherited alleles and the
    // likely origin of every molecule
    void teach_noise(const Pair& q, int z, double weight, Counts& told) const {
        const float *a = &w_.like[static_cast<size_t>(q.a[0]) * ng_], *b = &w_.like[static_cast<size_t>(q.a[1]) * ng_], *f = toward(0, z), *h = toward(1, z);
        for (int c = 0; c < (q.same() ? 1 : 2); ++c) {
            const Text& t = s_.allele[static_cast<size_t>(q.a[c])];
            const float *shown = c ? b : a, *to = c ? h : f;
            for (size_t i = 0; i < ng_; ++i) {
                const Group& g = s_.group[i];
                if (g.inside) continue;  // what it shows may be no error
                const EditView& d = s_.from(q.a[c], g.text);
                double n = weight * static_cast<double>(g.n);
                if (!q.same()) n *= static_cast<double>(to[i] * shown[i] / std::max(f[i] * a[i] + h[i] * b[i], 1e-30f));
                const double junk = n * std::exp(std::clamp(known_.log_junk_of(s_, g, d) - w_.log_scale[i], -82.0, 0.0)) / std::max(1e-37, static_cast<double>(shown[i]));
                if (s_.window->stands_out) {
                    told.junk[g.library][g.kin][0] += Counts::whole(junk);
                    told.junk[g.library][g.kin][1] += Counts::whole(n);
                    told.junk_errors[0] += Counts::whole(junk * d.events);
                    told.junk_errors[1] += Counts::whole(junk * t.size());
                }
                n -= junk;
                if (d.n < 0 || n < 1e-6) continue;
                const uint8_t* trust = s_.trust(i, q.a[c]);
                for (int j = 0; j < d.n; ++j) {
                    const Change& x = d.change[static_cast<size_t>(j)];
                    if (!x.size) continue;
                    const Beforehand::Slip e = Beforehand::slip_of(s_, q.a[c], x, g, trust, j);
                    told.changed(g.library, e.context, e.copies, e.tier)[e.step] += Counts::whole(n);
                }
                for (size_t k = 0; k < t.repeats.size(); ++k)
                    if (const uint8_t copies = s_.copies(g, q.a[c], k); !(copies & Site::kPartOfAnother) && std::none_of(d.change.begin(), d.change.begin() + d.n, [&](const Change& x) { return x.repeat == static_cast<int>(k); })) *told.same(g.library, t.repeats[k].context[g.reverse], copies, trust[k]) += Counts::whole(n);
                // bases outside of repeats are counted together, whatever their qualities
                const double* usage = law_.usage(g.library, static_cast<int>(kPlain));
                for (int tier = 0; tier < kTiers; ++tier) *told.same(g.library, 2 * kPlain + g.reverse, 1, tier) += Counts::whole(n * t.slots() * usage[tier]);
            }
        }
    }
};

// ---------------------------------------------------------------------------------------------------- all sites
namespace detail {
struct Dice {  // the same throws for the same place
    uint64_t state;
    double operator()() {
        state += 0x9E3779B97F4A7C15ULL;
        uint64_t z = state;
        z = (z ^ z >> 30) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ z >> 27) * 0x94D049BB133111EBULL;
        return static_cast<double>((z ^ z >> 31) >> 11) * 0x1.0p-53;
    }
};
inline double at_least_two(double f, int n) { return n < 2 ? 0 : 1 - std::pow(1 - f, n) - n * f * std::pow(1 - f, n - 1); }
}  // namespace detail

class Model : public Beforehand {
  public:
    int rounds = 0;

    Model(std::vector<Bin> bins, const Labels& labels, Hints hints, int threads) : map_(std::move(bins)), hints_(std::move(hints)), threads_(threads) {
        has_normal = hints_.has_normal;
        for (int v = 0; v < 3; ++v) law.wrong_label[v] = std::clamp((static_cast<double>(labels.wrong[v]) + 1) / (static_cast<double>(labels.wrong[v] + labels.right[v]) + 100), 1e-5, .3);
        map_.learn(law.wrong_label, threads_);
        unlisted = hints_.unlisted;
    }

    void learn(const std::vector<Window>& windows);

    // a site as the learned laws see it
    Site ready(const Window& w, Preparer& p) const {
        Site s = p.alleles(w);
        p.weigh(s, trust_);
        settle(s);
        return s;
    }
    Verdict judge(const Site& s) const { return Case(*this, s, true).verdict; }
    Verdict judge(const Site& s, const int* own, const std::vector<Already>& already) const { return Case(*this, s, true, own, already).verdict; }  // what else is new

  private:
    struct Planted {
        double fresh, other;  // log likelihoods, the first without its rate
        int kind, copies;
    };
    Trust trust_;
    // The shares of new alleles follow those of new single bases, as far as gaps bear that out: else they may be any
    struct { std::array<double, kShares> told{}, any{}; double met_told = 1, met_any = 1, as_told = .5; } origin_;  // met: chance to see one, on average

    CopyMap map_;
    std::vector<size_t> order_;  // in which the places learned from are gone through
    Hints hints_;
    int threads_;
    Stands stands_;

    void settle(Site& s) const {
        const bool in_loh = !hints_.has_normal && std::any_of(hints_.tumor_loh.begin(), hints_.tumor_loh.end(), [&](const Span& x) { return x.chrom == s.window->chrom && x.from <= s.window->from && s.window->to <= x.to; });
        map_.place(s, law.no_labels, in_loh);
        s.lost = std::any_of(hints_.lost.begin(), hints_.lost.end(), [&](const Span& x) { return x.chrom == s.window->chrom && x.from <= s.window->from && s.window->from < x.to; });
    }
    template <class F>
    void each(F&& body) const {  // body(number of a place, thread's own, number of the thread)
        NOISE_OMP(omp parallel num_threads(threads_)) {
#ifdef _OPENMP
            const int thread = omp_get_thread_num();
#else
            const int thread = 0;
#endif
            Preparer p;
            NOISE_OMP(omp for schedule(dynamic, 1))
            for (int64_t i = 0; i < static_cast<int64_t>(order_.size()); ++i) body(order_[static_cast<size_t>(i)], p, static_cast<size_t>(thread));
        }
    }
    Counts& together(std::vector<Counts>& counts) const {
        constexpr int64_t kParts = 64;  // INFRA: of the tables, added up side by side
        NOISE_OMP(omp parallel for schedule(static) num_threads(threads_))
        for (int64_t part = 0; part <= kParts; ++part)
            for (size_t t = 1; t < counts.size(); ++t) part < kParts ? counts[0].add_tables(counts[t], part, kParts) : counts[0].add_rest(counts[t]);
        return counts[0];
    }
    void clear(std::vector<Counts>& counts) const {
        NOISE_OMP(omp parallel for schedule(static) num_threads(threads_))
        for (size_t t = 0; t < counts.size(); ++t) counts[t] = Counts();
    }
    template <size_t n>
    struct Sums {
        std::array<double, n> v{};
        Sums& operator+=(const Sums& o) {
            for (size_t k = 0; k < n; ++k) v[k] += o.v[k];
            return *this;
        }
    };
    // f(x, sums) for every x. The sums of many are made in blocks, and do not depend on the number of threads
    template <size_t n, class T, class F>
    std::array<double, n> sum_over(const std::vector<T>& of, F&& f) const {
        if (of.size() <= size_t{1} << 17) {  // INFRA: fewer are added up sooner than threads are woken
            Sums<n> sum;
            for (const T& x : of) f(x, sum.v);
            return sum.v;
        }
        return noise::block_sum(static_cast<int64_t>(of.size()), threads_, Sums<n>{}, [&](int64_t from, int64_t to, Sums<n>& sum) {
            for (int64_t i = from; i < to; ++i) f(of[static_cast<size_t>(i)], sum.v);
        }).v;
    }
    void first_laws(std::vector<Site>& site, std::vector<Counts>& counts);
    static constexpr double kAsKnown = 3, kUnstableRate = .5, kUnstableScale = 4.8, kUnstablePrior = 1e-4, kUnstableShape = 8;
    static double rate_log_prior(double rate, double prior_rate) {  // log prior density of u = log(rate)
        const double u = std::log(rate), b0 = kAsKnown / prior_rate;
        const double l0 = std::log1p(-kUnstablePrior) + kAsKnown * std::log(b0) - noise::gamma_log(kAsKnown) + kAsKnown * u - b0 * rate;
        const double l1 = std::log(kUnstablePrior) + kUnstableShape * std::log(kUnstableScale) - noise::gamma_log(kUnstableShape) - kUnstableShape * u - kUnstableScale / rate;
        return log_sum(l0, l1);
    }
    static double rate_map(double sum, double exposure, double prior_rate) {
        const auto obj = [&](double u) {
            const double r = std::exp(u);
            return sum * u - exposure * r + rate_log_prior(r, prior_rate);
        };
        const double hi = std::log(1e3);
        double best_u = std::log(std::clamp(prior_rate, 1e-12, 1e3)), best_v = obj(best_u);
        for (int i = 0; i <= 260; ++i) {
            const double u = -28. + i * (hi + 28.) / 260.;
            if (const double v = obj(u); v > best_v) {
                best_v = v;
                best_u = u;
            }
        }
        double step = .08;
        for (int it = 0; it < 24; ++it, step *= .5)
            for (const double d : {-step, step})
                if (const double u = std::clamp(best_u + d, -28., hi), v = obj(u); v > best_v) {
                    best_v = v;
                    best_u = u;
                }
        return std::exp(best_u);
    }
    static double long_rate_map(double sum, double exposure, double prior_rate) {
        // Exact conjugate Gamma(kAsKnown, kAsKnown / prior_rate) MAP (the unimodal l0 component of rate_log_prior)
        return std::clamp((sum + kAsKnown) / std::max(1e-12, exposure + kAsKnown / std::max(1e-12, prior_rate)), 1e-12, 1e3);
    }
    double favour_cost(const std::vector<Site>& site) const;
    double learn_from(bool all_is_new, const Counts& first, std::vector<Site>& site, std::vector<Verdict>& verdict, std::vector<Counts>& counts);
    void shares(const std::vector<Site>& site);
    void mix_shares() {
        for (size_t k = 0; k < kShares; ++k) law.share[k] = origin_.as_told * origin_.told[k] + (1 - origin_.as_told) * origin_.any[k];
    }
    void whose_shares(const std::vector<Site>& site, const std::vector<Verdict>& verdict);
    void misplaced(const Counts& t);
    void differences(const std::vector<Site>& site, const std::vector<Verdict>& verdict, const std::vector<Planted>& planted, bool full);
    std::vector<Planted> plant(const std::vector<Site>& site, const std::vector<Verdict>& verdict, int n) const;
    void rates(const std::vector<Site>& site, const std::vector<Verdict>& verdict, const std::vector<Planted>& planted, int steps);
    void what_is_alike(const std::vector<Site>& site, const std::vector<Verdict>& verdict);
    void what_is_damaged(const std::vector<Site>& site, const std::vector<Verdict>& verdict);
    void how_uneven(const std::vector<Site>& site, const std::vector<Verdict>& verdict, bool same_library = false);
    void what_is_mistaken(const std::vector<Site>& site, const std::vector<Verdict>& verdict);
    static void put_commonest_first(Window& w) {  // the strings behind the reference in the order that Preparer expects
        std::vector<int> count(w.text.size(), 0), order(w.text.size()), number(w.text.size());
        for (const Molecule& m : w.molecule) count[m.text] += m.n;
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin() + 1, order.end(), [&](int a, int b) { return count[static_cast<size_t>(a)] > count[static_cast<size_t>(b)]; });
        std::vector<std::string> text;
        for (size_t i = 0; i < order.size(); ++i) {
            text.push_back(std::move(w.text[static_cast<size_t>(order[i])]));
            number[static_cast<size_t>(order[i])] = static_cast<int>(i);
        }
        w.text = std::move(text);
        for (Molecule& m : w.molecule) m.text = static_cast<uint32_t>(number[m.text]);
    }
    // Doubtful sites vouch for each other: the more there are the more common new gaps seem, and the surer each is called. So
    // a site counts by how convincing it is
    static double convincing(double p) { return std::pow(p, 8); }
};

inline void Model::learn(const std::vector<Window>& windows) {
    std::vector<const Window*> of;
    for (const Window& w : windows)
        if (w.weight > 0) of.push_back(&w);
    if (of.empty()) {
        std::vector<Site> empty_sites;
        shares(empty_sites);
        law.tabulate();
        return;
    }
    // A place in a pile-up takes as long as thousands of others: these are begun first
    order_.resize(of.size());
    std::iota(order_.begin(), order_.end(), size_t{0});
    std::stable_sort(order_.begin(), order_.end(), [&](size_t a, size_t b) { return of[a]->molecule.size() > of[b]->molecule.size(); });
    std::vector<Site> site(of.size());
    each([&](size_t i, Preparer& p, size_t) { site[i] = p.alleles(*of[i]); });
    std::array<std::array<std::array<double, kCopies>, kKinds>, Sampler::kStates> weight{};
    for (const Window* w : of) weight[static_cast<size_t>(w->sort / kCopies / kKinds)][static_cast<size_t>(w->sort / kCopies % kKinds)][static_cast<size_t>(w->sort % kCopies)] = w->weight;
    for (size_t c = 0; c < kKinds; ++c)
        for (size_t n = 0; n < kCopies; ++n) {
            const double some = weight[1][c][n], out = weight[2][c][n];
            stands_.gap[c][n] = some > 0 ? some : out > 0 ? out : 1;
            stands_.allele[c][n] = out > 0 ? out : some > 0 ? some : 1;
        }
    shares(site);
    std::vector<Counts> counts;
    first_laws(site, counts);
    std::vector<Verdict> verdict(of.size());
    const Counts first = together(counts);
    // What many places of a tumour show beyond the usual may be errors, which its library then makes more often, or it may be
    // new, and then new gaps are common: either belief feeds itself. So the laws are learned from both ends, and those under
    // which all the molecules are likelier hold
    const Laws begin = law;
    const auto begin_origin = origin_;
    Laws laws;
    auto chosen_origin = origin_;
    Spread uneven;
    double best = kNo;
    for (const bool all_is_new : {false, true}) {
        if (all_is_new && !hints_.has_normal) continue;
        law = begin;
        origin_ = begin_origin;
        spread = Spread();
        const double log_p = learn_from(all_is_new, first, site, verdict, counts);
        if (!(log_p > best)) continue;
        best = log_p;
        laws = law;
        chosen_origin = origin_;
        uneven = spread;
    }
    law = laws;
    origin_ = chosen_origin;
    spread = uneven;
}

inline double Model::learn_from(bool all_is_new, const Counts& first, std::vector<Site>& site, std::vector<Verdict>& verdict, std::vector<Counts>& counts) {
    Learner::odds(law, all_is_new ? first.as_the_normal() : first, stands_, threads_);
    spread.as_usual();
    if (all_is_new) law.rate = std::max(law.prior_rate, kUnstableRate);
    for (Site& s : site) settle(s);
    double log_p = 0;
    constexpr int kRounds = 8, kFirst = 2;  // in the first ones there are but two alleles
    for (int round = 0; round <= kRounds; ++round) {
        const int first_more = all_is_new ? 1 : kFirst;
        const bool more = round >= first_more, last = round == kRounds;
        law.tabulate();
        spread.tabulate(law, threads_);
        clear(counts);
        each([&](size_t i, Preparer&, size_t thread) {
            const Case c(*this, site[i], more);
            if (!last) c.teach(counts[thread]);
            verdict[i] = c.verdict;
        });
        if (last) {
            log_p = rate_log_prior(law.rate, law.prior_rate) - favour_cost(site);
            const double start_alike = .1 * law.prior_rate / kShares;
            for (const auto& a : law.alike)
                for (double x : a) log_p -= 1e-3 * (x / start_alike - std::log(std::max(1e-30, x / start_alike)) - 1);
            for (double x : law.damage) log_p -= 1e-3 * (x / start_alike - std::log(std::max(1e-30, x / start_alike)) - 1);
            for (size_t i = 0; i < site.size(); ++i) log_p += site[i].weight * log_sum(as_old(verdict[i]), as_new(verdict[i]));
        }
        std::vector<Planted> planted;
        if (more) {
            planted = plant(site, verdict, last ? 2000 : 600);
            if (round == kFirst) law.rate = std::max(law.rate, law.prior_rate);
            whose_shares(site, verdict);
            rates(site, verdict, planted, last ? 400 : 100);
            if (last && hints_.has_normal) what_is_alike(site, verdict);
            if (last) what_is_damaged(site, verdict);
            what_is_mistaken(site, verdict);
        }
        ++rounds;
        if (last) break;
        const bool as_the_normal = all_is_new && round <= kFirst;
        differences(site, verdict, planted, more);
        if (more && hints_.has_normal) what_is_alike(site, verdict);
        if (more) what_is_damaged(site, verdict);
        if (more && !as_the_normal) how_uneven(site, verdict, all_is_new);
        const Counts& t = together(counts);
        Learner::odds(law, as_the_normal ? t.as_the_normal() : t, stands_, threads_);
        misplaced(t);
        law.no_labels = (Counts::part(t.unlabelled) + .5) / (Counts::part(t.split) + 300);
        each([&](size_t i, Preparer&, size_t) { settle(site[i]); });
    }
    return log_p;
}

// How far each molecule can be trusted, and first laws: what molecules show against the middle of their library and copy
inline void Model::first_laws(std::vector<Site>& site, std::vector<Counts>& counts) {
    Table<int64_t> all{{2, kKinds, kCopies, Trust::kCells}, 0}, changed{{2, kKinds, kCopies, Trust::kCells}, 0}, usage{{2, kKinds, kTiers}, 0};
    const auto add = [](int64_t& x, int64_t w) { std::atomic_ref<int64_t>(x).fetch_add(w, std::memory_order_relaxed); };
    const auto look = [&](const Site& s, const Molecule& m, int a, const EditView& d, auto&& at_repeat, auto&& outside, auto&& change) {
        const Text& t = s.allele[static_cast<size_t>(a)];
        const uint8_t* q = &s.window->quality[m.quality];
        std::vector<char> repeat(static_cast<size_t>(t.size()), 0);
        for (const Repeat& r : t.repeats) std::fill(repeat.begin() + r.from, repeat.begin() + r.to, 1);
        Preparer::lowest_qualities(t, d, q, [&](size_t slot, int kind, int lowest) {
            if (slot < t.repeats.size())
                at_repeat(static_cast<int>(slot), kind, lowest);
            else
                change(static_cast<int>(slot - t.repeats.size()), lowest);
        });
        if (!t.plain) outside(static_cast<int>(std::min(q[0], q[1])));  // a gap can still arise beside the repeats
        int shift = 0, j = 0, length = t.size();
        for (int k = 0; k < d.n; ++k) length += d.change[static_cast<size_t>(k)].size;
        for (int i = 0; i < t.size(); ++i) {
            for (; j < d.n && d.change[static_cast<size_t>(j)].at <= i && (d.change[static_cast<size_t>(j)].size >= 0 || d.change[static_cast<size_t>(j)].at - d.change[static_cast<size_t>(j)].size <= i); ++j) shift += d.change[static_cast<size_t>(j)].size;
            if (repeat[static_cast<size_t>(i)] || (j < d.n && d.change[static_cast<size_t>(j)].size < 0 && d.change[static_cast<size_t>(j)].at <= i)) continue;
            const int b = std::clamp(i + shift, 0, std::max(0, length - 1));
            outside(static_cast<int>(std::min({q[b], q[b + 1], q[b + 2]})));
        }
    };
    const auto cell = [](int quality, const Molecule& m) { return static_cast<size_t>(quality * kLooks + m.look); };
    each([&](size_t i, Preparer& p, size_t) {
        const Site& s = site[i];
        if (s.window->long_gap) return;
        const auto weight = static_cast<int64_t>(s.weight);
        p.against_the_middle(s, [&](const Molecule& m, int a, const EditView& d) {
            look(s, m, a, d,
                 [&](int k, int kind, int q) {
                     const int copies = s.allele[static_cast<size_t>(a)].repeats[static_cast<size_t>(k)].copies;
                     add(all(m.library, kind, copies)[cell(q, m)], weight * m.n);
                     if (std::any_of(d.change.begin(), d.change.begin() + d.n, [&](const Change& x) { return x.repeat == k; })) add(changed(m.library, kind, copies)[cell(q, m)], weight * m.n);
                 },
                 [&](int q) { add(all(m.library, static_cast<int>(kPlain), 1)[cell(q, m)], weight * m.n); },
                 [&](int j, int q) {
                     if (!d.change[static_cast<size_t>(j)].size) return;
                     add(all(m.library, static_cast<int>(kPlain), 1)[cell(q, m)], weight * m.n);
                     add(changed(m.library, static_cast<int>(kPlain), 1)[cell(q, m)], weight * m.n);
                 });
        });
    });
    trust_.learn(all.v.data(), changed.v.data(), stands_, threads_);
    std::vector<int64_t>().swap(all.v);
    std::vector<int64_t>().swap(changed.v);
    counts.resize(static_cast<size_t>(threads_));
    each([&](size_t i, Preparer& p, size_t thread) {
        Site& s = site[i];
        Counts& t = counts[thread];
        const int64_t weight = s.window->long_gap ? 0 : Counts::whole(s.weight);
        p.against_the_middle(s, [&](const Molecule& m, int a, const EditView& d) {
            const Text& x = s.allele[static_cast<size_t>(a)];
            look(s, m, a, d,
                 [&](int k, int kind, int q) {
                     const Repeat& r = x.repeats[static_cast<size_t>(k)];
                     const int tier = trust_.tier(m.library, kind, q, m.look);
                     add(usage(m.library, kind)[tier], weight * m.n);
                     bool is_changed = false;
                     for (int j = 0; j < d.n; ++j)
                         if (const Change& y = d.change[static_cast<size_t>(j)]; y.repeat == k) {
                             is_changed = true;
                             t.changed(m.library, r.context[m.reverse], r.copies, tier)[step_of(y.size, r.unit)] += weight * m.n;
                         }
                     if (is_changed) return;
                     *t.same(m.library, r.context[m.reverse], r.copies, tier) += weight * m.n;
                 },
                 [&](int q) {
                     const int tier = trust_.tier(m.library, kPlain, q, m.look);
                     add(usage(m.library, static_cast<int>(kPlain))[tier], weight * m.n);
                     *t.same(m.library, 2 * kPlain + m.reverse, 1, tier) += weight * m.n;
                 },
                 [&](int j, int q) {
                     if (const int size = d.change[static_cast<size_t>(j)].size) t.changed(m.library, 2 * kPlain + m.reverse, 1, trust_.tier(m.library, kPlain, q, m.look))[step_of(size, 1)] += weight * m.n;
                 });
        });
        p.weigh(s, trust_);
    });
    for (int l = 0; l < 2; ++l)
        for (int c = 0; c < kKinds; ++c) {
            double sum = 1e-9;
            for (int q = 0; q < kTiers; ++q) sum += static_cast<double>(usage(l, c)[q]);
            for (int q = 0; q < kTiers; ++q) law.usage(l, c)[q] = static_cast<double>(usage(l, c)[q]) / sum;
        }
}

// Molecules that do not belong where they are mapped, by their looks, and how often their bases differ
inline void Model::misplaced(const Counts& t) {
    for (int l = 0; l < 2; ++l) {
        double a = 1, b = 1000;
        for (const auto& k : t.junk[l]) {
            a += Counts::part(k[0]);
            b += Counts::part(k[1]);
        }
        double all = 0;
        for (int k = 0; k < kKin; ++k) {
            const double x = (Counts::part(t.junk[l][k][0]) + 20 * a / b) / (Counts::part(t.junk[l][k][1]) + 20);
            law.junk[l][k] = std::clamp(x, 1e-7, .5);
            law.looks[l][k] = (Counts::part(t.junk[l][k][1]) + 1) / (b + kKin);
            all += law.strange[l][k] = x * law.looks[l][k];
        }
        for (double& x : law.strange[l]) x /= all;
    }
    law.junk_errors = std::clamp((Counts::part(t.junk_errors[0]) + 1) / (Counts::part(t.junk_errors[1]) + 10), .01, .4);
}

// The law of shares: what the calls of single bases found at every allele fraction, by the copies the tumour has kept
// where such a fraction can arise, over the chance to see it
inline void Model::shares(const std::vector<Site>& site) {
    double found[kShares] = {}, all = 0, seen[kShares] = {}, places = 1e-9;
    const auto& usual = map_.usual();
    const size_t n = std::min(hints_.fraction.size(), hints_.found.size());
    std::vector<std::array<double, kShares>> chance(n);  // of an allele fraction, for every share of the copies of a chromosome
    for (size_t i = 0; i < n; ++i)
        for (int k = 0; k < kShares; ++k) {
            const double kept = hints_.fraction[i] / kShare[k], z = kept * static_cast<double>(usual.size() - 1);
            const auto below = static_cast<size_t>(z);
            chance[i][static_cast<size_t>(k)] = 1e-9;
            if (below + 1 < usual.size()) chance[i][static_cast<size_t>(k)] += kept * present(kept) * std::lerp(usual[below], usual[below + 1], z - static_cast<double>(below));
        }
    double by[kShares];
    std::fill(by, by + kShares, 1.);
    for (int it = 0; it < 500; ++it) {
        std::fill(found, found + kShares, 0.);
        for (size_t i = 0; i < n; ++i) {
            double sum = 0;
            for (size_t k = 0; k < kShares; ++k) sum += by[k] * chance[i][k];
            for (size_t k = 0; k < kShares; ++k) found[k] += hints_.found[i] * by[k] * chance[i][k] / sum;
        }
        for (int k = 0; k < kShares; ++k) by[k] = found[k] + 1e-6;
    }
    for (size_t i = 0; i < n; ++i) all += hints_.found[i];
    if (site.empty()) {
        law.prior_rate = std::clamp(hints_.rate, 1e-9, 10.);
        law.rate = law.prior_rate;
    law.long_rate = law.prior_rate;
        law.leak = hints_.leak;
        return;
    }
    for (const Site& s : site)
        for (int c = 1; c < 3; ++c) {
            const int depth = s.depth[0][c] + s.depth[0][0] / 2;
            for (int k = 0; k < kShares; ++k) seen[k] += s.weight * detail::at_least_two(kShare[k], depth);
            places += s.weight;
        }
    // where little could be found it is what the other shares say, by the weight of one event spread over all of them
    double width[kShares], widths = 0;
    for (int k = 0; k < kShares; ++k) {
        seen[k] /= places;
        widths += width[k] = .5 * ((k + 1 < kShares ? kShare[k + 1] : 1) - (k ? kShare[k - 1] : 0));
    }
    double seen_share = 0;
    for (int it = 0; it < 30; ++it) {
        seen_share = 0;
        for (int k = 0; k < kShares; ++k) seen_share += law.share[k] * seen[k];
        double sum = 0;
        for (int k = 0; k < kShares; ++k) sum += law.share[k] = (found[k] + width[k] / widths) / (seen[k] + seen_share / (all + 1e-2));
        for (double& x : law.share) x /= sum;
    }
    origin_.met_told = origin_.met_any = 1e-9;
    for (size_t k = 0; k < kShares; ++k) {
        origin_.told[k] = law.share[k];
        origin_.any[k] = width[k] / widths;
        origin_.met_told += origin_.told[k] * seen[k];
        origin_.met_any += origin_.any[k] * seen[k];
    }
    mix_shares();
    law.prior_rate = std::clamp(hints_.rate / std::max(seen_share, 1e-3), 1e-9, 10.);
    law.rate = law.prior_rate;
    law.long_rate = law.prior_rate;
    law.leak = hints_.leak;
}

// Single bases may tell little of the shares of gaps: thousands of them at one share do not make a gap at another one rarer
// than it is. How many gaps go by them and how many by none, over the chance to see either, with half of one of each known
// beforehand
inline void Model::whose_shares(const std::vector<Site>& site, const std::vector<Verdict>& verdict) {
    struct One {
        double weight, told, any, old;
    };
    std::vector<One> one;
    for (size_t i = 0; i < site.size(); ++i) {
        const Verdict& v = verdict[i];
        if (v.changed < 0 || site[i].lost || site[i].window->long_gap || site[i].window->elsewhere >= 2) continue;
        const double told = log_under(v.fresh, origin_.told.data()) + std::log(law.rate), any = log_under(v.fresh, origin_.any.data()) + std::log(law.rate), old = as_old(v), most = std::max({told, any, old});
        one.push_back({site[i].weight, std::exp(told - most), std::exp(any - most), std::exp(old - most)});
    }
    const auto score = [&](double a) {
        double lp = .5 * std::log(a * (1 - a));
        for (const One& x : one) lp += x.weight * std::log(std::max(1e-300, x.old + a * x.told + (1 - a) * x.any));
        return lp;
    };
    double best_a = origin_.as_told, best_lp = score(best_a);
    for (int j = 1; j <= 49; ++j) {
        const double a = .02 * j;
        if (const double lp = score(a); lp > best_lp) {
            best_lp = lp;
            best_a = a;
        }
    }
    origin_.as_told = best_a;
    mix_shares();
}

// How often inherited copies differ and by how much, and which kinds of repeats a tumour changes more often than people do
inline double Model::favour_cost(const std::vector<Site>& site) const {
    double expected[kKinds][kCopies] = {};
    for (const Site& s : site) {
        if (s.lost || s.window->long_gap) continue;
        const Text& ref = s.allele[0];
        expected[kPlain][1] += 2 * s.weight * ref.slots() * law.turnover[kPlain][1];
        for (const Repeat& r : ref.repeats) expected[r.kind][r.copies] += 2 * s.weight * law.turnover[r.kind][r.copies];
    }
    double cost = .5 * std::pow(std::log(law.favour[kPlain][1]), 2);
    for (int c = 0; c < kPlain; ++c) {
        Learner::Curve u, flat;
        double sum = 0, w = 0;
        for (int n = 0; n < kCopies; ++n) {
            u[static_cast<size_t>(n)] = std::log(law.favour[c][n]);
            sum += expected[c][n] * u[static_cast<size_t>(n)];
            w += expected[c][n];
        }
        flat.fill(w > 0 ? sum / w : 0.);
        cost += .5 * flat[0] * flat[0] + Learner::cost(u, flat, Learner::kLikeKind);
    }
    return cost;
}

inline void Model::differences(const std::vector<Site>& site, const std::vector<Verdict>& verdict, const std::vector<Planted>& planted, bool full) {
    double seen[kKinds][kCopies] = {}, chances[kKinds][kCopies] = {}, alike = 1, unlike = 1, fresh[kKinds][kCopies] = {}, expected[kKinds][kCopies] = {};
    for (size_t i = 0; i < site.size(); ++i) {
        const Site& s = site[i];
        const Verdict& v = verdict[i];
        const Text& ref = s.allele[0];
        if (v.pair[0] || v.pair[1]) (v.pair[0] == v.pair[1] ? alike : unlike) += s.weight;
        for (int a : v.pair) {
            if (!s.window->long_gap) {
                chances[kPlain][1] += s.weight * ref.slots();
                for (const Repeat& r : ref.repeats) chances[r.kind][r.copies] += s.weight;
            }
            const EditView d = s.between(0, a);
            for (int j = 0; j < d.n; ++j) {
                const Change& x = d.change[static_cast<size_t>(j)];
                if (!x.size) continue;
                const Repeat outside, &r = x.repeat < 0 ? outside : ref.repeats[static_cast<size_t>(x.repeat)];
                seen[r.kind][r.copies] += s.weight;
                law.inherited.see(x.size, r.unit, r.kind, s.weight);
            }
        }
        if (!full || s.lost || v.changed < 0) continue;
        const double y = s.weight * convincing(posterior(v));
        if (y < 1e-9) continue;
        const int own = v.own[v.changed];
        const EditView& d = s.between(own, v.to);
        for (int j = 0; j < d.n; ++j) {
            const Change& x = d.change[static_cast<size_t>(j)];
            if (!x.size) continue;
            const Repeat outside, &r = x.repeat < 0 ? outside : s.allele[static_cast<size_t>(own)].repeats[static_cast<size_t>(x.repeat)];
            fresh[r.kind][x.repeat < 0 ? 1 : r.copies] += y;
            law.fresh.see(x.size, r.unit, r.kind, y);
        }
    }
    law.both_alike = alike / (alike + unlike);
    for (int c = 0; c < kPlain; ++c) {
        Learner::Curve start;
        for (int n = 0; n < kCopies; ++n) {
            start[static_cast<size_t>(n)] = std::log(std::min(.6, 3e-4 * std::exp(.4 * (n - 2))));
            seen[c][n] /= stands_.allele[c][n];
            chances[c][n] /= stands_.allele[c][n];
        }
        const Learner::Curve u = Learner::curve(seen[c], chances[c], start, Learner::kLikeOthers);
        for (int n = 0; n < kCopies; ++n) law.born[c][n] = std::clamp(std::exp(u[static_cast<size_t>(n)]), 1e-7, .75);
    }
    law.born[kPlain][1] = std::clamp((seen[kPlain][1] + .02 * stands_.allele[kPlain][1]) / (chances[kPlain][1] + 200 * stands_.allele[kPlain][1]), 1e-7, .75);
    law.settle_turnover();
    law.inherited.learn(nullptr);
    if (full) {
        for (const Site& s : site) {
            if (s.lost || s.window->long_gap) continue;
            const Text& ref = s.allele[0];
            expected[kPlain][1] += 2 * s.weight * ref.slots() * law.turnover[kPlain][1];
            for (const Repeat& r : ref.repeats) expected[r.kind][r.copies] += 2 * s.weight * law.turnover[r.kind][r.copies];
        }
        double shown[kKinds][kCopies] = {}, tried[kKinds][kCopies] = {}, of_kind[kKinds][2] = {}, a = 1, b = 1;
        for (const Planted& p : planted) {
            const double y = convincing(1 / (1 + std::exp(std::min(700., p.other - p.fresh - std::log(law.rate)))));
            const int copies = std::clamp(p.copies, 0, kCopies - 1);
            shown[p.kind][copies] += y;
            ++tried[p.kind][copies];
            of_kind[p.kind][0] += y;
            ++of_kind[p.kind][1];
            a += y;
            ++b;
        }
        // New gaps in each kind, and along the length of its repeats: a tumour that repairs no mismatches changes long repeats
        // hundreds of times as often and short ones no more than usual; where few are new the curve stays near the kind's mean
        for (int c = 0; c < kKinds; ++c) {
            const double mean_shown = (of_kind[c][0] + 5 * a / b) / (of_kind[c][1] + 5);
            if (c == kPlain) {
                const double e = law.rate * expected[kPlain][1] * mean_shown;
                double u = std::log(law.favour[kPlain][1]);
                for (int it = 0; it < 50; ++it) u += std::clamp((fresh[kPlain][1] - e * std::exp(u) - u) / (e * std::exp(u) + 1), -1., 1.);
                std::fill(law.favour[kPlain], law.favour[kPlain] + kCopies, std::exp(u));
                continue;
            }
            double due[kCopies] = {}, fresh_sum = 0, due_sum = 0;
            for (int n = 0; n < kCopies; ++n) {
                double s = 5 * mean_shown, t = 5;
                for (int m = std::max(0, n - 6); m <= std::min(kCopies - 1, n + 6); ++m) {
                    const double near = std::exp(-.125 * (m - n) * (m - n));
                    s += near * shown[c][m];
                    t += near * tried[c][m];
                }
                due[n] = law.rate * expected[c][n] * (s / t);
                fresh_sum += fresh[c][n];
                due_sum += due[n];
            }
            double u0 = 0;
            for (int it = 0; it < 50; ++it) u0 += std::clamp((fresh_sum - due_sum * std::exp(u0) - u0) / (due_sum * std::exp(u0) + 1), -1., 1.);
            Learner::Curve start;
            start.fill(u0);
            const Learner::Curve u = Learner::curve(fresh[c], due, start, Learner::kLikeKind);
            for (int n = 0; n < kCopies; ++n) law.favour[c][n] = std::clamp(std::exp(u[static_cast<size_t>(n)]), 1e-6, 1e6);
        }
        double all = 0, favoured = 0;  // the rate is that of all kinds together
        for (int c = 0; c < kKinds; ++c)
            for (int n = 0; n < kCopies; ++n) {
                all += expected[c][n];
                favoured += expected[c][n] * law.favour[c][n];
            }
        if (favoured > 0) {  // unless nothing can be new anywhere
            for (auto& x : law.favour)
                for (double& y : x) y *= all / favoured;
            law.rate = std::clamp(law.rate * (favoured / all), 1e-12, 1e3);
        }
        law.fresh.learn(&law.inherited);
    }
    law.settle_turnover();
}

// How common new gaps are. A site counts by how convincing it is, and the sum is held against what new gaps would give if
// they were as common as inherited ones: that is measured by planting some among the molecules and the noise that are there.
// With it: how often a second place of the genome is mapped to one, by its share in the normal. The normal alone is asked:
// else what is new in the tumour at a low share would pass for such copies
inline void Model::rates(const std::vector<Site>& site, const std::vector<Verdict>& verdict, const std::vector<Planted>& planted, int steps) {
    struct Copy {
        double weight, inherited, by[kShares];  // relative to the likeliest
    };
    std::vector<Copy> copy;
    double chances = 0, looked = 1000, outside = 0;
    for (size_t i = 0; i < site.size(); ++i) {
        const Site& s = site[i];
        const Verdict& v = verdict[i];
        if (s.window->long_gap) continue;
        chances += 2 * s.weight * chance_of_new(s);
        outside += 2 * s.weight * s.allele[0].slots() * law.turnover[kPlain][1];
        if (hints_.has_normal) {
            looked += s.weight * v.hidden_chance;
            const bool pure_homopoly_stutter = s.window->elsewhere == 0 &&
                std::any_of(s.allele[0].repeats.begin(), s.allele[0].repeats.end(), [](const Repeat& r) { return r.copies >= 10; });
            if (!v.more || pure_homopoly_stutter) {
                Copy x{s.weight, 1, {}};
                for (int c = 1; c < 3; ++c)
                    for (int k = 0; k < kShares; ++k) x.by[k] += .5 * v.hidden_chance * std::pow(1 - kShare[k], s.depth[1][c] + .5 * s.depth[1][0]);
                copy.push_back(x);
                continue;
            }
            const double most = std::max(v.normal_inherited, v.normal_hidden.peak);
            Copy x{s.weight, std::exp(v.normal_inherited - most), {}};
            for (size_t k = 0; k < kShares; ++k) x.by[k] = v.normal_hidden.at[k] * std::exp(v.normal_hidden.peak - most);
            copy.push_back(x);
        } else if (s.window->elsewhere > 0) {
            looked += s.weight * v.hidden_chance;
            if (!v.more) {
                Copy x{s.weight, 1, {}};
                for (int c = 1; c < 3; ++c)
                    for (int k = 0; k < kShares; ++k) x.by[k] += .5 * v.hidden_chance * std::pow(1 - kShare[k], s.depth[0][c] + .5 * s.depth[0][0]);
                copy.push_back(x);
                continue;
            }
            const double most = std::max(v.inherited, v.hidden.peak);
            Copy x{s.weight, std::exp(v.inherited - most), {}};
            for (size_t k = 0; k < kShares; ++k) x.by[k] = v.hidden.at[k] * std::exp(v.hidden.peak - most);
            copy.push_back(x);
        }
    }
    for (int it = 0; it < 200; ++it) {
        const auto sum = sum_over<kShares>(copy, [&](const Copy& x, auto& to) {
            double all = x.inherited;
            for (size_t k = 0; k < kShares; ++k) all += law.hidden[k] * x.by[k];
            for (size_t k = 0; k < kShares; ++k) to[k] += x.weight * law.hidden[k] * x.by[k] / all;
        });
        for (int k = 0; k < kShares; ++k) law.hidden[k] = std::clamp((sum[static_cast<size_t>(k)] + 1. / kShares) / looked, 1e-9, .1);
    }
    double long_ones = 0;
    for (int n = kLeastIntron; n <= kLongestGap + 500; ++n) long_ones += std::exp(law.inherited.log_any_size(-n));
    law.spliced = outside > 0 ? hints_.spliced / (outside * long_ones) : 0;
    struct One {
        double weight, other, fresh, sister;
    };
    std::vector<One> one, one_long;
    for (size_t i = 0; i < site.size(); ++i) {
        const Verdict& v = verdict[i];
        if (v.changed < 0 || site[i].lost) continue;
        const double fresh = log_under(v.fresh, law.share), other = log_sum(v.inherited, as_noise(v)), most = std::max(fresh, other);
        double w_eff = site[i].weight;
        if (!hints_.has_normal && site[i].no_labels() && v.inherited > fresh) {
            const bool in_loh = std::any_of(hints_.tumor_loh.begin(), hints_.tumor_loh.end(), [&](const Span& x) { return x.chrom == site[i].window->chrom && x.from <= site[i].window->from && site[i].window->to <= x.to; });
            if (!in_loh) w_eff *= 1 - std::max(v.pair[0] ? unlisted_share(site[i], v.pair[0]) : 0, v.pair[1] ? unlisted_share(site[i], v.pair[1]) : 0);
        }
        if (w_eff <= 0.0) continue;
        (site[i].window->long_gap ? one_long : one).push_back({w_eff, std::exp(other - most), std::exp(fresh - most), std::exp(v.sister - most)});
    }
    for (int it = 0; it < steps; ++it) {
        double sum = 0, shown = 1;
        for (const One& x : one) sum += x.weight * convincing(law.rate * x.fresh / (x.other + law.rate * (x.sister + x.fresh)));
        for (const Planted& p : planted) shown += convincing(1 / (1 + std::exp(std::min(700., p.other - p.fresh - std::log(law.rate)))));
        const double exposure = chances * shown / (static_cast<double>(planted.size()) + 1), before = law.rate;
        const double next = rate_map(sum, exposure, law.prior_rate);
        law.rate = std::clamp(std::sqrt(law.rate * next), 1e-12, 1e3);
        if (std::fabs(std::log(law.rate / before)) < 1e-4) break;
    }
    double shown_long = 1;
    for (const Planted& p : planted) shown_long += convincing(1 / (1 + std::exp(std::min(700., p.other - p.fresh - std::log(law.long_rate)))));
    const double exp_long = chances * shown_long / (static_cast<double>(planted.size()) + 1);
    for (int it = 0; it < steps; ++it) {
        double sum_l = 0;
        for (const One& x : one_long) sum_l += x.weight * convincing(law.long_rate * x.fresh / (x.other + law.long_rate * (x.sister + x.fresh)));
        const double before_l = law.long_rate, next_l = long_rate_map(sum_l, exp_long, law.prior_rate);
        law.long_rate = std::clamp(std::sqrt(law.long_rate * next_l), 1e-12, 1e3);
        if (std::fabs(std::log(law.long_rate / before_l)) < 1e-4) break;
    }
}

inline std::vector<Model::Planted> Model::plant(const std::vector<Site>& site, const std::vector<Verdict>& verdict, int n) const {
    std::vector<double> up_to(site.size() + 1, 0);
    for (size_t i = 0; i < site.size(); ++i) up_to[i + 1] = up_to[i] + (site[i].window->long_gap ? 0 : site[i].weight * chance_of_new(site[i]));
    if (!(up_to.back() > 0)) return {};
    std::vector<Planted> out(static_cast<size_t>(n), {kNo, 0, kPlain, 1});
    NOISE_OMP(omp parallel num_threads(threads_)) {
        Preparer preparer;
        NOISE_OMP(omp for schedule(dynamic, 4))
        for (int k = 0; k < n; ++k) {
            const auto at = std::upper_bound(up_to.begin(), up_to.end(), (k + .5) / n * up_to.back()) - up_to.begin() - 1;
            const auto i = static_cast<size_t>(std::min<int64_t>(static_cast<int64_t>(site.size()) - 1, at));
            const Site& s = site[i];
            const Window& w = *s.window;
            const Text& ref = s.allele[0];
            uint64_t hf = 14695981039346656037ULL, hr = 14695981039346656037ULL;
            for (char ch : ref.s) hf = (hf ^ static_cast<uint8_t>(ch)) * 1099511628211ULL;
            for (auto it = ref.s.rbegin(); it != ref.s.rend(); ++it) {
                const char c = *it == 'A' ? 'T' : *it == 'T' ? 'A' : *it == 'C' ? 'G' : *it == 'G' ? 'C' : *it;
                hr = (hr ^ static_cast<uint8_t>(c)) * 1099511628211ULL;
            }
            detail::Dice dice{(std::min(hf, hr) * 2 + 1) * 0xD6E8FEB86659FD93ULL + static_cast<uint64_t>(std::min(k, n - 1 - k))};
            // where, by how much and with what share
            double y = dice() * chance_of_new(s);
            Repeat r;
            r.from = -1;
            for (const Repeat& x : ref.repeats)
                if ((y -= law.fresh_rate(x.kind, x.copies)) < 0) {
                    r = x;
                    break;
                }
            if (r.from < 0) {
                std::vector<char> repeat(static_cast<size_t>(ref.size()) + 1, 0);
                for (const Repeat& x : ref.repeats) std::fill(repeat.begin() + x.from, repeat.begin() + x.to, 1);
                std::vector<int> outside;
                for (int j = 0; j <= ref.size(); ++j)
                    if (!repeat[static_cast<size_t>(j)]) outside.push_back(j);
                r.from = outside[static_cast<size_t>(dice() * static_cast<double>(outside.size()))];
            }
            constexpr int kMostPlanted = 60;
            double size_p[2 * kMostPlanted + 1], all = 0;
            for (int d = -kMostPlanted; d <= kMostPlanted; ++d) all += size_p[d + kMostPlanted] = d && r.from - d <= ref.size() ? std::exp(law.fresh.log_p(d, r.unit, r.kind)) : 0;
            y = dice() * all;
            int size = -kMostPlanted;
            while (size < kMostPlanted && (y -= size_p[size + kMostPlanted]) >= 0) ++size;
            if (!size) size = 1;
            y = dice();
            int f = 0;
            while (f < kShares - 1 && (y -= law.share[f]) >= 0) ++f;
            const int copy = dice() < .5 ? 1 : 2, own = verdict[i].pair[copy - 1], other = verdict[i].pair[2 - copy];
            const double kept = copy == 1 ? s.labelled.at[0] : 1 - s.labelled.at[0];
            std::string in;
            for (int j = 0; j < size; ++j) in += r.kind == kPlain ? "ACGT"[static_cast<int>(4 * dice())] : ref.s[static_cast<size_t>(r.from + j % r.unit)];
            // every molecule of that copy shows it with the chance of the share, on top of what it showed before
            Window planted = w;
            planted.text.assign(1, w.text[0]);
            planted.molecule.clear();
            planted.quality.clear();
            for (const Molecule& m : w.molecule) {
                int mut_n = 0;
                if (!m.library) {
                    double chance = m.copy == copy ? 1 : m.copy ? 0 : kept;
                    if (!m.copy && own != other) {
                        const auto gap = [&](int a) {
                            const EditView& d = s.from(a, s.left_of[m.text]);
                            return d.n < 0 ? 250 : static_cast<int>(d.events);
                        };
                        chance = gap(own) < gap(other) ? 1 : gap(own) > gap(other) ? 0 : kept;
                    }
                    for (int one = 0; one < m.n; ++one)
                        if (dice() < chance * kShare[f]) ++mut_n;
                }
                const auto push_mol = [&](std::string&& t, const uint8_t* qb_p, size_t ql, int cnt) {
                    Molecule x = m;
                    x.n = cnt;
                    const auto known = std::find(planted.text.begin(), planted.text.end(), t);
                    x.text = static_cast<uint32_t>(known - planted.text.begin());
                    if (known == planted.text.end()) planted.text.push_back(std::move(t));
                    x.quality = static_cast<uint32_t>(planted.quality.size());
                    planted.quality.insert(planted.quality.end(), qb_p, qb_p + ql);
                    planted.molecule.push_back(x);
                };
                const std::string& shown = w.text[m.text];
                const uint8_t* q_ptr = w.quality.data() + m.quality;
                const size_t q_len = shown.size() + 2;
                if (m.n - mut_n > 0) push_mol(std::string(shown), q_ptr, q_len, m.n - mut_n);
                if (mut_n > 0) {
                    std::string t = shown;
                    std::vector<uint8_t> q(q_ptr, q_ptr + q_len);
                    int here = r.from;
                    const EditView& d = s.from(0, s.left_of[m.text]);
                    for (int j = 0; j < d.n; ++j)
                        if (d.change[static_cast<size_t>(j)].at < r.from) here += d.change[static_cast<size_t>(j)].size;
                    const auto v = static_cast<size_t>(std::clamp(here, 0, static_cast<int>(t.size())));
                    if (size > 0) {
                        t.insert(v, in);
                        q.insert(q.begin() + static_cast<ptrdiff_t>(v) + 1, static_cast<size_t>(size), std::min(q[v], q[v + 1]));
                    } else {
                        const size_t gone = std::min(static_cast<size_t>(-size), t.size() - v);
                        t.erase(v, gone);
                        q.erase(q.begin() + static_cast<ptrdiff_t>(v) + 1, q.begin() + static_cast<ptrdiff_t>(v + gone) + 1);
                    }
                    push_mol(std::move(t), q.data(), q.size(), mut_n);
                }
            }
            put_commonest_first(planted);
            Site there = preparer.alleles(planted);
            preparer.weigh(there, trust_);
            there.labelled = s.labelled;
            there.unlabelled = s.unlabelled;
            there.normal_share = s.normal_share;
            there.lost = s.lost;
            const Verdict v = judge(there);
            out[static_cast<size_t>(k)] = {v.changed < 0 ? kNo : as_new(v) - std::log(law.rate), as_old(v), r.kind, r.kind == kPlain ? 1 : static_cast<int>(r.copies)};
        }
    }
    return out;
}

// How many places have a long gap that molecules show by mistake: those that were found, over the positions at which two
// molecules would have shown one. It is held to what is found where any number of reads belongs to no one place as if by a
// hundred thousand positions, and this as if one had been found among a hundred million
inline void Model::what_is_mistaken(const std::vector<Site>& site, const std::vector<Verdict>& verdict) {
    using Rates = std::array<double, kMistakes>;
    std::array<Rates, kElsewhere> looked{};
    struct One {
        double weight, other;
        size_t level;
        Rates by;
    };
    std::vector<One> one;
    for (size_t i = 0; i < site.size(); ++i) {
        const Site& s = site[i];
        const Verdict& v = verdict[i];
        const auto level = static_cast<size_t>(v.elsewhere);
        if (!s.window->long_gap) {
            double depth = 0;
            for (const auto& l : s.depth) depth += l[0] + l[1] + l[2];
            for (size_t k = 0; k < kMistakes; ++k) looked[level][k] += s.weight * s.allele[0].slots() * (1 - (1 + kMistake[k] * depth) * std::exp(-kMistake[k] * depth));
            continue;
        }
        const double other = log_sum(log_sum(v.inherited, log_sum(log_sum(as_hidden(v), as_spliced(v)), as_alike(v))), log_sum(as_new(v), as_sister(v))), most = std::max(other, *std::max_element(v.mistake.begin(), v.mistake.end()));
        One x{s.weight, std::exp(other - most), level, {}};
        for (size_t k = 0; k < kMistakes; ++k) x.by[k] = std::exp(v.mistake[k] - most);
        one.push_back(x);
    }
    constexpr double kFew = 1e8, kAlike = 1e5;
    for (int it = 0; it < 200; ++it) {
        std::array<Rates, kElsewhere> found{};
        for (const One& x : one) {
            double all = x.other;
            for (size_t k = 0; k < kMistakes; ++k) all += law.mistake[x.level][k] * x.by[k];
            for (size_t k = 0; k < kMistakes; ++k) found[x.level][k] += x.weight * law.mistake[x.level][k] * x.by[k] / all;
        }
        for (size_t k = 0; k < kMistakes; ++k) {
            double n = 1. / kMistakes, of = kFew;
            for (size_t l = 0; l < kElsewhere; ++l) {
                n += found[l][k];
                of += looked[l][k];
            }
            for (size_t l = 0; l < kElsewhere; ++l) law.mistake[l][k] = (found[l][k] + kAlike * n / of) / (looked[l][k] + kAlike);
        }
    }
}

// How close single places stay to what is usual: told by those at which both copies of the person carry the same allele. Those
// where no molecule shows a change are taken together, repeats by kind and length, and all bases outside of them
inline void Model::how_uneven(const std::vector<Site>& site, const std::vector<Verdict>& verdict, bool same_library) {
    constexpr size_t kMostSeen = 3000;  // a sample of so many tells it well enough
    struct One {
        uint64_t order;
        size_t site, cell;
        uint32_t seq;
        Spread::Seen seen;
    };
    struct Fixed128 {  // non-negative fixed-point in 2^-20 units; associative across threads and overflow-proof up to 2^108
        uint64_t hi = 0, lo = 0;
        void add(double x) {
            if (!(x > 0.) || !std::isfinite(x)) return;
            constexpr double kTwo64 = 18446744073709551616.;
            const double scaled = std::floor(x * Counts::kPart + .5);
            const double top = std::floor(scaled * (1. / kTwo64));
            const uint64_t h = static_cast<uint64_t>(top);
            const uint64_t l = static_cast<uint64_t>(scaled - top * kTwo64);
            lo += l;
            hi += h + (lo < l ? 1ULL : 0ULL);
        }
        Fixed128& operator+=(const Fixed128& o) {
            lo += o.lo;
            hi += o.hi + (lo < o.lo ? 1ULL : 0ULL);
            return *this;
        }
        double value() const { return (static_cast<double>(hi) * 18446744073709551616. + static_cast<double>(lo)) / Counts::kPart; }
    };
    struct Places {  // of one kind and length: how many there are, their molecules, and the squares of their weights
        Fixed128 n{}, molecules[2]{}, squares{}, chance[2]{};
        void add(double w, const double* m, int places, const std::array<double, 2>& c) {
            n.add(w * places);
            squares.add(w * w * places);
            for (int l = 0; l < 2; ++l) molecules[l].add(w * places * m[l]);
            for (int k = 0; k < 2; ++k) chance[k].add(w * places * c[static_cast<size_t>(k)]);
        }
    };
    using Silent = std::vector<Places>;
    const auto cell_of = [](int kind, int copies, int step) { return static_cast<size_t>((kind * kCopies + copies) * kSteps + step); };
    const size_t outside = cell_of(kPlain, 0, 0);  // from here on: by the kind of windows, which are not read alike
    // how likely such a change is a new one of either copy, and an inherited one of these or of those of another place
    const auto chance = [&](const Text& t, const Change& c, int copies) {
        const double fresh = log_change(t, c, law.fresh, [&](int kind, int n) { return law.fresh_rate(kind, n); }, copies);
        return std::array<double, 2>{2 * law.rate * std::exp(fresh), 4 * std::exp(log_change(t, c, law.inherited, [&](int kind, int n) { return law.born[kind][n]; }, copies))};
    };
    // and how likely the tumour's molecules are if it is new: then only those of one copy show it, in as many cells as new
    // changes are elsewhere. An error does not care for the copy: this tells the two apart where molecules can be told apart
    struct ByCopy {
        double n[3] = {0, 0, 0}, shown[3] = {0, 0, 0};  // molecules of either copy, of either one of them, of the other
    };
    const auto if_new = [&](double first, double usual, const ByCopy& m) {
        Spread::LogSum sum;
        for (const bool labels_tell : {true, false}) {
            if (labels_tell ? m.n[1] + m.n[2] <= 0 : m.n[1] + m.n[2] > 0 && law.no_labels <= 0) continue;
            const double of_labels = m.n[1] + m.n[2] <= 0 ? 0 : std::log(labels_tell ? 1 - law.no_labels : law.no_labels);
            for (int copy = 1; copy < 3; ++copy) {
                const double kept = std::clamp(copy == 1 ? first : 1 - first, .002, .998), wrong = law.wrong_label[2];
                double from_it[3] = {kept, kept, kept};  // the molecules with each label
                if (labels_tell)
                    for (int l = 1; l < 3; ++l) {
                        const double a = (l == copy ? 1 - wrong : wrong) * kept;
                        from_it[l] = a / (a + (l == copy ? wrong : 1 - wrong) * (1 - kept));
                    }
                for (int k = 0; k < kShares; ++k) {
                    double log_p = of_labels + std::log(.5 * present(kept) * law.share[k]);
                    for (int l = 0; l < 3; ++l) {
                        const double p = std::min(.98, from_it[l] * kShare[k] + usual);
                        log_p += m.shown[l] * std::log(p) + (m.n[l] - m.shown[l]) * std::log1p(-p);
                    }
                    sum.add(log_p);
                }
            }
        }
        return sum.log();
    };
    std::vector<std::vector<One>> seen_by(static_cast<size_t>(threads_));
    std::vector<Silent> silent_by(static_cast<size_t>(threads_), Silent(outside + static_cast<size_t>(kKinds * kCopies)));
    each([&](size_t i, Preparer&, size_t thread) {
        const Site& s = site[i];
        const Verdict& v = verdict[i];
        const double w = s.weight * (1 - posterior(v));  // what comes from a new allele, its own errors included, is no measure of the usual one
        if (s.window->long_gap || w <= 0 || v.pair[0] != v.pair[1] || !s.with_bases.empty()) return;
        const Text& t = s.allele[static_cast<size_t>(v.pair[0])];
        const Shares& of = s.labelled.n ? s.labelled : s.unlabelled;
        const double first = of.at[of.n > 1 && of.log_weight[1] > of.log_weight[0]];
        double n[2] = {0, 0};
        ByCopy tumour;
        const auto each_group = [&](auto&& f) {
            for (size_t g = 0; g < s.group.size(); ++g) {
                const Group& x = s.group[g];
                const EditView d = s.from(v.pair[0], x.text);
                if (d.n < 0 || x.inside || log_junk_of(s, x, d) > std::log(.5) + log_likelihood(s, v.pair[0], g)) continue;
                f(x, d, g);
            }
        };
        each_group([&](const Group& x, const EditView&, size_t) {
            n[x.library] += static_cast<double>(x.n);
            if (!x.library) tumour.n[x.copy] += static_cast<double>(x.n);
        });
        using Shown = std::array<int, 4>;  // molecules of the tumour of either copy, of one and of the other, and of the normal
        uint32_t seq = 0;
        const auto see = [&](size_t cell, const Change& c, int copies, const double* usual, const Shown& shown) {
            One x{(static_cast<uint64_t>(s.window->from) * kSteps + static_cast<uint64_t>(c.size + 4096)) * 0x9E3779B97F4A7C15ULL + static_cast<uint64_t>(c.at), i, cell, seq++, {}};
            x.order = (x.order ^ x.order >> 29) * 0xBF58476D1CE4E5B9ULL;
            for (int l = 0; l < 2; ++l) {
                x.seen.usual[l] = usual[l];
                x.seen.n[l] = n[l];
            }
            x.seen.shown[0] = shown[0] + shown[1] + shown[2];
            x.seen.shown[1] = shown[3];
            x.seen.weight = w;
            x.seen.chance = chance(t, c, copies);
            for (size_t l = 0; l < 3; ++l) tumour.shown[l] = shown[l];
            x.seen.if_new = if_new(first, usual[0], tumour);
            seen_by[thread].push_back(x);
        };
        for (size_t r = 0; r < t.repeats.size(); ++r) {
            const Repeat& repeat = t.repeats[r];
            double due[kSteps][2] = {};
            std::array<Shown, kSteps> shown{};
            each_group([&](const Group& x, const EditView& d, size_t) {
                for (int j = 0; j < d.n; ++j)
                    if (const Change& c = d.change[static_cast<size_t>(j)]; c.repeat == static_cast<int>(r) && c.size) shown[static_cast<size_t>(step_of(c.size, repeat.unit))][x.library ? 3 : x.copy] += static_cast<int>(x.n);
            });
            const Shown none{};
            const bool any = std::any_of(shown.begin(), shown.end(), [&](const Shown& k) { return k != none; });
            if (any)
                each_group([&](const Group& x, const EditView&, size_t g) {
                    const int tier = s.trust(g, v.pair[0])[r];
                    const float* odds = law.odds(x.library, repeat.context[x.reverse], repeat.copies, tier);
                    const double p = static_cast<double>(x.n) * std::exp(-static_cast<double>(*law.log_all(x.library, repeat.context[x.reverse], repeat.copies, tier)));
                    for (int k = 0; k < kSteps; ++k) due[k][x.library] += p * static_cast<double>(odds[k]);
                });
            for (int k = 0; k < kSteps; ++k) {
                if (k == kSame) continue;
                const size_t cell = cell_of(repeat.kind, repeat.copies, k);
                const Change c{static_cast<int16_t>(r), 0, static_cast<int16_t>((k - kSame) * repeat.unit), static_cast<int16_t>(repeat.from)};
                if (shown[static_cast<size_t>(k)] == none) {
                    silent_by[thread][cell].add(w, n, 1, chance(t, c, repeat.copies));
                    continue;
                }
                double usual[2];
                for (int l = 0; l < 2; ++l) usual[l] = n[l] > 0 ? due[k][l] / n[l] : law.usual(l, repeat.kind, repeat.copies)[k];
                see(cell, c, repeat.copies, usual, shown[static_cast<size_t>(k)]);
            }
        }
        std::map<std::tuple<int, int, std::string>, std::pair<Change, Shown>> others;  // place, size, bases
        each_group([&](const Group& x, const EditView& d, size_t) {
            for (int j = 0; j < d.n; ++j) {
                const Change& c = d.change[static_cast<size_t>(j)];
                if (c.repeat >= 0 || !c.size) continue;
                auto& y = others[{c.at, c.size, c.size > 0 ? s.text[x.text].substr(static_cast<size_t>(c.shown), static_cast<size_t>(c.size)) : std::string()}];
                y.first = c;
                y.second[x.library ? 3 : x.copy] += static_cast<int>(x.n);
            }
        });
        const size_t cell = outside + static_cast<size_t>(s.window->sort % (kKinds * kCopies));
        silent_by[thread][cell].add(w, n, t.slots(), {2 * law.rate * law.fresh_rate(kPlain, 1), 4 * law.born[kPlain][1]});
        for (const auto& [what, y] : others) {
            double usual[2];
            for (int l = 0; l < 2; ++l) usual[l] = static_cast<double>(size_within(y.first.size, 1)) * law.usual(l, static_cast<int>(kPlain), 1)[step_of(y.first.size, 1)];
            see(cell, y.first, 1, usual, y.second);
        }
    });
    std::vector<One> seen;
    for (const auto& x : seen_by) seen.insert(seen.end(), x.begin(), x.end());
    std::sort(seen.begin(), seen.end(), [](const One& a, const One& b) { return std::tie(a.order, a.site, a.cell, a.seq) < std::tie(b.order, b.site, b.cell, b.seq); });
    // The weight of a place is what it tells, not how many it stands for: of one kind and length all count alike
    std::vector<Places> silent(silent_by[0].size());
    std::vector<double> sum(silent.size()), squares(silent.size());
    for (size_t k = 0; k < silent.size(); ++k) {
        for (const Silent& x : silent_by) {
            silent[k].n += x[k].n;
            silent[k].squares += x[k].squares;
            for (int l = 0; l < 2; ++l) {
                silent[k].molecules[l] += x[k].molecules[l];
                silent[k].chance[l] += x[k].chance[l];
            }
        }
        sum[k] = silent[k].n.value();
        squares[k] = silent[k].squares.value();
    }
    for (const One& x : seen) {
        if (x.cell >= outside) continue;  // where one change is seen no other one is
        sum[x.cell] += x.seen.weight;
        squares[x.cell] += x.seen.weight * x.seen.weight;
    }
    const auto class_of = [&](size_t cell) { return static_cast<size_t>(Spread::class_of(cell < outside ? static_cast<int>(cell) / kSteps / kCopies : static_cast<int>(kPlain))); };
    std::vector<Spread::Seen> told[Spread::kClasses];
    for (size_t k = 0; k < silent.size(); ++k) {
        const Places& p = silent[k];
        const double pn = p.n.value();
        if (pn <= 0.) continue;
        const bool repeat = k < outside;
        const int kind = repeat ? static_cast<int>(k) / kSteps / kCopies : static_cast<int>(kPlain), copies = repeat ? static_cast<int>(k) / kSteps % kCopies : 1, step = static_cast<int>(k) % kSteps;
        Spread::Seen x{};
        for (int l = 0; l < 2; ++l) {
            const double* usual = law.usual(l, kind, copies);
            x.usual[l] = repeat ? usual[step] : std::accumulate(usual, usual + kSteps, 0.) - usual[kSame];
            x.n[l] = std::round(p.molecules[l].value() / pn);
            x.chance[static_cast<size_t>(l)] = p.chance[l].value() / pn;
        }
        ByCopy none;
        none.n[0] = x.n[0];
        x.if_new = if_new(.5, x.usual[0], none);
        x.weight = p.n.value() * sum[k] / squares[k];
        told[class_of(k)].push_back(x);
    }
    double all[Spread::kClasses] = {}, passed[Spread::kClasses] = {};
    for (One& x : seen) all[class_of(x.cell)] += x.seen.weight *= sum[x.cell] / squares[x.cell];
    for (const One& x : seen) {  // a sample, the likelier the greater the weight
        const size_t c = class_of(x.cell);
        const double each = all[c] / kMostSeen, times = std::floor((passed[c] + x.seen.weight) / each) - std::floor(passed[c] / each);
        passed[c] += x.seen.weight;
        if (times < 1) continue;
        told[c].push_back(x.seen);
        told[c].back().weight = times * each;
    }
    spread.learn(told, threads_, same_library);
}

// Where nothing is new, molecules of one copy could as well have come from the other library: how often is the pattern of a
// new allele found at one share in both, whatever causes it? Learned share by share, for repeats and for what lies outside
// of them, from what is as common in both
inline void Model::what_is_alike(const std::vector<Site>& site, const std::vector<Verdict>& verdict) {
    constexpr size_t kCauses = 2;
    double chances[kCauses] = {};
    struct One {
        double weight, other, by[kCauses][kShares];
    };
    std::vector<One> one;
    for (size_t i = 0; i < site.size(); ++i) {
        const Site& s = site[i];
        const Verdict& v = verdict[i];
        const double outside = chance_outside(s), chance[kCauses] = {chance_of_new(s) - outside, outside};
        for (size_t c = 0; c < kCauses; ++c) chances[c] += s.window->long_gap ? 0 : 2 * s.weight * chance[c];
        One x{s.weight, 1, {}};
        if (!v.more) {  // no molecule shows anything more
            for (int copy = 1; copy < 3; ++copy)
                for (int k = 0; k < kShares; ++k) {
                    const double silent = std::pow(1 - kShare[k], s.depth[0][copy] + s.depth[1][copy] + .5 * (s.depth[0][0] + s.depth[1][0]));
                    for (size_t c = 0; c < kCauses; ++c) x.by[c][k] += chance[c] * silent;
                }
        } else {
            const double other = log_sum(log_sum(v.inherited, log_sum(log_sum(log_sum(as_hidden(v), as_damage(v)), as_spliced(v)), as_mistake(v))), log_sum(as_new(v), as_sister(v))), most = std::max({other, v.alike[0].peak, v.alike[1].peak});
            x.other = std::exp(other - most);
            for (size_t c = 0; c < kCauses; ++c)
                for (size_t k = 0; k < kShares; ++k) x.by[c][k] = v.alike[c].at[k] * std::exp(v.alike[c].peak - most);
        }
        one.push_back(x);
    }
    const double start[kCauses] = {.1 * law.rate / kShares, .1 * law.rate / kShares};
    for (int it = 0; it < 1000; ++it) {
        double total = 0, moved = 0;
        const auto sum = sum_over<kCauses * kShares>(one, [&](const One& x, auto& to) {
            double p = x.other;
            for (size_t c = 0; c < kCauses; ++c)
                for (size_t k = 0; k < kShares; ++k) p += law.alike[c][k] * x.by[c][k];
            for (size_t c = 0; c < kCauses; ++c)
                for (size_t k = 0; k < kShares; ++k) to[c * kShares + k] += x.weight * law.alike[c][k] * x.by[c][k] / p;
        });
        for (size_t c = 0; c < kCauses; ++c)
            for (int k = 0; k < kShares; ++k) {
                double z = 1e-3, e = 1e-3 / start[c];
                for (int d = -1; d <= 1; ++d)
                    if (k + d >= 0 && k + d < kShares) {
                        z += (d ? .5 : 1) * sum[c * kShares + static_cast<size_t>(k + d)];
                        e += (d ? .5 : 1) * chances[c];
                    }
                moved += std::fabs(z / e - law.alike[c][k]) * chances[c];
                total += sum[c * kShares + static_cast<size_t>(k)];
                law.alike[c][k] = z / e;
            }
        if (moved < 1e-3 * (1 + total)) break;
    }
}

inline void Model::what_is_damaged(const std::vector<Site>& site, const std::vector<Verdict>& verdict) {
    double chances = 0;
    struct One {
        double weight, other, proof, by[kShares];
    };
    std::vector<One> one;
    for (size_t i = 0; i < site.size(); ++i) {
        const Site& s = site[i];
        const Verdict& v = verdict[i];
        if (s.lost) continue;
        double n_st[2] = {0, 0};
        for (int g = 0; g < s.first[2]; ++g) n_st[s.group[static_cast<size_t>(g)].reverse] += static_cast<double>(s.group[static_cast<size_t>(g)].n);
        const double ch = s.allele[0].slots() * law.turnover[static_cast<int>(kPlain)][1];
        chances += s.window->long_gap ? 0 : 2 * s.weight * ch;  // a long gap's window is there because molecules show one
        One x{s.weight, 1, 1, {}};
        if (!v.more || v.damage.peak <= kNo / 10) {
            for (int k = 0; k < kShares; ++k) x.by[k] = ch * .5 * (std::pow(1 - kShare[k], n_st[0]) + std::pow(1 - kShare[k], n_st[1]));
        } else {
            const double other = log_sum(log_sum(v.inherited, log_sum(log_sum(log_sum(as_hidden(v), as_alike(v)), as_spliced(v)), as_mistake(v))), log_sum(as_new(v), as_sister(v))), most = std::max(other, v.damage.peak);
            x.other = std::exp(other - most);
            // Two or three molecules are on one strand by chance: what would be as good a new allele proves no damage
            x.proof = -std::expm1(std::min(0., v.fresh.peak - v.damage.peak));
            for (size_t k = 0; k < kShares; ++k) x.by[k] = v.damage.at[k] * std::exp(v.damage.peak - most);
        }
        one.push_back(x);
    }
    const double start = .1 * law.rate / kShares;
    for (int it = 0; it < 1000; ++it) {
        double total = 0, moved = 0;
        const auto sum = sum_over<kShares>(one, [&](const One& x, auto& to) {
            double p = x.other;
            for (size_t k = 0; k < kShares; ++k) p += law.damage[k] * x.by[k];
            for (size_t k = 0; k < kShares; ++k) to[k] += x.weight * x.proof * law.damage[k] * x.by[k] / p;
        });
        for (int k = 0; k < kShares; ++k) {
            double z = 1e-3, e = 1e-3 / start;
            for (int d = -1; d <= 1; ++d)
                if (k + d >= 0 && k + d < kShares) {
                    z += (d ? .5 : 1) * sum[static_cast<size_t>(k + d)];
                    e += (d ? .5 : 1) * chances;
                }
            moved += std::fabs(z / e - law.damage[k]) * chances;
            total += sum[static_cast<size_t>(k)];
            law.damage[k] = z / e;
        }
        if (moved < 1e-3 * (1 + total)) break;
    }
}

}  // namespace solvus::gap
