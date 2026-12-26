#pragma once
// Which stretches of a tumour hold an allele that the person was not born with.
//
// A person has two alleles at every stretch. A molecule shows the one of its own chromosome, or by stutter another; how
// often is learned from the sample, by repeat unit, number of units, library and lowest base quality, and every stretch
// has a level of its own, the same in both libraries. The tumour may have changed how many copies of either chromosome
// there are, and may hold further alleles on some of its molecules: the events looked for.
//
// Their rivals are further alleles that the normal's library alone holds, that both libraries hold at one share, and
// errors made in the tumour's library alone, which are as common as those of the normal's. What tells them apart: in
// which library an allele is and at which share, how common each sort is at such a stretch, and how its molecules look.
// Where a stretch holds several further alleles, each is judged given the most likely role and share of all others.
#include <bit>
#include <cstring>
#include <memory>
#include <numeric>
#include <string_view>

#include "solvus_core/indel_reads.hpp"

namespace solvus::indel {

using noise::block_sum;

constexpr double kPrior = 10;  // everything learned is held to what is expected of it as if by ten observations
constexpr int kMost = 7;       // alleles that are looked at, of a stretch that has more
constexpr double kNone = -1e300;
inline double log_sum(double a, double b) {
    const double m = std::max(a, b);
    return m <= kNone / 2 ? m : m + std::log(std::exp(a - m) + std::exp(b - m));
}
// Shares of its library's molecules that a further allele may be on
constexpr int kShares = 17;
constexpr double kShare[kShares] = {.02, .035, .05, .07, .1, .14, .19, .25, .32, .4, .5, .6, .7, .8, .9, .97, .998};
// The lowest stands for all that are lower, too: those here come after the others
constexpr int kFine = kShares + 4;
constexpr double kLower[kFine - kShares] = {.003, .005, .008, .013};
constexpr double fine_share(int f) { return f < kShares ? kShare[f] : kLower[f - kShares]; }
constexpr double kLogStep = .3;  // about, from one share to the next, in logarithms
constexpr double kHalf = .5;         // what one library alone has by mistake, or only a part of the normal's cells, is on fewer molecules than this
constexpr double kInheritable = .3;  // what more of the normal's molecules show, and the tumour not, may be inherited and lost by the tumour: it does not tell how often a library alone has a further allele
// The share of one chromosome among the molecules, in equal steps of its log odds. In the normal it is one half times how
// visible the alleles of the two chromosomes are (a long insertion is often not shown by a short read); in the tumour
// also how many copies there are of either, from none to only this one
constexpr double kStep = .55;
constexpr int kLeans = 13, kCopyRatios = 13, kTumourShares = 25, kNormalShares = kLeans + 2;  // of the normal: those of every lean, all, none
inline double share_at(int u) { return u == 23 ? 0 : u == 24 ? 1 : 1 / (1 + std::exp(-(u - 11) * kStep)); }
constexpr int tumour_share(int lean, int copies) { return copies == 0 ? 23 : copies == kCopyRatios - 1 ? 24 : lean + copies - 1; }
constexpr int normal_share(int lean) { return lean + 5; }
// A stretch's own level of errors in repeats is log-normal: nodes and weights of Gauss and Hermite
constexpr int kNodes = 7;
constexpr double kNode[kNodes] = {-3.750439717725742, -2.366759410734541, -1.154405394739968, 0, 1.154405394739968, 2.366759410734541, 3.750439717725742};
constexpr double kWeight[kNodes] = {.000548268855972, .030757123967586, .240123178605013, .457142857142857, .240123178605013, .030757123967586, .000548268855972};
constexpr int kGroups = 4;  // of contexts that share a spread of levels: units of one base, of two, of more, and everything away from repeats
constexpr int group_of(int context) { return context == kPlain ? 3 : std::min(2, context / kCopies); }

enum Role { kInherited, kStutter, kSomatic, kAlone, kBoth, kSlip, kRoles };  // what the molecules of an allele may be: of a chromosome the person was born with; stutter of another; and four sorts of a further allele
constexpr int kSorts = kLooks + 2, kGood = kLooks, kLike = kLooks + 1;       // ways in which molecules may look bad, or not, or like the others at the stretch
constexpr int kParts = 5;                                                    // of a further allele: somatic, of the normal alone, of both, an error of the tumour's library that looks bad, and one that looks sound
constexpr int kFitOf[kParts] = {3, 1, 2, 0, 0};                              // which are told by the tumour alone, the normal alone, or both

struct Change {  // a gap between two alleles: the kind of repeat whose length it changes, by how many units, and by how many bases
    uint8_t context;
    int8_t step;
    int16_t bases;
};
struct Fixed {  // a further allele that is taken as given, with its most likely part and share
    int c, part, share;
};
// Stretches arrive from different pileups. Their molecule counts, changes
// and sequences never change during fitting. Put them next to one another
// without ever growing a page already referenced by a Place. The page size
// only sizes allocations; a longer row always gets a page of its own.
template <class T>
class Pages {
    std::vector<std::vector<T>> page;
  public:
    std::span<const T> save(std::span<const T> row) {
        if (row.empty()) return {};
        if (page.empty() || row.size() > page.back().capacity() - page.back().size())
            page.emplace_back().reserve(std::max(row.size(), size_t{65536} / sizeof(T)));
        auto& v = page.back();
        const size_t first = v.size();
        v.insert(v.end(), row.begin(), row.end());
        return std::span<const T>(v).subspan(first);
    }
};
struct Store {  // one writer per set of pages
    Pages<char> bases;
    Pages<std::string_view> allele;
    Pages<Seen> seen;
    Pages<Marks> marks;
    Pages<size_t> sets;
    Pages<uint16_t> set;
    Pages<int> listed;
    Pages<Change> change;
    Pages<uint32_t> first;
    Pages<uint8_t> kinds;
};
struct Observations {
    int chrom;
    int64_t from, to;
    char before;
    std::span<const std::string_view> allele;
    std::span<const uint8_t> intron;
    std::span<const size_t> first;
    std::span<const uint16_t> set;
    std::span<const Seen> seen;
    std::span<const Marks> marks;

    void save(const Stretch& t, Store& pool) {
        chrom = t.chrom;
        from = t.from;
        to = t.to;
        before = t.before;
        std::vector<std::string_view> view;
        view.reserve(t.allele.size());
        for (const auto& a : t.allele) {
            const auto chars = pool.bases.save(a);
            view.push_back(chars.empty() ? std::string_view{} : std::string_view(chars.data(), chars.size()));
        }
        allele = pool.allele.save(view);
        intron = pool.kinds.save(t.intron);
        first = pool.sets.save(t.first);
        set = pool.set.save(t.set);
        seen = pool.seen.save(t.seen);
        marks = pool.marks.save(t.marks);
    }
};
struct Place {
    Observations s;                     // the molecules of the tumour first
    size_t of_tumour = 0;               // how many entries of s.seen are the tumour's
    bool plain = false, open = false;   // without a repeat; a further allele is conceivable
    bool even = false;                  // the most likely pair has two alleles, about equally visible
    int context = kPlain, inherited[2] = {0, 0};
    double molecules[2] = {0, 0};       // of either library
    double stack = 1;                   // at least so many copies of the place lie on top of each other
    std::array<double, noise::kFewSeen> beside{};  // how much likelier than by the toss of a coin 0, 1, ... of the normal's molecules show an inherited allele, as heterozygous single bases nearby tell: logarithms
    double by_neighbours(double k) const {
        const size_t i = static_cast<size_t>(k);
        return i >= beside.size() ? 0 : beside[i] + (k - static_cast<double>(i)) * ((i + 1 < beside.size() ? beside[i + 1] : 0) - beside[i]);
    }
    double settled = 1, lost = 0;       // chance that there is no further allele, and that the normal has lost one of the person's two copies
    std::vector<Fixed> given;           // the further alleles that the best explanation has
    std::span<const int> listed;       // alleles that the person may have been born with or the tumour may have made, the reference's first
    std::span<const Change> change;     // from each of these to every allele
    std::span<const uint32_t> first;
    std::span<const uint8_t> repeats;   // contexts of the repeats that each of these holds
    std::span<const uint32_t> repeats_first;
    struct Changes {
        const Change *from, *to;
        const Change* begin() const { return from; }
        const Change* end() const { return to; }
        bool empty() const { return from == to; }
    };
    Changes changes(size_t listed_as, int allele) const {
        const size_t i = listed_as * s.allele.size() + static_cast<size_t>(allele);
        return {change.data() + first[i], change.data() + first[i + 1]};
    }
    int allele(int listed_as) const { return listed[static_cast<size_t>(listed_as)]; }
    int longer(int allele) const { return static_cast<int>(s.allele[static_cast<size_t>(allele)].size()) - static_cast<int>(s.allele[0].size()); }  // than the reference's
    std::span<const uint16_t> set(const Seen& o) const {
        const auto i = static_cast<size_t>(o.set);
        return std::span<const uint16_t>(s.set).subspan(s.first[i], s.first[i + 1] - s.first[i]);
    }
    double shows(const Seen& o, int allele) const {
        const auto& v = set(o);
        return std::find(v.begin(), v.end(), allele) == v.end() ? 0 : 1.0 / static_cast<double>(v.size());
    }
    const Marks* marks_of(int allele) const {
        for (const Marks& m : s.marks)
            if (m.allele == allele) return &m;
        return nullptr;
    }
};
struct Allele {  // of those listed: how its molecules look, and what they are
    int allele, intron = 0;
    float looks[2][kSorts] = {}, role[kRoles] = {};
    double few_t = 0, few_n = 0, stutter = 0, gain = 0, whole[kParts] = {};
    float own[2] = {0, 0}, room[2] = {1, 1}, stack = 1;  // molecules of either library that show it, and all there for each of them; copies of the place that lie on top of each other
    float made[kRoles] = {};                             // chance that it is this, times the part of its molecules that are then the event's
};
struct Born {  // an inherited pair, how well it explains all molecules, and the part of that which says how common it is
    int a, b;
    double fit, prior;
};
// These four rows have the same columns. Some fit no allele at any
// share; others coincide (notably the two tumour fits at one copy).
// Store distinct rows only. Compare bytes, never approximate scores.
struct FitRows {
    static constexpr double lowest = -1e6;
    using Row = std::array<double, kShares>;
    static constexpr Row absent = [] { Row r{}; r.fill(lowest); return r; }();
    std::unique_ptr<Row[]> data;
    int8_t index[4];
    const double* operator[](int i) const { return index[i] < 0 ? absent.data() : data[index[i]].data(); }
    void assign(const double (&fit)[4][kShares]) {
        const double* distinct[4];
        int n = 0;
        for (int i = 0; i < 4; ++i) {
            const auto same = [&](const double* row) { return std::memcmp(fit[i], row, sizeof(fit[i])) == 0; };
            if (same(absent.data())) {
                index[i] = -1;
                continue;
            }
            int j = 0;
            while (j < n && !same(distinct[j])) ++j;
            if (j == n) distinct[n++] = fit[i];
            index[i] = static_cast<int8_t>(j);
        }
        data.reset(n ? new Row[static_cast<size_t>(n)] : nullptr);
        for (int j = 0; j < n; ++j) std::copy_n(distinct[j], kShares, data[j].data());
    }
};
struct Further {  // old: the normal shows it. A further allele, the pair that goes best with it, and the kind of change
                  // that makes it. fit: log likelihoods by its share, in the tumour alone, in the normal alone, in
                  // both, and in the tumour alone on one of the copies that lie on top of each other; they do not
                  // change once stutter is known
    int c, a, b, context;
    bool old;
    double prior, share, level, also = 1;  // also: how often the tumour's library errs so, too,
                                                            // against the normal's, if only the normal shows it
    FitRows fit;
};
struct Slot {  // what one of the further alleles (own), or one more beside them all (own < 0), may be
    int own;
    std::vector<Born> born;
    std::vector<Further> further;
};
struct Kept {
    size_t place;
    uint32_t tells[2] = {0, 0};  // at which shares a somatic length here would be called were it the tumour's only one: away from repeats, and in them
    std::vector<Allele> allele;
    std::vector<Fixed> fixed;
    std::vector<Slot> slots;
};
struct Voices {  // how the looks of an allele's molecules speak for what they may be, against stutter
    double gain[kMost], stutter[kMost], part[kMost][kParts][kShares];  // an event's molecules by its share
};

// ----------------------------------------------------------------------------------------------------------------
// The same arithmetic, four numbers at a time where the processor can: the results are identical.
// Adds to out[j] the log likelihood of n[i] molecules each, seen with chance rest[i] + keep * (share[j] * a[i] + (1 - share[j]) * b[i])
NOISE_INLINE void mix_body(const double* n, const double* a, const double* b, const double* rest, double keep, size_t molecules, const double* share, int shares, double* out) {
    for (size_t i = 0; i < molecules; ++i) {
        const double w = n[i], none = rest[i] + keep * b[i], more = keep * (a[i] - b[i]);
        for (int j = 0; j < shares; ++j) out[j] += w * noise::quick_log(none + share[j] * more);
    }
}
// and the same if a further allele, seen with chance c[i], is on a share further[f] of them: out[j * kFine + f]
NOISE_INLINE void mix_further_body(const double* n, const double* a, const double* b, const double* c, const double* rest, double keep, size_t molecules, const double* share, int shares, const double* further, double* out) {
    for (size_t i = 0; i < molecules; ++i) {
        const double w = n[i], none = rest[i] + keep * b[i], more = keep * (a[i] - b[i]), mine = c[i];
        for (int j = 0; j < shares; ++j) {
            const double e = none + share[j] * more;
            double* o = out + j * kFine;
            for (int f = 0; f < kFine; ++f) o[f] += w * noise::quick_log((1 - further[f]) * e + further[f] * mine);
        }
    }
}
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
__attribute__((target("avx2"))) inline void mix_wide(const double* n, const double* a, const double* b, const double* rest, double keep, size_t molecules, const double* share, int shares, double* out) { mix_body(n, a, b, rest, keep, molecules, share, shares, out); }
__attribute__((target("avx2"))) inline void mix_further_wide(const double* n, const double* a, const double* b, const double* c, const double* rest, double keep, size_t molecules, const double* share, int shares, const double* further, double* out) { mix_further_body(n, a, b, c, rest, keep, molecules, share, shares, further, out); }
inline bool wide() {
    static const bool yes = __builtin_cpu_supports("avx2");
    return yes;
}
inline void mix(const double* n, const double* a, const double* b, const double* rest, double keep, size_t molecules, const double* share, int shares, double* out) { wide() ? mix_wide(n, a, b, rest, keep, molecules, share, shares, out) : mix_body(n, a, b, rest, keep, molecules, share, shares, out); }
inline void mix_further(const double* n, const double* a, const double* b, const double* c, const double* rest, double keep, size_t molecules, const double* share, int shares, const double* further, double* out) { wide() ? mix_further_wide(n, a, b, c, rest, keep, molecules, share, shares, further, out) : mix_further_body(n, a, b, c, rest, keep, molecules, share, shares, further, out); }
#else
inline void mix(const double* n, const double* a, const double* b, const double* rest, double keep, size_t molecules, const double* share, int shares, double* out) { mix_body(n, a, b, rest, keep, molecules, share, shares, out); }
inline void mix_further(const double* n, const double* a, const double* b, const double* c, const double* rest, double keep, size_t molecules, const double* share, int shares, const double* further, double* out) { mix_further_body(n, a, b, c, rest, keep, molecules, share, shares, further, out); }
#endif

struct Hints {  // what the single bases of the same pair have told
    double rate = 0;                      // somatic variants for every position
    double inherited = 1e-3;              // inherited ones for every position
    std::array<double, kShares> share{};  // how many of them are at each share
    double leak = 0;                      // the tumour's part of the normal's molecules
    // One place has more of it than another. How far that follows the depths there (0 not at all, 1 in proportion), the usual logarithm of the
    // tumour's depth over the normal's and how far places are from it, chance aside (a variance); and how unlike two places of the same depths are
    double leak_follows = 0, usual_ratio = 0, ratio_spread = 0, leak_spread = .05;
    std::vector<noise::Split> splits;     // single bases where the person is heterozygous, in the order of the genome
    std::array<double, noise::kDistances> shared{};  // of the normal's molecules over a place, those that also lie over another one, by distance
};
struct Lost {  // where the normal has lost one of the person's two copies
    int chrom;
    int64_t from, to;
};

class Model {
  public:
    std::vector<Store> store;  // owns the spans in places
    std::vector<Place> places;
    void clear_places() {
        std::vector<Kept>().swap(kept);
        std::vector<Place>().swap(places);
        std::vector<Store>().swap(store);
    }
    std::vector<Kept> kept;       // those where a further allele is conceivable
    double events[kRoles] = {};   // further alleles by sort, those taken for errors included
    int rounds = 0;

    Model(int threads_, Hints h, std::vector<Lost> l) : threads(threads_), hints(std::move(h)), lost(std::move(l)) {
        const auto original = hints.share;
        double all = 0;
        for (int i = 0; i < kShares; ++i) all += hints.share[static_cast<size_t>(i)] = .5 * original[static_cast<size_t>(i)] + .25 * (original[static_cast<size_t>(std::max(0, i - 1))] + original[static_cast<size_t>(std::min(kShares - 1, i + 1))]) + .01 / kShares;  // the share of an allele may read a step lower or higher
        for (double& x : hints.share) x /= all;
    }
    // Learns from these stretches how molecules err, what people are born with and what tumours change, and judges them
    void learn(std::vector<Stretch>&& stretches, const Totals& t) {
        take(stretches);
        std::vector<Stretch>().swap(stretches);
        trim_heap_pages();
        totals = t;
        start();
        fit();
    }
    // Past the learning section, a stretch is independent of all others.
    // Keep only a page of hypotheses alive and pass calls to the reporter
    // in the original order. The sum below continues across page boundaries.
    template <class F>
    void judge(std::vector<Stretch>&& stretches, F&& emit) {
        const size_t page = kEventBlock * kEventBlock;
        EventPass pass;
        for (size_t i = 0; i < stretches.size(); i += page) {
            take(std::span<Stretch>(stretches).subspan(i, std::min(page, stretches.size() - i)));
            count_copies();
            ask_neighbours();
            find_events();
            see();
            add_events(pass);
            report(emit);
        }
        finish_events(pass);
    }
    // Every allele that may be somatic, once: from its own slot, if it has one, and as the likeliest kind of change. The event
    // is what turns one of the person's two alleles into this one; it is written as the changes of the reference that this
    // allele has and that one lacks. use: gets the place, the allele, the explanation and those changes
    template <class F>
    void report(F&& use) const {
        for (const Kept& k : kept) {
            const Place& p = places[k.place];
            const auto fixed = [&](int c) { return std::any_of(k.fixed.begin(), k.fixed.end(), [&](const Fixed& y) { return y.c == c; }); };
            for (const Slot& o : k.slots)
                for (const Further& u : o.further) {
                    const Allele& y = k.allele[static_cast<size_t>(u.c)];
                    if (y.role[kSomatic] < 1e-3 || (o.own < 0 ? fixed(u.c) : u.c != o.own)) continue;
                    if (std::any_of(o.further.begin(), o.further.end(), [&](const Further& z) { return z.c == u.c && (weight(z) > weight(u) || (weight(z) == weight(u) && &z < &u)); })) continue;
                    const int from = way(p, u.a, y.allele) >= way(p, u.b, y.allele) ? u.a : u.b;
                    const std::string ref(p.s.allele[0]);
                    const std::vector<Gap> before = gaps_of(ref, std::string(p.s.allele[static_cast<size_t>(p.allele(from))]));
                    std::vector<Gap> gaps = gaps_of(ref, std::string(p.s.allele[static_cast<size_t>(y.allele)]));
                    std::erase_if(gaps, [&](const Gap& g) { return std::find(before.begin(), before.end(), g) != before.end(); });
                    use(p, y, u, gaps);
                }
        }
    }
    // how likely an allele is somatic by this record of it, against other records of the same allele
    double weight(const Further& u) const { return *std::max_element(u.fit[kFitOf[0]], u.fit[kFitOf[0]] + kShares) + log_rate[0][u.context]; }
    double rate_of(int context) const { return som[context]; }
    // in which way the molecules of an allele look bad, if they do
    void looks_like(const Allele& y, double (&part)[kSorts]) const { mixed(sort_of[kBoth], y.looks[0], y.looks[1], part); }
    // how much of an allele the changes that turn one listed allele into another explain
    static double way(const Place& p, int from, int allele) {
        double y = 1;
        bool more = false;
        for (const Change& z : p.changes(static_cast<size_t>(from), allele)) {
            y *= (more ? kMore : 1) * size_of(z);
            more = true;
        }
        return y;
    }

  private:
    int threads;
    Hints hints;
    double leak_at(const Place& p) const {  // the tumour's part of the normal's molecules at this place, as noise_field.hpp has it
        if (!(hints.leak > 0)) return 0;
        const double t = p.molecules[0] + .5, n = p.molecules[1] + .5, x = std::log(t / n) - hints.usual_ratio;
        return std::min(.97, hints.leak * std::exp(std::clamp(hints.leak_follows * x * hints.ratio_spread / (hints.ratio_spread + 1 / t + 1 / n), -2.0, 2.0)));
    }
    // The observed normal share places the quadrature points. The same
    // points and weights apply to every inherited pair and stutter level
    // tried for this allele. The lowest point and weights depend on the copy.
    static constexpr int kLeakPoints = 2 * kFine;
    struct LeakGrid {
        double share[kLeakPoints];
        struct Weights {
            double w[kLeakPoints][kFine], lowest[kFine];
            void set(const double* at, double step, double leak, double spread, double first) {
                for (int f = 0; f < kFine; ++f) {
                    lowest[f] = std::min(first, leak * fine_share(f));
                    const double mean = std::log(leak * fine_share(f));
                    double below = 0;
                    for (int i = 0; i < kLeakPoints; ++i) {
                        const double upto = i + 1 < kLeakPoints ? .5 * std::erfc((mean - at[i] - .5 * step) / spread) : 1;
                        w[i][f] = upto - below;
                        below = upto;
                    }
                }
            }
        } one, stacked;
        bool ready = false;
        void set(double seen, double n, double leak, double copies, double scatter) {
            const double step = .1 * std::max(1.0, 3 / std::sqrt(seen + 1)), middle = std::log(std::max(seen, .5) / std::max(1.0, n));
            double at[kLeakPoints];
            for (int i = 0; i < kLeakPoints; ++i) share[i] = std::min(.97, std::exp(at[i] = middle + step * (i - kFine + .5)));
            // The tumour's share itself is known no better than the grid.
            const double spread = std::sqrt(2 * (scatter * scatter + kLogStep * kLogStep / 12));
            one.set(at, step, leak, spread, share[0]);
            if (copies != 1) stacked.set(at, step, leak / copies, spread, share[0]);
            ready = true;
        }
    };
    struct NormalCurve {
        double v[kNormalShares][kLeakPoints], top[kNormalShares];
        template <class F>
        void set(const double* share, int J, const F& like) {
            for (int h = 0; h < 2; ++h) {
                double part[kNormalShares * kFine] = {};
                like(share + h * kFine, part);
                for (int j = 0; j < J; ++j) std::copy(part + j * kFine, part + (j + 1) * kFine, v[j] + h * kFine);
            }
            for (int j = 0; j < J; ++j) {
                top[j] = *std::max_element(v[j], v[j] + kLeakPoints);
                for (double& y : v[j]) y = std::exp(y - top[j]);
            }
        }
        template <class F>
        void apply(const LeakGrid::Weights& grid, int J, double* out, const F& like) const {
            double below[kNormalShares * kFine] = {};
            like(grid.lowest, below);
            for (int j = 0; j < J; ++j) {
                double sum[kFine];
                for (int f = 0; f < kFine; ++f)
                    sum[f] = grid.w[0][f] * std::exp(std::min(600.0, below[j * kFine + f] - top[j]));
                for (int i = 1; i < kLeakPoints; ++i)
                    for (int f = 0; f < kFine; ++f) sum[f] += grid.w[i][f] * v[j][i];
                for (int f = 0; f < kFine; ++f) out[j * kFine + f] = top[j] + std::log(std::max(1e-300, sum[f]));
            }
        }
    };
    std::vector<Lost> lost;
    Totals totals;
    double positions = 1, depth[2] = {1, 1};
    static constexpr double kMore = .02;  // chance of a further change beside one

    // ---- places
    void take(std::span<Stretch> stretches) {
        clear_places();
        store.resize(static_cast<size_t>(std::max(1, threads)));
        places.resize(stretches.size());
        const int64_t n = static_cast<int64_t>(places.size());
        NOISE_OMP(omp parallel for schedule(dynamic, 256) num_threads(threads))
        for (int64_t i = 0; i < n; ++i) {
            const size_t j = static_cast<size_t>(i);
            size_t worker = 0;
#ifdef _OPENMP
            worker = static_cast<size_t>(omp_get_thread_num());
#endif
            Store& pool = store[worker];
            Place& p = places[j];
            Stretch& t = stretches[j];
            for (const Lost& x : lost)
                if (x.chrom == t.chrom && t.from >= x.from && t.from < x.to) p.lost = 1;
            std::stable_sort(t.seen.begin(), t.seen.end(), [](const Seen& a, const Seen& b) { return a.library < b.library; });
            p.s.save(t, pool);
            while (p.of_tumour < p.s.seen.size() && !p.s.seen[p.of_tumour].library) ++p.of_tumour;
            for (const Seen& o : p.s.seen) p.molecules[o.library] += o.n;
            list_alleles(p, t.allele, pool);
            t = Stretch();
        }
    }
    void ask_neighbours() {
        const double far = noise::farthest(hints.shared);
        const int64_t n = static_cast<int64_t>(places.size());
        NOISE_OMP(omp parallel for schedule(dynamic, 256) num_threads(threads))
        for (int64_t i = 0; i < n; ++i) {
            Place& p = places[static_cast<size_t>(i)];
            p.beside = noise::by_neighbours(hints.splits, hints.shared, far, noise::genome_place(p.s.chrom, p.s.from), noise::genome_place(p.s.chrom, p.s.to), static_cast<int>(std::lround(p.molecules[1])), 1e-3);
        }
    }
    // a gap of `a` in the terms of the tables; bases gone and others put in at one place are two gaps
    static void describe(const std::string& a, const Gap& g, std::vector<Change>& out) {
        if (g.out && !g.in.empty()) {
            describe(a, {g.at, g.out, ""}, out);
            describe(a, {g.at, 0, g.in}, out);
            return;
        }
        const Repeat r = repeat_of(a, g);
        const int d = static_cast<int>(g.in.size()) - g.out;
        const int16_t bases = static_cast<int16_t>(std::clamp(d, -32000, 32000));
        if (r.unit)
            out.push_back({static_cast<uint8_t>(context_of(r.unit, r.bases / r.unit)), static_cast<int8_t>(step_of(d, r.unit)), bases});
        else
            out.push_back({static_cast<uint8_t>(kPlain), static_cast<int8_t>(kOther), bases});
    }
    static void repeats_in(const std::string& a, std::vector<uint8_t>& out) {
        const int size = static_cast<int>(a.size());
        const auto at = [&](int64_t p) { return p < size ? a[static_cast<size_t>(p)] : '-'; };
        for (int u = 1; u <= kLongestUnit; ++u)
            for (int p = 0; p + u < size; ++p) {
                if (base_at(a, p) != base_at(a, p + u) || (p && base_at(a, p - 1) == base_at(a, p + u - 1))) continue;
                int n = u;
                while (p + n < size && base_at(a, p + n) == base_at(a, p + n - u)) ++n;
                if (n >= least_bases(u) && starts_repeat(at, p, u)) out.push_back(static_cast<uint8_t>(context_of(u, n / u)));
            }
    }
    // The reference's allele, and the most common of those that two molecules show; what turns each of them into every
    // other allele, and which repeats it holds
    static void list_alleles(Place& p, const std::vector<std::string>& s, Store& pool) {
        std::vector<double> by(s.size(), 0.0);
        for (const Seen& o : p.s.seen)
            for (int b : p.set(o)) by[static_cast<size_t>(b)] += o.n / static_cast<double>(p.set(o).size());
        std::vector<std::pair<double, int>> order;
        for (size_t b = 1; b < s.size(); ++b)
            if (by[b] > 1.5) order.push_back({-by[b], static_cast<int>(b)});
        std::sort(order.begin(), order.end());
        std::vector<int> listed{0};
        for (size_t j = 0; j < order.size() && j + 1 < kMost; ++j) listed.push_back(order[j].second);
        std::vector<std::vector<Gap>> made;
        for (const std::string& x : s) made.push_back(gaps_of(s[0], x));
        std::vector<uint32_t> first{0}, repeats_first{0};
        std::vector<uint8_t> repeats;
        std::vector<Change> change;
        for (const int a : listed) {
            for (size_t b = 0; b < s.size(); ++b) {
                if (static_cast<int>(b) != a)
                    for (const Gap& g : between(s[0], made[static_cast<size_t>(a)], made[b])) describe(s[static_cast<size_t>(a)], g, change);
                first.push_back(static_cast<uint32_t>(change.size()));
            }
            repeats_in(s[static_cast<size_t>(a)], repeats);
            repeats_first.push_back(static_cast<uint32_t>(repeats.size()));
        }
        p.listed = pool.listed.save(listed);
        p.first = pool.first.save(first);
        p.repeats_first = pool.first.save(repeats_first);
        p.repeats = pool.kinds.save(repeats);
        p.change = pool.change.save(change);
        // the kind of the stretch is that of the repeat that slips most, by units and their length
        p.plain = true;
        double most = 0;
        for (size_t i = 0; i < p.repeats_first[1]; ++i) {
            const int c = p.repeats[i];
            const double y = (c % kCopies + .5) / (c / kCopies + 1);
            if (y > most) {
                most = y;
                p.plain = false;
                p.context = c;
            }
        }
    }

    // ---- how molecules err
    std::vector<double> odds = std::vector<double>(2 * kContexts * kQualities * kSteps, 0.0);  // of a step against none: library, context, quality
    std::vector<double> odds_all = std::vector<double>(2 * kContexts * kQualities, 0.0);       // and their sums
    double lone_all[2] = {0, 0};                                                               // of any gap, away from repeats
    double sigma[kGroups] = {.7, .7, .7, 0};                                                   // spread of the levels in repeats
    // Away from repeats most positions never fail and a few fail all the time: levels from 1 to 100,000 times the usual.
    // Samples of six kinds show them about as often as the inverse of their square
    double restless[kNodes] = {};
    double level_at(int group, int k) const { return group < 3 ? std::exp(sigma[group] * kNode[k]) : std::pow(10.0, k * 5.0 / (kNodes - 1)); }
    double weight_at(int group, int k) const { return group < 3 ? kWeight[k] : restless[k]; }
    static size_t cell(int library, int context, int quality) { return static_cast<size_t>((library * kContexts + context) * kQualities + quality); }
    double* steps(int library, int context, int quality) { return &odds[cell(library, context, quality) * kSteps]; }
    const double* steps(int library, int context, int quality) const { return &odds[cell(library, context, quality) * kSteps]; }
    double lone_rate(int library, int bases) const {
        const int b = length_class(std::abs(bases));
        return (static_cast<double>(totals.lone[library][bases > 0][b]) + .1) / (positions * depth[library]) / lengths_in_class(b);
    }
    static double scale_free(int m) {  // a change by m, up or down
        m = std::abs(m);
        return m ? .5 / (m * (m + 1.0)) : 0;
    }
    static double size_of(const Change& z) { return z.context == kPlain ? scale_free(z.bases) : z.step == kOther ? .02 * scale_free(z.bases) : scale_free(z.step - kSame); }  // how common a change of this size is among those of its kind

    // Levels away from repeats, told by the normal alone, or the tumour's own changes would teach what excuses them: by the
    // places of every level that were seen there, and the chance that one is seen: two molecules with the same change.
    // Against the inverse of the level never rising: what always fails in one way cannot be told from what a person was
    // born with, so the most restless places are held to those that are less so
    void learn_restless(const double* n) {
        double rate = 0, all = 0;
        for (const auto& up : totals.lone[1])
            for (int64_t x : up) rate += (static_cast<double>(x) + .1) / positions;
        struct Pool {  // places; those due if one in `level` were so restless, and if one in its square; levels
            double seen, room, usual;
            int of;
            double rate() const { return per_inherited(seen, room, usual / room); }
        };
        std::vector<Pool> pool;
        for (int k = 1; k < kNodes; ++k) {
            const double level = level_at(3, k), x = std::min(50.0, rate * level), room = std::max(1e-300, positions * (x < 1e-4 ? x * x / 2 : 1 - std::exp(-x) * (1 + x)) / level);
            pool.push_back({n[k], room, room / level, 1});
            while (pool.size() > 1 && pool.back().rate() > pool[pool.size() - 2].rate()) {
                const Pool y = pool.back();
                pool.pop_back();
                pool.back().seen += y.seen;
                pool.back().room += y.room;
                pool.back().usual += y.usual;
                pool.back().of += y.of;
            }
        }
        int k = 1;
        for (const Pool& y : pool)
            for (int j = 0; j < y.of; ++j, ++k) all += restless[k] = y.rate() / level_at(3, k);
        const double few = std::min(1.0, .5 / std::max(1e-300, all));
        for (k = 1; k < kNodes; ++k) restless[k] *= few;
        restless[0] = 1 - all * few;
    }
    // Steps of the molecules at repeats where the person has the reference's length, and those of the last round. From few
    // units to many: as at one unit less until they show otherwise
    void learn_steps(const std::vector<double>& seen) {
        // held to what is expected as if by ten such steps, not by ten molecules: what none of a million shows is rare, not
        // impossible
        const auto held = [](double events_, double molecules, double usual) { return (events_ + kPrior) / (molecules + kPrior / usual); };
        constexpr double kLeast = .02;  // of the molecules stay as they are
        for (int u = 0; u < kUnits; ++u) {
            std::array<double, kSteps> before{};
            for (int s = 0; s < kSteps; ++s) before[static_cast<size_t>(s)] = s == kSame ? 1 - 1e-3 : std::abs(s - kSame) == 1 ? 4e-4 : 2e-5;
            for (int n = 0; n < kCopies; ++n) {
                const int c = u * kCopies + n;
                double by[2][kQualities][kSteps], sum = 0;
                std::array<double, kSteps> all{};
                for (int l = 0; l < 2; ++l)
                    for (int q = 0; q < kQualities; ++q)
                        for (int s = 0; s < kSteps; ++s) {
                            const double x = by[l][q][s] = static_cast<double>(totals.step[Totals::cell(l, q, c, s)]) + seen[cell(l, c, q) * kSteps + static_cast<size_t>(s)];
                            all[static_cast<size_t>(s)] += x;
                            sum += x;
                        }
                double other = 0;
                for (int s = 0; s < kSteps; ++s)
                    if (s != kSame) other += all[static_cast<size_t>(s)] = held(all[static_cast<size_t>(s)], sum, before[static_cast<size_t>(s)]);
                all[kSame] = std::max(kLeast, 1 - other);
                for (int l = 0; l < 2; ++l)
                    for (int q = 0; q < kQualities; ++q) {
                        double* o = steps(l, c, q);
                        double none = 1;
                        const double molecules = std::accumulate(by[l][q], by[l][q] + kSteps, 0.0);
                        for (int s = 0; s < kSteps; ++s) none -= o[s] = s == kSame ? 0 : held(by[l][q][s], molecules, all[static_cast<size_t>(s)]);
                        none = std::max(kLeast, none);
                        for (int s = 0; s < kSteps; ++s) o[s] /= none;
                    }
                before = all;
            }
        }
        for (size_t i = 0; i < odds_all.size(); ++i) odds_all[i] = std::accumulate(&odds[i * kSteps], &odds[i * kSteps] + kSteps, 0.0);
    }
    // chance that a molecule of a listed allele shows its own repeats as they are
    double steady(const Place& p, int a, const Seen& o, double level) const {
        double y = 1 / (1 + (p.plain ? level : 1) * lone_all[o.library]);
        for (uint32_t i = p.repeats_first[static_cast<size_t>(a)]; i < p.repeats_first[static_cast<size_t>(a) + 1]; ++i) y /= 1 + level * odds_all[cell(o.library, p.repeats[i], o.quality)];
        return y;
    }
    double log_steady(const Place& p, int a, const Seen& o, double level) const {
        double ly = -std::log1p((p.plain ? level : 1) * lone_all[o.library]);
        for (uint32_t i = p.repeats_first[static_cast<size_t>(a)]; i < p.repeats_first[static_cast<size_t>(a) + 1]; ++i) ly -= std::log1p(level * odds_all[cell(o.library, p.repeats[i], o.quality)]);
        return ly;
    }
    // and how much likelier it is than that to be seen as allele b: at the usual level of errors, and how many times the
    // level of the stretch counts
    double slipped(const Place& p, int a, int b, const Seen& o, int& times) const {
        double y = 1;
        times = 0;
        for (const Change& z : p.changes(static_cast<size_t>(a), b)) {
            if (z.context == kPlain) {
                y *= lone_rate(o.library, z.bases);
                times += p.plain;
            } else {
                const double* s = steps(o.library, z.context, o.quality);
                y *= z.step == kOther ? s[kOther] * scale_free(z.bases) : s[z.step];
                ++times;
            }
        }
        return y;
    }
    double log_slipped(const Place& p, int a, int b, const Seen& o, int& times) const {
        double ly = 0;
        times = 0;
        for (const Change& z : p.changes(static_cast<size_t>(a), b)) {
            if (z.context == kPlain) {
                ly += std::log(std::max(1e-300, lone_rate(o.library, z.bases)));
                times += p.plain;
            } else {
                const double* s = steps(o.library, z.context, o.quality);
                const double r = z.step == kOther ? s[kOther] * scale_free(z.bases) : s[z.step];
                ly += std::log(std::max(1e-300, r));
                ++times;
            }
        }
        return ly;
    }

    // ---- what people are born with
    double het[kContexts], hom[kContexts], two[kContexts], places_of[kContexts] = {};  // chance per place of one changed allele, of two alike, of two that differ
    double copies[kCopyRatios];                                                        // of either chromosome in the tumour
    // How visible the allele nearer to the reference's is against the other one, by their difference in bases and which one
    // is longer. Every molecule is compared with both alike, so neither is favoured: the log odds of an allele's share fall
    // off alike on both sides of none, by a mean size that is learned: held as if by ten observations to a quarter for all
    // sorts together, and every sort's to that. Told by its mean size, not by squares, a few odd places do not widen it.
    // Where the normal's depth is nearer to twice the usual or more than to it, copies that the reference lacks lie on top
    // of each other, and an allele that only one of them has is one of many: such places have sorts of their own
    int sort_at(const Place& p, int longer) const { return length_class(std::abs(longer)) + (longer > 0 ? kLengthClasses : 0) + (p.molecules[1] > std::sqrt(2.0) * depth[1] ? kSorted : 0); }
    static constexpr int kSorted = 2 * kLengthClasses, kPairs = 2 * kSorted;
    double lean[kPairs][kLeans], tilt[kPairs];
    static void spread_out(double mean, double* x) {
        const auto beyond = [&](double y) { return .5 * std::exp(-y / mean); };
        for (int j = 0; j < kLeans; ++j) {
            const int k = std::abs(j - kLeans / 2);
            x[j] = std::max(1e-300, k ? beyond((k - .5) * kStep) - (k < kLeans / 2 ? beyond((k + .5) * kStep) : 0.0) : 1 - 2 * beyond(.5 * kStep));
        }
    }
    static double size_in(int j, double mean) {  // mean size of those within a step
        const int k = std::abs(j - kLeans / 2);
        if (k == kLeans / 2) return (k - .5) * kStep + mean;
        const double from = k ? (k - .5) * kStep : 0.0, width = k ? kStep : .5 * kStep, e = std::exp(-width / mean);
        return from + mean - width * e / (1 - e);
    }
    static constexpr double kUsualTilt = .25;
    void learn_lean(const double (&n)[kPairs][kLeans]) {
        for (int from = 0; from < kPairs; from += kSorted) {
            double seen[kSorted] = {}, size[kSorted] = {}, all = 0, sizes = 0;
            for (int s = 0; s < kSorted; ++s) {
                for (int j = 0; j < kLeans; ++j) {
                    seen[s] += n[from + s][j];
                    size[s] += n[from + s][j] * size_in(j, tilt[from + s]);
                }
                all += seen[s];
                sizes += size[s];
            }
            const double together = (sizes + kPrior * kUsualTilt) / (all + kPrior);
            for (int s = 0; s < kSorted; ++s) spread_out(tilt[from + s] = std::max(.02, (size[s] + kPrior * together) / (seen[s] + kPrior)), lean[from + s]);
        }
    }
    double born(int c) const { return het[c] + hom[c] + two[c]; }
    // chance that one chromosome has allele b where another one has the listed allele `from`
    static double born_with(const Place& p, int b, const double* rate, int from = 0) {
        double y = 1;
        bool more = false;
        for (const Change& z : p.changes(static_cast<size_t>(from), b)) {
            y *= (more ? std::max(kMore, rate[z.context]) : rate[z.context]) * size_of(z);
            more = true;
        }
        return y;
    }
    // Two alleles that both differ from the reference: each came by its own changes; or the person's chromosomes share those
    // of the first, and the second has further ones; or the other way round
    template <class P>
    std::array<double, 3> two_ways(const Place& p, const P& g) const {
        const int u = p.allele(g.a), v = p.allele(g.b), ku = kind_of(p, 0, u), kv = kind_of(p, 0, v);
        const double a = born_with(p, u, het), b = born_with(p, v, het);
        return {(ku == kv ? 2 * two[ku] / (het[ku] * het[ku]) : .5) * a * b, hom[ku] / het[ku] * a * born_with(p, v, het, g.a), hom[kv] / het[kv] * b * born_with(p, u, het, g.b)};
    }
    static int kind_of(const Place& p, int a, int b) {
        const auto z = p.changes(static_cast<size_t>(a), b);
        return z.empty() ? p.context : z.begin()->context;
    }
    // a rate for every context: from as many neighbours by number of units as it takes to see ten events; away from repeats
    // held to what is usual, one in ten thousand bases. least: how common these are, compared with heterozygous ones
    static constexpr double kUsualBirth = 1e-4;
    void learn_rate(const double* seen, double* out, double least) const {
        for (int u = 0; u < kUnits; ++u)
            for (int n = 0; n < kCopies; ++n) {
                double e = 0, m = 0;
                for (int w = 0; w < kCopies && e < kPrior; ++w)
                    for (int j : {n - w, n + w})
                        if (j >= 0 && j < kCopies) {
                            const double y = w ? 1 : .5;
                            e += y * seen[u * kCopies + j];
                            m += y * places_of[u * kCopies + j];
                        }
                out[u * kCopies + n] = std::clamp((e + .5 * least) / (m + .5), 1e-12, .4);
            }
        out[kPlain] = (seen[kPlain] + kPrior) / (places_of[kPlain] + kPrior / (least * kUsualBirth));
    }
    template <class F>
    static void shape(const double* n, double* o, int m, const F& usual) {  // shares, held to what is usual
        double a = 0, b = 0;
        for (int i = 0; i < m; ++i) {
            a += n[i];
            b += usual(i);
        }
        for (int i = 0; i < m; ++i) o[i] = (n[i] + kPrior * usual(i) / b) / (a + kPrior);
    }
    // as `shape`, but against what is usual never rising: neighbours that rise are pooled
    template <class F>
    static void falling(const double* n, double* o, int m, const F& usual) {
        struct Pool {
            double seen, room;
            int of;
        };
        std::vector<Pool> pool;
        double b = 0, all = 0;
        for (int i = 0; i < m; ++i) b += usual(i);
        for (int i = 0; i < m; ++i) {
            pool.push_back({n[i] + kPrior * usual(i) / b, usual(i) / b, 1});
            while (pool.size() > 1 && pool.back().seen * pool[pool.size() - 2].room > pool[pool.size() - 2].seen * pool.back().room) {
                const Pool y = pool.back();
                pool.pop_back();
                pool.back().seen += y.seen;
                pool.back().room += y.room;
                pool.back().of += y.of;
            }
        }
        int i = 0;
        for (const Pool& y : pool)
            for (int j = 0; j < y.of; ++j, ++i) all += o[i] = usual(i) / b * y.seen / y.room;
        for (int j = 0; j < m; ++j) o[j] /= all;
    }

    // ---- one stretch under what is known
    struct Pair {  // an inherited pair: a is the allele nearer to the reference's. For every level of errors, likelihoods of the normal's molecules by lean and of the tumour's by share of a, less the best of them; the sums over lean and copies
        int a, b, sort;
        bool one, lacks;  // one allele only; it is not the reference's
        double prior, more = 0;
        double n_best[kNodes], t_best[kNodes], sum[kNodes], n_all[kNodes], n[kNodes][kNormalShares], t[kNodes][kTumourShares];
    };
    struct Given {  // what further alleles that are taken as given leave to the pair, and what they add to the chance of every molecule
        double keep[2] = {1, 1};
        std::vector<double> rest;
    };
    struct Weighed {
        std::vector<Pair> pairs;
        std::vector<double> w, w_n;  // of every pair and level, by both libraries and by the normal alone
        double born = kNone, born_n = kNone;
    };
    struct Sight {
            int alleles = 0, group = 0;
        size_t seen = 0, of_tumour = 0;
        double showing[2][kMost] = {}, all[2] = {0, 0};  // molecules that show every listed allele, and all of them
        std::vector<char> has;                           // does this kind of molecules agree with that allele
        std::vector<double> chance, n;                   // of a molecule, by level, allele and kind of molecules; how many there are of every kind
        std::vector<int> old;                            // alleles that a person may have been born with
        Weighed inherited;
        Given nothing;
        const double* of(int level, int allele) const { return &chance[static_cast<size_t>(level * alleles + allele) * seen]; }
        bool agrees(int allele, size_t i) const { return has[static_cast<size_t>(allele) * seen + i]; }
    };
    static const double* shares(int library) {
        static const auto table = [] {
            std::array<std::array<double, kTumourShares>, 2> t{};
            for (int u = 0; u < kTumourShares; ++u) t[0][static_cast<size_t>(u)] = share_at(u);
            for (int j = 0; j < kLeans; ++j) t[1][static_cast<size_t>(j)] = share_at(normal_share(j));
            t[1][kLeans] = 1;
            t[1][kLeans + 1] = 0;
            return t;
        }();
        return table[static_cast<size_t>(library)].data();
    }
    // An error stems from one of the two inherited alleles. How much of that one the tumour has, against the normal, on
    // average over what both libraries allow: that much as often it errs so, too
    double also_errs(const Place& p, const Pair& g, int c, const double* n, const double* t) const {
        if (g.one || p.lost > 0) return 1;
        const double *e = lean[g.sort], from_a = way(p, g.a, p.allele(c)), from_b = way(p, g.b, p.allele(c));
        if (!(from_a + from_b > 0)) return 1;
        double sum = 0, any = 0;
        for (int j = 0; j < kLeans; ++j) {
            const double of_n = share_at(normal_share(j));
            for (int h = 0; h < kCopyRatios; ++h) {
                const int u = tumour_share(j, h);
                const double w = e[j] * n[j] * copies[h] * t[u], of_t = share_at(u);
                sum += w * (from_a * of_t + from_b * (1 - of_t)) / (from_a * of_n + from_b * (1 - of_n));
                any += w;
            }
        }
        return any > 0 ? sum / any : 1;
    }
    // Where a person lacks the reference's allele, a few molecules show it still: another person's, or those of another place.
    // At which share they do, in both libraries alike, differs from place to place
    static constexpr int kStrange = 5;
    double strange[kStrange] = {};
    static double usual_strange(int i) { return std::pow(.25, i); }
    static const double* own_shares() {
        static const auto table = [] {
            std::array<double, kStrange> t{};
            for (int i = 0; i < kStrange; ++i) t[static_cast<size_t>(i)] = 1 - 5e-4 * std::pow(4, i);
            return t;
        }();
        return table.data();
    }
    static int many(const Pair& g, int library) { return !g.one ? library ? kNormalShares : kTumourShares : g.lacks ? kStrange : 1; }
    static const double* shares(const Pair& g, int library) { return g.one ? own_shares() : shares(library); }
    static const double* beside(const Sight& x, int level, const Pair& g) { return x.of(level, g.one ? 0 : g.b); }
    // Sum over lean and copies of the products of the normal's and the tumour's likelihoods
    double joint(const Place& p, const Pair& g, const double* n, const double* t) const {
        if (g.one) {
            double y = g.lacks ? 0 : n[0] * t[0];
            for (int i = 0; g.lacks && i < kStrange; ++i) y += strange[i] * n[i] * t[i];
            return y;
        }
        const double* e = lean[g.sort];
        double sum = 0, any = 0;
        for (int j = 0; j < kLeans; ++j) {
            double y = copies[0] * t[tumour_share(j, 0)] + copies[kCopyRatios - 1] * t[tumour_share(j, kCopyRatios - 1)];
            for (int h = 1; h < kCopyRatios - 1; ++h) y += copies[h] * t[j + h - 1];
            sum += e[j] * n[j] * y;
            any += e[j] * y;
        }
        return (1 - p.lost) * sum + .5 * p.lost * (n[kLeans] + n[kLeans + 1]) * any;
    }
    static double top_out(double* v, int m) {  // log likelihoods to likelihoods less the best of them, which it returns
        const double top = *std::max_element(v, v + m);
        for (int j = 0; j < m; ++j) v[j] = noise::quick_exp(v[j] - top);
        return top;
    }
    void weigh(const Place& p, const Sight& x, const Given& z, Weighed& o) const {
        o.w.assign(o.pairs.size() * kNodes, 0.0);
        o.w_n.assign(o.pairs.size() * kNodes, 0.0);
        o.born = o.born_n = kNone;
        const size_t T = x.of_tumour, N = x.seen - T;
        for (size_t i = 0; i < o.pairs.size(); ++i) {
            Pair& g = o.pairs[i];
            const int J = many(g, 1), H = many(g, 0);
            for (int k = 0; k < kNodes; ++k) {
                const double *A = x.of(k, g.a), *B = beside(x, k, g), *rest = &z.rest[static_cast<size_t>(k) * x.seen];
                std::fill(g.n[k], g.n[k] + J, 0.0);
                std::fill(g.t[k], g.t[k] + H, 0.0);
                mix(x.n.data() + T, A + T, B + T, rest + T, z.keep[1], N, shares(g, 1), J, g.n[k]);
                mix(x.n.data(), A, B, rest, z.keep[0], T, shares(g, 0), H, g.t[k]);
                g.n_best[k] = top_out(g.n[k], J);
                g.t_best[k] = top_out(g.t[k], H);
                g.sum[k] = std::max(1e-300, joint(p, g, g.n[k], g.t[k]));
                double n_all = g.lacks && g.one ? 0 : 1;
                for (int i = 0; g.lacks && g.one && i < kStrange; ++i) n_all += strange[i] * g.n[k][i];
                if (!g.one) {
                    n_all = .5 * p.lost * (g.n[k][kLeans] + g.n[k][kLeans + 1]);
                    for (int j = 0; j < kLeans; ++j) n_all += (1 - p.lost) * lean[g.sort][j] * g.n[k][j];
                }
                g.n_all[k] = std::max(1e-300, n_all);
                const double y = std::log(weight_at(x.group, k)) + g.prior + g.more + g.n_best[k];
                o.born = log_sum(o.born, o.w[i * kNodes + static_cast<size_t>(k)] = y + g.t_best[k] + std::log(g.sum[k]));
                o.born_n = log_sum(o.born_n, o.w_n[i * kNodes + static_cast<size_t>(k)] = y + std::log(g.n_all[k]));
            }
        }
    }
    void look(Place& p, Sight& x) const {
        const int K = x.alleles = static_cast<int>(p.listed.size());
        const auto seen = p.s.seen;
        x.seen = seen.size();
        x.of_tumour = p.of_tumour;
        x.group = group_of(p.context);
        x.has.assign(static_cast<size_t>(K) * x.seen, 0);
        x.n.resize(x.seen);
        for (int l = 0; l < 2; ++l) {
            x.all[l] = 0;
            std::fill(x.showing[l], x.showing[l] + kMost, 0.0);
        }
        for (size_t i = 0; i < x.seen; ++i) {
            const Seen& o = seen[i];
            x.n[i] = o.n;
            x.all[o.library] += o.n;
            for (int a = 0; a < K; ++a)
                if (const double y = p.shows(o, p.allele(a)); y > 0) {
                    x.showing[o.library][a] += o.n * y;
                    x.has[static_cast<size_t>(a) * x.seen + i] = 1;
                }
        }
        // chance that a molecule of allele a is seen like this
        constexpr int kTimes = 4;
        double power[kNodes][kTimes], log_level[kNodes];
        for (int k = 0; k < kNodes; ++k) {
            power[k][0] = 1;
            for (int i = 1; i < kTimes; ++i) power[k][i] = power[k][i - 1] * level_at(x.group, k);
            log_level[k] = std::log(std::max(1e-300, power[k][1]));
        }
        x.chance.assign(static_cast<size_t>(kNodes * K) * x.seen, 0.0);
        for (int a = 0; a < K; ++a)
            for (size_t i = 0; i < x.seen; ++i) {
                double y[kNodes] = {};
                bool use_log = false;
                for (const int b : p.set(seen[i])) {
                    int times;
                    const double z = slipped(p, a, b, seen[i], times);
                    if (times >= kTimes) {
                        use_log = true;
                        break;
                    }
                    for (int k = 0; k < kNodes; ++k) y[k] += z * power[k][times];
                }
                for (int k = 0; k < kNodes; ++k) {
                    double prob = 0.0;
                    if (!use_log) {
                        const double st = steady(p, a, seen[i], power[k][1]);
                        const double prod = y[k] * st;
                        if (st > 0.0 && std::isfinite(prod)) {
                            prob = prod;
                        } else {
                            use_log = true;
                        }
                    }
                    if (use_log) {
                        double ly = kNone;
                        for (const int b : p.set(seen[i])) {
                            int times;
                            const double lz = log_slipped(p, a, b, seen[i], times);
                            ly = log_sum(ly, lz + static_cast<double>(times) * log_level[k]);
                        }
                        const double lp = ly + log_steady(p, a, seen[i], power[k][1]);
                        prob = std::isfinite(lp) ? std::exp(std::clamp(lp, -700.0, 0.0)) : 1e-12;
                    }
                    x.chance[static_cast<size_t>(k * K + a) * x.seen + i] = std::clamp(prob, 1e-12, 1.0);
                }
            }
        // the pairs that a person may have been born with
        x.old.clear();
        for (int a = 0; a < K; ++a)
            if (!p.allele(a) || x.showing[1][a] >= .05 * x.all[1] || x.showing[0][a] >= .1 * x.all[0]) x.old.push_back(a);
        x.inherited.pairs.clear();
        for (size_t i = 0; i < x.old.size(); ++i)
            for (size_t j = i; j < x.old.size(); ++j) {
                Pair& g = x.inherited.pairs.emplace_back();
                g.a = x.old[i];
                g.b = x.old[j];
                if (std::abs(p.longer(p.allele(g.a))) > std::abs(p.longer(p.allele(g.b)))) std::swap(g.a, g.b);
                const int u = p.allele(g.a), v = p.allele(g.b), ku = kind_of(p, 0, u), d = p.longer(v) - p.longer(u);
                g.one = g.a == g.b;
                g.lacks = g.one && p.allele(g.a);
                g.sort = g.one ? 0 : sort_at(p, d);
                double y;
                if (!u && !v)
                    y = 1 - born(p.context);
                else if (u == v)
                    y = hom[ku] / het[ku] * born_with(p, u, het);
                else if (!u || !v)
                    y = born_with(p, u + v, het);
                else {
                    const std::array<double, 3> ways = two_ways(p, g);
                    y = ways[0] + ways[1] + ways[2];
                }
                g.prior = std::log(std::max(1e-300, y));
                if (!g.one) {  // how many of the normal's molecules are those of the chromosome that fewer come from
                    const int usual = x.group == 3 ? 0 : kNodes / 2;
                    const double *A = x.of(usual, g.a), *B = x.of(usual, g.b);
                    double from[2] = {0, 0};
                    for (size_t s = x.of_tumour; s < x.seen; ++s) {
                        from[0] += x.n[s] * A[s] / (A[s] + B[s]);
                        from[1] += x.n[s] * B[s] / (A[s] + B[s]);
                    }
                    g.more = std::log((1 - p.lost) * std::exp(p.by_neighbours(std::min(from[0], from[1]))) + p.lost);
                }
            }
        x.nothing.rest.assign(kNodes * x.seen, 0.0);
        weigh(p, x, x.nothing, x.inherited);
        double top = kNone;
        for (size_t i = 0; i < x.inherited.pairs.size(); ++i)
            for (int k = 0; k < kNodes; ++k)
                if (const double y = x.inherited.w[i * kNodes + static_cast<size_t>(k)]; y > top) {
                    top = y;
                    const Pair& g = x.inherited.pairs[i];
                    p.inherited[0] = p.allele(g.a);
                    p.inherited[1] = p.allele(g.b);
                    int best = 0;
                    for (int j = 1; j < kLeans && !g.one; ++j)
                        if (lean[g.sort][j] * g.n[k][j] > lean[g.sort][best] * g.n[k][best]) best = j;
                    p.even = !g.one && std::abs(best - kLeans / 2) <= 1;
                }
    }

    static double made_from(const Place& p, const Pair& g, int c) { return std::log(std::max(1e-300, .5 * (way(p, g.a, p.allele(c)) + way(p, g.b, p.allele(c))))); }  // chance that a change of one of the pair makes c
    // The pairs that go with further alleles that are given, all but one (or none: but < 0): those take their molecules. taken: which they are.
    // Returned: whether there are any
    bool beside_given(const Place& p, const Sight& x, const std::vector<Fixed>& fixed, int but, bool (&taken)[kMost], Given& z, Weighed& own) const {
        const size_t T = x.of_tumour;
        const double leak = leak_at(p);
        bool any = false;
        for (int i = 0; i < static_cast<int>(fixed.size()); ++i) {
            if (i == but) continue;
            const Fixed& f = fixed[static_cast<size_t>(i)];
            taken[f.c] = any = true;
            const double copies_ = f.part ? 1 : p.stack, on[2] = {kFitOf[f.part] == 1 ? 0 : kShare[f.share] / copies_, kFitOf[f.part] % 3 ? kShare[f.share] : (f.part == 0 ? leak * kShare[f.share] / copies_ : 0.0)};
            for (int k = 0; k < kNodes; ++k)
                for (size_t q = 0; q < x.seen; ++q) {
                    double& y = z.rest[static_cast<size_t>(k) * x.seen + q];
                    const double e = on[q >= T];
                    y = (1 - e) * y + e * x.of(k, f.c)[q];
                }
            for (int l = 0; l < 2; ++l) z.keep[l] *= 1 - on[l];
        }
        if (!any) return false;
        for (const Pair& g : x.inherited.pairs) {
            if (taken[g.a] || taken[g.b]) continue;
            own.pairs.push_back(g);
            for (int c = 0; c < x.alleles; ++c)
                if (taken[c]) own.pairs.back().more += made_from(p, g, c);
        }
        weigh(p, x, z, own);
        return true;
    }

    // ---- what a stretch teaches about the alleles people are born with and about stutter
    struct BirthSums {
        std::vector<double> step = std::vector<double>(2 * kContexts * kQualities * kSteps, 0.0);
        double spread[kGroups] = {}, seen[kGroups] = {}, restless[kNodes] = {}, het[kContexts] = {}, hom[kContexts] = {}, two[kContexts] = {}, copies[kCopyRatios] = {}, lean[kPairs][kLeans] = {}, strange[kStrange] = {}, fit = 0;
        BirthSums& operator+=(const BirthSums& o) {
            const auto add = [](double* a, const double* b, size_t n) {
                for (size_t i = 0; i < n; ++i) a[i] += b[i];
            };
            add(step.data(), o.step.data(), step.size());
            add(spread, o.spread, kGroups);
            add(seen, o.seen, kGroups);
            add(restless, o.restless, kNodes);
            add(het, o.het, kContexts);
            add(hom, o.hom, kContexts);
            add(two, o.two, kContexts);
            add(copies, o.copies, kCopyRatios);
            add(strange, o.strange, kStrange);
            add(&lean[0][0], &o.lean[0][0], static_cast<size_t>(kPairs) * kLeans);
            fit += o.fit;
            return *this;
        }
    };
    void count_births(const Place& p, const Pair& g, double r, BirthSums& t) const {
        const int a = p.allele(g.a), b = p.allele(g.b);
        const auto count = [&](int allele, double* to, double times = 1, int from = 0) {
            for (const Change& z : p.changes(static_cast<size_t>(from), allele)) to[z.context] += r * times;
        };
        if (g.one) {
            if (a) count(a, t.hom);
        } else if (!a || !b) {
            count(a + b, t.het);
        } else {
            const std::array<double, 3> ways = two_ways(p, g);
            const double all = ways[0] + ways[1] + ways[2] + 1e-300;
            if (kind_of(p, 0, a) == kind_of(p, 0, b)) {
                t.two[kind_of(p, 0, a)] += r * ways[0] / all;
            } else {
                count(a, t.het, ways[0] / all);
                count(b, t.het, ways[0] / all);
            }
            count(a, t.hom, ways[1] / all);
            count(b, t.het, ways[1] / all, g.a);
            count(b, t.hom, ways[2] / all);
            count(a, t.het, ways[2] / all, g.b);
        }
    }
    void teach(Place& p, Sight& x, BirthSums& t) const {
        look(p, x);
        const Weighed& v = x.inherited;
        t.fit += v.born;
        double changed = 0;
        for (int a = 0; a < x.alleles; ++a)
            if (p.allele(a)) changed = std::max(changed, x.showing[1][a]);
        for (size_t i = 0; i < v.pairs.size(); ++i)
            for (int k = 0; k < kNodes; ++k) {
                const Pair& g = v.pairs[i];
                const size_t at = i * kNodes + static_cast<size_t>(k);
                if (x.group == 3 && changed >= 2 && g.one && !p.allele(g.a))
                    t.restless[k] +=
                        p.settled * std::exp(v.w_n[at] - v.born_n);  // what is seen there is not inherited: only then
                                                                     // does it tell how often errors come
                const double r = p.settled * std::exp(v.w[at] - v.born);
                if (r < 1e-6) continue;
                count_births(p, g, r, t);
                t.spread[x.group] += r * kNode[k] * kNode[k];
                t.seen[x.group] += r;
                double of_a[2] = {1, 1};  // share of a among the molecules of either library
                if (!g.one) {
                    of_a[0] = of_a[1] = 0;
                    for (int j = 0; j < kLeans; ++j) {
                        const double e = (1 - p.lost) * lean[g.sort][j] * g.n[k][j] / g.sum[k];
                        if (e < 1e-14) continue;
                        double all = 0;
                        for (int h = 0; h < kCopyRatios; ++h) {
                            const double y = e * copies[h] * g.t[k][tumour_share(j, h)];
                            all += y;
                            of_a[0] += y * shares(0)[tumour_share(j, h)];
                            // How visible alleles are, and how many copies the tumour has of them, is told away from
                            // repeats: in these, stutter looks like a hardly visible allele
                            if (p.plain) t.copies[h] += r * y;
                        }
                        if (p.plain && x.showing[1][g.a] > 0 && x.showing[1][g.b] > 0)
                            t.lean[g.sort][j] += r * all;  // an allele that the normal does not show may be somatic
                        of_a[1] += all * shares(1)[j];
                    }
                }
                for (int s = 0; p.plain && g.lacks && s < kStrange; ++s)
                    t.strange[s] += r * strange[s] * g.n[k][s] * g.t[k][s] / g.sum[k];
                if (!p.plain) count_steps(p, x, g, k, r, of_a, x.nothing, t);
            }
        if (p.plain || p.given.empty()) return;
        // if it has further alleles, the other molecules tell what the person was born with, and how they stutter
        Given z = x.nothing;
        bool taken[kMost] = {};
        Weighed own;
        beside_given(p, x, p.given, -1, taken, z, own);
        for (size_t i = 0; i < own.pairs.size(); ++i)
            for (int k = 0; k < kNodes; ++k) {
                const Pair& g = own.pairs[i];
                const double r = (1 - p.settled) * std::exp(own.w[i * kNodes + static_cast<size_t>(k)] - own.born);
                if (r < 1e-6) continue;
                count_births(p, g, r, t);
                double of_a[2] = {1, 1};
                if (!g.one) {
                    of_a[0] = of_a[1] = 0;
                    for (int j = 0; j < kLeans; ++j)
                        for (int h = 0; h < kCopyRatios; ++h) {
                            const double y = (1 - p.lost) * lean[g.sort][j] * g.n[k][j] / g.sum[k] * copies[h] *
                                             g.t[k][tumour_share(j, h)];
                            of_a[0] += y * shares(0)[tumour_share(j, h)];
                            of_a[1] += y * shares(1)[j];
                        }
                }
                t.spread[x.group] += r * kNode[k] * kNode[k];
                t.seen[x.group] += r;
                count_steps(p, x, g, k, r, of_a, z, t);
            }
    }
    // How the molecules of a pair step, where its first allele is on of_a of those of either library. z: what further alleles leave to them
    void count_steps(const Place& p, const Sight& x, const Pair& g, int k, double r, const double* of_a, const Given& z, BirthSums& t) const {
        const double *A = x.of(k, g.a), *B = x.of(k, g.b), *rest = &z.rest[static_cast<size_t>(k) * x.seen];
        std::vector<double> among;
        for (size_t s = 0; s < x.seen; ++s) {
            const Seen& o = p.s.seen[s];
            const double u = of_a[o.library] * A[s], w = (1 - of_a[o.library]) * B[s], keep = z.keep[o.library], its = keep * (u + w) / (keep * (u + w) + rest[s]);
            const auto& set = p.set(o);
            for (const auto& [e, share] : {std::pair{g.a, u / (u + w)}, std::pair{g.b, w / (u + w)}}) {
                if (!(share >= 1e-6)) continue;
                among.assign(set.size(), 1.0);
                if (set.size() > 1) {
                    int times;
                    double top = kNone;
                    for (size_t q = 0; q < set.size(); ++q) top = std::max(top, among[q] = log_slipped(p, e, set[q], o, times));
                    if (!(top > kNone / 2)) continue;
                    for (size_t q = 0; q < set.size(); ++q) among[q] = std::exp(std::clamp(among[q] - top, -700.0, 0.0));
                }
                const double all = std::accumulate(among.begin(), among.end(), 0.0);
                if (!(all > 0) || !std::isfinite(all)) continue;
                for (size_t q = 0; q < set.size(); ++q) {
                    const double y = r * its * o.n * share * among[q] / all;
                    if (y < 1e-9) continue;
                    const auto changes = p.changes(static_cast<size_t>(e), set[q]);
                    for (uint32_t c = p.repeats_first[static_cast<size_t>(e)]; c < p.repeats_first[static_cast<size_t>(e) + 1]; ++c) {
                        int step = kSame;
                        for (const Change& change : changes)
                            if (change.context == p.repeats[c]) step = change.step;
                        t.step[cell(o.library, p.repeats[c], o.quality) * kSteps + static_cast<size_t>(step)] += y;
                    }
                }
            }
        }
    }
    double born_round(const std::vector<size_t>& sample, double weight) {  // weight: places that each one of the sample stands for
        BirthSums t = block_sum(static_cast<int64_t>(sample.size()), threads, BirthSums{}, [&](int64_t lo, int64_t hi, BirthSums& o) {
            Sight x;
            for (int64_t i = lo; i < hi; ++i) teach(places[sample[static_cast<size_t>(i)]], x, o);
        }, 256);
        const auto scale = [&](double* v, size_t n) {
            for (size_t i = 0; i < n; ++i) v[i] *= weight;
        };
        scale(t.step.data(), t.step.size());
        scale(t.spread, kGroups);
        scale(t.seen, kGroups);
        scale(t.restless, kNodes);
        scale(t.het, kContexts);
        scale(t.hom, kContexts);
        scale(t.two, kContexts);
        scale(t.copies, kCopyRatios);
        scale(t.strange, kStrange);
        scale(&t.lean[0][0], static_cast<size_t>(kPairs) * kLeans);
        learn_restless(t.restless);
        // repeats that are in no stretch: how far they spread around the average
        for (int c = 0; c < kPlain; ++c) {
            const int64_t* v = &totals.spread[static_cast<size_t>(c) * kSpread * kSpread];
            if (!std::accumulate(v, v + kSpread * kSpread, int64_t{0})) continue;
            double wrong = 0, all = 0;
            for (int l = 0; l < 2; ++l)
                for (int q = 0; q < kQualities; ++q) {
                    double m = 0;
                    for (int s = 0; s < kSteps; ++s) m += static_cast<double>(totals.step[Totals::cell(l, q, c, s)]);
                    const double a = std::accumulate(steps(l, c, q), steps(l, c, q) + kSteps, 0.0);
                    wrong += m * a / (1 + a);
                    all += m;
                }
            if (all < 1) continue;
            const double o = std::max(1e-9, wrong / all / (1 - wrong / all));
            const int group = group_of(c);
            for (int m = 1; m < kSpread; ++m)
                for (int k_ = 0; k_ <= m; ++k_) {
                    const double y = static_cast<double>(v[m * kSpread + k_]);
                    if (y <= 0) continue;
                    double sum = 0, square = 0;
                    for (int k = 0; k < kNodes; ++k) {
                        const double r = o * level_at(group, k), e = kWeight[k] * std::exp(k_ * std::log(r) - m * std::log1p(r));
                        sum += e;
                        square += e * kNode[k] * kNode[k];
                    }
                    t.spread[group] += y * square / sum;
                    t.seen[group] += y;
                }
        }
        for (int g = 0; g < kGroups - 1; ++g) sigma[g] = std::clamp(sigma[g] * std::sqrt((t.spread[g] + kPrior) / (t.seen[g] + kPrior)), .05, 3.0);
        learn_steps(t.step);
        learn_rate(t.het, het, 1);
        learn_rate(t.hom, hom, .5);
        learn_rate(t.two, two, .1);
        shape(t.copies, copies, kCopyRatios, usual_copies);
        shape(t.strange, strange, kStrange, usual_strange);
        learn_lean(t.lean);
        return t.fit;
    }
    static double usual_copies(int i) { return i == kCopyRatios / 2 ? 8.0 : 1.0; }

    // ---- further alleles
    double som[kContexts], alone[kContexts], both[kContexts], slip[kContexts];  // chance per place of every sort; alone and slip: of the normal's and of the tumour's library alone
    double phi[kShares], psi[kShares], psi_t[kShares], beta[kShares];           // and at which share they are
    double log_rate[kParts][kContexts], log_share[kParts][kShares];
    double ones[2] = {0, 0};                                                    // somatic lengths for every inherited one, away from repeats and in them
    void take_logs() {
        const double* const rate[kParts] = {som, alone, both, slip, alone};
        const double* const share[kParts] = {phi, psi, beta, psi_t, psi};
        for (int q = 0; q < kParts; ++q) {
            for (int c = 0; c < kContexts; ++c) log_rate[q][c] = std::log(rate[q][c]);
            for (int f = 0; f < kShares; ++f) log_share[q][f] = std::log(share[q][f]);
        }
    }
    double worth(const Further& u, int part, int f, const Voices& v) const { return u.fit[kFitOf[part]][f] + log_rate[part][u.context] + log_share[part][f] + v.part[u.c][part][f] + v.gain[u.a] + (u.b != u.a ? v.gain[u.b] : 0); }

    // Is a further allele conceivable at all? What it could gain in either library over the best explanation without it,
    // against the best chance it could have
    void find(Place& p, Sight& x, Kept& o) const {
        const double leak = leak_at(p);
        look(p, x);
        const Weighed& v = x.inherited;
        const int K = x.alleles;
        const double* n = x.n.data();
        const auto far = [&](int a, int c) { return way(p, a, p.allele(c)); };
        bool some[kMost] = {};
        p.open = false;
        p.settled = 1;
        for (int c = 0; c < K; ++c) {
            if (x.showing[0][c] < 1.5 && x.showing[1][c] < 1.5) continue;
            int from = x.old[0];
            for (int a : x.old)
                if (a != c && (from == c || far(a, c) > far(from, c))) from = a;
            if (from == c) continue;
            // under any explanation in which the person was not born with it: that one's worth and what the further allele adds
            // to it, which is most where errors are rare
            double best = kNone;
            double share[2];
            for (int l = 0; l < 2; ++l) share[l] = std::clamp(x.showing[l][c] / std::max(1.0, x.all[l]), .01, .98);
            for (size_t i = 0; i < v.pairs.size(); ++i) {
                const Pair& g = v.pairs[i];
                if (g.a == c || g.b == c) continue;
                for (int k = 0; k < kNodes; ++k) {
                    const double *A = x.of(k, g.a), *B = x.of(k, g.b), *C = x.of(k, c);
                    const double of_a[2] = {g.one ? 1 : shares(0)[std::max_element(g.t[k], g.t[k] + kTumourShares) - g.t[k]], g.one ? 1 : shares(1)[std::max_element(g.n[k], g.n[k] + kLeans) - g.n[k]]};
                    double y[2] = {0, 0};
                    for (size_t s = 0; s < x.seen; ++s) {
                        const int l = s >= x.of_tumour;
                        const double e = of_a[l] * A[s] + (1 - of_a[l]) * B[s] + 1e-12;
                        y[l] += n[s] * std::log((1 - share[l]) + share[l] * C[s] / e);
                    }
                    best = std::max(best, v.w[i * kNodes + static_cast<size_t>(k)] + std::max(0.0, y[0]) + std::max(0.0, y[1]));
                }
            }
            constexpr double kHopeless = 7;
            if (best + std::log(born(kind_of(p, from, p.allele(c)))) > v.born - kHopeless) p.open = some[c] = true;
        }
        if (!p.open) return;
        o.allele.reserve(static_cast<size_t>(K));
        for (int a = 0; a < K; ++a) {
            Allele& y = o.allele.emplace_back();
            y.allele = p.allele(a);
            y.intron = p.s.intron[static_cast<size_t>(y.allele)];
            appearance(p, y);
        }
        const Voices voice = voices(o.allele);
        // chance that a change of one of the pair makes c, and the kind of that change for the nearer one
        const auto how = [&](const Pair& g, int c) { return made_from(p, g, c); };
        const auto of_kind = [&](const Pair& g, int c) { return kind_of(p, far(g.a, c) >= far(g.b, c) ? g.a : g.b, p.allele(c)); };
        const size_t T = x.of_tumour, N = x.seen - T;
        struct Way {
            size_t pair;
            int level, context;
            double w, alone, both;
        };
        std::vector<Way> ways;
        std::vector<double> others(x.seen);
        // How well allele c explains what the pairs without it do not, by its share: in the tumour alone, in the normal alone, in
        // both. One record for every kind of change that may make it
        const auto further = [&](int c, const std::vector<Pair>& pairs, const Given& z, std::vector<Further>& to) {
            struct Told {
                Further u{};
                double fit[4][kShares];
                double top = kNone, top_n = kNone;
            };
            LeakGrid grid;
            std::vector<Told> told;
            ways.clear();
            for (size_t s = 0; s < x.seen; ++s) others[s] = x.agrees(c, s) ? 0 : n[s];
            for (size_t i = 0; i < pairs.size(); ++i) {
                const Pair& g = pairs[i];
                if (g.a == c || g.b == c) continue;
                const int context = of_kind(g, c);
                const double prior = g.prior + g.more + how(g, c);
                for (int k = 0; k < kNodes; ++k) {  // the pair without the molecules that agree with c
                    const double *A = x.of(k, g.a), *B = beside(x, k, g), *rest = &z.rest[static_cast<size_t>(k) * x.seen];
                    double t[kTumourShares] = {}, m[kNormalShares] = {};
                    const int H = many(g, 0), J = g.one || p.lost > 0 ? many(g, 1) : kLeans;
                    mix(others.data(), A, B, rest, z.keep[0], T, shares(g, 0), H, t);
                    mix(others.data() + T, A + T, B + T, rest + T, z.keep[1], N, shares(g, 1), J, m);
                    const double most_t = *std::max_element(t, t + H), most_n = *std::max_element(m, m + J);
                    Way y{i, k, context, std::log(weight_at(x.group, k)) + prior, 0, 0};
                    y.alone = y.w + g.n_best[k] + std::log(g.n_all[k]) + most_t;
                    y.both = y.w + most_n + std::max(most_t, g.t_best[k]);
                    ways.push_back(y);
                }
            }
            // From the most promising on. One is left out if even at its best it is e^10 times worse than what has been found
            std::stable_sort(ways.begin(), ways.end(), [&](const Way& a, const Way& b) { return a.both + log_rate[2][a.context] > b.both + log_rate[2][b.context]; });
            double found_alone = kNone, found_both = kNone;
            for (const Way& y : ways) {
                constexpr double kFar = 10;
                const bool tumour = x.showing[0][c] >= 1.5 && y.alone + log_rate[0][y.context] > found_alone - kFar, normal = y.both + log_rate[2][y.context] > found_both - kFar;
                if (!tumour && !normal) continue;
                const Pair& g = pairs[y.pair];
                auto of = std::find_if(told.begin(), told.end(), [&](const Told& t) { return t.u.context == y.context; });
                if (of == told.end()) {
                    of = told.insert(told.end(), Told{});
                    of->u.c = c;
                    of->u.old = x.showing[1][c] >= .5;
                    of->u.a = g.a;
                    of->u.b = g.b;
                    of->u.context = y.context;
                    of->u.level = level_at(x.group, y.level);
                    of->u.prior = g.prior + how(g, c);
                    for (auto& f : of->fit) std::fill(f, f + kShares, kNone);
                }
                const double *A = x.of(y.level, g.a), *B = beside(x, y.level, g), *C = x.of(y.level, c), *rest = &z.rest[static_cast<size_t>(y.level) * x.seen];
                const int H = many(g, 0), J = many(g, 1);
                double m[kNormalShares * kFine] = {}, best_t[kFine], by_t[kFine][kTumourShares], by_n[kNormalShares];
                const auto add = [](double* to, int f, double fit) {
                    static const double part = std::log(1.0 + kFine - kShares);
                    double& y = to[f < kShares ? f : 0];
                    y = log_sum(y, f > 0 && f < kShares ? fit : fit - part);
                };
                // how well the tumour shows it, by its share: over `copies`, if only one of so many has it
                const auto in_tumour = [&](double copies) {
                    double share[kFine], t[kTumourShares * kFine] = {};
                    for (int f = 0; f < kFine; ++f) share[f] = fine_share(f) / copies;
                    mix_further(n, A, B, C, rest, z.keep[0], T, shares(g, 0), H, share, t);
                    for (int f = 0; f < kFine; ++f) {
                        for (int u = 0; u < H; ++u) by_t[f][u] = t[u * kFine + f];
                        best_t[f] = top_out(by_t[f], H);
                    }
                };
                NormalCurve curve;
                const auto normal_like = [&](const double* on, double* out) {
                    mix_further(n + T, A + T, B + T, C + T, rest + T, z.keep[1], N, shares(g, 1), J, on, out);
                };
                if (tumour && leak > 0) {
                    if (!grid.ready) grid.set(x.showing[1][c], x.all[1], leak, p.stack, hints.leak_spread);
                    curve.set(grid.share, J, normal_like);
                }
                const auto alone = [&](double copies, double* to_fit, bool allow_leak) {
                    double leaked[kNormalShares * kFine];
                    const bool do_leak = allow_leak && leak > 0;
                    if (do_leak) curve.apply(copies == 1 ? grid.one : grid.stacked, J, leaked, normal_like);
                    for (int f = 0; f < kFine; ++f) {
                        const double* of_normal = g.n[y.level];
                        double best = g.n_best[y.level];
                        if (do_leak) {  // the normal has a little of it, too (somatic only, not tumor-only artifacts)
                            for (int j = 0; j < J; ++j) by_n[j] = leaked[j * kFine + f];
                            best = top_out(by_n, J);
                            of_normal = by_n;
                        }
                        const double fit = y.w + best + best_t[f] + std::log(std::max(1e-300, joint(p, g, of_normal, by_t[f]))), r = fit - std::log(fine_share(f));
                        add(to_fit, f, fit);
                        found_alone = std::max(found_alone, fit + log_rate[0][y.context]);
                        if (to_fit == of->fit[kFitOf[0]] && r > of->top) {
                            of->top = r;
                            of->u.a = g.a;
                            of->u.b = g.b;
                            of->u.share = fine_share(f) / copies;
                            of->u.level = level_at(x.group, y.level);
                            of->u.prior = g.prior + how(g, c);
                        }
                    }
                };
                // With one copy and zero TiN leakage, the two fits start alike and
                // receive identical terms in the same order; otherwise fit[0] (tumor-only
                // artifact) must stay un-leaked while fit[kFitOf[0]] (somatic) gets leakage.
                if (tumour) {
                    in_tumour(p.stack);
                    alone(p.stack, of->fit[kFitOf[0]], true);
                }
                if (!tumour || p.stack != 1 || leak > 0) {
                    if (!tumour || p.stack != 1) in_tumour(1);
                    if (tumour) alone(1, of->fit[0], false);
                }
                if (!normal) continue;
                double share[kFine];
                for (int f = 0; f < kFine; ++f) share[f] = fine_share(f);
                mix_further(n + T, A + T, B + T, C + T, rest + T, z.keep[1], N, shares(g, 1), J, share, m);
                for (int f = 0; f < kFine; ++f) {
                    for (int j = 0; j < J; ++j) by_n[j] = m[j * kFine + f];
                    const double best_n = top_out(by_n, J);
                    if (x.showing[1][c] >= 1.5) {
                        const double fit_n = y.w + best_n + g.t_best[y.level] + std::log(std::max(1e-300, joint(p, g, by_n, g.t[y.level])));
                        add(of->fit[1], f, fit_n);
                        if (fit_n > of->top_n) {
                            of->top_n = fit_n;
                            of->u.also = also_errs(p, g, c, by_n, g.t[y.level]);
                        }
                    }
                    double fit = kNone;
                    if (f < kShares) {
                        // Allow modest symmetric tumor/normal share shift (copy-number / library efficiency) in kBoth.
                        const int lo_t = std::max(0, f - 2), hi_t = std::min(kShares - 1, f + 2);
                        double wsum = 0;
                        for (int ft = lo_t; ft <= hi_t; ++ft) wsum += std::exp(-std::abs(ft - f) * kLogStep / kStep);
                        const double log_wsum = std::log(wsum);
                        for (int ft = lo_t; ft <= hi_t; ++ft) {
                            const double lw = -std::abs(ft - f) * kLogStep / kStep - log_wsum;
                            const double val = lw + y.w + best_n + best_t[ft] + std::log(std::max(1e-300, joint(p, g, by_n, by_t[ft])));
                            fit = log_sum(fit, val);
                        }
                    } else {
                        fit = y.w + best_n + best_t[f] + std::log(std::max(1e-300, joint(p, g, by_n, by_t[f])));
                    }
                    add(of->fit[2], f, fit);
                    found_both = std::max(found_both, fit + log_rate[2][y.context]);
                }
            }
            for (Told& t : told) {
                if (p.stack == 1 && !(leak > 0)) std::copy_n(t.fit[kFitOf[0]], kShares, t.fit[0]);
                for (auto& f : t.fit)
                    for (double& y : f) y = std::max(FitRows::lowest, y - v.born);
                t.u.fit.assign(t.fit);
                to.push_back(std::move(t.u));
            }
        };
        // What may stand in one slot, all other further alleles given. but: the one of them whose slot it is, or none: one more
        // beside them all
        const auto slot_of = [&](int but) {
            Slot s;
            s.own = but < 0 ? -1 : o.fixed[static_cast<size_t>(but)].c;
            Given z = x.nothing;
            bool taken[kMost] = {};
            Weighed own;
            const bool any = beside_given(p, x, o.fixed, but, taken, z, own);
            const Weighed& w = any ? own : v;
            for (int c = 0; c < K; ++c)
                if (some[c] && !taken[c]) further(c, w.pairs, z, s.further);
            for (size_t i = 0; i < w.pairs.size(); ++i) {
                double y = kNone;
                for (int k = 0; k < kNodes; ++k) y = log_sum(y, w.w[i * kNodes + static_cast<size_t>(k)]);
                const Pair& g = w.pairs[i];
                if (y - std::min(0.0, g.prior) > w.born - 40) s.born.push_back({g.a, g.b, std::max(-1e6, y - v.born), g.prior});
            }
            return s;
        };
        const auto likeliest = [&](const Slot& s) {  // the allele that best fills a slot, if any is likelier than none
            Fixed y{-1, 0, 0};
            double top = kNone;
            for (const Born& b : s.born) top = std::max(top, b.fit + voice.gain[b.a] + (b.b != b.a ? voice.gain[b.b] : 0));
            for (const Further& u : s.further)
                if (p.allele(u.c))
                    for (int q = 0; q < kParts; ++q)
                        for (int f = 0; f < kShares; ++f)
                            if (const double w = worth(u, q, f, voice); w > top) {
                                top = w;
                                y = {u.c, q, f};
                            }
            return y;
        };
        o.slots.push_back(slot_of(-1));
        while (static_cast<int>(o.fixed.size()) + 1 < K) {
            const Fixed y = likeliest(o.slots.back());
            if (y.c < 0) break;
            o.slots.back().own = y.c;
            o.fixed.push_back(y);
            o.slots.push_back(slot_of(-1));
        }
        // with the later ones known, is each of the earlier still what it was taken for?
        for (int turn = 0; turn < 4 && o.fixed.size() > 1; ++turn) {
            bool same = true;
            for (size_t i = 0; i < o.fixed.size(); ++i) {
                Slot s = slot_of(static_cast<int>(i));
                const Fixed y = likeliest(s), before = o.fixed[i];
                if (y.c < 0) {
                    o.fixed.erase(o.fixed.begin() + static_cast<std::ptrdiff_t>(i));
                    o.slots.erase(o.slots.begin() + static_cast<std::ptrdiff_t>(i));
                    same = false;
                    break;
                }
                o.fixed[i] = y;
                s.own = y.c;
                o.slots[i] = std::move(s);
                same &= y.c == before.c && y.part == before.part && y.share == before.share;
            }
            if (same) break;
            o.slots.back() = slot_of(-1);
        }
    }
    void find_events() {
        take_logs();
        kept.clear();  // no previous set of alleles is used by find()
        kept.resize(places.size());
        const int64_t n = static_cast<int64_t>(places.size());
        NOISE_OMP(omp parallel num_threads(threads)) {
            Sight x;
            NOISE_OMP(omp for schedule(dynamic, 64))
            for (int64_t i = 0; i < n; ++i) {
                Kept& k = kept[static_cast<size_t>(i)];
                k.place = static_cast<size_t>(i);
                find(places[k.place], x, k);
                places[k.place].given = k.fixed;
            }
        }
        std::erase_if(kept, [](const Kept& k) {
            return k.slots.empty() || (k.slots.size() == 1 && k.slots[0].further.empty());
        });
    }

    // ---- how molecules look
    // Those of an allele are drawn from the molecules at the stretch with a preference for some levels: `real` as sound
    // inherited gaps have it on every axis; those of an artifact of some sort as learned from artifacts, on its own axis
    // only. Stutter comes from good molecules as from bad ones, so its molecules look like the others at the stretch, or
    // nearly always
    double real[kAllLevels], bad[kAllLevels], usual_looks[2][kAllLevels] = {}, usual_ends[2][kLevels[kEnd]] = {},
                                              sort_of[kRoles][kSorts];
    std::vector<size_t> known;               // places with one inherited gap and no further allele
    static constexpr double kContrast = 30;  // before anything is learned: the worst looks are this much likelier among
                                             // an artifact's molecules than the best
    struct Drawn {
        const uint16_t* n;
        double share[kAllLevels] = {};
        bool any = false;
    };
    Drawn draw(const Place& p, const Marks& m, int library) const {
        Drawn t;
        t.n = m.n[library];
        for (const Marks& o : p.s.marks)
            if (&o != &m)
                for (int j = 0; j < kAllLevels; ++j) t.share[j] += o.n[library][j];
        // reads of these lengths: how near to an end they lie by chance, against the others
        double ends[kLevels[kEnd]], own = 0, others = kPrior;
        for (int j = 0; j < kLevels[kEnd]; ++j) {
            ends[j] = kPrior * usual_ends[library][j];
            for (const Marks& o : p.s.marks)
                if (&o != &m) ends[j] += o.ends[library][j], others += o.ends[library][j];
            own += m.ends[library][j];
        }
        for (int x = 0; x < kLooks; ++x) {
            const int f = first_level(x), e = f + kLevels[x];
            double n = kPrior;
            for (int j = f; j < e; ++j) {
                n += t.share[j];
                t.any |= t.n[j] > 0;
            }
            for (int j = f; j < e; ++j) t.share[j] = (t.share[j] + kPrior * usual_looks[library][j]) / n;
            if (x != kEnd || !(own > 0)) continue;
            double all = 0;
            for (int j = 0; j < kLevels[kEnd]; ++j)
                all += t.share[f + j] *= (m.ends[library][j] / own + 1e-3) / (ends[j] / others + 1e-3);
            for (int j = f; j < e; ++j) t.share[j] /= all;
        }
        return t;
    }
    static double chosen(const Drawn& t, int x, const double* weight) {
        double all = 0, y = 0, n = 0;
        for (int j = first_level(x); j < first_level(x) + kLevels[x]; ++j) {
            all += t.share[j] * weight[j];
            if (t.n[j]) {
                y += t.n[j] * std::log(weight[j]);
                n += t.n[j];
            }
        }
        return y - n * std::log(all);
    }
    // log of how much better each sort of looks explains the molecules of an allele than those of sound inherited gaps
    // do; the last one: how much better molecules like the others at the stretch do, where all of them may be bad
    void look_at(const Place& p, Allele& y) const {
        for (auto& o : y.looks) std::fill(o, o + kSorts, 0.f);
        y.stack = static_cast<float>(p.stack);
        const Marks* m =
            y.allele ? p.marks_of(y.allele) : nullptr;  // the reference's allele is what the others are compared with
        if (!m) return;
        for (int l = 0; l < 2; ++l) {
            const Drawn t = draw(p, *m, l);
            if (!t.any) continue;
            double like_others = 0;
            for (int x = 0; x < kLooks; ++x) {
                const double as_real = chosen(t, x, real);
                if (x < kStrand) {
                    y.looks[l][x] = static_cast<float>(chosen(t, x, bad) - as_real);
                    like_others -= as_real;
                    continue;
                }
                double w[kAllLevels];  // of the strands and of the orders of the mates either may be the bad one
                const int j = first_level(x);
                w[j] = 1;
                w[j + 1] = 1 / kContrast;
                const double one = chosen(t, x, w);
                w[j] = 1 / kContrast;
                w[j + 1] = 1;
                y.looks[l][x] = static_cast<float>(log_sum(one, chosen(t, x, w)) - std::log(2.0) - as_real);
            }
            y.looks[l][kGood] = 0;
            y.own[l] = static_cast<float>(std::accumulate(t.n, t.n + kLevels[0], 0.0));
            y.room[l] = static_cast<float>(std::max(1.0, p.molecules[l] / std::max(1.f, y.own[l])));
            y.looks[l][kLike] = static_cast<float>(like_others);
        }
    }
    // before anything is learned: sound, or like the others at the stretch, or bad in one of the ways. Alleles that are
    // there look bad as rarely as inherited ones do in samples of six kinds. The tumour's own bad-looking errors look
    // bad by name; its others are as common as the normal's
    static double usual_sort(int role, int sort) {
        constexpr double there[kSorts] = {.03, .003, .004, .015, .001, .003, .015, .001, .29, .638};
        constexpr double sound[kRoles] = {0, 0, 0, .4, .4, 0}, like[kRoles] = {0, .9, 0, .1, .1, 0};
        if (role == kInherited || role == kSomatic) return there[sort];
        return sort == kGood   ? sound[role]
               : sort == kLike ? like[role]
                               : (1 - sound[role] - like[role]) / static_cast<int>(kLooks);
    }
    void start_looks() {
        for (int x = 0; x < kLooks; ++x)
            for (int j = 0; j < kLevels[x]; ++j) {
                real[first_level(x) + j] = 1;
                bad[first_level(x) + j] = std::pow(kContrast, -static_cast<double>(j) / (kLevels[x] - 1));
            }
        for (int r = 0; r < kRoles; ++r)
            for (int s = 0; s < kSorts; ++s) sort_of[r][s] = usual_sort(r, s);
        for (const Place& p : places)
            for (const Marks& m : p.s.marks)
                for (int l = 0; l < 2; ++l) {
                    for (int j = 0; j < kAllLevels; ++j) usual_looks[l][j] += m.n[l][j];
                    for (int j = 0; j < kLevels[kEnd]; ++j) usual_ends[l][j] += m.ends[l][j];
                }
        for (auto& u : usual_looks)
            for (int x = 0; x < kLooks; ++x) {
                double* v = &u[first_level(x)];
                const double n = 1 + std::accumulate(v, v + kLevels[x], 0.0);
                for (int j = 0; j < kLevels[x]; ++j) v[j] = (v[j] + 1.0 / kLevels[x]) / n;
            }
        for (auto& u : usual_ends) {
            const double n = 1 + std::accumulate(u, u + kLevels[kEnd], 0.0);
            for (double& v : u) v = (v + 1.0 / kLevels[kEnd]) / n;
        }
    }
    void know() {
        std::vector<char> open(places.size(), 0);
        for (const Kept& k : kept) open[k.place] = 1;
        known.clear();
        for (size_t i = 0; i < places.size(); ++i) {
            const Place& p = places[i];
            if (!open[i] && p.even && !p.s.marks.empty() && p.inherited[0] != p.inherited[1] && (!p.inherited[0] || !p.inherited[1])) known.push_back(i);
        }
    }
    // log of how likely molecules look like this in a role, in either library or both, against sound ones; and the parts of
    // the ways in which they may
    static double mixed(const double* weight, const float* a, const float* b, double* parts) {
        double top = kNone, x[kSorts], s = 0;
        for (int i = 0; i < kSorts; ++i) top = std::max(top, x[i] = std::log(std::max(1e-300, weight[i])) + (a ? a[i] : 0.0) + (b ? b[i] : 0.0));
        for (double& y : x) s += y = std::exp(y - top);
        if (parts)
            for (int i = 0; i < kSorts; ++i) parts[i] = x[i] / s;
        return top + std::log(s);
    }
    // Spliced molecules, for every position: long deletions with the ends of an intron, less those that have them by chance.
    // Where an allele has such ends, that adds to how often errors make it
    double spliced = 0;
    static double by_chance(int ways) { return 1 - std::pow(1 - 2.0 / 256, ways); }
    void count_introns() {
        for (int w = 1; w <= kWays; ++w) spliced += static_cast<double>(totals.cut[1][w]) - static_cast<double>(totals.cut[0][w]) * by_chance(w) / (1 - by_chance(w));
        spliced = std::max(0.0, spliced) / positions;
    }
    // An event on some share of the molecules made only so many of those that show its allele. The others are stutter, and what
    // they look like speaks for nothing: as if all looked alike, each is the event's with a chance that follows from its share
    static double its_own(const Allele& y, int l, double share) { return std::min(1.0, share * static_cast<double>(y.room[l])); }
    static void by_share(const Allele& y, int first, int last, double whole, double none, double copies, double* out) {
        const double n = static_cast<double>(first ? 0.f : y.own[0]) + static_cast<double>(last ? y.own[1] : 0.f), more = n > 0 ? std::exp((whole - none) / n) - 1 : 0;
        for (int f = 0; f < kShares; ++f) out[f] = none;
        for (int l = first; l <= last; ++l) {
            const double w = static_cast<double>(y.own[l]), room = static_cast<double>(y.room[l]) / copies;
            for (int f = 0; f < kShares; ++f) out[f] += w * noise::quick_log(1 + std::min(1.0, kShare[f] * room) * more);
        }
    }
    // Which role the appearance of the molecules favours, before
    // learning rates and shares anew. This changes at see(), not during
    // learning of those rates. The splice term below does change.
    void appearance(const Place& p, Allele& y) const {
        look_at(p, y);
        if (!y.allele) return;
        double unmarked[kSorts] = {};
        const double sound = sort_of[kAlone][kGood] + sort_of[kAlone][kLike];
        for (int s : {kGood, kLike}) unmarked[s] = sort_of[kAlone][s] / sound;
        const float *t = y.looks[0], *n = y.looks[1];
        y.few_t = mixed(sort_of[kStutter], t, nullptr, nullptr);
        y.few_n = mixed(sort_of[kStutter], nullptr, n, nullptr);
        y.stutter = y.few_t + y.few_n;
        y.gain = mixed(sort_of[kInherited], t, nullptr, nullptr) + mixed(sort_of[kInherited], nullptr, n, nullptr) - y.stutter;
        y.whole[0] = mixed(sort_of[kSomatic], t, nullptr, nullptr);
        y.whole[1] = mixed(sort_of[kAlone], nullptr, n, nullptr);
        y.whole[2] = mixed(sort_of[kBoth], t, n, nullptr);
        y.whole[3] = mixed(sort_of[kSlip], t, nullptr, nullptr);
        y.whole[4] = mixed(unmarked, t, nullptr, nullptr);
    }
    Voices voices(const std::vector<Allele>& v) const {
        Voices o;
        const double fewer = std::log(sort_of[kAlone][kGood] + sort_of[kAlone][kLike]);
        for (size_t c = 0; c < v.size(); ++c) {
            const Allele& y = v[c];
            auto& a = o.part[c];
            if (!y.allele) {
                o.gain[c] = o.stutter[c] = 0;
                std::fill(&a[0][0], &a[0][0] + kParts * kShares, 0.0);
                std::fill(a[4], a[4] + kShares, fewer);
                continue;
            }
            const double few_t = y.few_t, few_n = y.few_n;
            o.stutter[c] = y.stutter;
            o.gain[c] = y.gain;
            by_share(y, 0, 0, y.whole[0], few_t, static_cast<double>(y.stack), a[0]);
            by_share(y, 1, 1, y.whole[1], few_n, 1, a[1]);
            by_share(y, 0, 1, y.whole[2], few_t + few_n, 1, a[2]);
            by_share(y, 0, 0, y.whole[3], few_t, 1, a[3]);
            by_share(y, 0, 0, y.whole[4], few_t, 1, a[4]);
            const double* const rate[kParts] = {nullptr, alone, both, slip, alone};
            for (int q = 0; q < kParts; ++q) {
                const double other = (q == 1 ? few_t : q == 2 ? 0 : few_n) - o.stutter[c] + (q == 4 ? fewer : 0) + (q && y.intron ? std::log1p(spliced / (rate[q][kPlain] * by_chance(y.intron))) : 0);
                for (double& x : a[q]) x += other;
            }
        }
        return o;
    }
    void see() {
        const int64_t n = static_cast<int64_t>(kept.size());
        NOISE_OMP(omp parallel for schedule(static) num_threads(threads))
        for (int64_t i = 0; i < n; ++i)
            for (Allele& y : kept[static_cast<size_t>(i)].allele) appearance(places[kept[static_cast<size_t>(i)].place], y);
    }
    struct LookSums {
        double seen[2][kAllLevels] = {}, due[2][kAllLevels] = {}, sort[kRoles][kSorts] = {};  // of sound inherited gaps, and of artifacts bad in one way
        LookSums& operator+=(const LookSums& o) {
            for (int l = 0; l < 2; ++l)
                for (int j = 0; j < kAllLevels; ++j) {
                    seen[l][j] += o.seen[l][j];
                    due[l][j] += o.due[l][j];
                }
            for (int r = 0; r < kRoles; ++r)
                for (int s = 0; s < kSorts; ++s) sort[r][s] += o.sort[r][s];
            return *this;
        }
    };
    void learn_looks() {
        const auto teach = [&](const Place& p, const Marks& m, const Allele& y, int role, double sure, bool tumour, bool normal, LookSums& t) {
            if (sure < 1e-4) return;
            double part[kSorts];
            mixed(sort_of[role], tumour ? y.looks[0] : nullptr, normal ? y.looks[1] : nullptr, part);
            for (int s = 0; s < kSorts; ++s) t.sort[role][s] += sure * part[s];
            if (role == kStutter) return;
            for (int l = !tumour; l < 1 + normal; ++l) {
                const Drawn d = draw(p, m, l);
                for (int x = 0; x < kStrand; ++x) {
                    const bool sound = role == kInherited;
                    const double weight = sure * part[sound ? kGood : x], *w = sound ? real : bad;
                    if (!sound && weight <= 1e-5) continue;
                    double all = 0, n = 0;
                    const int f = first_level(x), e = f + kLevels[x];
                    for (int j = f; j < e; ++j) {
                        all += d.share[j] * w[j];
                        n += d.n[j];
                    }
                    for (int j = f; j < e; ++j) {
                        t.seen[!sound][j] += weight * d.n[j];
                        t.due[!sound][j] += weight * n * d.share[j] / all;
                    }
                }
            }
        };
        const auto teach_looks = [&](const Place& p, const Marks& m, const Allele& y, int role, double sure, LookSums& t) {
            if (role == kInherited || role == kStutter) {
                if (y.own[0] > 0) teach(p, m, y, role, sure, true, false, t);
                if (y.own[1] > 0) teach(p, m, y, role, sure, false, true, t);
            } else {
                teach(p, m, y, role, sure, role != kAlone, role != kSlip, t);
            }
        };
        LookSums t = block_sum(static_cast<int64_t>(known.size()), threads, LookSums{}, [&](int64_t lo, int64_t hi, LookSums& o) {
            for (int64_t i = lo; i < hi; ++i) {
                const Place& p = places[known[static_cast<size_t>(i)]];
                Allele y;
                y.allele = p.inherited[0] ? p.inherited[0] : p.inherited[1];
                if (const Marks* m = p.marks_of(y.allele)) {
                    look_at(p, y);
                    teach_looks(p, *m, y, kInherited, 1, o);
                }
            }
        });
        t += block_sum(static_cast<int64_t>(kept.size()), threads, LookSums{}, [&](int64_t lo, int64_t hi, LookSums& o) {
            for (int64_t i = lo; i < hi; ++i) {
                const Kept& k = kept[static_cast<size_t>(i)];
                const Place& p = places[k.place];
                for (const Allele& y : k.allele)
                    if (const Marks* m = y.allele ? p.marks_of(y.allele) : nullptr)
                        for (int role = 0; role < kRoles; ++role)
                            if (role != kSomatic) teach_looks(p, *m, y, role, static_cast<double>(y.made[role]), o);
            }
        });
        for (int r = 0; r < kRoles; ++r) {
            const double s = std::accumulate(t.sort[r], t.sort[r] + kSorts, 0.0), b = 1 - sort_of[kAlone][kGood] - sort_of[kAlone][kLike];
            for (int i = 0; i < kSorts; ++i) sort_of[r][i] = (t.sort[r][i] + kPrior * (r == kSlip && i < kLooks ? sort_of[kAlone][i] / b : usual_sort(r, i))) / (s + kPrior);
        }
        std::copy(sort_of[kInherited], sort_of[kInherited] + kSorts, sort_of[kSomatic]);
        for (int x = 0; x < kStrand; ++x)
            for (int j = 0; j < kLevels[x]; ++j) {
                const int i = first_level(x) + j;
                real[i] = (t.seen[0][i] + kPrior) / (t.due[0][i] + kPrior);
                bad[i] = (t.seen[1][i] + kPrior * std::pow(kContrast, -static_cast<double>(j) / (kLevels[x] - 1))) / (t.due[1][i] + kPrior);
                if (j) bad[i] = std::min(bad[i], bad[i - 1] * std::pow(kContrast, -1.0 / (kLevels[x] - 1)));  // what does not shun good molecules is no artifact
            }
    }

    // ---- how often there are further alleles
    // somatic ones for every inherited one: as many as among the single bases, before the gaps have a say. Whatever
    // makes variants makes about as many gaps for every changed base in a tumour as in a family
    double expected() const { return std::clamp(hints.rate / hints.inherited, 1e-9, .3); }
    // How many events there are for every inherited change, where n were seen and `at` inherited ones are due. A sample
    // may be far from what is usual: that number's logarithm has a logistic law around it, so one sample in eleven has
    // ten times as many or more, one in a hundred a hundred times. The likeliest number
    static double per_inherited(double n, double at, double usual) {
        const double c = n - 1 - at * usual, root = std::sqrt(c * c + 4 * at * (n + 1) * usual);
        return c > 0 ? (c + root) / (2 * at) : 2 * (n + 1) * usual / (root - c);
    }
    // The same where only some events could have been told, those at certain shares, and how many of all have such
    // shares is known as if from `of` events of which `at_those` had them. The likeliest number: more or less is told
    // by n and by what is usual until both agree
    static double per_inherited(double n, double at, double usual, double at_those, double of) {
        double low = -40, high = 40;
        for (int i = 0; i < 60; ++i) {
            const double x = .5 * (low + high), z = at * usual * std::exp(x);
            (std::tanh(-.5 * x) + (n * of - at_those * z) / (of + z) > 0 ? low : high) = x;
        }
        return usual * std::exp(.5 * (low + high));
    }
    // Events as often as some times the inherited changes of the context: in repeats all contexts together. usual: how
    // many times, or 0: as many as the normal's library alone has. told: share of such events that can be told from
    // others
    void in_proportion(const double* seen, double* out, double usual, double told_plain = 1,
                       double told_repeats = 1) const {
        double e = 0, m = 0, as = 0;
        for (int c = 0; c < kPlain; ++c) {
            e += seen[c];
            m += places_of[c] * born(c);
            as += places_of[c] * alone[c];
        }
        const auto rate = [&](double n, double at, double other, double told) {
            return usual > 0 ? per_inherited(n, told * at, usual)
                             : (n + kPrior) / (at + kPrior * at / std::max(1e-9, other));
        };
        const double r = rate(e, m, as, told_repeats);
        for (int c = 0; c < kPlain; ++c) out[c] = std::min(.4, r * born(c));
        out[kPlain] = std::min(
            .4, rate(seen[kPlain], places_of[kPlain] * born(kPlain), places_of[kPlain] * alone[kPlain], told_plain) *
                    born(kPlain));
    }
    // What teaches how common somatic lengths are. Many a candidate is about as likely an error or an inherited length
    // that the normal missed: where the rate rises with their number they vouch for each other, and all are called. So
    // only those count that would be called were they the tumour's only one, and its library no worse than the
    // normal's. Whether a real one can show that depends on how many molecules both libraries have there and on its
    // share: at every place that is asked for every share, and what was counted is held against the places where it
    // could be
    double due[2] = {1, 1};                // inherited changes away from repeats and in them
    double tells[2][kShares] = {};         // share of the places, by share of the event
    double normal_shows[2][kShares] = {};  // the same for an event of both libraries: where the normal shows it
    double slips[2][kContexts] = {};       // usual chance of a change by one unit, or of a gap, at a level of one
    // rate if the tumour had one such event; in a small part of the genome, if it had as many as tumours that are rich
    // in them: one in so many positions
    static constexpr double kEnough = 1e5;
    double only_one(int c) const { return born(c) / due[c != kPlain] * std::min(1.0, positions / kEnough); }
    // The probabilities in the depth model change once per round, not once
    // per stretch. Cache the logarithms, keeping the original order of all
    // products and sums (including the two alternatives for a lost copy).
    struct Share {
        double yes, no;
        Share() = default;
        explicit Share(double x) : yes(std::log(std::max(1e-9, x))), no(std::log1p(-std::min(1 - 1e-9, x))) {}
        double operator()(double k, double n) const { return k * yes + (n - k) * no; }
    };
    struct Context {
        double error;
        Share missing, normal[kLeans], both[kShares], tumour_error[kNodes], normal_error[kNodes];
    };
    struct DepthLaw {
        Share tumour[kCopyRatios], together[kShares];
        std::vector<Context> context;
    };
    DepthLaw depth_law() const {
        DepthLaw d;
        d.context.resize(kContexts);
        for (int h = 0; h < kCopyRatios; ++h) d.tumour[h] = Share(share_at(tumour_share(kLeans / 2, h)));
        for (int g = 0; g < kShares; ++g) d.together[g] = Share(kShare[g]);
        for (int c = 0; c < kContexts; ++c) {
            Context& x = d.context[static_cast<size_t>(c)];
            x.error = std::min(.5, slips[1][c]);
            x.missing = Share(x.error);
            const auto either = [&](double y) { return Share(x.error + (1 - x.error) * y); };
            for (int y = 0; y < kLeans; ++y) x.normal[y] = either(share_at(normal_share(y)));
            for (int g = 0; g < kShares; ++g) x.both[g] = either(kShare[g]);
            for (int l = 0; l < kNodes; ++l) {
                const double level = level_at(group_of(c), l);
                x.tumour_error[l] = Share(std::min(.5, slips[0][c] * level));
                x.normal_error[l] = Share(std::min(.5, x.error * level));
            }
        }
        return d;
    }
    uint32_t telling_at(const DepthLaw& d, const Place& p, int c) const {
        uint32_t out = 0;
        const double t = p.molecules[0], n = p.molecules[1], leak = leak_at(p);
        if (p.lost > 0 || t <= 0) return out;
        const Context& x = d.context[static_cast<size_t>(c)];
        const int group = group_of(c);
        for (int f = 0; f < kShares; ++f) {
            // At the share due, compare the allele with other explanations of these molecules.
            const double share = kShare[f] / p.stack, k = share * t,
                         shown = x.error + (1 - x.error) * leak * share, j = shown * n,
                         t_best = Share(share)(k, t), n_best = Share(shown)(j, n), best = t_best + n_best;
            double seen = 0, missed = 0, slipped = 0, in_both = 0;
            for (int h = 0; h < kCopyRatios; ++h) seen += copies[h] * std::exp(d.tumour[h](k, t) - t_best);
            for (const int s : {sort_at(p, -1), sort_at(p, 1)})
                for (int y = 0; y < kLeans; ++y) missed += .5 * lean[s][y] * std::exp(x.normal[y](j, n) - n_best);
            missed *= std::exp(p.by_neighbours(leak * share * n));
            for (int g = 0; g < kShares; ++g) in_both += beta[g] * std::exp(d.together[g](k, t) + x.both[g](j, n) - best);
            for (int l = 0; l < kNodes; ++l)
                slipped += weight_at(group, l) * std::exp(x.tumour_error[l](k, t) + x.normal_error[l](j, n) - best);
            const double others = het[c] * missed * seen + both[c] * in_both +
                                  alone[c] * (psi_t[f] + psi[f]) * std::exp(x.missing(j, n) - n_best) + slipped;
            if (only_one(c) * phi[f] > others) out |= 1u << f;
        }
        return out;
    }
    void ask_places() {
        due[0] = std::max(1e-9, places_of[kPlain] * born(kPlain));
        due[1] = 1e-9;
        for (int c = 0; c < kPlain; ++c) due[1] += places_of[c] * born(c);
        for (int l = 0; l < 2; ++l) {
            for (int c = 0; c < kPlain; ++c) {
                double all = 1e-9, up = 0, down = 0;
                for (int q = 0; q < kQualities; ++q) {
                    const int64_t* v = &totals.step[Totals::cell(l, q, c, 0)];
                    const double m = static_cast<double>(std::accumulate(v, v + kSteps, int64_t{0})) + 1e-3;
                    all += m;
                    down += m * steps(l, c, q)[kSame - 1];
                    up += m * steps(l, c, q)[kSame + 1];
                }
                slips[l][c] = std::max(1e-12, std::max(up, down) / all);
            }
            slips[l][kPlain] = std::max(1e-12, lone_rate(l, 1));
        }
        constexpr size_t kAsked = 20000;  // places
        const size_t skip = places.size() / kAsked + 1;
        struct Sum {
            double at[2][kShares] = {}, old[2][kShares] = {}, all[2] = {0, 0};
            Sum& operator+=(const Sum& o) {
                for (int g = 0; g < 2; ++g) {
                    all[g] += o.all[g];
                    for (int f = 0; f < kShares; ++f) at[g][f] += o.at[g][f], old[g][f] += o.old[g][f];
                }
                return *this;
            }
        };
        const DepthLaw law = depth_law();
        const size_t sampled = places.size() / skip;
        std::vector<std::array<uint32_t, 2>> told(sampled);
        const Sum s = block_sum(static_cast<int64_t>(sampled), threads, Sum{}, [&](int64_t lo, int64_t hi, Sum& o) {
            for (int64_t i = lo; i < hi; ++i) {
                const Place& p = places[static_cast<size_t>(i) * skip];
                double shown[kShares];  // by its normal: two molecules, or one of its and two of the tumour's
                for (int f = 0; f < kShares; ++f) {
                    const double miss = std::log1p(-kShare[f]), odds = kShare[f] / (1 - kShare[f]),
                                 none[2] = {std::exp(p.molecules[0] * miss), std::exp(p.molecules[1] * miss)};
                    shown[f] =
                        1 - none[1] - p.molecules[1] * odds * none[1] * none[0] * (1 + p.molecules[0] * odds);
                }
                for (int g = 0; g < 2; ++g) {
                    if (g && p.context == kPlain) continue;
                    const uint32_t can = telling_at(law, p, g ? p.context : kPlain);
                    told[static_cast<size_t>(i)][static_cast<size_t>(g)] = can;
                    const double w = g ? born(p.context) : 1;  // events are as common as inherited changes
                    o.all[g] += w;
                    for (int f = 0; f < kShares; ++f) {
                        o.at[g][f] += can >> f & 1 ? w : 0;
                        o.old[g][f] += w * shown[f];
                    }
                }
            }
        }, 256);
        for (int g = 0; g < 2; ++g)
            for (int f = 0; f < kShares; ++f) {
                tells[g][f] = s.all[g] > 0 ? s.at[g][f] / s.all[g] : 0;
                normal_shows[g][f] = s.all[g] > 0 ? s.old[g][f] / s.all[g] : 0;
            }
        const int64_t n = static_cast<int64_t>(kept.size());
        NOISE_OMP(omp parallel for schedule(static) num_threads(threads))
        for (int64_t i = 0; i < n; ++i) {
            Kept& k = kept[static_cast<size_t>(i)];
            const Place& p = places[k.place];
            const size_t sampled_at = k.place / skip;
            if (sampled_at < sampled && k.place % skip == 0) {
                k.tells[0] = told[sampled_at][0];
                k.tells[1] = told[sampled_at][1];
            } else {
                k.tells[0] = telling_at(law, p, kPlain);
                if (p.context != kPlain) k.tells[1] = telling_at(law, p, p.context);
            }
            if (p.context == kPlain) k.tells[1] = k.tells[0];
        }
    }
    struct EventSums {
        double som[kContexts] = {}, clear[2][kShares] = {}, alone[kContexts] = {}, both[kContexts] = {},
               shared[kContexts] = {}, old[2][kShares] = {}, slip[kContexts] = {}, phi[kShares] = {}, psi[kShares] = {},
               psi_t[kShares] = {}, fit = 0;
        EventSums& operator+=(const EventSums& o) {
            for (int c = 0; c < kContexts; ++c) {
                som[c] += o.som[c];
                alone[c] += o.alone[c];
                both[c] += o.both[c];
                shared[c] += o.shared[c];
                slip[c] += o.slip[c];
            }
            for (int k = 0; k < 2; ++k)
                for (int s = 0; s < kShares; ++s) {
                    clear[k][s] += o.clear[k][s];
                    old[k][s] += o.old[k][s];
                }
            for (int s = 0; s < kShares; ++s) {
                phi[s] += o.phi[s];
                psi[s] += o.psi[s];
                psi_t[s] += o.psi_t[s];
            }
            fit += o.fit;
            return *this;
        }
    };
    // Sufficient statistics shared by the rate fit and the visit that
    // assigns roles to individual molecules.
    NOISE_INLINE void count_event(EventSums& t, const Further& u, uint32_t tells, bool intron,
                                   double first, double joint, double slip_event,
                                   const double* y, double all, double rivals) const {
        const int c = u.context;
        t.som[c] += first;
        if (intron) return;
        t.both[c] += joint;
        if (u.old) t.shared[c] += joint;
        t.slip[c] += slip_event;
        if (first * all * only_one(c) / som[c] > rivals)
            for (int f = 0; f < kShares; ++f)
                if (tells >> f & 1) t.clear[c != kPlain][f] += y[f] / all;
        for (int f = 0; f < kShares; ++f)
            if (kShare[f] < kInheritable) {
                const double w = u.also * y[kShares + f] / all;
                t.alone[c] += w;
                t.psi[f] += w;
            }
        if (u.old)
            for (int f = 0; f < kShares; ++f) t.old[c != kPlain][f] += y[2 * kShares + f] / all;
        for (int f = 0; f < kShares; ++f) t.psi_t[f] += y[3 * kShares + f] / all;
    }
    // What the molecules of every allele at every open stretch are. An allele is stutter unless the pair the person was born
    // with has it, or it is a further one of some sort
    void explain(Kept& k, EventSums& t, std::vector<double>& x, std::vector<double>& z_born) {
        Place& p = places[k.place];
        const Voices v = voices(k.allele);
        bool given[kMost] = {};
        for (const Fixed& y : k.fixed) given[y.c] = true;
        for (Allele& y : k.allele) {
            std::fill(y.role, y.role + kRoles, 0.f);
            std::fill(y.made, y.made + kRoles, 0.f);
        }
        p.settled = 1;
        for (const Slot& o : k.slots) {
            const size_t T = o.further.size(), many = T * kParts * kShares;
            double top = kNone;
            z_born.resize(o.born.size());
            for (size_t j = 0; j < o.born.size(); ++j) top = std::max(top, z_born[j] = o.born[j].fit + v.gain[o.born[j].a] + (o.born[j].b != o.born[j].a ? v.gain[o.born[j].b] : 0));
            x.resize(many);
            for (size_t j = 0; j < T; ++j) {
                const Further& u = o.further[j];
                for (int q = 0; q < kParts; ++q) {
                    const double base = log_rate[q][u.context] + v.gain[u.a] + (u.b != u.a ? v.gain[u.b] : 0), *fit = u.fit[kFitOf[q]], *share = log_share[q], *looks = v.part[u.c][q];
                    double* y = &x[(j * kParts + static_cast<size_t>(q)) * kShares];
                    double best = kNone;
                    for (int f = 0; f < kShares; ++f) y[f] = fit[f] + share[f] + looks[f] + base;
                    for (int f = 0; f < kShares; ++f) best = std::max(best, y[f]);
                    top = std::max(top, best);
                }
            }
            double none = 0;
            for (double& y : z_born) none += y = std::exp(y - top);
            for (double& y : x) y = noise::quick_exp(y - top);
            const double all = none + std::accumulate(x.begin(), x.end(), 0.0);
            double rivals = none;  // rivals: all but somatic ones, the tumour's library no worse than the normal's
            for (size_t j = 0; j < T; ++j) {
                const double *y = &x[j * kParts * kShares],
                             erring = alone[o.further[j].context] / slip[o.further[j].context];
                rivals += std::accumulate(y + kShares, y + 3 * kShares, 0.0) +
                          erring * std::accumulate(y + 3 * kShares, y + 4 * kShares, 0.0) +
                          std::accumulate(y + 4 * kShares, y + kParts * kShares, 0.0);
            }
            // of an allele that is given in this slot its own slot tells
            const auto inherits = [&](int a, double y) {
                if (o.own < 0 ? !given[a] : a == o.own) k.allele[static_cast<size_t>(a)].role[kInherited] += static_cast<float>(y);
            };
            for (size_t j = 0; j < o.born.size(); ++j) {
                inherits(o.born[j].a, z_born[j] / all);
                if (o.born[j].b != o.born[j].a) inherits(o.born[j].b, z_born[j] / all);
            }
            for (size_t j = 0; j < T; ++j) {
                const Further& u = o.further[j];
                const double* y = &x[j * kParts * kShares];
                double s[kParts] = {}, sum = 0;
                for (int q = 0; q < kParts; ++q) sum += s[q] = std::accumulate(y + q * kShares, y + (q + 1) * kShares, 0.0) / all;
                Allele& of = k.allele[static_cast<size_t>(u.c)];
                constexpr Role role_of[4] = {kSomatic, kAlone, kBoth, kSlip};
                for (int q = 0; q < 4; ++q) {
                    of.role[role_of[q]] += static_cast<float>(s[q]);
                    for (int f = 0; f < kShares; ++f) of.made[role_of[q]] += static_cast<float>(y[q * kShares + f] / all * its_own(of, q == 1, kShare[f]));
                }
                inherits(u.a, sum);
                if (u.b != u.a) inherits(u.b, sum);
                count_event(t, u, k.tells[u.context != kPlain], of.intron, s[0], s[2], s[3], y, all, rivals);
            }
            p.settled *= none / all;
            t.fit += top + std::log(all);
        }
        for (Allele& y : k.allele) {
            const float s = std::accumulate(y.role, y.role + kRoles, 0.f);
            if (s > 1)
                for (int r = 0; r < kRoles; ++r) y.role[r] /= s, y.made[r] /= s;
            y.role[kStutter] = y.made[kStutter] = std::max(0.f, 1 - s);
            y.made[kInherited] = y.role[kInherited];
        }
    }
    // A page ends at an arbitrary *stretch*, while a summation block
    // ends after 256 *kept* stretches. Carry just the unfinished block,
    // never regrouping the additions according to an allocation size.
    static constexpr int64_t kEventBlock = 256;
    struct EventPass {
        EventSums total, partial;
        int64_t used = 0;
    };
    void add_events(EventPass& pass) {
        if (kept.empty()) return;
        const int64_t n = static_cast<int64_t>(kept.size()), count = pass.used + n;
        const int64_t blocks = (count + kEventBlock - 1) / kEventBlock;
        std::vector<EventSums> sums(static_cast<size_t>(blocks));
        if (pass.used) sums.front() = pass.partial;
        NOISE_OMP(omp parallel for schedule(dynamic, 1) num_threads(threads))
        for (int64_t j = 0; j < blocks; ++j) {
            std::vector<double> x, z;
            const int64_t lo = j * kEventBlock - pass.used, hi = std::min(n, lo + kEventBlock);
            for (int64_t i = std::max<int64_t>(0, lo); i < hi; ++i)
                explain(kept[static_cast<size_t>(i)], sums[static_cast<size_t>(j)], x, z);
        }
        pass.used = count % kEventBlock;
        if (pass.used) {
            pass.partial = sums.back();
            sums.pop_back();
        }
        for (const auto& b : sums) pass.total += b;
    }
    void finish_events(EventPass& pass) {
        if (pass.used) pass.total += pass.partial;
        const EventSums& t = pass.total;
        const double* const by[4] = {t.som, t.alone, t.both, t.slip};
        const Role of[4] = {kSomatic, kAlone, kBoth, kSlip};
        for (int i = 0; i < 4; ++i) events[of[i]] = std::accumulate(by[i], by[i] + kContexts, 0.0);
    }
    EventSums event_round() {
        take_logs();
        EventPass pass;
        add_events(pass);
        finish_events(pass);
        return pass.total;
    }
    // During a fit of event rates and shares, the stretches, inherited
    // pairs, appearances and read likelihoods are fixed. Store a block in
    // visit order. Several candidates may share one allele's appearance;
    // once all its molecules are accounted for that row is constant.
    struct RateBlock {
        struct Candidate {
            const Further* u;
            size_t voice;
            double gain_a, gain_b;
            uint32_t tells;
        };
        struct Site {
            size_t priors, count;
            double best, quiet;
            Kept* variable;
        };
        std::vector<Site> sites;
        std::vector<Candidate> candidates;
        std::vector<double> prior, values;
        std::vector<size_t> start{0};
        void add(Kept& k, const Model& m) {
            // A splice term depends on the current rates. Re-evaluate
            // that stretch exactly as in the full visit instead of caching it.
            for (const Allele& a : k.allele)
                if (a.intron) {
                    sites.push_back({0, 0, 0, 0, &k});
                    return;
                }
            const Voices v = m.voices(k.allele);
            size_t voice[kMost] = {};
            for (const Slot& s : k.slots) {
                double best = kNone, quiet = 0;
                size_t begin = prior.size();
                for (const Born& a : s.born) {
                    prior.push_back(a.fit + v.gain[a.a] + (a.b != a.a ? v.gain[a.b] : 0));
                    best = std::max(best, prior.back());
                }
                for (size_t i = begin; i < prior.size(); ++i) quiet += std::exp(prior[i] - best);
                sites.push_back({s.born.size(), s.further.size(), best, quiet, nullptr});
                for (const Further& u : s.further) {
                    if (!voice[u.c]) {
                        voice[u.c] = start.size();
                        for (const auto& row : v.part[u.c]) {
                            size_t n = kShares;
                            while (n > 1 && std::bit_cast<uint64_t>(row[n - 1]) == std::bit_cast<uint64_t>(row[n - 2])) --n;
                            values.insert(values.end(), row, row + n);
                            start.push_back(values.size());
                        }
                    }
                    candidates.push_back({&u, voice[u.c] - 1, v.gain[u.a], u.b != u.a ? v.gain[u.b] : 0, k.tells[u.context != kPlain]});
                }
            }
        }
    };
    std::vector<RateBlock> rate_blocks() {
        std::vector<RateBlock> inputs((kept.size() + kEventBlock - 1) / kEventBlock);
        NOISE_OMP(omp parallel for schedule(static) num_threads(threads))
        for (int64_t j = 0; j < static_cast<int64_t>(inputs.size()); ++j) {
            RateBlock& b = inputs[static_cast<size_t>(j)];
            const size_t begin = static_cast<size_t>(j * kEventBlock), end = std::min(kept.size(), begin + kEventBlock);
            size_t n = 0;
            for (size_t i = begin; i < end; ++i)
                for (const auto& s : kept[i].slots) n += s.further.size();
            b.candidates.reserve(n);
            b.start.reserve(n * kParts + 1);
            b.values.reserve(n * kParts);
            for (size_t i = begin; i < end; ++i) b.add(kept[i], *this);
            b.values.shrink_to_fit();
        }
        return inputs;
    }
    NOISE_INLINE void rate_sum(const RateBlock& b, EventSums& t) {
        std::vector<double> x, z;
        size_t column = 0, pos = 0;
        for (const auto& s : b.sites) {
            if (s.variable) {
                explain(*s.variable, t, x, z);
                continue;
            }
            double top = s.best;
            x.resize(s.count * kParts * kShares);
            for (size_t j = 0; j < s.count; ++j) {
                const auto& c = b.candidates[column + j];
                const Further& u = *c.u;
                for (int q = 0; q < kParts; ++q) {
                    const double base = log_rate[q][u.context] + c.gain_a + c.gain_b;
                    const double *fit = u.fit[kFitOf[q]], *share = log_share[q];
                    const size_t r = c.voice + static_cast<size_t>(q), n = b.start[r + 1] - b.start[r];
                    const double* looks = b.values.data() + b.start[r];
                    double* y = x.data() + (j * kParts + static_cast<size_t>(q)) * kShares;
                    for (int f = 0; f < kShares; ++f) y[f] = fit[f] + share[f] + looks[n - 1] + base;
                    for (size_t f = 0; f + 1 < n; ++f) y[f] = fit[f] + share[f] + looks[f] + base;
                    for (int f = 0; f < kShares; ++f) top = std::max(top, y[f]);
                }
            }
            double none = s.quiet;
            if (top != s.best) {
                none = 0;
                for (size_t j = 0; j < s.priors; ++j) none += std::exp(b.prior[pos + j] - top);
            }
            pos += s.priors;
            for (double& y : x) y = noise::quick_exp(y - top);
            const double all = none + std::accumulate(x.begin(), x.end(), 0.0);
            double rivals = none;  // rivals: all but somatic ones, the tumour's library no worse than the normal's
            for (size_t j = 0; j < s.count; ++j) {
                const double *y = &x[j * kParts * kShares],
                             erring = alone[b.candidates[column + j].u->context] / slip[b.candidates[column + j].u->context];
                rivals += std::accumulate(y + kShares, y + 3 * kShares, 0.0) +
                          erring * std::accumulate(y + 3 * kShares, y + 4 * kShares, 0.0) +
                          std::accumulate(y + 4 * kShares, y + kParts * kShares, 0.0);
            }
            for (size_t j = 0; j < s.count; ++j) {
                const auto& c = b.candidates[column + j];
                const double* y = x.data() + j * kParts * kShares;
                const auto sum = [&](int q) { return std::accumulate(y + q * kShares, y + (q + 1) * kShares, 0.0) / all; };
                count_event(t, *c.u, c.tells, false, sum(0), sum(2), sum(3), y, all, rivals);
            }
            column += s.count;
            t.fit += top + std::log(all);
        }
    }
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
    __attribute__((target("avx2"))) void wide_rate(const RateBlock& b, EventSums& t) { rate_sum(b, t); }
#endif
    EventSums rates_round(const std::vector<RateBlock>& inputs) {
        take_logs();
        std::vector<EventSums> part(inputs.size());
        NOISE_OMP(omp parallel for schedule(dynamic, 1) num_threads(threads))
        for (int64_t j = 0; j < static_cast<int64_t>(inputs.size()); ++j) {
            const size_t i = static_cast<size_t>(j);
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
            if (wide()) wide_rate(inputs[i], part[i]);
            else
#endif
                rate_sum(inputs[i], part[i]);
        }
        EventSums total;
        for (const EventSums& b : part) total += b;
        return total;
    }
    void learn_events(EventSums t) {
        // How many somatic ones there are for every inherited one: away from repeats, held to what is usual, and in
        // them, held to that. Shares are as those of single bases, as if ten events had told that, and as those of the
        // events themselves
        double shares[kShares], of = kPrior, n[2] = {0, 0}, told[2] = {0, 0};
        const double b = std::accumulate(hints.share.begin(), hints.share.end(), 0.0);
        for (int f = 0; f < kShares; ++f) shares[f] = kPrior * hints.share[static_cast<size_t>(f)] / b;
        for (int g = 0; g < 2; ++g) {
            double at_those = 0;
            for (int f = 0; f < kShares; ++f) {
                n[g] += t.clear[g][f];
                at_those += shares[f] * tells[g][f];
                told[g] += phi[f] * tells[g][f];
            }
            ones[g] = per_inherited(n[g], due[g], g ? ones[0] : expected(), at_those, of);
            of += n[g];
            for (int f = 0; f < kShares; ++f) shares[f] += t.clear[g][f];
        }
        for (int c = 0; c < kContexts; ++c) som[c] = std::min(.4, ones[c != kPlain] * born(c));
        // at which shares they are, with those counted in that could not be told
        const double w = ones[0] * due[0], v = ones[1] * due[1], share = (w * told[0] + v * told[1]) / (w + v);
        for (int f = 0; f < kShares; ++f)
            t.phi[f] =
                t.clear[0][f] + t.clear[1][f] +
                (share > 0 ? (n[0] + n[1]) / share * phi[f] * (1 - (w * tells[0][f] + v * tells[1][f]) / (w + v)) : 0);
        constexpr double kUsual = 1e-2;
        double low = 0;
        for (int f = 0; f < kShares && kShare[f] < kInheritable; ++f) low += psi[f];
        in_proportion(t.alone, alone, kUsual, low, low);
        in_proportion(t.slip, slip, 0);
        const auto inverse = [](int i) {
            return 1 / kShare[i];
        };  // the larger the share, the rarer
        // An event of both libraries counts where the normal shows it. One that only the tumour shows may as well be
        // somatic: if such ones taught, too, all could pass for shared because all do. How many more there are, the
        // depths tell
        double shared[2] = {0, 0}, both_show[2];
        for (int g = 0; g < 2; ++g) shared[g] = std::accumulate(t.old[g], t.old[g] + kShares, 0.0);
        for (int i = 0; i < 200; ++i) {
            double all[kShares];
            for (int g = 0; g < 2; ++g)
                both_show[g] = std::max(1e-9, std::inner_product(beta, beta + kShares, normal_shows[g], 0.0));
            for (int f = 0; f < kShares; ++f) {
                all[f] = 0;
                for (int g = 0; g < 2; ++g)
                    all[f] += t.old[g][f] + shared[g] / both_show[g] * beta[f] * (1 - normal_shows[g][f]);
            }
            const double was[2] = {both_show[0], both_show[1]};
            falling(all, beta, kShares, inverse);
            double move = 0;
            for (int g = 0; g < 2; ++g)
                move = std::max(
                    move,
                    std::abs(std::log(std::max(1e-9, std::inner_product(beta, beta + kShares, normal_shows[g], 0.0)) /
                                      was[g])));
            if (move < 1e-6) break;
        }
        in_proportion(t.shared, both, kUsual, both_show[0], both_show[1]);
        shape(t.phi, phi, kShares, [&](int i) { return hints.share[static_cast<size_t>(i)]; });
        falling(t.psi, psi, kShares, [&](int i) { return kShare[i] < kHalf ? inverse(i) : 1e-30; });
        falling(t.psi_t, psi_t, kShares, [&](int i) { return std::max(1e-30, psi[i]); });
    }

    // ---- all of it
    // Copies of a place that the reference lacks lie on top of each other. How many there are at least, the depth says
    // where that of both libraries is higher than usual by more than twice its usual spread: a tumour's own copies add
    // to its depth alone, and what some places are seen better by is part of the spread
    double usual_depth[2] = {0, 0}, spread_of_depth[2] = {0, 0};  // logarithms
    void learn_depth() {
        for (int l = 0; l < 2; ++l) {
            std::vector<std::pair<double, double>>
                v;  // value, and the molecules that have it: half of these are to be below
            double all = 0;
            for (const Place& p : places)
                if (p.molecules[l] > 0) {
                    v.push_back({std::log(p.molecules[l]), p.molecules[l]});
                    all += p.molecules[l];
                }
            if (v.empty()) return;
            const auto middle = [&] {
                std::sort(v.begin(), v.end());
                double sum = 0;
                for (const auto& [y, w] : v)
                    if ((sum += w) >= .5 * all) return y;
                return v.back().first;
            };
            usual_depth[l] = middle();
            for (auto& y : v) y.first = std::fabs(y.first - usual_depth[l]);
            spread_of_depth[l] = 1.4826 * middle();
        }
    }
    void count_copies() {
        for (Place& p : places) {
            double y = kMostCopies;
            for (int l = 0; l < 2; ++l)
                y = std::min(y, std::log(std::max(1.0, p.molecules[l])) - usual_depth[l] - 2 * spread_of_depth[l]);
            p.stack = std::exp(std::max(0.0, y));
        }
    }
    static constexpr double kMostCopies = 20;  // the logarithm of more than there are
    void start() {
        positions = static_cast<double>(std::max<int64_t>(1, totals.positions));
        for (int l = 0; l < 2; ++l) {
            depth[l] = std::max(1.0, static_cast<double>(totals.over[l]) / std::max(1.0, static_cast<double>(totals.probes)));
            lone_all[l] = 0;
            for (int up = 0; up < 2; ++up)
                for (int b = 0; b < kLengthClasses; ++b) lone_all[l] += (static_cast<double>(totals.lone[l][up][b]) + .1) / (positions * depth[l]);
        }
        for (int c = 0; c < kPlain; ++c) {
            const int64_t* v = &totals.spread[static_cast<size_t>(c) * kSpread * kSpread];
            places_of[c] = static_cast<double>(std::accumulate(v, v + kSpread * kSpread, totals.in_stretches[static_cast<size_t>(c)]));
        }
        places_of[kPlain] = positions;
        count_introns();
        learn_depth();
        count_copies();
        ask_neighbours();
        for (int c = 0; c < kContexts; ++c) {
            const double v = c == kPlain ? kUsualBirth : std::min(.3, kUsualBirth * std::exp(.35 * (c % kCopies)));  // longer repeats change more often
            het[c] = v;
            hom[c] = v / 2;
            two[c] = v * v;
            slip[c] = alone[c] = both[c] = v * 1e-2;
        }
        const double nothing[kNodes] = {};
        learn_restless(nothing);
        double s = 0;
        for (int i = 0; i < kCopyRatios; ++i) s += usual_copies(i);
        for (int i = 0; i < kCopyRatios; ++i) copies[i] = usual_copies(i) / s;
        const double none[kStrange] = {};
        shape(none, strange, kStrange, usual_strange);
        s = 0;
        for (double f : kShare) s += 1 / f;
        for (int i = 0; i < kShares; ++i) {
            beta[i] = psi_t[i] = psi[i] = 1 / kShare[i] / s;
            phi[i] = hints.share[static_cast<size_t>(i)];
        }
        ones[0] = ones[1] = expected();
        for (int c = 0; c < kContexts; ++c) som[c] = std::min(.4, ones[0] * born(c));
        learn_steps(std::vector<double>(2 * kContexts * kQualities * kSteps, 0.0));
        for (int i = 0; i < kPairs; ++i) spread_out(tilt[i] = kUsualTilt, lean[i]);
    }
    void fit() {
        // what people are born with and how molecules stutter: from a sample of the places
        constexpr size_t kSample = 40000;
        std::vector<size_t> sample;  // evenly spread
        for (size_t i = 0; i < places.size(); ++i)
            if (places.size() <= kSample || (i + 1) * kSample / places.size() > sample.size()) sample.push_back(i);
        const double weight = static_cast<double>(places.size()) / static_cast<double>(std::max<size_t>(1, sample.size()));
        const auto births = [&](int most, int least) {
            double before = kNone;
            for (int i = 0; i < most; ++i, ++rounds) {
                const double f = born_round(sample, weight);
                if (i > least && std::fabs(f - before) < 1e-6 * std::fabs(f) + .05) break;
                before = f;
            }
        };
        births(40, 5);
        start_looks();
        find_events();
        know();
        // Four times over: what a further allele explains no longer teaches what people are born with, how molecules stutter and
        // how visible alleles are; and those tell again where a further allele is conceivable
        constexpr int kTimes = 4, kLooksEach = 3;
        for (int turn = 0; turn < kTimes * kLooksEach; ++turn) {
            see();
            ask_places();
            double before = kNone;
            const auto inputs = rate_blocks();
            constexpr int limit = 400;
            for (int i = 0; i < limit; ++i, ++rounds) {
                const EventSums t = rates_round(inputs);
                const bool done = i > 5 && std::fabs(t.fit - before) < 2e-3;
                // Only the closing visit supplies the individual roles for
                // learn_looks() and settled weights for the next birth fit.
                // Score those with the current parameters, before updating.
                if (done || i + 1 == limit) event_round();
                learn_events(t);
                if (done) break;
                before = t.fit;
            }
            if (turn + 1 == kTimes * kLooksEach) break;
            learn_looks();
            if (turn % kLooksEach == kLooksEach - 1) {
                births(12, 2);
                find_events();
                know();
            }
        }
        event_round();
    }
};

}  // namespace solvus::indel
