#pragma once
// A window made ready for the model: which strings may be alleles, how every molecule's string differs from each of them,
// and how far the molecule can be trusted at every repeat. And where on the chromosome it lies: how much of each inherited
// copy the tumour has kept there.
#include "solvus_core/gap_laws.hpp"
#include <exception>
#include <span>
#include <unordered_map>

namespace solvus::gap {

// ---------------------------------------------------------------------------------------------------- trust
// The error rate of a molecule as its base quality and its looks predict it, in equal steps of the logarithm. The factors
// of a kind of repeat are common to all numbers of copies; better quality never means more errors, worse looks never fewer
class Trust {
  public:
    static constexpr int kCells = kQualityLevels * kLooks;
    int tier(int library, int kind, int quality, int look) const { return tier_[static_cast<size_t>(((library * kKinds + kind) * kQualityLevels + quality) * kLooks + look)]; }

    // from molecules at repeats, and those that show a change there: by library, kind, copies, quality and looks
    void learn(const int64_t* all, const int64_t* changed, const Stands& for_, [[maybe_unused]] int threads) {
        NOISE_OMP(omp parallel for num_threads(threads) schedule(dynamic, 1))
        for (int which = 0; which < 2 * kKinds; ++which) {
            const size_t at = static_cast<size_t>(which) * kCopies * kCells;
            learn_kind(all + at, changed + at, for_.gap[which % kKinds], which / kKinds, which % kKinds);
        }
    }

  private:
    std::vector<uint8_t> tier_ = std::vector<uint8_t>(static_cast<size_t>(2 * kKinds) * kCells, kTiers / 2);

    void learn_kind(const int64_t* all, const int64_t* changed, const double* places, int l, int c) {
        double a = 1, b = 100;
        for (size_t i = 0; i < static_cast<size_t>(kCopies) * kCells; ++i) {
            a += static_cast<double>(changed[i]) / places[i / kCells];
            b += static_cast<double>(all[i]) / places[i / kCells];
        }
        if (b <= 100) return;
        const double usual = a / b;
        std::vector<double> copies(kCopies, usual), quality(kQualityLevels, 1), differences(8, 1), end(4, 1), mapping(5, 1), look(kLooks, 1);
        const auto each = [&](auto&& f) {
            for (int n = 0; n < kCopies; ++n)
                for (int q = 0; q < kQualityLevels; ++q)
                    for (int d = 0; d < kLooks; ++d) {
                        const size_t i = static_cast<size_t>((n * kQualityLevels + q) * kLooks + d);
                        if (all[i] > 0) f(static_cast<size_t>(n), static_cast<size_t>(q), static_cast<size_t>(d), static_cast<double>(changed[i]) / places[n], static_cast<double>(all[i]) / places[n]);
                    }
        };
        const auto refit = [&](std::vector<double>& f, size_t step) {
            std::vector<double> u(f.size(), .5), v(f.size(), .5);
            each([&](size_t n, size_t q, size_t d, double x, double h) {
                const size_t k = d / step % f.size();
                u[k] += x;
                v[k] += h * copies[n] * quality[q] * look[d] / f[k];
            });
            for (size_t k = 0; k < f.size(); ++k) f[k] = u[k] / v[k];
            put_in_order(f, v, false);
            for (size_t d = 0; d < kLooks; ++d) look[d] = differences[d % 8] * end[d / 8 % 4] * mapping[d / 32];
        };
        for (int it = 0; it < 15; ++it) {
            std::vector<double> u(kCopies, 1), v(kCopies, 1 / usual);
            each([&](size_t n, size_t q, size_t d, double x, double h) {
                u[n] += x;
                v[n] += h * quality[q] * look[d];
            });
            for (size_t n = 0; n < kCopies; ++n) copies[n] = u[n] / v[n];
            u.assign(kQualityLevels, .5);
            v.assign(kQualityLevels, .5);
            each([&](size_t n, size_t q, size_t d, double x, double h) {
                u[q] += x;
                v[q] += h * copies[n] * look[d];
            });
            for (size_t q = 0; q < kQualityLevels; ++q) quality[q] = u[q] / v[q];
            constexpr size_t kSingleReadLevels = kQualityLevels / 2;
            put_in_order(std::span<double>(quality).first(kSingleReadLevels), std::span<const double>(v).first(kSingleReadLevels), true);
            put_in_order(std::span<double>(quality).subspan(kSingleReadLevels), std::span<const double>(v).subspan(kSingleReadLevels), true);
            refit(differences, 1);
            refit(end, 8);
            refit(mapping, 32);
        }
        std::vector<double> used(kCells, 0);
        double total = 0;
        each([&](size_t, size_t q, size_t d, double, double h) {
            used[q * kLooks + d] += h;
            total += h;
        });
        double high = kNo, low = -kNo;
        for (size_t q = 0; q < kQualityLevels; ++q)
            for (size_t d = 0; d < kLooks; ++d)
                if (used[q * kLooks + d] > 1e-5 * total) {
                    const double e = std::log(quality[q] * look[d]);
                    high = std::max(high, e);
                    low = std::min(low, e);
                }
        const double step = std::max(1e-6, (high - low) / kTiers);
        for (size_t q = 0; q < kQualityLevels; ++q)
            for (size_t d = 0; d < kLooks; ++d)
                tier_[static_cast<size_t>(l * kKinds + c) * kCells + q * kLooks + d] = static_cast<uint8_t>(std::clamp(static_cast<int>((high - std::log(quality[q] * look[d])) / step), 0, kTiers - 1));
    }
};

// ---------------------------------------------------------------------------------------------------- places
constexpr int kAlleles = 24;  // strings of a window that are looked at as alleles
constexpr double kWorthACopy = .15;  // least share of the molecules that may be all there are of an inherited allele

struct Group {  // molecules that tell the same
    uint32_t text = 0;
    uint8_t library : 1 = 0, copy : 2 = 0, reverse : 1 = 0, votes : 2 = 0, inside : 1 = 0;
    uint8_t kin = 0, bases = 0;  // bases: number of the string that its changed ones come from, 0: none
    float n = 0;
};
struct Shares {  // the tumour's share of the first copy: at most two values and the logarithm of their chance
    int n = 0;
    double at[2] = {.5, .5}, log_weight[2] = {0, 0};
};
// One exact edge between an allele and one observed or inferred string.
// Edges can move when a new column is added. Only store offsets across
// mutations; views are borrowed by individual likelihood evaluations.
struct EditView {
    int8_t n;
    uint8_t events;
    float spread;
    std::span<const Change> change;
};

struct EditMap {
    struct Edge {
        size_t start;
        float spread;
        int8_t n;
        uint8_t events;
    };
    std::vector<Edge> edges;
    std::vector<Change> edits;
    Edge record(const Difference& d) {
        const Edge e{edits.size(), d.spread, d.n, d.events};
        if (d.n > 0) edits.insert(edits.end(), d.change.begin(), d.change.begin() + d.n);
        return e;
    }
    void push_back(const Difference& d) { edges.push_back(record(d)); }
    EditView operator[](size_t index) const {
        const Edge& e = edges[index];
        auto shown = std::span<const Change>(edits).subspan(e.start, static_cast<size_t>(std::max<int>(0, e.n)));
        return {e.n, e.events, e.spread, shown};
    }
};

struct Site {
    const Window* window = nullptr;
    double weight = 1;
    std::vector<std::string> text;     // what is left of the molecules' strings without changed bases, the reference first
    std::vector<int> left_of;          // of every string of the window: which of these is left of it
    std::vector<int> bases_of;         // and the string of the window whose changed bases it has, -1: none
    std::vector<int> with_bases;       // such strings
    std::vector<uint8_t> run;          // for each of them and every allele: how long the allele's repeats are with those bases
    std::vector<int> commonest[2];     // of each: the window's string behind most of its molecules; of the tumour's
    std::vector<Text> allele;          // strings that may be alleles
    std::vector<int> text_of;          // which of the texts each is
    std::vector<int> allele_of;        // which allele each text is, -1: none
    EditMap difference;  // from every allele to every text
    std::vector<int> fresh;            // alleles that may be new in the tumour
    int middle[2][3] = {{0, 0, 0}, {0, 0, 0}};  // allele nearest to what most molecules of a library and copy show
    int either[2][2] = {{-1, -1}, {-1, -1}};    // the two that together are nearest to the molecules of a library without a label, -1: one is enough
    std::vector<Group> group;          // in order of library and strand
    int first[5] = {0, 0, 0, 0, 0};    // tumour forward and reverse, normal forward and reverse
    std::vector<uint8_t> tier;         // of every group: trust at each repeat of each allele, then at each change outside of them
    std::vector<size_t> tier_at;       // where those of an allele begin
    size_t tiers = 0;                  // for a group
    int depth[2][3] = {{0, 0, 0}, {0, 0, 0}}, votes[2][3] = {{0, 0, 0}, {0, 0, 0}};  // molecules by library and copy; of the tumour by copy and votes
    Shares labelled, unlabelled;       // where the labels mean what they say, and where they mean nothing
    double normal_share = .5;          // of the first copy in the normal
    bool lost = false;                 // whether the normal has lost one of the two copies here

    EditView from(int a, int text_number) const { return difference[static_cast<size_t>(a) * text.size() + static_cast<size_t>(text_number)]; }
    EditView between(int a, int b) const { return from(a, text_of[static_cast<size_t>(b)]); }
    bool no_labels() const { return !depth[0][1] && !depth[0][2] && !depth[1][1] && !depth[1][2]; }
    const uint8_t* trust(size_t g, int a) const { return tier.data() + (g * tiers + tier_at[static_cast<size_t>(a)]); }
    // A changed base at its edge may join a repeat to another one: how many copies of the unit molecules of a group come from.
    // A repeat that is a part of a longer one then has no errors of its own
    static constexpr uint8_t kPartOfAnother = 128;
    uint8_t copies(const Group& g, int a, size_t r) const { return g.bases ? run[(g.bases - 1U) * tiers + tier_at[static_cast<size_t>(a)] + r] : allele[static_cast<size_t>(a)].repeats[r].copies; }
    int most_copies(int a, size_t r) const {  // with the changed bases of any
        int n = allele[static_cast<size_t>(a)].repeats[r].copies;
        for (size_t b = 0; b < with_bases.size(); ++b) n = std::max(n, run[b * tiers + tier_at[static_cast<size_t>(a)] + r] & ~kPartOfAnother);
        return n;
    }
};

class Preparer {
  public:
    Site alleles(const Window& w) {
        Site s;
        s.window = &w;
        s.weight = w.weight;
        for (const Molecule& m : w.molecule) {
            s.depth[m.library][m.copy] += m.n;
            if (!m.library && m.copy) s.votes[m.copy - 1][m.votes] += m.n;
        }
        free_strings(w, s);
        choose(w, s);
        return s;
    }

    // Trust in every molecule at every repeat, by the lowest quality in it and beside it; those that tell the same go together
    void weigh(Site& s, const Trust& trust) {
        const Window& w = *s.window;
        s.tier_at.clear();
        s.tiers = 0;
        for (size_t a = 0; a < s.allele.size(); ++a) {
            s.tier_at.push_back(s.tiers);
            int plain = 0;
            for (size_t t = 0; t < s.text.size(); ++t) {
                const auto& d = s.from(static_cast<int>(a), static_cast<int>(t));
                for (int j = plain; j < d.n; ++j)
                    if (d.change[static_cast<size_t>(j)].repeat < 0) plain = j + 1;
            }
            // Other changes use a repeat's own slot. The unused suffix of
            // each row is zero for every molecule, including in its sort key.
            s.tiers += s.allele[a].repeats.size() + static_cast<size_t>(plain);
        }
        // An empty key still needs an address for the comparison view.
        if (!s.tiers) s.tiers = 1;
        with_bases(s);
        struct One {
            Group g;
            uint32_t number;
        };
        std::vector<One> one(w.molecule.size());
        std::vector<uint8_t> tier(w.molecule.size() * s.tiers, 0);
        for (size_t i = 0; i < w.molecule.size(); ++i) {
            const Molecule& m = w.molecule[i];
            const auto bases = std::find(s.with_bases.begin(), s.with_bases.end(), s.bases_of[m.text]);
            one[i].g = {static_cast<uint32_t>(s.left_of[m.text]), m.library, m.copy, m.reverse, m.votes, m.inside, static_cast<uint8_t>(kin_of(m.look)), static_cast<uint8_t>(bases == s.with_bases.end() ? 0 : bases - s.with_bases.begin() + 1), static_cast<float>(m.n)};
            one[i].number = static_cast<uint32_t>(i);
            for (size_t a = 0; a < s.allele.size(); ++a) {
                uint8_t* t = tier.data() + (i * s.tiers + s.tier_at[a]);
                const EditView& d = s.from(static_cast<int>(a), s.left_of[m.text]);
                if (d.n < 0) continue;  // nothing in common: no place of the one is known in the other
                lowest_qualities(s.allele[a], d, &w.quality[m.quality], [&](size_t slot, int kind, int q) { t[slot] = static_cast<uint8_t>(trust.tier(m.library, kind, q, m.look)); });
            }
        }
        const auto key = [&](const One& x) { return std::make_tuple(x.g.library, x.g.reverse, x.g.copy, x.g.votes, x.g.text, x.g.kin, x.g.inside, x.g.bases); };
        const auto tiers_of = [&](const One& x) { return std::string_view(reinterpret_cast<const char*>(&tier[x.number * s.tiers]), s.tiers); };
        std::sort(one.begin(), one.end(), [&](const One& a, const One& b) {
            const auto x = key(a), y = key(b);
            return x != y ? x < y : tiers_of(a) != tiers_of(b) ? tiers_of(a) < tiers_of(b) : a.number < b.number;
        });
        size_t count = 0;
        for (size_t i = 0; i < one.size(); ++i) {
            if (count && key(one[i]) == key(one[count - 1]) && tiers_of(one[i]) == tiers_of(one[count - 1]))
                one[count - 1].g.n += one[i].g.n;
            else {
                one[count] = one[i];
                ++count;
            }
        }
        s.group.resize(count);
        s.tier.resize(count * s.tiers);
        for (size_t i = 0; i < count; ++i) {
            s.group[i] = one[i].g;
            const uint8_t* from = tier.data() + one[i].number * s.tiers;
            std::copy_n(from, s.tiers, s.tier.data() + i * s.tiers);
        }
        for (int b = 0; b < 5; ++b) s.first[b] = static_cast<int>(std::partition_point(s.group.begin(), s.group.end(), [&](const Group& g) { return g.library * 2 + g.reverse < b; }) - s.group.begin());
    }

    // Molecules against the middle string of their library and copy: what teaches the first laws. f(molecule, allele, difference)
    template <class F>
    void against_the_middle(const Site& s, F&& f) const {
        const Window& w = *s.window;
        for (int l = 0; l < 2; ++l)
            for (int c = 0; c < 3; ++c) {
                const int a = s.middle[l][c];
                int n = 0, near = 0;
                for (const Molecule& m : w.molecule) {
                    if (m.library != l || m.copy != c) continue;
                    const EditView& d = s.from(a, s.left_of[m.text]);
                    n += m.n;
                    if (!d.n || (d.n == 1 && std::abs(d.change[0].size) <= unit_of(s.allele[static_cast<size_t>(a)], d.change[0]))) near += m.n;
                }
                if (n < 8 || (!c && 20 * near < 13 * n)) continue;  // without a label only where they agree
                for (const Molecule& m : w.molecule)
                    if (m.library == l && m.copy == c && !m.inside && s.from(a, s.left_of[m.text]).n >= 0) f(m, a, s.from(a, s.left_of[m.text]));
            }
    }

    // The lowest quality at every repeat of the allele as a molecule shows it, and at each change outside of repeats. f(slot,
    // kind, quality)
    template <class F>
    static void lowest_qualities(const Text& a, const EditView& d, const uint8_t* quality, F&& f) {
        int length = a.size();
        for (int j = 0; j < d.n; ++j) length += d.change[static_cast<size_t>(j)].size;
        const auto lowest = [&](int from, int to) {  // from the base in front of `from` to the one at `to`
            int q = kQualityLevels - 1;
            for (int i = std::clamp(from, 0, length + 1); i <= std::clamp(to + 1, 0, length + 1); ++i) q = std::min<int>(q, quality[i]);
            return q;
        };
        for (size_t k = 0; k < a.repeats.size(); ++k) {
            const auto [from, to] = moved(a.repeats[k], d);
            f(k, a.repeats[k].kind, lowest(from, to));
        }
        for (int j = 0; j < d.n; ++j) {
            const Change& x = d.change[static_cast<size_t>(j)];
            if (x.repeat < 0) f(a.repeats.size() + static_cast<size_t>(j), kPlain, x.size ? lowest(x.shown, x.shown + std::max<int>(0, x.size)) : lowest(x.shown + 1, x.shown));
        }
    }
    static std::pair<int, int> moved(const Repeat& r, const EditView& d) {  // where the repeat lies in the other string
        int from = r.from, to = r.to;
        for (int j = 0; j < d.n; ++j) {
            const Change& x = d.change[static_cast<size_t>(j)];
            if (x.size > 0) {
                if (x.at < r.from) from += x.size;
                if (x.at <= r.to) to += x.size;
            } else if (x.size < 0) {
                from -= std::clamp(r.from - x.at, 0, -x.size);
                to -= std::clamp(r.to - x.at, 0, -x.size);
            }
        }
        return {from, std::max(from, to)};
    }
    static int unit_of(const Text& a, const Change& x) { return x.repeat < 0 ? 1 : a.repeats[static_cast<size_t>(x.repeat)].unit; }

  private:
    Comparer compare_;

    // f(i, comparer) for every i below n. A place in a pile-up may have tens of thousands of strings: threads that wait help
    template <class F>
    void shared_out(size_t n, F&& f) {
        constexpr size_t kPart = 64;  // INFRA: strings of a task
        if (n < 2 * kPart) {
            for (size_t i = 0; i < n; ++i) f(i, compare_);
            return;
        }
        std::exception_ptr failure;
        for (size_t from = 0; from < n; from += kPart) {
            NOISE_OMP(omp task firstprivate(from) shared(f, failure, n))
            {
                try {
                    Comparer compare;
                    for (size_t i = from; i < std::min(n, from + kPart); ++i) f(i, compare);
                } catch (...) {
                    NOISE_OMP(omp critical(gap_strings))
                    failure = std::current_exception();
                }
            }
        }
        NOISE_OMP(omp taskwait)
        if (failure) std::rethrow_exception(failure);
    }

    // How long every repeat of every allele is with the changed bases of each string that has some
    static void with_bases(Site& s) {
        const Window& w = *s.window;
        s.with_bases.clear();
        for (const Molecule& m : w.molecule)
            if (const int b = s.bases_of[m.text]; b >= 0 && std::find(s.with_bases.begin(), s.with_bases.end(), b) == s.with_bases.end() && s.with_bases.size() < 200) s.with_bases.push_back(b);
        std::sort(s.with_bases.begin(), s.with_bases.end());
        s.run.assign(s.with_bases.size() * s.tiers, 0);
        for (size_t b = 0; b < s.with_bases.size(); ++b) {
            const Text raw(w.text[static_cast<size_t>(s.with_bases[b])]);
            for (size_t a = 0; a < s.allele.size(); ++a) {
                const Text& t = s.allele[a];
                const EditView d = s.from(static_cast<int>(a), s.left_of[static_cast<size_t>(s.with_bases[b])]);
                if (t.repeats.empty()) continue;
                uint8_t* run = s.run.data() + b * s.tiers + s.tier_at[a];
                std::vector<int> within(t.repeats.size(), -1);
                for (size_t r = 0; r < t.repeats.size(); ++r) {
                    const Repeat& x = t.repeats[r];
                    run[r] = x.copies;
                    if (d.n < 0) continue;
                    const auto [from, to] = moved(x, d);
                    int most = 0;
                    for (size_t k = 0; k < raw.repeats.size(); ++k) {
                        const Repeat& y = raw.repeats[k];
                        if (const int common = std::min(to, y.to) - std::max(from, y.from); y.unit == x.unit && y.context[0] == x.context[0] && common > most) {
                            most = common;
                            within[r] = static_cast<int>(k);
                        }
                    }
                    int gone = 0;
                    for (int j = 0; j < d.n; ++j)
                        if (const Change& c = d.change[static_cast<size_t>(j)]; c.repeat == static_cast<int>(r)) gone += c.size;
                    run[r] = static_cast<uint8_t>(std::clamp((within[r] < 0 ? kLeastCopies - 1 : raw.repeats[static_cast<size_t>(within[r])].copies) - gone / x.unit, 1, kCopies - 1));
                }
                for (size_t r = 0; r < within.size(); ++r)
                    for (size_t o = 0; o < within.size() && within[r] >= 0; ++o)
                        if (o != r && within[o] == within[r] && (t.repeats[o].copies > t.repeats[r].copies || (t.repeats[o].copies == t.repeats[r].copies && o < r))) run[r] |= Site::kPartOfAnother;
            }
        }
    }

    // Whether a gap is new is asked of strings freed from changed bases. A base differs because something else has changed
    // beside the gap or because it was misread, which its quality tells; neither speaks for or against the gap. Every string
    // is taken for a known one, the likeliest, with gaps: how common that one is, times the chance of the gaps and of the
    // changed bases. So gaps
    // are counted against the string that a molecule really comes from: a base inherited at the edge of a repeat moves that
    // edge, and a molecule that has lost a base there would else seem to have lost and gained in three repeats at once
    void free_strings(const Window& w, Site& s) {
        const size_t n = w.text.size();
        std::vector<std::array<int, 2>> count(n, {0, 0});
        int all = 0;
        for (const Molecule& m : w.molecule) {
            count[m.text][m.library] += m.n;
            all += m.n;
        }
        struct Known {
            Text raw;
            std::string freed;
            double log_p;
            int number;
        };
        std::vector<Known> known;
        s.left_of.assign(n, 0);
        s.bases_of.assign(n, -1);
        // what it costs to take a base for a changed one: a variant beside the gap has a chance of one in a thousand, a
        // misread base that of its quality. Of every string on average over its molecules
        std::vector<size_t> at(n + 1, 0);
        for (size_t b = 0; b < n; ++b) at[b + 1] = at[b] + w.text[b].size();
        std::vector<double> changed(at[n], 0);
        for (const Molecule& m : w.molecule)
            for (size_t i = 0; i < w.text[m.text].size(); ++i) changed[at[m.text] + i] += m.n * std::min(7., 1.1 + .69 * w.quality[m.quality + i + 1]);
        struct Source {
            std::string freed;
            double cost = 1e300;
            int from = -1;
        };
        std::vector<Source> source(n);
        const auto molecules_of = [&](size_t b) { return count[b][0] + count[b][1]; };
        // of the first so many known strings, the one that string b comes from
        const auto trace = [&](size_t b, size_t so_many, Comparer& compare) {
            const std::string& shown = w.text[b];
            double* cost_of = changed.data() + at[b];
            std::vector<int> points(shown.size());
            for (size_t i = 0; i < shown.size(); ++i) {
                cost_of[i] /= std::max(1, molecules_of(b));
                points[i] = static_cast<int>(cost_of[i] * (16 * 64 / 7.));
            }
            Source& best = source[b];
            best.freed = shown;
            for (size_t number = 0; number < so_many; ++number) {
                const Known& k = known[number];
                const bool same = k.raw.s.size() == shown.size();
                if ((same ? 0 : 4) - k.log_p >= best.cost) continue;  // a gap costs four at the least
                int other = 0;
                double cost = -k.log_p;
                if (same)
                    for (size_t i = 0; i < shown.size(); ++i)
                        if (shown[i] != k.raw.s[i]) {
                            ++other;
                            cost += cost_of[i];
                        }
                if (same && other == 1) {
                    if (cost < best.cost) best = {k.freed, cost, static_cast<int>(number)};
                    continue;
                }
                const Difference d = compare(k.raw, shown, points.data());
                if (d.n < 0) continue;
                cost = -k.log_p;
                for (int j = 0; j < d.n; ++j) {
                    const Change& x = d.change[static_cast<size_t>(j)];
                    const double size = std::abs(static_cast<int>(x.size));
                    cost += !x.size ? cost_of[x.shown] : x.repeat < 0 ? 9 + .5 * std::log(size) : 4 + 2 * (size / unit_of(k.raw, x) - 1);
                }
                if (cost < best.cost) best = {freed(k.raw, d, shown, k.freed), cost, static_cast<int>(number)};
            }
        };
        // Which strings are known does not depend on where the others come from: these first, then the rest in any order
        std::vector<size_t> before(n, 0);  // known strings ahead of each
        std::vector<size_t> rest;
        for (size_t b = 0; b < n; ++b) {
            before[b] = known.size();
            if (b && (molecules_of(b) < 2 || known.size() >= 16)) {
                rest.push_back(b);
                continue;
            }
            if (b) trace(b, known.size(), compare_);
            else source[b].freed = w.text[b];
            known.push_back({Text(w.text[b]), source[b].freed, std::log((molecules_of(b) + .5) / (all + 1.)), static_cast<int>(b)});
        }
        shared_out(rest.size(), [&](size_t i, Comparer& compare) { trace(rest[i], before[rest[i]], compare); });
        std::unordered_map<std::string, int> number_of;
        for (size_t b = 0; b < n; ++b) {
            Source& x = source[b];
            const auto [it, is_new] = number_of.try_emplace(x.freed, static_cast<int>(s.text.size()));
            if (is_new) s.text.push_back(x.freed);
            s.left_of[b] = it->second;
            if (!b) continue;
            // they are its own if it is likelier to be an allele than another one with misread bases
            if (molecules_of(b) >= 2 && -std::log((molecules_of(b) + .5) / (all + 1.)) < x.cost)
                s.bases_of[b] = x.freed == w.text[b] ? -1 : static_cast<int>(b);
            else if (const Known* from = x.from < 0 ? nullptr : &known[static_cast<size_t>(x.from)]; from && from->number && from->freed != from->raw.s)
                s.bases_of[b] = from->number;
            x = Source{};
        }
        for (int l = 0; l < 2; ++l) {
            s.commonest[l].assign(s.text.size(), -1);
            for (size_t b = 0; b < n; ++b) {
                int& c = s.commonest[l][static_cast<size_t>(s.left_of[b])];
                const auto of = [&](size_t x) { return l ? count[x][0] : count[x][0] + count[x][1]; };
                if (c < 0 || of(b) > of(static_cast<size_t>(c))) c = static_cast<int>(b);
            }
        }
    }

    static double distance(const Text& a, const EditView& d) {
        if (d.n < 0) return 8;
        double s = 0;
        for (int j = 0; j < d.n; ++j) {
            const Change& x = d.change[static_cast<size_t>(j)];
            s += !x.size ? 1.5 : std::min(5., .5 + std::abs(static_cast<int>(x.size)) / static_cast<double>(unit_of(a, x)) + (x.repeat < 0 ? 3 : 0));
        }
        return s;
    }

    // Strings that may be alleles: the reference, the commonest of each library and of each copy, and what most of the
    // molecules of a copy show in every repeat, even if none shows all of it
    void choose(const Window& w, Site& s) {
        std::vector<std::array<int, 6>> count(s.text.size());
        for (auto& c : count) c.fill(0);
        for (const Molecule& m : w.molecule) count[static_cast<size_t>(s.left_of[m.text])][static_cast<size_t>(m.library * 3 + m.copy)] += m.n;
        s.allele_of.assign(s.text.size(), -1);
        const auto put = [&](int t) {
            if (s.allele_of[static_cast<size_t>(t)] >= 0) return true;
            if (s.allele.size() >= kAlleles) return false;
            s.allele_of[static_cast<size_t>(t)] = static_cast<int>(s.allele.size());
            s.allele.emplace_back(s.text[static_cast<size_t>(t)]);
            s.text_of.push_back(t);
            constexpr size_t kPage = size_t{1} << 12;  // INFRA: differences that are held before they are packed
            for (size_t from = 0; from < s.text.size(); from += kPage) {
                std::vector<Difference> page(std::min(kPage, s.text.size() - from));
                shared_out(page.size(), [&](size_t i, Comparer& compare) { if (static_cast<int>(from + i) != t) page[i] = compare(s.allele.back(), s.text[from + i]); });
                for (const Difference& d : page) s.difference.push_back(d);
            }
            return true;
        };
        const auto make = [&](std::string t) {  // a string that no molecule shows: one more column in the table of differences
            for (size_t k = 0; k < s.text.size(); ++k)
                if (s.text[k] == t) return static_cast<int>(k);
            std::vector<EditMap::Edge> wider;
            wider.reserve(s.allele.size() * (s.text.size() + 1));
            for (size_t a = 0; a < s.allele.size(); ++a) {
                const auto row = s.difference.edges.begin() + static_cast<ptrdiff_t>(a * s.text.size());
                wider.insert(wider.end(), row, row + static_cast<ptrdiff_t>(s.text.size()));
                wider.push_back(s.difference.record(compare_(s.allele[a], t)));
            }
            s.difference.edges = std::move(wider);
            s.text.push_back(std::move(t));
            s.allele_of.push_back(-1);
            s.commonest[0].push_back(-1);
            s.commonest[1].push_back(-1);
            count.push_back({});
            return static_cast<int>(s.text.size()) - 1;
        };
        const auto commonest = [&](auto&& of) {
            std::vector<std::pair<int, int>> v;
            for (size_t t = 0; t < count.size(); ++t)
                if (const int n = of(count[t]); n > 0) v.push_back({-n, static_cast<int>(t)});
            std::sort(v.begin(), v.end());
            return v;
        };
        const auto put_first = [&](auto&& of, size_t most, int least) {
            const auto v = commonest(of);
            for (size_t i = 0; i < v.size() && i < most && -v[i].first >= least; ++i) put(v[i].second);
            return v;
        };
        put(0);
        put_first([](const auto& c) { return c[0] + c[1] + c[2]; }, 4, 3);
        put_first([](const auto& c) { return c[3] + c[4] + c[5]; }, 3, 2);
        for (size_t g = 0; g < 6; ++g) {
            const auto v = put_first([g](const auto& c) { return c[g]; }, 3, 2);
            if (v.empty()) continue;
            int n = 0;
            for (const auto& x : v) n -= x.first;
            int& middle = s.middle[g / 3][g % 3];
            if (-2 * v[0].first >= n && s.allele_of[static_cast<size_t>(v[0].second)] >= 0) {
                middle = s.allele_of[static_cast<size_t>(v[0].second)];
                continue;
            }
            // none is in the majority: the nearest to all, and what most of them show in every repeat
            const auto cost = [&](size_t a) {
                double sum = 0;
                for (const auto& x : v) sum -= x.first * distance(s.allele[a], s.from(static_cast<int>(a), x.second));
                return sum;
            };
            double least = 1e300;
            for (size_t a = 0; a < s.allele.size(); ++a)
                if (const double c = cost(a); c < least) {
                    least = c;
                    middle = static_cast<int>(a);
                }
            for (int it = 0; it < 3; ++it) {
                const size_t before = s.allele.size();
                if (!put(make(majority(s, middle, v))) || s.allele.size() == before) break;
                const double c = cost(before);
                if (c >= least) break;
                least = c;
                middle = static_cast<int>(before);
            }
        }
        for (size_t l = 0; l < 2; ++l) two_middles(s, commonest([l](const auto& c) { return c[l * 3]; }), s.either[l], [&](std::string x) { return put(make(std::move(x))); });
        // may be new: what two molecules of the tumour or more show, and what most of them show in one of the copies
        std::vector<std::pair<int, int>> v;
        for (size_t a = 0; a < s.allele.size(); ++a) {
            const auto& c = count[static_cast<size_t>(s.text_of[a])];
            int n = c[0] + c[1] + c[2];
            for (int k = 0; k < 3; ++k)
                if (s.middle[0][k] == static_cast<int>(a) && s.depth[0][k] >= 3) n = std::max(n, 2);
            if (s.either[0][0] == static_cast<int>(a) || s.either[0][1] == static_cast<int>(a)) n = std::max(n, 2);
            if (n >= 2) v.push_back({-n, static_cast<int>(a)});
        }
        std::stable_sort(v.begin(), v.end());
        for (size_t i = 0; i < v.size() && i < 8; ++i) s.fresh.push_back(v[i].second);
    }

    // Molecules without a label come from two copies, and in a long repeat hardly two of them may show the same: the two alleles
    // that are together the nearest to all, each to a part of them that is worth a copy
    template <class Put>
    static void two_middles(Site& s, const std::vector<std::pair<int, int>>& texts, int (&two)[2], Put&& put) {
        two[0] = two[1] = -1;
        if (texts.size() < 3) return;  // these are alleles anyhow
        std::vector<std::vector<double>> far;
        double all = 0;
        for (const auto& x : texts) all -= x.first;
        const auto measure = [&] {
            for (size_t a = far.size(); a < s.allele.size(); ++a) {
                far.emplace_back();
                for (const auto& x : texts) far.back().push_back(distance(s.allele[a], s.from(static_cast<int>(a), x.second)));
            }
        };
        const auto cost = [&](size_t a, size_t b) {
            double sum = 0, nearer = 0;  // to the first
            for (size_t i = 0; i < texts.size(); ++i) {
                const double x = far[a][i], y = far[b][i];
                sum -= texts[i].first * std::min(x, y);
                nearer -= x < y ? texts[i].first : x > y ? 0 : .5 * texts[i].first;
            }
            return std::min(nearer, all - nearer) < kWorthACopy * all ? 1e300 : sum;
        };
        double least = 1e299;
        measure();
        for (size_t a = 0; a < s.allele.size(); ++a)
            for (size_t b = a + 1; b < s.allele.size(); ++b)
                if (const double x = cost(a, b); x < least) {
                    least = x;
                    two[0] = static_cast<int>(a);
                    two[1] = static_cast<int>(b);
                }
        if (two[0] < 0) return;
        for (int it = 0; it < 4; ++it) {  // and what most of either part show, even if none shows all of it
            const auto mine = static_cast<size_t>(two[it % 2]), other = static_cast<size_t>(two[1 - it % 2]);
            std::vector<std::pair<int, int>> part;
            for (size_t i = 0; i < texts.size(); ++i)
                if (far[mine][i] < far[other][i]) part.push_back(texts[i]);
            const size_t before = s.allele.size();
            if (!put(majority(s, static_cast<int>(mine), part)) || s.allele.size() == before) continue;
            measure();
            if (const double x = cost(before, other); x < least) {
                least = x;
                two[it % 2] = static_cast<int>(before);
            }
        }
    }

    // What more than half of the molecules show in every repeat and between them, starting from one allele
    static std::string majority(const Site& s, int a, const std::vector<std::pair<int, int>>& texts) {
        const Text& from = s.allele[static_cast<size_t>(a)];
        std::map<std::pair<int, int>, std::map<std::pair<int, std::string>, int>> shown;  // repeat, or -1 and the place outside; size and bases
        int all = 0;
        for (const auto& [minus, t] : texts) {
            const EditView& d = s.from(a, t);
            if (d.n < 0) continue;
            all -= minus;
            for (int j = 0; j < d.n; ++j) {
                const Change& x = d.change[static_cast<size_t>(j)];
                if (!x.size) continue;
                std::string in = x.repeat < 0 && x.size > 0 ? s.text[static_cast<size_t>(t)].substr(static_cast<size_t>(x.shown), static_cast<size_t>(x.size)) : std::string();
                shown[{x.repeat, x.repeat < 0 ? x.at : 0}][{x.size, std::move(in)}] -= minus;
            }
        }
        struct Edit {
            int at, gone;
            std::string in;
        };
        std::vector<Edit> edit;
        for (const auto& [where, sizes] : shown) {
            const std::pair<int, std::string>* best = nullptr;
            int most = 0;
            for (const auto& [what, n] : sizes)
                if (n > most) {
                    most = n;
                    best = &what;
                }
            if (2 * most <= all) continue;
            if (where.first < 0) {
                edit.push_back({where.second, std::max(0, -best->first), best->second});
                continue;
            }
            const Repeat& r = from.repeats[static_cast<size_t>(where.first)];
            std::string in;
            for (int i = 0; i < best->first; ++i) in += from.s[static_cast<size_t>(r.from + i % r.unit)];
            edit.push_back({r.from, std::min(std::max(0, -best->first), r.to - r.from), std::move(in)});
        }
        std::stable_sort(edit.begin(), edit.end(), [](const Edit& x, const Edit& y) { return x.at > y.at; });
        std::string out = from.s;
        int limit = from.size();
        for (const Edit& e : edit) {
            if (e.at + e.gone > limit) continue;
            out.replace(static_cast<size_t>(e.at), static_cast<size_t>(e.gone), e.in);
            limit = e.at;
        }
        return out;
    }
};

// ---------------------------------------------------------------------------------------------------- copies of a chromosome
// How much of the tumour's DNA comes from each inherited copy, along the genome: a chain that rarely changes level and
// rarely swaps labels within a phase block, and swaps freely between blocks. In some blocks the labels mean nothing
class CopyMap {
  public:
    explicit CopyMap(std::vector<Bin> bins) : bin_(std::move(bins)) {
        std::map<int64_t, int64_t> begin;
        for (const Bin& b : bin_) {
            const auto [it, first] = begin.try_emplace(b.block, b.at);
            if (!first) it->second = std::min(it->second, b.at);
        }
        std::sort(bin_.begin(), bin_.end(), [&](const Bin& a, const Bin& b) { return std::make_tuple(a.chrom, begin[a.block], a.block, a.at) < std::make_tuple(b.chrom, begin[b.block], b.block, b.at); });
        for (size_t i = 0; i < bin_.size(); ++i) {
            const auto [it, first] = where_.try_emplace(bin_[i].block, i, i + 1);
            if (!first) it->second.second = i + 1;
        }
        by_place_.resize(bin_.size());
        std::iota(by_place_.begin(), by_place_.end(), size_t{0});
        std::sort(by_place_.begin(), by_place_.end(), [&](size_t a, size_t b) { return std::tie(bin_[a].chrom, bin_[a].at, bin_[a].block) < std::tie(bin_[b].chrom, bin_[b].at, bin_[b].block); });
        usual_.fill(1. / kLevels);
    }

    const auto& usual() const { return usual_; }  // how common each share of the first copy is, in equal steps from none to all

    void learn(const double* wrong_label, [[maybe_unused]] int threads) {
        const size_t n = bin_.size();
        std::copy(wrong_label, wrong_label + 3, wrong_);
        if (!n) return;
        std::vector<Both> told(n), front(n);
        // chances of a label for either copy, for each share of the first copy, if molecules of one copy go missing or not
        struct Logs {
            double first[3], second[3];
        };
        std::vector<Logs> of(static_cast<size_t>(kLevels * kMissing));
        std::array<Logs, kMissing> of_normal;
        const auto logs = [&](double p) {
            Logs x;
            for (size_t v = 0; v < 3; ++v) {
                const double e = std::max(.005, wrong_[v]);
                x.first[v] = std::log(p * (1 - e) + (1 - p) * e);
                x.second[v] = std::log((1 - p) * (1 - e) + p * e);
            }
            return x;
        };
        for (int m = 0; m < kMissing; ++m) {
            const double q = seen_of_equal(m);
            of_normal[static_cast<size_t>(m)] = logs(q);
            for (int z = 0; z < kLevels; ++z) of[static_cast<size_t>(z * kMissing + m)] = logs(share_of(z) * q / (share_of(z) * q + (1 - share_of(z)) * (1 - q)));
        }
        const auto log_l = [](const Logs& x, const int* n) {
            double sum = 0;
            for (int v = 0; v < 3; ++v) sum += n[v] * x.first[v] + n[3 + v] * x.second[v];
            return sum;
        };
        // the normal alone tells how often molecules of one copy go missing
        std::vector<std::array<double, kMissing>> normal(n);
        for (size_t i = 0; i < n; ++i)
            for (size_t m = 0; m < kMissing; ++m) normal[i][m] = log_l(of_normal[m], bin_[i].n.data() + 6);
        int64_t norm_tot = 0;
        for (size_t i = 0; i < n; ++i)
            for (int v = 6; v < 12; ++v) norm_tot += bin_[i].n[static_cast<size_t>(v)];
        if (norm_tot == 0) missing_ = 1e-4;
        else
        for (int it = 0; it < 20; ++it) {
            double sum = .5;
            for (const auto& x : normal) {
                double other = 0;
                for (size_t m = 1; m < kMissing; ++m) other += std::exp(std::min(700., x[m] - x[0]));
                other *= missing_ / (kMissing - 1);
                sum += other / (other + 1 - missing_);
            }
            missing_ = sum / (static_cast<double>(n) + 50);
        }
        NOISE_OMP(omp parallel for schedule(static) num_threads(threads))
        for (size_t i = 0; i < n; ++i) {
            double log_p[kLevels][kMissing], most = kNo, before[kMissing], top = kNo;
            for (int m = 0; m < kMissing; ++m) top = std::max(top, before[m] = normal[i][static_cast<size_t>(m)] + std::log(m ? missing_ / (kMissing - 1) : 1 - missing_));
            for (int m = 0; m < kMissing; ++m) {
                if (before[m] < top - 15) continue;
                for (int z = 0; z < kLevels; ++z) most = std::max(most, log_p[z][m] = before[m] + log_l(of[static_cast<size_t>(z * kMissing + m)], bin_[i].n.data()));
            }
            double all = 0;
            for (size_t k = 0; k < 6; ++k) all += bin_[i].n[k];
            const double none = normal[i][0] - all * M_LN2;
            most = std::max(most, none);
            for (int z = 0; z < kLevels; ++z) {
                double& x = told[i][at(0, z)] = 0;
                for (int m = 0; m < kMissing; ++m)
                    if (before[m] >= top - 15) x += std::exp(log_p[z][m] - most);
                told[i][at(1, z)] = std::exp(none - most);
                x += 1e-3 * told[i][at(1, z)];
            }
        }
        share_.assign(n, {});
        meaningless_.assign(n, 0);
        // The chain begins anew on every chromosome, and where it begins is drawn from what is usual
        std::vector<size_t> begin;
        for (size_t i = 0; i < n; ++i)
            if (!i || bin_[i].chrom != bin_[i - 1].chrom) begin.push_back(i);
        const size_t chains = begin.size();
        begin.push_back(n);
        struct Changes {
            double swapped = 0, jumped = 0, within = 0, along = 0;
            std::array<double, kLevels> drawn{};
        };
        for (int round = 0; round < 12; ++round) {
            const auto step = [&](size_t i) {
                const bool same = bin_[i].chrom == bin_[i - 1].chrom;
                const double d = static_cast<double>(std::llabs(bin_[i].at - bin_[i - 1].at)) + 1;
                Step s;
                s.distance = same ? d : 0;
                s.jump = same ? 1 - std::exp(-jumps_ * d) : 1;
                s.new_block = bin_[i].block != bin_[i - 1].block;
                s.swap = s.new_block ? .5 : .5 * (1 - std::exp(-2 * swaps_ * d));
                return s;
            };
            const auto redraw = [&](Both& f) {
                for (int z = 0; z < kLevels; ++z) {
                    const double t = f[at(0, z)] + f[at(1, z)];
                    f[at(0, z)] = t * (1 - bad_);
                    f[at(1, z)] = t * bad_;
                }
            };
            std::vector<Changes> changes(chains);
            NOISE_OMP(omp parallel for schedule(dynamic, 1) num_threads(threads))
            for (size_t chain = 0; chain < chains; ++chain) {
            for (size_t i = begin[chain]; i < begin[chain + 1]; ++i) {
                Both& f = front[i];
                if (i == begin[chain]) {
                    for (int z = 0; z < kLevels; ++z) f[at(0, z)] = f[at(1, z)] = usual_[static_cast<size_t>(z)];
                    redraw(f);
                } else {
                    const Step s = step(i);
                    for (int r = 0; r < 2; ++r) {
                        double all = 0;
                        for (int z = 0; z < kLevels; ++z) all += front[i - 1][at(r, z)];
                        for (int z = 0; z < kLevels; ++z) f[at(r, z)] = (1 - s.jump) * ((1 - s.swap) * front[i - 1][at(r, z)] + s.swap * front[i - 1][at(r, kLevels - 1 - z)]) + s.jump * usual_[static_cast<size_t>(z)] * all;
                    }
                    if (s.new_block) redraw(f);
                }
                double all = 0;
                for (size_t z = 0; z < f.size(); ++z) all += f[z] *= told[i][z];
                for (double& x : f) x /= all;
            }
            Both back;
            back.fill(1);
            auto& [swapped, jumped, within, along, drawn] = changes[chain];
            if (!chain) drawn.fill(.2);
            for (size_t i = begin[chain + 1]; i-- > begin[chain];) {
                double all = 0, none = 0;
                for (int z = 0; z < kLevels; ++z) {
                    const double a = front[i][at(0, z)] * back[at(0, z)], b = front[i][at(1, z)] * back[at(1, z)];
                    all += a + b;
                    none += b;
                    share_[i][static_cast<size_t>(z)] = a + b;
                }
                for (double& x : share_[i]) x /= all;
                meaningless_[i] = none / all;
                Both e;
                for (size_t z = 0; z < e.size(); ++z) e[z] = told[i][z] * back[z];
                const Step s = i == begin[chain] ? Step{0, 1, .5, true} : step(i);
                if (s.new_block)
                    for (int z = 0; z < kLevels; ++z) e[at(0, z)] = e[at(1, z)] = (1 - bad_) * e[at(0, z)] + bad_ * e[at(1, z)];
                if (i == begin[chain]) {
                    if (!chain) break;
                    double mean = 0;
                    for (int z = 0; z < kLevels; ++z) mean += usual_[static_cast<size_t>(z)] * (e[at(0, z)] + e[at(1, z)]);
                    for (int z = 0; z < kLevels; ++z) drawn[static_cast<size_t>(z)] += usual_[static_cast<size_t>(z)] * (e[at(0, z)] + e[at(1, z)]) / std::max(mean, 1e-300);
                    break;
                }
                double stay = 0, swap = 0, jump = 0, mean[2] = {0, 0};
                for (int r = 0; r < 2; ++r) {
                    double before = 0;
                    for (int z = 0; z < kLevels; ++z) {
                        mean[r] += usual_[static_cast<size_t>(z)] * e[at(r, z)];
                        stay += front[i - 1][at(r, z)] * e[at(r, z)];
                        swap += front[i - 1][at(r, kLevels - 1 - z)] * e[at(r, z)];
                        before += front[i - 1][at(r, z)];
                    }
                    jump += before * mean[r];
                }
                stay *= (1 - s.jump) * (1 - s.swap);
                swap *= (1 - s.jump) * s.swap;
                jump *= s.jump;
                const double total = stay + swap + jump;
                if (s.distance > 0) {
                    if (!s.new_block) {
                        swapped += swap / total;
                        within += s.distance;
                    }
                    jumped += jump / total;
                    along += s.distance;
                }
                for (int z = 0; z < kLevels; ++z) drawn[static_cast<size_t>(z)] += jump / total * usual_[static_cast<size_t>(z)] * (e[at(0, z)] + e[at(1, z)]) / std::max(mean[0] + mean[1], 1e-300);
                double most = 0;
                for (int r = 0; r < 2; ++r)
                    for (int z = 0; z < kLevels; ++z) most = std::max(most, back[at(r, z)] = (1 - s.jump) * ((1 - s.swap) * e[at(r, z)] + s.swap * e[at(r, kLevels - 1 - z)]) + s.jump * mean[r]);
                for (double& x : back) x /= most;
            }
            }
            auto [swapped, jumped, within, along, drawn] = changes[0];
            for (const Changes& c : std::span(changes).subspan(1)) {
                swapped += c.swapped;
                jumped += c.jumped;
                within += c.within;
                along += c.along;
                for (size_t z = 0; z < kLevels; ++z) drawn[z] += c.drawn[z];
            }
            swaps_ = (swapped + .5) / (within + 1e6);
            jumps_ = (jumped + .5) / (along + 3e6);
            double all = 0;
            for (double x : drawn) all += x;
            for (size_t z = 0; z < kLevels; ++z) usual_[z] = .5 * (drawn[z] + drawn[kLevels - 1 - z]) / all;
        }
    }

    // What the map says about a site. The labels of its own molecules are the evidence, the map is the prior
    void place(Site& s, double no_labels, bool in_tumor_loh = false) const {
        const Window& w = *s.window;
        const int64_t mid = w.from - 1000;
        std::array<double, kLevels> prior = usual_;
        double odds = 0;  // that the labels mean nothing here
        if (!bin_.empty()) {
            size_t k = bin_.size();
            bool own = false;
            if (const auto it = where_.find(w.block); w.block >= 0 && it != where_.end()) {
                const auto [a, b] = it->second;
                k = static_cast<size_t>(std::lower_bound(bin_.begin() + static_cast<ptrdiff_t>(a), bin_.begin() + static_cast<ptrdiff_t>(b), mid, [](const Bin& q, int64_t v) { return q.at < v; }) - bin_.begin());
                if (k == b) --k;
                if (k > a && std::llabs(bin_[k - 1].at - mid) < std::llabs(bin_[k].at - mid)) --k;
                own = !s.no_labels();
                odds = std::min(.999, meaningless_[k]) / (1 - std::min(.999, meaningless_[k]));
            } else {
                auto y = std::lower_bound(by_place_.begin(), by_place_.end(), std::make_pair(w.chrom, mid), [&](size_t q, const auto& v) { return std::make_pair(bin_[q].chrom, bin_[q].at) < v; });
                if (y == by_place_.end() || bin_[*y].chrom != w.chrom) y = y == by_place_.begin() ? by_place_.end() : y - 1;
                if (y != by_place_.end() && bin_[*y].chrom == w.chrom) k = *y;
            }
            if (k < bin_.size() && !in_tumor_loh)
                for (size_t z = 0; z < kLevels; ++z) prior[z] = (1 - kWrong) * (own ? share_[k][z] : .5 * (share_[k][z] + share_[k][kLevels - 1 - z])) + kWrong * usual_[z];
        }
        if (in_tumor_loh) {
            prior.fill(1e-6);
            prior[0] = prior[kLevels - 1] = .5;
        }
        // the normal has both copies alike, unless molecules of one go missing, in the tumour as well
        const double a = s.depth[1][1], b = s.depth[1][2];
        const double unlike = a + b > 0 ? 1 / (1 + std::exp(-(std::log(missing_ / (1 - missing_)) + std::lgamma(a + 1) + std::lgamma(b + 1) - std::lgamma(a + b + 2) + (a + b) * M_LN2))) : 0;
        s.normal_share = (1 - unlike) * .5 + unlike * (a + 1) / (a + b + 2);
        std::array<double, kLevels> here = prior;
        for (double& x : here) x = (1 - unlike) * x + unlike / kLevels;
        double log_p[kLevels], most = kNo, all = 0;
        int labels = 0;
        for (int z = 0; z < kLevels; ++z) {
            log_p[z] = 0;
            for (size_t v = 0; v < 3; ++v) {
                const double p = share_of(z), e = wrong_[v];
                log_p[z] += s.votes[0][v] * std::log(p * (1 - e) + (1 - p) * e) + s.votes[1][v] * std::log((1 - p) * (1 - e) + p * e);
            }
            most = std::max(most, log_p[z]);
        }
        for (const auto& c : s.votes)
            for (int x : c) labels += x;
        std::array<double, kLevels> after;
        for (size_t z = 0; z < kLevels; ++z) all += after[z] = here[z] * std::exp(log_p[z] - most);
        const double nothing = s.no_labels() ? 0 : (no_labels + odds) * std::exp(std::min(300., -labels * M_LN2 - most - std::log(all)));
        s.labelled = points(after, s, -std::log1p(nothing));
        s.unlabelled = points(prior, s, nothing > 0 ? std::log(nothing) - std::log1p(nothing) : kNo);
    }

  private:
    static constexpr int kLevels = 41;      // of the share of the first copy
    static constexpr double kWrong = 1e-3;  // chance that a place differs from what lies around it
    using Both = std::array<double, 2 * kLevels>;  // labels that mean what they say, labels that mean nothing
    struct Step {
        double distance, jump, swap;
        bool new_block;
    };
    std::vector<Bin> bin_;
    std::map<int64_t, std::pair<size_t, size_t>> where_;
    std::vector<size_t> by_place_;
    std::vector<std::array<double, kLevels>> share_;
    std::vector<double> meaningless_;
    std::array<double, kLevels> usual_{};
    double swaps_ = 1e-6, jumps_ = 3e-7, missing_ = .03, wrong_[3] = {.02, .01, .003};
    static constexpr double bad_ = .01;     // of the blocks: only a tumour that has lost copies could tell
    // Molecules of one copy can go missing, those of the tumour like those of the normal: the first share of what is left
    // where both copies are equal
    static constexpr int kMissing = 11;
    static double seen_of_equal(int m) { return m ? .1 * m - .05 : .5; }

    static size_t at(int unreliable, int z) { return static_cast<size_t>(unreliable * kLevels + z); }
    static double share_of(int z) { return std::clamp(z / (kLevels - 1.), .002, .998); }

    // A distribution over the levels as two points at most: the nearest are joined first
    static Shares points(const std::array<double, kLevels>& p, const Site& s, double log_all) {
        struct Point {
            double w, at;
        };
        std::vector<Point> v;
        double all = 0;
        for (double x : p) all += x;
        for (int z = 0; z < kLevels; ++z)
            if (p[static_cast<size_t>(z)] > 1e-6 * all) v.push_back({p[static_cast<size_t>(z)] / all, share_of(z)});
        const double depth = std::max(20, s.depth[0][0] + s.depth[0][1] + s.depth[0][2]);
        while (v.size() > 1) {
            size_t b = 0;
            double least = 1e300;
            for (size_t i = 0; i + 1 < v.size(); ++i) {
                const double d = v[i + 1].at - v[i].at, c = v[i].w * v[i + 1].w / (v[i].w + v[i + 1].w) * d * d;
                if (c < least) {
                    least = c;
                    b = i;
                }
            }
            const double q = std::clamp(v[b].at, .02, .98);
            if (v.size() <= 2 && least * depth / (2 * q * (1 - q)) > .05) break;
            v[b].at = (v[b].at * v[b].w + v[b + 1].at * v[b + 1].w) / (v[b].w + v[b + 1].w);
            v[b].w += v[b + 1].w;
            v.erase(v.begin() + static_cast<ptrdiff_t>(b) + 1);
        }
        Shares out;
        for (const Point& x : v) {
            out.at[out.n] = x.at;
            out.log_weight[out.n++] = std::log(x.w) + log_all;
        }
        return out;
    }
};

}  // namespace solvus::gap
