#include "solvus_core/snv_mixture.hpp"

#include <algorithm>
#include <array>
#include <numeric>
#include <stdexcept>
#include <tuple>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace solvus::mutations {
namespace {

double lgam(double x) {
#if defined(__GLIBC__)  // the other one writes its sign where all threads see it
    int sign;
    return ::lgamma_r(x, &sign);
#else
    return std::lgamma(x);
#endif
}
bool overdispersed(double conc) { return conc > 0 && conc < 1e5; }
double log_sum(const double* x, size_t n) {
    const double most = *std::max_element(x, x + n);
    if (most < -1e290) return most;
    double sum = 0;
    for (size_t k = 0; k < n; ++k) sum += std::exp(x[k] - most);
    return most + std::log(sum);
}
constexpr double kNone = -1e300;

struct State {  // copies of the two parental chromosomes, and how many of them may carry a mutation of all cells
    double major, minor;
    std::vector<double> copies;                // one first, if a whole copy is there
    std::vector<std::array<double, 2>> share;  // of every one: for mutations later than the gains, and before them
    double unit;                               // allele fraction of one copy in every tumour cell
};
State state_of(double a, double b, double purity, int exact) {
    State s{a, b, {}, {}, purity / std::max(purity * (a + b) + 2 * (1 - purity), 1e-3)};
    const auto at = [&](double m) {
        for (size_t k = 0; k < s.copies.size(); ++k)
            if (std::fabs(s.copies[k] - m) < 1e-9) return k;
        s.copies.push_back(m);
        s.share.push_back({0, 0});
        return s.copies.size() - 1;
    };
    if (a <= 0) {
        s.share[at(1)] = {1, 1};
        return s;
    }
    const double whole_a = std::floor(a + 1e-9), whole_b = std::floor(b + 1e-9), part = std::max(0., a - whole_a) + std::max(0., b - whole_b);
    if (whole_a >= 1) s.share[at(1)][0] += whole_a + whole_b;
    if (part > 1e-9) s.share[at(part)][0] += part;  // on the copy that only some of the cells have
    s.share[at(a)][1] += 1;
    if (b > 1e-9) s.share[at(b)][1] += 1;
    if (a + b <= exact + 1)
        for (double m = 2; m <= whole_a; ++m) at(m);
    return s;
}

class Fitter {
  public:
    Fitter(const std::vector<int32_t>& segment, const std::vector<int32_t>& depth, const std::vector<int32_t>& alt, const std::vector<double>& major, const std::vector<double>& minor, double purity,
           double conc, int most_steps, int exact, int threads)
        : conc_(conc), most_steps_(most_steps), threads_(threads), total_(static_cast<double>(alt.size())) {
        const size_t n = alt.size();
        const int least = *std::min_element(alt.begin(), alt.end());
        least_ = least >= 2 ? least : 0;
        using Key = std::tuple<double, double, int32_t, int32_t>;
        const auto key = [&](size_t i) { return Key(major[static_cast<size_t>(segment[i])], minor[static_cast<size_t>(segment[i])], depth[i], alt[i]); };
        std::vector<size_t> order(n);
        std::iota(order.begin(), order.end(), size_t{0});
        std::sort(order.begin(), order.end(), [&](size_t x, size_t y) { return key(x) < key(y); });
        row_of.resize(n);
        for (size_t k = 0; k < n; ++k) {
            const size_t i = order[k];
            const Key here = key(i);
            const bool new_state = !k || std::get<0>(key(order[k - 1])) != std::get<0>(here) || std::get<1>(key(order[k - 1])) != std::get<1>(here);
            if (new_state) {
                state_.push_back(state_of(std::get<0>(here), std::get<1>(here), purity, exact));
                first_slot_.push_back(slots_);
                slots_ += state_.back().copies.size();
            }
            const bool new_depth = new_state || depth[i] != depth[order[k - 1]];
            if (new_depth) at_depth_.push_back({static_cast<double>(depth[i]), state_.size() - 1});
            if (new_depth || alt[i] != alt[order[k - 1]]) {
                const double d = depth[i], a = alt[i];
                row_.push_back({a, d, 0, lgam(d + 1) - lgam(a + 1) - lgam(d - a + 1) - (overdispersed(conc_) ? lgam(d + conc_) : 0), at_depth_.size() - 1, state_.size() - 1, 0, 0});
            }
            row_.back().n += 1;
            row_of[i] = row_.size() - 1;
        }
        // Few numbers of molecules occur in each state, and the law of a count is a product of one factor for either number
        const auto number = [&](std::vector<Count>& all, size_t Row::*at, auto&& of) {
            std::vector<size_t> by(row_.size());
            std::iota(by.begin(), by.end(), size_t{0});
            std::sort(by.begin(), by.end(), [&](size_t x, size_t y) { return std::make_tuple(row_[x].state, of(row_[x]), x) < std::make_tuple(row_[y].state, of(row_[y]), y); });
            for (size_t r : by) {
                if (all.empty() || all.back().state != row_[r].state || all.back().n != of(row_[r])) all.push_back({of(row_[r]), row_[r].state});
                row_[r].*at = all.size() - 1;
            }
        };
        number(alts_, &Row::with_alt, [](const Row& x) { return x.alt; });
        number(rests_, &Row::with_rest, [](const Row& x) { return x.depth - x.alt; });
        for (const State& s : state_) {
            widest_ = std::max(widest_, s.copies.size());
            several_ += s.copies.size() > 1;
        }
        // the clone of all cells does not change: the chance of every count for every number of mutated copies
        ll_all_.assign(row_.size() * widest_, kNone);
        seen_all_.assign(at_depth_.size() * widest_, Seen{kNone, 0, 0});
        for (size_t d = 0; d < at_depth_.size(); ++d) {
            const State& s = state_[at_depth_[d].state];
            for (size_t k = 0; k < s.copies.size(); ++k) seen_all_[d * widest_ + k] = enough(at_depth_[d].depth, fraction(s, s.copies[k]));
        }
        for (size_t k = 0; k < widest_; ++k) {
            const auto ll = log_p([&](const State& x) { return x.copies[std::min(k, x.copies.size() - 1)]; });
            for (size_t r = 0; r < row_.size(); ++r)
                if (k < state_[row_[r].state].copies.size()) ll_all_[r * widest_ + k] = ll[r];
        }
        top_.resize(row_.size());
        like_all_.assign(ll_all_.size(), 0.);
        for (size_t r = 0; r < row_.size(); ++r) {
            const double* x = &ll_all_[r * widest_];
            top_[r] = *std::max_element(x, x + widest_);
            for (size_t k = 0; k < state_[row_[r].state].copies.size(); ++k) like_all_[r * widest_ + k] = std::exp(x[k] - top_[r]);
        }
    }

    Mixture best(const std::vector<double>& begin_ccf, const std::vector<double>& begin_weight) {  // of the clones that a fit to much the same copies found
        // Each further clone is begun where it would add most. The mean of f / mixture - 1 over the mutations, times their number,
        // bounds what any clone can add to the logarithm of the likelihood, which is concave in the mixture
        std::vector<double> at(kGrid), gain_ll(row_.size() * kGrid), gain_seen(at_depth_.size() * kGrid);
        for (size_t g = 0; g < kGrid; ++g) at[g] = .06 + .86 * static_cast<double>(g) / (kGrid - 1);
        for (size_t g = 0; g < kGrid; ++g) {
            const Clone c = clone(at[g]);
            for (size_t r = 0; r < row_.size(); ++r) gain_ll[r * kGrid + g] = c.ll[r];
            for (size_t d = 0; d < at_depth_.size(); ++d) gain_seen[d * kGrid + g] = c.seen[d].log_enough;
        }
        std::vector<Theta> start{afresh({})};
        if (begin_ccf.size() > 1) {
            start.push_back(afresh({begin_ccf.begin() + 1, begin_ccf.end()}));
            start.back().weight = begin_weight;
        }
        Fit now = fit(start);
        const double price = std::log(std::max(total_, 2.));
        while (now.ccf.size() <= kGrid) {
            const auto gain = sums(row_.size(), kGrid, [&](size_t r, double* to) {
                const Row& x = row_[r];
                for (size_t g = 0; g < kGrid; ++g)
                    to[g] += x.n * (std::exp(std::clamp(gain_ll[r * kGrid + g] - now.num[r], -50., 50.)) - (least_ ? std::exp(std::clamp(gain_seen[x.at_depth * kGrid + g] - now.den[x.at_depth], -50., 50.)) : 1.));
            });
            const size_t g = static_cast<size_t>(std::max_element(gain.begin(), gain.end()) - gain.begin());
            if (gain[g] <= price) break;
            // from where the others are, with as many mutations in it as is best for them as they are. Or the largest one is two
            double lo = 0, hi = 1;
            for (int it = 0; it < 40; ++it) {
                const double share = .5 * (lo + hi);
                double slope = 0;
                for (size_t r = 0; r < row_.size(); ++r) {
                    const double own = std::exp(std::clamp(gain_ll[r * kGrid + g] - now.num[r], -50., 50.)) - 1, lost = std::exp(std::clamp(gain_seen[row_[r].at_depth * kGrid + g] - now.den[row_[r].at_depth], -50., 50.)) - 1;
                    slope += row_[r].n * (own / (1 + share * own) - (least_ ? lost / (1 + share * lost) : 0.));
                }
                (slope > 0 ? lo : hi) = share;
            }
            Theta from = now.at;
            for (double& w : from.weight) w *= 1 - lo;
            from.weight.push_back(std::max(lo, 1e-6));
            from.ccf.push_back(at[g]);
            std::vector<double> begin(now.ccf.begin() + 1, now.ccf.end());
            std::vector<Theta> tries{from};
            if (!begin.empty()) {
                const auto most = static_cast<size_t>(std::max_element(now.weight.begin() + 1, now.weight.end()) - now.weight.begin() - 1);
                const double middle = begin[most], half = .35 / static_cast<double>(now.ccf.size());
                begin.erase(begin.begin() + static_cast<std::ptrdiff_t>(most));
                begin.push_back(std::max(.06, middle - half));
                begin.push_back(std::min(.92, middle + half));
                tries.push_back(afresh(begin));
            }
            Fit next = fit(tries);
            if (next.bic >= now.bic) break;
            now = std::move(next);
        }
        Mixture out;
        std::vector<double> ccf(row_.size()), copies(row_.size());
        for (size_t r = 0; r < row_.size(); ++r) {
            size_t k = 0;
            for (size_t j = 1; j < now.ccf.size(); ++j)
                if (now.resp[r * now.ccf.size() + j] > now.resp[r * now.ccf.size() + k]) k = j;
            ccf[r] = now.ccf[k];
            const State& s = state_[row_[r].state];
            size_t m = 0;
            for (size_t j = 1; j < s.copies.size(); ++j)
                if (like_all_[r * widest_ + j] * now.at.gamma[first_slot_[row_[r].state] + j] > like_all_[r * widest_ + m] * now.at.gamma[first_slot_[row_[r].state] + m]) m = j;
            copies[r] = k ? 1 : s.copies[m];
        }
        for (size_t r : row_of) out.of_clone.push_back(ccf[r]), out.copies.push_back(copies[r]);
        out.ccf = now.ccf;
        out.weight = now.weight;
        out.ll = now.ll;
        out.bic = now.bic;
        out.converged = now.converged;
        out.steps = now.steps;
        out.evidence = with_inherited(now) - .5 * (now.bic + 2 * now.ll);
        return out;
    }

  private:
    struct Row {
        double alt, depth, n, log_ways;
        size_t at_depth, state, with_alt, with_rest;  // the last two: which of the counts below it has
    };
    struct Count {
        double n;
        size_t state;
    };
    struct AtDepth {
        double depth;
        size_t state;
    };
    struct Law {  // of a count at an allele fraction
        double a = 0, b = 0, norm = 0;
        bool over = false;
        Law() = default;
        Law(double p, double conc) : over(overdispersed(conc)) {
            if (over) a = p * conc, b = (1 - p) * conc, norm = lgam(conc) - lgam(a) - lgam(b);
            else a = std::log(p), b = std::log1p(-p);
        }
        double of_alt(double n) const { return over ? lgam(n + a) : n * a; }
        double of_rest(double n) const { return over ? lgam(n + b) : n * b; }
    };
    struct Clone {
        std::vector<double> ll, like;
        std::vector<Seen> seen;
    };
    struct Theta {
        std::vector<double> weight, ccf, gamma;  // gamma: of every number of mutated copies, by state
        double early = .5;                       // share of the mutations before the gains, if one tells all states
    };
    struct Fit {
        Theta at;
        std::vector<double> ccf, weight, num, den, resp;
        double ll = kNone, bic = 0;
        bool converged = false;
        int steps = 0;
    };
    double conc_;
    int most_steps_, threads_, least_ = 0;
    double total_;
    std::vector<Row> row_;
    std::vector<AtDepth> at_depth_;
    std::vector<State> state_;
    std::vector<size_t> first_slot_, row_of;
    size_t slots_ = 0, widest_ = 1, several_ = 0;
    std::vector<Count> alts_, rests_;
    std::vector<double> ll_all_, like_all_, top_;  // of every row and number of mutated copies: logarithm of its chance, its chance relative to the likeliest, and that one
    std::vector<Seen> seen_all_;

    static constexpr size_t kGrid = 44;  // INFRA: sizes at which a further clone may begin
    template <class F>
    static std::vector<double> sums(size_t n, size_t width, F&& f) {
        std::vector<double> all(width, 0.);
        for (size_t i = 0; i < n; ++i) f(i, all.data());
        return all;
    }
    static double fraction(const State& s, double copies) { return std::clamp(s.unit * copies, 1e-6, .999); }
    Seen enough(double n, double p) const { return least_ ? seen(n, p, least_, overdispersed(conc_) ? conc_ : 0) : Seen{}; }
    template <class F>
    std::vector<double> log_p(F&& copies) const {  // of every row, if so many copies of its state are mutated
        std::vector<Law> law;
        for (const State& s : state_) law.emplace_back(fraction(s, copies(s)), conc_);
        std::vector<double> alt(alts_.size()), rest(rests_.size()), ll(row_.size());
        for (size_t k = 0; k < alt.size(); ++k) alt[k] = law[alts_[k].state].of_alt(alts_[k].n);
        for (size_t k = 0; k < rest.size(); ++k) rest[k] = law[rests_[k].state].of_rest(rests_[k].n);
        for (size_t r = 0; r < ll.size(); ++r) ll[r] = row_[r].log_ways + law[row_[r].state].norm + alt[row_[r].with_alt] + rest[row_[r].with_rest];
        return ll;
    }
    Clone clone(double ccf) const {
        Clone c{log_p([&](const State&) { return ccf; }), {}, std::vector<Seen>(at_depth_.size())};
        c.like.resize(row_.size());
        for (size_t r = 0; r < row_.size(); ++r) c.like[r] = std::exp(std::clamp(c.ll[r] - top_[r], -690., 690.));
        for (size_t d = 0; d < at_depth_.size() && least_; ++d) c.seen[d] = enough(at_depth_[d].depth, fraction(state_[at_depth_[d].state], ccf));
        return c;
    }
    std::vector<double> gamma_of(double early) const {
        std::vector<double> g;
        for (const State& s : state_) {
            double all = 0;
            for (const auto& x : s.share) all += (1 - early) * x[0] + early * x[1];
            for (const auto& x : s.share) g.push_back(((1 - early) * x[0] + early * x[1]) / all);
        }
        return g;
    }
    double likeliest_early(const std::vector<double>& seen) const {
        constexpr double kGolden = .6180339887498949;
        const auto q = [&](double early) {
            const auto g = gamma_of(early);
            double sum = 0;
            for (size_t k = 0; k < g.size(); ++k) sum += seen[k] * std::log(std::max(g[k], 1e-12));
            return sum;
        };
        double lo = .01, hi = .99, c = hi - kGolden * (hi - lo), d = lo + kGolden * (hi - lo), fc = q(c), fd = q(d);
        for (int it = 0; it < 18; ++it) {
            if (fc > fd) hi = d, d = c, fd = fc, c = hi - kGolden * (hi - lo), fc = q(c);
            else lo = c, c = d, fc = fd, d = lo + kGolden * (hi - lo), fd = q(d);
        }
        return .5 * (lo + hi);
    }

    // One step of expectation and maximisation; `at` is told the likelihood and the shares before it
    Theta step(const Theta& now, bool one_for_all, Fit& at) const {
        const size_t K = now.ccf.size(), R = row_.size(), D = at_depth_.size(), W = widest_;
        constexpr double kLeast = 1e-300;
        at.at = now;
        at.ccf = now.ccf;
        at.weight = now.weight;
        std::vector<Clone> small(1);
        for (size_t k = 1; k < K; ++k) small.push_back(clone(now.ccf[k]));
        std::vector<double> like(R * K), found(D * K, 1.);  // chance of a row in every clone, relative to top_; and that enough molecules show it
        for (size_t r = 0; r < R; ++r) {
            const size_t s = row_[r].state, n = state_[s].copies.size();
            const double *x = &like_all_[r * W], *gamma = &now.gamma[first_slot_[s]];
            double all = 0;
            for (size_t k = 0; k < n; ++k) all += gamma[k] * x[k];
            like[r * K] = all;
            for (size_t k = 1; k < K; ++k) like[r * K + k] = small[k].like[r];
        }
        for (size_t d = 0; d < D && least_; ++d) {
            const size_t s = at_depth_[d].state;
            double all = 0;
            for (size_t k = 0; k < state_[s].copies.size(); ++k) all += now.gamma[first_slot_[s] + k] * std::exp(seen_all_[d * W + k].log_enough);
            found[d * K] = all;
            for (size_t k = 1; k < K; ++k) found[d * K + k] = std::exp(small[k].seen[d].log_enough);
        }
        at.num.resize(R);
        at.den.assign(D, 0.);
        at.resp.resize(R * K);
        std::vector<double> missed(D, 0.);  // for every call: one over the chance that enough molecules show a mutation
        for (size_t d = 0; d < D && least_; ++d) {
            double all = 0;
            for (size_t k = 0; k < K; ++k) all += now.weight[k] * found[d * K + k];
            at.den[d] = std::log(std::max(all, kLeast));
            missed[d] = std::min(1 / std::max(all, kLeast), 162754.79141900392);
        }
        // what is seen, and for every call the mutations that too few molecules show
        const size_t per = 1 + K + 2 * K;  // likelihood; mutations of every clone; its mutated and all molecules
        const auto told = sums(R, per + slots_, [&](size_t r, double* to) {
            const Row& x = row_[r];
            const size_t d = x.at_depth, s = x.state;
            double *p = &at.resp[r * K], mix = 0;
            for (size_t k = 0; k < K; ++k) mix += p[k] = now.weight[k] * like[r * K + k];
            mix = std::max(mix, kLeast);
            for (size_t k = 0; k < K; ++k) p[k] /= mix;
            at.num[r] = top_[r] + std::log(mix);
            to[0] += x.n * (at.num[r] - at.den[d]);
            const double unit = state_[s].unit;
            double all = p[0];
            for (size_t k = 0; k < state_[s].copies.size(); ++k) {
                const size_t slot = first_slot_[s] + k;
                const double share = now.weight[0] * now.gamma[slot], no = share * seen_all_[d * W + k].fewer * missed[d];
                to[per + slot] += x.n * (share * like_all_[r * W + k] / mix + no);
                all += no;
            }
            to[1] += x.n * all;
            for (size_t k = 1; k < K; ++k) {
                const double no = now.weight[k] * missed[d], n = p[k] + no * small[k].seen[d].fewer;
                to[1 + k] += x.n * n;
                to[1 + K + 2 * k] += x.n * (p[k] * x.alt + no * small[k].seen[d].first);
                to[2 + K + 2 * k] += x.n * n * x.depth * unit;
            }
        });
        at.ll = told[0];
        Theta next = now;
        double all = 0;
        for (size_t k = 0; k < K; ++k) all += next.weight[k] = std::max(told[1 + k], 1e-6);
        for (double& w : next.weight) w /= all;
        if (several_) {
            const std::vector<double> by_slot(told.begin() + static_cast<std::ptrdiff_t>(per), told.end());
            if (one_for_all) {
                next.early = likeliest_early(by_slot);
                next.gamma = gamma_of(next.early);
            } else {
                for (size_t s = 0; s < state_.size(); ++s) {
                    double sum = 0;
                    for (size_t k = 0; k < state_[s].copies.size(); ++k) sum += next.gamma[first_slot_[s] + k] = by_slot[first_slot_[s] + k] + .5;
                    for (size_t k = 0; k < state_[s].copies.size(); ++k) next.gamma[first_slot_[s] + k] /= sum;
                }
            }
        }
        double here = at.ll;
        for (size_t k = 1; k < K; ++k) {
            if (told[2 + K + 2 * k] <= 1e-6) continue;
            const double mean = std::clamp(told[1 + K + 2 * k] / told[2 + K + 2 * k], .04, .95);
            if (!overdispersed(conc_) || conc_ >= 1e4) {
                next.ccf[k] = mean;
                continue;
            }
            // the mean is not the likeliest value for an overdispersed law: take it if it is better, or else a step of Newton's
            struct Try {
                double at, ll;
                Clone clone;
            };
            const auto attempt = [&](double v) {
                Try t{v, 0, clone(v)};
                std::vector<double> den(D, 0.);
                for (size_t d = 0; d < D && least_; ++d) {
                    double all = now.weight[k] * std::exp(t.clone.seen[d].log_enough);
                    for (size_t j = 0; j < K; ++j)
                        if (j != k) all += now.weight[j] * found[d * K + j];
                    den[d] = std::log(std::max(all, kLeast));
                }
                t.ll = sums(R, 1, [&](size_t r, double* to) {
                    double all = now.weight[k] * t.clone.like[r];
                    for (size_t j = 0; j < K; ++j)
                        if (j != k) all += now.weight[j] * like[r * K + j];
                    *to += row_[r].n * (top_[r] + std::log(std::max(all, kLeast)) - den[row_[r].at_depth]);
                })[0];
                return t;
            };
            const double v0 = now.ccf[k], h = 1e-3;
            Try best = attempt(mean);
            if (!(best.ll > here + 1e-3)) {
                Try up = attempt(std::min(.95, v0 + h)), down = attempt(std::max(.04, v0 - h));
                const double slope = (up.ll - down.ll) / (up.at - down.at), curve = (up.ll - 2 * here + down.ll) / (h * h);
                const bool inside = up.at > v0 && down.at < v0;
                if (up.ll > best.ll) best = std::move(up);
                if (down.ll > best.ll) best = std::move(down);
                if (inside && curve < -1e-6)
                    if (Try t = attempt(std::clamp(v0 - slope / curve, .04, .95)); t.ll > best.ll) best = std::move(t);
            }
            if (best.ll <= here) continue;
            next.ccf[k] = best.at;
            here = best.ll;
            for (size_t r = 0; r < R; ++r) like[r * K + k] = best.clone.like[r];
            for (size_t d = 0; d < D && least_; ++d) found[d * K + k] = std::exp(best.clone.seen[d].log_enough);
        }
        return next;
    }

    // Steps with squared extrapolation
    Theta afresh(const std::vector<double>& begin) const {
        Theta t;
        t.weight.assign(1 + begin.size(), 1. / static_cast<double>(1 + begin.size()));
        t.ccf.assign(1, 1.);
        t.ccf.insert(t.ccf.end(), begin.begin(), begin.end());
        for (const State& s : state_)
            for (size_t k = 0; k < s.copies.size(); ++k) t.gamma.push_back(1. / static_cast<double>(s.copies.size()));
        return t;
    }
    Fit climb(Theta now, bool one_for_all) const {
        const size_t K = now.ccf.size();
        if (one_for_all) now.gamma = gamma_of(now.early);
        Fit best;
        int steps = 0;
        bool converged = false;
        const auto move = [&](const Theta& from) {
            Fit at;
            Theta to = step(from, one_for_all, at);
            const double ll = at.ll;
            ++steps;
            if (ll >= best.ll) best = std::move(at);
            return std::make_pair(std::move(to), ll);
        };
        const auto flat = [&](const Theta& t) {
            std::vector<double> x = t.weight;
            x.insert(x.end(), t.ccf.begin() + 1, t.ccf.end());
            if (several_ && one_for_all) x.push_back(t.early);
            if (several_ && !one_for_all) x.insert(x.end(), t.gamma.begin(), t.gamma.end());
            return x;
        };
        const auto unflat = [&](const std::vector<double>& x) {
            Theta t = now;
            double all = 0;
            for (size_t k = 0; k < K; ++k) all += t.weight[k] = std::max(x[k], 1e-6);
            for (double& w : t.weight) w /= all;
            for (size_t k = 1; k < K; ++k) t.ccf[k] = std::clamp(x[K + k - 1], .04, .95);
            if (several_ && one_for_all) t.gamma = gamma_of(t.early = std::clamp(x[2 * K - 1], .01, .99));
            if (several_ && !one_for_all)
                for (size_t s = 0; s < state_.size(); ++s) {
                    double sum = 0;
                    for (size_t k = first_slot_[s]; k < first_slot_[s] + state_[s].copies.size(); ++k) sum += t.gamma[k] = std::max(x[2 * K - 1 + k], 1e-6);
                    for (size_t k = first_slot_[s]; k < first_slot_[s] + state_[s].copies.size(); ++k) t.gamma[k] /= sum;
                }
            return t;
        };
        while (steps < most_steps_) {
            auto [one, ll0] = move(now);
            if (steps >= most_steps_) break;
            auto [two, ll1] = move(one);
            if (std::fabs(ll1 - ll0) < 1e-4) {
                converged = true;
                break;
            }
            const auto x0 = flat(now), x1 = flat(one), x2 = flat(two);
            double r2 = 0, v2 = 0;
            for (size_t k = 0; k < x0.size(); ++k) {
                const double r = x1[k] - x0[k], v = x2[k] - x1[k] - r;
                r2 += r * r;
                v2 += v * v;
            }
            if (v2 > 1e-16 && r2 > 1e-16 && steps < most_steps_) {
                const double by = std::min(-1., -std::sqrt(r2 / v2));
                std::vector<double> x(x0.size());
                for (size_t k = 0; k < x.size(); ++k) {
                    const double r = x1[k] - x0[k], v = x2[k] - x1[k] - r;
                    x[k] = x0[k] - 2 * by * r + by * by * v;
                }
                auto [far, ll2] = move(unflat(x));
                if (ll2 >= ll1) {
                    now = std::move(far);
                    if (std::fabs(ll2 - ll1) < 1e-4 && std::fabs(ll2 - ll0) < 1e-4) {
                        converged = true;
                        break;
                    }
                    continue;
                }
            }
            now = std::move(two);
        }
        best.steps = steps;
        best.converged = converged;
        best.bic = -2 * best.ll + 2 * static_cast<double>(K - 1) * std::log(std::max(total_, 2.)) + 2 * complexity(best, one_for_all);
        return best;
    }
    // what it costs that the shares of every number of mutated copies are fitted: the likeliest ones against all, equally likely
    double complexity(const Fit& f, bool one_for_all) const {
        if (!several_) return 0;
        const size_t K = f.ccf.size();
        const auto seen = sums(row_.size(), slots_, [&](size_t r, double* to) {
            const size_t s = row_[r].state, n = state_[s].copies.size();
            const double *x = &like_all_[r * widest_], *gamma = &f.at.gamma[first_slot_[s]];
            double all = 0;
            for (size_t k = 0; k < n; ++k) all += gamma[k] * x[k];
            for (size_t k = 0; k < n && all > 0; ++k) to[first_slot_[s] + k] += row_[r].n * f.resp[r * K] * gamma[k] * x[k] / all;
        });
        const auto cost = [](const double* n, size_t of) {
            double all = 0, log_any = 0, log_best = 0;
            for (size_t k = 0; k < of; ++k) all += n[k];
            if (all < 1) return 0.;
            for (size_t k = 0; k < of; ++k) {
                log_any += lgam(n[k] + 1);
                log_best += n[k] * std::log(std::max(n[k] / all, 1e-12));
            }
            log_any += lgam(static_cast<double>(of)) - lgam(all + static_cast<double>(of));
            return std::max(0., log_best - log_any);
        };
        double sum = 0, pooled[2] = {0, 0};
        for (size_t s = 0; s < state_.size(); ++s) {
            const size_t n = state_[s].copies.size();
            if (n < 2) continue;
            const double* x = &seen[first_slot_[s]];
            pooled[0] += x[0];
            for (size_t k = 1; k < n; ++k) pooled[1] += x[k];
            if (!one_for_all) sum += cost(x, n);
        }
        return one_for_all ? cost(pooled, 2) : sum;
    }
    Fit fit(const std::vector<Theta>& begin) const {  // the best from any of these, with the shares of mutated copies told by one number or by state
        const int ways = several_ <= 1 && widest_ <= 2 ? 1 : 2, n = ways * static_cast<int>(begin.size());
        std::vector<Fit> found(static_cast<size_t>(n));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::min(n, threads_)) if (threads_ > 1 && n > 1)
#else
        (void)threads_;
#endif
        for (int i = 0; i < n; ++i) found[static_cast<size_t>(i)] = climb(begin[static_cast<size_t>(i / ways)], i % ways == 0);
        return std::move(*std::min_element(found.begin(), found.end(), [](const Fit& a, const Fit& b) { return a.bic < b.bic; }));
    }

    // Half or all of the molecules show an inherited variant, whatever the tumour is like. Its share of the calls, and how many
    // molecules are misread where all should show it, are at their likeliest values
    double with_inherited(const Fit& f) const {
        double best = f.ll;
        const auto law_of = [&](double p) {
            std::vector<double> lost(at_depth_.size());
            for (size_t d = 0; d < lost.size(); ++d) lost[d] = enough(at_depth_[d].depth, p).log_enough;
            auto x = log_p([&](const State& s) { return p / s.unit; });
            for (size_t r = 0; r < x.size(); ++r) x[r] -= lost[row_[r].at_depth];
            return x;
        };
        const auto half = law_of(.5);
        for (double misread : {.002, .01, .05}) {  // INFRA: between these steps the chance of a count hardly changes
            const auto whole = law_of(1 - misread);
            std::vector<double> over(row_.size());  // against the mixture, less one
            for (size_t r = 0; r < over.size(); ++r) {
                const double x[2] = {half[r], whole[r]};
                over[r] = std::expm1(std::clamp(log_sum(x, 2) - M_LN2 - (f.num[r] - f.den[row_[r].at_depth]), -700., 700.));
            }
            double lo = 0, hi = 1;
            for (int it = 0; it < 40; ++it) {
                const double share = .5 * (lo + hi);
                double slope = 0;
                for (size_t r = 0; r < over.size(); ++r) slope += row_[r].n * over[r] / (1 + share * over[r]);
                (slope > 0 ? lo : hi) = share;
            }
            double ll = f.ll;
            for (size_t r = 0; r < over.size(); ++r) ll += row_[r].n * std::log1p(lo * over[r]);
            best = std::max(best, ll);
        }
        return best;
    }
};

}  // namespace

Seen seen(double n, double p, int m, double c) {
    const double a = c ? p * c : p, b = c ? (1. - p) * c : 1. - p;
    const auto backward = [&](int j) {
        const double left = c ? j - 1. + a : a, right = c ? n - j + b : b;
        return (j * right) / ((n - j + 1.) * left);
    };
    CountSide lo, hi;
    for (int j = 1; j < m; ++j) lo.add(backward(j), j);
    for (int j = static_cast<int>(n); j > m; --j) hi.add(1. / backward(j), 0.);
    const double odds = lo.log_mass() - hi.log_mass() + std::log(backward(m));
    const double z = std::exp(-std::abs(odds));
    const double below = (odds > 0 ? 1. : z) / (1. + z);
    return {-std::max(0., odds) - std::log1p(z), below, below * (lo.first / lo.mass)};
}

Mixture fit(const std::vector<int32_t>& segment, const std::vector<int32_t>& depth, const std::vector<int32_t>& alt, const std::vector<double>& major, const std::vector<double>& minor, double purity,
            double conc, int most_steps, int exact, const std::vector<double>& ccf, const std::vector<double>& weight, int threads) {
    const size_t n = alt.size();
    if (ccf.size() != weight.size()) throw std::invalid_argument("every clone needs a weight");
    if (segment.size() != n || depth.size() != n || major.size() != minor.size()) throw std::invalid_argument("mutations and segments do not fit together");
    for (size_t i = 0; i < n; ++i)
        if (segment[i] < 0 || static_cast<size_t>(segment[i]) >= major.size() || alt[i] < 0 || depth[i] < std::max(1, alt[i])) throw std::invalid_argument("a mutation has an impossible count or segment");
    if (!n || purity <= .01) {
        Mixture none;
        none.ccf = {purity > .01 ? 1. : 0.};
        none.weight = {1};
        none.of_clone.assign(n, 0);
        none.copies.assign(n, 1);
        return none;
    }
    return Fitter(segment, depth, alt, major, minor, purity, conc, std::max(1, most_steps), exact, std::max(1, threads)).best(ccf, weight);
}

}  // namespace solvus::mutations
