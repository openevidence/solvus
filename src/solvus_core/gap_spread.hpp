#pragma once
// Places at which as many errors are usual still err by their own measure.
//
// How often molecules show a change at one of them is drawn once for the place, which both libraries read, and once more for
// each library there, from laws of Dirichlet about what is usual for the kind of place and the library. What tells how close
// to the usual they stay is one number, for runs of one base, for repeats of longer units, and for all other changes: it is the
// same for repeats that err once in ten thousand molecules and for those that err in every second one. Two libraries made alike
// share all of what is peculiar to a place, two made by different chemistries nearly none: this, too, is learned from all
// places of the pair. So where one molecule shows an error, however rare, the next ones are the likelier to show it again.
#include "solvus_core/gap_laws.hpp"

namespace solvus::gap {

class Spread {
  public:
    struct LogSum {
        double most = kNo, sum = 0;
        void add(double l) {
            if (l > most) {
                sum = sum * std::exp(most - l) + 1;
                most = l;
            } else {
                sum += std::exp(l - most);
            }
        }
        double log() const { return sum > 0 ? most + std::log(sum) : kNo; }
    };
    static constexpr int kMore = kShares + 1;  // no more changes than usual, or more by each of the shares
    static constexpr int kClasses = 3;
    struct Seen {  // one change at one place, or at many alike where none was seen: how often it is usual, molecules, those that show it
        double usual[2], n[2], weight;
        int shown[2];
        std::array<double, 2> chance;  // that it is a new change, and that it is an inherited one
        double if_new;                 // logarithm of how likely the tumour's molecules are then
        double at_any_share(int l) const { return noise::gamma_log(shown[l] + 1.) + noise::gamma_log(std::max(0., n[l] - shown[l]) + 1.) - noise::gamma_log(n[l] + 2.); }
    };
    struct Law {  // how close to the usual a place stays, for what both libraries see and for each alone
        double of_place = kMost, of_library[2] = {kMost, kMost};
    };

    static int class_of(int kind) { return kind == kPlain ? 2 : kind > kRunGC; }

    void learn(const std::vector<Seen> (&seen)[kClasses], [[maybe_unused]] int threads, bool as_the_normal = false) {
        for (size_t c = 0; c < kClasses; ++c) {
            if (std::none_of(seen[c].begin(), seen[c].end(), [&](const Seen& x) { return as_the_normal ? x.shown[1] > 0 : (x.shown[0] > 0 || x.shown[1] > 0); })) continue;
            if (law_[c].of_place == kMost && law_[c].of_library[0] == kMost && law_[c].of_library[1] == kMost) law_[c] = {kFar, {kFar, kFar}};
            if (as_the_normal) law_[c].of_library[0] = std::max(law_[c].of_library[0], law_[c].of_library[1]);
            double* number[3] = {&law_[c].of_place, &law_[c].of_library[0], &law_[c].of_library[1]};
            const auto told = [&] {
                double sum = 0;
                for (const double* x : number) sum -= .5 * std::pow(std::log(*x / kAsKnown) / kKnownWithin, 2);
                std::vector<double> of(seen[c].size());
                NOISE_OMP(omp parallel for num_threads(threads) schedule(static))
                for (int64_t i = 0; i < static_cast<int64_t>(of.size()); ++i) of[static_cast<size_t>(i)] = seen[c][static_cast<size_t>(i)].weight * log_chance(seen[c][static_cast<size_t>(i)], law_[c]);
                return std::accumulate(of.begin(), of.end(), sum);
            };
            double best = told();
            for (double step = 4; step > 1.1; step = std::sqrt(step))
                for (bool moved = true; moved;) {
                    moved = false;
                    for (size_t idx = 0; idx < 3; ++idx) {
                        double* x = number[idx];
                        for (const double f : {step, 1 / step}) {
                            const double before = *x, before0 = law_[c].of_library[0];
                            const double least = as_the_normal && idx == 1 ? law_[c].of_library[1] : kLeast;
                            *x = std::clamp(before * f, least, kMost);
                            if (as_the_normal && idx == 2) law_[c].of_library[0] = std::max(law_[c].of_library[0], *x);
                            if (const double now = *x == before && law_[c].of_library[0] == before0 ? best : told(); now > best) {
                                best = now;
                                moved = true;
                                break;
                            }
                            *x = before;
                            law_[c].of_library[0] = before0;
                        }
                    }
                }
        }
    }
    const Law& law(int c) const { return law_[c]; }
    void as_usual() {  // before anything is seen: no place errs more than is usual
        for (Law& x : law_) x = {kMost, {kMost, kMost}};
    }

    // How likely each excess of changes is in the tumour and in the normal at once
    using Table = std::array<std::array<float, kMore>, kMore>;  // the tumour's excess first
    struct Chance {
        const Table* table = nullptr;
        double times = 1;  // for any excess
        double operator()(size_t tumour, size_t normal) const { return static_cast<double>((*table)[tumour][normal]) * (tumour || normal ? times : 1); }
    };
    void tabulate(const Laws& laws, [[maybe_unused]] int threads) {
        chance_.assign(static_cast<size_t>(kPlain * kCopies * kSteps), {});
        rare_.assign(static_cast<size_t>(kRare * (2 * kApart + 1)), {});
        const int repeats = kPlain * kCopies;
        NOISE_OMP(omp parallel for num_threads(threads) schedule(dynamic, 1))
        for (int cell = 0; cell < repeats + static_cast<int>(rare_.size()); ++cell) {
            if (cell >= repeats) {
                const int k = cell - repeats, apart = k % (2 * kApart + 1) - kApart;
                const double usual = std::exp2(-1 - k / (2 * kApart + 1));
                fill(rare_[static_cast<size_t>(k)], {std::min(.5, usual * std::exp2(.5 * apart)), std::min(.5, usual * std::exp2(-.5 * apart))}, law_[2]);
                continue;
            }
            for (int k = 0; k < kSteps; ++k)
                if (k != kSame) fill(chance_[static_cast<size_t>(cell * kSteps + k)], {laws.usual(0, cell / kCopies, cell % kCopies)[k], laws.usual(1, cell / kCopies, cell % kCopies)[k]}, law_[class_of(cell / kCopies)]);
        }
    }
    Chance at_repeat(int kind, int copies, int step) const { return {&chance_[static_cast<size_t>((kind * kCopies + copies) * kSteps + step)]}; }
    // Of any other change, by the logarithm of how often either library shows it: in steps of a factor of two, and one that is
    // rarer than the rarest of them has any excess as much more rarely
    Chance of_other(double tumour, double normal) const {
        const double both = -.5 * (tumour + normal) / M_LN2;
        const int k = static_cast<int>(std::lround(std::clamp(both, 1., static_cast<double>(kRare)))), apart = static_cast<int>(std::lround(std::clamp((tumour - normal) / M_LN2, -1. * kApart, 1. * kApart)));
        return {&rare_[static_cast<size_t>((k - 1) * (2 * kApart + 1) + apart + kApart)], std::exp2(std::max(-300., k - both))};
    }

  private:
    static constexpr double kFar = 30, kAsKnown = 100, kKnownWithin = 1, kLeast = 2, kMost = 2e4;  // before anything is seen; within a factor of e
    static constexpr int kFine = 16;                                                   // steps of a sum within one share
    static constexpr int kRare = 24, kApart = 8;  // powers of two: how rare other changes are, and how much rarer in one library
    std::array<Law, kClasses> law_{};
    std::vector<Table> chance_, rare_;

    static double log_rising(double a, int n) {  // of a (a + 1) ..., n factors
        if (n > 8) return noise::gamma_log(a + n) - noise::gamma_log(a);
        double x = 1;
        for (int i = 0; i < n; ++i) x *= a + i;
        return std::log(x);
    }
    // f(factor of the place, its weight), the factor against the usual one: a gamma law
    template <class F>
    static void each_place(double usual, double close, F&& f) {
        if (usual <= 0.) { f(0., 1.); return; }
        const double a = close * usual, step = std::clamp(.7 / std::sqrt(a), .01, .5), norm = a * std::log(a) - noise::gamma_log(a), highest = std::log(.98 / usual);
        double all = 0;
        for (const int way : {1, -1})
            for (int i = way > 0 ? 0 : 1; i < 1000; ++i) {
                const double u = way * i * step;
                if (u > highest || u < -6) break;
                const double w = step * std::exp(norm + a * (u - std::exp(u)));
                if (w < 1e-12 && (way > 0 ? u > 0 : a > 1)) break;
                f(std::exp(u), w);
                all += w;
            }
        if (all < 1) f(0., 1 - all);  // it hardly errs at all
    }
    // Of what is seen, whatever has caused it: a few real changes, which many molecules show, must not pass for errors
    static double log_chance(const Seen& x, const Law& law) {
        LogSum both, normal, any;
        each_place(std::sqrt(x.usual[0] * x.usual[1]), law.of_place, [&](double f, double w) {
            double l[2];
            for (int i = 0; i < 2; ++i) {
                const double k = law.of_library[i], s = std::min(.98, x.usual[i] * f);
                const int others = static_cast<int>(x.n[i]) - x.shown[i];
                l[i] = s > 0 ? log_rising(k * s, x.shown[i]) + log_rising(k * (1 - s), others) - log_rising(k, x.shown[i] + others) : x.shown[i] ? kNo : 0;
            }
            w = std::log(std::max(w, 1e-300));
            both.add(w + l[0] + l[1]);
            normal.add(w + l[1]);
        });
        const double fresh = std::min(.6, x.chance[0]), born = std::min(.25, x.chance[1]);
        any.add(std::log1p(-fresh - born) + both.log());
        any.add(std::log(std::max(1e-300, fresh)) + x.if_new + normal.log());
        any.add(std::log(std::max(1e-300, born)) + x.at_any_share(0) + x.at_any_share(1));
        return any.log();
    }

    static void fill(Table& t, const std::array<double, 2>& usual, const Law& law) {
        for (auto& row : t) row.fill(0);
        double sum[kMore][kMore] = {};
        // where the shares of the sum lie, the usual changes included
        std::array<std::array<float, kShares * kFine>, 2> log_s, log_not, width;
        for (size_t l = 0; l < 2; ++l)
            for (int k = 0; k < kShares; ++k) {
                const double low = k ? .5 * (kShare[k - 1] + kShare[k]) : .5 * kShare[0], high = k + 1 < kShares ? .5 * (kShare[k] + kShare[k + 1]) : 1;
                for (int j = 0; j < kFine; ++j) {
                    const double s = usual[l] + (1 - usual[l]) * (low + (high - low) * (j + .5) / kFine);
                    const auto i = static_cast<size_t>(k * kFine + j);
                    log_s[l][i] = static_cast<float>(std::log(s));
                    log_not[l][i] = static_cast<float>(std::log1p(-s));
                    width[l][i] = static_cast<float>(std::log((1 - usual[l]) * (high - low) / kFine) - std::log(s) - std::log1p(-s));
                }
            }
        each_place(std::sqrt(usual[0] * usual[1]), law.of_place, [&](double f, double w) {
            double p[2][kMore];
            for (size_t l = 0; l < 2; ++l) {
                const double s = std::min(.98, usual[l] * f), k = law.of_library[l];
                double all = 0;
                std::fill(p[l], p[l] + kMore, 0.);
                if (s > 0) {
                    const double norm = noise::gamma_log(k) - noise::gamma_log(k * s) - noise::gamma_log(k * (1 - s));
                    more_than_usual(static_cast<float>(k * s), static_cast<float>(k * (1 - s)), static_cast<float>(norm), log_s[l].data(), log_not[l].data(), width[l].data(), p[l] + 1);
                    for (int j = 1; j < kMore; ++j) all += p[l][j];
                    if (all > 1)
                        for (int j = 1; j < kMore; ++j) p[l][j] /= all;
                }
                p[l][0] = std::max(0., 1 - all);
            }
            for (int i = 0; i < kMore; ++i)
                for (int j = 0; j < kMore; ++j) sum[i][j] += w * p[0][i] * p[1][j];
        });
        for (size_t i = 0; i < kMore; ++i)
            for (size_t j = 0; j < kMore; ++j) t[i][j] = static_cast<float>(std::max(1e-30, sum[i][j]));
    }
    // Chance of each share by a law of Beta with powers a and b
    GAP_WIDE static void more_than_usual(float a, float b, float norm, const float* log_s, const float* log_not, const float* width, double* out) {
        for (int k = 0; k < kShares; ++k) {
            float sum = 0;
            for (int j = k * kFine; j < (k + 1) * kFine; ++j) {
                const float x = norm + a * log_s[j] + b * log_not[j] + width[j];
                sum += x > -80.f ? quick_exp(x) : 0.f;
            }
            out[k] = static_cast<double>(sum);
        }
    }
};

}  // namespace solvus::gap
