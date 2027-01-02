#pragma once
// The allele fractions of a tumour's somatic mutations, given the copies of every segment: a clone that all cells belong to,
// whose mutations lie on any number of the copies, and smaller ones with one mutated copy. Calls need a least number of
// molecules, so every law is conditional on that.
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace solvus::mutations {

// Sum from the two ends of the count support toward the observed boundary.
// At j the running totals are divided by P(X=j), and by a binary scale.
// A term may be tiny or huge; the probability of one side is never found
// by subtracting its complement from one.
struct CountSide {
    double mass = 1., first = 0., unit = 1.;
    int64_t scale = 0;
    void add(double ratio, double count) {
        constexpr double room = 0x1p512;
        if (mass > room || mass < 1. / room) {
            int e;
            mass = std::frexp(mass, &e);
            first = std::ldexp(first, -e);
            scale += e;
            unit = scale > std::numeric_limits<double>::digits - std::numeric_limits<double>::min_exponent
                       ? 0. : std::ldexp(1., -static_cast<int>(scale));
        }
        mass = unit + ratio * mass;
        first = count * unit + ratio * first;
    }
    double log_mass() const { return std::log(mass) + static_cast<double>(scale) * std::log(2.); }
};
struct Seen {  // of a count: the logarithm of the chance of m or more, the chance of fewer, and their mean times that chance
    double log_enough = 0, fewer = 0, first = 0;
};
Seen seen(double n, double p, int m, double conc);

struct Mixture {
    std::vector<double> ccf, weight;       // of every clone, that of all cells first
    std::vector<double> of_clone, copies;  // of every mutation: how many cells its likeliest clone has, and the mutated copies there
    double ll = 0, bic = 0, evidence = 0;  // evidence: if any share of the calls may be inherited variants that the normal's reads miss
    bool converged = true;
    int steps = 0;
};
// major and minor: mean copies of either parental chromosome, of every segment. Up to `exact` copies in all, any whole number
// of them may carry a mutation; beyond, one or all. ccf and weight: clones to begin with besides none, that of all cells first
Mixture fit(const std::vector<int32_t>& segment, const std::vector<int32_t>& depth, const std::vector<int32_t>& alt, const std::vector<double>& major,
            const std::vector<double>& minor, double purity, double conc, int most_steps, int exact, const std::vector<double>& ccf, const std::vector<double>& weight, int threads);

}  // namespace solvus::mutations
