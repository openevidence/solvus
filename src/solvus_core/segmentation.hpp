#pragma once
// Cuts a chromosome's bins into stretches of equal depth and allele fraction: the cheapest way to do it, each cut at a price.
#include <algorithm>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace solvus {

// z: residuals of the depths and of the allele fractions, w: weights of the latter. Only starts that may still be the best
// one for a later end are kept
inline std::vector<std::pair<int64_t, int64_t>> cheapest_cuts(const std::vector<double>& z_depth, const std::vector<double>& z_allele, const std::vector<double>& w, double price, int64_t least) {
    const auto m = static_cast<int64_t>(z_depth.size());
    if (m < 2 * least) return {{0, m}};
    struct Sums {
        double depth = 0, depth2 = 0, n = 0, allele = 0, allele2 = 0;
    };
    std::vector<Sums> sum(static_cast<size_t>(m) + 1);
    for (size_t i = 0; i < static_cast<size_t>(m); ++i) {
        const double x = z_depth[i], n = std::max(w[i], 0.), y = n > 0 ? z_allele[i] : 0;
        const Sums& s = sum[i];
        sum[i + 1] = {s.depth + x, s.depth2 + x * x, s.n + n, s.allele + n * y, s.allele2 + n * y * y};
    }
    struct Start {
        int64_t at, last;  // the last end that it may be the best one for
        double cost;       // of all before it
        double with = 0;   // and of the stretch from it to the end at hand
    };
    std::vector<double> cost(static_cast<size_t>(m) + 1, std::numeric_limits<double>::infinity());
    std::vector<int64_t> from(static_cast<size_t>(m) + 1, 0);
    cost[0] = -price;
    std::vector<Start> start{{0, m, -price}};
    for (int64_t end = least; end <= m; ++end) {
        if (end - least >= least) start.push_back({end - least, m, cost[static_cast<size_t>(end - least)]});
        const Sums& b = sum[static_cast<size_t>(end)];
        double best = std::numeric_limits<double>::infinity();
        int64_t best_at = start.front().at;
        for (Start& s : start) {
            const Sums& a = sum[static_cast<size_t>(s.at)];
            const double x = b.depth - a.depth, n = b.n - a.n, y = b.allele - a.allele;
            const double of_depth = std::max((b.depth2 - a.depth2) - x * x / static_cast<double>(end - s.at), 0.);
            const double of_allele = n > 0 ? std::max((b.allele2 - a.allele2) - y * y / std::max(n, 1.), 0.) : 0.;
            s.with = s.cost + (of_depth + of_allele);
            if (s.with + price < best) best = s.with + price, best_at = s.at;
        }
        cost[static_cast<size_t>(end)] = best;
        from[static_cast<size_t>(end)] = best_at;
        // A cheaper way through this end can replace a stretch that goes on beyond it, but not before the rest is long enough
        for (Start& s : start)
            if (s.with > best) s.last = std::min(s.last, end + least - 1);
        std::erase_if(start, [&](const Start& s) { return s.last <= end; });
    }
    std::vector<std::pair<int64_t, int64_t>> cuts;
    for (int64_t end = m; end > 0; end = from[static_cast<size_t>(end)]) cuts.emplace_back(from[static_cast<size_t>(end)], end);
    std::reverse(cuts.begin(), cuts.end());
    return cuts;
}

}  // namespace solvus
