#include "solvus_core/karyotype.hpp"

#include <algorithm>
#include <cmath>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace solvus::karyotype {
namespace {

// The logarithm of a product, made without one for every factor
struct LogProduct {
    double p = 1, log_p = 0;
    void add(double x) {
        if (!(x > 1e-100 && x < 1e100)) {
            log_p += std::log(std::max(x, 1e-300));
            return;
        }
        p *= x;
        if (p < 1e-200 || p > 1e200) {
            log_p += std::log(p);
            p = 1;
        }
    }
    double value() const { return log_p + std::log(p); }
};

struct Between {  // the two points of a grid around a value, and how near it is to the second
    size_t at = 0;
    double part = 0;
    double operator()(const double* row) const { return row[at] * (1 - part) + row[at + 1] * part; }
};
Between between(const Grid& g, double x) {
    x = std::clamp(x, g.p[0], g.p[g.n - 1]);
    const auto hi = static_cast<size_t>(std::clamp<std::ptrdiff_t>(std::upper_bound(g.p, g.p + g.n, x) - g.p, 1, static_cast<std::ptrdiff_t>(g.n) - 1));
    return {hi - 1, (x - g.p[hi - 1]) / std::max(g.p[hi] - g.p[hi - 1], 1e-15)};
}
double log_outlier(const Outliers& o, double d, double sigma) {
    const double s = std::max(o.least, 3 * sigma);
    return o.log_outlier + o.log_t - std::log(s) - .5 * (o.df + 1) * std::log1p(d * d / (o.df * s * s));
}
const double kLogT4 = std::lgamma(2.5) - std::lgamma(2.) - .5 * std::log(4 * 3.14159265358979323846);
double t4(double d, double sigma) {  // density
    const double u = 1 + d * d / (4 * sigma * sigma);
    return 1 / (sigma * u * u * std::sqrt(u));
}
double above(double x) {  // what Student's t with 4 degrees of freedom has above x >= 0, times two
    const double x2 = x * x, u = 4 + x2, r = u * std::sqrt(u);
    return 2 * (16 + 3 * x2) / (r * (r + x * (6 + x2))) * 2;
}
double density(const Residuals& law, double d, double sigma) {
    if (law.box <= 1e-9) {
        double sum = 0;
        for (size_t k = 0; k < law.ratio.size(); ++k) sum += law.log_w[k] * t4(d, sigma * law.ratio[k]);
        return sum;
    }
    const double scale = sigma / std::sqrt(1 + law.box * law.box / 3), w = law.box * scale;
    const double a = (std::fabs(d) - w) / scale, b = (std::fabs(d) + w) / scale;
    const double inside = a >= 0 ? .5 * (above(a) - above(b)) : 1 - .5 * (above(-a) + above(b));
    return std::max(inside, 0.) / (2 * w);
}
double log_sum(const std::vector<double>& x) {
    const double most = *std::max_element(x.begin(), x.end());
    double sum = 0;
    for (double y : x) sum += std::exp(y - most);
    return most + std::log(sum);
}

}  // namespace

void coarse_grid(const Segments& seg, const Grid& grid, const Outliers& out, const Coarse& c, double* best, double* at, [[maybe_unused]] int threads) {
    const size_t S = seg.n, K = c.states, U = c.levels, P = c.noises, D = c.offsets, M = c.scales, Q = c.quiet;
    // what depends on neither purity nor ploidy: [segment][scale], and [offset] on top
    std::vector<double> inv(S * M), base(S * M), outlier(D * S * M), all_out(D * M, 0.);
    for (size_t s = 0; s < S; ++s)
        for (size_t m = 0; m < M; ++m) {
            const double sigma = std::sqrt(seg.se[s] * seg.se[s] + c.scale[m] * c.scale[m] + c.least_scale * c.least_scale);
            inv[s * M + m] = 1 / (4 * sigma * sigma);
            base[s * M + m] = out.log_inlier + c.log_t4 - std::log(sigma);
            for (size_t d = 0; d < D; ++d) all_out[d * M + m] += outlier[(d * S + s) * M + m] = log_outlier(out, seg.lrr[s] - c.offset[d], sigma) + seg.ll_baf_out[s];
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) collapse(2) num_threads(threads)
#endif
    for (size_t ir = 0; ir < c.purities; ++ir)
        for (size_t ip = 0; ip < c.ploidies; ++ip) {
            const double rho = c.rho[ir], usual = std::log2(std::max(rho * c.psi[ip] + 2 * (1 - rho), 1e-3));
            const auto L = static_cast<size_t>(c.classes[ip]);
            std::vector<double> mu(U), eb(P * K), most(P), by_level(P * L * U), density(U), sums(P * L), ratio(P);
            std::vector<Between> where(K);
            for (size_t u = 0; u < U; ++u) mu[u] = std::log2(std::max(rho * c.copies[u] + 2 * (1 - rho), 1e-3)) - usual;
            for (size_t k = 0; k < K; ++k) where[k] = between(grid, (rho * c.major[k] + 1 - rho) / std::max(rho * c.copies[c.level[k]] + 2 * (1 - rho), 1e-3));
            std::vector<size_t> quiet;
            for (size_t q = 0; q < Q; ++q)
                if (c.allowed[ip * Q + q]) quiet.push_back(q);
            const size_t width = L + quiet.size();
            std::vector<LogProduct> total(D * M * P * width);
            for (size_t s = 0; s < S; ++s) {
                std::fill(by_level.begin(), by_level.end(), 0.);
                for (size_t p = 0; p < P; ++p) {
                    const double* row = c.baf + (p * S + s) * grid.n;
                    double* e = eb.data() + p * K;
                    for (size_t k = 0; k < K; ++k) e[k] = where[k](row);
                    most[p] = *std::max_element(e, e + K);
                    for (size_t k = 0; k < K; ++k) e[k] = std::exp(std::max(e[k] - most[p], -700.));
                    for (size_t l = 0; l < L; ++l)
                        for (size_t k = 0; k < K; ++k) by_level[(p * L + l) * U + static_cast<size_t>(c.level[k])] += e[k] * c.prior[(ip * 3 + l) * K + k];
                }
                for (size_t d = 0; d < D; ++d)
                    for (size_t m = 0; m < M; ++m) {
                        const double v = inv[s * M + m], over = base[s * M + m] - outlier[(d * S + s) * M + m];
                        for (size_t u = 0; u < U; ++u) {
                            const double x = seg.lrr[s] - c.offset[d] - mu[u], y = 1 + x * x * v;
                            density[u] = 1 / (y * y * std::sqrt(y));
                        }
                        for (size_t p = 0; p < P; ++p) {
                            const double r = std::exp(std::min(over + most[p], 700.));
                            LogProduct* to = total.data() + ((d * M + m) * P + p) * width;
                            for (size_t l = 0; l < L; ++l) {
                                const double* b = by_level.data() + (p * L + l) * U;
                                double sum = 0;
                                for (size_t u = 0; u < U; ++u) sum += density[u] * b[u];
                                sums[l] = r * sum;
                                to[l].add(1 + sums[l]);
                            }
                            for (size_t j = 0; j < quiet.size(); ++j) {
                                const size_t q = quiet[j], k = static_cast<size_t>(c.start[q]);
                                const double keep = r * density[static_cast<size_t>(c.level[k])] * eb[p * K + k];
                                to[L + j].add(1 + keep + c.altered[q] * (sums[static_cast<size_t>(c.law[q])] - keep));
                            }
                        }
                    }
            }
            for (size_t d = 0; d < D; ++d) {
                std::vector<double> peak(1 + quiet.size(), -1e300), by_class(L);
                for (size_t m = 0; m < M; ++m)
                    for (size_t p = 0; p < P; ++p) {
                        const LogProduct* of = total.data() + ((d * M + m) * P + p) * width;
                        for (size_t l = 0; l < L; ++l) by_class[l] = of[l].value() + c.log_class[ip * 3 + l];
                        peak[0] = std::max(peak[0], log_sum(by_class) + all_out[d * M + m]);
                        for (size_t j = 0; j < quiet.size(); ++j) peak[1 + j] = std::max(peak[1 + j], of[L + j].value() + all_out[d * M + m]);
                    }
                for (size_t j = 0; j < peak.size(); ++j) {
                    const size_t cell = ((j ? 1 + quiet[j - 1] : 0) * c.purities + ir) * c.ploidies + ip;
                    const double x = peak[j] + c.log_offset[d] + c.log_shape;
                    if (x > best[cell]) best[cell] = x, at[cell] = c.offset[d];
                }
            }
        }
}

Fit with_subclones(const Segments& seg, const Grid& grid, const Outliers& out, const Residuals& given, const Mixed& m, [[maybe_unused]] int threads) {
    const size_t S = seg.n, K = m.states, U = m.levels, E = m.edges, F = m.steps, T = m.totals, C = m.classes, H = m.shares, M = m.scales;
    Residuals law = given;
    for (double& x : law.log_w) x = std::exp(x);
    std::vector<Between> at_state(K), at_point(E * F);
    for (size_t k = 0; k < K; ++k) at_state[k] = between(grid, m.p_state[k]);
    for (size_t n = 0; n < E * F; ++n) at_point[n] = between(grid, m.p_point[n]);
    struct Segment {  // what the allele fractions of one say
        double most = 0;
        std::vector<double> state, point, by_level, gain, loss;  // the last three by class: of a level; of a total and step
    };
    const auto read = [&](size_t s, Segment& x) {
        const double* row = m.baf + s * grid.n;
        x.state.resize(K);
        x.point.resize(E * F);
        x.most = -1e300;
        for (size_t k = 0; k < K; ++k) x.most = std::max(x.most, x.state[k] = at_state[k](row));
        for (size_t n = 0; n < E * F; ++n) x.most = std::max(x.most, x.point[n] = at_point[n](row));
        for (double& y : x.state) y = std::exp(std::max(y - x.most, -700.));
        for (double& y : x.point) y = std::exp(std::max(y - x.most, -700.));
        x.by_level.assign(C * U, 0.);
        x.gain.assign(C * T * F, 0.);
        x.loss.assign(C * T * F, 0.);
        for (size_t c = 0; c < C; ++c) {
            for (size_t k = 0; k < K; ++k) x.by_level[c * U + static_cast<size_t>(m.level[k])] += x.state[k] * m.prior[c * K + k];
            for (size_t e = 0; e < E; ++e)
                for (size_t f = 0; f < F; ++f) {
                    const size_t to = (c * T + static_cast<size_t>(m.total[e])) * F + f;
                    x.gain[to] += x.point[e * F + f] * m.gain[c * E + e];
                    x.loss[to] += x.point[e * F + f] * m.loss[c * E + e];
                }
        }
    };
    struct Depth {  // what its depth says at one noise scale
        std::vector<double> level, point, clonal, own;  // densities; then by class: of the clonal states; of a change in the clone of each size
        std::vector<double> any;                        // by class: of a change in a clone of any size
        double outlier = 0;
    };
    const auto weigh = [&](size_t s, size_t scale, const Segment& x, Depth& y) {
        const double sigma = std::sqrt(seg.se[s] * seg.se[s] + m.scale[scale] * m.scale[scale] + m.least_scale * m.least_scale), t = law.box <= 1e-9 ? std::exp(kLogT4) : 1;
        y.level.resize(U);
        y.point.resize(T * F);
        y.clonal.assign(C, 0.);
        y.any.assign(C, 0.);
        y.own.assign(C * F, 0.);
        for (size_t u = 0; u < U; ++u) y.level[u] = t * density(law, seg.lrr[s] - m.mu_level[u], sigma);
        for (size_t n = 0; n < T * F; ++n) y.point[n] = t * density(law, seg.lrr[s] - m.mu_point[n], sigma);
        y.outlier = std::exp(std::min(700., log_outlier(out, seg.lrr[s], sigma) + seg.ll_baf_out[s] - x.most));
        for (size_t c = 0; c < C; ++c) {
            for (size_t u = 0; u < U; ++u) y.clonal[c] += y.level[u] * x.by_level[c * U + u];
            double* own = y.own.data() + c * F;
            for (size_t n = 0; n < T; ++n)
                for (size_t f = 0; f < F; ++f) {
                    own[f] += y.point[n * F + f] * x.gain[(c * T + n) * F + f];
                    own[F - 1 - f] += y.point[n * F + f] * x.loss[(c * T + n) * F + f];  // the cells that lost a copy are the others
                }
            for (size_t f = 1; f + 1 < F; ++f) y.any[c] += own[f] / static_cast<double>(F - 2);
        }
    };
    const double in = std::exp(out.log_inlier);
    // half of the changed segments are of one clone, whatever its size or if it is all cells, the others of some of the cells
    const auto inside = [&](const Depth& y, size_t c, size_t f, size_t h) { return std::max(1e-300, (1 - m.share[h]) * y.clonal[c] + m.share[h] * .5 * (y.own[c * F + f] + y.any[c])); };
    const size_t cells = C * F * H;
    std::vector<double> total(M * cells);
    double most = 0;
    {
        std::vector<std::vector<LogProduct>> part(M, std::vector<LogProduct>(cells));
        std::vector<Segment> read_(S);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
        {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (size_t s = 0; s < S; ++s) read(s, read_[s]);
            Depth y;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
            for (size_t k = 0; k < M; ++k) {
                for (size_t s = 0; s < S; ++s) {
                    weigh(s, k, read_[s], y);
                    LogProduct* to = part[k].data();
                    for (size_t c = 0; c < C; ++c)
                        for (size_t f = 0; f < F; ++f)
                            for (size_t h = 0; h < H; ++h, ++to) to->add(in * inside(y, c, f, h) + y.outlier);
                }
                for (size_t x = 0; x < cells; ++x) total[k * cells + x] = part[k][x].value();
            }
        }
        for (const Segment& x : read_) most += x.most;
    }
    Fit fit;
    fit.ll = -1e300;
    std::vector<double> weight(cells), by_scale(M);
    for (size_t k = 0; k < M; ++k) {
        std::vector<double> x(total.begin() + static_cast<std::ptrdiff_t>(k * cells), total.begin() + static_cast<std::ptrdiff_t>((k + 1) * cells));
        for (size_t n = 0; n < cells; ++n) x[n] += m.log_class[n / (F * H)] + std::log(std::max(m.size[n / H % F], 1e-300));
        const double all = log_sum(x), ll = all + most - std::log(static_cast<double>(H));
        by_scale[k] = ll;
        if (ll <= fit.ll) continue;
        fit.ll = ll;
        fit.scale = k;
        for (size_t n = 0; n < cells; ++n) weight[n] = std::exp(x[n] - all);
    }
    fit.over_scales = log_sum(by_scale) - std::log(static_cast<double>(M));
    fit.inlier.assign(S, 0.);
    fit.clonal.assign(S * K, 0.);
    fit.subclonal.assign(S * E * F, 0.);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (size_t s = 0; s < S; ++s) {
        Segment x;
        Depth y;
        read(s, x);
        weigh(s, fit.scale, x, y);
        for (size_t c = 0; c < C; ++c) {
            double keep = 0, any = 0;
            std::vector<double> own(F, 0.);
            for (size_t f = 0; f < F; ++f)
                for (size_t h = 0; h < H; ++h) {
                    const double z = inside(y, c, f, h), w = weight[(c * F + f) * H + h] * in / (in * z + y.outlier);
                    fit.inlier[s] += w * z;
                    keep += w * (1 - m.share[h]);
                    own[f] += .5 * w * m.share[h];
                    any += .5 * w * m.share[h] / static_cast<double>(F - 2);
                }
            for (size_t k = 0; k < K; ++k) fit.clonal[s * K + k] += x.state[k] * y.level[static_cast<size_t>(m.level[k])] * m.prior[c * K + k] * keep;
            for (size_t e = 0; e < E; ++e)
                for (size_t f = 0; f < F; ++f) {
                    const double some = f > 0 && f + 1 < F ? any : 0;
                    fit.subclonal[(s * E + e) * F + f] += x.point[e * F + f] * y.point[static_cast<size_t>(m.total[e]) * F + f] * (m.gain[c * E + e] * (own[f] + some) + m.loss[c * E + e] * (own[F - 1 - f] + some));
                }
        }
    }
    return fit;
}

}  // namespace solvus::karyotype
