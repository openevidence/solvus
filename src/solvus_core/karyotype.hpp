#pragma once
// How likely the depths and allele fractions of a tumour's segments are under a karyotype: by purity and mean copies over a
// grid, and at one point with segments that only some of the cells have changed. Python prepares the laws; the sums over
// segments, states and noise scales are made here. Every sum is made in one order, whatever the number of threads.
#include <cstddef>
#include <cstdint>
#include <vector>

namespace solvus::karyotype {

// Residuals of the log ratio: Student's t with 4 degrees of freedom, of several scales relative to the segment's own, or
// spread over a box so many scales wide
struct Residuals {
    double box = 0;
    std::vector<double> log_w, ratio;
};
struct Outliers {  // the broad law of segments that follow no karyotype
    double log_inlier = 0, log_outlier = 0, log_t = 0, df = 3, least = 0;
};
struct Segments {
    size_t n = 0;
    const double *lrr = nullptr, *se = nullptr, *ll_baf_out = nullptr;
};
struct Grid {  // allele fractions at which the likelihoods of the counts are known
    size_t n = 0;
    const double* p = nullptr;
};

struct Coarse {
    size_t states = 0, levels = 0, purities = 0, ploidies = 0, noises = 0, quiet = 0, offsets = 0, scales = 0;
    const double *baf = nullptr;                          // [noise][segment][allele fraction]
    const double *major = nullptr, *copies = nullptr;     // [state], [level]
    const int64_t* level = nullptr;                       // of every state
    const double *rho = nullptr, *psi = nullptr;
    const double *prior = nullptr;                        // [ploidy][class][state], not in logarithms
    const int64_t* classes = nullptr;                     // [ploidy]: 1 or 3
    const double* log_class = nullptr;                    // [ploidy][class]
    const double* altered = nullptr;                      // [quiet]
    const int64_t *start = nullptr, *law = nullptr;       // [quiet]: the state of unaltered segments, and the class the others follow
    const uint8_t* allowed = nullptr;                     // [ploidy][quiet]
    const double *offset = nullptr, *log_offset = nullptr;
    const double* scale = nullptr;
    double least_scale = 0, log_t4 = 0, log_shape = 0;
};
// best[1 + quiet][purity][ploidy] and the offset at which it is reached
void coarse_grid(const Segments& seg, const Grid& grid, const Outliers& out, const Coarse& c, double* best, double* at, int threads);

struct Mixed {
    size_t states = 0, levels = 0, edges = 0, steps = 0, totals = 0, classes = 0, shares = 0, scales = 0;
    const double* baf = nullptr;                          // [segment][allele fraction]
    const double *p_state = nullptr, *mu_level = nullptr; // expected allele fraction of a state; expected log ratio of a level
    const int64_t* level = nullptr;
    const double *p_point = nullptr, *mu_point = nullptr; // [edge][step]; [total][step]
    const int64_t* total = nullptr;                       // [edge]: copies of its lower state
    const double *prior = nullptr, *log_class = nullptr;  // [class][state]
    const double *gain = nullptr, *loss = nullptr;        // [class][edge]: a segment of the lower state gains, one of the higher loses
    const double *share = nullptr, *size = nullptr;       // of the changed segments; [step]: how likely the clone has so many cells. First and last step: none, all
    const double* scale = nullptr;
    double least_scale = 0;
};
struct Fit {
    double ll = 0, over_scales = 0;                       // at the best noise scale, and on average over them
    size_t scale = 0;
    std::vector<double> inlier, clonal, subclonal;        // [segment], [segment][state], [segment][edge][step]
};
Fit with_subclones(const Segments& seg, const Grid& grid, const Outliers& out, const Residuals& law, const Mixed& m, int threads);

}  // namespace solvus::karyotype
