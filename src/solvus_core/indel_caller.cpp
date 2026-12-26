#ifdef SOLVUS_HAVE_HTSLIB
#include "solvus_core/indel_caller.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <tuple>

#include "solvus_core/indel_model.hpp"
#include "solvus_core/regions.hpp"

namespace solvus {

namespace {

using namespace indel;

// the explanation that keeps an allele from being called, in the vocabulary of the VCF filters
const char* reason(const Model& model, const Allele& y) {
    const double error = static_cast<double>(y.role[kAlone]) + y.role[kBoth] + y.role[kSlip];
    if (y.role[kInherited] > error && y.role[kInherited] > y.role[kStutter]) return "GERMLINE";
    if (y.role[kStutter] > error) return "LOW_EV";
    double part[kSorts];
    model.looks_like(y, part);
    static const char* const name[kSorts] = {"ARTIFACT_MAPQ",   "ARTIFACT_END",   "ARTIFACT_CLIP",   "ARTIFACT_MAPQ",
                                             "ARTIFACT_MAPQ",   "ARTIFACT_BQ",    "ARTIFACT_STRAND", "ARTIFACT_ORIENT",
                                             "ARTIFACT_SHARED", "ARTIFACT_SHARED"};
    return name[std::max_element(part, part + kSorts) - part];
}

// Shares of the somatic variants on the grid of the indel model, by the nearest of its shares below and above
std::array<double, kShares> on_grid(const std::vector<double>& fraction, const std::vector<double>& found) {
    const auto odds = [](double f) {
        return std::log(f / (1 - f));
    };
    std::array<double, kShares> out{};
    double all = 0;
    for (size_t i = 0; i < fraction.size(); ++i) {
        const double x = std::clamp(odds(fraction[i]), odds(kShare[0]), odds(kShare[kShares - 1]));
        int j = 0;
        while (j + 2 < kShares && odds(kShare[j + 1]) <= x) ++j;
        const double up = (x - odds(kShare[j])) / (odds(kShare[j + 1]) - odds(kShare[j]));
        out[static_cast<size_t>(j)] += found[i] * (1 - up);
        out[static_cast<size_t>(j) + 1] += found[i] * up;
        all += found[i];
    }
    for (double& x : out) x = all > 0 ? x / all : 1.0 / kShares;
    return out;
}

// stretches that a model learns from; a genome that holds more is read in parts
constexpr double kStretchesToLearnFrom = 1e6;

}  // namespace

std::vector<IndelCall> call_indels(const std::string& tumour, const std::string& normal, const std::string& fasta,
                                   const std::vector<SnvInterval>& intervals, int threads, const SnvReport& told,
                                   IndelReport& report) {
    const std::vector<SnvInterval> sorted = in_order(intervals);
    const std::vector<noise::Interval> regions = joined(sorted);
    std::vector<std::string> chroms;
    for (const auto& v : regions)
        if (chroms.empty() || chroms.back() != v.chrom) chroms.push_back(v.chrom);
    const auto index = [&](const std::string& c) {
        return static_cast<int>(std::lower_bound(chroms.begin(), chroms.end(), c) - chroms.begin());
    };
    Known known;
    known.reserve(told.variants.size());
    std::vector<int> number;
    for (const std::string& c : told.contigs) number.push_back(index(c));
    for (const auto& a : told.variants)
        known.push_back(known_key(number[static_cast<size_t>(a.contig)], a.pos0, a.base));
    std::sort(known.begin(), known.end());
    Hints hints;
    hints.rate = std::exp(noise::digamma(told.somatic + .5)) /
                 std::max(1.0, told.callable);  // what so many in so many positions tell of a rate of which nothing
                                                // else is known: the mean of its logarithm
    if (told.inherited > 0) hints.inherited = told.inherited;
    hints.share = on_grid(told.fractions, told.found);
    hints.leak = told.tumour_in_normal;
    hints.leak_spread = told.tumour_in_normal_law[0];
    hints.leak_follows = told.tumour_in_normal_law[1];
    hints.usual_ratio = told.tumour_in_normal_law[2];
    hints.ratio_spread = told.tumour_in_normal_law[3];
    hints.splits.reserve(told.splits.size());
    for (const auto& h : told.splits) hints.splits.push_back({noise::genome_place(number[static_cast<size_t>(h.contig)], h.pos0), {h.side[0], h.side[1]}, h.sure, h.wrong});
    std::sort(hints.splits.begin(), hints.splits.end(), [](const noise::Split& a, const noise::Split& b) { return a.at < b.at; });
    if (told.shared.size() == hints.shared.size()) std::copy(told.shared.begin(), told.shared.end(), hints.shared.begin());
    std::vector<Lost> lost;
    for (const auto& v : told.lost) lost.push_back({index(v.chrom), v.start, v.end});
    std::vector<IndelCall> out;
    std::unique_ptr<Model> model;
    // The first part teaches the model; the parts that a large genome has beyond it are judged by what was learned
    collect(tumour, normal, fasta, regions, chroms, known, threads, kStretchesToLearnFrom, [&](Collected&& c) {
        const auto write = [&](const Place& p, const Allele& y, const Further& u, const std::vector<Gap>& gaps) {
            // written is what would have one chance in twenty of being somatic if its molecules looked like those around them
            const double post = y.role[kSomatic], sound = post + y.role[kInherited] + y.role[kStutter];
            if (!(post > .05 * sound)) return;
            IndelCall q;
            q.chrom = chroms[static_cast<size_t>(p.s.chrom)];
            q.post = post;
            q.filter = post >= .5 ? "PASS" : reason(*model, y);
            // Counted are informative molecules: unambiguously supporting alleles for tumor AD/DP,
            // and all informative normal molecules (distinguishing at least one allele) for NDP.
            double n[2] = {0, 0}, n_info[2] = {0, 0}, with[2] = {0, 0}, plain = 0;
            const size_t n_alleles = p.s.allele.size();
            for (const Seen& o : p.s.seen) {
                const size_t sz = p.set(o).size();
                if (sz > 0 && sz < n_alleles) n_info[o.library] += o.n;
                if (sz != 1) continue;
                n[o.library] += o.n;
                with[o.library] += o.n * p.shows(o, y.allele);
                if (!o.library) plain += o.n * p.shows(o, 0);
            }
            const auto whole = [](double x) {
                return static_cast<int>(std::lround(x));
            };
            q.t_dp = whole(n[0]);
            q.t_alt = whole(with[0]);
            q.t_ref = std::min(q.t_dp - q.t_alt, whole(plain));
            q.n_dp = whole(std::max(n[1], n_info[1]));
            q.n_alt = whole(with[1]);
            q.vaf = with[0] / std::max(1.0, n[0]);
            if (const Marks* m = p.marks_of(y.allele)) {
                q.fwd = m->n[0][first_level(kStrand)];
                q.rev = m->n[0][first_level(kStrand) + 1];
                q.f2r1 = m->n[0][first_level(kFirst)];
                q.f1r2 = m->n[0][first_level(kFirst) + 1];
            }
            const double prior = std::clamp(model->rate_of(u.context), 1e-12, .5), top = std::min(post, 1 - 1e-7);
            q.log_bf = std::log(top / (1 - top)) - std::log(prior / (1 - prior));
            const std::string ref(p.s.allele[0]);
            for (const Gap& g : gaps) {
                if (p.s.from + g.at > 0) {
                    const std::string anchor(1, g.at ? base_at(ref, g.at - 1) : p.s.before);
                    q.pos0 = p.s.from + g.at - 1;
                    q.ref = anchor + piece(ref, g.at, g.out);
                    q.alt = anchor + g.in;
                } else {
                    const std::string anchor(1, base_at(ref, g.at + g.out));
                    q.pos0 = 0;
                    q.ref = piece(ref, g.at, g.out) + anchor;
                    q.alt = g.in + anchor;
                }
                q.segment = segment_of(sorted, q.chrom, q.pos0);
                out.push_back(q);
            }
        };
        const size_t count = c.stretch.size();
        if (!model) {
            model = std::make_unique<Model>(threads, std::move(hints), std::move(lost));
            model->learn(std::move(c.stretch), c.totals);
            model->report(write);
        } else {
            model->judge(std::move(c.stretch), write);
        }
        report.stretches += static_cast<double>(count);
        report.somatic += model->events[kSomatic];
        report.normal_only += model->events[kAlone];
        report.both += model->events[kBoth];
        report.tumour_errors += model->events[kSlip];
        // Only the fitted parameters are carried to the next section.
        model->clear_places();
        trim_heap_pages();
    });
    if (model) report.rounds = model->rounds;
    if (!std::isfinite(report.somatic + report.normal_only + report.both + report.tumour_errors))
        throw std::runtime_error(
            "the model of insertions and deletions met an undefined number");  // never told as "no variants"
    std::sort(out.begin(), out.end(), [](const IndelCall& a, const IndelCall& b) {
        return std::tie(a.chrom, a.pos0, a.ref, a.alt, b.post) < std::tie(b.chrom, b.pos0, b.ref, b.alt, a.post);
    });
    out.erase(std::unique(out.begin(), out.end(),
                          [](const IndelCall& a, const IndelCall& b) {
                              return a.chrom == b.chrom && a.pos0 == b.pos0 && a.ref == b.ref && a.alt == b.alt;
                          }),
              out.end());
    return out;
}

}  // namespace solvus
#endif
