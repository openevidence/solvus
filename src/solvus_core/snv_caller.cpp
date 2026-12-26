#ifdef SOLVUS_HAVE_HTSLIB
#include "solvus_core/snv_caller.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

#include "solvus_core/regions.hpp"

namespace solvus {

namespace {

double artifact(const noise::Posterior& q) {
    return static_cast<double>(q.p[noise::kArtBoth]) + q.p[noise::kArtTumour] + q.p[noise::kArtNormal];
}

// the explanation that keeps a site from being called, in the vocabulary of the VCF filters
const char* reason(const noise::Posterior& q) {
    using namespace noise;
    int e = kError;
    const double germline = static_cast<double>(q.p[kHet]) + q.p[kHom];
    if (germline > q.p[e]) e = kHet;
    if (artifact(q) > (e == kHet ? germline : q.p[e])) e = kArtBoth;
    if (e == kError) return "LOW_EV";
    if (e == kHet) return "GERMLINE";
    int k = 0;
    for (int i = 1; i < kNoiseClasses; ++i)
        if (q.kind[i] > q.kind[k]) k = i;
    static const char* const name[kNoiseClasses] = {
        "ARTIFACT_SHARED", "ARTIFACT_BQ",   "ARTIFACT_MAPQ", "ARTIFACT_END",    "ARTIFACT_CLIP",
        "ARTIFACT_MAPQ",   "ARTIFACT_MAPQ", "ARTIFACT_MAPQ", "ARTIFACT_STRAND", "ARTIFACT_ORIENT"};
    return name[k];
}

// molecules of a site that show an allele on a base of quality 10 or more: the depths of the VCF
struct Depth {
    int alt = 0, ref = 0;
};
Depth depth_of(const noise::Evidence& ev, const noise::Site& s, int library) {
    noise::GroupReader g(ev.groups[static_cast<size_t>(s.part)], s.at[library]);
    Depth d;
    while (g.next())
        if (noise::level(ev.code[g.code], noise::kBaseQ) > 0)
            (g.alt ? d.alt : d.ref) += static_cast<int>(g.n);
    return d;
}

// chance of everything but artifacts
double sound(const noise::Posterior& q) {
    double p = 0;
    for (int e = 0; e < noise::kExplanations; ++e)
        if (e != noise::kArtBoth && e != noise::kArtTumour && e != noise::kArtNormal) p += static_cast<double>(q.p[e]);
    return p;
}

// candidate sites that a model learns from; a genome that holds more is read in parts
constexpr double kSitesToLearnFrom = 4e6;

}  // namespace

std::vector<SnvCall> call_snvs(const std::string& tumour, const std::string& normal, const std::string& fasta,
                               const std::vector<SnvInterval>& intervals, int threads, SnvReport& report) {
    const std::vector<SnvInterval> sorted = in_order(intervals);
    const std::vector<noise::Interval> regions = joined(sorted);
    std::vector<SnvCall> out;
    std::unique_ptr<noise::NoiseField> field;
    // The first part of the evidence teaches the model; the parts that a large genome has beyond it are judged by what
    // was learned.
    noise::collect(tumour, normal, fasta, regions, threads, kSitesToLearnFrom, [&](const noise::Collected& c) {
        report.barcoded = c.barcoded;
        if (c.barcoded) return;
        std::vector<noise::Posterior> post;
        if (!field) {
            field = std::make_unique<noise::NoiseField>(c.evidence, threads);
            post = field->run();
            for (int w = 0; w < 2; ++w)
                for (int e = 0; e < noise::kEnds; ++e) {
                    report.copies[w][e] = c.law[w][e].copies;
                    report.pairs[w][e] = c.law[w][e].same_coordinates;
                }
        } else {
            post = field->judge(c.evidence);
        }
        if (report.shared.empty()) report.shared.assign(c.evidence.shared[1].begin(), c.evidence.shared[1].end());
        const int first_contig = static_cast<int>(report.contigs.size());
        report.contigs.insert(report.contigs.end(), c.evidence.chroms.begin(), c.evidence.chroms.end());
        // somatic events per alternative allele examined
        const double prior = std::clamp(field->fit.somatic / std::max(1.0, 3 * field->fit.positions), 1e-12, .5);
        for (size_t i = 0; i < post.size(); ++i) {
            const noise::Site& s = c.evidence.sites[i];
            const double p = s.event[0] ? static_cast<double>(post[i].p[noise::kSomatic]) : 0.0;
            if (p + static_cast<double>(post[i].p[noise::kHet]) + post[i].p[noise::kHom] >= .5)
                report.variants.push_back({s.pos, first_contig + s.chrom, static_cast<int>(s.alt)});
            if (const double sure = static_cast<double>(post[i].p[noise::kHet]); sure >= .5 && s.k[1] && s.r[1])
                report.splits.push_back(
                    {s.pos, first_contig + s.chrom, {s.k[1], s.r[1]}, sure, 3 * c.evidence.error[1]});
            // written is what would have one chance in twenty of being somatic if its reads looked like those around
            // them; the filter says what speaks against it
            if (!(p > .05 * sound(post[i]))) continue;
            SnvCall q;
            q.chrom = c.evidence.chroms[static_cast<size_t>(s.chrom)];
            q.pos0 = s.pos;
            q.ref = "ACGT"[s.ref];
            q.alt = "ACGT"[s.alt];
            q.post = p;
            q.filter = p >= .5 ? "PASS" : reason(post[i]);
            const Depth t = depth_of(c.evidence, s, 0), n = depth_of(c.evidence, s, 1);
            q.t_alt = t.alt;
            q.t_ref = t.ref;
            q.t_dp = t.alt + t.ref;
            q.n_alt = n.alt;
            q.n_dp = n.alt + n.ref;
            q.vaf = static_cast<double>(q.t_alt) / std::max(1, q.t_dp);
            const double top = std::min(p, 1 - 1e-7);
            q.log_bf = std::log(top / (1 - top)) - std::log(prior / (1 - prior));
            q.f1r2 = s.f1r2;
            q.f2r1 = s.f2r1;
            q.fwd = s.fwd;
            q.rev = s.rev;
            q.segment = segment_of(sorted, q.chrom, q.pos0);
            out.push_back(std::move(q));
        }
    });
    if (!field) return out;
    const noise::Fit& fit = field->fit;
    if (!std::isfinite(fit.somatic))
        throw std::runtime_error(
            "the noise model of single bases met an undefined number");  // never told as "no variants"
    report.iterations = fit.iterations;
    report.callable = fit.positions;
    report.somatic = fit.somatic;
    report.private_normal = fit.private_normal;
    report.log_evidence = fit.log_evidence;
    report.population = fit.population;
    report.fractions.assign(noise::kF, noise::kF + noise::kGrid);
    report.found.assign(fit.spectrum.begin(), fit.spectrum.end());
    report.inherited = fit.heterozygous + fit.homozygous;
    report.tumour_in_normal = fit.leak_odds > 0 ? fit.tumour_in_normal : 0;
    report.tumour_in_normal_odds = fit.leak_odds;
    std::copy(fit.leak_law, fit.leak_law + 4, report.tumour_in_normal_law);
    for (int i = 0; i < 3; ++i) {
        report.artifacts[i] = fit.artifacts[i];
        report.error_sites += fit.error_sites[i];
        report.expected_error_sites += fit.expected_error_sites[i];
    }
    for (int w = 0; w < 2; ++w) report.strand_design[w] = fit.design[w][noise::kStrand];
    auto lost = fit.lost;
    std::sort(lost.begin(), lost.end());
    constexpr int64_t kStretch = int64_t{1} << noise::kPlaceBits;
    for (const auto& [chrom, start] : lost) {
        if (!report.lost.empty() && report.lost.back().chrom == chrom && report.lost.back().end == start)
            report.lost.back().end += kStretch;
        else
            report.lost.push_back({chrom, start, start + kStretch});
    }
    const double somatic = fit.somatic / std::max(1.0, fit.positions);
    if (!lost.empty()) report.somatic_where_lost = somatic / (somatic + .5 * fit.heterozygous);
    return out;
}

}  // namespace solvus
#endif
