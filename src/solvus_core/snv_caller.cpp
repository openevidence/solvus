#if defined(__GLIBC__)
#include <malloc.h>
#endif
#ifdef SOLVUS_HAVE_HTSLIB
#include "solvus_core/snv_caller.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

#include "solvus_core/regions.hpp"
#include "solvus_core/vcf_priors.hpp"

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
        "ARTIFACT_MAPQ",   "ARTIFACT_MAPQ", "ARTIFACT_MAPQ", "ARTIFACT_STRAND", "ARTIFACT_ORIENT",
        "ARTIFACT_END"};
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

static_assert(sizeof(SnvCall::chance) / sizeof(float) == noise::kExplanations + noise::kNoiseClasses);

// what the inherited copies of the molecules say for an explanation. Errors and artifacts follow one copy in half of all cases
double said_for(int explanation, const CopyGain& g, bool single_lib = false) {
    using namespace noise;
    const auto half = [&](float a) { return std::max(a, g.none) + std::log1p(std::exp(-std::abs(static_cast<double>(a) - static_cast<double>(g.none)))) - M_LN2; };
    switch (explanation) {
        case kSomatic:
        case kMirrorT:
        case kYoung: return g.fresh;
        case kHet: return g.inherited;
        case kHom: return g.none;
        case kMosaic: return g.shared;
        case kArtBoth: return half(g.shared);
        case kCopies: return single_lib ? static_cast<double>(g.shared) : half(g.shared);
        default: return half(g.fresh);
    }
}


inline void infer_tumor_only_segments_cpp(const std::vector<SnvInterval>& sorted, noise::Evidence& ev,
                                          const TumorOnlyConfig& to_cfg, std::vector<SnvReport::HetObs>& out_hets) {
    int max_seg = 0;
    for (const auto& iv : sorted) max_seg = std::max(max_seg, iv.segment);
    const size_t n_segs = static_cast<size_t>(max_seg + 1);
    std::vector<std::string> seg_ch(n_segs);
    std::vector<double> seg_bp(n_segs, 0.0);
    for (const auto& iv : sorted) {
        if (iv.segment >= 0) {
            const size_t si = static_cast<size_t>(iv.segment);
            seg_ch[si] = iv.chrom;
            seg_bp[si] += static_cast<double>(std::max<int64_t>(0, iv.end - iv.start));
        }
    }
    struct SnpObs { int k, n; };
    std::vector<std::vector<SnpObs>> seg_hets(n_segs);
    std::vector<int> seg_hom_cnt(n_segs, 0);
    std::vector<double> seg_dp_sum(n_segs, 0.0);
    std::vector<int> seg_dp_cnt(n_segs, 0);
    for (const noise::Site& s : ev.sites) {
        const int kt = s.k[0], nt_d = kt + s.r[0];
        if (nt_d < 14 || s.copy > 0 || (s.cell % 4) != 0 || s.o[0] > 0 || s.in_pon) continue;
        const size_t si = static_cast<size_t>(std::clamp<int32_t>(s.seg, 0, max_seg));
        seg_dp_sum[si] += static_cast<double>(nt_d);
        ++seg_dp_cnt[si];
        const double vf = static_cast<double>(kt) / nt_d;
        if (vf >= .16 && vf <= .84 && s.fwd >= 2 && s.rev >= 2) {
            seg_hets[si].push_back({kt, nt_d});
            out_hets.push_back({s.seg, s.pos, nt_d, kt});
        } else if (vf >= .88 && s.fwd >= 2 && s.rev >= 2) {
            ++seg_hom_cnt[si];
        }
    }
    // Smooth 3-segment neighborhood on same chromosome (~3 Mb window) for rock-solid LOH & BAF MLE!
    std::vector<double> hom_dens;
    for (size_t si = 0; si < n_segs; ++si)
        if (seg_bp[si] >= 400000.0 && seg_hom_cnt[si] >= 25)
            hom_dens.push_back(seg_hom_cnt[si] / (seg_bp[si] / 1e6));
    double med_hd = 0.0;
    if (!hom_dens.empty()) {
        std::sort(hom_dens.begin(), hom_dens.end());
        med_hd = hom_dens[hom_dens.size() / 2];
    }
    if (to_cfg.seg_mu.size() != n_segs) {
        to_cfg.seg_mu.assign(n_segs, .5);
        to_cfg.seg_is_loh.assign(n_segs, 0);
    }
    ev.seg_mu = to_cfg.seg_mu;
    ev.seg_is_loh = to_cfg.seg_is_loh;
    constexpr int kMuGrid = 39;  // 0.50 .. 0.88 step 0.01
    constexpr double kKap = 60.0;
    for (size_t si = 0; si < n_segs; ++si) {
        double bp_w = 0, hom_w = 0, het_w = 0;
        std::vector<SnpObs> pool;
        for (int d = -1; d <= 1; ++d) {
            const int j = static_cast<int>(si) + d;
            if (j < 0 || static_cast<size_t>(j) >= n_segs) continue;
            const size_t sj = static_cast<size_t>(j);
            if (seg_ch[sj] != seg_ch[si] || seg_bp[sj] < 200000.0) continue;
            bp_w += seg_bp[sj];
            hom_w += seg_hom_cnt[sj];
            het_w += static_cast<double>(seg_hets[sj].size());
            pool.insert(pool.end(), seg_hets[sj].begin(), seg_hets[sj].end());
        }
        const double hd = bp_w > 0 ? hom_w / (bp_w / 1e6) : 0.0;
        if (hom_w == 0 && pool.empty()) continue;  // segment not in this chunk: preserve earlier chunk's fit!
        if (bp_w >= 500000.0 && hom_w >= 40.0 && med_hd >= 80.0 && hd >= .40 * med_hd &&
            (het_w / std::max(1.0, het_w + hom_w)) < .22) {
            ev.seg_is_loh[si] = 1;
            ev.seg_mu[si] = .995;
            continue;
        }
        if (pool.size() < 30) continue;
        double ll_tot[kMuGrid] = {};
        for (int g = 0; g < kMuGrid; ++g) {
            const double mu = .50 + .01 * g, a_g = kKap * mu, b_g = kKap * (1.0 - mu);
            const double gl_ab = noise::gamma_log(kKap) - noise::gamma_log(a_g) - noise::gamma_log(b_g);
            double s_ll = 0;
            for (const SnpObs& o : pool) {
                const double nv = o.n, kv = o.k, rv = o.n - o.k;
                const double nrm = gl_ab - noise::gamma_log(nv + kKap);
                const double l1 = nrm + noise::gamma_log(kv + a_g) + noise::gamma_log(rv + b_g);
                const double l2 = nrm + noise::gamma_log(rv + a_g) + noise::gamma_log(kv + b_g);
                const double lu = -std::log(nv + 1.0);
                const double mx = std::max({l1, l2, lu});
                s_ll += mx + std::log(.47 * std::exp(l1 - mx) + .47 * std::exp(l2 - mx) + .06 * std::exp(lu - mx));
            }
            ll_tot[g] = s_ll;
        }
        int best_g = 0;
        for (int g = 1; g < kMuGrid; ++g)
            if (ll_tot[g] > ll_tot[best_g]) best_g = g;
        if (best_g >= 4 && ll_tot[best_g] - ll_tot[0] >= 15.0)
            ev.seg_mu[si] = .50 + .01 * best_g;
    }
    ev.seg_dp.assign(n_segs, 0.0);
    for (size_t si = 0; si < n_segs; ++si)
        if (seg_dp_cnt[si] >= 8) ev.seg_dp[si] = seg_dp_sum[si] / static_cast<double>(seg_dp_cnt[si]);
    to_cfg.seg_mu = ev.seg_mu;
    to_cfg.seg_is_loh = ev.seg_is_loh;
}

// candidate sites that a model learns from; a genome that holds more is read in parts
constexpr double kSitesToLearnFrom = 4e6;

}  // namespace

std::vector<SnvCall> call_snvs(const std::string& tumour, const std::string& normal, const std::string& fasta,
                               const std::vector<SnvInterval>& intervals, int threads, SnvReport& report,
                               const TumorOnlyConfig& to_cfg) {
    const std::vector<SnvInterval> sorted = in_order(intervals);
    const std::vector<noise::Interval> regions = joined(sorted);
    const bool has_normal = !normal.empty();
    noise::CnvBinTable cnv_bins;
    {
        constexpr int64_t kBinBp = 10000;
        std::vector<noise::CnvBinSpec> specs;
        for (const SnvInterval& iv : sorted) {
            const int64_t L = iv.end - iv.start;
            if (L <= 0) continue;
            const int64_t nb = (L + kBinBp - 1) / kBinBp;
            for (int64_t bi = 0; bi < nb; ++bi) {
                const int64_t s0 = iv.start + bi * kBinBp;
                const int64_t e0 = std::min(iv.end, s0 + kBinBp);
                specs.push_back({iv.segment, iv.chrom, s0, e0});
            }
        }
        cnv_bins.init(std::move(specs));
    }
    std::vector<SnvCall> out;
    std::unique_ptr<noise::NoiseField> field;
    // The first part of the evidence teaches the model; the parts that a large genome has beyond it are judged by what
    // was learned.
    noise::collect(tumour, normal, fasta, regions, threads, kSitesToLearnFrom, [&](noise::Collected& c) {
        c.evidence.has_normal = has_normal;
        if (!has_normal) {
            VcfPriorTable chunk_priors;
            if (!to_cfg.germline_vcf.empty() || !to_cfg.pon_vcf.empty()) {
                std::vector<VcfPriorEntry> keys;
                keys.reserve(c.evidence.sites.size());
                for (const noise::Site& s : c.evidence.sites) {
                    const std::string& ch = c.evidence.chroms[static_cast<size_t>(s.chrom)];
                    keys.push_back({ch, s.pos, std::string(1, "ACGT"[s.ref]), std::string(1, "ACGT"[s.alt]), 0.f});
                }
                if (!to_cfg.germline_vcf.empty()) query_vcf_entries_for_keys(to_cfg.germline_vcf, keys, true, 0.05f, chunk_priors.germ);
                if (!to_cfg.pon_vcf.empty()) query_vcf_entries_for_keys(to_cfg.pon_vcf, keys, false, 1.0f, chunk_priors.pon);
            }
            for (noise::Site& s : c.evidence.sites) {
                const std::string& ch = c.evidence.chroms[static_cast<size_t>(s.chrom)];
                s.seg = segment_of(sorted, ch, s.pos);
                if (!chunk_priors.germ.empty() || !chunk_priors.pon.empty()) {
                    const char rb[2] = {"ACGT"[s.ref], 0}, ab[2] = {"ACGT"[s.alt], 0};
                    if (const auto* ge = chunk_priors.find_germ(ch, s.pos, rb, ab)) s.pop_af = ge->af;
                    if (chunk_priors.has_pon(ch, s.pos, rb, ab)) s.in_pon = true;
                }
            }
            infer_tumor_only_segments_cpp(sorted, c.evidence, to_cfg, report.to_hets);
        }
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
        if (report.shared.empty()) {
            const size_t sl = has_normal ? 1 : 0;
            report.shared.assign(c.evidence.shared[sl].begin(), c.evidence.shared[sl].end());
        }
        const int first_contig = static_cast<int>(report.contigs.size());
        report.contigs.insert(report.contigs.end(), c.evidence.chroms.begin(), c.evidence.chroms.end());
        // somatic events per alternative allele examined
        const double prior = std::clamp(field->fit.somatic / std::max(1.0, 3 * field->fit.positions), 1e-12, .5);
        for (size_t i = 0; i < post.size(); ++i) {
            const noise::Site& s = c.evidence.sites[i];
            const double p = s.event[0] ? static_cast<double>(post[i].p[noise::kSomatic]) : 0.0;
            if (p + static_cast<double>(post[i].p[noise::kHet]) + post[i].p[noise::kHom] >= .5)
                report.variants.push_back({s.pos, first_contig + s.chrom, static_cast<int>(s.alt)});
            if (has_normal) {
                const double sure = static_cast<double>(post[i].p[noise::kHet]);
                if (sure >= .5 && s.k[1] && s.r[1]) {
                    report.splits.push_back(
                        {s.pos, first_contig + s.chrom, {s.k[1], s.r[1]}, sure, 3 * c.evidence.error[1]});
                    const int n_dp = s.k[1] + s.r[1], t_dp = s.k[0] + s.r[0];
                    if (n_dp >= 12 && s.k[1] >= 3 && s.r[1] >= 3 && t_dp >= 1) {
                        const std::string& ch_h = c.evidence.chroms[static_cast<size_t>(s.chrom)];
                        report.paired_hets.push_back({segment_of(sorted, ch_h, s.pos), s.pos, t_dp, s.k[0], n_dp});
                    }
                }
            } else {
                if (const double sure = static_cast<double>(post[i].p[noise::kHet]); sure >= .8 && p < .05 && s.k[0] >= 3 && s.r[0] >= 3)
                    report.splits.push_back(
                        {s.pos, first_contig + s.chrom, {s.k[0], s.r[0]}, sure, 3 * c.evidence.error[0]});
            }
            const bool to_emit_meta = !has_normal && s.event[0] &&
                                      (s.in_pon || s.pop_af >= 0.f ||
                                       static_cast<double>(post[i].p[noise::kHet]) + post[i].p[noise::kHom] >= .5);
            const int nt_s = s.k[0] + s.r[0];
            const bool clean_unique = (s.copy == 0) && ((s.cell % 4) == 0) && (10 * s.o[0] < nt_s) &&
                                      (nt_s <= 1.75 * field->usual_tumour_depth());
            const bool to_check_copies = !has_normal && s.event[0] && s.r[0] >= 3 &&
                                         post[i].p[noise::kHet] >= .05f && (p >= 1e-6 || clean_unique);
            if (!(p > std::min(.001, .05 * sound(post[i])) || to_emit_meta || to_check_copies)) continue;
            SnvCall q;
            q.chrom = c.evidence.chroms[static_cast<size_t>(s.chrom)];
            q.pos0 = s.pos;
            q.ref = "ACGT"[s.ref];
            q.alt = "ACGT"[s.alt];
            std::copy_n(post[i].p, noise::kExplanations, q.chance.begin());
            std::copy_n(post[i].kind, noise::kNoiseClasses, q.chance.begin() + noise::kExplanations);
            const Depth t = depth_of(c.evidence, s, 0), n = depth_of(c.evidence, s, 1);
            q.t_alt = t.alt;
            q.t_ref = t.ref;
            q.t_dp = t.alt + t.ref;
            q.n_alt = n.alt;
            q.n_dp = n.alt + n.ref;
            q.vaf = static_cast<double>(q.t_alt) / std::max(1, q.t_dp);
            q.log_bf = -std::log(prior / (1 - prior));
            q.f1r2 = s.f1r2;
            q.f2r1 = s.f2r1;
            q.fwd = s.fwd;
            q.rev = s.rev;
            q.segment = has_normal ? segment_of(sorted, q.chrom, q.pos0) : s.seg;
            q.emit_filtered = to_emit_meta;
            q.single_lib = !has_normal;
            const bool rep_dup = (s.copy > 0) || ((s.cell % 4) > 0) || (10 * s.o[0] >= q.t_dp);
            const size_t si_d = static_cast<size_t>(std::max<int32_t>(0, s.seg));
            const double seg_d = (!has_normal && si_d < c.evidence.seg_dp.size() && c.evidence.seg_dp[si_d] > 0.0)
                                     ? c.evidence.seg_dp[si_d]
                                     : field->usual_tumour_depth();
            const double single_copy_ceil = std::max(1.0, seg_d + 3.0 * std::sqrt(std::max(1.0, seg_d)));
            const double norm_dp = static_cast<double>(q.t_dp) * (field->usual_tumour_depth() / single_copy_ceil);
            q.stack_rate = static_cast<float>(rep_dup ? std::max(field->het_rate_per_bp(), 4.0 * field->stack_rate_at(static_cast<double>(q.t_dp)))
                                                      : field->stack_rate_at(norm_dp));
            q.het_rate = static_cast<float>(field->het_rate_per_bp());
            report.doubtful.push_back({s.pos, first_contig + s.chrom, static_cast<int>(s.alt)});
            out.push_back(std::move(q));
        }
        for (int w = 0; w < 2; ++w) {
            report.no_qual[w] = c.no_qual[w];
            report.unmarked_dups[w] = c.unmarked_dups[w];
            report.est_dup_rate[w] = c.est_dup_rate[w];
        }
        report.tumor_error_rate = c.evidence.error[0];
        report.plain_del_rate = c.plain_del_rate;
        report.median_chunk_k2_rate = c.median_chunk_k2_rate;
    }, &cnv_bins);
    if (cnv_bins.counts) {
        report.depth_bins.reserve(cnv_bins.specs.size());
        for (size_t bi = 0; bi < cnv_bins.specs.size(); ++bi) {
            const auto& sp = cnv_bins.specs[bi];
            report.depth_bins.push_back({
                sp.seg_id, sp.chrom, sp.start0, sp.end0,
                cnv_bins.counts[bi].t_reads.load(std::memory_order_relaxed),
                cnv_bins.counts[bi].n_reads.load(std::memory_order_relaxed),
                static_cast<uint32_t>(cnv_bins.counts[bi].gc.load(std::memory_order_relaxed)),
                static_cast<uint32_t>(cnv_bins.counts[bi].acgt.load(std::memory_order_relaxed)),
                cnv_bins.counts[bi].depth.load(std::memory_order_relaxed),
                cnv_bins.counts[bi].depth2.load(std::memory_order_relaxed),
            });
        }
    }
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
    report.unlisted_het_share = field->unlisted_het_share();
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
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
    return out;
}

void conclude(std::vector<SnvCall>& found, const std::vector<CopyGain>& copies, [[maybe_unused]] double wrong_label) {
    constexpr double kCrypticDup = 2e-4;
    size_t kept = 0;
    for (size_t i = 0; i < found.size(); ++i) {
        SnvCall& c = found[i];
        noise::Posterior q{};
        std::copy_n(c.chance.begin(), noise::kExplanations, q.p);
        std::copy_n(c.chance.begin() + noise::kExplanations, noise::kNoiseClasses, q.kind);
        if (!copies.empty()) {
            double w[noise::kExplanations], most = -1e300, had = 0, has = 0;
            for (int e = 0; e < noise::kExplanations; ++e)
                if (q.p[e] > 0) {
                    double sf = said_for(e, copies[i], c.single_lib);
                    if (c.single_lib && e == noise::kHet) {
                        const double sr = static_cast<double>(c.stack_rate), hr = std::max(1e-9, static_cast<double>(c.het_rate));
                        const double p_psv = std::clamp((sr + kCrypticDup * hr) / (sr + hr), 1e-4, .95);
                        const double a_in = std::log1p(-p_psv) + static_cast<double>(copies[i].inherited),
                                     b_ps = std::log(p_psv) + static_cast<double>(copies[i].fresh),
                                     mx = std::max(a_in, b_ps);
                        sf = mx + std::log(std::exp(a_in - mx) + std::exp(b_ps - mx));
                    }
                    most = std::max(most, w[e] = sf);
                }
            for (int e = 0; e < noise::kExplanations; ++e) {
                had += static_cast<double>(q.p[e]);
                has += w[e] = q.p[e] > 0 ? static_cast<double>(q.p[e]) * std::exp(w[e] - most) : 0;
            }
            for (int e = 0; e < noise::kExplanations; ++e) q.p[e] = static_cast<float>(w[e] * had / has);
        }
        c.post = static_cast<double>(q.p[noise::kSomatic]);
        // written is what would have one chance in twenty of being somatic if its reads looked like those around them; the
        // filter says what speaks against it
        if (!(c.post > .05 * sound(q) || c.emit_filtered)) continue;
        c.filter = c.post >= .5 ? "PASS" : reason(q);
        const double top = std::min(c.post, 1 - 1e-7);
        c.log_bf += std::log(top / (1 - top));
        if (kept != i) found[kept] = std::move(c);
        ++kept;
    }
    found.resize(kept);
}

}  // namespace solvus
#endif
