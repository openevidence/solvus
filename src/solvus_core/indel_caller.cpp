#if defined(__GLIBC__)
#include <malloc.h>
#endif
#ifdef SOLVUS_HAVE_HTSLIB
#include "solvus_core/indel_caller.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <tuple>

#include "solvus_core/gap_copies.hpp"
#include "solvus_core/gap_model.hpp"
#include "solvus_core/listed.hpp"
#include "solvus_core/regions.hpp"
#include "solvus_core/vcf_priors.hpp"

namespace solvus {

namespace {

using namespace gap;

// The explanation that keeps a gap from being called, in the vocabulary of the VCF filters
const char* reason(const Model& model, const Verdict& v) {
    const double inherited = v.inherited, hidden = model.as_hidden(v), alike = log_sum(model.as_alike(v), v.uneven), spliced = model.as_spliced(v);
    if (spliced > std::max({inherited, hidden, alike})) return "ARTIFACT_SPLICED";
    if (alike > std::max(inherited + std::log(.5), hidden)) return "ARTIFACT_SHARED";
    if (hidden > inherited) return "ARTIFACT_MAPQ";
    return v.pair[0] == v.to || v.pair[1] == v.to ? "GERMLINE" : "LOW_EV";
}

// Molecules of a window that show the new allele, and those that show one of the inherited ones
struct Support {
    int with[2] = {0, 0}, without[2] = {0, 0}, reference = 0, forward = 0, reverse = 0, f1r2 = 0, f2r1 = 0;
};
Support count(const Model& model, const Site& s, const Verdict& v, const std::vector<Already>& new_ones) {
    std::vector<int> is_new(s.text.size() * 4, -1);  // by text, library and strand, as the first group of them tells
    for (size_t i = 0; i < s.group.size(); ++i) {
        const Group& g = s.group[i];
        int& x = is_new[static_cast<size_t>(g.text) * 4 + static_cast<size_t>(g.library * 2 + g.reverse)];
        if (x >= 0) continue;
        float other = std::max(model.likelihood(s, v.own[0], i), model.likelihood(s, v.own[1], i));
        for (const Already& a : new_ones)
            if (a.to != v.to) other = std::max(other, model.likelihood(s, a.to, i));
        x = model.likelihood(s, v.to, i) > other;
    }
    Support n;
    for (const Molecule& m : s.window->molecule) {
        const int text = s.left_of[m.text];
        const bool yes = is_new[static_cast<size_t>(text) * 4 + static_cast<size_t>(m.library * 2 + m.reverse)] == 1;
        (yes ? n.with : n.without)[m.library] += m.n;
        if (m.library) continue;
        if (!yes) {
            n.reference += text == 0 ? m.n : 0;
            continue;
        }
        (m.reverse ? n.reverse : n.forward) += m.n;
        (m.second != m.reverse ? n.f2r1 : n.f1r2) += m.n;
    }
    return n;
}

// The gaps that a window's strings show against the reference, as the VCF writes them
std::vector<VcfPriorEntry> as_written(const std::string& chrom, const Window& w, const std::string& seen) {
    std::vector<VcfPriorEntry> out;
    const std::string& ref = w.text[0];
    for (const Gap& g : fewest_gaps(seen, ref)) {
        const char anchor = g.at ? ref[static_cast<size_t>(g.at) - 1] : w.before;
        out.push_back({chrom, w.from + g.at - 1, anchor + ref.substr(static_cast<size_t>(g.at), static_cast<size_t>(g.gone)), anchor + g.in, 0.f});
    }
    return out;
}

// Of every size of gaps, the share of the inherited ones that a list lacks: many lists have single bases and short gaps alone
std::array<double, 8> unlisted_gaps(const std::vector<Window>& sample, const std::vector<std::string>& chroms, const std::vector<SnvInterval>& sorted, const TumorOnlyConfig& to_cfg) {
    struct One {
        std::vector<VcfPriorEntry> gap;
        AsInherited as;
        bool lost;
        int64_t place;
        size_t size;
    };
    std::vector<One> one;
    std::vector<VcfPriorEntry> keys;
    for (const Window& w : sample) {
        if (!w.stands_out || w.elsewhere) continue;
        std::vector<double> n(w.text.size(), 0.);
        double all = 0;
        for (const Molecule& m : w.molecule) {
            n[m.text] += m.n;
            all += m.n;
        }
        const size_t most = static_cast<size_t>(std::max_element(n.begin() + 1, n.end()) - n.begin());
        if (most >= n.size() || all < 12 || w.text[most].size() == w.text[0].size()) continue;
        const std::string& chrom = chroms[static_cast<size_t>(w.chrom)];
        const int at = segment_of(sorted, chrom, w.from);
        const auto k = static_cast<size_t>(std::max(0, at));
        const bool lost = at >= 0 && k < to_cfg.seg_is_loh.size() && to_cfg.seg_is_loh[k];
        const double mu = at >= 0 && k < to_cfg.seg_mu.size() ? std::clamp(to_cfg.seg_mu[k], .5, .95) : .5;
        one.push_back({as_written(chrom, w, w.text[most]), as_inherited(n[most], all - n[most], mu, .01, lost), lost, static_cast<int64_t>(w.chrom) << 32 | w.from, size_kind(w.text[most].size(), w.text[0].size())});
        keys.insert(keys.end(), one.back().gap.begin(), one.back().gap.end());
    }
    std::sort(keys.begin(), keys.end(), [](const VcfPriorEntry& a, const VcfPriorEntry& b) { return std::tie(a.chrom, a.pos0) < std::tie(b.chrom, b.pos0); });
    VcfPriorTable known;
    if (!keys.empty()) query_vcf_entries_for_keys(to_cfg.germline_vcf, keys, true, 0.05f, known.germ);
    std::array<Listed, 8> list;
    for (const One& x : one)
        list[x.size].add(x.place, x.as, x.lost, std::any_of(x.gap.begin(), x.gap.end(), [&](const VcfPriorEntry& g) { return known.find_germ(g.chrom, g.pos0, g.ref, g.alt) != nullptr; }));
    std::array<double, 8> lacks{};
    for (size_t i = 0; i < 8; ++i) {
        list[i].settle();
        lacks[i] = list[i].overall.lacks_het;
    }
    return lacks;
}

}  // namespace

std::vector<IndelCall> call_indels(const std::string& tumour, const std::string& normal, const std::string& fasta,
                                   const std::vector<SnvInterval>& intervals, int threads, const SnvReport& told,
                                   IndelReport& report, const TumorOnlyConfig& to_cfg) {
    const std::vector<SnvInterval> sorted = in_order(intervals);
    const std::vector<noise::Interval> regions = joined(sorted);
    std::vector<std::string> chroms;
    for (const auto& v : regions)
        if (chroms.empty() || chroms.back() != v.chrom) chroms.push_back(v.chrom);
    const auto index = [&](const std::string& c) { return static_cast<int>(std::lower_bound(chroms.begin(), chroms.end(), c) - chroms.begin()); };
    Known known;
    std::vector<int> number;
    for (const std::string& c : told.contigs) number.push_back(index(c));
    for (const auto& a : told.variants) known.push_back(known_key(number[static_cast<size_t>(a.contig)], a.pos0, a.base));
    std::sort(known.begin(), known.end());
    const bool has_normal = !normal.empty();

    Hints hints;
    hints.has_normal = has_normal;
    hints.leak = told.tumour_in_normal;
    hints.fraction = told.fractions;
    hints.found = told.found;
    for (const auto& v : told.lost) hints.lost.push_back({index(v.chrom), v.start, v.end});
    if (!has_normal && !to_cfg.seg_is_loh.empty()) {
        for (const auto& iv : sorted)
            if (iv.segment >= 0 && static_cast<size_t>(iv.segment) < to_cfg.seg_is_loh.size() && to_cfg.seg_is_loh[static_cast<size_t>(iv.segment)])
                hints.tumor_loh.push_back({index(iv.chrom), iv.start, iv.end});
    }

    threads = std::max(1, threads);
    std::vector<std::vector<noise::Interval>> asked(chroms.size());
    for (const auto& r : regions) asked[static_cast<size_t>(index(r.chrom))].push_back(r);
    std::vector<std::pair<uint64_t, size_t>> order;  // of the doubtful bases
    for (const auto& a : told.doubtful) order.push_back({known_key(number[static_cast<size_t>(a.contig)], a.pos0, a.base), order.size()});
    std::sort(order.begin(), order.end());
    Known doubtful;
    for (const auto& [key, i] : order) doubtful.push_back(key);
    Reader reader(tumour, normal, fasta, std::move(asked), known, doubtful, threads);
    std::vector<Window> sample = reader.sample();
    hints.spliced = reader.spliced();
    if (!has_normal && !to_cfg.germline_vcf.empty()) hints.unlisted = unlisted_gaps(sample, chroms, sorted, to_cfg);
    const auto unlisted = hints.unlisted;
    hints.rate = std::exp(noise::digamma(told.somatic + .5)) / std::max(1., told.callable) / std::clamp(told.inherited, 1e-5, .1);
    Model model(std::move(reader.bins), reader.labels, std::move(hints), threads);
    const OnCopies on_copies(model.law.wrong_label, reader.wrong_base());
    report.copies.resize(order.size());
    NOISE_OMP(omp parallel for num_threads(threads) schedule(dynamic, 64))
    for (int64_t k = 0; k < static_cast<int64_t>(order.size()); ++k) report.copies[order[static_cast<size_t>(k)].second] = on_copies(reader.base[static_cast<size_t>(k)]);
    if (!sample.empty()) model.learn(sample);
    report.rounds = model.rounds;
    report.wrong_label = model.law.wrong_label[2];
    std::vector<Window>().swap(sample);
    trim_heap_pages();

    const auto write = [&](const Window& w, const Site& s, const Verdict& v, double post, const std::vector<Already>& new_ones, std::vector<IndelCall>& found) {
        const std::string& ref = s.text[0];
        const auto as_seen = [&](int a, int whose) {
            const int t = s.text_of[static_cast<size_t>(a)], raw = s.commonest[whose][static_cast<size_t>(t)];
            return raw < 0 ? s.text[static_cast<size_t>(t)] : w.text[static_cast<size_t>(raw)];
        };
        const std::string now = as_seen(v.to, 1), then = as_seen(v.own[v.changed], 0);
        const std::vector<Gap> before = fewest_gaps(then, ref);
        std::vector<Gap> gaps = fewest_gaps(now, ref);
        std::erase_if(gaps, [&](const Gap& g) { return std::find(before.begin(), before.end(), g) != before.end(); });  // the allele it comes from has these
        const Support n = count(model, s, v, new_ones);
        IndelCall q;
        q.chrom = chroms[static_cast<size_t>(w.chrom)];
        q.post = post;
        q.filter = post >= .5 ? "PASS" : reason(model, v);
        q.t_alt = n.with[0];
        q.t_dp = n.with[0] + n.without[0];
        q.t_ref = n.reference;
        q.n_alt = n.with[1];
        q.n_dp = n.with[1] + n.without[1];
        q.vaf = static_cast<double>(q.t_alt) / std::max(1, q.t_dp);
        q.fwd = n.forward;
        q.rev = n.reverse;
        q.f1r2 = n.f1r2;
        q.f2r1 = n.f2r1;
        const double prior = std::clamp(2 * model.law.rate * model.chance_of_new(s), 1e-12, .5), top = std::min(post, 1 - 1e-7);
        q.log_bf = std::log(top / (1 - top)) - std::log(prior / (1 - prior));
        for (const Gap& g : gaps) {
            const std::string gone = ref.substr(static_cast<size_t>(g.at), static_cast<size_t>(g.gone));
            const char anchor = g.at ? ref[static_cast<size_t>(g.at) - 1] : w.before;
            q.pos0 = w.from + g.at - 1;
            q.ref = anchor + gone;
            q.alt = anchor + g.in;
            q.segment = segment_of(sorted, q.chrom, q.pos0);
            found.push_back(q);
        }
    };
    // What the windows of one part hold. Sums are whole numbers of 2^-36, which add up to the same in any order
    struct Part {
        std::vector<IndelCall> found;
        int64_t stretches = 0, somatic = 0, both = 0;
    };
    constexpr double kUnit = 68719476736.0;
    std::vector<Preparer> preparer(static_cast<size_t>(threads));
    const auto judge_window = [&](const Window& w, Part& part) {
#ifdef _OPENMP
        Preparer& p = preparer[static_cast<size_t>(omp_get_thread_num())];
#else
        Preparer& p = preparer[0];
#endif
        const Site s = model.ready(w, p);
        const Verdict v = model.judge(s);
        const double post = model.posterior(v), old = model.as_old(v), shared = (1 - post) * (std::exp(model.as_hidden(v) - old) + std::exp(model.as_alike(v) - old));
        if (!std::isfinite(post + shared)) throw std::runtime_error("the model of insertions and deletions met an undefined number");  // never told as "no variants"
        ++part.stretches;
        part.somatic += std::llround(post * kUnit);
        part.both += std::llround(shared * kUnit);
        // either copy of the chromosome may have changed, and in some of the cells further: what is new becomes part of what
        // the tumour has, and the question is asked again
        std::vector<std::pair<Verdict, double>> told{{v, post}};
        std::vector<Already> new_ones;
        while (told.back().second >= .5) {
            const Verdict& last = told.back().first;
            new_ones.push_back({last.changed, last.to});
            const Verdict more = model.judge(s, v.own, new_ones);
            told.push_back({more, model.posterior(more)});
        }
        for (const auto& [x, p_new] : told)
            if (p_new > .05) write(w, s, x, p_new, new_ones, part.found);  // what has one chance in twenty of being new
    };
    const auto add = [&](Part& to, Part&& from) {
        to.found.insert(to.found.end(), std::make_move_iterator(from.found.begin()), std::make_move_iterator(from.found.end()));
        to.stretches += from.stretches;
        to.somatic += from.somatic;
        to.both += from.both;
    };
    constexpr size_t kTogether = 32;
    Part all;
    std::string failure;
    const auto guarded = [&](auto&& f) {
        try {
            f();
        } catch (const std::exception& e) {
            NOISE_OMP(omp critical(gap_judged))
            if (failure.empty()) failure = e.what();
        }
    };
    if (reader.complete) {
        auto& kept = reader.kept_pending;
        std::vector<std::pair<size_t, size_t>> start;  // of every part: the tile and the window in it
        for (size_t tile = 0; tile < kept.size(); ++tile)
            for (size_t k = 0; k < kept[tile].size(); k += kTogether) start.emplace_back(tile, k);
        std::vector<Part> part(start.size());
        NOISE_OMP(omp parallel for schedule(dynamic, 1) num_threads(threads))
        for (size_t j = 0; j < part.size(); ++j)
            guarded([&] {
                auto& of = kept[start[j].first];
                for (size_t k = start[j].second; k < std::min(of.size(), start[j].second + kTogether); ++k) {
                    judge_window(std::move(of[k]).open(), part[j]);
                }
            });
        for (Part& x : part) add(all, std::move(x));
        std::vector<std::vector<Pending>>().swap(kept);
    } else {
        std::vector<Part> part(reader.tiles());
        reader.read_again([&](size_t tile, std::vector<Window>& window) {
            std::vector<Part> piece((window.size() + kTogether - 1) / kTogether);
            for (size_t j = 0; j < piece.size(); ++j) {  // threads without a tile of their own help
                NOISE_OMP(omp task firstprivate(j) shared(window, piece, guarded, judge_window))
                guarded([&] { for (size_t k = j * kTogether; k < std::min(window.size(), (j + 1) * kTogether); ++k) judge_window(std::exchange(window[k], Window{}), piece[j]); });
            }
            NOISE_OMP(omp taskwait)
            for (Part& x : piece) add(part[tile], std::move(x));
        });
        for (Part& x : part) add(all, std::move(x));
    }
    if (!failure.empty()) throw std::runtime_error(failure);
    std::vector<IndelCall> out = std::move(all.found);
    report.sv_calls = call_somatic_svs(tumour, normal, fasta, chroms, intervals, told, reader.sv_obs, reader.sv_tumour_molecules, &to_cfg, threads);
    report.stretches = static_cast<double>(all.stretches);
    report.somatic = static_cast<double>(all.somatic) / kUnit;
    report.both = static_cast<double>(all.both) / kUnit;
    std::stable_sort(out.begin(), out.end(), [](const IndelCall& a, const IndelCall& b) { return std::tie(a.chrom, a.pos0, a.ref, a.alt, b.post) < std::tie(b.chrom, b.pos0, b.ref, b.alt, a.post); });
    out.erase(std::unique(out.begin(), out.end(), [](const IndelCall& a, const IndelCall& b) { return a.chrom == b.chrom && a.pos0 == b.pos0 && a.ref == b.ref && a.alt == b.alt; }), out.end());
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
    if (!has_normal && !out.empty() && (!to_cfg.germline_vcf.empty() || !to_cfg.pon_vcf.empty())) {
        VcfPriorTable vcf_priors;
        std::vector<VcfPriorEntry> keys;
        keys.reserve(out.size());
        for (const auto& qc : out) keys.push_back({qc.chrom, qc.pos0, qc.ref, qc.alt, 0.f});
        if (!to_cfg.germline_vcf.empty()) query_vcf_entries_for_keys(to_cfg.germline_vcf, keys, true, 0.05f, vcf_priors.germ);
        if (!to_cfg.pon_vcf.empty()) query_vcf_entries_for_keys(to_cfg.pon_vcf, keys, false, 1.0f, vcf_priors.pon);
        for (auto& qc : out) {
            if (vcf_priors.has_pon(qc.chrom, qc.pos0, qc.ref, qc.alt)) {
                qc.post = std::min(qc.post, 1e-6);
                qc.filter = "ARTIFACT_SHARED";
                qc.log_bf = -30.0;
            } else if (const auto* ge = vcf_priors.find_germ(qc.chrom, qc.pos0, qc.ref, qc.alt)) {
                const double q_af = std::clamp(static_cast<double>(ge->af), 1e-12, 1.0 - 1e-12);
                const double hwe_boost = std::log(std::clamp(2.0 * q_af * (1.0 - q_af) + q_af * q_af, 1e-12, 1.0)) - std::log(1e-4 * (qc.ref.size() == qc.alt.size() ? 1 : unlisted[size_kind(qc.ref.size(), qc.alt.size())]));
                const double odds = (std::clamp(qc.post, 1e-9, 1.0 - 1e-9) / (1.0 - std::clamp(qc.post, 1e-9, 1.0 - 1e-9))) * std::exp(-hwe_boost);
                qc.post = odds / (1.0 + odds);
                if (qc.post < .5) qc.filter = "GERMLINE";
                qc.log_bf -= hwe_boost;
            }
        }
    }
    return out;
}

}  // namespace solvus
#endif
