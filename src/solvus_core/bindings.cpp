#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <pybind11/numpy.h>
#include <cstring>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "solvus_core/bam_scanner.hpp"
#include "solvus_core/math_utils.hpp"
#include "solvus_core/models.hpp"
#include "solvus_core/karyotype.hpp"
#include "solvus_core/ploidy_hmm.hpp"
#include "solvus_core/segmentation.hpp"
#include "solvus_core/snv_mixture.hpp"
#include "solvus_core/indel_caller.hpp"
#include "solvus_core/snv_caller.hpp"
#if SOLVUS_HAVE_HTSLIB
#include "solvus_core/vcf_priors.hpp"
#include <htslib/bgzf.h>
#include <htslib/sam.h>
#include <htslib/tbx.h>
#endif

namespace py = pybind11;

namespace {

int32_t get_i32(const py::dict& d, const char* k, int32_t def = 0) {
    if (d.contains(k)) return py::cast<int32_t>(d[k]);
    return def;
}
bool get_bool(const py::dict& d, const char* k, bool def = false) {
    if (d.contains(k)) return py::cast<bool>(d[k]);
    return def;
}
double get_f64(const py::dict& d, const char* k, double def = 0.0) {
    if (d.contains(k)) return py::cast<double>(d[k]);
    return def;
}
template <size_t N>
void get_arr_i32(const py::dict& d, const char* k, std::array<int32_t, N>& out) {
    if (!d.contains(k)) return;
    auto seq = py::cast<std::vector<int32_t>>(d[k]);
    for (size_t i = 0; i < std::min(N, seq.size()); ++i) out[i] = seq[i];
}
template <size_t N>
void get_arr_f64(const py::dict& d, const char* k, std::array<double, N>& out) {
    if (!d.contains(k)) return;
    auto seq = py::cast<std::vector<double>>(d[k]);
    for (size_t i = 0; i < std::min(N, seq.size()); ++i) out[i] = seq[i];
}

solvus::LocusCounts counts_from_dict(const py::dict& d) {
    solvus::LocusCounts c;
    c.is_indel = get_bool(d, "is_indel", false);
    c.is_del = get_bool(d, "is_del", false);
    c.has_normal = get_bool(d, "has_normal", false);
    c.ref_idx = get_i32(d, "ref_idx", 0);
    c.alt_idx = get_i32(d, "alt_idx", 1);
    c.hplen = get_i32(d, "hplen", 1);
    c.rep_bin = get_i32(d, "rep_bin", 0);
    c.indel_len = get_i32(d, "indel_len", 1);
    get_arr_i32(d, "k_q", c.k_q);
    get_arr_i32(d, "n_q", c.n_q);
    c.k_q3_f1r2 = get_i32(d, "k_q3_f1r2", 0);
    c.n_q3_f1r2 = get_i32(d, "n_q3_f1r2", 0);
    c.k_q3_f2r1 = get_i32(d, "k_q3_f2r1", 0);
    c.n_q3_f2r1 = get_i32(d, "n_q3_f2r1", 0);
    get_arr_i32(d, "k_q3_f1_g", c.k_q3_f1_g);
    get_arr_i32(d, "n_q3_f1_g", c.n_q3_f1_g);
    get_arr_i32(d, "k_q3_f2_g", c.k_q3_f2_g);
    get_arr_i32(d, "n_q3_f2_g", c.n_q3_f2_g);
    c.t_ss_ref = get_i32(d, "t_ss_ref", 0);
    c.t_ss_alt = get_i32(d, "t_ss_alt", 0);
    c.t_other_alt = get_i32(d, "t_other_alt", 0);
    c.t_del_span = get_i32(d, "t_del_span", 0);
    c.t_alt_f1r2 = get_i32(d, "t_alt_f1r2", 0);
    c.t_alt_f2r1 = get_i32(d, "t_alt_f2r1", 0);
    c.t_ref_f1r2 = get_i32(d, "t_ref_f1r2", 0);
    c.t_ref_f2r1 = get_i32(d, "t_ref_f2r1", 0);
    c.t_alt_fwd = get_i32(d, "t_alt_fwd", 0);
    c.t_alt_rev = get_i32(d, "t_alt_rev", 0);
    c.t_ref_fwd = get_i32(d, "t_ref_fwd", 0);
    c.t_ref_rev = get_i32(d, "t_ref_rev", 0);
    get_arr_i32(d, "end_ref", c.end_ref);
    get_arr_i32(d, "end_alt", c.end_alt);
    get_arr_i32(d, "clip_ref", c.clip_ref);
    get_arr_i32(d, "clip_alt", c.clip_alt);
    get_arr_i32(d, "bq_ref", c.bq_ref);
    get_arr_i32(d, "bq_alt", c.bq_alt);
    get_arr_i32(d, "mq_ref", c.mq_ref);
    get_arr_i32(d, "mq_alt", c.mq_alt);
    get_arr_i32(d, "nm_ref", c.nm_ref);
    get_arr_i32(d, "nm_alt", c.nm_alt);
    c.t_n_dup = get_i32(d, "t_n_dup", 0);
    c.t_k_dup = get_i32(d, "t_k_dup", 0);
    c.t_k_disc = get_i32(d, "t_k_disc", 0);
    c.t_n_dup_tot = get_i32(d, "t_n_dup_tot", 0);
    c.n_dp = get_i32(d, "n_dp", 0);
    c.n_alt = get_i32(d, "n_alt", 0);
    c.n_nearby_indel = get_i32(d, "n_nearby_indel", 0);
    c.n_ref_fwd = get_i32(d, "n_ref_fwd", 0);
    c.n_ref_rev = get_i32(d, "n_ref_rev", 0);
    return c;
}

solvus::ChannelModel channel_from_dict(const py::dict& d) {
    solvus::ChannelModel ch;
    get_arr_f64(d, "eps_f1r2", ch.eps_f1r2);
    get_arr_f64(d, "eps_f2r1", ch.eps_f2r1);
    get_arr_f64(d, "kappa_sub", ch.kappa_sub);
    get_arr_f64(d, "eps_n", ch.eps_n);
    get_arr_f64(d, "kappa_n", ch.kappa_n);
    get_arr_f64(d, "log_prior_orient_f1r2", ch.log_prior_orient_f1r2);
    get_arr_f64(d, "log_prior_orient_f2r1", ch.log_prior_orient_f2r1);
    get_arr_f64(d, "rep_snv_mult", ch.rep_snv_mult);
    get_arr_f64(d, "rep_snv_kappa", ch.rep_snv_kappa);
    get_arr_f64(d, "eps_ins", ch.eps_ins);
    get_arr_f64(d, "kappa_ins", ch.kappa_ins);
    get_arr_f64(d, "eps_del", ch.eps_del);
    get_arr_f64(d, "kappa_del", ch.kappa_del);
    get_arr_f64(d, "eps_ins_n", ch.eps_ins_n);
    get_arr_f64(d, "eps_del_n", ch.eps_del_n);
    ch.eps_ins_long = ch.eps_ins;
    ch.eps_del_long = ch.eps_del;
    get_arr_f64(d, "eps_ins_long", ch.eps_ins_long);
    get_arr_f64(d, "eps_del_long", ch.eps_del_long);
    get_arr_f64(d, "end_err_mult", ch.end_err_mult);
    get_arr_f64(d, "bq_err_mult", ch.bq_err_mult);
    ch.eps_q20 = get_f64(d, "eps_q20", ch.eps_q20);
    ch.bg_f1r2 = get_f64(d, "bg_f1r2", ch.bg_f1r2);
    ch.bg_fwd = get_f64(d, "bg_fwd", ch.bg_fwd);
    ch.eps_ss = get_f64(d, "eps_ss", ch.eps_ss);
    ch.eps_dup = get_f64(d, "eps_dup", ch.eps_dup);
    ch.kappa_dup = get_f64(d, "kappa_dup", ch.kappa_dup);
    ch.tin_fraction = get_f64(d, "tin_fraction", ch.tin_fraction);
    ch.pi_som = get_f64(d, "pi_som", ch.pi_som);
    ch.pi_som_indel = get_f64(d, "pi_som_indel", ch.pi_som);
    ch.vaf_alpha = get_f64(d, "vaf_alpha", ch.vaf_alpha);
    ch.vaf_beta = get_f64(d, "vaf_beta", ch.vaf_beta);
    ch.lw_som = solvus::make_vaf_logw(std::max(1e-3, ch.vaf_alpha), std::max(1e-3, ch.vaf_beta));
    ch.pi_germ_het = get_f64(d, "pi_germ_het", ch.pi_germ_het);
    ch.pi_germ_hom = get_f64(d, "pi_germ_hom", ch.pi_germ_hom);
    ch.pi_art_base = get_f64(d, "pi_art_base", ch.pi_art_base);
    ch.pi_art_orient = get_f64(d, "pi_art_orient", ch.pi_art_base);
    ch.pi_art_strand = get_f64(d, "pi_art_strand", ch.pi_art_base);
    ch.pi_art_end = get_f64(d, "pi_art_end", ch.pi_art_base);
    ch.pi_art_shared = get_f64(d, "pi_art_shared", ch.pi_art_shared);
    ch.pi_art_shared_indel = get_f64(d, "pi_art_shared_indel", ch.pi_art_shared);
    ch.pi_art_shared_abs = get_f64(d, "pi_art_shared_abs", ch.pi_art_shared_abs);
    ch.pi_art_shared_abs_indel = get_f64(d, "pi_art_shared_abs_indel", ch.pi_art_shared_abs);
    get_arr_f64(d, "kappa_sub_tumor", ch.kappa_sub_tumor);
    ch.str_prior_p = get_f64(d, "str_prior_p", ch.str_prior_p);
    ch.str_prior_t = get_f64(d, "str_prior_t", ch.str_prior_t);
    get_arr_f64(d, "end_prior_p", ch.end_prior_p);
    ch.end_prior_t = get_f64(d, "end_prior_t", ch.end_prior_t);
    return ch;
}

#ifdef SOLVUS_HAVE_HTSLIB
py::dict channel_to_dict(const solvus::ChannelModel& ch) {
    py::dict d;
    d["eps_f1r2"] = std::vector<double>(ch.eps_f1r2.begin(), ch.eps_f1r2.end());
    d["eps_f2r1"] = std::vector<double>(ch.eps_f2r1.begin(), ch.eps_f2r1.end());
    d["kappa_sub"] = std::vector<double>(ch.kappa_sub.begin(), ch.kappa_sub.end());
    d["eps_n"] = std::vector<double>(ch.eps_n.begin(), ch.eps_n.end());
    d["bg_f1r2"] = ch.bg_f1r2;
    d["bg_fwd"] = ch.bg_fwd;
    d["eps_ss"] = ch.eps_ss;
    d["eps_dup"] = ch.eps_dup;
    d["tin_fraction"] = ch.tin_fraction;
    d["pi_som"] = ch.pi_som;
    d["pi_som_indel"] = ch.pi_som_indel;
    d["pi_art_orient"] = ch.pi_art_orient;
    d["pi_art_strand"] = ch.pi_art_strand;
    d["pi_art_end"] = ch.pi_art_end;
    d["pi_art_shared"] = ch.pi_art_shared;
    d["pi_art_shared_indel"] = ch.pi_art_shared_indel;
    d["pi_art_shared_abs"] = ch.pi_art_shared_abs;
    d["pi_art_shared_abs_indel"] = ch.pi_art_shared_abs_indel;
    d["kappa_sub_tumor"] = std::vector<double>(ch.kappa_sub_tumor.begin(), ch.kappa_sub_tumor.end());
    d["str_prior_p"] = ch.str_prior_p;
    d["str_prior_t"] = ch.str_prior_t;
    d["end_prior_p"] = std::vector<double>(ch.end_prior_p.begin(), ch.end_prior_p.end());
    d["end_prior_t"] = ch.end_prior_t;
    d["rep_snv_kappa"] = std::vector<double>(ch.rep_snv_kappa.begin(), ch.rep_snv_kappa.end());
    d["eps_ins"] = std::vector<double>(ch.eps_ins.begin(), ch.eps_ins.end());
    d["eps_del"] = std::vector<double>(ch.eps_del.begin(), ch.eps_del.end());
    d["eps_ins_n"] = std::vector<double>(ch.eps_ins_n.begin(), ch.eps_ins_n.end());
    d["eps_del_n"] = std::vector<double>(ch.eps_del_n.begin(), ch.eps_del_n.end());
    d["eps_ins_long"] = std::vector<double>(ch.eps_ins_long.begin(), ch.eps_ins_long.end());
    d["eps_del_long"] = std::vector<double>(ch.eps_del_long.begin(), ch.eps_del_long.end());
    d["kappa_ins"] = std::vector<double>(ch.kappa_ins.begin(), ch.kappa_ins.end());
    d["kappa_del"] = std::vector<double>(ch.kappa_del.begin(), ch.kappa_del.end());
    d["isize_median"] = ch.isize_median;
    d["isize_sigma"] = ch.isize_sigma;
    d["vaf_alpha"] = ch.vaf_alpha;
    d["vaf_beta"] = ch.vaf_beta;
    d["has_umi"] = ch.has_umi;
    d["duplex_detected"] = ch.duplex_detected;
    d["tumor_no_qual"] = ch.tumor_no_qual;
    d["normal_no_qual"] = ch.normal_no_qual;
    d["tumor_unmarked_dups"] = ch.tumor_unmarked_dups;
    d["normal_unmarked_dups"] = ch.normal_unmarked_dups;
    d["tumor_est_dup_rate"] = ch.tumor_est_dup_rate;
    d["normal_est_dup_rate"] = ch.normal_est_dup_rate;
    d["cal_dup_pairs"] = ch.cal_dup_pairs;
    d["cal_ss_mols"] = ch.cal_ss_mols;
    d["end_err_mult"] = std::vector<double>(ch.end_err_mult.begin(), ch.end_err_mult.end());
    d["bq_err_mult"] = std::vector<double>(ch.bq_err_mult.begin(), ch.bq_err_mult.end());
    d["eps_q20"] = ch.eps_q20;
    return d;
}
#endif



void validate_csr_offsets(const int64_t* offs, size_t n_segs, int64_t n_snps) {
    if (n_segs == 0) return;
    if (offs[0] < 0 || offs[0] > n_snps) {
        throw py::value_error("seg_offsets out of bounds");
    }
    for (size_t s = 0; s < n_segs; ++s) {
        if (offs[s + 1] < offs[s] || offs[s + 1] > n_snps) {
            throw py::value_error("seg_offsets must be non-decreasing and within [0, len(alt)]");
        }
    }
}

py::array_t<double> py_phased_baf_segments_grid(
    py::array_t<int64_t, py::array::c_style | py::array::forcecast> seg_offsets,
    py::array_t<int32_t, py::array::c_style | py::array::forcecast> alt,
    py::array_t<int32_t, py::array::c_style | py::array::forcecast> dp,
    py::object ps_obj,
    py::object phase_obj,
    py::array_t<double, py::array::c_style | py::array::forcecast> p_grid,
    double switch_err,
    double kappa,
    double p_center,
    int threads
) {
    int64_t S = (seg_offsets.size() > 0) ? (static_cast<int64_t>(seg_offsets.size()) - 1) : 0;
    int64_t G = static_cast<int64_t>(p_grid.size());
    if (alt.size() != dp.size()) {
        throw py::value_error("alt and dp must have equal length");
    }
    const int64_t* offs = seg_offsets.data();
    validate_csr_offsets(offs, static_cast<size_t>(S), static_cast<int64_t>(alt.size()));
    py::array_t<double> out({S, G});
    if (S <= 0 || G <= 0) return out;
    auto out_buf = out.mutable_data();
    const int32_t* alt_p = alt.data();
    const int32_t* dp_p = dp.data();
    const double* pg = p_grid.data();

    py::array_t<int64_t, py::array::c_style | py::array::forcecast> ps_arr;
    py::array_t<int8_t, py::array::c_style | py::array::forcecast> ph_arr;
    const int64_t* ps_p = nullptr;
    const int8_t* ph_p = nullptr;
    if (!ps_obj.is_none()) {
        ps_arr = ps_obj.cast<py::array_t<int64_t, py::array::c_style | py::array::forcecast>>();
        if (ps_arr.size() != alt.size()) throw py::value_error("ps and alt must have equal length");
        ps_p = ps_arr.data();
    }
    if (!phase_obj.is_none()) {
        ph_arr = phase_obj.cast<py::array_t<int8_t, py::array::c_style | py::array::forcecast>>();
        if (ph_arr.size() != alt.size()) throw py::value_error("phase and alt must have equal length");
        ph_p = ph_arr.data();
    }

    int nt = solvus::effective_threads(threads);
    {
        py::gil_scoped_release rel;
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
#endif
        for (int64_t s = 0; s < S; ++s) {
            int64_t i0 = offs[s];
            int64_t cnt = offs[s + 1] - i0;
            for (int64_t g = 0; g < G; ++g) {
                if (cnt <= 0) {
                    out_buf[s * G + g] = 0.0;
                } else {
                    out_buf[s * G + g] = solvus::phased_baf_loglik_bb(
                        alt_p + i0, dp_p + i0,
                        ps_p ? (ps_p + i0) : nullptr,
                        ph_p ? (ph_p + i0) : nullptr,
                        cnt, pg[g], switch_err, kappa, p_center);
                }
            }
        }
    }
    (void)nt;
    return out;
}

std::pair<double, double> py_phased_baf_fb_switches(
    py::array_t<int64_t, py::array::c_style | py::array::forcecast> seg_offsets,
    py::array_t<int32_t, py::array::c_style | py::array::forcecast> alt,
    py::array_t<int32_t, py::array::c_style | py::array::forcecast> dp,
    py::array_t<int64_t, py::array::c_style | py::array::forcecast> ps,
    py::array_t<int8_t, py::array::c_style | py::array::forcecast> phase,
    py::array_t<double, py::array::c_style | py::array::forcecast> seg_pmaj,
    double switch_err,
    double kappa,
    double p_center,
    int threads
) {
    int64_t S = (seg_offsets.size() > 0) ? (static_cast<int64_t>(seg_offsets.size()) - 1) : 0;
    if (alt.size() != dp.size() || alt.size() != ps.size() || alt.size() != phase.size()) {
        throw py::value_error("alt, dp, ps, and phase must have equal length");
    }
    if (S <= 0) return {0.0, 0.0};
    if (static_cast<int64_t>(seg_pmaj.size()) != S) {
        throw py::value_error("seg_p_major length must equal number of segments");
    }
    const int64_t* offs = seg_offsets.data();
    validate_csr_offsets(offs, static_cast<size_t>(S), static_cast<int64_t>(alt.size()));
    const int32_t* alt_p = alt.data();
    const int32_t* dp_p = dp.data();
    const int64_t* ps_p = ps.data();
    const int8_t* ph_p = phase.data();
    const double* pm = seg_pmaj.data();
    std::vector<double> sw_s(static_cast<size_t>(std::max<int64_t>(0, S)), 0.0);
    std::vector<double> tot_s(static_cast<size_t>(std::max<int64_t>(0, S)), 0.0);
    int nt = solvus::effective_threads(threads);
    {
        py::gil_scoped_release rel;
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
#endif
        for (int64_t s = 0; s < S; ++s) {
            int64_t i0 = offs[s];
            int64_t cnt = offs[s + 1] - i0;
            auto pr = solvus::phased_baf_fb_switches(
                alt_p + i0, dp_p + i0, ps_p + i0, ph_p + i0, cnt, pm[s], switch_err, kappa, p_center);
            sw_s[static_cast<size_t>(s)] = pr.first;
            tot_s[static_cast<size_t>(s)] = pr.second;
        }
    }
    (void)nt;
    double es = 0.0, et = 0.0;
    for (int64_t s = 0; s < S; ++s) {
        es += sw_s[static_cast<size_t>(s)];
        et += tot_s[static_cast<size_t>(s)];
    }
    return {es, et};
}

double py_ploidy_segment_loglik(
    double lrr,
    py::object baf_counts,
    double rho,
    double psi,
    int n_a,
    int n_b,
    double sigma_lrr
) {
    if (baf_counts.is_none()) {
        return solvus::ploidy_segment_loglik(lrr, nullptr, nullptr, 0, rho, psi, n_a, n_b, sigma_lrr);
    }
    if (py::isinstance<py::tuple>(baf_counts) || py::isinstance<py::list>(baf_counts)) {
        auto seq = baf_counts.cast<py::sequence>();
        if (seq.size() == 2) {
            auto alt = seq[0].cast<py::array_t<int32_t, py::array::c_style | py::array::forcecast>>();
            auto dp = seq[1].cast<py::array_t<int32_t, py::array::c_style | py::array::forcecast>>();
            if (alt.size() != dp.size()) {
                throw py::value_error("baf_counts alt and dp must have equal length");
            }
            return solvus::ploidy_segment_loglik(lrr, alt.data(), dp.data(), static_cast<int64_t>(alt.size()), rho, psi, n_a, n_b, sigma_lrr);
        }
    }
    auto arr = baf_counts.cast<py::array_t<int32_t, py::array::c_style | py::array::forcecast>>();
    if (arr.ndim() == 2 && arr.shape(1) == 2) {
        int64_t m = arr.shape(0);
        std::vector<int32_t> alt(static_cast<size_t>(m)), dp(static_cast<size_t>(m));
        const int32_t* p = arr.data();
        for (int64_t i = 0; i < m; ++i) { alt[i] = p[2 * i]; dp[i] = p[2 * i + 1]; }
        return solvus::ploidy_segment_loglik(lrr, alt.data(), dp.data(), m, rho, psi, n_a, n_b, sigma_lrr);
    }
    return solvus::ploidy_segment_loglik(lrr, nullptr, nullptr, 0, rho, psi, n_a, n_b, sigma_lrr);
}


std::pair<double, double> py_fit_rtbb_map(
    const std::vector<std::array<uint64_t, 4>>& hist_v,
    const std::vector<uint64_t>& dpsum_v,
    const std::vector<uint64_t>& sites_v,
    double pi_g, double mu0, double kap0,
    double mu_lo, double mu_hi, double kap_lo, double kap_hi,
    double sig_k, double sig_m
) {
    constexpr int NB = 24; // Matches CalStats::kRtbbBins log-depth histogram width.
    std::array<std::array<uint64_t, 4>, NB> h{};
    std::array<uint64_t, NB> dp{}, st{};
    size_t m = std::min<size_t>({NB, hist_v.size(), dpsum_v.size(), sites_v.size()});
    for (size_t i = 0; i < m; ++i) { h[i] = hist_v[i]; dp[i] = dpsum_v[i]; st[i] = sites_v[i]; }
    return solvus::fit_rtbb_map<NB>(h, dp, st, pi_g, mu0, kap0, mu_lo, mu_hi, kap_lo, kap_hi, sig_k, sig_m);
}

std::tuple<double, double, double> py_fit_rtbb3_map(
    const std::vector<std::array<uint64_t, 6>>& hist_v,
    const std::vector<uint64_t>& dpsum_v,
    const std::vector<uint64_t>& sites_v,
    double pi_g, double mu0, double kap0,
    double mu_lo, double mu_hi, double kap_lo, double kap_hi,
    double sig_k, double sig_m
) {
    constexpr int NB = 24; // Matches CalStats::kRtbbBins log-depth histogram width.
    std::array<std::array<uint64_t, 6>, NB> h{};
    std::array<uint64_t, NB> dp{}, st{};
    size_t m = std::min<size_t>({NB, hist_v.size(), dpsum_v.size(), sites_v.size()});
    for (size_t i = 0; i < m; ++i) { h[i] = hist_v[i]; dp[i] = dpsum_v[i]; st[i] = sites_v[i]; }
    auto r = solvus::fit_rtbb3_map<NB>(h, dp, st, pi_g, mu0, kap0, mu_lo, mu_hi, kap_lo, kap_hi, sig_k, sig_m);
    return {r.mu, r.kappa, r.pi_sh};
}

std::tuple<double, double, double, double, double, double> py_score_somatic_locus(
    const py::dict& counts,
    const py::dict& channel
) {
    auto c = counts_from_dict(counts);
    auto ch = channel_from_dict(channel);
    auto s = solvus::score_somatic_locus(c, ch);
    return {s.log_bf, s.post, s.ll_somatic, s.ll_null, s.ll_germ, s.ll_art};
}

#ifdef SOLVUS_HAVE_HTSLIB
// Small somatic variants with models learned from the pair itself: single bases first, then insertions and deletions,
// which are told what the single bases showed and tell from which inherited copy the molecules at doubtful bases are.
// Same tuple layout as the calls of scan_somatic_htslib.
py::dict py_call_pair(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta,
    const std::vector<std::tuple<std::string, int64_t, int64_t, int32_t>>& iv_tuples,
    int threads,
    const std::vector<double>& seg_mu = {},
    const std::vector<uint8_t>& seg_is_loh = {},
    const std::string& germline_vcf = "",
    const std::string& pon_vcf = ""
) {
    std::vector<solvus::SnvInterval> ivs;
    ivs.reserve(iv_tuples.size());
    for (const auto& t : iv_tuples) ivs.push_back({std::get<0>(t), std::get<1>(t), std::get<2>(t), std::get<3>(t)});
    solvus::TumorOnlyConfig to_cfg{seg_mu, seg_is_loh, germline_vcf, pon_vcf};
#ifdef _OPENMP
    threads = std::clamp(threads, 1, std::max(1, omp_get_thread_limit()));
#endif
    solvus::hold_memory(threads);
    solvus::SnvReport rep;
    solvus::IndelReport ind;
    std::vector<solvus::SnvCall> found;
    std::vector<solvus::IndelCall> indels;
    {
        py::gil_scoped_release rel;
        found = solvus::call_snvs(tumor_bam, normal_bam, ref_fasta, ivs, threads, rep, to_cfg);
        if (!rep.barcoded) indels = solvus::call_indels(tumor_bam, normal_bam, ref_fasta, ivs, threads, rep, ind, to_cfg);
        solvus::conclude(found, ind.copies, ind.wrong_label);
    }
    py::list calls;
    const auto append = [&](const auto& c, const std::string& ref, const std::string& alt, bool is_indel) {
        calls.append(py::make_tuple(
            c.chrom, c.pos0 + 1, ref, alt, std::string(c.filter), c.vaf,
            c.t_dp, c.t_ref, c.t_alt, c.n_dp, c.n_alt, c.log_bf, c.post, c.f1r2, c.f2r1, c.fwd, c.rev, 0, c.segment, is_indel
        ));
    };
    for (const auto& c : found) append(c, std::string(1, c.ref), std::string(1, c.alt), false);
    for (const auto& c : indels) append(c, c.ref, c.alt, true);
    py::dict d;
    d["calls"] = calls;
    if (!rep.to_hets.empty()) {
        py::list hs, hp, hd, ha;
        for (const auto& h : rep.to_hets) {
            hs.append(h.seg);
            hp.append(h.pos0);
            hd.append(h.dp);
            ha.append(h.alt);
        }
        d["het_seg"] = hs;
        d["het_pos"] = hp;
        d["het_t_dp"] = hd;
        d["het_t_alt"] = ha;
    }
    d["iterations"] = rep.iterations;
    d["callable_bp"] = rep.callable;
    d["somatic_events"] = rep.somatic;
    d["private_events_normal"] = rep.private_normal;
    d["log_evidence_somatic_population"] = rep.log_evidence;
    d["somatic_population_probability"] = rep.population;
    d["artifact_sites"] = py::make_tuple(rep.artifacts[0], rep.artifacts[1], rep.artifacts[2]);
    d["error_sites"] = rep.error_sites;
    d["error_sites_expected"] = rep.expected_error_sites;
    d["same_end_pairs"] = py::make_tuple(rep.pairs[0][0], rep.pairs[1][0]);
    d["same_end_copies"] = py::make_tuple(rep.copies[0][0], rep.copies[1][0]);
    d["shifted_end_pairs"] = py::make_tuple(rep.pairs[0][1], rep.pairs[1][1]);
    d["shifted_end_copies"] = py::make_tuple(rep.copies[0][1], rep.copies[1][1]);
    d["strand_unevenness"] = py::make_tuple(rep.strand_design[0], rep.strand_design[1]);
    d["allele_fractions"] = rep.fractions;
    d["somatic_by_fraction"] = rep.found;
    d["tumor_in_normal"] = rep.tumour_in_normal;
    d["tumor_in_normal_log_odds"] = rep.tumour_in_normal_odds;
    py::list lost;
    for (const auto& v : rep.lost) lost.append(py::make_tuple(v.chrom, v.start, v.end));
    d["normal_lost_a_copy"] = lost;
    d["somatic_where_lost"] = rep.somatic_where_lost;
    py::list sv_list(ind.sv_calls.size());
    for (size_t idx_sv = 0; idx_sv < ind.sv_calls.size(); ++idx_sv) {
        const auto& c = ind.sv_calls[idx_sv];
        sv_list[idx_sv] = py::make_tuple(
            c.chrom, c.pos0 + 1, c.ref, c.alt, c.filter, c.vaf, c.t_dp, c.t_ref, c.t_alt,
            c.n_dp, c.n_alt, c.log_bf, c.post, c.f1r2, c.f2r1, c.fwd, c.rev, 0, c.segment,
            c.svtype, c.end1, c.svlen, c.id, c.mate_id, c.mate_chrom, c.mate_pos1, c.mate_segment);
    }
    d["sv_calls"] = std::move(sv_list);
    d["barcoded"] = rep.barcoded;
    d["indel_rounds"] = ind.rounds;
    d["indel_stretches"] = ind.stretches;
    d["indel_events"] = py::make_tuple(ind.somatic, ind.normal_only, ind.both, ind.tumour_errors);
    if (!rep.paired_hets.empty()) {
        py::list hs, hp, htd, hta, hnd;
        for (const auto& h : rep.paired_hets) {
            hs.append(h.seg);
            hp.append(h.pos0);
            htd.append(h.t_dp);
            hta.append(h.t_alt);
            hnd.append(h.n_dp);
        }
        d["paired_het_seg"] = hs;
        d["paired_het_pos"] = hp;
        d["paired_het_t_dp"] = htd;
        d["paired_het_t_alt"] = hta;
        d["paired_het_n_dp"] = hnd;
    }
    {
        py::list dbins;
        for (const auto& db : rep.depth_bins) {
            dbins.append(py::make_tuple(db.seg_id, db.chrom, db.start0, db.end0, db.t_reads, db.n_reads, db.gc_bases, db.acgt_bases, db.depth, db.depth2));
        }
        d["depth_bins"] = dbins;
    }
    d["tumor_no_qual"] = rep.no_qual[0];
    d["normal_no_qual"] = rep.no_qual[1];
    d["tumor_unmarked_dups"] = rep.unmarked_dups[0];
    d["normal_unmarked_dups"] = rep.unmarked_dups[1];
    d["tumor_est_dup_rate"] = rep.est_dup_rate[0];
    d["normal_est_dup_rate"] = rep.est_dup_rate[1];
    d["tumor_error_rate"] = rep.tumor_error_rate;
    d["plain_del_rate"] = rep.plain_del_rate;
    d["median_chunk_k2_rate"] = rep.median_chunk_k2_rate;
    return d;
}

py::dict py_scan_somatic_htslib(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta,
    const std::vector<std::tuple<std::string, int64_t, int64_t, int32_t>>& iv_tuples,
    int threads,
    const std::string& germline_vcf = "",
    const std::string& pon_vcf = "",
    const std::vector<double>& known_somatic = {},
    double known_tumor_in_normal = 0.0
) {
    solvus::KnownSnvs known;
    if (!known_somatic.empty()) {
        if (known_somatic.size() != known.found.size()) throw std::invalid_argument("known_somatic: one number for each allele fraction of the grid");
        std::copy(known_somatic.begin(), known_somatic.end(), known.found.begin());
        known.tumor_in_normal = known_tumor_in_normal;
    }
    std::vector<solvus::Interval> ivs;
    ivs.reserve(iv_tuples.size());
    for (const auto& t : iv_tuples) {
        ivs.push_back({std::get<0>(t), std::get<1>(t), std::get<2>(t), std::get<3>(t)});
    }
    solvus::ScanResult sr;
    {
        py::gil_scoped_release rel;
        // The large native call tables from call_pair are now out of scope.
        solvus::trim_heap_pages();
        sr = solvus::scan_and_call_htslib(tumor_bam, normal_bam, ref_fasta, ivs, threads, germline_vcf, pon_vcf, known_somatic.empty() ? nullptr : &known);
    }

    py::list calls;
    for (const auto& cc : sr.candidates) {
        if (cc.score.filter != solvus::FilterCode::PASS && cc.score.post < 0.05) continue;
        const auto& c = cc.counts;
        int32_t t_alt = c.t_ss_alt + c.t_k_dup;
        int32_t t_ref = c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
        int32_t t_dp = t_alt + t_ref;
        calls.append(py::make_tuple(
            cc.chrom,
            cc.pos0 + 1,
            cc.ref,
            cc.alt,
            std::string(solvus::filter_name(cc.score.filter)),
            cc.score.vaf_hat,
            t_dp,
            t_ref,
            t_alt,
            c.n_dp,
            c.n_alt,
            cc.score.log_bf,
            cc.score.post,
            c.t_alt_f1r2,
            c.t_alt_f2r1,
            c.t_alt_fwd,
            c.t_alt_rev,
            c.t_k_dup,
            cc.seg_id,
            c.is_indel
        ));
    }

    int64_t nh = static_cast<int64_t>(sr.het_snps.size());
    py::array_t<int32_t> het_seg(nh), het_tdp(nh), het_talt(nh), het_ndp(nh), het_nalt(nh);
    py::array_t<int64_t> het_pos(nh);
    auto* hs = het_seg.mutable_data();
    auto* hp = het_pos.mutable_data();
    auto* htd = het_tdp.mutable_data();
    auto* hta = het_talt.mutable_data();
    auto* hnd = het_ndp.mutable_data();
    auto* hna = het_nalt.mutable_data();
    for (int64_t i = 0; i < nh; ++i) {
        const auto& x = sr.het_snps[static_cast<size_t>(i)];
        hs[i] = x.seg_id;
        hp[i] = x.pos0;
        htd[i] = x.t_dp;
        hta[i] = x.t_alt;
        hnd[i] = x.n_dp;
        hna[i] = x.n_alt;
    }

    py::list bins;
    for (const auto& db : sr.depth_bins) {
        bins.append(py::make_tuple(db.seg_id, db.chrom, db.start0, db.end0, db.t_reads, db.n_reads, db.gc_bases, db.acgt_bases));
    }

    py::dict out;
    out["channel"] = channel_to_dict(sr.channel);
    out["calls"] = calls;
    out["het_seg"] = het_seg;
    out["het_pos"] = het_pos;
    out["callable_bp"] = sr.callable_bp;
    out["het_t_dp"] = het_tdp;
    out["het_t_alt"] = het_talt;
    out["het_n_dp"] = het_ndp;
    out["het_n_alt"] = het_nalt;
    out["depth_bins"] = bins;
    out["total_bp"] = sr.total_bp;
    out["converged"] = sr.converged;
    out["n_iter"] = sr.n_iter;
    out["n_candidates_evaluated"] = sr.n_candidates_evaluated;
    return out;
}

py::tuple py_collapse_microhaplotypes_htslib(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta,
    const std::vector<std::string>& seg_chroms,
    py::array_t<int32_t, py::array::c_style | py::array::forcecast> het_seg,
    py::array_t<int64_t, py::array::c_style | py::array::forcecast> het_pos,
    py::array_t<int32_t, py::array::c_style | py::array::forcecast> het_t_dp,
    py::array_t<int32_t, py::array::c_style | py::array::forcecast> het_t_alt,
    int threads
) {
    if (het_seg.ndim() != 1 || het_pos.ndim() != 1 || het_t_dp.ndim() != 1 || het_t_alt.ndim() != 1) {
        throw std::invalid_argument("het arrays must be 1-dimensional");
    }
    const auto n = het_seg.size();
    if (het_pos.size() != n || het_t_dp.size() != n || het_t_alt.size() != n) {
        throw std::invalid_argument("het arrays must have equal length");
    }
    const int32_t* hs = het_seg.data();
    const int64_t* hp = het_pos.data();
    const int32_t* hd = het_t_dp.data();
    const int32_t* ha = het_t_alt.data();
    solvus::MicrohapResult mr;
    {
        py::gil_scoped_release rel;
        mr = solvus::collapse_microhaplotypes_htslib(
            tumor_bam, normal_bam, ref_fasta, seg_chroms,
            hs, hp, hd, ha, static_cast<std::size_t>(n), threads
        );
        // The per-worker read lists are no longer live.
        solvus::trim_heap_pages();
    }
    const py::ssize_t m = static_cast<py::ssize_t>(mr.seg.size());
    py::array_t<int32_t> o_seg(m), o_dp(m), o_alt(m);
    if (m > 0) {
        std::memcpy(o_seg.mutable_data(), mr.seg.data(), static_cast<std::size_t>(m) * sizeof(int32_t));
        std::memcpy(o_dp.mutable_data(), mr.t_dp.data(), static_cast<std::size_t>(m) * sizeof(int32_t));
        std::memcpy(o_alt.mutable_data(), mr.t_alt.data(), static_cast<std::size_t>(m) * sizeof(int32_t));
    }
    return py::make_tuple(o_seg, o_dp, o_alt);
}
#endif

}  // namespace


static py::tuple sccnv_column_stats_and_hashes_cpp(
    py::array_t<double, py::array::c_style | py::array::forcecast> adp_arr,
    py::array_t<double, py::array::c_style | py::array::forcecast> aalt_arr,
    py::array_t<double, py::array::c_style | py::array::forcecast> ce1_arr,
    py::array_t<double, py::array::c_style | py::array::forcecast> ce2_arr
) {
    if (adp_arr.ndim() != 2 || aalt_arr.ndim() != 2 || ce1_arr.ndim() != 1 || ce2_arr.ndim() != 1)
        throw std::invalid_argument("sccnv_column_stats_and_hashes expects 2D adp/aalt and 1D cell_e1/cell_e2");
    const py::ssize_t n_cells = adp_arr.shape(0);
    const py::ssize_t n_snps = adp_arr.shape(1);
    if (aalt_arr.shape(0) != n_cells || aalt_arr.shape(1) != n_snps || ce1_arr.shape(0) != n_cells || ce2_arr.shape(0) != n_cells)
        throw std::invalid_argument("sccnv_column_stats_and_hashes shape mismatch");
    auto sdp_arr = py::array_t<double>(n_snps);
    auto salt_arr = py::array_t<double>(n_snps);
    auto h1_arr = py::array_t<uint64_t>(n_snps);
    auto h2_arr = py::array_t<uint64_t>(n_snps);
    auto h3_arr = py::array_t<uint64_t>(n_snps);
    double* sdp = sdp_arr.mutable_data();
    double* salt = salt_arr.mutable_data();
    uint64_t* h1 = h1_arr.mutable_data();
    uint64_t* h2 = h2_arr.mutable_data();
    uint64_t* h3 = h3_arr.mutable_data();
    std::memset(sdp, 0, static_cast<std::size_t>(n_snps) * sizeof(double));
    std::memset(salt, 0, static_cast<std::size_t>(n_snps) * sizeof(double));
    std::memset(h1, 0, static_cast<std::size_t>(n_snps) * sizeof(uint64_t));
    std::memset(h2, 0, static_cast<std::size_t>(n_snps) * sizeof(uint64_t));
    std::memset(h3, 0, static_cast<std::size_t>(n_snps) * sizeof(uint64_t));
    auto sm64 = [](uint64_t x) noexcept -> uint64_t {
        uint64_t z = x + 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    };
    const double* dp_p = adp_arr.data();
    const double* al_p = aalt_arr.data();
    const double* ce1 = ce1_arr.data();
    const double* ce2 = ce2_arr.data();
    bool is_int_al = true;
    for (py::ssize_t i = 0; i < n_cells; ++i) {
        const double* dp_r = dp_p + i * n_snps;
        const double* al_r = al_p + i * n_snps;
        double a1 = 0.0, a2 = 0.0, a3 = 0.0;
        for (py::ssize_t j = 0; j < n_snps; ++j) {
            const double dv = dp_r[j];
            if (dv > 0.0) {
                const double av = std::clamp(al_r[j], 0.0, dv);
                sdp[j] += dv;
                salt[j] += av;
                a1 += dv;
                a2 += av;
                a3 += dv * dv;
                if (is_int_al && (dv != std::floor(dv) || av != std::floor(av))) is_int_al = false;
            }
        }
        uint64_t cs = sm64(static_cast<uint64_t>(std::llrint(ce1[i] * 1e4)));
        cs = sm64(cs ^ static_cast<uint64_t>(std::llrint(ce2[i] * 1e4)));
        cs = sm64(cs ^ static_cast<uint64_t>(std::llrint(a1 * 1e4)));
        cs = sm64(cs ^ static_cast<uint64_t>(std::llrint(a2 * 1e4)));
        cs = sm64(cs ^ static_cast<uint64_t>(std::llrint(a3 * 1e4)));
        for (py::ssize_t j = 0; j < n_snps; ++j) {
            const double dv = dp_r[j];
            if (dv > 0.0) {
                const double av = std::clamp(al_r[j], 0.0, dv);
                const uint64_t dq = static_cast<uint64_t>(std::llrint(dv * 1000.0));
                const uint64_t aq = static_cast<uint64_t>(std::llrint(av * 1000.0));
                const uint64_t e1 = sm64(sm64(cs ^ (dq * 0xD6E8FEB86659FD93ULL)) ^ (aq * 0xA5A3564E27F8862DULL));
                const uint64_t e2 = sm64(e1 ^ 0x517CC1B727220A95ULL);
                const uint64_t e3 = sm64(e2 ^ 0x9E3779B97F4A7C15ULL);
                h1[j] += e1;
                h2[j] += e2;
                h3[j] ^= e3;
            }
        }
    }
    return py::make_tuple(sdp_arr, salt_arr, h1_arr, h2_arr, h3_arr, is_int_al);
}


static py::tuple sccnv_chr_parity_sums_cpp(
    py::array_t<double, py::array::c_style | py::array::forcecast> adp_arr,
    py::array_t<double, py::array::c_style | py::array::forcecast> aalt_arr,
    py::array_t<int32_t, py::array::c_style | py::array::forcecast> bucket_arr,
    int n_buckets
) {
    if (adp_arr.ndim() != 2 || aalt_arr.ndim() != 2 || bucket_arr.ndim() != 1)
        throw std::invalid_argument("sccnv_chr_parity_sums expects 2D adp/aalt and 1D bucket");
    const py::ssize_t n_cells = adp_arr.shape(0);
    const py::ssize_t n_snps = adp_arr.shape(1);
    if (aalt_arr.shape(0) != n_cells || aalt_arr.shape(1) != n_snps || bucket_arr.shape(0) != n_snps || n_buckets < 0)
        throw std::invalid_argument("sccnv_chr_parity_sums shape mismatch");
    auto d_out = py::array_t<double>({n_cells, static_cast<py::ssize_t>(n_buckets)});
    auto k_out = py::array_t<double>({n_cells, static_cast<py::ssize_t>(n_buckets)});
    double* dp_o = d_out.mutable_data();
    double* kp_o = k_out.mutable_data();
    std::memset(dp_o, 0, static_cast<std::size_t>(n_cells * n_buckets) * sizeof(double));
    std::memset(kp_o, 0, static_cast<std::size_t>(n_cells * n_buckets) * sizeof(double));
    const double* dp_p = adp_arr.data();
    const double* al_p = aalt_arr.data();
    const int32_t* bk_p = bucket_arr.data();
    for (py::ssize_t i = 0; i < n_cells; ++i) {
        const double* dp_r = dp_p + i * n_snps;
        const double* al_r = al_p + i * n_snps;
        double* d_ro = dp_o + i * n_buckets;
        double* k_ro = kp_o + i * n_buckets;
        for (py::ssize_t j = 0; j < n_snps; ++j) {
            const int32_t b = bk_p[j];
            if (b >= 0 && b < n_buckets) {
                const double dv = dp_r[j];
                if (dv > 0.0) {
                    d_ro[b] += dv;
                    k_ro[b] += al_r[j];
                }
            }
        }
    }
    return py::make_tuple(d_out, k_out);
}

// Scatter rows by copy state without first making an observations × weights
// table. Each output column is accumulated in the input's variant order.
using Doubles = py::array_t<double, py::array::c_style | py::array::forcecast>;
using Numbers = py::array_t<int64_t, py::array::c_style | py::array::forcecast>;
static size_t extent(const py::array& x, int axis) { return static_cast<size_t>(x.shape(axis)); }
static void expect(const py::array& x, std::initializer_list<size_t> shape, const char* name) {
    bool same = static_cast<size_t>(x.ndim()) == shape.size();
    for (size_t k = 0; same && k < shape.size(); ++k) same = extent(x, static_cast<int>(k)) == shape.begin()[k];
    if (!same) throw std::invalid_argument(std::string("unexpected shape of ") + name);
}
static void expect_below(const Numbers& x, size_t most, const char* name) {
    for (py::ssize_t i = 0; i < x.size(); ++i)
        if (x.data()[i] < 0 || static_cast<size_t>(x.data()[i]) >= most) throw std::invalid_argument(std::string("index out of range in ") + name);
}
static solvus::karyotype::Outliers outliers_of(const std::array<double, 5>& x) { return {x[0], x[1], x[2], x[3], x[4]}; }

static py::tuple karyotype_grid(const Doubles& lrr, const Doubles& se, const Doubles& ll_baf_out, const Doubles& baf, const Doubles& p_grid, const std::array<double, 5>& outliers,
                                const Doubles& major, const Doubles& copies, const Numbers& level, const Doubles& rho, const Doubles& psi, const Doubles& prior, const Numbers& classes,
                                const Doubles& log_class, const Doubles& altered, const Numbers& start, const Numbers& law, const py::array_t<uint8_t, py::array::c_style | py::array::forcecast>& allowed,
                                const Doubles& offset, const Doubles& log_offset, const Doubles& scale, double least_scale, double log_t4, double log_shape, int threads) {
    const size_t S = extent(lrr, 0), P = extent(baf, 0), G = extent(p_grid, 0), K = extent(major, 0), U = extent(copies, 0), R = extent(rho, 0), I = extent(psi, 0), Q = extent(altered, 0), D = extent(offset, 0), M = extent(scale, 0);
    expect(se, {S}, "se"), expect(ll_baf_out, {S}, "ll_baf_out"), expect(baf, {P, S, G}, "baf"), expect(level, {K}, "level"), expect(prior, {I, 3, K}, "prior"), expect(classes, {I}, "classes");
    expect(log_class, {I, 3}, "log_class"), expect(start, {Q}, "start"), expect(law, {Q}, "law"), expect(allowed, {I, Q}, "allowed"), expect(log_offset, {D}, "log_offset");
    expect_below(level, U, "level"), expect_below(classes, 4, "classes"), expect_below(start, K, "start"), expect_below(law, 3, "law");
    if (G < 2 || !K || !P) throw std::invalid_argument("empty grid");
    solvus::karyotype::Coarse c;
    c.states = K, c.levels = U, c.purities = R, c.ploidies = I, c.noises = P, c.quiet = Q, c.offsets = D, c.scales = M;
    c.baf = baf.data(), c.major = major.data(), c.copies = copies.data(), c.level = level.data(), c.rho = rho.data(), c.psi = psi.data(), c.prior = prior.data(), c.classes = classes.data();
    c.log_class = log_class.data(), c.altered = altered.data(), c.start = start.data(), c.law = law.data(), c.allowed = allowed.data(), c.offset = offset.data(), c.log_offset = log_offset.data();
    c.scale = scale.data(), c.least_scale = least_scale, c.log_t4 = log_t4, c.log_shape = log_shape;
    py::array_t<double> best({1 + Q, R, I}), at({1 + Q, R, I});
    std::fill_n(best.mutable_data(), best.size(), -1e300);
    std::fill_n(at.mutable_data(), at.size(), 0.);
    double *to = best.mutable_data(), *where = at.mutable_data();
    {
        const py::gil_scoped_release release;
        solvus::karyotype::coarse_grid({S, lrr.data(), se.data(), ll_baf_out.data()}, {G, p_grid.data()}, outliers_of(outliers), c, to, where, std::max(1, threads));
    }
    return py::make_tuple(best, at);
}

static py::tuple karyotype_fit(const Doubles& lrr, const Doubles& se, const Doubles& ll_baf_out, const Doubles& baf, const Doubles& p_grid, const std::array<double, 5>& outliers, double box,
                               const std::vector<double>& log_w, const std::vector<double>& ratio, const Doubles& p_state, const Doubles& mu_level, const Numbers& level, const Doubles& p_point,
                               const Doubles& mu_point, const Numbers& total, const Doubles& prior, const Doubles& log_class, const Doubles& gain, const Doubles& loss, const Doubles& share, const Doubles& size,
                               const Doubles& scale, double least_scale, int threads) {
    const size_t S = extent(lrr, 0), G = extent(p_grid, 0), K = extent(p_state, 0), U = extent(mu_level, 0), C = extent(log_class, 0), H = extent(share, 0), M = extent(scale, 0);
    if (p_point.ndim() != 2 || mu_point.ndim() != 2) throw std::invalid_argument("points need two axes");
    const size_t E = extent(p_point, 0), F = extent(p_point, 1), T = extent(mu_point, 0);
    expect(se, {S}, "se"), expect(ll_baf_out, {S}, "ll_baf_out"), expect(baf, {S, G}, "baf"), expect(level, {K}, "level"), expect(mu_point, {T, F}, "mu_point"), expect(total, {E}, "total");
    expect(prior, {C, K}, "prior"), expect(gain, {C, E}, "gain"), expect(loss, {C, E}, "loss"), expect(size, {F}, "size");
    expect_below(level, U, "level"), expect_below(total, T, "total");
    if (G < 2 || !K || !M || !C || !H || F < 3 || log_w.size() != ratio.size() || log_w.empty()) throw std::invalid_argument("empty law");
    solvus::karyotype::Mixed m;
    m.states = K, m.levels = U, m.edges = E, m.steps = F, m.totals = T, m.classes = C, m.shares = H, m.scales = M;
    m.baf = baf.data(), m.p_state = p_state.data(), m.mu_level = mu_level.data(), m.level = level.data(), m.p_point = p_point.data(), m.mu_point = mu_point.data(), m.total = total.data();
    m.prior = prior.data(), m.log_class = log_class.data(), m.gain = gain.data(), m.loss = loss.data(), m.share = share.data(), m.size = size.data(), m.scale = scale.data(), m.least_scale = least_scale;
    solvus::karyotype::Fit fit;
    {
        const py::gil_scoped_release release;
        fit = solvus::karyotype::with_subclones({S, lrr.data(), se.data(), ll_baf_out.data()}, {G, p_grid.data()}, outliers_of(outliers), {box, log_w, ratio}, m, std::max(1, threads));
    }
    py::array_t<double> inlier(static_cast<py::ssize_t>(S)), clonal({S, K}), subclonal({S, E, F});
    std::copy(fit.inlier.begin(), fit.inlier.end(), inlier.mutable_data());
    std::copy(fit.clonal.begin(), fit.clonal.end(), clonal.mutable_data());
    std::copy(fit.subclonal.begin(), fit.subclonal.end(), subclonal.mutable_data());
    return py::make_tuple(fit.ll, fit.over_scales, fit.scale, inlier, clonal, subclonal);
}

#if SOLVUS_HAVE_HTSLIB
std::string py_bam_sample_name(const std::string& bam_path) {
    if (bam_path.empty()) return "";
    samFile* fp = sam_open(bam_path.c_str(), "r");
    if (!fp) return "";
    sam_hdr_t* hdr = sam_hdr_read(fp);
    std::string sm;
    if (hdr) {
        const int n_rg = sam_hdr_count_lines(hdr, "RG");
        kstring_t ks = {0, 0, nullptr};
        for (int i = 0; i < n_rg; ++i) {
            ks.l = 0;
            if (sam_hdr_find_tag_pos(hdr, "RG", i, "SM", &ks) == 0 && ks.s && ks.l > 0) {
                sm.assign(ks.s, ks.l);
                for (char& ch : sm) {
                    if (ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n') ch = '_';
                }
                if (!sm.empty()) break;
            }
        }
        std::free(ks.s);
        sam_hdr_destroy(hdr);
    }
    sam_close(fp);
    return sm;
}

std::string py_write_bgzf_vcf_and_index(py::bytes raw_bytes, const std::string& tmp_gz_path, int threads = 4) {
    char* buf = nullptr;
    py::ssize_t len = 0;
    if (PYBIND11_BYTES_AS_STRING_AND_SIZE(raw_bytes.ptr(), &buf, &len) != 0) {
        throw std::runtime_error("Invalid bytes object passed to write_bgzf_vcf_and_index");
    }
    const int n_thr = std::clamp(threads, 1, 8);
    std::string idx_ext = ".tbi";
    {
        py::gil_scoped_release rel;
        BGZF* fp = bgzf_open(tmp_gz_path.c_str(), "w");
        if (!fp) throw std::runtime_error("bgzf_open failed for " + tmp_gz_path);
        if (n_thr > 1) bgzf_mt(fp, n_thr, 256);
        size_t off = 0;
        const size_t total = static_cast<size_t>(len);
        while (off < total) {
            const size_t chunk = std::min<size_t>(total - off, 1u << 24);
            const ssize_t w = bgzf_write(fp, buf + off, chunk);
            if (w != static_cast<ssize_t>(chunk)) {
                bgzf_close(fp);
                throw std::runtime_error("bgzf_write failed for " + tmp_gz_path);
            }
            off += chunk;
        }
        if (bgzf_close(fp) != 0) throw std::runtime_error("bgzf_close failed for " + tmp_gz_path);
        bool needs_csi = false;
        constexpr int64_t kTbiMaxBp = (1LL << 29);
        {
            const std::string_view sv(buf, total);
            size_t pos = 0;
            while (pos < sv.size() && !needs_csi) {
                size_t eol = sv.find('\n', pos);
                if (eol == std::string_view::npos) eol = sv.size();
                std::string_view ln = sv.substr(pos, eol - pos);
                pos = (eol < sv.size()) ? (eol + 1) : sv.size();
                if (ln.empty()) continue;
                if (ln[0] == '#') {
                    if (ln.rfind("##contig=<", 0) == 0) {
                        size_t lp = ln.find("length=");
                        if (lp != std::string_view::npos) {
                            lp += 7;
                            int64_t clen = 0;
                            while (lp < ln.size() && ln[lp] >= '0' && ln[lp] <= '9') {
                                clen = clen * 10 + (ln[lp++] - '0');
                            }
                            if (clen > kTbiMaxBp) needs_csi = true;
                        }
                    }
                    continue;
                }
                size_t t1 = ln.find('\t');
                if (t1 == std::string_view::npos) continue;
                size_t t2 = ln.find('\t', t1 + 1);
                if (t2 == std::string_view::npos) continue;
                size_t t3 = ln.find('\t', t2 + 1);
                size_t t4 = (t3 == std::string_view::npos) ? std::string_view::npos : ln.find('\t', t3 + 1);
                int64_t p1 = 0;
                for (size_t i = t1 + 1; i < t2 && ln[i] >= '0' && ln[i] <= '9'; ++i) {
                    p1 = p1 * 10 + (ln[i] - '0');
                }
                const int64_t ref_len = (t3 != std::string_view::npos && t4 != std::string_view::npos && t4 > t3 + 1)
                                            ? static_cast<int64_t>(t4 - (t3 + 1))
                                            : 1;
                if (p1 + ref_len > kTbiMaxBp) needs_csi = true;
            }
        }
        const std::string tbi_path = tmp_gz_path + ".tbi";
        const std::string csi_path = tmp_gz_path + ".csi";
        int rc = 0;
        if (needs_csi) {
            rc = tbx_index_build3(tmp_gz_path.c_str(), csi_path.c_str(), 14, n_thr, &tbx_conf_vcf);
            idx_ext = ".csi";
        } else {
            rc = tbx_index_build3(tmp_gz_path.c_str(), tbi_path.c_str(), 0, n_thr, &tbx_conf_vcf);
            if (rc != 0) {
                std::remove(tbi_path.c_str());
                rc = tbx_index_build3(tmp_gz_path.c_str(), csi_path.c_str(), 14, n_thr, &tbx_conf_vcf);
                idx_ext = ".csi";
            }
        }
        if (rc != 0) {
            std::remove(tbi_path.c_str());
            std::remove(csi_path.c_str());
            throw std::runtime_error("tbx_index_build3 failed with code " + std::to_string(rc));
        }
    }
    return idx_ext;
}

py::dict py_query_vcf_af_htslib(
    const std::string& vcf_path,
    const std::vector<std::tuple<std::string, int64_t, std::string, std::string>>& keys_in
) {
    std::vector<solvus::VcfPriorEntry> keys;
    keys.reserve(keys_in.size());
    for (const auto& k : keys_in) {
        keys.push_back({std::get<0>(k), std::get<1>(k) - 1, std::get<2>(k), std::get<3>(k), 0.f});
    }
    std::vector<solvus::VcfPriorEntry> hits;
    {
        py::gil_scoped_release rel;
        // A listed allele whose frequency is not known counts as rare: the normal tells whether it is inherited
        solvus::query_vcf_entries_for_keys(vcf_path, std::move(keys), true, 0.0f, hits);
    }
    py::dict out;
    for (const auto& h : hits) {
        out[py::make_tuple(h.chrom, h.pos0 + 1, h.ref, h.alt)] = static_cast<double>(h.af);
    }
    return out;
}
#endif

PYBIND11_MODULE(_core, m) {
#if defined(__GLIBC__)
    mallopt(M_MMAP_THRESHOLD, 512 * 1024);
#endif
    m.doc() = "SOLVUS C++20 collapsed variational Bayes and joint EM core";
    m.def("_karyotype_grid", &karyotype_grid);
    m.def("_karyotype_fit", &karyotype_fit);
    m.def("_cheapest_cuts", [](const std::vector<double>& z_depth, const std::vector<double>& z_allele, const std::vector<double>& w, double price, int64_t least) {
        if (z_allele.size() != z_depth.size() || w.size() != z_depth.size() || least < 1) throw std::invalid_argument("bins do not fit together");
        const py::gil_scoped_release release;
        return solvus::cheapest_cuts(z_depth, z_allele, w, price, least);
    });
    m.def("_snv_mixture", [](const std::vector<int32_t>& segment, const std::vector<int32_t>& depth, const std::vector<int32_t>& alt, const std::vector<double>& major, const std::vector<double>& minor,
                             double purity, double conc, int most_steps, int exact, const std::vector<double>& ccf, const std::vector<double>& weight, int threads) {
        solvus::mutations::Mixture f;
        {
            const py::gil_scoped_release release;
            f = solvus::mutations::fit(segment, depth, alt, major, minor, purity, conc, most_steps, exact, ccf, weight, threads);
        }
        return py::make_tuple(f.ccf, f.weight, py::array_t<double>(static_cast<py::ssize_t>(f.of_clone.size()), f.of_clone.data()),
                              py::array_t<double>(static_cast<py::ssize_t>(f.copies.size()), f.copies.data()), f.ll, f.bic, f.evidence, f.converged, f.steps);
    });
    m.def("sccnv_column_stats_and_hashes", &sccnv_column_stats_and_hashes_cpp);
    m.def("sccnv_chr_parity_sums", &sccnv_chr_parity_sums_cpp);
#ifdef SOLVUS_HAVE_HTSLIB
    m.attr("HAVE_HTSLIB") = true;
    m.def("validate_inputs", &solvus::validate_and_list_contigs,
          py::arg("tumor_bam"), py::arg("normal_bam"), py::arg("ref_fasta"));
    m.def("scan_somatic_htslib", &py_scan_somatic_htslib,
          py::arg("tumor_bam"), py::arg("normal_bam"), py::arg("ref_fasta"),
          py::arg("intervals"), py::arg("threads") = 4,
          py::arg("germline_vcf") = "", py::arg("pon_vcf") = "",
          py::arg("known_somatic") = std::vector<double>{}, py::arg("known_tumor_in_normal") = 0.0);
    m.def("bam_sample_name", &py_bam_sample_name, py::arg("bam_path"));
    m.def("write_bgzf_vcf_and_index", &py_write_bgzf_vcf_and_index,
          py::arg("raw_bytes"), py::arg("tmp_gz_path"), py::arg("threads") = 4);
    m.def("query_vcf_af_htslib", &py_query_vcf_af_htslib,
          py::arg("vcf_path"), py::arg("keys"));
    m.def("call_pair", &py_call_pair,
          py::arg("tumor_bam"), py::arg("normal_bam"), py::arg("ref_fasta"),
          py::arg("intervals"), py::arg("threads") = 4,
          py::arg("seg_mu") = std::vector<double>{},
          py::arg("seg_is_loh") = std::vector<uint8_t>{},
          py::arg("germline_vcf") = std::string{},
          py::arg("pon_vcf") = std::string{});
    m.def("collapse_microhaplotypes_htslib", &py_collapse_microhaplotypes_htslib,
          py::arg("tumor_bam"), py::arg("normal_bam"), py::arg("ref_fasta"),
          py::arg("seg_chroms"), py::arg("het_seg"), py::arg("het_pos"),
          py::arg("het_t_dp"), py::arg("het_t_alt"), py::arg("threads") = 4);
#else
    m.attr("HAVE_HTSLIB") = false;
#endif
#ifdef _OPENMP
    m.attr("HAVE_OPENMP") = true;
#else
    m.attr("HAVE_OPENMP") = false;
#endif
    m.def("log_betabinom", &solvus::log_betabinom,
          py::arg("k"), py::arg("n"), py::arg("alpha"), py::arg("beta"));
    m.def("phased_baf_loglik", [](
        py::array_t<int32_t, py::array::c_style | py::array::forcecast> alt,
        py::array_t<int32_t, py::array::c_style | py::array::forcecast> dp,
        py::array_t<int64_t, py::array::c_style | py::array::forcecast> ps,
        py::array_t<int8_t, py::array::c_style | py::array::forcecast> phase,
        double p_major, double switch_err, double conc
    ) {
        size_t n = static_cast<size_t>(std::min({alt.size(), dp.size(), ps.size(), phase.size()}));
        if (conc <= 0.0) {
            return solvus::phased_baf_loglik(alt.data(), dp.data(), ps.data(), phase.data(), static_cast<int64_t>(n), p_major, switch_err);
        }
        return solvus::hmm::phased_baf_loglik(alt.data(), dp.data(), ps.data(), phase.data(), n, p_major, switch_err, conc);
    }, py::arg("alt"), py::arg("dp"), py::arg("ps"), py::arg("phase"),
       py::arg("p_major"), py::arg("switch_err"), py::arg("conc") = 0.0);
    m.def("precompute_baf_table", [](
        py::array_t<int32_t, py::array::c_style | py::array::forcecast> alt,
        py::array_t<int32_t, py::array::c_style | py::array::forcecast> dp,
        py::object ps_obj, py::object phase_obj,
        py::array_t<int64_t, py::array::c_style | py::array::forcecast> seg_offsets,
        py::array_t<double, py::array::c_style | py::array::forcecast> p_grid,
        double switch_err, double conc, int threads
    ) {
        if (alt.size() != dp.size()) {
            throw py::value_error("alt and dp must have equal length");
        }
        bool has_ps = !ps_obj.is_none();
        bool has_phase = !phase_obj.is_none();
        if (has_ps != has_phase) {
            throw py::value_error("ps and phase must either both be provided or both be None");
        }
        bool is_phased = has_ps && has_phase;
        py::array_t<int64_t, py::array::c_style | py::array::forcecast> ps_arr;
        py::array_t<int8_t, py::array::c_style | py::array::forcecast> ph_arr;
        const int64_t* ps_p = nullptr;
        const int8_t* ph_p = nullptr;
        if (is_phased) {
            ps_arr = ps_obj.cast<py::array_t<int64_t, py::array::c_style | py::array::forcecast>>();
            ph_arr = phase_obj.cast<py::array_t<int8_t, py::array::c_style | py::array::forcecast>>();
            if (ps_arr.size() != alt.size() || ph_arr.size() != alt.size()) {
                throw py::value_error("ps, phase, and alt must have equal length");
            }
            ps_p = ps_arr.data();
            ph_p = ph_arr.data();
        }
        size_t n_segs = (seg_offsets.size() > 0) ? static_cast<size_t>(seg_offsets.size() - 1) : 0;
        size_t n_grid = static_cast<size_t>(p_grid.size());
        validate_csr_offsets(seg_offsets.data(), n_segs, static_cast<int64_t>(alt.size()));
        std::vector<double> tab;
        {
            py::gil_scoped_release rel;
            tab = solvus::hmm::precompute_baf_table(alt.data(), dp.data(), ps_p, ph_p, is_phased,
                                                    seg_offsets.data(), n_segs, p_grid.data(), n_grid, switch_err, conc, threads);
        }
        py::array_t<double> out({static_cast<py::ssize_t>(n_segs), static_cast<py::ssize_t>(n_grid)});
        if (!tab.empty()) std::memcpy(out.mutable_data(), tab.data(), tab.size() * sizeof(double));
        return out;
    }, py::arg("alt"), py::arg("dp"), py::arg("ps"), py::arg("phase"),
       py::arg("seg_offsets"), py::arg("p_grid"), py::arg("switch_err"), py::arg("conc") = 0.0, py::arg("threads") = 1);
    m.def("phased_baf_segments_grid", &py_phased_baf_segments_grid,
          py::arg("seg_offsets"), py::arg("alt"), py::arg("dp"), py::arg("ps"),
          py::arg("phase"), py::arg("p_grid"), py::arg("switch_err"),
          py::arg("kappa") = 1e9, py::arg("p_center") = 0.5, py::arg("threads") = 1);
    m.def("phased_baf_fb_switches", &py_phased_baf_fb_switches,
          py::arg("seg_offsets"), py::arg("alt"), py::arg("dp"), py::arg("ps"),
          py::arg("phase"), py::arg("seg_p_major"), py::arg("switch_err"),
          py::arg("kappa") = 1e9, py::arg("p_center") = 0.5, py::arg("threads") = 1);
    m.def("ploidy_segment_loglik", &py_ploidy_segment_loglik,
          py::arg("lrr"), py::arg("baf_counts"), py::arg("rho"), py::arg("psi"),
          py::arg("n_a"), py::arg("n_b"), py::arg("sigma_lrr"));
    m.def("score_somatic_locus", &py_score_somatic_locus,
          py::arg("counts"), py::arg("channel"));
    m.def("fit_rtbb_map", &py_fit_rtbb_map,
          py::arg("hist"), py::arg("dpsum"), py::arg("sites"),
          py::arg("pi_g"), py::arg("mu0"), py::arg("kap0"),
          py::arg("mu_lo") = 1e-7, py::arg("mu_hi") = 0.25,
          py::arg("kap_lo") = 0.5, py::arg("kap_hi") = 40000.0,
          py::arg("sig_k") = 1.5, py::arg("sig_m") = 2.0);
    m.def("fit_rtbb3_map", &py_fit_rtbb3_map,
          py::arg("hist"), py::arg("dpsum"), py::arg("sites"),
          py::arg("pi_g"), py::arg("mu0"), py::arg("kap0"),
          py::arg("mu_lo") = 1e-7, py::arg("mu_hi") = 0.25,
          py::arg("kap_lo") = 0.5, py::arg("kap_hi") = 40000.0,
          py::arg("sig_k") = 1.5, py::arg("sig_m") = 2.5);
}
