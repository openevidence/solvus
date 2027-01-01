#pragma once
// Somatic insertions and deletions from a tumour and its matched normal (see gap_model.hpp for the model).
#include <cstdint>
#include <string>
#include <vector>

#include "solvus_core/snv_caller.hpp"
#include "solvus_core/sv_caller.hpp"

namespace solvus {

struct IndelCall {
    std::string chrom, ref, alt;  // as in a VCF: at the left-most place, with the base in front
    int64_t pos0 = 0;
    const char* filter = "PASS";
    double vaf = 0, log_bf = 0, post = 0;
    int t_dp = 0, t_ref = 0, t_alt = 0, n_dp = 0, n_alt = 0, f1r2 = 0, f2r1 = 0, fwd = 0, rev = 0, segment = 0;
};

struct IndelReport {
    std::vector<SvCall> sv_calls;  // how the model fitted this pair
    int rounds = 0;
    double stretches = 0;  // repeats and other places that were looked at allele by allele
    double somatic = 0, normal_only = 0, both = 0,
           tumour_errors = 0;  // further alleles by sort, those of errors included
    std::vector<CopyGain> copies;
    double wrong_label = .005;  // for every base in SnvReport::doubtful, what the inherited copies of its molecules tell
};

// told: what the single bases of the same pair have told. Throws std::runtime_error on unreadable input.
std::vector<IndelCall> call_indels(const std::string& tumour, const std::string& normal, const std::string& fasta,
                                   const std::vector<SnvInterval>& intervals, int threads, const SnvReport& told,
                                   IndelReport& report, const TumorOnlyConfig& to_cfg = {});

}  // namespace solvus
