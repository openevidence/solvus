#pragma once
// Somatic single-base calls from a tumour and its matched normal (see noise_field.hpp for the model).
#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace solvus {

struct SnvCall {
    std::string chrom;
    int64_t pos0 = 0;
    char ref = 'N', alt = 'N';
    const char* filter = "PASS";
    double vaf = 0, log_bf = 0, post = 0;
    int t_dp = 0, t_ref = 0, t_alt = 0, n_dp = 0, n_alt = 0, f1r2 = 0, f2r1 = 0, fwd = 0, rev = 0, segment = 0;
    bool emit_filtered = false, single_lib = false;
    float stack_rate = 0.f, het_rate = 1e-3f;
    std::array<float, 23> chance{};  // of every explanation, and of every kind of artifact, see noise::Posterior
};

// How much likelier what is known of the molecules' inherited copies makes each way in which a change can be on them
// (logarithms): on one copy and new, on one copy and inherited, on one copy in both libraries, on either as it comes
struct CopyGain {
    float fresh = 0, inherited = 0, shared = 0, none = 0;
};

struct SnvInterval {
    std::string chrom;
    int64_t start = 0, end = 0;
    int segment = 0;
};

struct TumorOnlyConfig {
    mutable std::vector<double> seg_mu;      // per-segment major germline BAF in [0.50, 0.997]
    mutable std::vector<uint8_t> seg_is_loh; // 1 if segment is pure LOH (0 interior germline hets)
    std::string germline_vcf;
    std::string pon_vcf;
};

struct SnvReport {  // how the noise model fitted this pair
    int iterations = 0;
    double callable = 0, somatic = 0, private_normal = 0, log_evidence = 0, population = 1;
    double inherited = 0;             // inherited alleles, for every position
    double artifacts[3] = {0, 0, 0};  // sites explained as artifacts: both libraries, tumour only, normal only
    double error_sites = 0, expected_error_sites = 0;
    // fragment pairs with identical ends and with ends shifted by one base, tumour and normal: how many were examined,
    // share taken to be copies of one molecule
    double pairs[2][2] = {{0, 0}, {0, 0}}, copies[2][2] = {{1, 0}, {1, 0}};
    double strand_design[2] = {0, 0};  // excess unevenness of real alleles over the strands
    std::vector<double> fractions,
        found;  // a grid of allele fractions, somatic variants found at each where the normal can tell
    double tumour_in_normal = 0;          // share of tumour DNA in the normal
    double tumour_in_normal_odds = 0;     // log odds that it has any, against none
    double tumour_in_normal_law[4] = {};  // how that share differs from place to place, see noise::Fit::leak_law
    std::vector<SnvInterval> lost;        // stretches of which the normal has lost one of the person's two copies
    double somatic_where_lost = 1;        // chance that an allele of the tumour alone is somatic there, not inherited
    bool barcoded = false;  // molecules carry barcodes: this model does not read those, nothing was called
    struct Allele {
        int64_t pos0;
        int contig, base;  // contig: its number in `contigs`; base: A, C, G, T as 0 to 3
    };
    struct Split {
        int64_t pos0;
        int contig, side[2];
        double sure, wrong;
    };
    std::vector<std::string> contigs;
    std::vector<Allele> variants;  // alleles that are variants, inherited or somatic, rather than errors
    std::vector<Split> splits;     // where the person is heterozygous: how many of the normal's molecules show either
                                   // allele, the chance that it is so, and that a molecule shows the wrong one
    std::vector<Allele> doubtful;  // the bases that call_snvs returns, in its order
    struct HetObs {
        int32_t seg = 0;
        int64_t pos0 = 0;
        int32_t dp = 0, alt = 0;
    };
    struct PairedHetObs {
        int32_t seg = 0;
        int64_t pos0 = 0;
        int32_t t_dp = 0, t_alt = 0, n_dp = 0;
    };
    struct CnvDepthBin {
        int32_t seg_id = 0;
        std::string chrom;
        int64_t start0 = 0, end0 = 0;
        uint64_t t_reads = 0, n_reads = 0;
        uint32_t gc_bases = 0, acgt_bases = 0;
        uint64_t depth = 0, depth2 = 0;  // of the normal (of a tumour alone), summed over the bases, and its square
    };
    std::vector<HetObs> to_hets;
    std::vector<PairedHetObs> paired_hets;
    std::vector<CnvDepthBin> depth_bins;
    bool no_qual[2] = {false, false};
    bool unmarked_dups[2] = {false, false};
    double est_dup_rate[2] = {0.0, 0.0};
    double tumor_error_rate = 5e-4, plain_del_rate = 1.2e-4, median_chunk_k2_rate = 0.0;
    double unlisted_het_share = 1.0;
    std::vector<double> shared;    // of the normal's molecules over a place, those that also lie over another one, by
                                   // noise::distances()
};

// Every base that may be new by what molecules show there. Throws std::runtime_error on unreadable input.
std::vector<SnvCall> call_snvs(const std::string& tumour, const std::string& normal, const std::string& fasta,
                               const std::vector<SnvInterval>& intervals, int threads, SnvReport& report,
                               const TumorOnlyConfig& to_cfg = {});

// The calls: what the inherited copies tell (nothing, or one for every base found) weighs the explanations, and what has less
// than one chance in twenty is left out
void conclude(std::vector<SnvCall>& found, const std::vector<CopyGain>& copies, double wrong_label = .005);

}  // namespace solvus
