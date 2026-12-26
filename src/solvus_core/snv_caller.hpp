#pragma once
// Somatic single-base calls from a tumour and its matched normal (see noise_field.hpp for the model).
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
};

struct SnvInterval {
    std::string chrom;
    int64_t start = 0, end = 0;
    int segment = 0;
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
    std::vector<double> shared;    // of the normal's molecules over a place, those that also lie over another one, by
                                   // noise::distances()
};

// Throws std::runtime_error on unreadable input.
std::vector<SnvCall> call_snvs(const std::string& tumour, const std::string& normal, const std::string& fasta,
                               const std::vector<SnvInterval>& intervals, int threads, SnvReport& report);

}  // namespace solvus
