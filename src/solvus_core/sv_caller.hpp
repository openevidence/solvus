#pragma once
// Unified zero-tuning single-pass somatic structural variant caller (Paired & Tumor-Only):
//   - Deletions (> 2,500 bp <DEL>; <= 2,500 bp incl. tile-crossing handled by gap::Model)
//   - Tandem duplications (> 2,500 bp <DUP>)
//   - Reciprocal inversions (>= 50 bp <INV>)
//   - Inter-chromosomal translocations & foldback rearrangements (VCF v4.3 paired SVTYPE=BND + MATEID)
#include <algorithm>
#include <compare>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <map>
#include <numeric>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

namespace solvus {

enum class SvKind : uint8_t { kDel = 0, kDup = 1, kInv = 2, kBnd = 3 };

struct SvJunctionObs {
    int32_t tid1 = 0;      // canonical BAM header tid of breakpoint 1
    int32_t tid2 = 0;      // canonical BAM header tid of breakpoint 2 (used by kBnd)
    SvKind kind = SvKind::kDel;
    uint8_t library = 0;   // 0: tumour, 1: normal
    uint8_t reverse = 0;   // canonical molecule orientation (0: 5' side1->side2, 1: 5' side2->side1)
    uint8_t f1r2 = 0;      // pair orientation
    uint8_t ori = 0;       // for kInv: 0=3'-3' ([p[t), 1=5'-5' (t]p]); for kBnd: bit0=right1, bit1=right2
    uint8_t mq1 = 0;
    uint8_t mq2 = 0;
    int32_t rstart = 0;    // alignment start for distinct-footprint check
    int64_t pos0 = 0;      // 0-based coordinate of breakpoint 1 (anchor base)
    int64_t end1 = 0;      // for kDel/kDup/kInv: 1-based END; for kBnd: 0-based coordinate of breakpoint 2
    int64_t svlen = 0;     // negative for DEL, positive for DUP/INV, 0 for BND
    uint64_t mol = 0;      // template molecule hash (qname)
    auto operator<=>(const SvJunctionObs&) const = default;  // where all else is equal: threads bring them in any order
};

struct SvCall {
    std::string chrom, ref, alt, svtype, id, mate_id, mate_chrom;
    int64_t pos0 = 0;
    int64_t end1 = 0;
    int64_t svlen = 0;
    int64_t mate_pos1 = 0;
    const char* filter = "PASS";
    double vaf = 0, log_bf = 0, post = 0;
    int t_dp = 0, t_ref = 0, t_alt = 0, n_dp = 0, n_alt = 0, f1r2 = 0, f2r1 = 0, fwd = 0, rev = 0, segment = 0, mate_segment = 0;
};

}  // namespace solvus

#if SOLVUS_HAVE_HTSLIB || defined(HTSLIB_HTS_H)
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/tbx.h>

#include "solvus_core/snv_caller.hpp"
#include "solvus_core/noise_field.hpp"
#include "solvus_core/noise_reads.hpp"

namespace solvus {

namespace sv_detail {

inline double log_add(double a, double b) noexcept {
    if (a < b) std::swap(a, b);
    return b <= -1e200 ? a : a + std::log1p(std::exp(std::max(-700.0, b - a)));
}

inline double log_binom_exact(int k, int n, double p) noexcept {
    p = std::clamp(p, 1e-12, 1.0 - 1e-12);
    return noise::gamma_log(n + 1.0) - noise::gamma_log(k + 1.0) - noise::gamma_log(n - k + 1.0)
         + k * std::log(p) + (n - k) * std::log1p(-p);
}

inline double log_betabinom_exact(int k, int n, double mean, double conc) noexcept {
    mean = std::clamp(mean, 1e-9, 1.0 - 1e-9);
    const double a = std::max(1e-6, mean * conc), b = std::max(1e-6, (1.0 - mean) * conc);
    return noise::gamma_log(n + 1.0) - noise::gamma_log(k + 1.0) - noise::gamma_log(n - k + 1.0)
         + noise::gamma_log(k + a) + noise::gamma_log(n - k + b) - noise::gamma_log(n + a + b)
         + noise::gamma_log(a + b) - noise::gamma_log(a) - noise::gamma_log(b);
}

inline uint64_t qname_hash(const bam1_t* b) noexcept {
    uint64_t h = 1469598103934665603ULL;
    for (const char* c = bam_get_qname(b); *c; ++c) {
        h = (h ^ static_cast<uint8_t>(*c)) * 1099511628211ULL;
    }
    return h ^ (h >> 29);
}

// One other alignment of a read, from its SA tag
struct SplitPart {
    std::string_view contig;
    bool reverse = false;
    int64_t from = 0, to = 0, mapq = 0;           // 0-based, half open
    int64_t lead = 0, shown = 0, trail = 0;       // bases cut off before it, in it, and cut off behind it, as aligned
};
template <class F>
inline void each_split_part(const bam1_t* b, F&& use) {  // until use() returns true
    const uint8_t* aux = bam_aux_get(b, "SA");
    if (!aux || (*aux != 'Z' && *aux != 'H')) return;
    const auto number = [](std::string_view s) {
        int64_t n = 0;
        for (const char c : s)
            if (c >= '0' && c <= '9' && n <= 100000000000LL) n = 10 * n + (c - '0');
        return n;
    };
    std::string_view rest(bam_aux2Z(aux));
    while (!rest.empty()) {
        const size_t semi = rest.find(';');
        std::string_view one = rest.substr(0, semi);
        rest = semi == std::string_view::npos ? std::string_view{} : rest.substr(semi + 1);
        std::string_view field[6];
        size_t n = 0;
        for (; n < 6 && !one.empty(); ++n) {
            const size_t comma = one.find(',');
            field[n] = one.substr(0, comma);
            one = comma == std::string_view::npos ? std::string_view{} : one.substr(comma + 1);
        }
        if (n < 5 || field[0].empty() || (field[2] != "+" && field[2] != "-")) continue;
        SplitPart p;
        p.contig = field[0];
        p.reverse = field[2] == "-";
        p.from = number(field[1]) - 1;
        p.mapq = number(field[4]);
        if (p.from < 0) continue;
        int64_t reference = 0, run = 0;
        for (const char c : field[3]) {
            if (c >= '0' && c <= '9') {
                if (run <= 100000000LL) run = 10 * run + (c - '0');
                continue;
            }
            if (c == 'S' || c == 'H') (p.shown ? p.trail : p.lead) += run;
            else if (c == 'M' || c == '=' || c == 'X' || c == 'I') p.shown += run, p.trail = 0;
            if (c == 'M' || c == '=' || c == 'X' || c == 'D' || c == 'N') reference += run;
            run = 0;
        }
        p.to = p.from + reference;
        if (use(p)) return;
    }
}

// The junctions that one alignment shows, told where the alignment begins: a deletion longer than `longest` within it, and its
// joins to the read's other alignments. Records of one read tell the same molecule, which counts once
inline void harvest_junctions(const bam1_t* b, int library, int32_t tid, sam_hdr_t* tumour_header, const std::string& chrom,
                              int64_t span_from, int64_t span_to, int64_t longest, std::vector<SvJunctionObs>& out, uint64_t* molecules) {
    constexpr int kSure = 20, kTurned = 25, kElsewhere = 30;  // mapping qualities: on one strand, on both, on two contigs
    constexpr int64_t kAligned = 28, kApart = 160, kShared = 25;  // bases aligned on either side; inserted or told twice between them; of these, microhomology
    const int mapq = b->core.qual;
    if (mapq < kSure || !b->core.n_cigar) return;
    const uint16_t flag = b->core.flag;
    const uint32_t *cigar = bam_get_cigar(b), n_cigar = b->core.n_cigar;
    const auto is_aligned = [](int op) { return op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF; };
    const auto is_clip = [](int op) { return op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP; };
    const int64_t from = b->core.pos, to = bam_endpos(b);
    const bool own = span_from <= from && from < span_to;
    const bool reverse = (flag & BAM_FREVERSE) != 0;
    const uint8_t f1r2 = ((flag & BAM_FPAIRED) ? ((flag & BAM_FREAD2) != 0) == reverse : !reverse) ? 1 : 0;
    const uint8_t sure = static_cast<uint8_t>(std::min(60, mapq)), lib = static_cast<uint8_t>(library), rev = reverse ? 1 : 0;
    if (!(flag & BAM_FSUPPLEMENTARY)) {
        if (molecules && own && !(flag & BAM_FREAD2)) *molecules += static_cast<uint64_t>((std::max<int64_t>(150, to - from) + 150) / 300);
        int64_t at = from, before = 0, all = 0;
        for (uint32_t i = 0; i < n_cigar; ++i)
            if (is_aligned(static_cast<int>(bam_cigar_op(cigar[i])))) all += bam_cigar_oplen(cigar[i]);
        for (uint32_t i = 0; i < n_cigar; ++i) {
            const int op = static_cast<int>(bam_cigar_op(cigar[i]));
            const int64_t n = bam_cigar_oplen(cigar[i]);
            if (op == BAM_CDEL && n > longest && at > 0 && before >= kAligned && all - before >= kAligned && span_from < at && at <= span_to)
                out.push_back({tid, tid, SvKind::kDel, lib, rev, f1r2, 0, sure, sure, static_cast<int32_t>(from), at - 1, at + n, -n, qname_hash(b)});
            if (is_aligned(op)) before += n;
            if (is_aligned(op) || op == BAM_CDEL || op == BAM_CREF_SKIP) at += n;
        }
    }
    if (!own || !(is_clip(static_cast<int>(bam_cigar_op(cigar[0]))) || is_clip(static_cast<int>(bam_cigar_op(cigar[n_cigar - 1]))))) return;
    int64_t lead = 0, shown = 0, trail = 0;
    for (uint32_t i = 0; i < n_cigar; ++i) {
        const int op = static_cast<int>(bam_cigar_op(cigar[i]));
        const int64_t n = bam_cigar_oplen(cigar[i]);
        if (is_clip(op)) (shown ? trail : lead) += n;
        else if (is_aligned(op) || op == BAM_CINS) shown += n, trail = 0;
    }
    if (shown < kAligned) return;
    each_split_part(b, [&](const SplitPart& p) {
        if (p.mapq < kSure || p.shown < kAligned) return false;
        const uint8_t sure2 = static_cast<uint8_t>(std::min<int64_t>(60, p.mapq));
        const int32_t outline = [&] {  // tells copies of one molecule from others
            const auto ends = [](int64_t x, int64_t y) { return (static_cast<uint64_t>(x / 4) * 11400714819323198485ULL) ^ static_cast<uint64_t>(y / 4); };
            uint64_t k1 = ends(from, to), k2 = ends(p.from, p.to);
            if (k2 < k1) std::swap(k1, k2);
            const uint64_t mix = (k1 * 14029467366897019727ULL) ^ k2;
            return static_cast<int32_t>((mix ^ (mix >> 31)) & 0x7fffffffULL);
        }();
        const bool here = p.contig == chrom;
        if (here && p.reverse == reverse) {
            if (lead == p.lead) return false;
            const bool first = lead < p.lead;  // this alignment holds the read's earlier bases
            const int64_t a_from = first ? from : p.from, a_to = first ? to : p.to, b_from = first ? p.from : from, b_to = first ? p.to : to;
            const int64_t between = first ? p.lead - (lead + shown) : lead - (p.lead + p.shown);
            if (std::abs(between) > kApart) return false;
            if (b_from > a_to) {
                const int64_t end = a_to - (between < 0 && between >= -kShared ? -between : 0), gone = b_from - end;
                if (gone > longest && end >= 1) out.push_back({tid, tid, SvKind::kDel, lib, rev, f1r2, 0, sure, sure2, outline, end - 1, b_from, -gone, qname_hash(b)});
            } else if (a_to - b_from > longest && (b_from < a_from - kShared || b_to > a_to + kShared)) {
                out.push_back({tid, tid, SvKind::kDup, lib, rev, f1r2, 0, sure, sure2, outline, std::max<int64_t>(0, b_from - 1), a_to, a_to - b_from, qname_hash(b)});
            }
            return false;
        }
        const int least = here ? kTurned : kElsewhere;
        if (mapq < least || p.mapq < least) return false;
        const int64_t mine = reverse ? trail : lead, its = p.reverse ? p.trail : p.lead;  // where they begin in the molecule as it was read
        if (mine == its) return false;
        const bool first = mine < its;
        if (std::abs(first ? its - (mine + shown) : mine - (its + p.shown)) > kApart) return false;
        const int64_t a_from = first ? from : p.from, a_to = first ? to : p.to, b_from = first ? p.from : from, b_to = first ? p.to : to;
        const bool a_plus = first ? !reverse : !p.reverse, b_plus = first ? !p.reverse : !reverse;
        int64_t at_a = a_plus ? std::max<int64_t>(0, a_to - 1) : a_from, at_b = b_plus ? b_from : std::max<int64_t>(0, b_to - 1);
        if (here) {
            const int64_t u = std::min(at_a, at_b), w = std::max(at_a, at_b);
            if (w - u >= 50) out.push_back({tid, tid, SvKind::kInv, lib, static_cast<uint8_t>(at_a <= at_b ? 0 : 1), f1r2, static_cast<uint8_t>(a_plus ? 1 : 0), sure, sure2, outline, u, w + 1, w - u, qname_hash(b)});
            return false;
        }
        const int32_t other = sam_hdr_name2tid(tumour_header, std::string(p.contig).c_str());
        if (other < 0 || other == tid) return false;
        int32_t tid_a = first ? tid : other, tid_b = first ? other : tid;
        bool right_a = a_plus, right_b = !b_plus;
        uint8_t turned = 0;
        if (std::tie(tid_b, at_b, right_b) < std::tie(tid_a, at_a, right_a)) {
            std::swap(tid_a, tid_b);
            std::swap(at_a, at_b);
            std::swap(right_a, right_b);
            turned = 1;
        }
        out.push_back({tid_a, tid_b, SvKind::kBnd, lib, turned, f1r2, static_cast<uint8_t>((right_a ? 1 : 0) | (right_b ? 2 : 0)), sure, sure2, outline, at_a, at_b, 0, qname_hash(b)});
        return false;
    });
}

inline char bam_base_char(const uint8_t* seq, int idx) noexcept {
    static constexpr char kMap[16] = {'N','A','C','N','G','N','N','N','T','N','N','N','N','N','N','N'};
    return kMap[bam_seqi(seq, idx) & 15];
}

inline std::string revcomp_str(const std::string& s) {
    std::string out(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        const char c = s[s.size() - 1 - i];
        out[i] = c == 'A' ? 'T' : c == 'T' ? 'A' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'N';
    }
    return out;
}

inline std::string make_bnd_alt(char anc, bool self_right, const std::string& mate_chr, int64_t mate_pos1, bool mate_right) {
    const char br = mate_right ? ']' : '[';
    const std::string coord = std::string(1, br) + mate_chr + ":" + std::to_string(mate_pos1) + std::string(1, br);
    return self_right ? (std::string(1, anc) + coord) : (coord + std::string(1, anc));
}

inline bool clip_matches_partner_seq(
    const bam1_t* b,
    int lead_s,
    int trail_s,
    bool right_clip,
    const std::string& partner_ref
) noexcept {
    if (partner_ref.size() < 12 || b->core.l_qseq < 24) return false;
    const uint8_t* seq = bam_get_seq(b);
    const int qlen = b->core.l_qseq;
    const int cmp_len = std::min<int>(14, static_cast<int>(partner_ref.size()));
    if (right_clip) {
        if (trail_s < cmp_len) return false;
        const int q0 = qlen - trail_s;
        int best_hits = 0;
        for (int shift = -2; shift <= 2; ++shift) {
            int hits = 0, tot = 0;
            for (int i = 0; i < cmp_len; ++i) {
                const int pi = i + shift;
                if (pi < 0 || pi >= static_cast<int>(partner_ref.size()) || q0 + i >= qlen) continue;
                ++tot;
                if (bam_base_char(seq, q0 + i) == partner_ref[static_cast<size_t>(pi)]) ++hits;
            }
            if (tot >= 10 && hits > best_hits) best_hits = hits;
        }
        return best_hits * 14 >= cmp_len * 10;
    } else {
        if (lead_s < cmp_len) return false;
        const int q_end = lead_s;
        int best_hits = 0;
        for (int shift = -2; shift <= 2; ++shift) {
            int hits = 0, tot = 0;
            for (int i = 0; i < cmp_len; ++i) {
                const int qi = q_end - cmp_len + i;
                const int pi = static_cast<int>(partner_ref.size()) - cmp_len + i + shift;
                if (qi < 0 || qi >= qlen || pi < 0 || pi >= static_cast<int>(partner_ref.size())) continue;
                ++tot;
                if (bam_base_char(seq, qi) == partner_ref[static_cast<size_t>(pi)]) ++hits;
            }
            if (tot >= 10 && hits > best_hits) best_hits = hits;
        }
        return best_hits * 14 >= cmp_len * 10;
    }
}

inline bool sv_panel_hit(htsFile* vfp, tbx_t* tbx, const std::string& chrom, int64_t pos0, SvKind kind) {
    if (!vfp || !tbx) return false;
    int tid = tbx_name2id(tbx, chrom.c_str());
    if (tid < 0) {
        std::string alt_c = (chrom.rfind("chr", 0) == 0) ? chrom.substr(3) : ("chr" + chrom);
        tid = tbx_name2id(tbx, alt_c.c_str());
    }
    if (tid < 0) return false;
    hts_itr_t* itr = tbx_itr_queryi(tbx, tid, std::max<hts_pos_t>(0, pos0 - 250), pos0 + 250);
    if (!itr) return false;
    kstring_t ks = {0, 0, nullptr};
    bool hit = false;
    while (tbx_itr_next(vfp, tbx, itr, &ks) >= 0) {
        if (!ks.s || ks.l == 0 || ks.s[0] == '#') continue;
        std::string_view sv(ks.s, ks.l);
        size_t t1 = sv.find('\t'); if (t1 == std::string_view::npos) continue;
        size_t t2 = sv.find('\t', t1 + 1); if (t2 == std::string_view::npos) continue;
        int64_t vp1 = 0;
        for (char c : sv.substr(t1 + 1, t2 - t1 - 1)) if (c >= '0' && c <= '9') vp1 = vp1 * 10 + (c - '0');
        if (std::abs((vp1 - 1) - pos0) > 250) continue;
        size_t t3 = sv.find('\t', t2 + 1); if (t3 == std::string_view::npos) continue;
        size_t t4 = sv.find('\t', t3 + 1); if (t4 == std::string_view::npos) continue;
        size_t t5 = sv.find('\t', t4 + 1); if (t5 == std::string_view::npos) continue;
        std::string_view r_col = sv.substr(t3 + 1, t4 - t3 - 1);
        std::string_view a_col = sv.substr(t4 + 1, t5 - t4 - 1);
        const bool is_sv_rec = (a_col.find('<') != std::string_view::npos || a_col.find('[') != std::string_view::npos
                             || a_col.find(']') != std::string_view::npos || std::abs(static_cast<int64_t>(a_col.size()) - static_cast<int64_t>(r_col.size())) >= 50
                             || sv.find("SVTYPE=") != std::string_view::npos);
        if (!is_sv_rec) continue;
        if (kind == SvKind::kBnd && (a_col.find('[') != std::string_view::npos || a_col.find(']') != std::string_view::npos || sv.find("SVTYPE=BND") != std::string_view::npos)) { hit = true; break; }
        if (kind == SvKind::kDel && (a_col == "<DEL>" || sv.find("SVTYPE=DEL") != std::string_view::npos || static_cast<int64_t>(r_col.size()) >= static_cast<int64_t>(a_col.size()) + 50)) { hit = true; break; }
        if (kind == SvKind::kDup && (a_col == "<DUP>" || a_col.rfind("<DUP", 0) == 0 || sv.find("SVTYPE=DUP") != std::string_view::npos || static_cast<int64_t>(a_col.size()) >= static_cast<int64_t>(r_col.size()) + 50)) { hit = true; break; }
        if (kind == SvKind::kInv && (a_col == "<INV>" || sv.find("SVTYPE=INV") != std::string_view::npos)) { hit = true; break; }
    }
    std::free(ks.s);
    tbx_itr_destroy(itr);
    return hit;
}

struct BpMetrics {
    int clean_ref = 0;
    int clip_discord = 0;
    int partner_match = 0;
    int partner_other = 0;
    int low_mq = 0;
    int total_reads = 0;
};

inline BpMetrics inspect_breakpoint(
    samFile* fp,
    sam_hdr_t* hdr,
    hts_idx_t* idx,
    faidx_t* fai,
    bam1_t* b,
    const std::string& chrom,
    int64_t bp0,
    bool expect_right_clip,
    const std::string& partner_chrom,
    int64_t partner_bp0,
    bool partner_right,
    bool verify_unsplit_clip_seq,
    const std::vector<uint64_t>& known_alt_mols
) {
    BpMetrics m;
    if (!fp || !hdr || !idx) return m;
    const int tid = sam_hdr_name2tid(hdr, chrom.c_str());
    if (tid < 0) return m;
    const int64_t w_lo = std::max<int64_t>(0, bp0 - 150), w_hi = bp0 + 150;
    noise::Handle<hts_itr_t> itr(sam_itr_queryi(idx, tid, w_lo, w_hi));
    if (!itr) return m;

    std::string partner_ref;
    if (verify_unsplit_clip_seq && fai && faidx_has_seq(fai, partner_chrom.c_str()) > 0) {
        const bool inv_join = (expect_right_clip == partner_right);
        int64_t p_lo = 0, p_hi = 0;
        if (!inv_join) {
            p_lo = expect_right_clip ? std::max<int64_t>(0, partner_bp0 - 2) : std::max<int64_t>(0, partner_bp0 - 16);
            p_hi = expect_right_clip ? (partner_bp0 + 16) : (partner_bp0 + 2);
        } else {
            p_lo = expect_right_clip ? std::max<int64_t>(0, partner_bp0 - 16) : std::max<int64_t>(0, partner_bp0 - 2);
            p_hi = expect_right_clip ? (partner_bp0 + 2) : (partner_bp0 + 16);
        }
        hts_pos_t flen = 0;
        if (char* s = faidx_fetch_seq64(fai, partner_chrom.c_str(), p_lo, p_hi, &flen)) {
            partner_ref.assign(s, static_cast<size_t>(std::max<hts_pos_t>(0, flen)));
            for (char& ch : partner_ref) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
            std::free(s);
            if (inv_join) partner_ref = revcomp_str(partner_ref);
        }
    }

    std::vector<uint64_t> seen_ref, seen_clip;
    while (sam_itr_next(fp, itr.get(), b) >= 0) {
        const uint16_t fl = b->core.flag;
        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP)) continue;
        const int64_t rs = b->core.pos, re = bam_endpos(b);
        if (re <= bp0 - 20 || rs >= bp0 + 20) continue;
        ++m.total_reads;
        if (b->core.qual < 20) ++m.low_mq;
        if (fl & BAM_FSUPPLEMENTARY) continue;

        const uint64_t mh = qname_hash(b);
        if (std::binary_search(known_alt_mols.begin(), known_alt_mols.end(), mh)) continue;

        const uint32_t* cig = bam_get_cigar(b);
        const uint32_t nc = b->core.n_cigar;
        int lead_clip = 0, trail_clip = 0, lead_soft = 0, trail_soft = 0;
        bool seen_aln = false, has_big_indel = false;
        int64_t rp = rs;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cig[ci]);
            const int ln = static_cast<int>(bam_cigar_oplen(cig[ci]));
            if (op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) {
                if (!seen_aln) {
                    lead_clip += ln;
                    if (op == BAM_CSOFT_CLIP) lead_soft += ln;
                } else {
                    trail_clip += ln;
                    if (op == BAM_CSOFT_CLIP) trail_soft += ln;
                }
            } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                seen_aln = true;
                trail_clip = 0;
                trail_soft = 0;
                rp += ln;
            } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                if (op == BAM_CDEL && ln >= 100 && rp <= bp0 + 25 && rp + ln >= bp0 - 25) has_big_indel = true;
                rp += ln;
            } else if (op == BAM_CINS) {
                if (ln >= 100 && std::abs(rp - bp0) <= 25) has_big_indel = true;
            }
        }

        const bool right_clip_near = trail_clip >= 10 && std::abs(re - bp0) <= 18;
        const bool left_clip_near  = lead_clip >= 10 && std::abs(rs - bp0) <= 18;
        const bool oriented_clip = expect_right_clip ? right_clip_near : left_clip_near;

        if (oriented_clip || has_big_indel) {
            bool sa_matched = false;
            if (oriented_clip) {
                bool first = true, other = false;
                each_split_part(b, [&](const SplitPart& p) {
                    if (p.contig == partner_chrom && (std::abs(p.from - partner_bp0) <= 600 || std::abs(p.to - partner_bp0) <= 600)) sa_matched = true;
                    if (first) other = (p.contig != chrom && p.contig != partner_chrom) || p.mapq < 20;
                    first = false;
                    return sa_matched;
                });
                if (b->core.qual >= 20) {
                    if (sa_matched) ++m.partner_match;
                    else if (other) ++m.partner_other;
                }
            }
            const bool count_clip = has_big_indel || sa_matched || !verify_unsplit_clip_seq
                                  || clip_matches_partner_seq(b, lead_soft, trail_soft, expect_right_clip, partner_ref);
            if (count_clip) seen_clip.push_back(mh);
            continue;
        }

        if (b->core.qual >= 20 && rs <= bp0 - 12 && re >= bp0 + 12 && !right_clip_near && !left_clip_near) {
            seen_ref.push_back(mh);
        }
    }
    std::sort(seen_ref.begin(), seen_ref.end());
    seen_ref.erase(std::unique(seen_ref.begin(), seen_ref.end()), seen_ref.end());
    std::sort(seen_clip.begin(), seen_clip.end());
    seen_clip.erase(std::unique(seen_clip.begin(), seen_clip.end()), seen_clip.end());
    m.clean_ref = static_cast<int>(seen_ref.size());
    m.clip_discord = static_cast<int>(seen_clip.size());
    return m;
}

inline char fetch_anchor_base(faidx_t* fai, const std::string& ch, int64_t pos0) {
    if (!fai || faidx_has_seq(fai, ch.c_str()) <= 0) return 'N';
    hts_pos_t fetched = 0;
    char* seq_ptr = faidx_fetch_seq64(fai, ch.c_str(), pos0, pos0, &fetched);
    char anc_base = 'N';
    if (seq_ptr) {
        if (fetched == 1) {
            const char u = static_cast<char>(std::toupper(static_cast<unsigned char>(seq_ptr[0])));
            if (u == 'A' || u == 'C' || u == 'G' || u == 'T') anc_base = u;
        }
        std::free(seq_ptr);
    }
    return anc_base;
}

}  // namespace sv_detail

inline std::vector<SvCall> call_somatic_svs(
    const std::string& tumour_bam,
    const std::string& normal_bam,
    const std::string& fasta_path,
    const std::vector<std::string>& chroms,
    const std::vector<SnvInterval>& intervals,
    const SnvReport& told,
    std::vector<SvJunctionObs>& obs,
    const std::vector<uint64_t>& molecules_by_chrom,  // of the tumour, in the order of chroms
    const TumorOnlyConfig* to_cfg = nullptr,
    [[maybe_unused]] int threads = 1
) {
    const uint64_t total_tumour_molecules = std::accumulate(molecules_by_chrom.begin(), molecules_by_chrom.end(), uint64_t{0});
    std::vector<SvCall> out;
    const bool has_normal = !normal_bam.empty();
    if (obs.empty() || chroms.empty()) return out;

    const noise::Alignments opened_t(tumour_bam, fasta_path);
    noise::Alignments tf(tumour_bam, fasta_path, &opened_t);
    const noise::Alignments opened_n(has_normal ? normal_bam : std::string{}, fasta_path);
    noise::Handle<faidx_t> fai(fai_load(fasta_path.c_str()));
    if (!fai || !tf.header || (has_normal && !opened_n.header)) return out;

    htsFile* germ_fp = nullptr; tbx_t* germ_tbx = nullptr;
    htsFile* pon_fp = nullptr;  tbx_t* pon_tbx = nullptr;
    if (to_cfg) {
        if (!to_cfg->germline_vcf.empty()) {
            germ_fp = hts_open(to_cfg->germline_vcf.c_str(), "r");
            if (germ_fp) germ_tbx = tbx_index_load3(to_cfg->germline_vcf.c_str(), nullptr, 0);
        }
        if (!to_cfg->pon_vcf.empty()) {
            pon_fp = hts_open(to_cfg->pon_vcf.c_str(), "r");
            if (pon_fp) pon_tbx = tbx_index_load3(to_cfg->pon_vcf.c_str(), nullptr, 0);
        }
    }
    struct PanelCleanup {
        htsFile* gf; tbx_t* gt; htsFile* pf; tbx_t* pt;
        ~PanelCleanup() {
            if (gt) tbx_destroy(gt);
            if (gf) hts_close(gf);
            if (pt) tbx_destroy(pt);
            if (pf) hts_close(pf);
        }
    } panel_guard{germ_fp, germ_tbx, pon_fp, pon_tbx};

    struct SegIv {
        std::string chrom;
        int64_t start0, end0;
        int seg;
    };
    std::vector<SegIv> sorted_ivs;
    sorted_ivs.reserve(intervals.size());
    for (const auto& x : intervals) sorted_ivs.push_back({x.chrom, x.start, x.end, x.segment});
    std::sort(sorted_ivs.begin(), sorted_ivs.end(), [](const SegIv& a, const SegIv& b) {
        return std::tie(a.chrom, a.start0, a.end0) < std::tie(b.chrom, b.start0, b.end0);
    });
    const auto find_seg = [&](const std::string& ch, int64_t pos0) -> int {
        auto it = std::upper_bound(sorted_ivs.begin(), sorted_ivs.end(), pos0, [&](int64_t p, const SegIv& x) {
            return std::tie(ch, p) < std::tie(x.chrom, x.start0);
        });
        while (it != sorted_ivs.begin()) {
            --it;
            if (it->chrom != ch) break;
            if (it->start0 <= pos0 && pos0 < it->end0) return it->seg;
        }
        return -1;
    };

    std::sort(obs.begin(), obs.end(), [](const SvJunctionObs& a, const SvJunctionObs& b) {
        const uint8_t oa = a.kind == SvKind::kBnd ? a.ori : 0;
        const uint8_t ob = b.kind == SvKind::kBnd ? b.ori : 0;
        return std::tie(a.kind, a.tid1, a.tid2, oa, a.pos0, a.end1, a.library, a.mol, a.rstart, a) <
               std::tie(b.kind, b.tid1, b.tid2, ob, b.pos0, b.end1, b.library, b.mol, b.rstart, b);
    });

    struct Cluster {
        SvKind kind = SvKind::kDel;
        int32_t tid1 = 0, tid2 = 0;
        uint8_t bnd_ori = 0;
        int64_t pos0_anchor = 0, end1_anchor = 0;
        std::vector<SvJunctionObs> items;
    };
    std::vector<Cluster> clusters;
    for (const SvJunctionObs& x : obs) {
        const uint8_t bo = x.kind == SvKind::kBnd ? x.ori : 0;
        bool placed = false;
        for (size_t idx = clusters.size(); idx > 0; --idx) {
            Cluster& c = clusters[idx - 1];
            if (c.kind != x.kind || c.tid1 != x.tid1 || c.tid2 != x.tid2 || c.bnd_ori != bo) break;
            if (x.pos0 - c.pos0_anchor > 150) break;
            if (std::abs(x.end1 - c.end1_anchor) <= 150) {
                c.items.push_back(x);
                placed = true;
                break;
            }
        }
        if (!placed) {
            clusters.push_back({x.kind, x.tid1, x.tid2, bo, x.pos0, x.end1, {x}});
        }
    }

    // Molecules that join two places all alone tell how often libraries join by chance; between two contigs, how often those two
    uint64_t singleton_intra = 0;
    std::map<std::pair<int32_t, int32_t>, uint64_t> singleton_inter;
    struct Candidate {
        SvKind kind;
        int32_t tid1, tid2;
        uint8_t ori;
        int64_t pos0, end1, svlen;
        std::vector<uint64_t> t_mols, n_mols;
        int side0_mols = 0, side1_mols = 0;
        int fwd = 0, rev = 0, f1r2 = 0, f2r1 = 0;
        int distinct_starts = 0;
        int median_mq = 0;
        bool inv_both_sides = false;
    };
    std::vector<Candidate> cands;

    for (size_t ci = 0; ci < clusters.size(); ++ci) {
        auto& cl = clusters[ci];
        auto& items = cl.items;
        std::sort(items.begin(), items.end(), [](const SvJunctionObs& a, const SvJunctionObs& b) {
            if (a.library != b.library) return a.library < b.library;
            if (a.mol != b.mol) return a.mol < b.mol;
            const int qa = static_cast<int>(a.mq1) + static_cast<int>(a.mq2);
            const int qb = static_cast<int>(b.mq1) + static_cast<int>(b.mq2);
            if (qa != qb) return qa > qb;
            return std::tie(a.pos0, a.end1, a.rstart, a) < std::tie(b.pos0, b.end1, b.rstart, b);
        });

        std::vector<uint64_t> t_mols, n_mols;
        std::vector<int64_t> starts;
        std::vector<int> mqs;
        std::vector<std::pair<int64_t, int64_t>> coords;
        int fwd = 0, rev = 0, f1r2 = 0, f2r1 = 0;
        std::vector<uint64_t> s0_m, s1_m;
        for (const SvJunctionObs& x : items) {
            if (x.library == 0) {
                if (x.ori == 0) s0_m.push_back(x.mol);
                else s1_m.push_back(x.mol);
            }
        }
        std::sort(s0_m.begin(), s0_m.end());
        s0_m.erase(std::unique(s0_m.begin(), s0_m.end()), s0_m.end());
        std::sort(s1_m.begin(), s1_m.end());
        s1_m.erase(std::unique(s1_m.begin(), s1_m.end()), s1_m.end());
        const int side0_n = static_cast<int>(s0_m.size()), side1_n = static_cast<int>(s1_m.size());

        for (size_t i = 0; i < items.size(); ++i) {
            if (i > 0 && items[i].library == items[i - 1].library && items[i].mol == items[i - 1].mol) continue;
            const SvJunctionObs& x = items[i];
            if (x.library == 0) {
                t_mols.push_back(x.mol);
                starts.push_back((static_cast<int64_t>(x.reverse) << 40) | static_cast<uint32_t>(x.rstart));
                mqs.push_back(std::min(x.mq1, x.mq2));
                coords.push_back({x.pos0, x.end1});
                if (x.reverse) ++rev; else ++fwd;
                if (x.f1r2) ++f1r2; else ++f2r1;
            } else {
                n_mols.push_back(x.mol);
            }
        }
        if (t_mols.size() == 1 && n_mols.empty()) {
            if (cl.tid1 == cl.tid2) ++singleton_intra;
            else ++singleton_inter[{std::min(cl.tid1, cl.tid2), std::max(cl.tid1, cl.tid2)}];
        }
        const size_t min_mols = has_normal ? 3u : 4u;
        if (t_mols.size() < min_mols || coords.empty()) continue;

        std::sort(starts.begin(), starts.end());
        starts.erase(std::unique(starts.begin(), starts.end()), starts.end());
        if (starts.size() < min_mols) continue;

        std::sort(mqs.begin(), mqs.end());
        const int med_mq = mqs[mqs.size() / 2];
        if (med_mq < (has_normal ? 30 : 35)) continue;

        std::sort(coords.begin(), coords.end());
        size_t best_exact = 0, best_near = 0;
        std::pair<int64_t, int64_t> modal = coords[coords.size() / 2];
        for (size_t i = 0, j = 0; i < coords.size(); i = j) {
            while (j < coords.size() && coords[j] == coords[i]) ++j;
            const size_t ex = j - i;
            size_t near_cnt = 0;
            for (const auto& p : coords) {
                if (std::abs(p.first - coords[i].first) <= 3 && std::abs(p.second - coords[i].second) <= 3) ++near_cnt;
            }
            if (std::tie(near_cnt, ex) > std::tie(best_near, best_exact)) {
                best_near = near_cnt;
                best_exact = ex;
                modal = coords[i];
            }
        }

        SvKind eff_kind = cl.kind;
        uint8_t eff_ori = cl.bnd_ori;
        int64_t eff_end = modal.second;
        int64_t svlen = 0;
        const bool both_inv_sides = (side0_n > 0 && side1_n > 0);

        if (eff_kind == SvKind::kDel || eff_kind == SvKind::kDup) {
            const int64_t span = modal.second - (modal.first + 1);
            if (span <= 2500) continue;
            svlen = eff_kind == SvKind::kDel ? -span : span;
        } else if (eff_kind == SvKind::kInv) {
            const int64_t span = modal.second - (modal.first + 1);
            if (span < 50) continue;
            if (both_inv_sides) {
                svlen = span;
            } else {
                eff_kind = SvKind::kBnd;
                const bool r_both = (side1_n >= side0_n);
                eff_ori = r_both ? 3 : 0;
                eff_end = modal.second - 1;
                svlen = 0;
            }
        }

        std::sort(t_mols.begin(), t_mols.end());
        std::sort(n_mols.begin(), n_mols.end());

        cands.push_back({
            eff_kind, cl.tid1, cl.tid2, eff_ori,
            modal.first, eff_end, svlen,
            std::move(t_mols), std::move(n_mols),
            side0_n, side1_n,
            fwd, rev, f1r2, f2r1,
            static_cast<int>(starts.size()), med_mq, both_inv_sides
        });
    }

    if (cands.empty()) return out;

    const double r_chim_intra = std::clamp(
        (static_cast<double>(singleton_intra) + 1.0) / (static_cast<double>(total_tumour_molecules) + 20000.0),
        1e-6, 0.02
    );
    const auto chance_between = [&](int32_t a, int32_t b) {  // of the molecules of either contig, the scarcer one's share is the larger
        const auto it = singleton_inter.find({std::min(a, b), std::max(a, b)});
        uint64_t least = 0;
        for (size_t c = 0; c < molecules_by_chrom.size(); ++c) {
            const uint64_t n = molecules_by_chrom[c];
            const int32_t tid = sam_hdr_name2tid(tf.header.get(), chroms[c].c_str());
            if (n && (tid == a || tid == b) && (!least || n < least)) least = n;
        }
        return std::clamp((static_cast<double>(it == singleton_inter.end() ? 0 : it->second) + 1.0) / (static_cast<double>(least) + 20000.0), 1e-6, 0.02);
    };

    constexpr size_t kGrid = 25;
    std::array<double, kGrid> f_grid{}, w_som{};
    double w_tot = 0;
    for (size_t g = 0; g < kGrid; ++g) {
        f_grid[g] = (g < told.fractions.size() && told.fractions[g] > 0.0)
            ? told.fractions[g]
            : 0.005 * std::pow(0.99 / 0.005, static_cast<double>(g) / static_cast<double>(kGrid - 1));
        const double c_w = (g < told.found.size() ? std::max(0.0, told.found[g]) : 0.0) + 1.0 / static_cast<double>(kGrid);
        w_som[g] = c_w;
        w_tot += c_w;
    }
    for (double& x : w_som) x = std::log(x / w_tot);

    const double snv_rate = told.callable > 0 ? told.somatic / told.callable : 1e-6;
    const double pi_sv = std::clamp(std::max(1.5e-6, 20.0 * snv_rate), 1.5e-6, 1.5e-4);

    struct Place {  // where a candidate breaks, and on which side of either break the molecules go on
        std::string ch1, ch2;
        int64_t p1_0 = 0, p2_0 = 0, bp1 = 0, bp2 = 0;
        bool right1 = true, right2 = false, told = false;
        int seg1 = -1, seg2 = -1;
        sv_detail::BpMetrics t1, t2, n1, n2;
    };
    std::vector<Place> places(cands.size());
    for (size_t i = 0; i < cands.size(); ++i) {
        const Candidate& c = cands[i];
        Place& at = places[i];
        const bool bnd = c.kind == SvKind::kBnd;
        const char* nm1 = sam_hdr_tid2name(tf.header.get(), c.tid1);
        const char* nm2 = sam_hdr_tid2name(tf.header.get(), bnd ? c.tid2 : c.tid1);
        if (c.fwd == 0 || c.rev == 0 || !nm1 || !nm2 || faidx_has_seq(fai.get(), nm1) <= 0 || faidx_has_seq(fai.get(), nm2) <= 0) continue;
        if (bnd && (c.t_mols.size() < (has_normal ? 3u : 4u) || c.distinct_starts < (has_normal ? 3 : 4) || c.median_mq < 40)) continue;
        at.ch1 = nm1;
        at.ch2 = nm2;
        at.p1_0 = c.pos0;
        at.p2_0 = c.end1;
        at.right1 = bnd ? (c.ori & 1) != 0 : c.kind != SvKind::kDup;
        at.right2 = bnd ? (c.ori & 2) != 0 : c.kind == SvKind::kDup;
        at.seg1 = find_seg(at.ch1, at.p1_0);
        at.seg2 = bnd ? find_seg(at.ch2, at.p2_0) : find_seg(at.ch1, std::max<int64_t>(0, at.p2_0 - 1));
        at.bp1 = bnd ? at.p1_0 : at.p1_0 + 1;
        at.bp2 = at.p2_0;
        at.told = sorted_ivs.empty() || at.seg1 >= 0 || at.seg2 >= 0;
    }
    std::string failure;
    NOISE_OMP(omp parallel num_threads(std::clamp(static_cast<int>(cands.size()), 1, std::max(1, threads)))) {
        struct Files {
            noise::Alignments file[2];
            noise::Handle<faidx_t> bases;
            noise::Handle<bam1_t> record;
        };
        std::unique_ptr<Files> own;
        NOISE_OMP(omp for schedule(dynamic, 1))
        for (size_t i = 0; i < cands.size(); ++i) {
            const Candidate& c = cands[i];
            Place& at = places[i];
            if (!at.told) continue;
            try {
                if (!own) own.reset(new Files{{noise::Alignments(tumour_bam, fasta_path, &opened_t), noise::Alignments(has_normal ? normal_bam : std::string{}, fasta_path, has_normal ? &opened_n : nullptr)}, noise::Handle<faidx_t>(fai_load(fasta_path.c_str())), noise::Handle<bam1_t>(bam_init1())});
                const bool turned = c.kind == SvKind::kInv, pr1 = turned ? at.right1 : at.right2, pr2 = turned ? at.right2 : at.right1;
                const auto inspect = [&](int l, bool second) {
                    noise::Alignments& f = own->file[l];
                    return second ? sv_detail::inspect_breakpoint(f.file.get(), f.header.get(), f.index.get(), own->bases.get(), own->record.get(), at.ch2, at.bp2, at.right2, at.ch1, at.bp1, pr2, l == 1, l ? c.n_mols : c.t_mols)
                                  : sv_detail::inspect_breakpoint(f.file.get(), f.header.get(), f.index.get(), own->bases.get(), own->record.get(), at.ch1, at.bp1, at.right1, at.ch2, at.bp2, pr1, l == 1, l ? c.n_mols : c.t_mols);
                };
                at.t1 = inspect(0, false);
                at.t2 = inspect(0, true);
                if (has_normal) at.n1 = inspect(1, false), at.n2 = inspect(1, true);
            } catch (const std::exception& e) {
                NOISE_OMP(omp critical(sv_failure))
                failure = e.what();
            }
        }
    }
    if (!failure.empty()) throw std::runtime_error(failure);

    int bnd_serial = 0;
    for (size_t ci = 0; ci < cands.size(); ++ci) {
        const Candidate& c = cands[ci];
        if (!places[ci].told) continue;
        const auto& [ch1, ch2, p1_0, p2_0, bp1_eval, bp2_eval, right1, right2, told_, seg1, seg2, t1, t2, n1, n2] = places[ci];
        const bool side1_covered = (t1.total_reads > 0 || n1.total_reads > 0);
        const bool side2_covered = (t2.total_reads > 0 || n2.total_reads > 0);
        if (!side1_covered && !side2_covered) continue;

        const int low_mq_num = (c.kind == SvKind::kBnd) ? 2 : 3;
        const auto high_low_mq = [&](const sv_detail::BpMetrics& bm) {
            return bm.total_reads >= 6 && bm.low_mq * 20 > bm.total_reads * low_mq_num;
        };
        if ((side1_covered && (high_low_mq(t1) || (has_normal && high_low_mq(n1)))) ||
            (side2_covered && (high_low_mq(t2) || (has_normal && high_low_mq(n2))))) continue;

        const int partner_tot = static_cast<int>(c.t_mols.size()) + t1.partner_other + t2.partner_other;
        if (partner_tot > 0 && static_cast<int>(c.t_mols.size()) * 10 < partner_tot * 7) continue;

        const bool pooled_inv = (c.kind == SvKind::kInv && c.inv_both_sides && side1_covered && side2_covered);
        const int t_alt = pooled_inv ? (c.side0_mols + c.side1_mols) : static_cast<int>(c.t_mols.size());
        const int t_ref = pooled_inv ? (t1.clean_ref + t2.clean_ref)
                        : (side1_covered && side2_covered) ? (t1.clean_ref + t2.clean_ref) / 2
                        : side1_covered ? t1.clean_ref : t2.clean_ref;
        const int t_dp = std::max(t_alt, t_ref + t_alt);
        const double r_chim = (ch1 == ch2) ? r_chim_intra : chance_between(c.tid1, c.tid2);

        int n_alt = 0, n_dp = 0;
        double post = 0.0, log_bf = 0.0;
        const char* flt = "PASS";

        double ll_som_t = -1e300;
        for (size_t g = 0; g < kGrid; ++g) {
            ll_som_t = sv_detail::log_add(ll_som_t, w_som[g] + sv_detail::log_binom_exact(t_alt, t_dp, f_grid[g]));
        }
        const double eff_pi = (c.kind == SvKind::kBnd && ch1 != ch2) ? (0.5 * pi_sv) : pi_sv;

        if (pon_fp && pon_tbx && (sv_detail::sv_panel_hit(pon_fp, pon_tbx, ch1, p1_0, c.kind)
                               || (c.kind == SvKind::kBnd && sv_detail::sv_panel_hit(pon_fp, pon_tbx, ch2, p2_0, c.kind)))) {
            flt = "ARTIFACT_SHARED";
            post = 0.0;
            log_bf = -10.0;
        } else if (germ_fp && germ_tbx && (sv_detail::sv_panel_hit(germ_fp, germ_tbx, ch1, p1_0, c.kind)
                                        || (c.kind == SvKind::kBnd && sv_detail::sv_panel_hit(germ_fp, germ_tbx, ch2, p2_0, c.kind)))) {
            flt = "GERMLINE";
            post = 0.0;
            log_bf = -10.0;
        } else if (has_normal) {
            const int n_extra_clips = std::max(side1_covered ? n1.clip_discord : 0, side2_covered ? n2.clip_discord : 0);
            n_alt = static_cast<int>(c.n_mols.size()) + n_extra_clips;
            const int n_ref = (side1_covered && side2_covered) ? std::min(n1.clean_ref, n2.clean_ref)
                            : side1_covered ? n1.clean_ref : n2.clean_ref;
            n_dp = n_ref + n_alt;
            if (n_dp < 8) continue;

            bool norm_lost = false;
            for (const auto& ls : told.lost) {
                if ((ls.chrom == ch1 && p1_0 + 1 >= ls.start && p1_0 < ls.end) ||
                    (ls.chrom == ch2 && p2_0 + 1 >= ls.start && p2_0 < ls.end)) {
                    norm_lost = true;
                    break;
                }
            }

            const double ll_som_n = sv_detail::log_betabinom_exact(n_alt, n_dp, r_chim, 200.0);
            const double log_p_som = std::log(eff_pi) + ll_som_t + ll_som_n;
            const double log_p_clean = sv_detail::log_betabinom_exact(t_alt, t_dp, r_chim, 60.0)
                                     + sv_detail::log_betabinom_exact(n_alt, n_dp, r_chim, 60.0);
            const double ll_germ_het = sv_detail::log_add(
                sv_detail::log_binom_exact(t_alt, t_dp, 0.50),
                std::log(0.25) + ll_som_t
            ) + sv_detail::log_binom_exact(n_alt, n_dp, 0.50);
            const double ll_germ_hom = sv_detail::log_binom_exact(t_alt, t_dp, 0.97) + sv_detail::log_binom_exact(n_alt, n_dp, 0.97);
            double log_p_germ = std::log(10.0 * eff_pi) + sv_detail::log_add(ll_germ_het, ll_germ_hom - M_LN2);
            if (norm_lost && told.somatic_where_lost < 1.0) {
                const double swl = std::clamp(told.somatic_where_lost, 1e-6, 0.999999);
                log_p_germ = sv_detail::log_add(log_p_germ, std::log(eff_pi * ((1.0 - swl) / swl)) + ll_som_t + ll_som_n);
            }

            double ll_shared = -1e300;
            for (size_t g = 0; g < kGrid; ++g) {
                const double f = f_grid[g];
                ll_shared = sv_detail::log_add(ll_shared, -std::log(static_cast<double>(kGrid))
                    + sv_detail::log_binom_exact(t_alt, t_dp, f) + sv_detail::log_binom_exact(n_alt, n_dp, f));
            }
            const double log_p_shared = std::log(0.20 * eff_pi) + ll_shared;

            const double log_p_old = sv_detail::log_add(log_p_clean, sv_detail::log_add(log_p_germ, log_p_shared));
            const double log_tot = sv_detail::log_add(log_p_som, log_p_old);
            post = std::exp(std::min(0.0, log_p_som - log_tot));
            if (post <= 0.05) continue;

            log_bf = (ll_som_t + ll_som_n) - (log_p_old - std::log(1.0 - eff_pi));
            if (post < 0.50) {
                flt = (log_p_germ >= log_p_shared && log_p_germ >= log_p_clean) ? "GERMLINE"
                    : (log_p_shared >= log_p_clean) ? "ARTIFACT_SHARED" : "LOW_EV";
            }
        } else {
            if (t_dp < 10) continue;
            const int use_seg = seg1 >= 0 ? seg1 : seg2;
            double mu_seg = 0.50;
            bool seg_loh = false;
            if (to_cfg && use_seg >= 0) {
                if (static_cast<size_t>(use_seg) < to_cfg->seg_mu.size()) mu_seg = std::clamp(to_cfg->seg_mu[static_cast<size_t>(use_seg)], 0.50, 0.995);
                if (static_cast<size_t>(use_seg) < to_cfg->seg_is_loh.size()) seg_loh = (to_cfg->seg_is_loh[static_cast<size_t>(use_seg)] != 0);
            }
            const double ll_g_maj = sv_detail::log_betabinom_exact(t_alt, t_dp, mu_seg, 40.0);
            const double ll_g_min = seg_loh ? -1e300 : sv_detail::log_betabinom_exact(t_alt, t_dp, std::max(0.02, 1.0 - mu_seg), 40.0);
            const double ll_g_hom = sv_detail::log_betabinom_exact(t_alt, t_dp, 0.97, 40.0);
            const double ll_germ_to = seg_loh
                ? sv_detail::log_add(std::log(0.85) + ll_g_maj, std::log(0.15) + ll_g_hom)
                : sv_detail::log_add(std::log(0.45) + ll_g_maj, sv_detail::log_add(std::log(0.45) + ll_g_min, std::log(0.10) + ll_g_hom));
            const double ll_clean_to = sv_detail::log_betabinom_exact(t_alt, t_dp, r_chim, 60.0);

            // A list of single bases and short gaps does not tell which structural variants are inherited: those on it were taken out above
            const double eff_pi_som_to = eff_pi * std::clamp(told.population, 0.01, 1.0);
            const double eff_pi_germ_to = 15.0 * eff_pi;
            const double log_p_som = std::log(eff_pi_som_to) + ll_som_t;
            const double log_p_germ = std::log(eff_pi_germ_to) + ll_germ_to;
            const double log_p_clean = std::log(std::max(1e-6, 1.0 - eff_pi_som_to - eff_pi_germ_to)) + ll_clean_to;
            const double log_p_old = sv_detail::log_add(log_p_clean, log_p_germ);
            const double log_tot = sv_detail::log_add(log_p_som, log_p_old);
            post = std::exp(std::min(0.0, log_p_som - log_tot));
            if (post <= 0.05) continue;

            log_bf = ll_som_t - std::max(ll_clean_to, ll_germ_to);
            if (post < 0.50) {
                flt = (log_p_germ >= log_p_clean) ? "GERMLINE" : "LOW_EV";
            }
        }

        if (c.kind == SvKind::kBnd) {
            const char anc1 = sv_detail::fetch_anchor_base(fai.get(), ch1, p1_0);
            const char anc2 = sv_detail::fetch_anchor_base(fai.get(), ch2, p2_0);
            if (anc1 == 'N' || anc2 == 'N') continue;
            ++bnd_serial;
            const std::string id1 = "solvus_bnd_" + std::to_string(bnd_serial) + "_1";
            const std::string id2 = "solvus_bnd_" + std::to_string(bnd_serial) + "_2";
            const std::string alt1 = sv_detail::make_bnd_alt(anc1, right1, ch2, p2_0 + 1, right2);
            const std::string alt2 = sv_detail::make_bnd_alt(anc2, right2, ch1, p1_0 + 1, right1);

            const int loc_r1 = side1_covered ? t1.clean_ref : t_ref;
            const int loc_r2 = side2_covered ? t2.clean_ref : t_ref;
            const auto push_bnd = [&](const std::string& b_chr, int64_t b_p0, char b_anc, const std::string& b_id,
                                      const std::string& b_mate, const std::string& m_chr, int64_t m_p1,
                                      const std::string& b_alt, int b_seg, int m_seg, int b_ref) {
                const int b_dp = std::max(t_alt, b_ref + t_alt);
                SvCall sc;
                sc.chrom = b_chr;
                sc.id = b_id;
                sc.mate_id = b_mate;
                sc.mate_chrom = m_chr;
                sc.mate_pos1 = m_p1;
                sc.pos0 = b_p0;
                sc.end1 = b_p0 + 1;
                sc.svlen = 0;
                sc.ref = std::string(1, b_anc);
                sc.alt = b_alt;
                sc.svtype = "BND";
                sc.filter = flt;
                sc.vaf = static_cast<double>(t_alt) / std::max(1, b_dp);
                sc.t_dp = b_dp;
                sc.t_ref = b_dp - t_alt;
                sc.t_alt = t_alt;
                sc.n_dp = n_dp;
                sc.n_alt = n_alt;
                sc.log_bf = log_bf;
                sc.post = post;
                sc.f1r2 = c.f1r2;
                sc.f2r1 = c.f2r1;
                sc.fwd = c.fwd;
                sc.rev = c.rev;
                sc.segment = std::max(0, b_seg);
                sc.mate_segment = std::max(0, m_seg >= 0 ? m_seg : b_seg);
                out.push_back(std::move(sc));
            };
            if (sorted_ivs.empty() || seg1 >= 0) push_bnd(ch1, p1_0, anc1, id1, id2, ch2, p2_0 + 1, alt1, seg1, seg2, loc_r1);
            if ((sorted_ivs.empty() || seg2 >= 0) && !(ch1 == ch2 && p1_0 == p2_0)) push_bnd(ch2, p2_0, anc2, id2, id1, ch1, p1_0 + 1, alt2, seg2, seg1, loc_r2);
        } else {
            const char anc = sv_detail::fetch_anchor_base(fai.get(), ch1, p1_0);
            if (anc == 'N') continue;
            const char* svt = c.kind == SvKind::kDel ? "DEL" : (c.kind == SvKind::kDup ? "DUP" : "INV");
            SvCall sc;
            sc.chrom = ch1;
            sc.id = ".";
            sc.pos0 = p1_0;
            sc.end1 = c.end1;
            sc.svlen = c.svlen;
            sc.ref = std::string(1, anc);
            sc.alt = std::string("<") + svt + ">";
            sc.svtype = svt;
            sc.filter = flt;
            sc.vaf = static_cast<double>(t_alt) / std::max(1, t_dp);
            sc.t_dp = t_dp;
            sc.t_ref = t_dp - t_alt;
            sc.t_alt = t_alt;
            sc.n_dp = n_dp;
            sc.n_alt = n_alt;
            sc.log_bf = log_bf;
            sc.post = post;
            sc.f1r2 = c.f1r2;
            sc.f2r1 = c.f2r1;
            sc.fwd = c.fwd;
            sc.rev = c.rev;
            sc.segment = std::max(0, seg1);
            sc.mate_segment = std::max(0, seg2 >= 0 ? seg2 : seg1);
            out.push_back(std::move(sc));
        }
    }

    std::sort(out.begin(), out.end(), [](const SvCall& a, const SvCall& b) {
        return std::tie(a.chrom, a.pos0, a.svtype, a.alt, a.end1, b.post) < std::tie(b.chrom, b.pos0, b.svtype, b.alt, b.end1, a.post);
    });
    return out;
}

}  // namespace solvus
#endif
