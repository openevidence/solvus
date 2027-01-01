#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace solvus {

// Precomputed Phred base-quality match / mismatch log-likelihood tables (Q in [0, 63]).
struct PhredTable {
    std::array<float, 64> match{};
    std::array<float, 64> mismatch{};

    PhredTable() {
        for (int q = 0; q < 64; ++q) {
            const int qc = std::clamp(q, 2, 50);
            const double e = std::pow(10.0, -static_cast<double>(qc) / 10.0);
            match[static_cast<std::size_t>(q)] = static_cast<float>(std::log1p(-e));
            mismatch[static_cast<std::size_t>(q)] = static_cast<float>(std::log(e / 3.0));
        }
    }
};

inline const PhredTable& phred_table() noexcept {
    static const PhredTable tbl;
    return tbl;
}

constexpr int kMaxIndelLen = 250;
constexpr int kMinClipLen = 15;
constexpr int kMinClipIndelLen = 15;
constexpr int kClipSeedLen = 16;
// Maximum structural deletion length discovered via supplementary (SA) split alignments and discordant pairs.
constexpr int kMaxSvDelLen = 100000;
// Minimum unique non-overlapping query bases required on each side of a split-read deletion junction.
constexpr int kMinSvQueryUnique = 10;

inline int realign_band_half(int idiff) noexcept {
    if (idiff <= 20) return std::clamp(idiff + 6, 10, 64);
    return std::clamp(idiff + 8, 12, kMaxIndelLen + 10);
}

struct ClipIndelHit {
    bool valid = false;
    bool is_del = true;
    int len = 0;
    int matches = 0;
    int checked = 0;
};

// Resolve a trailing (right) soft-clip immediately after reference anchor `anc`
// against `ref` (where `rpos_after = (anc + 1) - slice_start0`).
// Requires an exact breakpoint-adjacent seed match (up to 16 bp, >= 15 bp),
// >= 90% identity over the full overlapping flank, and a strictly unique hit
// across all deletion/insertion offsets in [1, kMaxIndelLen].
inline ClipIndelHit resolve_right_clip_indel(
    const char* clip,
    int slen,
    const std::string& ref,
    int64_t rpos_after
) noexcept {
    const int64_t rlen = static_cast<int64_t>(ref.size());
    if (slen < kMinClipLen || rpos_after < 0 || rpos_after >= rlen) return {};
    int n_hits = 0;
    ClipIndelHit best{};

    // Deletion: clip[0..chk) aligns to ref[rpos_after + dlen .. )
    for (int dlen = 1; dlen <= kMaxIndelLen; ++dlen) {
        const int64_t p = rpos_after + dlen;
        if (p + kMinClipLen > rlen) break;
        const int chk = static_cast<int>(std::min<int64_t>(slen, rlen - p));
        const int seed = std::min(chk, kClipSeedLen);
        bool seed_ok = true;
        for (int i = 0; i < seed; ++i) {
            const char cb = clip[i];
            const char rb = ref[static_cast<std::size_t>(p + i)];
            if (cb == 'N' || rb == 'N' || cb != rb) { seed_ok = false; break; }
        }
        if (!seed_ok) continue;
        int m = seed;
        for (int i = seed; i < chk; ++i) {
            const char cb = clip[i];
            if (cb != 'N' && cb == ref[static_cast<std::size_t>(p + i)]) ++m;
        }
        if (m * 10 >= chk * 9) {
            ++n_hits;
            if (n_hits > 1) return {};
            best = {true, true, dlen, m, chk};
        }
    }

    // Spanning insertion: clip[ilen..slen) aligns to ref[rpos_after .. )
    const int64_t avail = rlen - rpos_after;
    if (avail >= kClipSeedLen && slen >= 1 + kClipSeedLen) {
        const int max_ilen = std::min(kMaxIndelLen, slen - kClipSeedLen);
        for (int ilen = 1; ilen <= max_ilen; ++ilen) {
            const int chk = static_cast<int>(std::min<int64_t>(slen - ilen, avail));
            if (chk < kClipSeedLen) break;
            bool seed_ok = true;
            for (int i = 0; i < kClipSeedLen; ++i) {
                const char cb = clip[ilen + i];
                const char rb = ref[static_cast<std::size_t>(rpos_after + i)];
                if (cb == 'N' || rb == 'N' || cb != rb) { seed_ok = false; break; }
            }
            if (!seed_ok) continue;
            int m = kClipSeedLen;
            for (int i = kClipSeedLen; i < chk; ++i) {
                const char cb = clip[ilen + i];
                if (cb != 'N' && cb == ref[static_cast<std::size_t>(rpos_after + i)]) ++m;
            }
            if (m * 10 >= chk * 9) {
                ++n_hits;
                if (n_hits > 1) return {};
                best = {true, false, ilen, m, chk};
            }
        }
    }

    if (n_hits != 1 || best.len < kMinClipIndelLen) return {};
    return best;
}

// Mirror image for a leading (left) soft-clip immediately before aligned start
// `rstart` (where `rpos_start = rstart - slice_start0`).
inline ClipIndelHit resolve_left_clip_indel(
    const char* clip,
    int slen,
    const std::string& ref,
    int64_t rpos_start
) noexcept {
    const int64_t rlen = static_cast<int64_t>(ref.size());
    if (slen < kMinClipLen || rpos_start <= 0 || rpos_start > rlen) return {};
    int n_hits = 0;
    ClipIndelHit best{};

    // Deletion: clip[slen - chk .. slen) aligns to ref[rpos_start - dlen - chk .. rpos_start - dlen)
    for (int dlen = 1; dlen <= kMaxIndelLen; ++dlen) {
        const int64_t rend = rpos_start - dlen;
        if (rend < kMinClipLen) break;
        const int chk = static_cast<int>(std::min<int64_t>(slen, rend));
        const int seed = std::min(chk, kClipSeedLen);
        bool seed_ok = true;
        for (int i = 1; i <= seed; ++i) {
            const char cb = clip[slen - i];
            const char rb = ref[static_cast<std::size_t>(rend - i)];
            if (cb == 'N' || rb == 'N' || cb != rb) { seed_ok = false; break; }
        }
        if (!seed_ok) continue;
        int m = seed;
        for (int i = seed + 1; i <= chk; ++i) {
            const char cb = clip[slen - i];
            if (cb != 'N' && cb == ref[static_cast<std::size_t>(rend - i)]) ++m;
        }
        if (m * 10 >= chk * 9) {
            ++n_hits;
            if (n_hits > 1) return {};
            best = {true, true, dlen, m, chk};
        }
    }

    // Spanning insertion: clip[chk - cmp .. chk) aligns to ref[rpos_start - cmp .. rpos_start), chk = slen - ilen
    if (rpos_start >= kClipSeedLen && slen >= 1 + kClipSeedLen) {
        const int max_ilen = std::min(kMaxIndelLen, slen - kClipSeedLen);
        for (int ilen = 1; ilen <= max_ilen; ++ilen) {
            const int flank_len = slen - ilen;
            const int chk = static_cast<int>(std::min<int64_t>(flank_len, rpos_start));
            if (chk < kClipSeedLen) break;
            bool seed_ok = true;
            for (int i = 1; i <= kClipSeedLen; ++i) {
                const char cb = clip[flank_len - i];
                const char rb = ref[static_cast<std::size_t>(rpos_start - i)];
                if (cb == 'N' || rb == 'N' || cb != rb) { seed_ok = false; break; }
            }
            if (!seed_ok) continue;
            int m = kClipSeedLen;
            for (int i = kClipSeedLen + 1; i <= chk; ++i) {
                const char cb = clip[flank_len - i];
                if (cb != 'N' && cb == ref[static_cast<std::size_t>(rpos_start - i)]) ++m;
            }
            if (m * 10 >= chk * 9) {
                ++n_hits;
                if (n_hits > 1) return {};
                best = {true, false, ilen, m, chk};
            }
        }
    }

    if (n_hits != 1 || best.len < kMinClipIndelLen) return {};
    return best;
}

inline uint8_t encode_base(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

inline char decode_base(uint8_t b) noexcept {
    static constexpr char kMap[5] = {'A', 'C', 'G', 'T', 'N'};
    return kMap[b < 4 ? b : 4];
}

// Compute homopolymer run length at each haplotype position (for locally adjusted gap-extend).
inline std::vector<uint8_t> homopolymer_runs(const std::string& hap) {
    const std::size_t n = hap.size();
    std::vector<uint8_t> run(n, 1);
    std::size_t i = 0;
    while (i < n) {
        std::size_t j = i + 1;
        while (j < n && hap[j] == hap[i]) ++j;
        const uint8_t len = static_cast<uint8_t>(std::min<std::size_t>(255, j - i));
        for (std::size_t k = i; k < j; ++k) run[k] = len;
        i = j;
    }
    return run;
}

// Fast banded semi-global affine-gap Phred-weighted alignment (Pair-HMM Viterbi):
// Free leading/trailing gaps in haplotype H, full alignment of read R (encoded 0..4).
// center_offset = expected start index of R[0] in H.
// Reusable scratch buffers avoid heap allocations in the inner loop.
struct RealignScratch {
    std::vector<float> M_prev, M_curr, I_prev, I_curr, D_prev, D_curr;
    // Reversed read, padded at both ends for anti-diagonal updates.
    std::vector<float> like;
    std::vector<uint8_t> base;
};

// For an interior band, rotate from (i,d) to (z,p): i=z-p and
// d=2p or 2p+1. At a given z each even lane depends only on the
// previous z. The odd lanes can then be filled together from the new
// even lanes. This is the same affine recurrence as below; in particular
// no prefix of gap costs is reassociated or rounded to integers.
#if defined(__x86_64__) && defined(__GNUC__)
__attribute__((target("avx2"))) inline float align_interior(
    const uint8_t* seq, const uint8_t* qual, int n,
    const uint8_t* hap, const uint8_t* hp, int band,
    float open, float extend, RealignScratch& sc) noexcept {
    constexpr int lanes = 16;
    constexpr float neg = -1e18f;
    struct State {
        alignas(32) float best[lanes]{};
        alignas(32) float opened[lanes+2]{};
        alignas(32) float ins[lanes+2]{};
        alignas(32) float del[lanes+2]{};
    } even, odd;
    const float ext_hp = std::max(extend, -0.693f);
    const auto& table = phred_table();
    const std::size_t len = static_cast<std::size_t>(n) + 2 * lanes;
    sc.base.resize(len);
    sc.like.resize(2 * len);
    auto* base = sc.base.data();
    auto* match = sc.like.data();
    auto* miss = match + len;
    for (int i = 0; i < n; ++i) {
        const int k = n + band - 1 - i;
        const auto q = std::min<uint8_t>(63, qual[i]);
        base[k] = std::min<uint8_t>(4, seq[i]);
        match[k] = table.match[q];
        miss[k] = table.mismatch[q];
    }
    // Before a lane reaches row one, an emission of zero holds the
    // diagonal at zero. Gaps are negative, so none can exceed the first
    // opening from row zero. Both edges use the original sentinel.
    for (int p = 0; p < lanes; ++p) {
        base[n + band + p] = 255;
        odd.opened[1+p] = open;
        odd.ins[1+p] = odd.del[1+p] = neg;
    }
    odd.opened[0] = odd.del[0] = neg;
    odd.opened[1+band] = neg;
    even.opened[1+lanes] = even.ins[1+lanes] = neg;
    float best = neg;
    for (int z = 1; z <= n + band; ++z) {
        const int first = n + band - z;
        for (int p = 0; p < lanes; ++p) {
            const int x = first+p, j = z-1+p;
            const int a = base[x], b = hap[j];
            const float emit = a == 255 ? 0.0f : (a >= 4 || b >= 4) ? -0.25f : (a == b ? match[x] : miss[x]);
            const float ext = hp[j] >= 4 ? ext_hp : extend;
            const float m = even.best[p] + emit;
            const float i = std::max(odd.opened[p+1], odd.ins[p+1] + ext);
            const float d = std::max(odd.opened[p], odd.del[p] + ext);
            even.best[p] = std::max(m, std::max(i,d));
            even.opened[1+p] = m + open;
            even.ins[1+p] = i;
            even.del[1+p] = d;
        }
        for (int p = 0; p < lanes; ++p) {
            const int x = first+p, j = z+p;
            const int a = base[x], b = hap[j];
            const float emit = a == 255 ? 0.0f : (a >= 4 || b >= 4) ? -0.25f : (a == b ? match[x] : miss[x]);
            const float ext = hp[j] >= 4 ? ext_hp : extend;
            const float m = odd.best[p] + emit;
            const float i = std::max(even.opened[p+2], even.ins[p+2] + ext);
            const float d = std::max(even.opened[p+1], even.del[p+1] + ext);
            odd.best[p] = std::max(m, std::max(i,d));
            odd.opened[1+p] = p < band ? m + open : neg;
            odd.ins[1+p] = p < band ? i : neg;
            odd.del[1+p] = d;
        }
        if (z >= n) {
            best = std::max(best, even.best[z-n]);
            if (z-n < band) best = std::max(best, odd.best[z-n]);
        }
    }
    return best;
}
#endif

inline float align_read_to_hap(
    const uint8_t* read_seq,
    const uint8_t* read_qual,
    int rlen,
    const uint8_t* hap_seq,
    const uint8_t* hap_hp,
    int hlen,
    int center_offset,
    int band_half,
    float gap_open,
    float gap_ext,
    RealignScratch& sc
) noexcept {
    if (rlen <= 0 || hlen <= 0) return 0.0f;
    const float kNeg = -1e18f;
    const int width = 2 * band_half + 1;
    const std::size_t wsz = static_cast<std::size_t>(width + 2);
    if (sc.M_prev.size() < wsz) {
        sc.M_prev.assign(wsz, kNeg);
        sc.M_curr.assign(wsz, kNeg);
        sc.I_prev.assign(wsz, kNeg);
        sc.I_curr.assign(wsz, kNeg);
        sc.D_prev.assign(wsz, kNeg);
        sc.D_curr.assign(wsz, kNeg);
    }

    const auto& pt = phred_table();
    // Exact zero-gap fast path: if read matches H verbatim at center_offset with no N/low-Q<7,
    // sum(pt.match[q]) is strictly optimal (all gap penalties < 0 and n_score = -0.25 < pt.match[7]).
    if (center_offset >= 0 && center_offset + rlen <= hlen) {
        bool exact = true;
        float score = 0.0f;
        for (int i = 0; i < rlen; ++i) {
            const uint8_t rb = read_seq[i];
            const uint8_t rq = std::min<uint8_t>(63, read_qual[i]);
            if (rb >= 4 || rb != hap_seq[center_offset + i] || rq < 7) { exact = false; break; }
            score += pt.match[rq];
        }
        if (exact) return score;
    }
#if defined(__x86_64__) && defined(__GNUC__)
    if (hap_hp && band_half >= 0 && band_half < 16 && center_offset >= band_half &&
        hlen - center_offset - 16 >= rlen && gap_open <= 0 && gap_ext <= 0 && __builtin_cpu_supports("avx2")) {
        return align_interior(read_seq, read_qual, rlen, hap_seq + center_offset - band_half,
                              hap_hp + center_offset - band_half, band_half, gap_open, gap_ext, sc);
    }
#endif
    // Row 0: free start anywhere in H within the band around center_offset
    for (int d = 0; d < width; ++d) {
        const int j = center_offset + (d - band_half);
        sc.M_prev[d] = (j >= 0 && j <= hlen) ? 0.0f : kNeg;
        sc.I_prev[d] = kNeg;
        sc.D_prev[d] = kNeg;
    }

    const float gap_ext_hp = std::max(gap_ext, -0.693f); // gentler extension inside homopolymers >= 4
    const float n_score = -0.25f;

    float* __restrict__ mp = sc.M_prev.data();
    float* __restrict__ mc = sc.M_curr.data();
    float* __restrict__ ip = sc.I_prev.data();
    float* __restrict__ ic = sc.I_curr.data();
    float* __restrict__ dp_v = sc.D_prev.data();
    float* __restrict__ dc = sc.D_curr.data();
    mp[width] = kNeg;
    ip[width] = kNeg;
    dp_v[width] = kNeg;
    mc[width] = kNeg;
    ic[width] = kNeg;
    dc[width] = kNeg;

    for (int i = 1; i <= rlen; ++i) {
        const uint8_t rb = read_seq[i - 1];
        const uint8_t rq = (read_qual[i - 1] < 63) ? read_qual[i - 1] : static_cast<uint8_t>(63);
        const float sm = pt.match[rq];
        const float sx = pt.mismatch[rq];
        const int j_base = center_offset + i - band_half;
        const int d_lo = std::clamp(1 - j_base, 0, width);
        const int d_hi = std::clamp(hlen + 1 - j_base, d_lo, width);

        for (int d = 0; d < d_lo; ++d) {
            mc[d] = kNeg;
            ic[d] = kNeg;
            dc[d] = kNeg;
        }
        // Independent M and I updates across band columns (vectorizable, bit-identical)
        if (d_lo < d_hi) {
            const uint8_t* hseq_p = hap_seq + (j_base - 1);
            const uint8_t* hhp_p = (hap_hp != nullptr) ? (hap_hp + (j_base - 1)) : nullptr;
            for (int d = d_lo; d < d_hi; ++d) {
                const uint8_t hb = hseq_p[d];
                const float emit = (rb >= 4 || hb >= 4) ? n_score : ((rb == hb) ? sm : sx);
                const float ge = (hhp_p != nullptr && hhp_p[d] >= 4) ? gap_ext_hp : gap_ext;
                const float from_diag = std::max(mp[d], std::max(ip[d], dp_v[d]));
                mc[d] = from_diag + emit;
                ic[d] = std::max(mp[d + 1] + gap_open, ip[d + 1] + ge);
            }
            // Sequential D recurrence along d
            if (d_lo == 0) {
                dc[0] = kNeg;
            }
            const int d_del_start = (d_lo == 0) ? 1 : d_lo;
            float prev_d = (d_del_start > 0) ? dc[d_del_start - 1] : kNeg;
            for (int d = d_del_start; d < d_hi; ++d) {
                const float ge = (hhp_p != nullptr && hhp_p[d] >= 4) ? gap_ext_hp : gap_ext;
                prev_d = std::max(mc[d - 1] + gap_open, prev_d + ge);
                dc[d] = prev_d;
            }
        }
        for (int d = d_hi; d < width; ++d) {
            mc[d] = kNeg;
            ic[d] = kNeg;
            dc[d] = kNeg;
        }
        std::swap(mp, mc);
        std::swap(ip, ic);
        std::swap(dp_v, dc);
    }

    float best = kNeg;
    for (int d = 0; d < width; ++d) {
        best = std::max(best, std::max(mp[d], std::max(ip[d], dp_v[d])));
    }
    return best;
}

// Left-align and normalize (Tan et al. 2015) a variant against ref slice starting at ref_start (0-based).
// pos0 is 0-based reference coordinate of ref_allele[0].
inline void normalize_variant(
    int64_t& pos0,
    std::string& ref_a,
    std::string& alt_a,
    const std::string& ref_slice,
    int64_t ref_start
) {
    if (ref_a.empty() || alt_a.empty()) return;
    while (true) {
        bool changed = false;
        if (ref_a.back() == alt_a.back()) {
            if (pos0 == ref_start && (ref_a.size() == 1 || alt_a.size() == 1)) break;
            ref_a.pop_back();
            alt_a.pop_back();
            changed = true;
            if (ref_a.empty() || alt_a.empty()) {
                if (pos0 > ref_start) {
                    --pos0;
                    const char prev = ref_slice[static_cast<std::size_t>(pos0 - ref_start)];
                    ref_a.insert(ref_a.begin(), prev);
                    alt_a.insert(alt_a.begin(), prev);
                } else {
                    // Restore to avoid empty allele at contig start
                    break;
                }
            }
        }
        if (!changed) break;
    }
    while (ref_a.size() > 1 && alt_a.size() > 1 && ref_a.front() == alt_a.front()) {
        ref_a.erase(ref_a.begin());
        alt_a.erase(alt_a.begin());
        ++pos0;
    }
}

} // namespace solvus
