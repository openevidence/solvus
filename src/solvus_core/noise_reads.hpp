#pragma once
#include <atomic>
#include <unordered_set>
// Evidence for the noise field, read from a tumour and a normal BAM.
//
// The unit of evidence is the molecule, not the read: overlapping mates are one observation, and so are PCR copies.
// Fragments with identical coordinates are copies of one molecule or a coincidence; which of the two is measured, not
// assumed. At germline heterozygous sites one molecule shows one allele and two molecules disagree half of the time, so
// disagreement within same-coordinate families gives
//     P(same molecule | same coordinates) = 1 / (1 + c * local density of fragments)
// with one constant c per library. No duplicate flags, no assay type: shotgun libraries come out near 1, amplicon
// panels near 0. Where heterozygous sites are few, the other library steps in: its fragments are never copies of this
// one's molecules, so the rate at which they land on the same coordinates is the rate of coincidences.
#include <htslib/hts.h>
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <type_traits>
#include "solvus_core/indexed_records.hpp"

#include <atomic>
#include <bit>
#include <cstring>
#include <cstdio>
#if defined(__unix__) || defined(__APPLE__)
#include <unistd.h>
#endif
#include <deque>
#include <exception>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <unordered_map>
#include <utility>

#include "solvus_core/bam_sequence.hpp"
#include "solvus_core/noise_field.hpp"
#include "solvus_core/periodic_intervals.hpp"
#include "solvus_core/working_set.hpp"

namespace solvus::noise {

struct Interval {
    std::string chrom;
    int64_t start = 0, end = 0;
};

// ----------------------------------------------------------------------------------------------------------------
// files
struct Closer {
    void operator()(samFile* f) const { sam_close(f); }
    void operator()(sam_hdr_t* h) const { sam_hdr_destroy(h); }
    void operator()(hts_idx_t* i) const { hts_idx_destroy(i); }
    void operator()(hts_itr_t* i) const { hts_itr_destroy(i); }
    void operator()(bam1_t* b) const { bam_destroy1(b); }
    void operator()(faidx_t* f) const { fai_destroy(f); }
};
template <class T>
using Handle = std::unique_ptr<T, Closer>;

struct Alignments {
    Handle<samFile> file;
    Handle<sam_hdr_t> header;
    std::shared_ptr<hts_idx_t> index;
    Alignments() = default;
    Alignments(const std::string& path, const std::string& fasta, const Alignments* other = nullptr) {
        if (path.empty()) return;
        file.reset(sam_open(path.c_str(), "r"));
        if (!file) throw std::runtime_error("cannot open " + path);
        if (hts_set_fai_filename(file.get(), fasta.c_str()) != 0)
            throw std::runtime_error("cannot use reference " + fasta);
        header.reset(sam_hdr_read(file.get()));
        if (other && other->index && !file->is_cram)
            index = other->index;  // only read from; that of a CRAM file belongs to its handle
        else
            index.reset(sam_index_load(file.get(), path.c_str()), Closer{});
        if (!header || !index) throw std::runtime_error("cannot read header or index of " + path);
    }
};

inline int base_code(char c) {
    switch (c) {
        case 'A':
        case 'a':
            return 0;
        case 'C':
        case 'c':
            return 1;
        case 'G':
        case 'g':
            return 2;
        case 'T':
        case 't':
            return 3;
        default:
            return -1;
    }
}
constexpr uint8_t kNoQuality = 30;  // what a base counts as where the file gives no quality
constexpr int8_t kNibble[16] = {-1, 0, 1, -1, 2, -1, -1, -1, 3, -1, -1, -1, -1, -1, -1, -1};

struct Reference {  // sequence around a window; positions are genomic
    std::string text;
    std::vector<int8_t> code;
    std::vector<uint8_t> packed[2], four;  // two bases a byte as in BAM, from an even and from an odd position on
    int64_t start = 0, chrom_len = 0;
    void fetch(const faidx_t* fa, const std::string& chrom, int64_t s, int64_t e) {
        start = std::max<int64_t>(0, s);
        #if defined(HTS_VERSION) && HTS_VERSION >= 101700
    const hts_pos_t cl = faidx_seq_len64(fa, chrom.c_str());
#else
    const hts_pos_t cl = static_cast<hts_pos_t>(faidx_seq_len(fa, chrom.c_str()));
#endif
        chrom_len = cl > 0 ? static_cast<int64_t>(cl) : 0;
        hts_pos_t n = 0;
        char* q = faidx_fetch_seq64(fa, chrom.c_str(), start, e - 1, &n);
        if (!q || n <= 0) {
            std::free(q);
            throw std::runtime_error("cannot read reference sequence " + chrom);
        }
        text.assign(q, static_cast<size_t>(n));
        std::free(q);
        static const std::array<int8_t, 256> code_of = [] {
            std::array<int8_t, 256> t{};
            for (int c = 0; c < 256; ++c)
                t[static_cast<size_t>(c)] = static_cast<int8_t>(base_code(static_cast<char>(c)));
            return t;
        }();
        code.resize(text.size());
        four.assign(text.size() + 3, 0);
        for (size_t i = 0; i < text.size(); ++i) {
            const int8_t c = code_of[static_cast<uint8_t>(text[i])];
            code[i] = c;
            text[i] = "NACGT"[c + 1];
            four[i] = static_cast<uint8_t>((1 << (c + 1)) >> 1);  // one bit a base, none if unknown
        }
        for (size_t odd = 0; odd < 2; ++odd) {
            packed[odd].resize(code.size() / 2 + 1);
            for (size_t i = 0; i < packed[odd].size(); ++i)
                packed[odd][i] = static_cast<uint8_t>(four[2 * i + odd] << 4 | four[2 * i + odd + 1]);
        }
    }
    int64_t end() const { return start + static_cast<int64_t>(code.size()); }
    int at(int64_t p) const { return p < start || p >= end() ? -1 : code[static_cast<size_t>(p - start)]; }
};

// ----------------------------------------------------------------------------------------------------------------
// reads
inline int quality_level(int q) {
    const double x = q;
    return x < 10 ? 0 : x < 15 ? 1 : x < 20 ? 2 : x < 25 ? 3 : x < 30 ? 4 : x < 35 ? 5 : x < 40 ? 6 : 7;
}
inline int mapping_level(int q) {
    const double x = q;
    return x < 5 ? 0 : x < 20 ? 1 : x < 35 ? 2 : 3;
}
inline int end_level(int d) {
    const double x = d;
    return x <= 3 ? 0 : x <= 11 ? 1 : 2;
}
inline int mismatch_level(int n) {
    const double x = n;
    return x <= 0 ? 0 : x <= 1 ? 1 : x <= 3 ? 2 : x <= 5 ? 3 : 4;
}
inline int near_level(int d) {
    const double x = d;
    return x <= 5 ? 0 : x <= 15 ? 1 : x <= 40 ? 2 : 3;
}
inline int near_reach() {
    return 40;
}
inline int end_reach() {
    return 12;
}
inline int clip_reach() {
    return static_cast<int>(8);
}
inline int gap_reach() {
    return static_cast<int>(10);
}

struct Block {
    int32_t ref, query, length;
};  // aligned run; ref counted from the read's start
constexpr int kHaplotype = 24;
constexpr int64_t kMargin = 1200,
                  kReach = 500;  // reference fetched around a window; reads are examined this far outside it
// A handle keeps both the gap identity and its two live counts. Rehash
// keeps references to these nodes valid; the last occurrence retires it.
using Abundance = std::array<uint32_t, 2>;
using LiveKeys = std::unordered_map<uint64_t, Abundance>;
struct Gap {
    int32_t query;
    bool own = true, shared = false;
    LiveKeys::value_type* node;
    uint64_t key() const { return node->first; }
    int64_t position() const { return static_cast<int64_t>(key() >> 16); }
    int64_t until() const { return position() + ((key() & 1) ? 0 : static_cast<int64_t>((key() >> 1) & 32767)); }
    const Abundance& counts() const { return node->second; }
    uint32_t depth() const { return counts()[0] + counts()[1]; }
};
struct Occurrences {
    LiveKeys seen;
    size_t singles = 0;
    void clear() {
        seen.clear();
        singles = 0;
    }
    void include(const Gap& g, size_t library) {
        auto& n = g.node->second;
        const size_t before = size_t{n[0]} + n[1];
        if (before == 0) ++singles;
        if (before == 1) --singles;
        ++n[library];
    }
    Gap arrive(int32_t q, uint64_t key, size_t library) {
        Gap g{q, true, false, &*seen.try_emplace(key).first};
        include(g, library);
        return g;
    }
    void exclude(const Gap& g, size_t library) {
        auto& n = g.node->second;
        --n[library];
        const size_t after = size_t{n[0]} + n[1];
        if (after == 1) ++singles;
        if (after == 0) --singles;
    }
    void retire(const Gap& g, size_t library) {
        exclude(g, library);
        if (g.depth() == 0) {
            const uint64_t key = g.key();
            seen.erase(key);
        }
    }
};
struct QuerySpan {
    int32_t first = INT32_MAX, last = 0;  // inclusive, empty if first > last
    void include(int32_t a, int32_t b) {
        first = std::min(first, a);
        last = std::max(last, b);
    }
};
// A record stays contiguous, even if it exceeds an allocation page. Moving
// a page owner cannot invalidate the bytes of any of its live records.
struct Payload {
    size_t room;
    std::unique_ptr<uint8_t[]> data;
    uint8_t* next;
    explicit Payload(size_t n) : room(n), data(new uint8_t[n]), next(data.get()) {}
    uint8_t* take(size_t n) {
        auto* start = next;
        room -= n;
        next += n;
        return start;
    }
    static size_t unit() {
#if defined(_SC_PAGESIZE)
        static const auto page = sysconf(_SC_PAGESIZE);
        if (page > 0) return static_cast<size_t>(page);
#endif
        return BUFSIZ;
    }
};
struct Mark {
    int32_t query;
    uint32_t what;
    bool linked;
};  // mismatch: position and allele in the window; linked: an event that other molecules carry too, not the read's own
    // error
struct Diff {
    int32_t ref, query;
    int8_t allele;
};  // an aligned base that is not the reference's; ref counted from the read's start; allele -1: unknown
struct Read {
    int64_t start = 0, end = 0;
    uint64_t name = 0, five_prime = 0, mate = 0,
             mate_five = 0;  // *_five: where sequencing began, times two, plus one on the reverse strand; 0 unknown
    int32_t length = 0, clip_left = -1, clip_right = -1;  // clip_*: aligned base next to a clipped end, by query index
    int mapq = 0;
    bool reverse = false, f1r2 = false, second = false, clipped = false, any_gap = false;
    uint32_t common = 0;  // what the covariate codes of its bases have in common, and whether it has gaps of its own:
                          // set once its mismatches are classified
    const uint8_t* bases = nullptr;
    size_t page = 0;
    int32_t origin = 0, kept = 0;
    uint32_t entire[2] = {0, 0};  // events in the complete alignment, even if not in the current window
    size_t packed() const { return (static_cast<size_t>(kept) + 1) / 2; }
    const uint8_t* phred() const { return bases + packed(); }
    uint8_t quality(int32_t q) const { return phred()[static_cast<size_t>(q - origin)]; }
    uint32_t block[2] = {0, 0}, gap[2] = {0, 0}, diff[2] = {0, 0}, mark[2] = {0, 0};
};
inline uint64_t raw_content(const Read&, const uint8_t*, const uint8_t*, bool);
struct ReadSet {  // the reads of one library over one window
    std::vector<Read> reads;
    std::vector<Block> blocks;
    std::vector<Gap> gaps;
    std::vector<Diff> diffs;
    std::vector<Mark> marks;
    std::vector<Payload> pages;
    std::vector<std::pair<uint32_t, uint32_t>> hidden;
    Occurrences* events = nullptr;
    void store(Read& r, const uint8_t* seq, const uint8_t* qual, QuerySpan span) {
        if (span.first <= span.last) {
            // Retain the original packed orientation. This also preserves
            // all bases touched by the votes on both sides of a candidate.
            r.origin = std::max(0, span.first - kHaplotype) & ~1;
            const auto stop = std::min<int64_t>(r.length, int64_t{span.last} + 1 + kHaplotype);
            r.kept = static_cast<int32_t>(stop - r.origin);
        }
        const bool whole = r.kept == r.length, missing = qual[0] == 255;
        const size_t n = static_cast<size_t>(r.kept), packed = r.packed();
        const size_t bytes = packed + n + (whole ? 0 : sizeof(uint64_t));
        if (pages.empty() || pages.back().room < bytes) pages.emplace_back(std::max(bytes, Payload::unit()));
        r.page = pages.size() - 1;
        auto* start = pages.back().take(bytes);
        std::memcpy(start, seq + r.origin / 2, packed);
        if (missing) std::fill_n(start + packed, n, kNoQuality);
        else std::memcpy(start + packed, qual + r.origin, n);
        if (!whole) {
            // Sort ties by the complete unprojected molecule, including the
            // low nibble of its last byte. Keep this outside the visible span.
            const uint64_t stamp = raw_content(r, seq, qual, missing);
            std::memcpy(start + packed + n, &stamp, sizeof stamp);
        }
        r.bases = start;
    }
    size_t spanned = 0;                 // reference positions, summed over reads
    void clear() {
        reads.clear();
        if (blocks.capacity() > 65536) std::vector<Block>().swap(blocks); else blocks.clear();
        if (gaps.capacity() > 65536) std::vector<Gap>().swap(gaps); else gaps.clear();
        if (diffs.capacity() > 65536) std::vector<Diff>().swap(diffs); else diffs.clear();
        if (marks.capacity() > 65536) std::vector<Mark>().swap(marks); else marks.clear();
        pages.clear();
        spanned = 0;
    }
    // next is in file order. Surviving reads on one page are consecutive.
    // Keep the owner once; only the small CIGAR ranges need to slide.
    void keep(const std::vector<Read>& next, size_t library) {
        reads.clear();
        diffs.clear();
        marks.clear();
        spanned = 0;
        size_t owner = 0, previous = pages.size(), c = 0, g = 0, from = 0;
        const auto slide = [](auto& v, size_t& to, size_t from, size_t n) {
            if (n && from != to) std::memmove(v.data() + to, v.data() + from, n * sizeof(v[0]));
            const size_t first = to;
            to += n;
            return first;
        };
        for (Read r : next) {
            if (previous != r.page) {
                previous = r.page;
                if (owner != previous) pages[owner] = std::move(pages[previous]);
                ++owner;
            }
            r.page = owner - 1;
            r.block[0] = static_cast<uint32_t>(slide(blocks, c, r.block[0], r.block[1] - r.block[0]));
            r.block[1] = static_cast<uint32_t>(c);
            // Only the ranges between survivors retire. Moving a survivor
            // left cannot overwrite an untouched range farther to its right.
            while (from < r.gap[0]) events->retire(gaps[from++], library);
            from = r.gap[1];
            r.gap[0] = static_cast<uint32_t>(slide(gaps, g, r.gap[0], r.gap[1] - r.gap[0]));
            r.gap[1] = static_cast<uint32_t>(g);
            reads.push_back(r);
            spanned += static_cast<size_t>(r.end - r.start);
        }
        while (from < gaps.size()) events->retire(gaps[from++], library);
        pages.erase(pages.begin() + static_cast<std::ptrdiff_t>(owner), pages.end());
        blocks.resize(c);
        gaps.resize(g);
    }
    // The same reads with bases and events of their own, which stay as they are while the stream goes on
    void copy_to(ReadSet& to, Occurrences& own, size_t library) const {
        to.clear();
        to.events = &own;
        to.blocks = blocks;
        to.diffs = diffs;
        to.reads = reads;
        for (Read& r : to.reads) {
            const size_t bytes = r.packed() + static_cast<size_t>(r.kept) + (r.kept == r.length ? 0 : sizeof(uint64_t));
            if (to.pages.empty() || to.pages.back().room < bytes) to.pages.emplace_back(std::max(bytes, Payload::unit()));
            uint8_t* start = to.pages.back().take(bytes);
            std::memcpy(start, r.bases, bytes);
            r.bases = start;
            r.page = to.pages.size() - 1;
            const uint32_t first = static_cast<uint32_t>(to.gaps.size()), from = r.entire[0];
            for (uint32_t i = from; i < r.entire[1]; ++i) to.gaps.push_back(own.arrive(gaps[i].query, gaps[i].key(), library));
            r.gap[0] = r.gap[0] - from + first;
            r.gap[1] = r.gap[1] - from + first;
            r.entire[1] = r.entire[1] - from + first;
            r.entire[0] = first;
        }
        to.spanned = spanned;
    }
    int base(const Read& r, int32_t q) const {
        return kNibble[(r.bases[static_cast<size_t>((q - r.origin) >> 1)] >> ((~q & 1) << 2)) & 15];
    }
    uint64_t content(const Read& r) const;  // a number made of a read's place, bases and qualities
};
// is the molecule that the read comes from marked by a barcode?
inline bool has_barcode(const bam1_t* b) {
    for (const char* tag : {"MI", "RX"}) {
        const uint8_t* s = bam_aux_get(b, tag);
        if (s && (*s == 'Z' || *s == 'H') && s[1]) return true;
    }
    return false;
}
inline uint64_t mix(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    return x ^ (x >> 33);
}
inline uint64_t raw_content(const Read& r, const uint8_t* seq, const uint8_t* qual, bool missing) {
    uint64_t h = mix(static_cast<uint64_t>(r.start)) + static_cast<uint64_t>(r.length) * 512 +
                 static_cast<uint64_t>(r.mapq) * 2 + r.second;
    const auto add = [&h](const uint8_t* p, size_t n, bool uniform) {
        uint64_t x = 0;
        if (uniform) std::memset(&x, kNoQuality, sizeof x);
        for (; n >= 8; p += 8, n -= 8) {
            if (!uniform) std::memcpy(&x, p, 8);
            h = mix(h + x);
        }
        x = 0;
        for (size_t i = 0; i < n; ++i) x = x << 8 | (uniform ? kNoQuality : p[i]);
        h = mix(h + x);
    };
    add(seq, (static_cast<size_t>(r.length) + 1) / 2, false);
    add(qual, static_cast<size_t>(r.length), missing);
    return h;
}
inline uint64_t ReadSet::content(const Read& r) const {
    if (r.kept == r.length) return raw_content(r, r.bases, r.phred(), false);
    uint64_t stamp;
    std::memcpy(&stamp, r.phred() + r.kept, sizeof stamp);
    return stamp;
}
// mapping quality, capped by the margin over the next best alignment and by an implausible mate
inline int effective_mapq(const bam1_t* b) {
    int q = b->core.qual;
    if (q == 0) return 0;
    if (q == 255) q = 60;
    const uint8_t *as = bam_aux_get(b, "AS"), *xs = bam_aux_get(b, "XS");
    if (as && xs) q = static_cast<int>(std::min<int64_t>(q, 2 * std::max<int64_t>(0, bam_aux2i(as) - bam_aux2i(xs))));
    const uint16_t f = b->core.flag;
    const bool same_strand = !(f & BAM_FREVERSE) == !(f & BAM_FMREVERSE),
               far = static_cast<double>(std::llabs(static_cast<long long>(b->core.isize))) > 2000;
    if ((f & BAM_FPAIRED) && !(f & BAM_FPROPER_PAIR) &&
        ((f & BAM_FMUNMAP) || b->core.mtid != b->core.tid || same_strand || far))
        q = std::min(q, static_cast<int>(14));
    return q;
}
// Walk only differing nibbles of two BAM-encoded strings, in genomic order. A
// zero reference nibble denotes unknown. Single-base and gap callers attach
// different meanings to an ambiguous base and each handles its own scalar tail.
template <typename F>
inline void packed_differences(const Reference& ref, const uint8_t* seq, int64_t pos, int32_t q0, int32_t length, const F& one) {
    int64_t p = std::max(pos, ref.start);
    const int64_t to = std::min(pos + length, ref.end()), shift = q0 - pos;
    if (p < to && ((p + shift) & 1)) one(p++);
    if (p >= to) return;
    const uint8_t *x = seq + ((p + shift) >> 1),
                  *y = ref.packed[(p - ref.start) & 1].data() + ((p - ref.start) >> 1);
    for (; p + 16 <= to; p += 16, x += 8, y += 8) {
        uint64_t u, v;
        std::memcpy(&u, x, 8);
        std::memcpy(&v, y, 8);
        if (u == v) continue;
        if constexpr (std::endian::native == std::endian::little) {
            // One flag for each unequal nibble. BAM stores the earlier
            // base of each byte in the high nibble, so swap the flags.
            uint64_t d = u ^ v;
            d |= d >> 1;
            d = (d | (d >> 2)) & 0x1111111111111111ULL;
            d = ((d & 0x1010101010101010ULL) >> 4) | ((d & 0x0101010101010101ULL) << 4);
            for (; d; d &= d - 1) one(p + std::countr_zero(d) / 4);
        } else {
            for (int64_t i = 0; i < 16; ++i)
                if (((x[i >> 1] ^ y[i >> 1]) >> ((~i & 1) << 2)) & 15) one(p + i);
        }
    }
    for (; p < to; ++p) one(p);
}
inline void find_diffs(const Reference& ref, const Read& r, const Block& b, ReadSet& s) {
    const int64_t pos = r.start + b.ref;
    packed_differences(ref, r.bases, pos, b.query - r.origin, b.length, [&](int64_t at) {
        const int32_t q = static_cast<int32_t>(b.query + (at - pos));
        const int x = s.base(r, q), rb = ref.code[static_cast<size_t>(at - ref.start)];
        if (rb >= 0 && x != rb) s.diffs.push_back({static_cast<int32_t>(at - r.start), q, static_cast<int8_t>(x)});
    });
}
// lays one alignment out: bases, qualities, aligned blocks, gaps
inline void add_read(const bam1_t* b, ReadSet& out, size_t library, int64_t from, int64_t to, bool survey) {
    const auto& c = b->core;
    Read r;
    r.start = c.pos;
    r.end = bam_endpos(b);
    r.length = c.l_qseq;
    r.mapq = effective_mapq(b);
    uint64_t h = 1469598103934665603ULL;
    for (const char* p = bam_get_qname(b); *p; ++p) h = (h ^ static_cast<uint8_t>(*p)) * 1099511628211ULL;
    r.name = mix(h);
    r.reverse = c.flag & BAM_FREVERSE;
    r.second = c.flag & BAM_FREAD2;
    const bool first = !(c.flag & BAM_FPAIRED) || (c.flag & BAM_FREAD1);
    r.f1r2 = first ? !r.reverse : r.second && r.reverse;
    QuerySpan span;
    if (survey) span.include(0, r.length - 1);  // histogram consumes all the quality codes
    r.block[0] = static_cast<uint32_t>(out.blocks.size());
    r.gap[0] = static_cast<uint32_t>(out.gaps.size());
    const uint32_t* cigar = bam_get_cigar(b);
    int64_t p = 0, lead = 0, tail = 0;
    int32_t q = 0, last = -1;
    for (uint32_t i = 0; i < c.n_cigar; ++i) {
        const int op = bam_cigar_op(cigar[i]), len = bam_cigar_oplen(cigar[i]);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            // Joining adjacent CIGAR runs is legal exactly when their
            // query and reference maps have the same slope and intercept.
            const int64_t x = std::max(p, from - r.start), y = std::min(p + len, to - r.start);
            if (x < y) {
                const int32_t pos = static_cast<int32_t>(x), begin = q + static_cast<int32_t>(x - p),
                              used = static_cast<int32_t>(y - x);
                if (out.blocks.size() != r.block[0] &&
                    int64_t{out.blocks.back().ref} + out.blocks.back().length == x &&
                    out.blocks.back().query + out.blocks.back().length == begin)
                    out.blocks.back().length += used;
                else out.blocks.push_back({pos, begin, used});
                span.include(begin, begin + used - 1);
            }
            if (last < 0 && r.clipped) r.clip_left = q;
            p += len;
            q += len;
            last = q - 1;
            tail = 0;
        } else if (op == BAM_CINS || op == BAM_CDEL) {
            const uint64_t where = static_cast<uint64_t>(r.start + p) << 16;
            const uint64_t number = where | (static_cast<uint64_t>(std::min(len, 32767)) << 1) | (op == BAM_CINS);
            out.gaps.push_back(out.events->arrive(q, number, library));
            if (op == BAM_CDEL && r.start + p < to && r.start + p + len > from) {
                const int32_t before = std::max(0, q - 1);
                span.include(before, before);  // lacks_base can request this even with no visible alignment
            }
            (op == BAM_CINS ? static_cast<int64_t&>(lead) : p) += op == BAM_CINS ? 0 : len;
            if (op == BAM_CINS) q += len;
        } else if (op == BAM_CREF_SKIP) {
            p += len;
        } else if (op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) {
            r.clipped = true;
            if (last >= 0) {
                r.clip_right = last;
                tail += len;
            } else {
                lead += len;
            }
            if (op == BAM_CSOFT_CLIP) q += len;
        }
    }
    r.block[1] = static_cast<uint32_t>(out.blocks.size());
    r.gap[1] = static_cast<uint32_t>(out.gaps.size());
    out.spanned += static_cast<size_t>(r.end - r.start);
    r.five_prime = static_cast<uint64_t>((r.reverse ? r.end + tail : r.start - lead) + 100000) * 2 + r.reverse;
    r.mate = (static_cast<uint64_t>(c.mpos + 1) << 24) ^
             (static_cast<uint64_t>(std::llabs(static_cast<long long>(c.isize))) << 2) ^
             ((c.flag & BAM_FMREVERSE) ? 1 : 0) ^ ((c.flag & BAM_FPAIRED) ? 2 : 0);
    const bool placed = (c.flag & BAM_FPAIRED) && !(c.flag & BAM_FMUNMAP) && c.mtid == c.tid,
               mate_reverse = c.flag & BAM_FMREVERSE;
    if (placed && (!mate_reverse || (!r.reverse && c.isize > 0)))
        r.mate_five = static_cast<uint64_t>((mate_reverse ? r.start + c.isize : c.mpos) + 100000) * 2 + mate_reverse;
    out.store(r, bam_get_seq(b), bam_get_qual(b), span);
    out.reads.push_back(r);
}
// Reads of one library along one chromosome, in order, each decoded once: a window takes those that overlap it, the
// next one starts with what still reaches into it.
// Make a local view of the still resident record. Its prior descriptor was
// already copied to the pending list; retirement uses whole event ranges.
inline void view_of(Read& r, const ReadSet& s, int64_t from, int64_t to) {
    const int64_t left = from - r.start, right = to - r.start;
    QuerySpan need;
    if (r.block[0] != r.block[1]) {
        auto first = s.blocks.begin() + r.block[0], last = s.blocks.begin() + r.block[1];
        if (int64_t{first->ref} + first->length <= left)
            first = std::upper_bound(first + 1, last, left,
                [](int64_t a, const Block& b) { return a < int64_t{b.ref} + b.length; });
        if (first != last && (last - 1)->ref >= right)
            last = std::lower_bound(first, last, right, [](const Block& b, int64_t a) { return b.ref < a; });
        r.block[0] = static_cast<uint32_t>(first - s.blocks.begin());
        r.block[1] = static_cast<uint32_t>(last - s.blocks.begin());
        if (first != last) {
            const auto& end = *(last - 1);
            need.include(first->query + static_cast<int32_t>(std::max<int64_t>(0, left - first->ref)),
                         end.query + static_cast<int32_t>(std::min<int64_t>(right - end.ref, end.length)) - 1);
        }
    }
    r.entire[0] = r.gap[0];
    r.entire[1] = r.gap[1];
    if (r.gap[0] == r.gap[1]) return;
    const auto l = s.gaps.begin() + r.gap[0], h = s.gaps.begin() + r.gap[1];
    // In CIGAR order the deletion ends, start positions and query
    // positions are all nondecreasing, including coincident insertions.
    auto first = l, last = h;
    if (l->until() < from)
        first = std::lower_bound(l + 1, h, from, [](const Gap& g, int64_t a) { return g.until() < a; });
    if (first != last && (last - 1)->position() > to)
        last = std::upper_bound(first, last - 1, to, [](int64_t a, const Gap& g) { return a < g.position(); });
    if (first != last) need.include(std::max(0, first->query - 1), (last - 1)->query);
    if (need.first <= need.last) {
        const int reach = std::max({mark_reach(), near_reach(), gap_reach() + 1});
        while (first != l && (first - 1)->query >= need.first - reach) --first;
        while (last != h && last->query <= int64_t{need.last} + reach) ++last;
    }
    r.gap[0] = static_cast<uint32_t>(first - s.gaps.begin());
    r.gap[1] = static_cast<uint32_t>(last - s.gaps.begin());
}

struct CnvBinSpec {
    int32_t seg_id = 0;
    std::string chrom;
    int64_t start0 = 0, end0 = 0;
};
struct CnvBinAtomic {
    std::atomic<uint64_t> t_reads{0}, n_reads{0}, gc{0}, acgt{0}, depth{0}, depth2{0};  // depth: of the normal, or of a tumour alone, summed over the bases; its square
};
struct CnvBinTable {
    std::vector<CnvBinSpec> specs;
    std::unique_ptr<CnvBinAtomic[]> counts;
    std::unordered_map<std::string, std::pair<size_t, size_t>> by_chrom;
    void init(std::vector<CnvBinSpec> s) {
        specs = std::move(s);
        if (specs.empty()) return;
        counts = std::make_unique<CnvBinAtomic[]>(specs.size());
        size_t i = 0;
        while (i < specs.size()) {
            size_t j = i + 1;
            while (j < specs.size() && specs[j].chrom == specs[i].chrom) ++j;
            by_chrom[specs[i].chrom] = {i, j};
            i = j;
        }
    }
    void add_ref(const std::string& chrom, int64_t iv_s, int64_t iv_e, const Reference& ref) const {
        if (!counts) return;
        auto it = by_chrom.find(chrom);
        if (it == by_chrom.end()) return;
        const size_t lo = it->second.first, hi = it->second.second;
        auto lb = std::lower_bound(specs.begin() + static_cast<std::ptrdiff_t>(lo),
                                   specs.begin() + static_cast<std::ptrdiff_t>(hi),
                                   iv_s, [](const CnvBinSpec& b, int64_t p) { return b.end0 <= p; });
        for (auto cur = lb; cur != specs.begin() + static_cast<std::ptrdiff_t>(hi) && cur->start0 < iv_e; ++cur) {
            const int64_t s = std::max(iv_s, cur->start0), e = std::min(iv_e, cur->end0);
            if (e <= s) continue;
            uint64_t gc = 0, ac = 0;
            for (int64_t p = s; p < e; ++p) {
                const int rb = ref.at(p);
                if (rb >= 0) {
                    ++ac;
                    if (rb == 1 || rb == 2) ++gc;
                }
            }
            const size_t idx = static_cast<size_t>(cur - specs.begin());
            if (gc) counts[idx].gc.fetch_add(gc, std::memory_order_relaxed);
            if (ac) counts[idx].acgt.fetch_add(ac, std::memory_order_relaxed);
        }
    }
    // How deep reads lie over each base, and its square, summed by bin: what tells bins that are read through from those
    // with reads on a small part, as exomes have them
    void add_depth(const std::string& chrom, int64_t iv_s, int64_t iv_e, const ReadSet& rs, std::vector<int32_t>& step) const {
        if (!counts) return;
        const auto it = by_chrom.find(chrom);
        if (it == by_chrom.end()) return;
        step.assign(static_cast<size_t>(iv_e - iv_s + 1), 0);
        for (const Read& r : rs.reads) {
            if (r.mapq < 25 || r.end <= iv_s || r.start >= iv_e) continue;
            ++step[static_cast<size_t>(std::max<int64_t>(r.start, iv_s) - iv_s)];
            --step[static_cast<size_t>(std::min<int64_t>(r.end, iv_e) - iv_s)];
        }
        const auto end = specs.begin() + static_cast<std::ptrdiff_t>(it->second.second);
        auto bin = std::lower_bound(specs.begin() + static_cast<std::ptrdiff_t>(it->second.first), end, iv_s, [](const CnvBinSpec& b, int64_t p) { return b.end0 <= p; });
        int64_t p = iv_s;
        uint64_t depth = 0;
        for (; bin != end && bin->start0 < iv_e; ++bin) {
            for (; p < bin->start0; ++p) depth += static_cast<uint64_t>(static_cast<int64_t>(step[static_cast<size_t>(p - iv_s)]));
            uint64_t sum = 0, squares = 0;
            for (const int64_t to = std::min(iv_e, bin->end0); p < to; ++p) {
                depth += static_cast<uint64_t>(static_cast<int64_t>(step[static_cast<size_t>(p - iv_s)]));
                sum += depth;
                squares += depth * depth;
            }
            CnvBinAtomic& to = counts[static_cast<size_t>(bin - specs.begin())];
            if (sum) to.depth.fetch_add(sum, std::memory_order_relaxed), to.depth2.fetch_add(squares, std::memory_order_relaxed);
        }
    }
    void add_reads(int lib, const std::string& chrom, int64_t iv_s, int64_t iv_e, const ReadSet& rs) const {
        if (!counts) return;
        auto it = by_chrom.find(chrom);
        if (it == by_chrom.end()) return;
        const size_t lo = it->second.first, hi = it->second.second;
        auto lb = std::lower_bound(specs.begin() + static_cast<std::ptrdiff_t>(lo),
                                   specs.begin() + static_cast<std::ptrdiff_t>(hi),
                                   iv_s, [](const CnvBinSpec& b, int64_t p) { return b.end0 <= p; });
        if (lb == specs.begin() + static_cast<std::ptrdiff_t>(hi) || lb->start0 >= iv_e) return;
        const size_t first_b = static_cast<size_t>(lb - specs.begin());
        size_t last_b = first_b;
        while (last_b < hi && specs[last_b].start0 < iv_e) ++last_b;
        for (const Read& r : rs.reads) {
            if (r.mapq < 25) continue;
            int64_t rpos = r.start;
            if (rpos < iv_s || rpos >= iv_e) {
                if ((iv_e - iv_s) < 2000) {
                    rpos = (r.start + r.end) / 2;
                    if (rpos < iv_s || rpos >= iv_e) continue;
                } else {
                    continue;
                }
            }
            auto b_it = std::upper_bound(specs.begin() + static_cast<std::ptrdiff_t>(first_b),
                                         specs.begin() + static_cast<std::ptrdiff_t>(last_b),
                                         rpos, [](int64_t p, const CnvBinSpec& b) { return p < b.end0; });
            if (b_it != specs.begin() + static_cast<std::ptrdiff_t>(last_b) && rpos >= b_it->start0 && rpos < b_it->end0) {
                const size_t idx = static_cast<size_t>(b_it - specs.begin());
                if (lib == 0) counts[idx].t_reads.fetch_add(1, std::memory_order_relaxed);
                else counts[idx].n_reads.fetch_add(1, std::memory_order_relaxed);
            }
        }
    }
};

class Stream {
  public:
    bool look_for_barcodes = false, survey = false, track_diag = false;
    int64_t reads = 0, barcoded = 0;
    uint64_t diag_fdup = 0, diag_reads_seq = 0, diag_reads_no_qual = 0, diag_r1_prop = 0, diag_r1_dup = 0, diag_del1_ops = 0, diag_aln_bp = 0;
    int64_t diag_last_pos = -1, diag_win_s = 0, diag_win_e = 0;
    std::vector<uint64_t> diag_pos_keys;
    Stream(Alignments& input, Occurrences& count, size_t number, const faidx_t* fasta)
        : file(input), live(count), library(number), sequence(input.header.get(), fasta) {}
    void seek(const std::string& chrom, int64_t start, int64_t end) {
        stop = end + kMargin;
        diag_win_s = start;
        diag_win_e = end;
        diag_last_pos = -1;
        diag_pos_keys.clear();
        held.clear();
        held.events = &live;
        more = false;
        if (!file.header || !file.index) return;
        const int tid = bam_name2id(file.header.get(), chrom.c_str());
        if (tid < 0) return;
        it.reset(sam_itr_queryi(file.index.get(), tid, start, end));
        if (!it) throw std::runtime_error("cannot query " + chrom);
        more = advance();
    }
    // Holds every read that starts before `to` and reaches beyond `from`; gives up when those held span more than
    // `most` positions, but not before `least`. Returns up to where all reads are held.
    int64_t read_until(int64_t from, int64_t to, int64_t least, size_t most) {
        // The last read may cross the budget. A cohort starting together can
        // fit iff it fits with its longest span last. The sum except this
        // longest span never decreases as the cohort grows.
        int64_t last = -1;
        size_t span = 0, longest = 0;
        const auto count = [&](int64_t start, int64_t end) {
            const auto n = static_cast<size_t>(end - start);
            span += n;
            longest = start == last ? std::max(longest, n) : n;
            last = start;
        };
        // A partner may have ended the previous window earlier. Held reads
        // are in file order; expired ones do not count in the new window.
        for (const Read& r : held.reads)
            if (r.end > from) count(r.start, r.end);
        for (;;) {
            if (last >= least && span - longest > most) return std::min(to, last);
            if (!more || next->core.pos >= to) return to;
            const int64_t p = next->core.pos;
            if (p != last && p >= least && span > most) return p;
            const int64_t end = bam_endpos(next.get());
            if (end > from) {
                add_read(next.get(), held, library, from - kMargin, stop, survey);
                count(p, end);
            }
            if (look_for_barcodes) {
                ++reads;
                barcoded += has_barcode(next.get());
            }
            more = advance();
        }
    }
    // Borrow the one full pile-up until the caller is done with the window.
    void take(const Interval& iv, const Reference& ref, ReadSet& out, bool again) {
        std::swap(out, held);
        held.clear();
        out.hidden.clear();
        size_t n = 0;
        for (size_t i = 0; i < out.reads.size(); ++i) {
            Read r = out.reads[i];
            if (again && r.end > iv.end) held.reads.push_back(r);
            if (r.start >= iv.end || r.end <= iv.start) {
                // A stream can have buffered more reads than its partner.
                // Their nodes stay alive, but they do not supply evidence.
                if (r.gap[0] != r.gap[1]) {
                    out.hidden.emplace_back(r.gap[0], r.gap[1]);
                    for (uint32_t j = r.gap[0]; j < r.gap[1]; ++j) live.exclude(out.gaps[j], library);
                }
                continue;
            }
            view_of(r, out, iv.start - kMargin, iv.end + kMargin);
            r.diff[0] = static_cast<uint32_t>(out.diffs.size());
            for (uint32_t k = r.block[0]; k < r.block[1]; ++k) find_diffs(ref, r, out.blocks[k], out);
            r.diff[1] = static_cast<uint32_t>(out.diffs.size());
            out.reads[n++] = r;
        }
        out.reads.resize(n);
        order.resize(n);
        for (size_t i = 0; i < n; ++i)
            order[i] = {out.reads[i].name, out.reads[i].start * 2 + (out.reads[i].second ? kFar : 0), i};
        std::sort(order.begin(), order.end(),
                  [](const Key& x, const Key& y) { return x.name != y.name ? x.name < y.name : x.place < y.place; });
        for (size_t i = 0, j, k; i < n; ++i) {  // each record moves once
            const Read r = out.reads[i];
            for (j = i; (k = order[j].at) != i; j = k) {
                out.reads[j] = out.reads[k];
                order[j].at = j;
            }
            out.reads[j] = r;
            order[j].at = j;
        }
    }

    void restore_buffer(const ReadSet& out) {
        for (const auto& range : out.hidden)
            for (uint32_t i = range.first; i < range.second; ++i) live.include(out.gaps[i], library);
    }
    void give_back(ReadSet& out, bool again, size_t normal) {
        if (again) out.keep(held.reads, library);
        else if (out.spanned > 2 * normal) out = ReadSet{};
        else out.clear();
        held.reads.clear();
        std::swap(out, held);
    }

  private:
    int64_t stop = 0;
    Alignments& file;
    Occurrences& live;
    size_t library;
    BamSequence sequence;
    IndexedRecords it;
    Handle<bam1_t> next = Handle<bam1_t>(bam_init1());
    ReadSet held;
    static constexpr int64_t kFar = int64_t{1} << 62;
    struct Key {
        uint64_t name;
        int64_t place;
        size_t at;
    };  // place: first mates before second ones, then by position
    std::vector<Key> order;
    bool more = false;
    bool advance() {  // to the next read worth looking at
        int rc;
        while ((rc = it.next(file.file.get(), next.get())) >= 0) {
            const auto& c = next->core;
            if (track_diag && !(c.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) &&
                c.pos >= diag_win_s && c.pos < diag_win_e) {
                if (c.flag & BAM_FDUP) {
                    ++diag_fdup;
                } else {
                    if (c.l_qseq > 0) {
                        ++diag_reads_seq;
                        const uint8_t* qptr = bam_get_qual(next.get());
                        if (!qptr || qptr[0] == 0xFF) ++diag_reads_no_qual;
                        if (c.qual >= 25 && c.n_cigar > 0) {
                            const uint32_t* cg = bam_get_cigar(next.get());
                            for (uint32_t ci = 0; ci < c.n_cigar; ++ci) {
                                const uint32_t op = bam_cigar_op(cg[ci]), ln = bam_cigar_oplen(cg[ci]);
                                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) diag_aln_bp += ln;
                                else if (op == BAM_CDEL && ln <= 5) ++diag_del1_ops;
                            }
                        }
                    }
                    if ((c.flag & (BAM_FPAIRED | BAM_FPROPER_PAIR)) == (BAM_FPAIRED | BAM_FPROPER_PAIR)) {
                        const bool rev = (c.flag & BAM_FREVERSE) != 0, mrev = (c.flag & BAM_FMREVERSE) != 0;
                        const int64_t to_mate = (c.tid == c.mtid) ? (c.mpos - c.pos) : (c.mtid - c.tid);
                        if (to_mate > 0 || (to_mate == 0 && (!rev || mrev))) {
                            ++diag_r1_prop;
                            if (c.pos != diag_last_pos) { diag_last_pos = c.pos; diag_pos_keys.clear(); }
                            if (diag_pos_keys.size() >= 128u) {
                                ++diag_r1_dup;
                            } else {
                                const uint64_t key = (static_cast<uint64_t>(c.mpos) << 2) ^ (static_cast<uint64_t>(std::abs(c.isize)) << 34) ^ (rev ? 1ULL : 0ULL) ^ (mrev ? 2ULL : 0ULL);
                                if (std::find(diag_pos_keys.begin(), diag_pos_keys.end(), key) != diag_pos_keys.end()) ++diag_r1_dup;
                                else diag_pos_keys.push_back(key);
                            }
                        }
                    }
                }
            }
            if (!(c.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY | BAM_FDUP)) &&
                c.l_qseq > 0 && c.n_cigar > 0) {
                sequence.decode(next.get());
                return true;
            }
        }
        if (rc < -1) throw std::runtime_error("truncated or corrupt alignment file");
        return false;
    }
};
inline int32_t query_index(const ReadSet& s, const Read& r, int64_t p) {  // -1 in a gap
    if (r.block[0] == r.block[1]) return -1;
    const int64_t x = p - r.start;
    auto b = s.blocks.begin() + r.block[0];
    if (x >= static_cast<int64_t>(b->ref) + b->length) {
        // Each aligned block consumes reference bases in order. A read
        // can have thousands of them; do not walk its entire CIGAR again
        // for every mismatch and every candidate that it covers.
        const auto end = s.blocks.begin() + r.block[1];
        b = std::upper_bound(b + 1, end, x, [](int64_t z, const Block& a) {
            return z < static_cast<int64_t>(a.ref) + a.length;
        });
        if (b == end) return -1;
    }
    return x < b->ref ? -1 : b->query + static_cast<int32_t>(x - b->ref);
}

// covariate codes of all aligned bases of a read, once its mismatches and gaps are classified
constexpr uint32_t field(int ax, int level_) {
    return static_cast<uint32_t>(level_) << kShift[ax];
}
constexpr uint32_t mask(int ax) {
    return ((1u << kBits[ax]) - 1) << kShift[ax];
}
inline const std::array<uint32_t, 256>& quality_field() {
    static const std::array<uint32_t, 256> t = [] {
        std::array<uint32_t, 256> x{};
        for (int q = 0; q < 256; ++q) x[static_cast<size_t>(q)] = field(kBaseQ, quality_level(q));
        return x;
    }();
    return t;
}
inline void set_common(const ReadSet&, Read& r) {
    r.common = field(kMapQ, mapping_level(r.mapq)) | field(kReadEnd, 2) | field(kClip, r.clipped ? 1 : 2) |
               field(kNear, 3) | field(kIndel, r.any_gap) | field(kStrand, r.reverse) | field(kOrient, r.f1r2);
}
// Mismatches within reach of a base, other than at the base itself: the read's own, and events that other molecules
// share.
constexpr int kMostShared = kLevels[kLinked] - 1;
inline uint32_t around_field(int own, int shared) {
    return field(kPrivate, mismatch_level(own)) | field(kLinked, std::min(kMostShared, shared));
}
template <class V>
auto first_from(const V& v, const uint32_t* range, int q) {
    return std::lower_bound(v.begin() + range[0], v.begin() + range[1], q,
                            [](const auto& x, int y) { return x.query < y; });
}  // of a read's marks or gaps, in order of the read
inline int count_around(const ReadSet& s, const Read& r, int q, bool shared) {
    const int reach = mark_reach();
    int n = 0;
    for (auto m = first_from(s.marks, r.mark, q - reach); m != s.marks.begin() + r.mark[1] && m->query <= q + reach;
         ++m)
        n += m->linked == shared && m->query != q;
    if (shared)
        for (auto g = first_from(s.gaps, r.gap, q - reach); g != s.gaps.begin() + r.gap[1] && g->query <= q + reach;
             ++g)
            n += g->shared;
    return n;
}
// covariate codes of the bases [from, to) of a read, by query index, as if no mate covered them
inline void describe(const ReadSet& s, const Read& r, std::vector<uint32_t>& code, int from, int to) {
    const int n = r.length, reach = mark_reach();
    from = std::max(0, from);
    to = std::min(n, to);
    if (code.size() < static_cast<size_t>(n)) code.resize(static_cast<size_t>(n));
    const std::array<uint32_t, 256>& by_quality = quality_field();
    uint32_t* w = code.data();
    for (int q = from; q < to; ++q) w[q] = by_quality[r.quality(q)] | r.common;
    const auto lower = [&](int first, int last, int ax,
                           auto&& level_of) {  // take the lower level of an axis over a stretch
        for (int q = std::max(from, first); q < std::min(to, last); ++q)
            w[q] = (w[q] & ~mask(ax)) | std::min(w[q] & mask(ax), field(ax, level_of(q)));
    };
    const auto from_end = [&](int q) {
        return end_level(std::min(q, n - 1 - q));
    };
    lower(0, end_reach(), kReadEnd, from_end);
    lower(n - end_reach(), n, kReadEnd, from_end);
    if (r.clip_left >= 0) lower(r.clip_left, r.clip_left + clip_reach() + 1, kClip, [](int) { return 0; });
    if (r.clip_right >= 0) lower(r.clip_right - clip_reach(), r.clip_right + 1, kClip, [](int) { return 0; });
    // how many mismatches are within reach changes only where one comes into it or leaves it
    struct Step {
        int at, own, shared;
    };
    std::vector<Step> step;
    const int most = std::max(reach, near_reach());
    const auto near = [&](int q, bool shared) {
        step.push_back({std::max(from, q - reach), !shared, shared});
        step.push_back({q + reach + 1, -!shared, -shared});
    };
    const auto first = first_from(s.marks, r.mark, from - most), last = first_from(s.marks, r.mark, to + most);
    for (auto m = first; m != last; ++m) {
        near(m->query, m->linked);
        if (m->linked) continue;
        lower(m->query - near_reach(), m->query, kNear, [&](int q) { return near_level(m->query - q); });
        lower(m->query + 1, m->query + near_reach() + 1, kNear, [&](int q) { return near_level(q - m->query); });
    }
    for (auto g = first_from(s.gaps, r.gap, from - most); g != s.gaps.begin() + r.gap[1] && g->query < to + most; ++g)
        if (g->shared) near(g->query, true);
    if (!step.empty()) {
        std::sort(step.begin(), step.end(), [](const Step& a, const Step& b) { return a.at < b.at; });
        int own = 0, shared = 0;
        for (size_t i = 0; i < step.size(); ++i) {
            own += step[i].own;
            shared += step[i].shared;
            const int end = std::min(to, i + 1 < step.size() ? step[i + 1].at : to);
            if (const uint32_t f = around_field(own, shared); f)
                for (int q = std::max(from, step[i].at); q < end; ++q) w[q] |= f;
        }
        for (auto m = first; m != last; ++m)
            if (m->query >= from && m->query < to) {  // a mismatch does not count itself
                const int ax = m->linked ? kLinked : kPrivate, all = count_around(s, r, m->query, m->linked);
                w[m->query] =
                    (w[m->query] & ~mask(ax)) | field(ax, m->linked ? std::min(kMostShared, all) : mismatch_level(all));
            }
    }
    if (r.any_gap)
        for (auto g = first_from(s.gaps, r.gap, from - gap_reach() - 1);
             g != s.gaps.begin() + r.gap[1] && g->query - 1 - gap_reach() < to; ++g)
            if (g->own)
                for (int q = std::max(from, g->query - 1 - gap_reach()); q <= std::min(to - 1, g->query + gap_reach());
                     ++q)
                    w[q] = (w[q] & ~mask(kIndel)) | field(kIndel, 2);
}
// the same for one base
inline uint32_t describe_base(const ReadSet& s, const Read& r, int q) {
    uint32_t c = quality_field()[r.quality(q)] | r.common;
    const auto set = [&](int ax, int l) {
        c = (c & ~mask(ax)) | field(ax, l);
    };
    set(kReadEnd, end_level(std::min(q, r.length - 1 - q)));
    if ((r.clip_left >= 0 && q >= r.clip_left && q <= r.clip_left + clip_reach()) ||
        (r.clip_right >= 0 && q <= r.clip_right && q >= r.clip_right - clip_reach()))
        set(kClip, 0);
    // Nearby marks determine three covariates of this observation. Walk
    // them once, still counting a shared gap but not a mismatch itself.
    int near = 3, own = 0, shared = 0;
    const int reach = mark_reach(), m_radius = std::max(reach, near_reach());
    for (auto m = first_from(s.marks, r.mark, q - m_radius);
         m != s.marks.begin() + r.mark[1] && m->query <= q + m_radius; ++m) {
        const int d = std::abs(m->query - q);
        if (!d) continue;
        if (!m->linked && d <= near_reach()) near = std::min(near, near_level(d));
        if (d <= reach) ++(m->linked ? shared : own);
    }
    const int g_radius = std::max(reach, gap_reach());
    for (auto g = first_from(s.gaps, r.gap, q - g_radius);
         g != s.gaps.begin() + r.gap[1] && g->query <= q + std::max(reach, gap_reach() + 1); ++g) {
        const int d = g->query - q;
        if (g->shared && std::abs(d) <= reach) ++shared;
        if (r.any_gap && g->own && d >= -gap_reach() && d <= gap_reach() + 1) set(kIndel, 2);
    }
    c |= around_field(own, shared);
    set(kNear, near);
    return c;
}

// ---------------------------------------------------------------------------------------------------------------- one
// base of a fragment, of a molecule
struct Base {
    int allele = -1, quality = 0;
    uint32_t code = 0;
    const Read* read = nullptr;
    int32_t query = -1;
};
inline bool read_base(const ReadSet& s, const Read* r, int64_t p, Base& o) {
    if (!r || p < r->start || p >= r->end) return false;
    o.query = query_index(s, *r, p);
    if (o.query < 0) return false;
    o.allele = s.base(*r, o.query);
    o.quality = r->quality(o.query);
    o.read = r;
    return o.allele >= 0;
}
// two mates that agree are one observation: the better reading of each covariate, on the strand of the better one
inline uint32_t merge_codes(uint32_t better, uint32_t other) {
    uint32_t c = (better & (mask(kOrient) | mask(kStrand))) | field(kOverlap, 1);
    for (int ax = 0; ax < kOverlap; ++ax) c |= (ax == kClip ? std::min(better & mask(ax), other & mask(ax)) : std::max(better & mask(ax), other & mask(ax)));
    return c;
}
// which of two mates to believe at a position both cover: 0 the first, 1 the second, -1 neither
inline int better_mate(const Base& x, const Base& y) {
    const int d = x.quality - y.quality;
    if (x.allele != y.allele && std::abs(d) < 15) return -1;
    if (d != 0) return d < 0;
    const auto cycle = [](const Base& b) {
        return b.read->reverse ? b.read->length - 1 - b.query : b.query;
    };  // equal qualities: the base read earlier in its cycle
    return cycle(x) != cycle(y)
               ? cycle(y) < cycle(x)
               : static_cast<int>(y.read->reverse ==
                                  static_cast<bool>((x.query + y.query) &
                                                    1));  // and then one strand or the other, as the place has it
}
// two mates at one position: +1 an observation, 0 they disagree without a clear winner, -1 not covered
inline int fragment_base(const ReadSet& s, const Read* a, const Read* b, int64_t p, bool full, Base& o) {
    Base x, y;
    const bool first = read_base(s, a, p, x), second = read_base(s, b, p, y);
    if (!first && !second) return -1;
    const int w = first && second ? better_mate(x, y) : second;
    if (w < 0) return 0;
    o = w ? y : x;
    if (full) o.code = describe_base(s, *o.read, o.query);
    if (first && second) {
        o.quality = std::max(x.quality, y.quality);
        if (full && x.allele == y.allele) {
            const Base& other = w ? x : y;
            o.code = merge_codes(o.code, describe_base(s, *other.read, other.query));
        }
    }
    return 1;
}
struct Fragment {
    Read *a, *b;                           // b: the mate, or none
    uint64_t family, left = 0, right = 0;  // left, right: where sequencing began at its two ends, as in Read; 0 unknown
    double density = 0;                    // fragments per position around it
    int64_t start() const { return b ? std::min(a->start, b->start) : a->start; }
    int64_t end() const { return b ? std::max(a->end, b->end) : a->end; }
};
struct Molecules {  // fragments [first[i], first[i + 1]) are one molecule
    std::vector<Fragment> fragments;
    std::vector<int32_t> first;
    size_t size() const { return first.empty() ? 0 : first.size() - 1; }
};
inline int64_t density_reach() {
    return static_cast<int64_t>(512);
}  // twice the distance between midpoints within which fragments are counted
inline std::vector<Fragment> fragments_of(ReadSet& s, std::vector<int32_t>* members = nullptr, double c = 0) {
    std::vector<Fragment> f;
    auto& r = s.reads;
    size_t n_fragments = r.empty() ? 0 : 1;
    for (size_t i = 1; i < r.size(); ++i) n_fragments += r[i - 1].name != r[i].name;
    f.reserve(n_fragments);
    for (size_t i = 0; i < r.size();) {
        size_t j = i + 1;
        while (j < r.size() && r[j].name == r[i].name) ++j;
        Fragment x{&r[i], j - i >= 2 ? &r[i + 1] : nullptr, 0};
        x.family =
            x.b ? mix(mix(std::min(x.a->five_prime, x.b->five_prime)) + std::max(x.a->five_prime, x.b->five_prime))
                : mix(mix(x.a->five_prime + 0x9E3779B97F4A7C15ULL) + x.a->mate);
        const uint64_t p = x.a->five_prime, q = x.b ? x.b->five_prime : x.a->mate_five;
        if (q) {
            x.left = std::min(p, q);
            x.right = std::max(p, q);
        }
        if (x.b && x.b->start < x.a->start) std::swap(x.a, x.b);
        f.push_back(x);
        i = j;
    }
    {
        std::vector<std::pair<int64_t, size_t>> middle;
        middle.reserve(f.size());
        for (size_t i = 0; i < f.size(); ++i) middle.emplace_back(f[i].start() + f[i].end(), i);
        std::sort(middle.begin(), middle.end());
        size_t first = 0, last = 0;  // the fragments near the one at hand
        for (const auto& [m, i] : middle) {
            while (middle[first].first < m - density_reach()) ++first;
            while (last < middle.size() && middle[last].first <= m + density_reach()) ++last;
            f[i].density = static_cast<double>(last - first) / (static_cast<double>(density_reach()) + 1.0);
        }
    }
    struct Key {
        uint64_t family, content;
        size_t at;
    };  // copies in an order that has nothing to do with what they show, but depends on nothing else, neither names nor
        // the file
    std::vector<Key> order(f.size());
    for (size_t i = 0; i < f.size(); ++i) order[i] = {f[i].family, 0, i};
    std::sort(order.begin(), order.end(), [](const Key& x, const Key& y) { return x.family < y.family; });
    for (size_t i = 0, j; i < order.size(); i = j) {
        for (j = i + 1; j < order.size() && order[j].family == order[i].family; ++j) {}
        if (j - i == 1) continue;
        for (size_t k = i; k < j; ++k)
            order[k].content = f[order[k].at].b ? mix(s.content(*f[order[k].at].a) + mix(s.content(*f[order[k].at].b)))
                                                : s.content(*f[order[k].at].a);
        std::sort(order.begin() + static_cast<std::ptrdiff_t>(i), order.begin() + static_cast<std::ptrdiff_t>(j),
                  [](const Key& x, const Key& y) { return x.content < y.content; });
    }
    // The transposed families and the order by family are permutations
    // of these same fragments. Compose them on the small sort keys,
    // then move each (larger) fragment to its final slot only once.
    if (members) {
        members->reserve(f.size() + 1);
        members->push_back(0);
        for (size_t i = 0, j; i < f.size(); i = j) {
            for (j = i + 1; j < f.size() && order[j].family == order[i].family; ++j) {}
            const size_t n = j - i;
            const double chance = c * f[order[i].at].density;
            const double expected = 1.0 + static_cast<double>(n - 1) * chance / (1.0 + chance);
            const size_t groups = std::clamp<size_t>(static_cast<size_t>(std::llround(expected)), 1, n);
            size_t to = i;
            for (size_t g = 0; g < groups; ++g) {
                for (size_t k = i + g; k < j; k += groups) order[to++].content = order[k].at;
                members->push_back(static_cast<int32_t>(to));
            }
            for (size_t k = i; k < j; ++k) order[k].at = static_cast<size_t>(order[k].content);
        }
    }
    for (size_t i = 0, j, k; i < f.size(); ++i) {
        if (order[i].at == i) continue;
        const Fragment x = f[i];
        for (j = i; (k = order[j].at) != i; j = k) {
            f[j] = f[k];
            order[j].at = j;
        }
        f[j] = x;
        order[j].at = j;
    }
    return f;
}
inline Molecules molecules_of(ReadSet& s, double c) {
    Molecules m;
    m.fragments = fragments_of(s, &m.first, c);
    return m;
}
// what a molecule (n fragments, copies of each other) shows at a position; copies vote with their base qualities
inline bool molecule_base(const ReadSet& s, const Fragment* f, int n, int64_t p, bool full, Base& o) {
    if (n == 1) return fragment_base(s, f->a, f->b, p, full, o) > 0;
    Base best[4], x;
    int sum[4] = {0, 0, 0, 0}, who[4] = {0, 0, 0, 0};
    for (int i = 0; i < n; ++i)
        if (fragment_base(s, f[i].a, f[i].b, p, false, x) > 0) {
            sum[x.allele] += std::max(1, x.quality);
            if (best[x.allele].allele >= 0 && x.quality <= best[x.allele].quality) continue;
            best[x.allele] = x;
            who[x.allele] = i;
        }
    int w = 0, next = 0;
    for (int k = 1; k < 4; ++k)
        if (sum[k] > sum[w]) w = k;
    if (!sum[w]) return false;
    for (int k = 0; k < 4; ++k)
        if (k != w) next = std::max(next, sum[k]);
    if (next > 0 && sum[w] - next < 15) return false;
    o = best[w];
    return !full || fragment_base(s, f[who[w]].a, f[who[w]].b, p, true, o) > 0;
}
// a molecule that spans the position with a deletion and shows no base there: described by the base before
inline bool lacks_base(const ReadSet& s, const Fragment* f, int n, int64_t p, uint32_t& code) {
    for (int i = 0; i < n; ++i)
        for (const Read* r : {f[i].a, f[i].b}) {
            if (!r || p < r->start || p >= r->end) continue;
            for (uint32_t k = r->gap[0]; k < r->gap[1]; ++k) {
                const Gap& g = s.gaps[k];
                const int64_t from = g.position();
                if (from > p) break;
                if ((g.key() & 1) || p >= g.until()) continue;
                Base x, y;
                if (read_base(s, f[i].a, p, x) || read_base(s, f[i].b, p, y)) return false;  // the mates disagree
                code = describe_base(s, *r, std::max(0, g.query - 1));
                return true;
            }
        }
    return false;
}
// A molecule in outline: span(from, to) for every stretch of [lo, hi) that its reads cover, then differs(p) once for
// every position at which one of them is not the reference.
struct Outline {
    std::vector<std::pair<int64_t, int64_t>> covered, lost;
    std::vector<int64_t> at;
    template <class S, class D>
    void operator()(const ReadSet& s, const Fragment* f, int n, int64_t lo, int64_t hi, S&& span, D&& differs) {
        covered.clear();
        for (int i = 0; i < n; ++i)
            for (const Read* r : {f[i].a, f[i].b})
                if (r && r->start < hi && r->end > lo)
                    for (uint32_t k = r->block[0]; k < r->block[1]; ++k) {
                        const int64_t from = std::max(lo, r->start + s.blocks[k].ref),
                                      to = std::min(hi, r->start + s.blocks[k].ref + s.blocks[k].length);
                        if (from < to) covered.emplace_back(from, to);
                    }
        if (covered.size() > 1) std::sort(covered.begin(), covered.end());
        for (size_t i = 0; i < covered.size();) {
            int64_t to = covered[i].second;
            size_t j = i + 1;
            for (; j < covered.size() && covered[j].first <= to; ++j) to = std::max(to, covered[j].second);
            span(covered[i].first, to);
            i = j;
        }
        differences(s, f, n, lo, hi, differs);
    }
    // gone(from, to) for every stretch of [lo, hi) that a read spans with a deletion and none of them shows
    template <class G>
    void deletions(const ReadSet& s, const Fragment* f, int n, int64_t lo, int64_t hi, G&& gone) {
        lost.clear();
        for (int i = 0; i < n; ++i)
            for (const Read* r : {f[i].a, f[i].b})
                if (r && r->start < hi && r->end > lo)
                    for (uint32_t k = r->gap[0]; k < r->gap[1]; ++k) {
                        const uint64_t key = s.gaps[k].key();
                        if (key & 1) continue;
                        const int64_t p = static_cast<int64_t>(key >> 16), from = std::max(lo, p),
                                      to = std::min(hi, p + static_cast<int64_t>((key >> 1) & 32767));
                        if (from < to) lost.emplace_back(from, to);
                    }
        if (lost.empty()) return;
        std::sort(lost.begin(), lost.end());
        covered.clear();
        for (int i = 0; i < n; ++i)
            for (const Read* r : {f[i].a, f[i].b})
                if (r && r->start < hi && r->end > lo)
                    for (uint32_t k = r->block[0]; k < r->block[1]; ++k) {
                        const int64_t from = r->start + s.blocks[k].ref, to = from + s.blocks[k].length;
                        if (to > lost.front().first && from < hi) covered.emplace_back(from, to);
                    }
        // Many reads of one molecule cover the same stretch: joined, each is passed once
        std::sort(covered.begin(), covered.end());
        size_t joined = 0;
        for (const auto& c : covered) {
            if (joined && c.first <= covered[joined - 1].second) covered[joined - 1].second = std::max(covered[joined - 1].second, c.second);
            else covered[joined++] = c;
        }
        covered.resize(joined);
        int64_t done = lo;
        size_t from_ = 0;
        for (const auto& x : lost) {
            int64_t at_ = std::max(done, x.first);
            while (from_ < covered.size() && covered[from_].second <= at_) ++from_;
            for (size_t k = from_; k < covered.size(); ++k) {
                const auto& c = covered[k];
                if (c.second <= at_) continue;
                if (c.first >= x.second) break;
                if (c.first > at_) gone(at_, c.first);
                at_ = c.second;
            }
            if (at_ < x.second) gone(at_, x.second);
            done = std::max(done, x.second);
        }
    }
    template <class D>
    void differences(const ReadSet& s, const Fragment* f, int n, int64_t lo, int64_t hi, D&& differs) {
        at.clear();
        for (int i = 0; i < n; ++i)
            for (const Read* r : {f[i].a, f[i].b})
                if (r && r->start < hi && r->end > lo)
                    for (uint32_t k = r->diff[0]; k < r->diff[1]; ++k) {
                        const int64_t p = r->start + s.diffs[k].ref;
                        if (p >= lo && p < hi) at.push_back(p);
                    }
        if (at.size() > 1) {
            std::sort(at.begin(), at.end());
            at.erase(std::unique(at.begin(), at.end()), at.end());
        }
        for (const int64_t p : at) differs(p);
    }
};
using Count = std::array<uint32_t, 5>;  // molecules by allele, and those that lack the base
using Counts = std::vector<Count>;      // per position
inline uint32_t total(const Count& c) {
    return c[0] + c[1] + c[2] + c[3] + c[4];
}
struct Counter {  // counts molecules over [lo, lo + n): the reference by stretches, everything else one by one
    std::vector<int32_t> step, gap;
    Outline outline;
    void begin(size_t n) {
        step.assign(n + 1, 0);
        gap.assign(n + 1, 0);
    }
    void add(const ReadSet& s, const Fragment* f, int n, int64_t lo, int64_t hi, const Reference& ref, Counts& out,
             int sign = 1) {
        outline(
            s, f, n, lo, hi,
            [&](int64_t from, int64_t to) {
                step[static_cast<size_t>(from - lo)] += sign;
                step[static_cast<size_t>(to - lo)] -= sign;
            },
            [&](int64_t p) {
                Base o;
                const int seen = molecule_base(s, f, n, p, false, o) ? o.allele : -1, rb = ref.at(p);
                if (seen == rb || rb < 0) return;
                auto& c = out[static_cast<size_t>(p - lo)];
                c[static_cast<size_t>(rb)] -=
                    static_cast<uint32_t>(sign);  // the stretch counted it as reference; wraps around until end()
                if (seen >= 0) c[static_cast<size_t>(seen)] += static_cast<uint32_t>(sign);
            });
        outline.deletions(s, f, n, lo, hi, [&](int64_t from, int64_t to) {
            gap[static_cast<size_t>(from - lo)] += sign;
            gap[static_cast<size_t>(to - lo)] -= sign;
        });
    }
    struct Shown {
        std::vector<int32_t> other;
        double molecules = 0;
    };  // where something else than the reference is seen; molecules, summed over positions
    void end(int64_t lo, const Reference& ref, Counts& out, Shown* shown = nullptr,
             bool again = false) {  // adds the stretches; again: after more add()
        int32_t depth = 0, without = 0;
        uint64_t all = 0;
        if (shown) shown->other.clear();
        for (size_t i = 0; i + 1 < step.size(); ++i) {
            depth += step[i];
            without += gap[i];
            step[i] = gap[i] = 0;
            if (!depth && !without && !again) continue;  // no molecule covers it
            const int rb = ref.at(lo + static_cast<int64_t>(i));
            if (rb < 0) continue;
            auto& c = out[i];
            c[static_cast<size_t>(rb)] += static_cast<uint32_t>(depth);
            c[4] += static_cast<uint32_t>(without);
            if (!shown) continue;
            const uint32_t d = total(c);
            all += d;
            if (d != c[static_cast<size_t>(rb)] + c[4]) shown->other.push_back(static_cast<int32_t>(i));
        }
        step.back() = gap.back() = 0;
        if (shown) shown->molecules = static_cast<double>(all);
    }
};

// ---------------------------------------------------------------------------------------------------------------- the
// duplicate law
struct DuplicateLaw {
    double c = 1;
    double pairs = 0, expected = 0, observed = 0;  // same-coordinate pairs at heterozygous sites; discordant ones:
                                                   // expected if all were independent, observed
    double same_coordinates = 0,
           coincidences = 0;  // all same-coordinate pairs examined; share of coincidences among them as the other
                              // library, or pairs a little further apart, see it
    double one_library = 0;   // how far the two files look like shares of one library: 0 not at all, 1 fully
    double copies = 1;        // share of same-coordinate pairs taken to be copies of one molecule
};
// how often a molecule shows a given wrong base, from alleles that few molecules of a position show
struct Wrong {
    double seen = 0, all = 0;
    double rate() const { return (seen + 1) / (all + 1e3) / 3; }
    Wrong& operator+=(const Wrong& o) {
        seen += o.seen;
        all += o.all;
        return *this;
    }
};
inline Wrong wrong_bases(const Counts& c, int64_t origin, const Reference& ref) {
    Wrong o;
    for (size_t i = 0; i < c.size(); ++i) {
        const int rb = ref.at(origin + static_cast<int64_t>(i));
        const uint32_t d = total(c[i]);
        if (rb < 0 || !d) continue;
        o.all += d;
        if (c[i][static_cast<size_t>(rb)] < d)
            for (int a = 0; a < 4; ++a)
                if (a != rb && c[i][static_cast<size_t>(a)] < lone_share() * d) o.seen += c[i][static_cast<size_t>(a)];
    }
    return o;
}
struct HetSite {
    int64_t pos;
    int alt;
};
inline std::vector<HetSite> het_sites(
    const Counts& c, int64_t origin, const Reference& ref, int64_t lo, int64_t hi,
    double error) {  // the normal shows two alleles, both its own, and next to nothing else
    std::vector<HetSite> h;
    for (int64_t p = lo; p < hi; ++p) {
        const auto& x = c[static_cast<size_t>(p - origin)];
        const int rb = ref.at(p);
        const uint32_t d = total(x);
        if (rb < 0) continue;
        const uint32_t reference = x[static_cast<size_t>(rb)];
        int a = rb ? 0 : 1;
        for (int k = 0; k < 4; ++k)
            if (k != rb && x[static_cast<size_t>(k)] > x[static_cast<size_t>(a)]) a = k;
        if (looks_inherited(x[static_cast<size_t>(a)], d, error) && looks_inherited(reference, d, error) &&
            (x[static_cast<size_t>(a)] + reference) * 20u >= d * 19u)
            h.push_back({p, a});
    }
    return h;
}
constexpr int kDensityBins = 96;
inline int density_bin(double x) {
    return std::clamp(static_cast<int>(std::lround(4 * std::log2(std::max(1e-6, x)) + 48)), 0, kDensityBins - 1);
}
inline double bin_density(int b) {
    return std::exp2((b - 48) / 4.0);
}
struct PairCounts {  // pairs of fragments of one library with identical ends, or with ends shifted by one base
    std::array<double, kDensityBins> expected{}, discordant{}, all{};
    double pairs = 0, coincident = 0, further = 0;  // further: pairs whose ends are shifted by two to four bases
    double alike[2] = {0, 0},
           comparable[2] = {0, 0};  // mismatches of a fragment that all others with the same coordinates repeat, beyond
                                    // chance, of how many: [0] in this library, [1] in the other
    PairCounts& operator+=(const PairCounts& o) {
        for (size_t b = 0; b < kDensityBins; ++b) {
            expected[b] += o.expected[b];
            discordant[b] += o.discordant[b];
            all[b] += o.all[b];
        }
        pairs += o.pairs;
        coincident += o.coincident;
        further += o.further;
        for (int i = 0; i < 2; ++i) {
            alike[i] += o.alike[i];
            comparable[i] += o.comparable[i];
        }
        return *this;
    }
};
enum Ends {
    kSameEnds,
    kShiftedEnds,
    kEnds
};  // of two fragments: identical; shifted by one base at one end or at both, as when a copy was trimmed or filled in
    // differently
struct Family {  // fragments [first, last) with identical ends, and what they show at heterozygous sites, [from, to)
    uint64_t left, right;
    size_t first, last;
    double density;
    int library;
    size_t from = 0, to = 0;
    double size() const { return static_cast<double>(last - first); }
};
inline std::vector<Family> families_of(const std::vector<Fragment>& f, int library) {
    std::vector<Family> g;
    for (size_t i = 0; i < f.size();) {
        size_t j = i + 1;
        while (j < f.size() && f[j].family == f[i].family) ++j;
        g.push_back({f[i].left, f[i].right, i, j, f[i].density, library});
        i = j;
    }
    return g;
}
constexpr uint64_t kFurther = 4;
template <class T>
int shift(const T& a, const T& b) {  // of the ends, in bases; -1: more than kFurther, or not comparable
    if (!a.left || !b.left) return -1;
    const uint64_t l = a.left > b.left ? a.left - b.left : b.left - a.left,
                   r = a.right > b.right ? a.right - b.right : b.right - a.right, m = std::max(l, r);
    return ((l | r) & 1) || m > 2 * kFurther ? -1 : static_cast<int>(m / 2);
}
template <class T>
bool by_ends(const T& a, const T& b) {
    return a.left != b.left ? a.left < b.left : a.right < b.right;
}
// pairs of fragments at heterozygous sites: copies of one molecule agree, two molecules disagree half of the time
inline void count_pairs(const ReadSet& s, const std::vector<Fragment>& f, const std::vector<HetSite>& het,
                        const Reference& ref, PairCounts* out) {
    struct Seen {
        size_t site;
        double reference, alternative;
    };
    struct Pair {
        int ends;
        size_t site;
        int bin;
        double discordant, all;
    };
    std::vector<Seen> seen;
    std::vector<Pair> pairs;
    std::vector<std::array<double, 2>> depth(het.size(), {0, 0}), now(het.size(), {0, 0});
    std::vector<size_t> touched;
    std::vector<Family> family = families_of(f, 0);
    for (Family& g : family) {
        touched.clear();
        for (size_t q = g.first; q < g.last; ++q) {
            auto it = std::lower_bound(het.begin(), het.end(), f[q].start(),
                                       [](const HetSite& h, int64_t p) { return h.pos < p; });
            for (; it != het.end() && it->pos < f[q].end(); ++it) {
                Base o;
                if (fragment_base(s, f[q].a, f[q].b, it->pos, false, o) != 1 || o.quality < 20) continue;
                const int w = o.allele == ref.at(it->pos) ? 0 : o.allele == it->alt ? 1 : -1;
                if (w < 0) continue;
                const size_t h = static_cast<size_t>(it - het.begin());
                if (now[h][0] + now[h][1] == 0) touched.push_back(h);
                ++now[h][static_cast<size_t>(w)];
            }
        }
        std::sort(touched.begin(), touched.end());
        g.from = seen.size();
        for (size_t h : touched) {
            const double r = now[h][0], a = now[h][1], m = r + a;
            depth[h][0] += r;
            depth[h][1] += a;
            if (m > 1) pairs.push_back({kSameEnds, h, density_bin(g.density), r * a, m * (m - 1) / 2});
            seen.push_back({h, r, a});
            now[h] = {0, 0};
        }
        g.to = seen.size();
    }
    std::sort(family.begin(), family.end(), by_ends<Family>);
    {
        std::vector<std::pair<size_t, size_t>> lruns;
        for (size_t i = 0, j; i < family.size(); i = j) {
            for (j = i + 1; j < family.size() && family[j].left == family[i].left; ++j) {}
            if (family[i].left) lruns.emplace_back(i, j);
        }
        for (size_t r0 = 0; r0 < lruns.size(); ++r0) {
            const auto [s0_r, e0_r] = lruns[r0];
            for (size_t x = s0_r; x < e0_r; ++x) {
                const uint64_t r_lo = family[x].right > 2 ? family[x].right - 2 : 0, r_hi = family[x].right + 2;
                const auto visit_y = [&](size_t y) {
                    if (shift(family[x], family[y]) != 1) return;
                    for (size_t a = family[x].from, b = family[y].from; a < family[x].to && b < family[y].to;) {
                        const Seen &p = seen[a], &q = seen[b];
                        if (p.site == q.site)
                            pairs.push_back({kShiftedEnds, p.site, density_bin(family[x].density),
                                             p.reference * q.alternative + p.alternative * q.reference,
                                             (p.reference + p.alternative) * (q.reference + q.alternative)});
                        a += p.site <= q.site;
                        b += q.site <= p.site;
                    }
                };
                for (size_t y = x + 1; y < e0_r && family[y].right <= r_hi; ++y) visit_y(y);
                for (size_t r1 = r0 + 1; r1 < lruns.size() && family[lruns[r1].first].left - family[x].left <= 2; ++r1) {
                    if ((family[lruns[r1].first].left ^ family[x].left) & 1) continue;
                    const auto b_beg = family.begin() + static_cast<ptrdiff_t>(lruns[r1].first);
                    const auto b_end = family.begin() + static_cast<ptrdiff_t>(lruns[r1].second);
                    auto it = std::lower_bound(b_beg, b_end, r_lo, [](const Family& g, uint64_t rv) { return g.right < rv; });
                    for (; it != b_end && it->right <= r_hi; ++it) visit_y(static_cast<size_t>(it - family.begin()));
                }
            }
        }
    }
    for (const auto& p : pairs) {
        const double m = depth[p.site][0] + depth[p.site][1];
        if (m < 2) continue;
        const double x = depth[p.site][1] / m;
        PairCounts& o = out[p.ends];
        o.expected[static_cast<size_t>(p.bin)] +=
            2 * x * (1 - x) * m / (m - 1) * p.all;  // two molecules drawn at random
        o.discordant[static_cast<size_t>(p.bin)] += p.discordant;
        o.pairs += p.all;
    }
}
// pairs of fragments with shifted ends in each library, and how many of them coincidence explains: as many as such
// pairs across the libraries, or as slightly larger shifts suggest
inline void count_shifted(const std::vector<Fragment>* f, PairCounts (*out)[kEnds]) {
    std::vector<Family> family = families_of(f[0], 0), more = families_of(f[1], 1);
    family.insert(family.end(), more.begin(), more.end());
    std::sort(family.begin(), family.end(), [](const Family& a, const Family& b) {
        return by_ends(a, b) || (!by_ends(b, a) && a.library < b.library);
    });
    {
        std::vector<std::pair<size_t, size_t>> lruns;
        for (size_t i = 0, j; i < family.size(); i = j) {
            for (j = i + 1; j < family.size() && family[j].left == family[i].left; ++j) {}
            if (family[i].left) lruns.emplace_back(i, j);
        }
        for (size_t r0 = 0; r0 < lruns.size(); ++r0) {
            const auto [s0_r, e0_r] = lruns[r0];
            for (size_t x = s0_r; x < e0_r; ++x) {
                const Family& a = family[x];
                const uint64_t r_lo = a.right > 2 * kFurther ? a.right - 2 * kFurther : 0, r_hi = a.right + 2 * kFurther;
                const auto visit_y = [&](size_t y) {
                    const Family& b = family[y];
                    const int d = shift(a, b);
                    if (d < 1) return;
                    const double n = a.size() * b.size();
                    if (a.library != b.library) {
                        if (d == 1)
                            for (const Family* g : {&a, &b})
                                out[g->library][kShiftedEnds].coincident += n * g->density / (2 * (g == &a ? b : a).density);
                    } else if (d == 1)
                        out[a.library][kShiftedEnds].all[static_cast<size_t>(density_bin(a.density))] += n;
                    else
                        for (int e = 0; e < kEnds; ++e) out[a.library][e].further += n;
                };
                for (size_t y = x + 1; y < e0_r && family[y].right <= r_hi; ++y) visit_y(y);
                for (size_t r1 = r0 + 1; r1 < lruns.size() && family[lruns[r1].first].left - a.left <= 2 * kFurther; ++r1) {
                    if ((family[lruns[r1].first].left ^ a.left) & 1) continue;
                    const auto b_beg = family.begin() + static_cast<ptrdiff_t>(lruns[r1].first);
                    const auto b_end = family.begin() + static_cast<ptrdiff_t>(lruns[r1].second);
                    auto it = std::lower_bound(b_beg, b_end, r_lo, [](const Family& g, uint64_t rv) { return g.right < rv; });
                    for (; it != b_end && it->right <= r_hi; ++it) visit_y(static_cast<size_t>(it - family.begin()));
                }
            }
        }
    }
}
// Same-coordinate pairs of each library, and how many of them coincidence explains. Molecules of different libraries
// meet by coincidence only, so the other library counts coincidences, unless the two files are shares of one library:
// copies then sit in both, and repeat each other's mismatches across the files as they do within one.
inline void compare_libraries(const ReadSet* s, const std::vector<Fragment>* f, const Counts* c, const Reference& ref,
                              int64_t lo, int64_t hi, PairCounts (*out)[kEnds]) {
    struct Mismatch {
        int64_t at;  // position * 4 + allele
        int library;
        bool clear;  // base quality 30 or more
    };
    std::vector<Mismatch> seen;
    Outline outline;
    size_t i[2] = {0, 0}, j[2];
    while (i[0] < f[0].size() || i[1] < f[1].size()) {
        const bool first = i[1] >= f[1].size() || (i[0] < f[0].size() && f[0][i[0]].family < f[1][i[1]].family);
        const uint64_t family = first ? f[0][i[0]].family : f[1][i[1]].family;
        double size[2], density[2] = {0, 0};
        for (int w = 0; w < 2; ++w) {
            j[w] = i[w];
            while (j[w] < f[w].size() && f[w][j[w]].family == family) ++j[w];
            size[w] = static_cast<double>(j[w] - i[w]);
            if (size[w] > 0) density[w] = f[w][i[w]].density;
            if (size[w] > 1)
                out[w][kSameEnds].all[static_cast<size_t>(density_bin(density[w]))] += size[w] * (size[w] - 1) / 2;
        }
        if (size[0] > 0 && size[1] > 0)
            for (int w = 0; w < 2; ++w)
                out[w][kSameEnds].coincident += size[0] * size[1] * density[w] / (2 * density[1 - w]);
        if (size[0] + size[1] > 1) {
            seen.clear();
            for (int w = 0; w < 2; ++w)
                for (size_t q = i[w]; q < j[w]; ++q) {
                    outline.differences(s[w], &f[w][q], 1, lo, hi, [&](int64_t p) {
                        Base b;
                        if (ref.at(p) >= 0 && fragment_base(s[w], f[w][q].a, f[w][q].b, p, false, b) > 0 &&
                            b.allele != ref.at(p))
                            seen.push_back({p * 4 + b.allele, w, b.quality >= 30});
                    });
                }
            std::sort(seen.begin(), seen.end(), [](const Mismatch& a, const Mismatch& b) { return a.at < b.at; });
            for (size_t a = 0; a < seen.size();) {
                double k[2] = {0, 0}, clear[2] = {0, 0}, chance[2];
                size_t b = a;
                for (; b < seen.size() && seen[b].at == seen[a].at; ++b) {
                    ++k[seen[b].library];
                    clear[seen[b].library] += seen[b].clear;
                }
                const size_t p = static_cast<size_t>(seen[a].at / 4 - lo), allele = static_cast<size_t>(seen[a].at & 3);
                a = b;
                bool known = true;
                for (int w = 0; w < 2; ++w) {  // how often fragments at other coordinates show the allele
                    const double rest = total(c[w][p]) - size[w];
                    known = known && rest >= 5;
                    chance[w] = std::clamp((c[w][p][allele] - k[w]) / std::max(1.0, rest), 0.0, 1.0);
                }
                if (!known) continue;
                for (int w = 0; w < 2; ++w)
                    for (int other = 0; other < 2; ++other) {
                        const int v = other ? 1 - w : w;
                        const double partners = size[v] - !other;
                        if (clear[w] <= 0 || partners <= 0) continue;
                        const double by_chance = std::pow(chance[v], partners);
                        out[w][kSameEnds].alike[other] +=
                            clear[w] *
                            ((k[v] - !other >= partners) -
                             by_chance);  // copies repeat it without exception; places where reads often err do not
                        out[w][kSameEnds].comparable[other] += clear[w] * (1 - by_chance);
                    }
            }
        }
        i[0] = j[0];
        i[1] = j[1];
    }
}
// How far the two files are shares of one library: copies then repeat a mismatch across the files as often as within
// one.
inline double one_library(const PairCounts& t, const PairCounts& n) {
    const double repeats = std::max(0.0, t.alike[0] + n.alike[0]), across = std::max(0.0, t.alike[1] + n.alike[1]);
    const double here = repeats / std::max(1.0, t.comparable[0] + n.comparable[0]),
                 there = across / std::max(1.0, t.comparable[1] + n.comparable[1]);
    return here > 0
               ? repeats / (repeats + 10) * std::min(1.0, there / here)
               : 0.0;  // without repeats inside a library there are no copies to share; ten of them settle it half way
}
// Discordant pairs ~ Poisson(expected * c x / (1 + c x)) at density x, with a broad prior on log c centred where the
// share of coincidences is put by the other library or by pairs a little further apart, whichever sees more: the first
// sees none in shares of one library, the second few where primers fix the ends.
inline DuplicateLaw fit_duplicate_law(const PairCounts& n, double shared, int ends) {
    DuplicateLaw d;
    d.pairs = n.pairs;
    for (size_t b = 0; b < kDensityBins; ++b) {
        d.expected += n.expected[b];
        d.observed += n.discordant[b];
        d.same_coordinates += n.all[b];
    }
    d.one_library = shared;
    const double cells =
        2 * kFurther * (kFurther + 1) -
        4;  // different shifts among the pairs further apart: 2 x 4 x 5 - 4 = 36; four of one base; half a one of none
    const double chance =
        std::max((1 - d.one_library) * n.coincident, n.further / cells * (ends == kSameEnds ? .5 : 4.0));
    d.coincidences = (std::min(chance, d.same_coordinates) + .5) / (d.same_coordinates + 1);
    const auto share = [&](double lc) {  // of coincidences among the same-coordinate pairs
        double s = 0;
        for (int b = 0; b < kDensityBins; ++b) {
            const double x = std::exp(lc) * bin_density(b);
            s += n.all[static_cast<size_t>(b)] * x / (1 + x);
        }
        return s / std::max(1.0, d.same_coordinates);
    };
    double lo = std::log(1e-8), hi = std::log(1e8);
    if (d.same_coordinates > 0)
        for (int i = 0; i < 60; ++i) (share(.5 * (lo + hi)) < d.coincidences ? lo : hi) = .5 * (lo + hi);
    const double centre = .5 * (lo + hi);
    const double l = golden_max(
        [&](double lc) {
            double q = .5 * (lc - centre) - std::log1p(std::exp(lc - centre));
            for (int b = 0; b < kDensityBins; ++b) {
                const double e = n.expected[static_cast<size_t>(b)];
                if (e <= 0) continue;
                const double x = std::exp(lc) * bin_density(b), p = x / (1 + x);
                q += n.discordant[static_cast<size_t>(b)] * std::log(p) - e * p;
            }
            return q;
        },
        std::log(1e-8), std::log(1e8), 60);
    d.c = std::exp(l);
    d.copies = 1 - share(l);
    return d;
}

// ---------------------------------------------------------------------------------------------------------------- what
// surrounds a site
constexpr int64_t kStretch = 1024;  // what surrounds a site is worked out by the kilobase, where it is asked for
// repeat class 0-3 of the positions [lo, hi) of the reference: homopolymers from 5, 7 and 12 bases, tandem repeats of
// 2-6 bases from 8, 12 and 18 bases; one base of margin
inline void repeat_classes(const Reference& reference, int64_t lo, int64_t hi, uint8_t* out) {
    constexpr int64_t kFarEnough = 64;  // a repeat that reaches so far is of the highest class, however long it is
    const int64_t from = std::max<int64_t>(0, lo - kFarEnough),
                  n = std::min(static_cast<int64_t>(reference.code.size()), hi + kFarEnough) - from;
    std::array<uint8_t, kStretch + 2 * kFarEnough> t{};
    const auto raise = [&](int64_t a, int64_t b, int v) {
        for (int64_t i = a; i < b; ++i)
            t[static_cast<size_t>(i)] = static_cast<uint8_t>(std::max<int>(t[static_cast<size_t>(i)], v));
    };
    const char* s = reference.text.data() + from;
    periodic_intervals(s, n, 1, 5, [&](int64_t a, int64_t b) {
        if (s[a] != 'N') raise(a, b, b - a >= 12 ? 3 : b - a >= 7 ? 2 : 1);
    });
    for (int k = 2; k <= 6; ++k) {
        periodic_intervals(s, n, k, std::max(3 * k, 8), [&](int64_t a, int64_t b) {
            raise(a, b, b - a >= 18 ? 3 : b - a >= 12 ? 2 : 1);
        });
    }
    for (int64_t i = lo - from; i < hi - from; ++i) {
        const auto at = [&](int64_t x) {
            return t[static_cast<size_t>(std::clamp<int64_t>(x, 0, n - 1))];
        };
        *out++ = std::max({at(i - 1), at(i), at(i + 1)});
    }
}
inline int copy_reach() {
    return std::min(1200, static_cast<int>(600));
}  // bases on either side taken from the reads that carry the allele; distance searched for a copy
// does the sequence with the alternative base already exist nearby, on either strand (hairpins, template switches,
// paralogous copies)? 1: 11 bases of it, 2: 16 bases
inline int copy_mark(
    const int8_t* window, int64_t n,
    const int8_t* haplotype) {  // base codes; the haplotype has kHaplotype bases on either side of the site
    int best = 0;
    for (const int k : {11, 16}) {
        std::array<uint64_t, 4096> table{};  // the window's words, open addressing; 0 empty
        const auto find = [&](uint64_t word) -> uint64_t& {
            size_t i = static_cast<size_t>(mix(word + 1)) & 4095;
            while (table[i] && table[i] != word + 1) i = (i + 1) & 4095;
            return table[i];
        };
        const uint64_t all = (static_cast<uint64_t>(1) << (2 * k)) - 1;
        uint64_t word = 0;
        int length = 0;
        for (int64_t i = 0; i < n; ++i) {
            length = window[i] < 0 ? 0 : length + 1;
            word = (word << 2 | static_cast<uint64_t>(window[i] & 3)) & all;
            if (length >= k) find(word) = word + 1;
        }
        bool hit = false;
        for (int a = kHaplotype - k + 1; a <= kHaplotype && !hit; ++a) {
            uint64_t forward = 0, reverse = 0;
            bool known = true;
            for (int i = 0; i < k; ++i) {
                const int8_t b = haplotype[a + i];
                known = known && b >= 0;
                forward = forward << 2 | static_cast<uint64_t>(b & 3);
                reverse |= static_cast<uint64_t>(3 - (b & 3)) << (2 * i);
            }
            hit = known && (find(forward) || find(reverse));
        }
        if (!hit) break;
        best = k == 11 ? 1 : 2;
    }
    return best;
}
// smallest count that independent mistakes, lambda expected, reach less than once in so many trials
inline uint32_t chance_limit(double lambda, double trials, uint32_t depth) {
    if (lambda <= 700.0) {
        double q = std::exp(-lambda), cdf = q;
        uint32_t j = 0;
        while ((1 - cdf) * trials >= 1 && j < depth + 2) {
            ++j;
            q *= lambda / j;
            cdf += q;
        }
        return std::max<uint32_t>(2, j + 1);
    }
    if (trials <= 1.0) return 2;
    const double target = 1.0 / trials, log_lam = std::log(lambda);
    const auto sf_ge = [&](uint32_t k) -> double {
        if (static_cast<double>(k) <= lambda) return 0.5;
        const double lp = static_cast<double>(k) * log_lam - lambda - std::lgamma(static_cast<double>(k) + 1.0);
        double term = std::exp(lp);
        if (term == 0.0) return 0.0;
        double s = term;
        uint32_t r = k;
        while (s < target) {
            ++r;
            term *= lambda / static_cast<double>(r);
            s += term;
            if (term <= s * 1e-15) break;
        }
        return s;
    };
    const uint64_t hi_est = static_cast<uint64_t>(lambda + 40.0 * std::sqrt(lambda) + 200.0);
    uint32_t lo = std::max<uint32_t>(2, static_cast<uint32_t>(lambda) + 1);
    uint32_t hi = static_cast<uint32_t>(std::min<uint64_t>(static_cast<uint64_t>(depth) + 3, hi_est));
    if (hi <= lo) return lo;
    if (sf_ge(hi) >= target) return depth + 3;
    while (lo < hi) {
        const uint32_t mid = lo + (hi - lo) / 2;
        if (sf_ge(mid) < target) hi = mid;
        else lo = mid + 1;
    }
    return lo;
}

// ----------------------------------------------------------------------------------------------------------------
// tallies of one thread
struct CodeTable {                                           // molecules by covariate code
    // Adjacent base qualities and bases; most rows never need a carry.
    struct Matches {
        std::array<uint8_t, 8 * 4> digit{};
        using Extra = std::array<uint32_t, 8 * 4>;
        std::unique_ptr<Extra> carry;
        void add(size_t q, size_t base) {
            const size_t i = 4 * q + base;
            if (++digit[i]) return;
            if (!carry) carry = std::make_unique<Extra>();
            (*carry)[i] += 256;
        }
        std::array<uint32_t, 4> operator[](size_t q) const {
            std::array<uint32_t, 4> result;
            for (size_t b = 0; b < 4; ++b) {
                const size_t i = 4 * q + b;
                result[b] = digit[i] + (carry ? (*carry)[i] : 0);
            }
            return result;
        }
    };
    // The subscript omits quality. Split its remaining address bits in
    // half and allocate a leaf only when it acquires an actual count.
    static constexpr unsigned digits = kCodeBits - 3, low = digits / 2;
    static constexpr size_t width = size_t{1} << low;
    using Page = std::array<int32_t, width>;
    std::array<std::unique_ptr<Page>, size_t{1} << (digits - low)> slot{};
    void release_index() {
        for (auto& p : slot) p.reset();
    }
    std::vector<uint32_t> code;                     // without the base quality
    std::deque<Matches> matches;                    // addresses stay valid
    std::unordered_map<uint32_t, uint64_t> errors;  // code * 12 + substitution
    Matches& at(uint32_t c) {
        const uint32_t key = c >> 3;
        auto& page = slot[key >> low];
        if (!page) {
            page = std::make_unique<Page>();
            page->fill(-1);
        }
        int32_t& i = (*page)[key & (width - 1)];
        if (i < 0) {
            i = static_cast<int32_t>(code.size());
            code.push_back(c >> 3);
            matches.push_back({});
        }
        return matches[static_cast<size_t>(i)];
    }
};
constexpr size_t kPlain =
    2 * 4 * 256 * 8;  // [second read][reference base in reading direction][two bases on either side][base quality]
struct Totals {       // integers: the order of addition does not matter
    CodeTable codes[2];
    std::vector<uint64_t> bases[2], errors[2], plain[2], depth, cell, copy;
    std::vector<double> chunk_k2_rates;
    uint64_t matching[2][2] = {{0, 0},
                               {0, 0}};  // all bases that match the reference: [library][at an A or T, at a C or G]
    uint64_t callable = 0, molecules[2] = {0, 0}, joined[2] = {0, 0},
             bases_over[2] = {0, 0};  // joined: copies recognised by an allele they share; bases_over: positions from
                                      // end to end, summed over molecules
    uint64_t covered[2] = {0, 0},
             shared[2][kDistances] = {};  // positions that molecules cover, and those for which the same molecule
                                          // covers the one so many bases further on
    Totals() : depth(kDepthBins * kDepthBins, 0), cell(kLocusCells, 0), copy(12, 0) {
        for (int w = 0; w < 2; ++w) {
            bases[w].assign(24 * kContexts * 8, 0);
            errors[w].assign(24 * kContexts * 8, 0);
            plain[w].assign(kPlain, 0);
        }
    }
};
inline size_t context_cell(bool second, bool rev, int r, int a, int c, int quality) {
    return (static_cast<size_t>(second * 12 + (rev ? substitution(3 - r, 3 - a) : substitution(r, a))) * kContexts +
            static_cast<size_t>(c)) *
               8 +
           static_cast<size_t>(quality);
}
// While other tasks are being read, store the complete integer record in
// the same variable-length alphabet as the molecule groups. Only the
// collector can write it, and the rank assignment reads it just once.
struct SiteJournal {
    GroupBytes stream;
    size_t records = 0;

    template<class Record, class Visit>
    static void fields(Record& s, Visit visit) {
        visit(s.chrom); visit(s.pos); visit(s.place); visit(s.part);
        visit(s.ref); visit(s.alt); visit(s.other); visit(s.cls); visit(s.group); visit(s.cell); visit(s.copy);
        for (int i = 0; i != 2; ++i) {
            visit(s.ctx[i]); visit(s.k[i]); visit(s.r[i]); visit(s.o[i]); visit(s.credible[i]);
            for (auto& off : s.at[i]) visit(off);
            visit(s.event[i]);
        }
        visit(s.fwd); visit(s.rev); visit(s.f1r2); visit(s.f2r1);
    }

    void seal(std::vector<Site>& sites) {
        records += sites.size();
        for (const Site& s : sites)
            fields(s, [&](auto value) { append_number(stream, static_cast<uint32_t>(value)); });
        std::vector<Site>().swap(sites);
        stream.shrink_to_fit();
    }

    void open(std::vector<Site>& sites) {
        size_t pos = 0;
        sites.resize(records);
        // The input is our own just-written stream, never a user file.
        for (Site& s : sites) fields(s, [&](auto& value) {
            uint32_t b = stream[pos++], x = b & 127u;
            for (int shift = 7; b >= 128; shift += 7) {
                b = stream[pos++];
                x |= (b & 127u) << shift;
            }
            value = static_cast<std::remove_reference_t<decltype(value)>>(x);
        });
        GroupBytes().swap(stream);
        records = 0;
    }
};

struct WholeSum {  // in whole numbers of 2^-32, so that the order of addition does not matter
    int64_t whole = 0, parts = 0;
    void add(double x) {
        const double w = std::floor(x);
        whole += static_cast<int64_t>(w);
        parts += std::llrint((x - w) * 4294967296.);
    }
    void add(const WholeSum& o) { whole += o.whole, parts += o.parts; }
    double value() const { return static_cast<double>(whole) + static_cast<double>(parts) / 4294967296.; }
};
struct WindowEvidence {
    SiteJournal journal;
    std::vector<Site> sites;
    GroupBytes groups;
    std::map<int64_t, uint32_t> place;  // callable positions by stretch of the genome
    std::vector<Probe> probe;
    WholeSum het_excess[2][kAxes][2];
};
constexpr size_t kWindowBases = 2000000;  // bases of one library held at a time
constexpr int64_t kIndexCell = 16384,
                  kShortest = 500;    // cell of the alignment index; no window is cut shorter than kShortest
inline double trials() {
    return 100000;
}  // chance may make one shared event in so many positions

// ----------------------------------------------------------------------------------------------------------------
// evidence of one window
class Window {
  public:
    Window(const Interval& region, const Reference& reference, ReadSet* library, const double (*duplicates)[kEnds],
           const uint64_t* molecules_per_sample, const Evidence& libraries, int64_t sampling, Totals& totals,
           WindowEvidence& evidence)
        : iv(region),
          ref(reference),
          sets(library),
          law(duplicates),
          every(molecules_per_sample),
          needed(libraries.need),
          believed(libraries.believed),
          believed_rate(libraries.believed_rate),
          error(libraries.error),
          stride(sampling),
          has_normal(libraries.has_normal),
          tot(totals),
          out(evidence),
          s0(std::max(ref.start, iv.start - kReach)),
          e0(std::min(ref.end(), iv.end + kReach)),
          wide(static_cast<size_t>(e0 - s0)),
          length(static_cast<size_t>(iv.end - iv.start)) {
        for (int w = 0; w < 2; ++w) mol[w] = molecules_of(sets[w], law[w][kSameEnds]);
    }
    void examine() {
        count();
        classify();
        contexts();
        tally();
        het_unevenness();
        candidates();
        lone_errors();
        for (auto& list : miss) std::vector<Miss>().swap(list);
        probe();
        collect();
    }

  private:
    const Interval& iv;
    const Reference& ref;
    ReadSet* sets;
    const double (*law)[kEnds];  // the constant c of the duplicate law, by library, for identical and for shifted ends
    static constexpr int64_t kDrawn = 64;
    const uint64_t* every;  // matching bases are tallied in one piece of kDrawn bases of the genome in so many, by
                            // library: short ones, for many of them tell the rates better than a few long ones
    const std::array<std::array<uint8_t, kDepthBins>, 2>& needed;  // see Evidence
    const std::array<int, 2>& believed;
    const std::array<double, 2>& believed_rate;
    const std::array<double, 2>& error;
    mutable std::unordered_map<uint32_t, uint32_t> high_need_cache_[2];
    const int64_t stride;
    const bool has_normal;
    Totals& tot;
    WindowEvidence& out;
    const int64_t s0, e0;
    const size_t wide, length;
    Molecules mol[2];
    Counts counts[2];
    using Credible = std::array<uint32_t, 4>;
    std::vector<Credible> good[2];
    Counter::Shown shown[2];
    std::vector<int32_t> gap_cover;  // reads with a gap within 10 bases
    std::vector<int8_t> germline;    // alternative allele the normal carries, -1 none
    std::vector<uint8_t> shared;     // [position][allele]: more molecules than independent mistakes explain
    std::vector<uint8_t> repeat, flag, repeat_known,
        context_known;                   // flag: next to a run of another base; *_known: by stretch
    std::vector<int16_t> plain_context;  // [position][reverse]
    struct RunContext {
        int8_t allele;
        int16_t context[2];
    };  // a base whose run lies next to the position, and the context it makes on either strand
    std::vector<RunContext> run_context;  // two per position with flag 1
    std::vector<int32_t> run_at;
    std::vector<int32_t> poorly_mapped;
    bool any_poor = false;
    Counter counter;
    Outline outline;
    std::vector<uint32_t> code_of[2];                   // covariate codes of the two mates at hand
    std::vector<std::pair<int64_t, int64_t>> drawn[2];  // stretches where matching bases are tallied, by library
    struct Miss {
        int32_t at;
        uint8_t allele;
        uint32_t code;
    };
    std::vector<Miss> miss[2];
    std::vector<HetSite> hets;
    using Levels = std::array<uint32_t, kAxes * kMaxLevels * 2>;
    std::vector<Levels> het_levels[2];
    struct Draft {
        Site site;
        std::vector<uint32_t> alt[2], ref[2];
        std::vector<std::array<uint32_t, 4>> vote;
    };
    std::vector<Draft> draft;
    std::vector<uint8_t> chosen;  // candidate alleles of a position, a bit each
    std::vector<int64_t> probes;  // positions drawn whatever they show

    size_t at(int64_t p) const { return static_cast<size_t>(p - s0); }
    size_t in(int64_t p) const { return static_cast<size_t>(p - iv.start); }
    template <class F>
    void each_molecule(int w, F&& fn) const {
        for (size_t m = 0; m < mol[w].size(); ++m)
            fn(&mol[w].fragments[static_cast<size_t>(mol[w].first[m])], mol[w].first[m + 1] - mol[w].first[m]);
    }

    void count() {
        gap_cover.assign(wide + 1, 0);
        for (int w = 0; w < 2; ++w) {
            counts[w].assign(wide, Count{});
            counter.begin(wide);
            each_molecule(w, [&](const Fragment* f, int n) { counter.add(sets[w], f, n, s0, e0, ref, counts[w]); });
            counter.end(s0, ref, counts[w], &shown[w]);
            const auto add_gap = [&](const Gap& g) {
                const int64_t a = std::clamp<int64_t>(g.position() - gap_reach(), s0, e0),
                              b = std::clamp<int64_t>(g.until() + gap_reach(), s0, e0);
                if (b > a) {
                    ++gap_cover[at(a)];
                    --gap_cover[at(b)];
                }
            };
            for (const Read& r : sets[w].reads)
                for (uint32_t k = r.gap[0]; k < r.gap[1]; ++k) add_gap(sets[w].gaps[k]);
        }
        for (size_t i = 1; i <= wide; ++i) gap_cover[i] += gap_cover[i - 1];
    }

    // mismatches and gaps of each read: germline ones are none, those on more molecules than chance allows are shared
    // events, the rest are the read's own
    void classify() {
        germline.assign(wide, -1);
        shared.assign(wide * 4, 0);
        const int gl = has_normal ? 1 : 0;
        for (const int32_t i : shown[gl].other) {
            const auto& c = counts[gl][static_cast<size_t>(i)];
            const uint32_t d = total(c);
            const int rb = ref.at(s0 + i);
            int8_t& g = germline[static_cast<size_t>(i)];
            for (int a = 0; a < 4; ++a)
                if (a != rb && looks_inherited(c[static_cast<size_t>(a)], d, error[gl]) &&
                    (g < 0 || c[static_cast<size_t>(a)] > c[static_cast<size_t>(g)]))
                    g = static_cast<int8_t>(a);
        }
        find_marks();
        join_copies();
        for (int w = 0; w < 2; ++w) {
            double wrong = 1;
            const double all = 1 + shown[w].molecules;
            const auto mismatches = [&](auto&& fn) {
                for (const int32_t i : shown[w].other)
                    fn(s0 + i, ref.at(s0 + i), counts[w][static_cast<size_t>(i)],
                       total(counts[w][static_cast<size_t>(i)]));
            };
            mismatches([&](int64_t p, int rb, const Count& c, uint32_t d) {
                for (int a = 0; a < 4; ++a)
                    if (a != rb && germline[at(p)] != a && c[static_cast<size_t>(a)] < lone_share() * d)
                        wrong += c[static_cast<size_t>(a)];
            });
            const double e = wrong / all / 3;
            std::unordered_map<uint32_t, uint32_t> limit;
            mismatches([&](int64_t p, int rb, const Count& c, uint32_t d) {
                if (c[static_cast<size_t>(rb)] + 2 > d) return;
                for (int a = 0; a < 4; ++a)
                    if (a != rb && c[static_cast<size_t>(a)] >= 2) {
                        auto it = limit.find(d);
                        if (it == limit.end()) it = limit.emplace(d, chance_limit(d * e, 3 * trials(), d)).first;
                        if (c[static_cast<size_t>(a)] >= it->second) shared[at(p) * 4 + static_cast<size_t>(a)] = 1;
                    }
            });
        }
        {
            // Both the numerator and denominator count only participants.
            // A participant's full alignment matters, not just its view.
            double bases = 1;
            for (int w = 0; w < 2; ++w)
                for (const Read& r : sets[w].reads) bases += static_cast<double>(r.end - r.start);
            const double e = static_cast<double>(sets[0].events->singles) / bases / 4;
            std::unordered_map<uint32_t, uint32_t> limit;
            const uint32_t far = chance_limit(60 * e, 4 * trials(), 60);
            for (int w = 0; w < 2; ++w)
                for (Read& r : sets[w].reads) {
                    r.any_gap = false;
                    for (uint32_t i = r.gap[0]; i < r.gap[1]; ++i) {
                        Gap& g = sets[w].gaps[i];
                        const auto& c = g.counts();
                        const int64_t p = g.position();
                        uint32_t bound = far, dn = 0;
                        if (p >= s0 && p < e0) {
                            dn = total(counts[1][at(p)]);
                            const uint32_t d = dn + total(counts[0][at(p)]);
                            auto it = limit.find(d);
                            if (it == limit.end())
                                it = limit.emplace(d, chance_limit(std::max(1u, d) * e, 4 * trials(), d)).first;
                            bound = it->second;
                        }
                        g.own = g.depth() < bound;
                        g.shared = !g.own && !looks_inherited(c[1], dn, 4 * e);
                        r.any_gap |= g.own;
                    }
                    // A far event can still affect every base on the read.
                    // No query can see it except through this existential bit.
                    const auto some_own = [&](uint32_t start, uint32_t stop) {
                        for (uint32_t i = start; i < stop; ++i)
                            if (sets[w].gaps[i].depth() < far) return true;
                        return false;
                    };
                    r.any_gap = r.any_gap || some_own(r.entire[0], r.gap[0]) || some_own(r.gap[1], r.entire[1]);
                }
        }
        for (int w = 0; w < 2; ++w)
            for (Mark& m : sets[w].marks) m.linked = shared[m.what] > 0;
        share_marks();
        for (int w = 0; w < 2; ++w)
            for (Read& r : sets[w].reads) set_common(sets[w], r);
    }
    // every mismatch of every read that is not the normal's own allele
    void find_marks() {
        for (int w = 0; w < 2; ++w) {
            ReadSet& s = sets[w];
            s.marks.clear();
            for (Read& r : s.reads) {
                r.mark[0] = static_cast<uint32_t>(s.marks.size());
                for (uint32_t i = r.diff[0]; i < r.diff[1]; ++i) {
                    const Diff& d = s.diffs[i];
                    const int64_t p = r.start + d.ref;
                    if (d.allele < 0 || p < s0 || p >= e0 || germline[at(p)] == d.allele) continue;
                    s.marks.push_back(
                        {d.query, static_cast<uint32_t>(at(p) * 4 + static_cast<size_t>(d.allele)), false});
                }
                r.mark[1] = static_cast<uint32_t>(s.marks.size());
            }
        }
    }

    // Two molecules whose ends are shifted by a base and that carry the same allele: copies of one molecule, or two
    // carriers that met by chance? The odds of meeting by chance are c x (the duplicate law) times the share of other
    // molecules that carry the allele. The likelier explanation is taken.
    void join_copies() {
        struct Carrier {
            uint32_t what;
            int32_t molecule;
            const Fragment* f;
        };
        std::vector<Carrier> carrier;
        std::vector<int32_t> group, owner;
        for (int w = 0; w < 2; ++w) {
            ReadSet& s = sets[w];
            Molecules& m = mol[w];
            tot.molecules[w] += m.size();
            for (size_t i = 0; i < m.size(); ++i)
                tot.bases_over[w] += static_cast<uint64_t>(
                    std::max<int64_t>(0, m.fragments[static_cast<size_t>(m.first[i])].end() -
                                             m.fragments[static_cast<size_t>(m.first[i])].start()));
            for (size_t i = 0; i < m.size(); ++i) {
                const Fragment& f = m.fragments[static_cast<size_t>(m.first[i])];
                std::pair<int64_t, int64_t> part[2] = {{f.a->start, f.a->end}, {0, 0}};
                size_t parts = 1;
                if (f.b && f.b->start <= f.a->end && f.a->start <= f.b->end)
                    part[0] = {f.start(), f.end()};
                else if (f.b)
                    part[parts++] = {f.b->start, f.b->end};
                const auto both = [&](int64_t d) {
                    int64_t n = 0;
                    for (size_t x = 0; x < parts; ++x)
                        for (size_t y = 0; y < parts; ++y)
                            n += std::max<int64_t>(0, std::min({part[x].second, part[y].second - d, iv.end}) -
                                                          std::max({part[x].first, part[y].first - d, iv.start}));
                    return static_cast<uint64_t>(n);
                };
                tot.covered[w] += both(0);
                for (size_t k = 0; k < kDistances; ++k) {
                    const int64_t d = static_cast<int64_t>(distances()[k]);
                    if (d >= f.end() - f.start()) break;
                    tot.shared[w][k] += both(d);
                }
            }
            owner.assign(s.reads.size(), -1);
            for (size_t i = 0; i < m.size(); ++i)
                for (int32_t q = m.first[i]; q < m.first[i + 1]; ++q)
                    for (const Read* r : {m.fragments[static_cast<size_t>(q)].a, m.fragments[static_cast<size_t>(q)].b})
                        if (r) owner[static_cast<size_t>(r - s.reads.data())] = static_cast<int32_t>(i);
            carrier.clear();
            for (size_t i = 0; i < s.reads.size(); ++i)
                if (owner[i] >= 0)
                    for (uint32_t k = s.reads[i].mark[0]; k < s.reads[i].mark[1]; ++k)
                        carrier.push_back({s.marks[k].what, owner[i],
                                           &m.fragments[static_cast<size_t>(m.first[static_cast<size_t>(owner[i])])]});
            std::sort(carrier.begin(), carrier.end(), [](const Carrier& a, const Carrier& b) {
                return a.what != b.what ? a.what < b.what
                                        : by_ends(*a.f, *b.f) || (!by_ends(*b.f, *a.f) && a.molecule < b.molecule);
            });
            carrier.erase(std::unique(carrier.begin(), carrier.end(),
                                      [](const Carrier& a, const Carrier& b) {
                                          return a.what == b.what && a.molecule == b.molecule;
                                      }),
                          carrier.end());
            group.resize(m.size());
            std::iota(group.begin(), group.end(), 0);
            const auto root = [&](int32_t i) {
                while (group[static_cast<size_t>(i)] != i)
                    i = group[static_cast<size_t>(i)] = group[static_cast<size_t>(group[static_cast<size_t>(i)])];
                return i;
            };
            bool any = false;
            for (size_t i = 0, j; i < carrier.size(); i = j) {
                double thinnest = 1e300;
                for (j = i; j < carrier.size() && carrier[j].what == carrier[i].what; ++j)
                    thinnest = std::min(thinnest, carrier[j].f->density);
                const double k = static_cast<double>(j - i),
                             share = (k - 1.5) / std::max(1.0, total(counts[w][carrier[i].what / 4]) -
                                                                   1.0);  // of the others, half a molecule added
                if (k < 2 || share * thinnest * law[w][kShiftedEnds] >= 1) continue;
                std::vector<std::pair<size_t, size_t>> lruns;
                for (size_t u = i, v; u < j; u = v) {
                    for (v = u + 1; v < j && carrier[v].f->left == carrier[u].f->left; ++v) {}
                    if (carrier[u].f->left) lruns.emplace_back(u, v);
                }
                for (size_t r0 = 0; r0 < lruns.size(); ++r0) {
                    const auto [s0_r, e0_r] = lruns[r0];
                    for (size_t x = s0_r; x < e0_r; ++x) {
                        const Fragment& a = *carrier[x].f;
                        if (share * a.density * law[w][kShiftedEnds] >= 1) continue;
                        const uint64_t r_lo = a.right > 2 ? a.right - 2 : 0, r_hi = a.right + 2;
                        const auto visit_y = [&](size_t y) {
                            const Fragment& b = *carrier[y].f;
                            if (shift(a, b) != 1) return;
                            const int32_t p = root(carrier[x].molecule), q = root(carrier[y].molecule);
                            group[static_cast<size_t>(std::max(p, q))] = std::min(p, q);
                            any |= p != q;
                        };
                        for (size_t y = x + 1; y < e0_r && carrier[y].f->right <= r_hi; ++y) visit_y(y);
                        for (size_t r1 = r0 + 1; r1 < lruns.size() && carrier[lruns[r1].first].f->left - a.left <= 2; ++r1) {
                            if ((carrier[lruns[r1].first].f->left ^ a.left) & 1) continue;
                            const auto b_beg = carrier.begin() + static_cast<ptrdiff_t>(lruns[r1].first);
                            const auto b_end = carrier.begin() + static_cast<ptrdiff_t>(lruns[r1].second);
                            auto it = std::lower_bound(b_beg, b_end, r_lo, [](const Carrier& c0, uint64_t rv) { return c0.f->right < rv; });
                            for (; it != b_end && it->f->right <= r_hi; ++it) visit_y(static_cast<size_t>(it - carrier.begin()));
                        }
                    }
                }
            }
            if (!any) continue;
            std::vector<std::pair<int32_t, int32_t>> order(m.size());
            for (size_t i = 0; i < m.size(); ++i) order[i] = {root(static_cast<int32_t>(i)), static_cast<int32_t>(i)};
            std::sort(order.begin(), order.end());
            Molecules joined;
            joined.fragments.reserve(m.fragments.size());
            joined.first.push_back(0);
            for (size_t i = 0, j; i < order.size(); i = j) {
                for (j = i; j < order.size() && order[j].first == order[i].first; ++j) {
                    const int32_t from = m.first[static_cast<size_t>(order[j].second)],
                                  to = m.first[static_cast<size_t>(order[j].second) + 1];
                    joined.fragments.insert(joined.fragments.end(), m.fragments.begin() + from,
                                            m.fragments.begin() + to);
                }
                if (j - i > 1) {
                    for (size_t q = i; q < j; ++q)
                        counter.add(s, &m.fragments[static_cast<size_t>(m.first[static_cast<size_t>(order[q].second)])],
                                    m.first[static_cast<size_t>(order[q].second) + 1] -
                                        m.first[static_cast<size_t>(order[q].second)],
                                    s0, e0, ref, counts[w], -1);
                    counter.add(s, &joined.fragments[static_cast<size_t>(joined.first.back())],
                                static_cast<int>(joined.fragments.size()) - joined.first.back(), s0, e0, ref,
                                counts[w]);
                }
                joined.first.push_back(static_cast<int32_t>(joined.fragments.size()));
            }
            counter.end(s0, ref, counts[w], &shown[w], true);
            tot.joined[w] += m.size() - joined.size();
            m = std::move(joined);
        }
    }
    // Two molecules that share more mismatches than chance allows carry the same events, even where each event alone is
    // too rare to stand out. Chance expects overlap * r1 * r2 / 3 shared ones, r being a molecule's other mismatches
    // per base, or the library's rate if that is higher.
    void share_marks() {
        struct Carrier {
            uint32_t what, molecule;
        };
        std::vector<int32_t> owner[2];
        std::vector<Carrier> carrier;
        uint32_t offset = 0;
        struct Span {
            int64_t start, end;
            double own;
        };
        std::vector<Span> span;
        double rate[2];
        for (int w = 0; w < 2; ++w) {
            owner[w].assign(sets[w].reads.size(), -1);
            double bases = 1;
            for (size_t m = 0; m < mol[w].size(); ++m) {
                const Fragment* f = &mol[w].fragments[static_cast<size_t>(mol[w].first[m])];
                for (int64_t q = 0; q < mol[w].first[m + 1] - mol[w].first[m]; ++q)
                    for (const Read* r : {f[q].a, f[q].b})
                        if (r) owner[w][static_cast<size_t>(r - sets[w].reads.data())] = static_cast<int32_t>(m);
                span.push_back({f[0].start(), f[0].end(), 0});
                bases += static_cast<double>(f[0].end() - f[0].start());
            }
            std::vector<uint32_t> what;
            const size_t before = carrier.size();
            for (size_t i = 0; i < sets[w].reads.size(); ++i)
                if (owner[w][i] >= 0)
                    for (uint32_t k = sets[w].reads[i].mark[0]; k < sets[w].reads[i].mark[1]; ++k)
                        if (!sets[w].marks[k].linked)
                            carrier.push_back({sets[w].marks[k].what, offset + static_cast<uint32_t>(owner[w][i])});
            const auto less = [](const Carrier& x, const Carrier& y) {
                return x.what != y.what ? x.what < y.what : x.molecule < y.molecule;
            };
            std::sort(carrier.begin() + static_cast<int64_t>(before), carrier.end(), less);
            carrier.erase(std::unique(carrier.begin() + static_cast<int64_t>(before), carrier.end(),
                                      [](const Carrier& x, const Carrier& y) {
                                          return x.what == y.what && x.molecule == y.molecule;
                                      }),
                          carrier.end());
            for (size_t k = before; k < carrier.size(); ++k) ++span[carrier[k].molecule].own;
            rate[w] = static_cast<double>(carrier.size() - before) / bases;
            offset += static_cast<uint32_t>(mol[w].size());
        }
        std::sort(carrier.begin(), carrier.end(), [](const Carrier& x, const Carrier& y) {
            return x.what != y.what ? x.what < y.what : x.molecule < y.molecule;
        });

        double met = 0, reach = 1;  // pairs of molecules that overlap, per trials() positions: summed overlaps over
                                    // half a molecule's length
        for (size_t p = 0; p < wide; ++p) {
            const double d = total(counts[0][p]) + total(counts[1][p]);
            met += d * (d - 1) / 2;
        }
        for (const Span& s : span) reach += static_cast<double>(s.end - s.start) / static_cast<double>(span.size());
        met *= 2 / reach * trials() / static_cast<double>(wide);
        // This is the off-diagonal of the molecule-by-mismatch incidence
        // matrix times its transpose. Its entries can be far more numerous
        // than the reads (quadratic in the depth of one repetitive locus).
        // Traverse one row at a time. Each list is ordered by mismatch; each
        // column is ordered by molecule, with one entry per distinct carrier.
        // 1. Strip singleton mismatches (carried by < 2 molecules across both libraries):
        //    a mismatch carried by only 1 molecule can never be shared by any pair (a, b),
        //    while span[mol].own already recorded its count above (0-ULP exact).
        {
            size_t write_k = 0;
            for (size_t i = 0, j; i < carrier.size(); i = j) {
                for (j = i + 1; j < carrier.size() && carrier[j].what == carrier[i].what; ++j) {}
                if (j - i >= 2) {
                    for (size_t k = i; k < j; ++k) carrier[write_k++] = carrier[k];
                }
            }
            carrier.resize(write_k);
        }
        if (span.size() <= 2048) {
            const uint32_t second = static_cast<uint32_t>(mol[0].size());
            std::vector<size_t> first(span.size() + 1, 0), member(carrier.size());
            for (const auto& c : carrier) ++first[c.molecule + 1];
            std::partial_sum(first.begin(), first.end(), first.begin());
            {
                auto cursor = first;
                for (size_t i = 0; i < carrier.size(); ++i) member[cursor[carrier[i].molecule]++] = i;
            }
            std::vector<uint8_t> linked(carrier.size(), 0);
            std::vector<uint32_t> count(span.size(), 0), adjacent;
            bool any = false;
            for (size_t a = 0; a < span.size(); ++a) {
                if (first[a + 1] - first[a] < 2) continue;
                adjacent.clear();
                for (size_t i = first[a]; i < first[a + 1]; ++i) {
                    const size_t k = member[i];
                    for (size_t j = k + 1; j < carrier.size() && carrier[j].what == carrier[k].what; ++j) {
                        const uint32_t b = carrier[j].molecule;
                        if (!count[b]++) adjacent.push_back(b);
                    }
                }
                for (uint32_t b : adjacent) {
                    const double m = static_cast<double>(count[b]);
                    count[b] = 0;
                    if (m < 2) continue;
                    const auto other = [&](size_t x) {
                        return std::max(rate[x >= second],
                                        (span[x].own - m) / static_cast<double>(std::max<int64_t>(1, span[x].end - span[x].start)));
                    };
                    const double lambda =
                        static_cast<double>(std::min(span[a].end, span[b].end) - std::max(span[a].start, span[b].start)) *
                        other(a) * other(b) / 3.0;
                    bool pass = false;
                    if (lambda <= 700.0) {
                        double term = std::exp(-lambda), below = term;
                        for (int k = 1; k < static_cast<int>(m); ++k) below += term *= lambda / k;
                        pass = (1.0 - below) * met < 1.0;
                    } else if (m > lambda) {
                        const double target = 1.0 / std::max(1.0, met);
                        const double lp = m * std::log(lambda) - lambda - std::lgamma(m + 1.0);
                        double term = std::exp(lp);
                        if (term == 0.0) {
                            pass = true;
                        } else {
                            double s_up = term;
                            int r_k = static_cast<int>(m);
                            while (s_up < target) {
                                ++r_k;
                                term *= lambda / static_cast<double>(r_k);
                                s_up += term;
                                if (term <= s_up * 1e-15) break;
                            }
                            pass = s_up * met < 1.0;
                        }
                    }
                    if (pass) {
                        any = true;
                        size_t i = first[a], j = first[b];
                        while (i < first[a + 1] && j < first[b + 1]) {
                            const size_t x = member[i], y = member[j];
                            if (carrier[x].what == carrier[y].what) linked[x] = linked[y] = 1;
                            i += carrier[x].what <= carrier[y].what;
                            j += carrier[y].what <= carrier[x].what;
                        }
                    }
                }
            }
            if (!any) return;
            for (int w = 0; w < 2; ++w)
                for (size_t i = 0; i < sets[w].reads.size(); ++i)
                    if (owner[w][i] >= 0) {
                        const size_t mol_idx = (w ? second : 0) + static_cast<size_t>(owner[w][i]);
                        const auto begin = member.begin() + static_cast<int64_t>(first[mol_idx]);
                        const auto end = member.begin() + static_cast<int64_t>(first[mol_idx + 1]);
                        for (uint32_t k = sets[w].reads[i].mark[0]; k < sets[w].reads[i].mark[1]; ++k) {
                            Mark& mk = sets[w].marks[k];
                            if (!mk.linked) {
                                const auto it = std::lower_bound(begin, end, mk.what, [&](size_t x, uint32_t what) {
                                    return carrier[x].what < what;
                                });
                                mk.linked = it != end && carrier[*it].what == mk.what && linked[*it];
                            }
                        }
                    }
            return;
        }
        std::vector<uint32_t> deg(span.size(), 0);
        for (const auto& c : carrier) ++deg[c.molecule];
        carrier.erase(std::remove_if(carrier.begin(), carrier.end(),
                                     [&](const Carrier& c) { return deg[c.molecule] < 2; }),
                      carrier.end());
        std::vector<size_t> m_first(span.size() + 1, 0);
        for (const auto& c : carrier) ++m_first[c.molecule + 1];
        std::partial_sum(m_first.begin(), m_first.end(), m_first.begin());
        std::vector<uint32_t> m_what(carrier.size());
        {
            auto cur = m_first;
            for (const auto& c : carrier) m_what[cur[c.molecule]++] = c.what;
        }
        std::vector<Carrier>().swap(carrier);

        const uint32_t second = static_cast<uint32_t>(mol[0].size());
        std::vector<uint32_t> active_mols;
        active_mols.reserve(span.size());
        for (uint32_t m_i = 0; m_i < static_cast<uint32_t>(span.size()); ++m_i)
            if (m_first[m_i + 1] - m_first[m_i] >= 2) active_mols.push_back(m_i);

        const auto what_eq = [&](uint32_t a, uint32_t b) {
            const size_t la = m_first[a + 1] - m_first[a], lb = m_first[b + 1] - m_first[b];
            return la == lb && std::equal(
                m_what.begin() + static_cast<ptrdiff_t>(m_first[a]),
                m_what.begin() + static_cast<ptrdiff_t>(m_first[a + 1]),
                m_what.begin() + static_cast<ptrdiff_t>(m_first[b]));
        };
        const auto mol_less = [&](uint32_t a, uint32_t b) {
            const size_t la = m_first[a + 1] - m_first[a], lb = m_first[b + 1] - m_first[b];
            if (la != lb) return la < lb;
            const auto [ia, ib] = std::mismatch(
                m_what.begin() + static_cast<ptrdiff_t>(m_first[a]),
                m_what.begin() + static_cast<ptrdiff_t>(m_first[a + 1]),
                m_what.begin() + static_cast<ptrdiff_t>(m_first[b]));
            if (ia != m_what.begin() + static_cast<ptrdiff_t>(m_first[a + 1])) return *ia < *ib;
            const bool sa = (a >= second), sb = (b >= second);
            if (sa != sb) return sa < sb;
            if (span[a].start != span[b].start) return span[a].start < span[b].start;
            if (span[a].end != span[b].end) return span[a].end < span[b].end;
            return span[a].own < span[b].own;
        };
        const auto mol_eq = [&](uint32_t a, uint32_t b) {
            return (a >= second) == (b >= second) &&
                   span[a].start == span[b].start && span[a].end == span[b].end && span[a].own == span[b].own &&
                   what_eq(a, b);
        };
        std::sort(active_mols.begin(), active_mols.end(), mol_less);

        // 2. Two-level exact branch-and-bound over identical-what_list groups G:
        //    even at 150,000x centromeric satellite depth (where 200,000 paired-end (start, end)
        //    spans share only ~200 distinct paralog what_list patterns), monotonic [lambda_lb, lambda_ub]
        //    interval bounds bulk-prune impossible group pairs (when met ~ 1e14) and bulk-link clear
        //    paralog group pairs in O(1) per group pair, falling back to exact EqClass pairs only
        //    when [lambda_lb, lambda_ub] straddles the threshold (0-ULP exact).
        struct EqClass {
            int64_t start, end;
            double own;
            uint32_t mult;
            bool is_sec;
        };
        struct WhatGroup {
            size_t c_from, c_to, w_from, w_to;
            int64_t min_start, max_start, min_end, max_end, min_len, max_len;
            double min_own, max_own, min_rate, max_rate;
            size_t tot_mols;
        };
        std::vector<EqClass> classes;
        std::vector<WhatGroup> groups;
        std::vector<uint32_t> grp_whats;
        std::vector<int32_t> cls_of_mol(span.size(), -1);
        std::vector<size_t> cls_mark_off;

        for (size_t g0 = 0, g1; g0 < active_mols.size(); g0 = g1) {
            const uint32_t g_rep = active_mols[g0];
            for (g1 = g0 + 1; g1 < active_mols.size() && what_eq(g_rep, active_mols[g1]); ++g1) {}
            const size_t w_from = grp_whats.size();
            grp_whats.insert(grp_whats.end(),
                             m_what.begin() + static_cast<ptrdiff_t>(m_first[g_rep]),
                             m_what.begin() + static_cast<ptrdiff_t>(m_first[g_rep + 1]));
            const size_t w_to = grp_whats.size();
            const size_t c_from = classes.size();
            WhatGroup wg{c_from, c_from, w_from, w_to, INT64_MAX, INT64_MIN, INT64_MAX, INT64_MIN, INT64_MAX, 1, 1e300, 0.0, 1e300, 0.0, g1 - g0};
            for (size_t i = g0, j; i < g1; i = j) {
                const uint32_t rep = active_mols[i];
                for (j = i + 1; j < g1 && mol_eq(rep, active_mols[j]); ++j) {}
                const uint32_t cid = static_cast<uint32_t>(classes.size());
                for (size_t k = i; k < j; ++k) cls_of_mol[active_mols[k]] = static_cast<int32_t>(cid);
                const bool is_sec = (rep >= second);
                const int64_t st = span[rep].start, en = span[rep].end;
                const int64_t ln = std::max<int64_t>(1, en - st);
                const double ow = span[rep].own, rt = rate[is_sec];
                classes.push_back({st, en, ow, static_cast<uint32_t>(j - i), is_sec});
                wg.min_start = std::min(wg.min_start, st);
                wg.max_start = std::max(wg.max_start, st);
                wg.min_end   = std::min(wg.min_end, en);
                wg.max_end   = std::max(wg.max_end, en);
                wg.min_len   = std::min(wg.min_len, ln);
                wg.max_len   = std::max(wg.max_len, ln);
                wg.min_own   = std::min(wg.min_own, ow);
                wg.max_own   = std::max(wg.max_own, ow);
                wg.min_rate  = std::min(wg.min_rate, rt);
                wg.max_rate  = std::max(wg.max_rate, rt);
            }
            wg.c_to = classes.size();
            groups.push_back(wg);
        }
        std::vector<size_t>().swap(m_first);
        std::vector<uint32_t>().swap(m_what);
        std::vector<uint32_t>().swap(active_mols);

        const size_t n_cls = classes.size(), n_grp = groups.size();
        cls_mark_off.assign(n_cls + 1, 0);
        std::vector<uint32_t> grp_of_cls(n_cls, 0);
        for (size_t g = 0; g < n_grp; ++g) {
            const size_t wl = groups[g].w_to - groups[g].w_from;
            for (size_t c = groups[g].c_from; c < groups[g].c_to; ++c) {
                cls_mark_off[c + 1] = cls_mark_off[c] + wl;
                grp_of_cls[c] = static_cast<uint32_t>(g);
            }
        }
        std::vector<uint8_t> cls_linked(cls_mark_off[n_cls], 0);
        std::vector<uint8_t> grp_mark_all(grp_whats.size(), 0);
        bool any = false;

        const auto poisson_ok = [&](double lambda, int m_int) {
            if (lambda <= 700.0) {
                double term = std::exp(-lambda), below = term;
                for (int k = 1; k < m_int; ++k) below += term *= lambda / k;
                return (1.0 - below) * met < 1.0;
            }
            if (static_cast<double>(m_int) <= lambda) return 0.5 * met < 1.0;
            const double target = 1.0 / std::max(1.0, met);
            const double lp = static_cast<double>(m_int) * std::log(lambda) - lambda - std::lgamma(static_cast<double>(m_int) + 1.0);
            double term = std::exp(lp);
            if (term == 0.0) return true;
            double s = term;
            int r = m_int;
            while (s < target) {
                ++r;
                term *= lambda / static_cast<double>(r);
                s += term;
                if (term <= s * 1e-15) break;
            }
            return s * met < 1.0;
        };
        const auto eq_pair_ok = [&](const EqClass& a, const EqClass& b, double m, int m_int) {
            const double oa = std::max(rate[a.is_sec], (a.own - m) / static_cast<double>(std::max<int64_t>(1, a.end - a.start)));
            const double ob = std::max(rate[b.is_sec], (b.own - m) / static_cast<double>(std::max<int64_t>(1, b.end - b.start)));
            const double lambda = static_cast<double>(std::min(a.end, b.end) - std::max(a.start, b.start)) * oa * ob / 3.0;
            return poisson_ok(lambda, m_int);
        };
        const auto oth_lb_of = [](const WhatGroup& wg, double m) {
            return std::max(wg.min_rate, wg.min_own > m ? (wg.min_own - m) / static_cast<double>(wg.max_len) : 0.0);
        };
        const auto oth_ub_of = [](const WhatGroup& wg, double m) {
            return std::max(wg.max_rate, wg.max_own > m ? (wg.max_own - m) / static_cast<double>(wg.min_len) : 0.0);
        };

        // Step A: Intra-group tests (gA == gB, sharing all L_g marks of W_g)
        for (size_t g = 0; g < n_grp; ++g) {
            const WhatGroup& wg = groups[g];
            if (wg.tot_mols < 2) continue;
            const size_t wl = wg.w_to - wg.w_from;
            const int m_int = static_cast<int>(wl);
            const double m = static_cast<double>(wl);
            const int64_t ov_lb = wg.min_end - wg.max_start;
            const int64_t ov_ub = wg.max_end - wg.min_start;
            if (ov_lb >= 0) {
                const double ol = oth_lb_of(wg, m);
                const double lam_lb = static_cast<double>(ov_lb) * ol * ol / 3.0 * (1.0 - 1e-12);
                if (!poisson_ok(lam_lb, m_int)) continue;  // 0 pairs in G can pass!
                const double ou = oth_ub_of(wg, m);
                const double lam_ub = static_cast<double>(std::max<int64_t>(0, ov_ub)) * ou * ou / 3.0 * (1.0 + 1e-12);
                if (poisson_ok(lam_ub, m_int)) {
                    any = true;
                    for (size_t c = wg.c_from; c < wg.c_to; ++c)
                        std::fill(cls_linked.begin() + static_cast<ptrdiff_t>(cls_mark_off[c]),
                                  cls_linked.begin() + static_cast<ptrdiff_t>(cls_mark_off[c + 1]), 1);
                    std::fill(grp_mark_all.begin() + static_cast<ptrdiff_t>(wg.w_from),
                              grp_mark_all.begin() + static_cast<ptrdiff_t>(wg.w_to), 1);
                    continue;
                }
            }
            // Straddling intra-group fallback: exact EqClass pairs in G
            std::vector<uint8_t> c_done(wg.c_to - wg.c_from, 0);
            for (size_t c1 = wg.c_from; c1 < wg.c_to; ++c1) {
                if (classes[c1].mult >= 2 && !c_done[c1 - wg.c_from] && eq_pair_ok(classes[c1], classes[c1], m, m_int)) {
                    any = true;
                    c_done[c1 - wg.c_from] = 1;
                }
                for (size_t c2 = c1 + 1; c2 < wg.c_to; ++c2) {
                    if (c_done[c1 - wg.c_from] && c_done[c2 - wg.c_from]) continue;
                    if (eq_pair_ok(classes[c1], classes[c2], m, m_int)) {
                        any = true;
                        c_done[c1 - wg.c_from] = 1;
                        c_done[c2 - wg.c_from] = 1;
                    }
                }
            }
            bool all_c = true;
            for (size_t c = wg.c_from; c < wg.c_to; ++c) {
                if (c_done[c - wg.c_from])
                    std::fill(cls_linked.begin() + static_cast<ptrdiff_t>(cls_mark_off[c]),
                              cls_linked.begin() + static_cast<ptrdiff_t>(cls_mark_off[c + 1]), 1);
                else
                    all_c = false;
            }
            if (all_c)
                std::fill(grp_mark_all.begin() + static_cast<ptrdiff_t>(wg.w_from),
                          grp_mark_all.begin() + static_cast<ptrdiff_t>(wg.w_to), 1);
        }

        // Step B: Cross-group incidence matrix over the n_grp distinct what_list groups!
        std::vector<Carrier> g_carrier;
        g_carrier.reserve(grp_whats.size());
        for (size_t g = 0; g < n_grp; ++g)
            for (size_t p = groups[g].w_from; p < groups[g].w_to; ++p)
                g_carrier.push_back({grp_whats[p], static_cast<uint32_t>(g)});
        std::sort(g_carrier.begin(), g_carrier.end(), [](const Carrier& x, const Carrier& y) {
            return x.what != y.what ? x.what < y.what : x.molecule < y.molecule;
        });
        std::vector<size_t> g_first(n_grp + 1, 0), g_member(g_carrier.size());
        for (const auto& c : g_carrier) ++g_first[c.molecule + 1];
        std::partial_sum(g_first.begin(), g_first.end(), g_first.begin());
        {
            auto cur = g_first;
            for (size_t i = 0; i < g_carrier.size(); ++i) g_member[cur[g_carrier[i].molecule]++] = i;
        }
        std::vector<uint32_t> g_count(n_grp, 0), g_adj;
        std::vector<std::pair<size_t, size_t>> shared_slots;
        for (size_t ga = 0; ga < n_grp; ++ga) {
            const WhatGroup& wa = groups[ga];
            g_adj.clear();
            for (size_t i = g_first[ga]; i < g_first[ga + 1]; ++i) {
                const size_t k = g_member[i];
                for (size_t j = k + 1; j < g_carrier.size() && g_carrier[j].what == g_carrier[k].what; ++j) {
                    const uint32_t gb = g_carrier[j].molecule;
                    if (!g_count[gb]++) g_adj.push_back(gb);
                }
            }
            for (uint32_t gb : g_adj) {
                const int m_int = static_cast<int>(g_count[gb]);
                g_count[gb] = 0;
                if (m_int < 2) continue;
                const WhatGroup& wb = groups[gb];
                shared_slots.clear();
                bool any_unlinked_grp = false;
                for (size_t ia = wa.w_from, ib = wb.w_from; ia < wa.w_to && ib < wb.w_to;) {
                    const uint32_t va = grp_whats[ia], vb = grp_whats[ib];
                    if (va == vb) {
                        shared_slots.emplace_back(ia - wa.w_from, ib - wb.w_from);
                        if (!grp_mark_all[ia] || !grp_mark_all[ib]) any_unlinked_grp = true;
                        ++ia; ++ib;
                    } else if (va < vb) {
                        ++ia;
                    } else {
                        ++ib;
                    }
                }
                if (!any_unlinked_grp) continue;
                const double m = static_cast<double>(m_int);
                const int64_t ov_lb = std::min(wa.min_end, wb.min_end) - std::max(wa.max_start, wb.max_start);
                const int64_t ov_ub = std::min(wa.max_end, wb.max_end) - std::max(wa.min_start, wb.min_start);
                if (ov_lb >= 0) {
                    const double lam_lb = static_cast<double>(ov_lb) * oth_lb_of(wa, m) * oth_lb_of(wb, m) / 3.0 * (1.0 - 1e-12);
                    if (!poisson_ok(lam_lb, m_int)) continue;  // 0 pairs in gA x gB can pass!
                    const double lam_ub = static_cast<double>(std::max<int64_t>(0, ov_ub)) * oth_ub_of(wa, m) * oth_ub_of(wb, m) / 3.0 * (1.0 + 1e-12);
                    if (poisson_ok(lam_ub, m_int)) {
                        any = true;
                        for (const auto& [sa_off, sb_off] : shared_slots) {
                            if (!grp_mark_all[wa.w_from + sa_off]) {
                                for (size_t ca = wa.c_from; ca < wa.c_to; ++ca) cls_linked[cls_mark_off[ca] + sa_off] = 1;
                                grp_mark_all[wa.w_from + sa_off] = 1;
                            }
                            if (!grp_mark_all[wb.w_from + sb_off]) {
                                for (size_t cb = wb.c_from; cb < wb.c_to; ++cb) cls_linked[cls_mark_off[cb] + sb_off] = 1;
                                grp_mark_all[wb.w_from + sb_off] = 1;
                            }
                        }
                        continue;
                    }
                }
                // Straddling cross-group fallback: exact EqClass pairs in gA x gB
                for (size_t ca = wa.c_from; ca < wa.c_to; ++ca) {
                    const size_t base_a = cls_mark_off[ca];
                    for (size_t cb = wb.c_from; cb < wb.c_to; ++cb) {
                        const size_t base_b = cls_mark_off[cb];
                        bool need = false;
                        for (const auto& [sa_off, sb_off] : shared_slots) {
                            if (!cls_linked[base_a + sa_off] || !cls_linked[base_b + sb_off]) { need = true; break; }
                        }
                        if (!need) continue;
                        if (eq_pair_ok(classes[ca], classes[cb], m, m_int)) {
                            any = true;
                            for (const auto& [sa_off, sb_off] : shared_slots) {
                                cls_linked[base_a + sa_off] = 1;
                                cls_linked[base_b + sb_off] = 1;
                            }
                        }
                    }
                }
                for (const auto& [sa_off, sb_off] : shared_slots) {
                    if (!grp_mark_all[wa.w_from + sa_off]) {
                        bool all_a = true;
                        for (size_t ca = wa.c_from; ca < wa.c_to; ++ca)
                            if (!cls_linked[cls_mark_off[ca] + sa_off]) { all_a = false; break; }
                        if (all_a) grp_mark_all[wa.w_from + sa_off] = 1;
                    }
                    if (!grp_mark_all[wb.w_from + sb_off]) {
                        bool all_b = true;
                        for (size_t cb = wb.c_from; cb < wb.c_to; ++cb)
                            if (!cls_linked[cls_mark_off[cb] + sb_off]) { all_b = false; break; }
                        if (all_b) grp_mark_all[wb.w_from + sb_off] = 1;
                    }
                }
            }
        }
        if (!any) return;
        for (int w = 0; w < 2; ++w)
            for (size_t i = 0; i < sets[w].reads.size(); ++i)
                if (owner[w][i] >= 0) {
                    const uint32_t mol_id = (w ? second : 0u) + static_cast<uint32_t>(owner[w][i]);
                    const int32_t cid = cls_of_mol[mol_id];
                    if (cid < 0) continue;
                    const WhatGroup& wg = groups[grp_of_cls[static_cast<size_t>(cid)]];
                    const auto w_beg = grp_whats.begin() + static_cast<ptrdiff_t>(wg.w_from);
                    const auto w_end = grp_whats.begin() + static_cast<ptrdiff_t>(wg.w_to);
                    const size_t l_base = cls_mark_off[static_cast<size_t>(cid)];
                    for (uint32_t k = sets[w].reads[i].mark[0]; k < sets[w].reads[i].mark[1]; ++k) {
                        Mark& mk = sets[w].marks[k];
                        if (!mk.linked) {
                            const auto it = std::lower_bound(w_beg, w_end, mk.what);
                            if (it != w_end && *it == mk.what && cls_linked[l_base + static_cast<size_t>(it - w_beg)])
                                mk.linked = true;
                        }
                    }
                }
    }

    // sequence context of a substitution, in reading direction: next to a run of three or more of the new base, the run
    // lengths before and after; else two bases on either side
    int run(int64_t p, int step, int a) const {
        int n = 0;
        while (n < 30 && ref.at(p + step * (n + 1)) == a) ++n;
        return n;
    }
    int context(int64_t p, int a, bool rev) {
        const int left = run(p, -1, a), right = run(p, 1, a), before = rev ? right : left, after = rev ? left : right;
        if (before >= 3 || after >= 3) return 256 + run_bin(before) * kRuns + run_bin(after);
        know_contexts(p, p + 1);
        return plain_context[in(p) * 2 + rev];
    }
    void contexts() {
        repeat.resize(ref.code.size());
        repeat_known.assign(ref.code.size() / kStretch + 1, 0);
        flag.resize(length);
        plain_context.resize(length * 2);
        run_at.resize(length);
        run_context.clear();
        context_known.assign(length / kStretch + 1, 0);
    }
    void know_contexts(int64_t from, int64_t to) {
        for (size_t b = in(from) / kStretch; b <= in(to - 1) / kStretch; ++b)
            if (!context_known[b]) {
                context_known[b] = 1;
                const int64_t first = iv.start + static_cast<int64_t>(b) * kStretch;
                find_contexts(first, std::min(iv.end, first + kStretch));
            }
    }
    void find_contexts(int64_t from, int64_t to) {
        for (int64_t p = from; p < to; ++p) {
            const size_t i = in(p);
            flag[i] = 0;
            plain_context[i * 2] = plain_context[i * 2 + 1] = -1;
            const int rb = ref.at(p), x[4] = {ref.at(p - 2), ref.at(p - 1), ref.at(p + 1), ref.at(p + 2)};
            if (rb < 0) continue;
            if (x[0] >= 0 && x[1] >= 0 && x[2] >= 0 && x[3] >= 0) {
                plain_context[i * 2] = static_cast<int16_t>(((x[0] * 4 + x[1]) * 4 + x[2]) * 4 + x[3]);
                plain_context[i * 2 + 1] =
                    static_cast<int16_t>((((3 - x[3]) * 4 + 3 - x[2]) * 4 + 3 - x[1]) * 4 + 3 - x[0]);
            }
            const bool left = x[1] >= 0 && x[1] != rb && x[0] == x[1] && ref.at(p - 3) == x[1],
                       right = x[2] >= 0 && x[2] != rb && x[3] == x[2] && ref.at(p + 3) == x[2];
            if (!left && !right) continue;
            flag[i] = 1;
            run_at[i] = static_cast<int32_t>(run_context.size());
            const auto entry = [&](bool present, int a) {
                run_context.push_back(present ? RunContext{static_cast<int8_t>(a),
                                                           {static_cast<int16_t>(context(p, a, false)),
                                                            static_cast<int16_t>(context(p, a, true))}}
                                              : RunContext{-1, {0, 0}});
            };
            entry(left, x[1]);
            entry(right && !(left && x[1] == x[2]), x[2]);
        }
    }
    int repeat_at(int64_t p) {
        const int64_t i = p - ref.start, b = i / kStretch;
        if (!repeat_known[static_cast<size_t>(b)]) {
            repeat_known[static_cast<size_t>(b)] = 1;
            repeat_classes(ref, b * kStretch, std::min(static_cast<int64_t>(ref.code.size()), (b + 1) * kStretch),
                           repeat.data() + b * kStretch);
        }
        return repeat[static_cast<size_t>(i)];
    }

    // every mismatch of every molecule, kept for a second look; what covers heterozygous sites; matching bases by kind,
    // of a sample of the molecules
    void tally() {
        const int hl = has_normal ? 1 : 0;
        hets = het_sites(counts[hl], s0, ref, iv.start, iv.end, error[hl]);
        poorly_mapped.assign(length + 1, 0);
        std::vector<int32_t> fix(length, 0);
        for (int w = 0; w < 2; ++w) {
            drawn[w].clear();
            // Exact reverse-complement-symmetric block selection for ANY chrom_len (incl. non-multiple-of-64 contigs):
            // base p is drawn iff (min(p, chrom_len - 1 - p) / kDrawn) % apart == 0.
            const int64_t apart = static_cast<int64_t>(every[w]);
            const auto add_seg = [&](int64_t from, int64_t to) {
                from = std::max(iv.start, from);
                to = std::min(iv.end, to);
                if (to <= from) return;
                if (!drawn[w].empty() && drawn[w].back().second == from)
                    drawn[w].back().second = to;
                else
                    drawn[w].emplace_back(from, to);
            };
            if (ref.chrom_len > 0) {
                const int64_t L = ref.chrom_len, mid = L / 2;
                // Left half [0, mid): p_sym = p, block t = [t*kDrawn, min(mid, (t+1)*kDrawn))
                if (iv.start < mid) {
                    const int64_t lo = iv.start / kDrawn, hi = (std::min(iv.end, mid) + kDrawn - 1) / kDrawn;
                    for (int64_t t = lo; t < hi; ++t)
                        if (t % apart == 0) add_seg(t * kDrawn, std::min(mid, (t + 1) * kDrawn));
                }
                // Right half [mid, L): p_sym = L - 1 - p, block t = [max(mid, L - (t+1)*kDrawn), L - t*kDrawn)
                if (iv.end > mid) {
                    const int64_t r_lo = std::max(iv.start, mid);
                    const int64_t t_max = (L - 1 - r_lo) / kDrawn;
                    const int64_t t_min = (L - iv.end) / kDrawn;
                    for (int64_t t = t_max; t >= t_min; --t)
                        if (t % apart == 0) add_seg(std::max(mid, L - (t + 1) * kDrawn), L - t * kDrawn);
                }
            } else {
                const int64_t t_lo = iv.start / kDrawn, t_hi = (iv.end + kDrawn - 1) / kDrawn;
                for (int64_t t = t_lo; t < t_hi; ++t)
                    if (t % apart == 0) add_seg(t * kDrawn, (t + 1) * kDrawn);
            }
            good[w].assign(length, Credible{});
            het_levels[w].assign(hets.size(), Levels{});
            const ReadSet& s = sets[w];
            each_molecule(w, [&](const Fragment* f, int n) {
                outline.differences(s, f, n, iv.start, iv.end, [&](int64_t p) {
                    Base o;
                    if (ref.at(p) < 0 || !molecule_base(s, f, n, p, true, o) || o.allele == ref.at(p)) return;
                    miss[w].push_back({static_cast<int32_t>(in(p)), static_cast<uint8_t>(o.allele), o.code});
                    if (level(o.code, kBaseQ) >= believed[static_cast<size_t>(w)]) {
                        ++good[w][in(p)][static_cast<size_t>(o.allele)];
                    }
                });
                if (!hets.empty()) {
                    int64_t from = INT64_MAX, to = 0;
                    for (int j = 0; j < n; ++j) {
                        from = std::min(from, f[j].start());
                        to = std::max(to, f[j].end());
                    }
                    for (auto h = std::lower_bound(hets.begin(), hets.end(), from,
                                                   [](const HetSite& x, int64_t p) { return x.pos < p; });
                         h != hets.end() && h->pos < to; ++h) {
                        Base o;
                        if (!molecule_base(s, f, n, h->pos, true, o) ||
                            level(o.code, kBaseQ) < believed[static_cast<size_t>(w)])
                            continue;
                        const bool other = o.allele != ref.at(h->pos);
                        if (!other || o.allele == h->alt)
                            for (int ax = 0; ax < kAxes; ++ax)
                                ++het_levels[w][static_cast<size_t>(h - hets.begin())]
                                            [static_cast<size_t>((ax * kMaxLevels + level(o.code, ax)) * 2 + other)];
                    }
                }
                poor_molecule(s, f, n, fix);
                exposure(w, f, n);
            });
        }
        if (!any_poor) return;
        for (size_t i = 1; i < length; ++i) poorly_mapped[i] += poorly_mapped[i - 1];
        for (size_t i = 0; i < length; ++i) poorly_mapped[i] += fix[i];
    }
    // molecules whose mapping quality is below 20 at a position; of two mates that agree the better one counts
    void poor_molecule(const ReadSet& s, const Fragment* f, int n, std::vector<int32_t>& fix) {
        bool any = false, all = true;
        for (int i = 0; i < n; ++i)
            for (const Read* r : {f[i].a, f[i].b})
                if (r) (mapping_level(r->mapq) <= 1 ? any : all) = mapping_level(r->mapq) <= 1;
        if (!any) return;
        any_poor = true;
        const auto stretch = [&](int64_t from, int64_t to, int sign) {
            from = std::max(from, iv.start);
            to = std::min(to, iv.end);
            if (from >= to) return;
            poorly_mapped[in(from)] += sign;
            poorly_mapped[in(to)] -= sign;
        };
        const auto shown_at = [&](int64_t p) {
            Base o;
            return molecule_base(s, f, n, p, true, o) && level(o.code, kMapQ) <= 1;
        };
        if (all)
            return outline(
                s, f, n, iv.start, iv.end, [&](int64_t from, int64_t to) { stretch(from, to, 1); },
                [&](int64_t p) { fix[in(p)] += shown_at(p) - 1; });
        if (n > 1)
            return outline(
                s, f, n, iv.start, iv.end,
                [&](int64_t from, int64_t to) {
                    for (int64_t p = from; p < to; ++p) fix[in(p)] += shown_at(p);
                },
                [](int64_t) {});
        const Read *bad = f->a, *fine = f->b;  // two mates, one of them poorly mapped: where it is alone
        if (mapping_level(bad->mapq) > 1) std::swap(bad, fine);
        const auto covers = [&](const Read* r, int64_t p) {
            return p >= r->start && p < r->end && query_index(s, *r, p) >= 0;
        };
        for (uint32_t i = bad->block[0]; i < bad->block[1]; ++i) {
            const int64_t from = bad->start + s.blocks[i].ref, to = from + s.blocks[i].length;
            stretch(from, to, 1);
            for (uint32_t k = fine->block[0]; k < fine->block[1]; ++k)
                stretch(std::max(from, fine->start + s.blocks[k].ref),
                        std::min(to, fine->start + s.blocks[k].ref + s.blocks[k].length), -1);
        }
        outline.differences(s, f, n, iv.start, iv.end,
                            [&](int64_t p) { fix[in(p)] += shown_at(p) - (covers(bad, p) && !covers(fine, p)); });
    }
    // the matching bases of one molecule, by covariate code and by context
    void exposure(int w, const Fragment* f, int n) {
        int64_t left = INT64_MAX, right = 0;
        for (int i = 0; i < n; ++i) {
            left = std::min(left, f[i].start());
            right = std::max(right, f[i].end());
        }
        for (auto d = std::upper_bound(drawn[w].begin(), drawn[w].end(), left,
                                       [](int64_t p, const auto& x) { return p < x.second; });
             d != drawn[w].end() && d->first < right; ++d)
            exposure(w, f, n, std::max(left, d->first), std::min(right, d->second));
    }
    void exposure(int w, const Fragment* f, int n, int64_t lo, int64_t hi) {
        const ReadSet& s = sets[w];
        CodeTable& codes = tot.codes[w];
        uint32_t recent = UINT32_MAX;  // the last code, base quality aside, and its counters
        CodeTable::Matches* block = nullptr;
        const auto one = [&](int64_t p, uint32_t code, bool rev, uint64_t* plain, bool second) {
            const size_t i = in(p), q = code & 7;
            const int rb = ref.code[static_cast<size_t>(p - ref.start)];
            if (code >> 3 != recent) {
                recent = code >> 3;
                block = &codes.at(code);
            }
            block->add(q, static_cast<size_t>(rb));
            const int c = plain_context[i * 2 + rev];
            if (c >= 0) ++plain[(static_cast<size_t>(rev ? 3 - rb : rb) * 256 + static_cast<size_t>(c)) * 8 + q];
            if (flag[i])
                for (int k = 0; k < 2; ++k) {  // next to a run, that context replaces the plain one
                    const RunContext& x = run_context[static_cast<size_t>(run_at[i] + k)];
                    if (x.allele < 0) continue;
                    ++tot.bases[w][context_cell(second, rev, rb, x.allele, x.context[rev], static_cast<int>(q))];
                    if (c >= 0) --tot.bases[w][context_cell(second, rev, rb, x.allele, c, static_cast<int>(q))];
                }
        };
        const auto plain_of = [&](const Read& r) {
            return tot.plain[w].data() + (r.second ? kPlain / 2 : 0);
        };
        know_contexts(lo, hi);
        if (n > 1)
            return outline(
                s, f, n, lo, hi,
                [&](int64_t from, int64_t to) {
                    for (int64_t p = from; p < to; ++p) {
                        Base o;
                        if (ref.at(p) >= 0 && molecule_base(s, f, n, p, true, o) && o.allele == ref.at(p))
                            one(p, o.code, o.read->reverse, plain_of(*o.read), o.read->second);
                    }
                },
                [](int64_t) {});
        const Read* mate[2] = {f->a, f->b};
        for (int m = 0; m < 2; ++m)
            if (mate[m]) {
                int from = INT32_MAX, to = -1;  // the read's bases there
                for (uint32_t i = mate[m]->block[0]; i < mate[m]->block[1]; ++i) {
                    const Block& b = s.blocks[i];
                    const int64_t p = mate[m]->start + b.ref, x = std::max(lo, p), y = std::min(hi, p + b.length);
                    if (x >= y) continue;
                    from = std::min(from, static_cast<int>(b.query + x - p));
                    to = std::max(to, static_cast<int>(b.query + y - p));
                }
                if (to > from) describe(s, *mate[m], code_of[m], from, to);
            }
        // the bases of one read, [from, to) of a block, a whole stretch at a time
        const auto alone = [&](int m, const Block& b, int64_t from, int64_t to) {
            const Read& r = *mate[m];
            const int64_t shift = b.query - b.ref - r.start;
            const uint32_t* k = code_of[m].data();
            const int8_t* rb = ref.code.data() - ref.start;
            const int16_t* around = plain_context.data() + r.reverse;
            uint64_t* plain = plain_of(r);
            const int flip = r.reverse ? 3 : 0;  // complement: 3 - x == x ^ 3
            uint32_t d = r.diff[0];
            while (d < r.diff[1] && r.start + s.diffs[d].ref < from) ++d;
            for (int64_t p = from; p < to; ++p) {
                if (d < r.diff[1] && r.start + s.diffs[d].ref == p) {  // not the reference
                    ++d;
                    continue;
                }
                const int x = rb[p];
                if (x < 0) continue;
                const uint32_t c = k[p + shift];
                const size_t i = in(p);
                if (flag[i] || around[i * 2] < 0) {
                    one(p, c, r.reverse, plain, r.second);
                    continue;
                }
                if (c >> 3 != recent) {  // an ordinary matching base
                    recent = c >> 3;
                    block = &codes.at(c);
                }
                block->add(c & 7, static_cast<size_t>(x));
                ++plain[(static_cast<size_t>(x ^ flip) * 256 + static_cast<size_t>(around[i * 2])) * 8 + (c & 7)];
            }
        };
        for (int m = 0; m < 2; ++m)
            if (mate[m])
                for (uint32_t i = mate[m]->block[0]; i < mate[m]->block[1]; ++i) {
                    const Block& b = s.blocks[i];
                    int64_t from = std::max(lo, mate[m]->start + b.ref);
                    const int64_t to = std::min(hi, mate[m]->start + b.ref + b.length);
                    const Read* other = mate[1 - m];
                    if (other)
                        for (uint32_t j = other->block[0]; j < other->block[1] && from < to;
                             ++j) {  // leave out what the mate covers too
                            const int64_t x = other->start + s.blocks[j].ref, y = x + s.blocks[j].length;
                            if (y <= from || x >= to) continue;
                            if (from < x) alone(m, b, from, x);
                            if (m == 0)
                                for (int64_t p = std::max(from, x); p < std::min(to, y); ++p)
                                    both(s, mate, p, one, plain_of);
                            from = std::max(from, y);
                        }
                    if (from < to) alone(m, b, from, to);
                }
    }
    template <class One, class Plain>
    void both(const ReadSet& s, const Read* const* mate, int64_t p, One&& one,
              Plain&& plain_of) {  // a position both mates cover
        Base x, y;
        const int rb = ref.at(p);
        const bool a = read_base(s, mate[0], p, x), b = read_base(s, mate[1], p, y);
        if (rb < 0 || (!a && !b)) return;
        const int v = a && b ? better_mate(x, y) : b;
        if (v < 0) return;
        const Base &o = v ? y : x, &other = v ? x : y;
        if (o.allele != rb) return;
        uint32_t c = code_of[v][static_cast<size_t>(o.query)];
        if (a && b && x.allele == y.allele) c = merge_codes(c, code_of[1 - v][static_cast<size_t>(other.query)]);
        one(p, c, o.read->reverse, plain_of(*o.read), o.read->second);
    }

    // germline heterozygous sites: how unevenly the two alleles spread over the levels of each covariate, beyond chance
    void het_unevenness() {
        for (int w = 0; w < 2; ++w)
            for (const Levels& x : het_levels[w]) {
                const auto cell = [&](int ax, int l, int alt) {
                    return static_cast<double>(x[static_cast<size_t>((ax * kMaxLevels + l) * 2 + alt)]);
                };
                const double k = cell(kStrand, 0, 1) + cell(kStrand, 1, 1),
                             m = cell(kStrand, 0, 0) + cell(kStrand, 1, 0), t = k + m;
                if (k < 2 || m < 2) continue;
                for (int ax = 0; ax < kAxes; ++ax) {
                    double chi = 0;
                    int used = 0;
                    for (int l = 0; l < kLevels[ax]; ++l) {
                        const double a = cell(ax, l, 1), r = cell(ax, l, 0);
                        if (a + r <= 0) continue;
                        ++used;
                        const double e = k * (a + r) / t;
                        chi += (a - e) * (a - e) / e;
                    }
                    if (used < 2) continue;
                    const double chance = (used - 1) * m / (t - 1);
                    out.het_excess[w][ax][0].add(chi - chance);
                    out.het_excess[w][ax][1].add(chance * 2 / (1 / k + 1 / m));
                }
            }
    }

    int locus_cell(int64_t p) {
        const uint32_t d = total(counts[0][at(p)]) + total(counts[1][at(p)]), low = poorly_mapped[in(p)];
        const int g = gap_cover[at(p)],
                  gaps = g == 0              ? 0
                         : g < .05 * 1.0 * d ? 1
                                             : 2,
                  mapping = low == 0              ? 0
                            : low <= .1 * 1.0 * d ? 1
                            : low * 2 <= d        ? 2
                                                  : 3;
        return (repeat_at(p) * 3 + gaps) * 4 + mapping;
    }
    int copies_near(int64_t p, const int8_t* haplotype) const {
        const int64_t a = std::max(ref.start, p - copy_reach()), b = std::min(ref.end(), a + 2 * copy_reach() + 1);
        return copy_mark(ref.code.data() + (a - ref.start), b - a, haplotype);
    }
    int need(int w, int64_t p) const {
        const uint32_t d = total(counts[w][at(p)]);
        if (d <= 16000) return needed[static_cast<size_t>(w)][static_cast<size_t>(depth_bin(d))];
        auto& cache = high_need_cache_[static_cast<size_t>(w)];
        auto it = cache.find(d);
        if (it == cache.end())
            it = cache.emplace(d, chance_limit(static_cast<double>(d) * believed_rate[static_cast<size_t>(w)], 150.0, d)).first;
        return static_cast<int>(it->second);
    }  // molecules with believed bases that a candidate has
    // candidates: every allele with enough support in either library; and the callable positions
    void candidates() {
        chosen.assign(length, 0);
        std::vector<uint32_t> callable_here(
            static_cast<size_t>(((iv.end - 1) >> kPlaceBits) - (iv.start >> kPlaceBits) + 1), 0);
        for (int64_t p = iv.start; p < iv.end; ++p) {
            const size_t i = in(p);
            const int rb = ref.at(p);
            if (rb < 0) continue;
            for (int w = 0; w < 2; ++w)
                tot.matching[w][rb == 1 || rb == 2] += counts[w][at(p)][static_cast<size_t>(rb)];
            const uint32_t dt = total(counts[0][at(p)]), dn = total(counts[1][at(p)]);
            if (dt >= callable_depth() && (!has_normal || dn >= callable_depth())) {
                ++tot.callable;
                ++callable_here[static_cast<size_t>((p >> kPlaceBits) - (iv.start >> kPlaceBits))];
                ++tot.depth[static_cast<size_t>(depth_bin(dt) * kDepthBins + depth_bin(dn))];
                ++tot.cell[static_cast<size_t>(locus_cell(p))];
                const int64_t p_sym = (ref.chrom_len > 0 && p < ref.chrom_len) ? std::min(p, ref.chrom_len - 1 - p) : p;
                if (p_sym % stride == 0) probes.push_back(p);
                if (p_sym % stride == 0 && p - kHaplotype >= ref.start &&
                    ref.at(p + kHaplotype) >= 0) {  // how often a random allele finds itself nearby (all 3 alt bases -> complement-invariant!)
                    std::array<int8_t, 2 * kHaplotype + 1> h;
                    std::copy_n(ref.code.data() + (p - kHaplotype - ref.start), h.size(), h.data());
                    const size_t rep_off = static_cast<size_t>(repeat_at(p) * 3);
                    for (int alt_b = 0; alt_b < 4; ++alt_b) {
                        if (alt_b == rb) continue;
                        h[kHaplotype] = static_cast<int8_t>(alt_b);
                        ++tot.copy[rep_off + static_cast<size_t>(copies_near(p, h.data()))];
                    }
                }
            }
            if (good[0][i] == Credible{} && good[1][i] == Credible{}) continue;
            for (int a = 0; a < 4; ++a) {
                if (a == rb || (good[0][i][static_cast<size_t>(a)] < static_cast<uint32_t>(need(0, p)) &&
                                good[1][i][static_cast<size_t>(a)] < static_cast<uint32_t>(need(1, p))))
                    continue;
                Draft d;
                Site& s = d.site;
                s.pos = static_cast<int32_t>(p);
                s.ref = static_cast<uint8_t>(rb);
                s.alt = static_cast<uint8_t>(a);
                s.cls = static_cast<uint8_t>(pyrimidine_class(rb, a));
                if (const int g = germline[at(p)]; g >= 0 && g != a) s.other = static_cast<uint8_t>(g);
                for (int rev = 0; rev < 2; ++rev) s.ctx[rev] = static_cast<int16_t>(std::max(0, context(p, a, rev)));
                s.group = static_cast<uint8_t>(std::max(context_group(s.ctx[0]), context_group(s.ctx[1])));
                s.cell = static_cast<uint8_t>(locus_cell(p));
                d.vote.assign(2 * kHaplotype + 1, {0, 0, 0, 0});
                chosen[i] = static_cast<uint8_t>(chosen[i] | 1 << a);
                draft.push_back(std::move(d));
            }
        }
        {
            const size_t wlen = static_cast<size_t>(std::max<int64_t>(0, iv.end - iv.start));
            if (wlen > 0 && !sets[0].reads.empty()) {
                std::vector<int32_t> dp_diff(wlen + 1, 0);
                std::vector<std::array<uint16_t, 4>> alt_c(wlen, {0, 0, 0, 0});
                const size_t nb_all = sets[0].blocks.size(), nd_all = sets[0].diffs.size();
                for (const Read& r : sets[0].reads) {
                    if (r.mapq < 25) continue;
                    const uint32_t b_hi = static_cast<uint32_t>(std::min<size_t>(r.block[1], nb_all));
                    for (uint32_t bi = r.block[0]; bi < b_hi; ++bi) {
                        const Block& bl = sets[0].blocks[bi];
                        const int64_t bs = std::max(iv.start, r.start + bl.ref);
                        const int64_t be = std::min(iv.end, r.start + bl.ref + bl.length);
                        if (be > bs) {
                            dp_diff[static_cast<size_t>(bs - iv.start)] += 1;
                            dp_diff[static_cast<size_t>(be - iv.start)] -= 1;
                        }
                    }
                    const uint32_t d_hi = static_cast<uint32_t>(std::min<size_t>(r.diff[1], nd_all));
                    for (uint32_t di = r.diff[0]; di < d_hi; ++di) {
                        const Diff& df = sets[0].diffs[di];
                        const int64_t pos = r.start + df.ref;
                        if (pos >= iv.start && pos < iv.end && df.allele >= 0 && df.allele < 4) {
                            auto& slot = alt_c[static_cast<size_t>(pos - iv.start)][static_cast<size_t>(df.allele)];
                            if (slot < 65535) ++slot;
                        }
                    }
                }
                uint64_t win_cov_k2 = 0, win_cnt_k2 = 0;
                int32_t cur_dp = 0;
                for (size_t j = 0; j < wlen; ++j) {
                    cur_dp += dp_diff[j];
                    if (cur_dp < 10) continue;
                    const int rb = ref.at(iv.start + static_cast<int64_t>(j));
                    if (rb < 0) continue;
                    ++win_cov_k2;
                    const uint32_t d0 = static_cast<uint32_t>(cur_dp);
                    for (int a0 = 0; a0 < 4; ++a0)
                        if (a0 != rb && alt_c[j][static_cast<size_t>(a0)] >= 2 &&
                            static_cast<uint32_t>(alt_c[j][static_cast<size_t>(a0)]) * 4 < d0)
                            ++win_cnt_k2;
                }
                if (win_cov_k2 >= 100)
                    tot.chunk_k2_rates.push_back(static_cast<double>(win_cnt_k2) / static_cast<double>(win_cov_k2));
            }
        }
        for (size_t k = 0; k < callable_here.size(); ++k)
            if (callable_here[k] > 0) out.place[(iv.start >> kPlaceBits) + static_cast<int64_t>(k)] += callable_here[k];
    }

    // mismatches that too few molecules repeat to be an event, outside the candidate alleles
    void lone_errors() {
        for (int w = 0; w < 2; ++w)
            for (const Miss& m : miss[w]) {
                const size_t i = static_cast<size_t>(m.at);
                const int64_t p = iv.start + m.at;
                const auto& c = counts[w][at(p)];
                const uint32_t k = c[m.allele], d = total(c);
                if (germline[at(p)] >= 0 || (chosen[i] >> m.allele & 1) || (k >= lone_share() * d && k >= 3))
                    continue;  // where the person carries another base, errors are not those of the reference's
                const int rb = ref.at(p);
                const bool rev = level(m.code, kStrand);
                ++tot.codes[w].errors[m.code * 12 + static_cast<uint32_t>(substitution(rb, m.allele))];
                const int x = context(p, m.allele, rev);
                if (x >= 0)
                    ++tot.errors[w][context_cell(second_read(m.code), rev, rb, m.allele, x, level(m.code, kBaseQ))];
            }
    }

    // all molecules at the candidate sites
    void probe() {
        const size_t first = out.probe.size();
        for (const int64_t p : probes) {
            Probe x;
            x.cell = static_cast<uint8_t>(locus_cell(p));
            out.probe.push_back(x);
        }
        if (!probes.empty())
            for (int w = 0; w < 2; ++w)
                each_molecule(w, [&](const Fragment* f, int n) {
                    int64_t from = INT64_MAX, to = 0;
                    for (int j = 0; j < n; ++j) {
                        from = std::min(from, f[j].start());
                        to = std::max(to, f[j].end());
                    }
                    for (auto it = std::lower_bound(probes.begin(), probes.end(), from); it != probes.end() && *it < to;
                         ++it) {
                        Base o;
                        if (!molecule_base(sets[w], f, n, *it, true, o)) continue;
                        Probe& x = out.probe[first + static_cast<size_t>(it - probes.begin())];
                        for (int ax = 0; ax < kAxes; ++ax) {
                            uint16_t& c = x.n[static_cast<size_t>(ax)][static_cast<size_t>(level(o.code, ax))];
                            c = static_cast<uint16_t>(std::min(65535, c + 1));
                        }
                    }
                });
    }
    // The same allele can be seen by every molecule in a dense pileup. Store
    // its quality codes only until that page has been counted and sorted. The
    // molecule list and the order of additions within each site do not change.
    struct PosGroup {
        int32_t pos;
        uint32_t d_lo, d_hi;
    };
    void collect() {
        for (auto first = draft.begin(), last = first; first != draft.end(); first = last) {
            size_t observations = 0;
            do {
                const size_t pos = at(last->site.pos);
                for (const auto& library : counts) observations += total(library[pos]);
                ++last;
            } while (last != draft.end() && observations < 4 * kWindowBases);
            collect_page(first, last);
        }
    }
    // A pile-up has many molecules at every one of many candidates. Threads that have run out of tasks help with them,
    // some positions each. What a site is told does not depend on who asks
    void collect_page(std::vector<Draft>::iterator first, std::vector<Draft>::iterator last) {
        constexpr size_t kPart = size_t{1} << 16;  // observations
        std::vector<PosGroup> pos_groups;
        pos_groups.reserve(static_cast<size_t>(last - first));
        std::vector<size_t> part{0};
        size_t observations = 0;
        for (uint32_t i = 0, n_d = static_cast<uint32_t>(last - first); i < n_d;) {
            const int32_t p = (first + i)->site.pos;
            uint32_t j = i + 1;
            while (j < n_d && (first + j)->site.pos == p) ++j;
            pos_groups.push_back({p, i, j});
            for (const auto& library : counts) observations += (j - i) * total(library[at(p)]);
            if (observations >= kPart) part.push_back(pos_groups.size()), observations = 0;
            i = j;
        }
        if (part.back() != pos_groups.size()) part.push_back(pos_groups.size());
        const size_t parts = part.size() - 1;
        std::vector<GroupBytes> bytes(parts);
        std::exception_ptr failure;
        for (size_t k = 0; k < parts; ++k) {
            NOISE_OMP(omp task firstprivate(k) shared(pos_groups, part, bytes, failure, first, last) if (parts > 1))
            {
                try {
                    gather(first, pos_groups, part[k], part[k + 1]);
                    settle(first + pos_groups[part[k]].d_lo, first + pos_groups[part[k + 1] - 1].d_hi, bytes[k]);
                } catch (...) {
                    NOISE_OMP(omp critical(noise_page))
                    failure = std::current_exception();
                }
            }
        }
        NOISE_OMP(omp taskwait)
        if (failure) std::rethrow_exception(failure);
        for (size_t k = 0; k < parts; ++k) {
            const uint32_t from = static_cast<uint32_t>(out.groups.size());
            out.groups.insert(out.groups.end(), bytes[k].begin(), bytes[k].end());
            GroupBytes().swap(bytes[k]);
            if (out.groups.size() > UINT32_MAX) throw std::length_error("molecule groups exceed addressable window");
            for (uint32_t i = pos_groups[part[k]].d_lo; i < pos_groups[part[k + 1] - 1].d_hi; ++i) {
                Site& s = (first + i)->site;
                for (int w = 0; w < 2; ++w) {
                    s.event[w] = s.credible[w] >= need(w, s.pos);
                    for (uint32_t& x : s.at[w]) x += from;
                }
                out.sites.push_back(s);
                *(first + i) = Draft{};
            }
        }
    }
    // what every molecule shows at the candidates of some positions of the page
    void gather(std::vector<Draft>::iterator first, const std::vector<PosGroup>& pos_groups, size_t pg_from, size_t pg_to) const {
        std::vector<uint32_t> code_of[2];
        const auto mine = pos_groups.begin() + static_cast<std::ptrdiff_t>(pg_from), mine_end = pos_groups.begin() + static_cast<std::ptrdiff_t>(pg_to);
        for (int w = 0; w < 2; ++w)
            each_molecule(w, [&](const Fragment* f, int n) {
                const ReadSet& s = sets[w];
                int64_t from = INT64_MAX, to = 0;
                for (int j = 0; j < n; ++j) {
                    from = std::min(from, f[j].start());
                    to = std::max(to, f[j].end());
                }
                auto pg = std::lower_bound(pos_groups.begin(), pos_groups.end(), from,
                                           [](const PosGroup& g, int64_t p) { return g.pos < p; });
                auto pg_end = std::lower_bound(pg, pos_groups.end(), to,
                                               [](const PosGroup& g, int64_t p) { return g.pos < p; });
                const auto within = pg_end - pg;
                pg = std::max(pg, mine);
                pg_end = std::min(pg_end, mine_end);
                if (pg >= pg_end) return;
                const bool predesc = (n == 1 && within >= 24 &&
                                      (!f->a || f->a->length <= 1024) && (!f->b || f->b->length <= 1024));
                if (predesc) {
                    if (f->a) describe(s, *f->a, code_of[0], f->a->origin, f->a->origin + f->a->kept);
                    if (f->b) describe(s, *f->b, code_of[1], f->b->origin, f->b->origin + f->b->kept);
                }
                for (; pg != pg_end; ++pg) {
                    const int64_t p = pg->pos;
                    Base o;
                    bool has_obs = false;
                    if (predesc) {
                        Base x, y;
                        const bool first_ok = read_base(s, f->a, p, x), second_ok = read_base(s, f->b, p, y);
                        if (first_ok || second_ok) {
                            const int wm = first_ok && second_ok ? better_mate(x, y) : second_ok;
                            if (wm >= 0) {
                                o = wm ? y : x;
                                o.code = code_of[wm][static_cast<size_t>(o.query)];
                                if (first_ok && second_ok) {
                                    o.quality = std::max(x.quality, y.quality);
                                    if (x.allele == y.allele) {
                                        const Base& other = wm ? x : y;
                                        o.code = merge_codes(o.code, code_of[1 - wm][static_cast<size_t>(other.query)]);
                                    }
                                }
                                has_obs = true;
                            }
                        }
                    } else {
                        has_obs = molecule_base(s, f, n, p, true, o);
                    }
                    if (!has_obs) {
                        uint32_t lcode = 0;
                        bool lacks = false;
                        if (predesc) {
                            const Read* mates[2] = {f->a, f->b};
                            for (int mi = 0; mi < 2 && !lacks; ++mi) {
                                const Read* r = mates[mi];
                                if (!r || p < r->start || p >= r->end) continue;
                                for (uint32_t k = r->gap[0]; k < r->gap[1]; ++k) {
                                    const Gap& g = s.gaps[k];
                                    const int64_t gf = g.position();
                                    if (gf > p) break;
                                    if ((g.key() & 1) || p >= g.until()) continue;
                                    Base x, y;
                                    if (read_base(s, f->a, p, x) || read_base(s, f->b, p, y)) { lacks = false; mi = 2; break; }
                                    lcode = code_of[mi][static_cast<size_t>(std::max(0, g.query - 1))];
                                    lacks = true;
                                    break;
                                }
                            }
                        } else {
                            lacks = lacks_base(s, f, n, p, lcode);
                        }
                        if (lacks) {
                            for (uint32_t di = pg->d_lo; di < pg->d_hi; ++di)
                                (first + di)->ref[w].push_back(lcode);
                        }
                        continue;
                    }
                    for (uint32_t di = pg->d_lo; di < pg->d_hi; ++di) {
                        auto it = first + di;
                        Site& q = it->site;
                        if (o.allele != q.alt) {  // the reference, or something else: not the allele
                            q.o[w] += o.allele != q.ref;
                            it->ref[w].push_back(o.code);
                            continue;
                        }
                        it->alt[w].push_back(o.code);
                        q.credible[w] += level(o.code, kBaseQ) >= believed[static_cast<size_t>(w)];
                        if (w == 0) {
                            ++(o.read->reverse ? q.rev : q.fwd);
                            ++(o.read->f1r2 ? q.f1r2 : q.f2r1);
                        }
                        for (int z = std::max(-kHaplotype, -o.query);
                             z <= std::min(kHaplotype, o.read->length - 1 - o.query); ++z) {
                            const int x = s.base(*o.read, o.query + z);
                            if (x >= 0) ++it->vote[static_cast<size_t>(z + kHaplotype)][static_cast<size_t>(x)];
                        }
                    }
                }
            });
    }
    // the haplotype around every candidate, and its molecules by what they tell
    void settle(std::vector<Draft>::iterator first, std::vector<Draft>::iterator last, GroupBytes& bytes) const {
        for (auto it = first; it != last; ++it) {
            Draft& d = *it;
            Site& s = d.site;
            std::array<int8_t, 2 * kHaplotype + 1> h;
            h.fill(-1);
            for (int z = 0; z <= 2 * kHaplotype; ++z) {
                const auto& v = d.vote[static_cast<size_t>(z)];
                int b = std::max(0, ref.at(s.pos + z - kHaplotype));
                for (int k = 0; k < 4; ++k)
                    if (v[static_cast<size_t>(k)] > v[static_cast<size_t>(b)]) b = k;
                if (v[static_cast<size_t>(b)] > 0) h[static_cast<size_t>(z)] = static_cast<int8_t>(b);
            }
            s.copy = static_cast<uint8_t>(copies_near(s.pos, h.data()));
            for (int w = 0; w < 2; ++w) {
                s.k[w] = static_cast<int>(d.alt[w].size());
                s.r[w] = static_cast<int>(d.ref[w].size());
                s.at[w][0] = static_cast<uint32_t>(bytes.size());
                add_groups(bytes, d.alt[w]);
                s.at[w][1] = static_cast<uint32_t>(bytes.size());
                add_groups(bytes, d.ref[w]);
                s.at[w][2] = static_cast<uint32_t>(bytes.size());
                std::vector<uint32_t>().swap(d.alt[w]);
                std::vector<uint32_t>().swap(d.ref[w]);
            }
        }
    }
};

// ---------------------------------------------------------------------------------------------------------------- the
// whole callable region compressed bytes that hold the alignments of an interval, as the index has them; 0 if it does
// not (CRAM)
inline int64_t stored_bytes(const Alignments& a, const Interval& iv) {
    if (!a.header || !a.index) return 0;
    const int tid = bam_name2id(a.header.get(), iv.chrom.c_str());
    if (tid < 0) return 0;
    const Handle<hts_itr_t> it(sam_itr_queryi(a.index.get(), tid, iv.start, iv.end));
    int64_t n = 0;
    if (it && !it->is_cram)
        for (int i = 0; i < it->n_off; ++i)
            n += static_cast<int64_t>(it->off[i].v >> 16) - static_cast<int64_t>(it->off[i].u >> 16);
    return n;
}
struct Worker {  // every thread opens its own files
    Alignments tumour, normal;
    Handle<faidx_t> fasta;
    Occurrences live;
    Stream stream[2];
    ReadSet reads[2];
    Reference ref;
    std::vector<int32_t> step;
    Worker(const std::string& t, const std::string& m, const std::string& f, const Alignments* opened)
        : tumour(t, f, opened),
          normal(m, f, opened + 1),
          fasta(fai_load(f.c_str())),
          stream{Stream(tumour, live, 0, fasta.get()), Stream(normal, live, 1, fasta.get())} {
        if (!fasta) throw std::runtime_error("cannot open reference " + f);
    }
    // examines [first, last) of the windows, in order: neighbours are read in one go, a pile-up in as many pieces as it
    // takes to hold no more than kWindowBases of a library
    template <class Body>
    void go(const std::vector<Interval>& window, size_t first, size_t last, Body&& body) {
        for (size_t i = first, j; i < last; i = j) {
            for (j = i + 1; j < last && window[j].start - window[j - 1].end < kIndexCell; ++j) {}
            for (Stream& s : stream) s.seek(window[i].chrom, window[i].start, window[j - 1].end);
            for (size_t k = i; k < j; ++k)
                for (int64_t from = window[k].start, to; from < window[k].end; from = to) {
                    to = window[k].end;
                    for (Stream& s : stream) to = s.read_until(from, to, std::min(to, from + kShortest), kWindowBases);
                    const Interval iv{window[k].chrom, from, to};
                    ref.fetch(fasta.get(), iv.chrom, iv.start - kMargin, iv.end + kMargin);
                    const bool again = to < window[k].end || k + 1 < j;
                    for (int l = 0; l < 2; ++l) stream[l].take(iv, ref, reads[l], again);
                    body(iv);
                    // A gap key can be shared between libraries. Restore both
                    // buffers before either stream retires its last reference.
                    for (int l = 0; l < 2; ++l) stream[l].restore_buffer(reads[l]);
                    for (int l = 0; l < 2; ++l) stream[l].give_back(reads[l], again, kWindowBases);
                    if (!again) live.clear();
                }
        }
    }
};
struct Collected {
    Evidence evidence;
    DuplicateLaw law[2][kEnds];
    double molecules[2] = {0, 0}, joined[2] = {0, 0};  // counted in every window they touch
    bool barcoded = false;                             // molecules of the tumour carry barcodes: nothing is collected
    bool no_qual[2] = {false, false};
    bool unmarked_dups[2] = {false, false};
    double est_dup_rate[2] = {0.0, 0.0};
    double plain_del_rate = 1.2e-4;
    double median_chunk_k2_rate = 0.0;
};
// use: gets the evidence. First that of stretches of four million bases spread evenly over the regions, as many as hold
// `enough` candidate sites, or of everything; that is what a model learns from. Then, part by part, that of the rest of
// a large genome. Only one part is held at a time.
template <class F>
void collect(const std::string& tumour, const std::string& normal, const std::string& fasta,
             const std::vector<Interval>& regions, [[maybe_unused]] int threads, double enough, F&& use,
             const CnvBinTable* cnv_bins = nullptr) {
    const Alignments opened[2] = {Alignments(tumour, fasta), Alignments(normal, fasta)};
    struct Tiling {  // windows, and tasks of one or more of them: small intervals of one chromosome go together
        std::vector<Interval> window;
        std::vector<std::pair<size_t, size_t>> task;
        std::vector<int64_t> order;  // the largest tasks first, so that no thread is left with one at the end
        int64_t size() const { return static_cast<int64_t>(task.size()); }
    };
    const auto stored = [&](const Interval& iv) {
        return stored_bytes(opened[0], iv) + stored_bytes(opened[1], iv);
    };
    const auto tile = [&](int64_t length, bool weigh) {
        Tiling t;
        std::vector<uint8_t> alone;  // a piece of a pile-up is a task of its own
        for (const Interval& r : regions)
            for (int64_t s = r.start, e, step = length; s < r.end;
                 s = e) {  // cut at multiples of the length: whole cells of the alignment index are read
                // Pure genomic-coordinate tile boundaries (strictly independent of BGZF compression & .bai chunk layout)
                e = std::min(r.end, (s / step + 1) * step);
                t.window.push_back(Interval{r.chrom, s, e});
                alone.push_back(false);
                if (e % length == 0) step = length;
            }
        for (size_t i = 0; i < t.window.size();) {
            size_t j = i;
            int64_t bp = 0;
            while (j < t.window.size() && bp < length && (j == i || !(alone[i] || alone[j])) &&
                   t.window[j].chrom == t.window[i].chrom) {
                bp += t.window[j].end - t.window[j].start;
                ++j;
            }
            t.task.emplace_back(i, j);
            i = j;
        }
        t.order.resize(t.task.size());
        std::iota(t.order.begin(), t.order.end(), 0);
        if (!weigh) return t;
        std::vector<int64_t> weight;
        for (const auto& [i, j] : t.task)
            weight.push_back(stored({t.window[i].chrom, t.window[i].start, t.window[j - 1].end}));
        std::stable_sort(t.order.begin(), t.order.end(), [&](int64_t a, int64_t b) {
            return weight[static_cast<size_t>(a)] > weight[static_cast<size_t>(b)];
        });
        return t;
    };
    int64_t bases = 0;
    for (const Interval& r : regions) bases += r.end - r.start;
    const int64_t stride = std::max<int64_t>(
        1, std::min<int64_t>(bases, 200000000) /
               20000);  // the chance of a nearby copy is measured at about 20,000 positions, or at one in ten thousand
    std::string failure;
    std::atomic<uint64_t> d_fdup[2] = {}, d_rseq[2] = {}, d_noq[2] = {}, d_r1p[2] = {}, d_r1d[2] = {}, d_del1{0}, d_alnbp{0};
    std::atomic<int> spare{0};  // threads that are left without a task
    std::atomic<int> apart{0};  // windows that such threads work out. A pile-up's take much memory, so up to sixteen threads have none
    const int most_apart = std::max(0, threads - 16);
    const auto in_parallel = [&](const Tiling& tiles, const std::vector<int64_t>& which, bool look_for_barcodes,
                                 auto&& make, auto&& body,
                                 auto&& finish) {  // which: tasks, in the order in which they are begun
        const int64_t n = static_cast<int64_t>(which.size());
        const auto open = [&] {
            auto worker = std::make_unique<Worker>(tumour, normal, fasta, opened);
            worker->stream[0].look_for_barcodes = look_for_barcodes;
            for (Stream& s : worker->stream) {
                s.survey = look_for_barcodes;
                s.track_diag = !look_for_barcodes;
            }
            return worker;
        };
        spare = 0;
        NOISE_OMP(omp parallel num_threads(std::max(1, threads))) {
            bool ok = true;
            const auto guard = [&](auto&& f) {  // the first failure is reported after the loop
                try {
                    f();
                } catch (const std::exception& e) {
                    ok = false;
                    NOISE_OMP(omp critical(noise_failure))
                    if (failure.empty()) failure = e.what();
                }
            };
            std::unique_ptr<Worker> w;
            auto mine = make();
            guard([&] { w = open(); });
            NOISE_OMP(omp for schedule(dynamic, 1) nowait)
            for (int64_t i = 0; i < n; ++i) {
                const int64_t t = which[static_cast<size_t>(i)];
                if (ok)
                    guard([&] {
                        const auto [first, last] = tiles.task[static_cast<size_t>(t)];
                        w->go(tiles.window, first, last,
                              [&](const Interval& iv) { body(*w, iv, static_cast<size_t>(t), *mine); });
                    });
            }
            if (w && !look_for_barcodes) {
                for (int sl = 0; sl < 2; ++sl) {
                    d_fdup[sl].fetch_add(w->stream[sl].diag_fdup, std::memory_order_relaxed);
                    d_rseq[sl].fetch_add(w->stream[sl].diag_reads_seq, std::memory_order_relaxed);
                    d_noq[sl].fetch_add(w->stream[sl].diag_reads_no_qual, std::memory_order_relaxed);
                    d_r1p[sl].fetch_add(w->stream[sl].diag_r1_prop, std::memory_order_relaxed);
                    d_r1d[sl].fetch_add(w->stream[sl].diag_r1_dup, std::memory_order_relaxed);
                }
                d_del1.fetch_add(w->stream[0].diag_del1_ops, std::memory_order_relaxed);
                d_alnbp.fetch_add(w->stream[0].diag_aln_bp, std::memory_order_relaxed);
            }
            w.reset();
            NOISE_OMP(omp critical(noise_finish))
            guard([&] { finish(std::move(mine)); });
            ++spare;
        }
        if (!failure.empty()) throw std::runtime_error(failure);
        trim_heap_pages();
    };
    Collected out;
    out.evidence.has_normal = !normal.empty();
    // 1: are fragments with identical coordinates copies? Measured on some hundred stretches of 16 kb
    const Tiling probe = tile(kIndexCell, false);
    const int64_t skip = std::max<int64_t>(1, probe.size() / static_cast<int64_t>(300));
    std::vector<int64_t> probes;
    for (int64_t t = 0; t < probe.size(); ++t)
        if (std::min(t, probe.size() - 1 - t) % skip == 0) probes.push_back(t);
    std::vector<std::array<PairCounts, kEnds>> pairs[2];
    const size_t stretches = probes.size();
    for (auto& p : pairs) p.resize(stretches);
    struct Seen {
        int64_t span[2] = {0, 0}, bases[2][8] = {}, wrong[2][8] = {};
        Wrong any[2];
    };  // by library: positions spanned by reads; by base quality, bases, and mismatches among them that few others
        // share; the same for all of them
    std::vector<Seen> seen(stretches);
    struct Scratch {
        std::array<Counts, 2> counts;
        int64_t reads = 0, barcoded = 0;
    };
    int64_t reads = 0, barcoded = 0;
    in_parallel(
        probe, probes, true, [] { return std::make_unique<Scratch>(); },
        [&](Worker& w, const Interval& iv, size_t task, Scratch& mine_) {
            std::array<Counts, 2>& c = mine_.counts;
            mine_.reads = w.stream[0].reads;
            mine_.barcoded = w.stream[0].barcoded;
            const size_t t = static_cast<size_t>(
                std::lower_bound(probes.begin(), probes.end(), static_cast<int64_t>(task)) - probes.begin());
            std::vector<Fragment> f[2];
            Counter counter;
            for (int l = 0; l < 2; ++l) {
                f[l] = fragments_of(w.reads[l]);
                c[static_cast<size_t>(l)].assign(static_cast<size_t>(iv.end - iv.start), Count{});
                counter.begin(static_cast<size_t>(iv.end - iv.start));
                for (const Fragment& x : f[l])
                    counter.add(w.reads[l], &x, 1, iv.start, iv.end, w.ref, c[static_cast<size_t>(l)]);
                counter.end(iv.start, w.ref, c[static_cast<size_t>(l)]);
            }
            Wrong any[2];
            for (size_t l = 0; l < 2; ++l) {
                any[l] = wrong_bases(c[l], iv.start, w.ref);
                seen[t].any[l] += any[l];
            }
            const size_t hl = normal.empty() ? 0 : 1;
            const auto het = het_sites(c[hl], iv.start, w.ref, iv.start, iv.end, any[hl].rate());
            PairCounts mine[2][kEnds];
            for (int l = 0; l < 2; ++l) count_pairs(w.reads[l], f[l], het, w.ref, mine[l]);
            count_shifted(f, mine);
            compare_libraries(w.reads, f, c.data(), w.ref, iv.start, iv.end, mine);
            for (int l = 0; l < 2; ++l)
                for (size_t e = 0; e < kEnds; ++e) pairs[l][t][e] += mine[l][e];
            Outline outline;
            for (size_t l = 0; l < 2; ++l) {
                for (const Read& r : w.reads[l].reads) {
                    seen[t].span[l] += r.end - r.start;
                    uint32_t of[256] = {};
                    for (size_t q = 0; q < static_cast<size_t>(r.length); ++q) ++of[r.phred()[q]];
                    for (int q = 0; q < 256; ++q)
                        if (of[q]) seen[t].bases[l][quality_level(q)] += of[q];
                }
                for (const Fragment& x : f[l])
                    outline.differences(w.reads[l], &x, 1, iv.start, iv.end, [&](int64_t p) {
                        Base b;
                        if (w.ref.at(p) < 0 || fragment_base(w.reads[l], x.a, x.b, p, false, b) <= 0 ||
                            b.allele == w.ref.at(p))
                            return;
                        const auto& here = c[l][static_cast<size_t>(p - iv.start)];
                        seen[t].wrong[l][quality_level(b.quality)] +=
                            here[static_cast<size_t>(b.allele)] < lone_share() * total(here);
                    });
            }
        },
        [&](std::unique_ptr<Scratch> s) {
            reads += s->reads;
            barcoded += s->barcoded;
        });
    if (barcoded * 20 >= std::max<int64_t>(1, reads)) {
        out.barcoded = true;
        use(out);
        return;
    }
    double c[2][kEnds];
    PairCounts sum[2][kEnds];
    for (size_t w = 0; w < 2; ++w)
        for (size_t e = 0; e < kEnds; ++e) {
            for (const auto& p : pairs[w]) sum[w][e] += p[e];
        }
    const double shared = one_library(sum[0][kSameEnds], sum[1][kSameEnds]);
    for (int w = 0; w < 2; ++w)
        for (int e = 0; e < kEnds; ++e) {
            out.law[w][e] = fit_duplicate_law(sum[w][e], shared, e);
            c[w][e] = out.law[w][e].c;
        }
    // 2: molecules, tables and candidate alleles
    int64_t probed = 0;
    Seen all;
    for (const Seen& x : seen)
        for (int l = 0; l < 2; ++l) {
            all.span[l] += x.span[l];
            all.any[l] += x.any[l];
            for (int q = 0; q < 8; ++q) {
                all.bases[l][q] += x.bases[l][q];
                all.wrong[l][q] += x.wrong[l][q];
            }
        }
    for (const int64_t t : probes)
        for (size_t i = probe.task[static_cast<size_t>(t)].first; i < probe.task[static_cast<size_t>(t)].second; ++i)
            probed += probe.window[i].end - probe.window[i].start;
    // Which bases to believe. Independent mistakes alone may make candidates of one position in fifty: the more bases a
    // library believes, the more molecules a candidate needs. Taken is the base quality with the best balance: the
    // share of somatic variants found, over all fractions at the library's mean depth, less the share of positions
    // examined for mistakes alone.
    for (size_t l = 0; l < 2; ++l) {
        Evidence& e = out.evidence;
        const double any = static_cast<double>(std::accumulate(all.bases[l], all.bases[l] + 8, int64_t{0})),
                     mean = all.any[l].all / static_cast<double>(std::max<int64_t>(1, probed)), budget = 3 * 50;
        double share = 0, rate[8] = {}, best = -1;  // of the bases of a quality or better: their share, and how many bases
                                                    // of the library are such mistakes
        int q = 1;
        if (any > 0) {
            for (int b = 7; b >= 1; --b) {
                share += static_cast<double>(all.bases[l][b]) / std::max(1.0, any);
                rate[b] =
                    (b < 7 ? rate[b + 1] : 0) + static_cast<double>(all.wrong[l][b]) / std::max(1.0, all.any[l].all) / 3;
                const int need =
                    static_cast<int>(chance_limit(mean * rate[b], budget, static_cast<uint32_t>(std::max(2.0, mean))));
                double found = 0;
                for (double f : kF) found += (1 - fewer(mean * share * f, need)) / static_cast<double>(kGrid);
                const double balance = found - 3 * (1 - fewer(mean * rate[b], need));
                if (balance > best) best = balance, q = b;
            }
        }
        e.believed[l] = q;
        e.error[l] = all.any[l].rate();
        e.believed_rate[l] = rate[q];
        for (int b = 0; b < kDepthBins; ++b)
            e.need[l][static_cast<size_t>(b)] = static_cast<uint8_t>(std::min<uint32_t>(
                255, chance_limit(bin_depth(b) * rate[q], budget, static_cast<uint32_t>(bin_depth(b)))));
    }
    uint64_t every[2];  // matching bases are plentiful: about 200 million per library tell how often each kind occurs,
                        // from evenly spread pieces of the genome
    for (size_t l = 0; l < 2; ++l)
        every[l] = static_cast<uint64_t>(
            std::max(1.0, static_cast<double>(all.span[l]) / static_cast<double>(std::max<int64_t>(1, probed)) *
                              static_cast<double>(bases) / 2e8));
    const Tiling tiles = tile(6 * kIndexCell, true);
    const int64_t n = tiles.size();
    struct Chunk : WindowEvidence {
        bool apart = false;  // of one window, by another thread
        void seal() {        // gives back the room it did not need
            groups.shrink_to_fit();
            journal.seal(sites);
        }
    };
    std::vector<std::deque<Chunk>> part(static_cast<size_t>(n));  // in the order of their windows
    // Release each reader and its counters as soon as it has finished its work.
    // Integer evidence can be added in arrival order, before conversion to the
    // floating point values used in the model. Context corrections use unsigned
    // modular subtraction, just as within a single reader.
    using CodeCounts = std::unordered_map<uint32_t, std::array<uint64_t, 16>>;
    struct Bank {  // of one part of the genome that is learned from or judged at a time
        std::mutex guard;
        std::vector<int64_t> now;  // the tasks whose evidence is held
        std::unique_ptr<Totals> totals;
        CodeCounts codes[2];
    };
    const auto add = [](auto& to, const auto& from) {
        for (size_t i = 0; i < from.size(); ++i) to[i] += from[i];
    };
    const auto combine = [&](Bank& to, const Totals& t) {
        const std::scoped_lock lock(to.guard);
        auto& bank = to.totals;
        auto& codes = to.codes;
        if (!bank) bank = std::make_unique<Totals>();
        bank->callable += t.callable;
        bank->chunk_k2_rates.insert(bank->chunk_k2_rates.end(), t.chunk_k2_rates.begin(), t.chunk_k2_rates.end());
        add(bank->depth, t.depth);
        add(bank->cell, t.cell);
        add(bank->copy, t.copy);
        for (int w = 0; w < 2; ++w) {
            bank->molecules[w] += t.molecules[w];
            bank->joined[w] += t.joined[w];
            bank->bases_over[w] += t.bases_over[w];
            bank->covered[w] += t.covered[w];
            for (size_t i = 0; i < 2; ++i) bank->matching[w][i] += t.matching[w][i];
            for (size_t i = 0; i < kDistances; ++i) bank->shared[w][i] += t.shared[w][i];
            add(bank->bases[w], t.bases[w]);
            add(bank->plain[w], t.plain[w]);
            add(bank->errors[w], t.errors[w]);
            const CodeTable& k = t.codes[w];
            for (size_t b = 0; b < k.code.size(); ++b)
                for (uint32_t q = 0; q < 8; ++q) {
                    const auto& m = k.matches[b][q];
                    if (m[0] || m[1] || m[2] || m[3]) add(codes[w][(k.code[b] << 3) | q], m);
                }
            for (const auto& e : k.errors) codes[w][e.first / 12][4 + e.first % 12] += e.second;
        }
    };
    const Evidence head = out.evidence;
    struct Mine {
        Bank* of = nullptr;
        std::unique_ptr<Totals> totals;
    };
    const auto hand_over = [&](Mine& mine) {
        if (mine.of) {
            for (auto& table : mine.totals->codes) table.release_index();
            combine(*mine.of, *mine.totals);
        }
        mine.totals.reset();
        mine.of = nullptr;
    };
    std::vector<Bank*> bank_of(static_cast<size_t>(n), nullptr);  // of the tasks to be read
    const auto read = [&] {
        std::vector<int64_t> order;
        for (int64_t t : tiles.order)
            if (bank_of[static_cast<size_t>(t)]) order.push_back(t);
        in_parallel(
            tiles, order, false, [] { return std::make_unique<Mine>(); },
            [&](Worker& w, const Interval& iv, size_t t, Mine& own) {
                if (own.of != bank_of[t]) {
                    hand_over(own);
                    own.totals = std::make_unique<Totals>();
                    own.of = bank_of[t];
                }
                Totals& mine = *own.totals;
                if (cnv_bins != nullptr) {
                    cnv_bins->add_ref(iv.chrom, iv.start, iv.end, w.ref);
                    cnv_bins->add_reads(0, iv.chrom, iv.start, iv.end, w.reads[0]);
                    if (!normal.empty()) cnv_bins->add_reads(1, iv.chrom, iv.start, iv.end, w.reads[1]);
                    cnv_bins->add_depth(iv.chrom, iv.start, iv.end, w.reads[normal.empty() ? 0 : 1], w.step);
                }
                auto& chunk = part[t];
                // A pile-up is read by one thread, for a file is read in order. But what its windows show is worked out by
                // those that are left without a task, each with a copy of the reads
                if (spare.load(std::memory_order_relaxed) > 0 && apart.load(std::memory_order_relaxed) < most_apart) {
                    --spare;
                    ++apart;
                    struct Apart {
                        Interval iv;
                        Reference ref;
                        Occurrences events;
                        ReadSet reads[2];
                    };
                    const auto x = std::make_shared<Apart>();
                    x->iv = iv;
                    x->ref = w.ref;
                    for (size_t l = 0; l < 2; ++l) w.reads[l].copy_to(x->reads[l], x->events, l);
                    chunk.emplace_back();
                    Chunk* const to = &chunk.back();
                    to->apart = true;
                    Bank* const bank = own.of;
                    NOISE_OMP(omp task default(none) firstprivate(x, to, bank) shared(spare, apart, failure, c, every, head, stride, combine))
                    {
                        try {
                            Totals totals;
                            Window(x->iv, x->ref, x->reads, c, every, head, stride, totals, *to).examine();
                            to->seal();
                            for (auto& table : totals.codes) table.release_index();
                            combine(*bank, totals);
                        } catch (const std::exception& e) {
                            NOISE_OMP(omp critical(noise_failure))
                            if (failure.empty()) failure = e.what();
                        }
                        --apart;
                        ++spare;
                    }
                } else {
                    if (chunk.empty() || chunk.back().apart) chunk.emplace_back();
                    Window(iv, w.ref, w.reads, c, every, head, stride, mine, chunk.back()).examine();
                }
                if (iv.end == tiles.window[tiles.task[t].second - 1].end)
                    for (Chunk& x : chunk)
                        if (!x.apart) x.seal();
            },
            [&](std::unique_ptr<Mine> mine) { hand_over(*mine); });
        double sites = 0;
        for (int64_t t : order) {
            bank_of[static_cast<size_t>(t)]->now.push_back(t);
            bank_of[static_cast<size_t>(t)] = nullptr;
            for (const Chunk& x : part[static_cast<size_t>(t)]) sites += static_cast<double>(x.journal.records);
        }
        return sites;
    };
    const auto merge = [&](Bank& bank) {
        std::vector<int64_t>& now = bank.now;
        auto& codes = bank.codes;
        std::sort(now.begin(), now.end());
        out.evidence = head;
        Evidence& ev = out.evidence;
        auto t = std::move(bank.totals);
        if (!t) t = std::make_unique<Totals>();
        auto& base_sum = t->bases;
        const auto& plain = t->plain;
        ev.callable = static_cast<double>(t->callable);
        for (int sl = 0; sl < 2; ++sl) {
            const uint64_t rseq = d_rseq[sl].load(std::memory_order_relaxed);
            const uint64_t noq = d_noq[sl].load(std::memory_order_relaxed);
            const uint64_t fdup = d_fdup[sl].load(std::memory_order_relaxed);
            const uint64_t r1p = d_r1p[sl].load(std::memory_order_relaxed);
            const uint64_t r1d = d_r1d[sl].load(std::memory_order_relaxed);
            out.no_qual[sl] = (rseq > 0 && noq == rseq);
            const double dr = (r1p > 0) ? (static_cast<double>(r1d) / static_cast<double>(r1p)) : 0.0;
            out.est_dup_rate[sl] = dr;
            out.unmarked_dups[sl] = (!out.barcoded && fdup == 0 && r1p >= 1000 && dr >= 0.05);
        }
        const uint64_t abp = d_alnbp.load(std::memory_order_relaxed);
        out.plain_del_rate = (abp >= 1000) ? (static_cast<double>(d_del1.load(std::memory_order_relaxed)) / static_cast<double>(abp)) : 1.2e-4;
        if (!t->chunk_k2_rates.empty()) {
            std::vector<double> rks = t->chunk_k2_rates;
            std::sort(rks.begin(), rks.end());
            out.median_chunk_k2_rate = rks[rks.size() / 2];
        }
        add(ev.depth, t->depth);
        const auto& cell = t->cell;
        const auto& copy = t->copy;
        for (int w = 0; w < 2; ++w) {
            out.molecules[w] = static_cast<double>(t->molecules[w]);
            out.joined[w] = static_cast<double>(t->joined[w]);
            ev.span[w] = static_cast<double>(t->bases_over[w]) / std::max(1.0, out.molecules[w]);
            for (size_t i = 0; i < kDistances; ++i)
                ev.shared[w][i] = static_cast<double>(t->shared[w][i]) / std::max(1.0, static_cast<double>(t->covered[w]));
            add(ev.lib[w].ctx_errors, t->errors[w]);
        }
        double full[2][2] = {};
        for (int w = 0; w < 2; ++w) {
            uint64_t tallied[2] = {};
            for (const auto& x : codes[w])
                for (size_t a = 0; a < 4; ++a) tallied[a == 1 || a == 2] += x.second[a];
            for (int g = 0; g < 2; ++g)
                full[w][g] = tallied[g] ? static_cast<double>(t->matching[w][g]) / static_cast<double>(tallied[g]) : 1.0;
        }
        trim_heap_pages();
        for (int w = 0; w < 2; ++w) {
            for (int second = 0; second < 2; ++second)
                for (int r = 0; r < 4; ++r)
                    for (int a = 0; a < 4; ++a)
                        for (int x = 0; x < 256; ++x)
                            for (int q = 0; q < 8; ++q)
                                if (a != r)
                                    base_sum[w][context_cell(second, false, r, a, x, q)] +=
                                        plain[w][(static_cast<size_t>((second * 4 + r) * 256 + x)) * 8 +
                                                 static_cast<size_t>(q)];
            for (size_t i = 0; i < base_sum[w].size(); ++i) {
                const size_t r = i / (kContexts * 8) % 12 / 3;
                ev.lib[w].ctx_bases[i] += static_cast<double>(base_sum[w][i]) * full[w][r == 1 || r == 2];
            }
        }
        // every combination of covariates gets a number
        std::vector<Chunk*> chunk;
        for (int64_t t : now)
            for (Chunk& x : part[static_cast<size_t>(t)]) chunk.push_back(&x);
        const int64_t m = static_cast<int64_t>(chunk.size());
        std::vector<std::atomic<bool>> occurs(size_t{1} << kCodeBits);
    NOISE_OMP(omp parallel for schedule(dynamic, 8) num_threads(std::max(1, threads)))
    for (int64_t i = 0; i < m; ++i) {
        WindowEvidence& p = *chunk[static_cast<size_t>(i)];
        p.journal.open(p.sites);
        for (const Site& s : p.sites)
            for (int w = 0; w < 2; ++w) {
                GroupReader g(p.groups, s.at[w]);
                while (g.next())
                    if (!occurs[g.code].load(std::memory_order_relaxed))
                        occurs[g.code].store(true, std::memory_order_relaxed);
            }
    }
    for (const auto& of_library : codes)
        for (const auto& x : of_library) occurs[x.first] = true;
    std::vector<uint32_t> number(occurs.size(), 0);
    for (uint32_t kind = 0; kind < occurs.size(); ++kind)
        if (occurs[kind]) {
            number[kind] = static_cast<uint32_t>(ev.code.size());
            ev.code.push_back(kind);
        }
    for (int w = 0; w < 2; ++w) {
        ev.lib[w].count.resize(ev.code.size());
        for (const auto& x : codes[w]) {
            auto& bin = ev.lib[w].count[number[x.first]];
            for (size_t a = 0; a < 4; ++a) bin[a] = static_cast<double>(x.second[a]) * full[w][a == 1 || a == 2];
            for (size_t a = 4; a < 16; ++a) bin[a] = static_cast<double>(x.second[a]);
        }
        CodeCounts().swap(codes[w]);
    }
    // Consecutive ranks are never farther apart than the original codes.
    // Keep the observation order (and hence the floating-point sums), but
    // refer to the smaller rate and lane tables directly throughout fitting.
    NOISE_OMP(omp parallel for schedule(dynamic, 8) num_threads(std::max(1, threads)))
    for (int64_t i = 0; i < m; ++i) {
        WindowEvidence& p = *chunk[static_cast<size_t>(i)];
        GroupBytes ranks;
        ranks.reserve(p.groups.size());
        for (Site& s : p.sites)
            for (auto& at : s.at) {
                GroupReader g(p.groups, at);
                at[0] = static_cast<uint32_t>(ranks.size());
                uint32_t last = 0;
                while (g.next_alt()) {
                    const uint32_t rank = number[g.code];
                    append_group(ranks, rank - last, g.n);
                    last = rank;
                }
                at[1] = static_cast<uint32_t>(ranks.size());
                last = 0;
                while (g.next()) {
                    const uint32_t rank = number[g.code];
                    append_group(ranks, rank - last, g.n);
                    last = rank;
                }
                at[2] = static_cast<uint32_t>(ranks.size());
            }
        p.groups = GroupBytes(ranks.begin(), ranks.end());
    }
    double cells = 0, any = 0;
    for (double x : cell) cells += x;
    for (double x : copy) any += x;
    for (size_t i = 0; i < kLocusCells; ++i) ev.cell_share[i] = cell[i] / std::max(1.0, cells);
    for (size_t q = 0; q < 4; ++q) {
        const double together = copy[q * 3] + copy[q * 3 + 1] + copy[q * 3 + 2];
        for (size_t j = 0; j < 3; ++j) {
            const double overall = (copy[j] + copy[3 + j] + copy[6 + j] + copy[9 + j] + 1) / (any + 3);
            ev.copy_share[q][j] = (copy[q * 3 + j] + 3 * overall) / (together + 3);
        }
    }
    std::map<std::string, int> chrom;
    std::vector<int64_t> chrom_of(static_cast<size_t>(n));
    std::map<int64_t, double> place;  // callable positions of every stretch
    for (int64_t t : now) {
        const std::string& name = tiles.window[tiles.task[static_cast<size_t>(t)].first].chrom;
        const auto it = chrom.emplace(name, static_cast<int>(ev.chroms.size()));
        if (it.second) ev.chroms.push_back(name);
        chrom_of[static_cast<size_t>(t)] = it.first->second;
        for (const Chunk& p : part[static_cast<size_t>(t)]) {
            for (const auto& x : p.place) place[(chrom_of[static_cast<size_t>(t)] << 20) + x.first] += x.second;
            for (const Site& s : p.sites) place[(chrom_of[static_cast<size_t>(t)] << 20) + (s.pos >> kPlaceBits)] += 0;
        }
    }
    for (const auto& x : place) {
        ev.place_key.push_back(x.first);
        ev.place.push_back(x.second);
    }
    size_t sites = 0;
    for (const Chunk* x : chunk) sites += x->sites.size();
    ev.sites.reserve(sites);
    WholeSum het_excess[2][kAxes][2];
    for (int64_t t : now) {
        for (WindowEvidence& p : part[static_cast<size_t>(t)]) {
        for (Site s : p.sites) {
            s.chrom = static_cast<int32_t>(chrom_of[static_cast<size_t>(t)]);
            s.place = static_cast<int32_t>(
                std::lower_bound(ev.place_key.begin(), ev.place_key.end(),
                                 (chrom_of[static_cast<size_t>(t)] << 20) + (s.pos >> kPlaceBits)) -
                ev.place_key.begin());
            s.part = static_cast<int32_t>(ev.groups.size());
            ev.sites.push_back(s);
        }
        ev.groups.push_back(std::move(p.groups));
        ev.probe.insert(ev.probe.end(), p.probe.begin(), p.probe.end());
        for (int w = 0; w < 2; ++w)
            for (int ax = 0; ax < kAxes; ++ax)
                for (int j = 0; j < 2; ++j) het_excess[w][ax][j].add(p.het_excess[w][ax][j]);
        }
        part[static_cast<size_t>(t)].clear();
    }
    for (int w = 0; w < 2; ++w)
        for (int ax = 0; ax < kAxes; ++ax)
            for (int j = 0; j < 2; ++j) ev.het_excess[w][ax][j] += het_excess[w][ax][j].value();
    now.clear();
    };
    // stretches of four million bases; the first ones as evenly spread as the multiples of the golden ratio
    const int64_t kStretch = static_cast<int64_t>(4e6);
    std::vector<std::vector<int64_t>> stretch;
    for (int64_t t = 0, length = kStretch; t < n; ++t) {
        if (length >= kStretch) stretch.emplace_back(), length = 0;
        stretch.back().push_back(t);
        for (size_t i = tiles.task[static_cast<size_t>(t)].first; i < tiles.task[static_cast<size_t>(t)].second; ++i)
            length += tiles.window[i].end - tiles.window[i].start;
    }
    std::vector<size_t> spread(stretch.size());
    std::iota(spread.begin(), spread.end(), 0);
    const auto place_of = [](size_t i) {
        return static_cast<uint32_t>(i) * 2654435769u;
    };
    std::sort(spread.begin(), spread.end(), [&](size_t a, size_t b) { return place_of(a) < place_of(b); });
    const auto take = [&](size_t from, size_t to, Bank& bank) {
        for (size_t i = from; i < to; ++i)
            for (int64_t t : stretch[spread[i]]) bank_of[static_cast<size_t>(t)] = &bank;
    };
    // as many as are thought to be needed, but at first eight and never more than four times as many as before
    Bank first;
    size_t done = 0;
    double sites = 0;
    while (done < spread.size() && sites < enough) {
        const double wanted =
            done ? std::min(4.0 * static_cast<double>(done),
                            std::ceil((enough - sites) / std::max(1.0, sites) * static_cast<double>(done)))
                 : 8;
        // never by the number of threads: what the model learns from must not depend on it
        const size_t to = std::min(spread.size(), done + std::max<size_t>(8, static_cast<size_t>(wanted)));
        take(done, to, first);
        sites += read();
        done = to;
    }
    merge(first);
    trim_heap_pages();
    use(out);
    // Empty the large arrays before reading the next section. Use a named
    // object here: aggregate temporaries can crash GCC 12 in this template.
    const auto release = [&] {
        Evidence empty;
        empty.has_normal = !normal.empty();
        out.evidence = std::move(empty);
        trim_heap_pages();
    };
    release();
    std::sort(spread.begin() + static_cast<std::ptrdiff_t>(done), spread.end());
    const size_t together =
        std::max<size_t>(8, static_cast<size_t>(enough / 4 / std::max(1.0, sites) * static_cast<double>(done)));
    // With many threads, several parts are read at once and wait for their turn: no thread is idle while one is left with a
    // pile-up. It costs memory for every sixteen threads, and changes no part
    const size_t ahead = static_cast<size_t>(std::max(1, threads / 16));
    while (done < spread.size()) {
        std::vector<Bank> banks(std::min(ahead, (spread.size() - done + together - 1) / together));
        for (Bank& bank : banks) {
            const size_t to = std::min(spread.size(), done + together);
            take(done, to, bank);
            done = to;
        }
        read();
        for (Bank& bank : banks) {
            merge(bank);
            trim_heap_pages();
            use(out);
            release();
        }
    }
}

}  // namespace solvus::noise
