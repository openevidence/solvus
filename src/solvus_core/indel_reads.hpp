#pragma once
// What the molecules of a tumour and of its normal show at every repeat of the reference and wherever some of them share
// a gap.
//
// Neighbouring places are told together, as one stretch whose alleles are whole sequences. Every molecule is compared
// with every shape that others show there, base by base, whatever gap the aligner gave it: one that ends inside a
// stretch, that was clipped there or forced through it tells its allele only if its bases do. A molecule agrees with the
// fewest alleles that hold 99 % of what could be. Repeats at which nothing unusual is seen are summed by context.
#include <array>
#include <bit>
#include <climits>
#include <cmath>
#include <cstring>
#include <deque>
#include <map>
#include <memory>
#include <new>
#include <numeric>
#include <set>
#include <span>
#include <string_view>
#include <unordered_map>

#include <htslib/bgzf.h>

#include "solvus_core/indel_alleles.hpp"
#include "solvus_core/periodic_intervals.hpp"
#include "solvus_core/noise_reads.hpp"

namespace solvus::indel {

using noise::Alignments;
using noise::Handle;
using noise::Interval;

// How a molecule looks at a stretch, from worst to best: mapping quality; bases from the stretch to the nearer end of the
// alignment; whether part of the read is left unaligned; mismatches and gaps of its own nearby; mismatches nearby that
// other molecules share and the normal does not know; lowest base quality beside the stretch; strand; which of the two
// mates reads forward
enum Look { kMapping, kEnd, kClip, kOwn, kCompany, kBeside, kStrand, kFirst, kLooks };
constexpr int kLevels[kLooks] = {4, 4, 2, 4, 3, 4, 2, 2};
constexpr int first_level(int look) {
    int n = 0;
    for (int i = 0; i < look; ++i) n += kLevels[i];
    return n;
}
constexpr int kAllLevels = first_level(kLooks);
constexpr int kEndLevels[kLevels[kEnd] + 1] = {0, 10, 20, 40,
                                               1 << 30};  // bases to the nearer end, from each level's first on
constexpr int kQualities = 5;  // lowest base quality on the way: below 10, 20, 30, 40, and better or unknown
inline int quality_class(int q) { return q == 255 ? kQualities - 1 : std::min(kQualities - 1, q / 10); }
constexpr int kSteps = 14, kSame = 6, kOther = 13;  // change of a repeat's length in units, -6 to 6, or anything else
inline int step_of(int change, int unit) {
    return change % unit || std::abs(change / unit) > kSame ? kOther : kSame + change / unit;
}

struct Seen {  // molecules of a library that agree with a set of alleles, by the lowest base quality on the way
    int set;
    uint8_t library, quality;  // one of two libraries, one of kQualities quality classes
    double n;
};
struct Marks {  // looks of the molecules that agree with one allele and no other
    int allele = 0;
    uint16_t n[2][kAllLevels] = {};
    float ends[2][kLevels[kEnd]] = {};  // of how many of them each distance to the nearer end is due, reads as long as
                                        // theirs lying anywhere over the stretch
};
constexpr int kLeastIntron = 30, kWays = 8;  // bases of the shortest introns in people; and at how many places theirs can be written: more are a change in the copies of a repeat
struct Stretch {
    int chrom = 0;
    int64_t from = 0, to = 0;
    char before = 'N';                      // the base in front of it
    std::vector<std::string> allele;        // the reference's first
    std::vector<uint8_t> intron;            // of every allele: 0, or if what it lacks has the ends of an intron, at how many places it could be written
    std::vector<size_t> first;  // position of each set of alleles in the following array
    std::vector<uint16_t> set;  // alleles that some molecule agrees with, no base telling them apart
    std::vector<Seen> seen;
    std::vector<Marks> marks;
};

constexpr int kSpread = 64;
struct Totals {  // integers: the order of addition does not matter
    std::vector<int64_t> step = std::vector<int64_t>(2 * kQualities * kPlain * kSteps, 0);  // molecules at repeats that are in no stretch, by change
    std::vector<int64_t> spread = std::vector<int64_t>(static_cast<size_t>(kPlain) * kSpread * kSpread, 0);  // those repeats by molecules and by molecules with another length
    std::array<int64_t, kPlain> in_stretches{};         // repeats that are part of one
    int64_t lone[2][2][kLengthClasses] = {};            // gaps away from repeats that no other molecule has, by library, deleted or inserted, and length
    int64_t cut[2][kWays + 1] = {};                     // long deletions, without the ends of an intron and with them, by the places where they could be written
    int64_t positions = 0, probes = 0, over[2] = {};    // positions that both libraries cover; some of them away from repeats, and the molecules that lie over those
    static size_t cell(int library, int quality, int context, int step) {
        return static_cast<size_t>(((library * kQualities + quality) * kPlain + context) * kSteps + step);
    }
    Totals& operator+=(const Totals& o) {
        for (size_t i = 0; i < step.size(); ++i) step[i] += o.step[i];
        for (size_t i = 0; i < spread.size(); ++i) spread[i] += o.spread[i];
        for (size_t i = 0; i < in_stretches.size(); ++i) in_stretches[i] += o.in_stretches[i];
        for (int l = 0; l < 2; ++l) {
            for (int up = 0; up < 2; ++up)
                for (int b = 0; b < kLengthClasses; ++b) lone[l][up][b] += o.lone[l][up][b];
            over[l] += o.over[l];
            for (int w = 0; w <= kWays; ++w) cut[l][w] += o.cut[l][w];
        }
        positions += o.positions;
        probes += o.probes;
        return *this;
    }
};
// How often molecules show a change by mistake and how often people are born with one, told by stretches spread evenly
// over the regions: a place is looked at more closely where more molecules share a change than mistakes explain
struct Habits {
    int64_t molecules[2][kPlain] = {}, changed[2][kPlain][kSteps] = {}, repeats[kPlain] = {}, born[kPlain] = {};
    int64_t gaps[2][2][kLengthClasses] = {}, born_gaps = 0, positions = 0;
    int64_t bases[2] = {};
    Habits& operator+=(const Habits& o) {
        for (int l = 0; l < 2; ++l) {
            bases[l] += o.bases[l];
            for (int c = 0; c < kPlain; ++c) {
                molecules[l][c] += o.molecules[l][c];
                for (int s = 0; s < kSteps; ++s) changed[l][c][s] += o.changed[l][c][s];
            }
            for (int up = 0; up < 2; ++up)
                for (int b = 0; b < kLengthClasses; ++b) gaps[l][up][b] += o.gaps[l][up][b];
        }
        for (int c = 0; c < kPlain; ++c) {
            repeats[c] += o.repeats[c];
            born[c] += o.born[c];
        }
        born_gaps += o.born_gaps;
        positions += o.positions;
        return *this;
    }
    double rate(int library, int context, int step) const {
        return (static_cast<double>(changed[library][context][step]) + .5) / (static_cast<double>(molecules[library][context]) + 50);
    }
    double born_with(int context) const { return (static_cast<double>(born[context]) + 1) / (static_cast<double>(repeats[context]) + 50); }
    double gap_rate(int library, int up, int b) const {
        return static_cast<double>(gaps[library][up][b]) / lengths_in_class(b) / (static_cast<double>(bases[library]) + 1);
    }
    double born_with_gap() const { return (static_cast<double>(born_gaps) + 1) / (static_cast<double>(positions) + 50); }
    double any_gap(int library) const {
        double n = 1;
        for (const auto& up : gaps[library])
            for (int64_t x : up) n += static_cast<double>(x);
        return n / (static_cast<double>(bases[library]) + 1);
    }
};
// k or more where `expected` are, half as many again allowed for: does chance show that less often than people are born
// with a change?
inline bool unusual(int64_t k, double expected, double born) {
    expected *= 1.5;
    if (k < 2 || expected >= static_cast<double>(k)) return false;
    double term = std::exp(-expected), above = 0;
    for (int64_t j = 1; j <= k; ++j) term *= expected / static_cast<double>(j);
    for (int64_t j = k; term > 1e-12 * above; ++j) {
        above += term;
        term *= expected / static_cast<double>(j + 1);
    }
    return above < born;
}

constexpr int kFlank = 5;           // aligned bases that a molecule needs on either side of a place
constexpr int64_t kPad = 1200;      // bases around a tile that are loaded with it
constexpr int kReach = 150;         // mismatches and gaps so near to a stretch count among the looks of a molecule
constexpr int64_t kTile = 1 << 18;  // positions looked at in one go

struct Span {  // positions to look at in one go: neighbouring pieces of the regions
    int chrom = 0;
    std::vector<std::pair<int64_t, int64_t>> piece;
    int64_t from() const { return piece.front().first; }
    int64_t to() const { return piece.back().second; }
    int64_t size() const {
        int64_t n = 0;
        for (const auto& [a, b] : piece) n += b - a;
        return n;
    }
};
using Known = std::vector<uint64_t>;  // alleles of single bases that are variants, inherited or somatic, in order
inline uint64_t known_key(int chrom, int64_t position, int base) {
    return static_cast<uint64_t>(chrom) << 40 | static_cast<uint64_t>(position) << 2 | static_cast<uint64_t>(base);
}

struct Worker {  // every thread opens its own files
    Alignments file[2];
    Handle<faidx_t> fasta;
    Handle<bam1_t> record = Handle<bam1_t>(bam_init1());
    Totals totals;  // over all that it has examined
    Worker(const std::string& tumour, const std::string& normal, const std::string& reference, const Alignments* opened)
        : file{Alignments(tumour, reference, opened), Alignments(normal, reference, opened + 1)}, fasta(fai_load(reference.c_str())) {
        if (!fasta) throw std::runtime_error("cannot open reference " + reference);
    }
};

class Tile {
  public:
    Tile(const Span& s, const std::string& chrom, const Known& known, Worker& w) : span(s), from(s.from()), to(s.to()) {
        reference.fetch(w.fasta.get(), chrom, from - kPad, to + 2 * kPad + 1);
        start = reference.start;
        const auto lo = std::lower_bound(known.begin(), known.end(), known_key(span.chrom, start, 0)), hi = std::lower_bound(lo, known.end(), known_key(span.chrom, start + static_cast<int64_t>(reference.text.size()), 0));
        shared.assign(reference.text.size() * 4, {});
        find_repeats();
        known_from = known.data() + (lo - known.begin());
        known_to = known.data() + (hi - known.begin());
        for (int l = 0; l < 2; ++l) load(w, chrom, l);
        count_over();
        walk(repeats, [&](Place& p, const Read& r, int change, int32_t qa, int32_t qb) { count(p, r, change, qa, qb); });
        align_gaps();
    }

    void tell_habits(Habits& h) const {
        for (const Place& p : repeats) {
            const int c = context_of(p.unit, p.copies);
            ++h.repeats[c];
            bool born = false;
            p.changes([&](int change, const std::array<int64_t, 2>& k, const std::array<int64_t, 2>& all) {
                for (int l = 0; l < 2; ++l) {
                    const int64_t y = k[static_cast<size_t>(l)], n = all[static_cast<size_t>(l)];
                    if (y >= 3 && 4 * y >= n)
                        born = true;
                    else
                        h.changed[l][c][step_of(change, p.unit)] += y;
                }
            });
            h.born[c] += born;
            const auto n = p.molecules();
            for (int l = 0; l < 2; ++l) h.molecules[l][c] += n[static_cast<size_t>(l)];
        }
        for (const auto& [key, x] : gaps_seen) {
            const int64_t n = x.n[0] + x.n[1];
            if (n >= 3 && static_cast<double>(n) >= .15 * (over_at(0, key.first) + over_at(1, key.first))) {
                ++h.born_gaps;
            } else {
                for (int l = 0; l < 2; ++l) h.gaps[l][x.length > 0][length_class(std::abs(x.length))] += x.n[l];
            }
        }
        for (const auto& [a, b] : span.piece) {
            for (int64_t p = a; p < b; ++p) {
                h.positions += covered(p);
                for (int l = 0; l < 2; ++l) h.bases[l] += static_cast<int64_t>(over_at(l, p));
            }
        }
    }

    void examine(const Habits& h, Totals& totals, std::vector<Stretch>& found) {
        std::vector<Part> all;
        for (Place& p : repeats) {
            if (stands_out(p, h)) {
                all.push_back({&p, true});
            } else {
                sum_up(p, totals);
            }
        }
        std::vector<Place> gaps = places_of_gaps(h, totals);
        for (Place& p : gaps) all.push_back({&p, false});
        for (int l = 0; l < 2; ++l) lone_gap[l] = h.any_gap(l);
        tell_stretches(all, found, totals);
        for (const auto& [a, b] : span.piece)
            for (int64_t p = a; p < b; ++p) totals.positions += covered(p);
        count_probes(totals);
    }

  private:
    struct Segment {
        int64_t r;
        int32_t q, n;
    };
    struct Jump {  // a gap of a read. n > 0: bases inserted before r, from q on in the read; n < 0: bases deleted from r on
        int64_t r;
        int32_t q, n;
    };
    struct Miss {  // a mismatch: its place in the tile's reference and the base; gone: it was the aligner's, not the molecule's
        int32_t at;
        uint8_t base;
        bool gone;
    };
    struct Read {
        uint32_t segment[2], jump[2], miss[2];
        const uint8_t* text;
        int32_t length, clip[2] = {0, 0}, pair;  // clip: bases left unaligned before and behind; pair: the same for both mates
        int32_t voice = -1;  // index of the mate that speaks for both
        uint8_t mapping, library;
        enum Layout : uint8_t { original, byte, nibble, matched } layout;
        uint8_t quality[4] = {};
        bool reverse, first, clip_far[2] = {false, false};  // first: reads forward as the first mate or in reverse as the second; clip_far: part of the read is left unaligned there
    };
    struct GapSeen {
        int64_t at, to;  // its left-most place, and up to where the same gap could be written
        int length;      // inserted, or deleted if below none
        std::string in;
        std::array<int64_t, 2> n{};  // molecules of either library
    };
    struct Place {
        int64_t from = 0, to = 0;
        int unit = 0, copies = 0;               // of a repeat
        int64_t same[2][kQualities] = {};       // molecules with the length of the reference
        std::vector<std::array<int, 4>> other;  // the others: change, library, quality, how many
        std::vector<GapSeen> proposed;          // gaps that molecules share here, some of them only by what was clipped
        std::array<int64_t, 2> molecules() const {
            std::array<int64_t, 2> n{};
            for (size_t l = 0; l < 2; ++l)
                for (int64_t x : same[l]) n[l] += x;
            for (const auto& e : other) n[static_cast<size_t>(e[1])] += e[3];
            return n;
        }
        template <class F>
        void changes(F&& f) const {
            if (other.empty()) return;
            const auto n = molecules();
            std::map<int, std::array<int64_t, 2>> k;
            for (const auto& e : other) k[e[0]][static_cast<size_t>(e[1])] += e[3];
            for (const auto& [change, x] : k) f(change, x, n);
        }
    };
    struct Part {
        Place* p;
        bool repeat;
    };
    struct Say {  // what a molecule says of a stretch
        int32_t pair, read;
        float sure;
        std::vector<int> set;
        int32_t qa, qb;  // the bases beside the stretch
        int end;
        bool clipped;
        int anew = 0;  // 1, -1: laid anew along its allele to the right, to the left
    };
    struct Region {
        int64_t from, to;
        std::vector<Part> part;
        std::vector<int32_t> read;
        std::vector<std::string> allele;
        std::vector<Say> say;
    };

    const Span& span;
    int64_t from, to, start;  // start: of the reference's sequence that is held
    const uint64_t *known_from = nullptr, *known_to = nullptr;
    noise::Reference reference;
    // The records, keys and byte payloads all have tile lifetime. Fixed
    // pages avoid growth in a worker's retained heap. A larger request
    // always gets enough space, even if it is a single very long molecule.
    struct Pages {
        Pages() = default;
        Pages(const Pages&) = delete;
        Pages& operator=(const Pages&) = delete;
        std::vector<std::unique_ptr<uint8_t[]>> page;
        size_t room = 0;
        uint8_t* next = nullptr;
        uint8_t* take(size_t bytes) {
            if (bytes > room) {
                room = std::max<size_t>(BGZF_MAX_BLOCK_SIZE, bytes);
                page.push_back(std::unique_ptr<uint8_t[]>(new uint8_t[room]));
                next = page.back().get();
            }
            uint8_t* p = next;
            room -= bytes;
            next += bytes;
            return p;
        }
        void* allocate(size_t n, size_t alignment) {
            if (!n) n = 1;
            if (alignment == 1) return take(n);
            if (n > SIZE_MAX - (alignment - 1)) throw std::bad_alloc();
            // Reserve just enough padding even when a new page is needed.
            const size_t total = n + alignment - 1;
            void* p = take(total);
            size_t space = total;
            if (!std::align(alignment, n, p, space)) throw std::bad_alloc();
            const size_t left = space - n;
            next -= left;
            room += left;
            return p;
        }
    } records, pages;
    // Rebound by the library for deque blocks, hash nodes and buckets.
    // The pages outlive the containers, so no per-node free is needed.
    template <class T>
    struct Arena {
        using value_type = T;
        Pages* owner;
        explicit Arena(Pages& p) noexcept : owner(&p) {}
        template <class U>
        Arena(const Arena<U>& other) noexcept : owner(other.owner) {}
        T* allocate(size_t n) {
            if (n > SIZE_MAX / sizeof(T)) throw std::bad_array_new_length();
            return static_cast<T*>(owner->allocate(n * sizeof(T), alignof(T)));
        }
        void deallocate(T*, size_t) noexcept {}
        template <class U>
        bool operator==(const Arena<U>& other) const noexcept { return owner == other.owner; }
    };
    std::deque<Read, Arena<Read>> reads{Arena<Read>{records}};
    // Neighbouring records can share a quality alphabet. Lookup both
    // ranks and both BAM symbols at once. An unseen rank or a non-ACGT
    // symbol sets bit eight, so a miss always goes to the full encoder.
    struct Alphabet {
        uint64_t levels = 0;
        uint8_t quality[4] = {};
        uint16_t low[256], high[256];
        void learn(uint64_t bits) {
            levels = std::popcount(levels | bits) <= 4 ? levels | bits : bits;
            std::fill_n(low, 256, 256);
            std::fill_n(high, 256, 256);
            bits = levels;
            for (int i = 0; bits; ++i, bits &= bits - 1) {
                const int q = std::countr_zero(bits);
                quality[i] = static_cast<uint8_t>(q);
                low[q] = static_cast<uint16_t>(i << 2);
                high[q] = static_cast<uint16_t>(i << 6);
            }
        }
        bool copy(Read& r, const uint8_t* sequence, const uint8_t* q, uint8_t* out, size_t n) const {
            static constexpr auto bases = [] {
                std::array<uint16_t, 256> t{};
                constexpr uint8_t code[] = {4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4};
                for (size_t i = 0; i < t.size(); ++i) {
                    const int a = code[i >> 4], b = code[i & 15];
                    t[i] = static_cast<uint16_t>(a == 4 || b == 4 ? 256 : a | (b << 4));
                }
                return t;
            }();
            uint32_t flags = 0;
            for (size_t j = 0; j < n / 2; ++j) {
                const uint32_t v = bases[sequence[j]] | low[q[2 * j]] | high[q[2 * j + 1]];
                flags |= v;
                out[j] = static_cast<uint8_t>(v);
            }
            if (n & 1) {
                const uint32_t v = bases[(sequence[n / 2] & 240) | 1] | low[q[n - 1]];
                flags |= v;
                out[n / 2] = static_cast<uint8_t>(v);
            }
            if (flags & 256) return false;
            std::copy_n(quality, 4, r.quality);
            return true;
        }
    } alphabet[2];
    // Store a byte per base where both the canonical base and the exact
    // quality fit. A read with at most four distinct qualities also fits
    // in half a byte: the quality dictionary is in ascending order, so the minimum rank gives the minimum quality.
    // Neither representation changes the base, quality or their order.
    // An exactly matching read need not repeat the tile's sequence. Only
    // when the first segment covers the entire canonical read can we
    // address every query base directly, without a CIGAR lookup.
    bool is_reference(const Read& r, const uint8_t* sequence) const {
        const Segment& s = front(r);
        if (s.q || s.n != r.length || s.r < start || s.r > reference.end() - s.n) return false;
        const size_t x = static_cast<size_t>(s.r - start), pairs = static_cast<size_t>(r.length) / 2;
        const uint8_t* ref = reference.packed[x & 1].data() + x / 2;
        return !std::memcmp(ref, sequence, pairs) &&
               (!(r.length & 1) || ((ref[pairs] ^ sequence[pairs]) & 240) == 0);
    }
    static uint8_t rank(const Read& r, int32_t q) {
        return static_cast<uint8_t>((r.text[q >> 2] >> (2 * (q & 3))) & 3);
    }
    void keep(Read& r, const uint8_t* sequence) {
        const size_t n = static_cast<size_t>(r.length), half = (n + 1) / 2;
        const uint8_t* quality = sequence + half;
        uint8_t* out = pages.take(n);
        r.text = out;
        Alphabet& book = alphabet[r.library];
        bool small = book.levels && book.copy(r, sequence, quality, out, n);
        if (!small) {
            uint32_t overflow = 0;
            uint64_t levels = 0;
            static constexpr uint8_t code[] = {4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4};
            for (size_t i = 0; i < n; ++i) {
                const uint8_t here = code[bam_seqi(sequence, i)];
                overflow |= (quality[i] >> 6) | (here >> 2);
                levels |= uint64_t{1} << (quality[i] & 63);
                out[i] = static_cast<uint8_t>((quality[i] << 2) | here);
            }
            if (overflow) {
                pages.next -= n;
                pages.room += n;
                r.layout = Read::original;
                out = pages.take(n + half);
                std::memcpy(out, sequence, n + half);
                r.text = out;
                return;
            }
            if (std::popcount(levels) <= 4) {
                book.learn(levels);
                small = book.copy(r, sequence, quality, out, n);
            } else book.levels = 0;
        }
        if (small) {
            size_t used = half;
            if (is_reference(r, sequence)) {
                r.layout = Read::matched;
                // Retain the high two bits of every nibble, in order.
                const auto two = [](int x) { return ((x >> 2) & 3) | ((x >> 4) & 12); };
                for (size_t j = 0; j < half; j += 2)
                    out[j / 2] = static_cast<uint8_t>(two(out[j]) | (j + 1 < half ? two(out[j + 1]) << 4 : 0));
                used = (half + 1) / 2;
            } else r.layout = Read::nibble;
            pages.next -= n - used;
            pages.room += n - used;
        } else r.layout = Read::byte;
    }
    std::vector<Segment> segments;
    std::vector<Jump> jumps;
    std::vector<Miss> misses;
    std::vector<std::array<uint16_t, 2>> shared;  // molecules with a mismatch, by place, base and library
    std::vector<uint32_t> over[2];                // molecules over every base
    std::vector<Place> repeats;
    std::vector<int32_t> cover;                   // the longest repeat over every base
    std::map<std::pair<int64_t, std::string>, GapSeen> gaps_seen;  // that are no change of a repeat, by their left-most place
    double lone_gap[2] = {1e-6, 1e-6};                              // gaps that no other molecule has, for every base of a library

    char at(int64_t p) const {
        p -= start;
        return p < 0 || p >= static_cast<int64_t>(reference.text.size()) ? 'N' : reference.text[static_cast<size_t>(p)];
    }
    uint8_t cell(const Read& r, int32_t q) const {
        return static_cast<uint8_t>((r.text[q >> 1] >> (4 * (q & 1))) & 15);
    }
    char base(const Read& r, int32_t q) const {
        if (r.layout == Read::matched) return reference.text[static_cast<size_t>(front(r).r - start + q)];
        if (r.layout == Read::original) return seq_nt16_str[bam_seqi(r.text, q)];
        return "ACGT"[(r.layout == Read::byte ? r.text[q] : cell(r, q)) & 3];
    }
    uint8_t quality(const Read& r, int32_t q) const {
        if (r.layout == Read::matched) return r.quality[rank(r, q)];
        if (r.layout == Read::original) return r.text[(static_cast<size_t>(r.length) + 1) / 2 + q];
        return r.layout == Read::byte ? (r.text[q] >> 2) : r.quality[cell(r, q) >> 2];
    }
    int lowest_level(const Read& r, int32_t a, int32_t b) const {
        if (r.layout == Read::matched) {
            uint8_t x = rank(r, a);
            while (a < b) x = std::min(x, rank(r, ++a));
            return quality_class(r.quality[x]);
        }
        if (r.layout == Read::nibble) {
            uint8_t x = 15;
            if (a & 1) x = cell(r, a++);
            for (; a < b; a += 2) {
                const uint8_t v = r.text[a >> 1];
                x = std::min(x, static_cast<uint8_t>(std::min(v >> 4, v & 15)));
            }
            if (a == b) x = std::min(x, cell(r, b));
            return quality_class(r.quality[x >> 2]);
        }
        const auto* q = r.layout == Read::byte ? r.text : r.text + (static_cast<size_t>(r.length) + 1) / 2;
        const uint8_t x = *std::min_element(q + a, q + b + 1);
        return quality_class(r.layout == Read::byte ? x >> 2 : x);
    }
    std::string text(const Read& r, int32_t from, int32_t length) const {
        std::string s(static_cast<size_t>(length), 'N');
        for (int32_t i = 0; i < length; ++i) s[static_cast<size_t>(i)] = base(r, from + i);
        return s;
    }
    const Segment& front(const Read& r) const { return segments[r.segment[0]]; }
    const Segment& back(const Read& r) const { return segments[r.segment[1] - 1]; }
    double over_at(int l, int64_t p) const {
        p -= start;
        return p < 0 || p >= static_cast<int64_t>(reference.text.size()) ? 0 : over[l][static_cast<size_t>(p)];
    }
    bool covered(int64_t p) const { return over_at(0, p) >= 2 && over_at(1, p) >= 2; }  // well enough to see what two molecules share
    bool inside(int64_t p) const {
        const auto z = std::upper_bound(span.piece.begin(), span.piece.end(), p, [](int64_t x, const auto& s) { return x < s.first; });
        return z != span.piece.begin() && p < std::prev(z)->second;
    }

    void find_repeats() {
        const auto base_of = [&](int64_t p) { return at(p); };
        const char* seq = reference.text.data();
        for (int u = 1; u <= kLongestUnit; ++u) {
            periodic_intervals(seq, static_cast<int64_t>(reference.text.size()), u, least_bases(u),
                               [&](int64_t a, int64_t b) {
                const int64_t p = start + a;
                const int64_t n = std::min<int64_t>(kPad, b - a);
                if (!inside(p) || at(p - 1) == 'N' || at(p + n) == 'N') return;
                // A repeated N in the first unit would have stopped the
                // original walk before it could observe the second unit.
                if (std::find(seq + a, seq + a + u, 'N') != seq + a + u || !starts_repeat(base_of, p, u)) return;
                Place y;
                y.from = p;
                y.to = p + n;
                y.unit = u;
                y.copies = static_cast<int>(n / u);
                repeats.push_back(std::move(y));
            });
        }
        std::stable_sort(repeats.begin(), repeats.end(), [](const Place& a, const Place& b) { return a.from != b.from ? a.from < b.from : a.to < b.to; });
    }

    void load(Worker& w, const std::string& chrom, int library) {
        const Alignments& f = w.file[library];
        const int tid = bam_name2id(f.header.get(), chrom.c_str());
        if (tid < 0) return;
        const Handle<hts_itr_t> it(sam_itr_queryi(f.index.get(), tid, std::max<int64_t>(0, from - 2), to + kPad));
        if (!it) throw std::runtime_error("cannot query " + chrom);
        Pages names;
        // Of two mates over one place the one that starts first speaks for both.
        using Name = std::string_view;
        using Entry = std::pair<const Name, int32_t>;
        std::unordered_map<Name, int32_t, std::hash<Name>, std::equal_to<Name>, Arena<Entry>> first{Arena<Entry>{names}};
        bam1_t* b = w.record.get();
        int rc;
        constexpr int kLeastMapping = 20;
        while ((rc = sam_itr_next(f.file.get(), it.get(), b)) >= 0) {
            const auto& c = b->core;
            if (c.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL) || c.l_qseq <= 0 || c.qual < kLeastMapping) continue;
            if (!library && bam_get_qual(b)[0] == 255) continue;  // how likely a molecule of the tumour errs must be known; the normal's may speak against a variant without
            Read r;
            r.library = static_cast<uint8_t>(library);
            r.reverse = c.flag & BAM_FREVERSE;
            r.first = static_cast<bool>(c.flag & BAM_FREAD2) == r.reverse;
            r.mapping = c.qual < 30 ? 0 : c.qual < 50 ? 1 : c.qual < 60 ? 2 : 3;
            r.length = c.l_qseq;
            r.segment[0] = static_cast<uint32_t>(segments.size());
            r.jump[0] = static_cast<uint32_t>(jumps.size());
            r.miss[0] = static_cast<uint32_t>(misses.size());
            const uint32_t* cigar = bam_get_cigar(b);
            int64_t g = c.pos;
            int32_t q = 0;
            for (uint32_t i = 0; i < c.n_cigar; ++i) {
                const int op = bam_cigar_op(cigar[i]), n = static_cast<int>(bam_cigar_oplen(cigar[i]));
                const bool aligned = segments.size() > r.segment[0];
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                    if (aligned && segments.back().r + segments.back().n == g && segments.back().q + segments.back().n == q)
                        segments.back().n += n;
                    else
                        segments.push_back({g, q, n});
                    g += n;
                    q += n;
                } else if (op == BAM_CINS) {
                    if (aligned) jumps.push_back({g, q, n});
                    q += n;
                } else if (op == BAM_CDEL) {
                    if (aligned) jumps.push_back({g, q, -n});
                    g += n;
                } else if (op == BAM_CREF_SKIP) {
                    g += n;
                } else if (op == BAM_CSOFT_CLIP) {
                    q += n;
                    r.clip[aligned] = n;
                    r.clip_far[aligned] |= n >= kFlank;
                } else if (op == BAM_CHARD_CLIP) {
                    r.clip_far[aligned] |= n >= kFlank;
                }
            }
            r.segment[1] = static_cast<uint32_t>(segments.size());
            r.jump[1] = static_cast<uint32_t>(jumps.size());
            if (r.segment[0] == r.segment[1]) {
                jumps.resize(r.jump[0]);
                continue;
            }
            r.text = bam_get_seq(b);
            r.pair = static_cast<int32_t>(reads.size());
            for (uint32_t k = r.segment[0]; k < r.segment[1]; ++k) {
                const Segment& x = segments[k];
                noise::packed_differences(reference, r.text, x.r, x.q, x.n, [&](int64_t at) {
                    const size_t p = static_cast<size_t>(at - start);
                    const int code = seq_nt16_int[bam_seqi(r.text, x.q + (at - x.r))];
                    if (code > 3 || "ACGT"[code] == reference.text[p]) return;
                    if (std::binary_search(known_from, known_to, known_key(span.chrom, at, code))) return;
                    misses.push_back({static_cast<int32_t>(p), static_cast<uint8_t>(code), false});
                    uint16_t& n = shared[p * 4 + static_cast<size_t>(code)][static_cast<size_t>(library)];
                    n = static_cast<uint16_t>(std::min(n + 1, 65535));
                });
            }
            r.miss[1] = static_cast<uint32_t>(misses.size());
            if (c.flag & BAM_FPAIRED) {
                const std::string_view name(bam_get_qname(b));
                const auto x = first.find(name);
                if (x == first.end()) {
                    auto* key = names.allocate(std::max<size_t>(name.size(), 1), 1);
                    std::memcpy(key, name.data(), name.size());
                    first.emplace(std::string_view(reinterpret_cast<const char*>(key), name.size()), r.pair);
                } else {
                    Read& mate = reads[static_cast<size_t>(x->second)];
                    const bool ahead = front(r).r == front(mate).r && !(c.flag & BAM_FREAD2);
                    const Read& voice = ahead ? r : mate;
                    Read& other = ahead ? mate : r;
                    other.voice = voice.pair;
                    r.pair = mate.pair;
                }
            }
            keep(r, r.text);
            reads.push_back(r);
        }
        if (rc < -1) throw std::runtime_error("truncated or corrupt alignment file");
    }

    void count_over() {
        const int64_t n = static_cast<int64_t>(reference.text.size());
        for (auto& v : over) v.assign(reference.text.size() + 1, 0);
        for (const Read& r : reads) {
            ++over[r.library][static_cast<size_t>(std::clamp<int64_t>(front(r).r - start, 0, n))];
            --over[r.library][static_cast<size_t>(std::clamp<int64_t>(back(r).r + back(r).n - start, 0, n))];
        }
        for (auto& v : over)
            for (size_t i = 1; i < v.size(); ++i) v[i] += v[i - 1];
    }

    // a repeat's length changes by whole units of its kind; any other gap in it is an event of its own
    bool belongs(const Read& r, const Jump& g, const Place& p) const {
        if (g.n % p.unit) return false;
        if (g.n < 0) return g.r >= p.from && g.r - g.n <= p.to;
        if (g.r < p.from || g.r > p.to) return false;
        for (int i = 0; i < g.n; ++i)
            if (base(r, g.q + i) != at(p.from + (g.r - p.from + i) % p.unit)) return false;
        return true;
    }
    int64_t mate_end(const Read& r) const {
        if (r.voice < 0) return 0;
        const Segment& b = back(reads[static_cast<size_t>(r.voice)]);
        return b.r + b.n;
    }
    bool mate_speaks(const Read& r, int64_t a, int64_t b) const {
        const int64_t last = mate_end(r);
        return last && front(reads[static_cast<size_t>(r.voice)]).r + kFlank <= a && b + kFlank <= last;
    }

    // tells of every read and every place, in order, that it covers with some bases to spare on either side: by how much
    // its length there differs, and its bases beside the place
    template <class Tell>
    void walk(std::vector<Place>& places, const Tell& tell) {
        if (places.empty()) return;
        std::vector<int64_t> starts;
        starts.reserve(places.size());
        for (const Place& p : places) starts.push_back(p.from);
        for (const Read& r : reads) {
            const int64_t lo = front(r).r, hi = back(r).r + back(r).n;
            uint32_t s = r.segment[0], g = r.jump[0];
            for (size_t i = static_cast<size_t>(std::lower_bound(starts.begin(), starts.end(), lo + kFlank) - starts.begin()); i < places.size() && places[i].from < hi; ++i) {
                Place& p = places[i];
                if (p.to + kFlank > hi || mate_speaks(r, p.from, p.to)) continue;
                const int64_t a = p.from - 1, b = p.to;  // the last base before the place and the first behind it
                while (s + 1 < r.segment[1] && segments[s + 1].r <= a) ++s;
                const Segment& x = segments[s];
                if (a < x.r || a >= x.r + x.n) continue;  // the base itself is deleted: another event
                uint32_t t = s;
                while (t < r.segment[1] && segments[t].r + segments[t].n <= b) ++t;
                if (t == r.segment[1] || b < segments[t].r) continue;
                const int32_t qa = x.q + static_cast<int32_t>(a - x.r), qb = segments[t].q + static_cast<int32_t>(b - segments[t].r);
                if (qa - front(r).q < kFlank - 1 || back(r).q + back(r).n - qb < kFlank) continue;
                while (g < r.jump[1] && jumps[g].r < p.from) ++g;
                int change = 0;  // what is inserted beside or inside a repeat and is not of its kind is another event
                for (uint32_t h = g; h < r.jump[1] && jumps[h].r <= p.to; ++h)
                    if (p.unit && belongs(r, jumps[h], p)) change += jumps[h].n;
                tell(p, r, change, qa, qb);
            }
        }
    }
    void count(Place& p, const Read& r, int change, int32_t qa, int32_t qb) const {
        const int c = lowest_level(r, qa, qb);
        if (!change) {
            ++p.same[r.library][c];
            return;
        }
        for (auto& e : p.other)
            if (e[0] == change && e[1] == r.library && e[2] == c) {
                ++e[3];
                return;
            }
        p.other.push_back({change, r.library, c, 1});
    }

    // Gaps that are no change of a repeat, at their left-most place, and how many molecules have them
    void align_gaps() {
        cover.assign(static_cast<size_t>(to - from + 2 * kPad), -1);
        for (size_t i = 0; i < repeats.size(); ++i)
            for (int64_t p = repeats[i].from; p < std::min(repeats[i].to, to + 2 * kPad); ++p) {
                int32_t& c = cover[static_cast<size_t>(p - from)];
                if (c < 0 || repeats[static_cast<size_t>(c)].to - repeats[static_cast<size_t>(c)].from < repeats[i].to - repeats[i].from) c = static_cast<int32_t>(i);
            }
        constexpr int kLongest = 1000;
        for (const Read& r : reads)
            for (uint32_t k = r.jump[0]; k < r.jump[1]; ++k) {
                const Jump& g = jumps[k];
                if (g.r < from || g.r >= to + kPad || std::abs(g.n) > kLongest || g.r < front(r).r + kFlank || g.r - std::min(0, g.n) + kFlank > back(r).r + back(r).n || repeat_with(r, g) >= 0) continue;
                write_down(gaps_seen, r, g);
            }
        gaps_of_clips();
    }
    int32_t repeat_with(const Read& r, const Jump& g) const {  // whose length this gap changes, or -1
        const int64_t end = g.r - std::min(0, g.n);
        for (const int64_t p : {g.r - 1, g.r, end - 1}) {
            const int32_t c = p >= from && p < to + 2 * kPad ? cover[static_cast<size_t>(p - from)] : -1;
            if (c >= 0 && belongs(r, g, repeats[static_cast<size_t>(c)])) return c;
        }
        return -1;
    }
    using Gaps = std::map<std::pair<int64_t, std::string>, GapSeen>;
    void write_down(Gaps& gaps, const Read& r, const Jump& g) const {
        const int n = std::abs(g.n);
        int64_t p = g.r;
        std::string s;
        if (g.n > 0) {
            s = text(r, g.q, n);
            if (s.find_first_not_of("ACGT") != std::string::npos) return;
            size_t turned = 0;
            while (p > start + 1 && at(p - 1) == s[(s.size() - 1 - turned % s.size())]) ++turned, --p;
            std::rotate(s.begin(), s.end() - static_cast<std::ptrdiff_t>(turned % s.size()), s.end());
        } else {
            while (p > start + 1 && at(p - 1) == at(p + n - 1)) --p;
        }
        if (!inside(p)) return;
        auto z = gaps.try_emplace({p, g.n > 0 ? "+" + s : std::to_string(g.n)}, GapSeen{p, 0, g.n, s, {}});
        GapSeen& x = z.first->second;
        if (z.second) {
            int64_t m = 0;
            while (at(p + m) != 'N' && at(p + m) == (g.n < 0 ? at(p + m + n) : s[static_cast<size_t>(m % n)])) ++m;
            x.to = std::max(p + std::max(0, -g.n) + m, p + 1);
        }
        ++x.n[static_cast<size_t>(r.library)];
    }

    // Libraries of DNA may hold spliced molecules, copied from messenger RNA. What such a one lacks begins with GT and ends
    // with AG, or their complements on the other strand, somewhere it can be written. At how many places a deletion of n
    // bases from p on can be, and whether it has such ends at one of them
    std::pair<int, bool> like_intron(int64_t p, int n) const {
        if (n < kLeastIntron) return {0, false};
        while (p > start + 1 && at(p - 1) == at(p + n - 1)) --p;
        bool ends = false;
        for (int ways = 1;; ++p, ++ways) {
            const char a = at(p), b = at(p + 1), y = at(p + n - 2), z = at(p + n - 1);
            ends |= (a == 'G' && b == 'T' && y == 'A' && z == 'G') || (a == 'C' && b == 'T' && y == 'A' && z == 'C');
            if (a == 'N' || a != at(p + n) || ways > kWays) return {ways, ends};
        }
    }
    // A gap that a read can hold on one side only leaves it clipped there. What was clipped then fits the reference again:
    // some bases further on, if these are deleted, or only behind some of its own, if these are inserted. Where it does so a
    // thousand times better than chance, however many places were tried, and better than where it stands, the read has that
    // gap. One read alone proposes nothing
    void gaps_of_clips() {
        constexpr int kLeastClip = 10, kFarthest = 250;
        std::vector<std::array<int64_t, 3>> clipped;  // place, side, read
        for (size_t i = 0; i < reads.size(); ++i)
            for (int side = 0; side < 2; ++side) {
                const Read& r = reads[i];
                const int64_t p = side ? back(r).r + back(r).n : front(r).r;
                if (r.clip[side] >= kLeastClip && p > from && p < to) clipped.push_back({p, side, static_cast<int64_t>(i)});
            }
        std::sort(clipped.begin(), clipped.end());
        // All shifts of a clip use the same bases and the same two log
        // odds at each cycle. Decode those once, and the reference once per
        // breakpoint. Try shifts in the old order, including tied scores.
        struct BaseOdds { char base; double score[2]; };
        std::vector<BaseOdds> odds;
        std::vector<char> flank;
        for (size_t i = 0, j; i < clipped.size(); i = j) {
            for (j = i; j < clipped.size() && clipped[j][0] == clipped[i][0] && clipped[j][1] == clipped[i][1];) ++j;
            if (j - i < 2) continue;
            flank.clear();
            for (size_t k = i; k < j; ++k) {
                const Read& r = reads[static_cast<size_t>(clipped[k][2])];
                const int side = static_cast<int>(clipped[k][1]), n = r.clip[side];
                const int64_t p = clipped[k][0];
                const int32_t q = side ? back(r).q + back(r).n : front(r).q;
                const int way = side ? 1 : -1;
                while (flank.size() < static_cast<size_t>(n) + kFarthest)
                    flank.push_back(at(p - !side + way * static_cast<int64_t>(flank.size())));
                odds.resize(static_cast<size_t>(n));
                for (int d = 0; d < n; ++d) {
                    const int32_t index = q - !side + way * d;
                    const uint8_t phred = quality(r, index);
                    const double match = right(phred);
                    odds[static_cast<size_t>(d)] = {base(r, index), {std::log(4.0) + (match + wrong(phred)),
                                                                  std::log(4.0) + match}};
                }
                const auto fit = [&](int shift) {
                    constexpr double kLost = 12;
                    const char* ref = flank.data() + std::max(0, shift);
                    double y = 0, best = 0;
                    for (int d = std::max(0, -shift); d < n && y > best - kLost; ++d) {
                        const BaseOdds& x = odds[static_cast<size_t>(d)];
                        y += x.score[*ref++ == x.base];
                        best = std::max(best, y);
                    }
                    return best;
                };
                double best = 0, stands = 0;
                int gap = 0, tried = 0;
                for (int size = 0; size <= std::max(kFarthest, n - kLeastClip); ++size)
                    for (const int d : {size, -size}) {
                        if (d > kFarthest || -d > n - kLeastClip || (!size && tried)) continue;
                        ++tried;
                        const double y = fit(d);
                        if (!size) stands = y;
                        if (y > best) best = y, gap = d;
                    }
                if (!gap || best < std::log(1000.0 * tried) + std::max(0.0, stands)) continue;
                const Jump g = gap > 0 ? Jump{side ? p : p - gap, q, -gap} : Jump{p, side ? q : q + gap, -gap};
                if (const int32_t c = repeat_with(r, g); c >= 0)
                    propose(repeats[static_cast<size_t>(c)], r, g);
                else
                    write_down(gaps_seen, r, g);
            }
        }
    }
    static void propose(Place& p, const Read& r, const Jump& g) {
        auto z = std::find_if(p.proposed.begin(), p.proposed.end(), [&](const GapSeen& x) { return x.length == g.n; });
        if (z == p.proposed.end()) z = p.proposed.insert(z, GapSeen{p.from, p.to, g.n, "", {}});
        ++z->n[static_cast<size_t>(r.library)];
    }
    std::vector<Place> places_of_gaps(const Habits& h, Totals& totals) const {  // those that more molecules share than mistakes explain
        std::vector<Place> out;
        for (const auto& [key, x] : gaps_seen) {
            const int up = x.length > 0, b = length_class(std::abs(x.length));
            if (const auto [ways, ends] = like_intron(x.at, -x.length); ways && ways <= kWays) ++totals.cut[ends][ways];
            const double n[2] = {over_at(0, key.first), over_at(1, key.first)}, born = h.born_with_gap();
            bool yes = false;
            for (int l = 0; l < 2; ++l) yes |= unusual(x.n[static_cast<size_t>(l)], n[l] * h.gap_rate(l, up, b), born);
            const double any = static_cast<double>(h.gaps[0][up][b] + h.gaps[1][up][b]) / lengths_in_class(b) / (static_cast<double>(h.bases[0] + h.bases[1]) + 2);
            if (yes || unusual(x.n[0] + x.n[1], (n[0] + n[1]) * any, born)) {
                if (out.empty() || key.first >= out.back().to) {
                    out.emplace_back();
                    out.back().from = key.first;
                }
                out.back().to = std::max(out.back().to, x.to);
                out.back().proposed.push_back(x);
            } else {
                for (int l = 0; l < 2; ++l) totals.lone[l][up][b] += x.n[static_cast<size_t>(l)];
            }
        }
        return out;
    }
    static bool stands_out(const Place& p, const Habits& h) {
        const int c = context_of(p.unit, p.copies);
        constexpr double kOften = .02;  // where people differ at more than one repeat in fifty, every repeat is looked at
        if (h.born_with(c) > kOften) return true;
        bool yes = false;
        const auto all = p.molecules();
        for (const GapSeen& x : p.proposed)
            for (int l = 0; l < 2; ++l) yes |= unusual(x.n[static_cast<size_t>(l)], static_cast<double>(all[static_cast<size_t>(l)] + x.n[static_cast<size_t>(l)]) * h.rate(l, c, step_of(x.length, p.unit)), h.born_with(c));
        p.changes([&](int change, const std::array<int64_t, 2>& k, const std::array<int64_t, 2>& n) {
            for (int l = 0; l < 2; ++l) yes |= unusual(k[static_cast<size_t>(l)], static_cast<double>(n[static_cast<size_t>(l)]) * h.rate(l, c, step_of(change, p.unit)), h.born_with(c));
        });
        return yes;
    }
    static void sum_up(const Place& p, Totals& t) {
        const int c = context_of(p.unit, p.copies);
        int64_t all = 0, other = 0;
        for (int l = 0; l < 2; ++l)
            for (int q = 0; q < kQualities; ++q) {
                t.step[Totals::cell(l, q, c, kSame)] += p.same[l][q];
                all += p.same[l][q];
            }
        for (const auto& e : p.other) {
            t.step[Totals::cell(e[1], e[2], c, step_of(e[0], p.unit))] += e[3];
            all += e[3];
            other += e[3];
        }
        if (!all) return;
        const double few = std::min(1.0, (kSpread - 1) / static_cast<double>(all));  // of more molecules, as many of so many
        ++t.spread[static_cast<size_t>((c * kSpread + static_cast<int>(static_cast<double>(all) * few)) * kSpread + static_cast<int>(static_cast<double>(other) * few + .5))];
    }
    void count_probes(Totals& t) {  // one position in 64, away from repeats
        std::vector<Place> probe;
        size_t k = 0;
        for (const auto& [a, b] : span.piece)
            for (int64_t p = a + 32; p < b; p += 64) {
                while (k < repeats.size() && repeats[k].to < p) ++k;
                if (at(p) == 'N' || !covered(p) || (k < repeats.size() && repeats[k].from <= p + 1)) continue;
                probe.emplace_back();
                probe.back().from = p;
                probe.back().to = p + 1;
            }
        walk(probe, [&](Place&, const Read& r, int, int32_t, int32_t) { ++t.over[r.library]; });
        t.probes += static_cast<int64_t>(probe.size());
    }

    // ---- stretches
    static constexpr int kPlenty = 12;  // bases without a difference on both sides of a stretch settle a molecule at once
    static constexpr int kWindow = 64;  // bases on either side that have a say
    static constexpr size_t kShapes = 32;
    // How much less likely a base is made by not matching
    static double wrong(uint8_t q) {
        static const std::array<double, 256> table = [] {
            std::array<double, 256> t{};
            for (int i = 0; i < 256; ++i) {
                const double e = std::clamp(std::pow(10.0, -(i == 255 ? 20 : i) / 10.0), 1e-3, .7);
                t[static_cast<size_t>(i)] = std::log(e / 3 / (1 - e));
            }
            return t;
        }();
        return table[q];
    }
    static double right(uint8_t q) {
        static const std::array<double, 256> table = [] {
            std::array<double, 256> t{};
            for (int i = 0; i < 256; ++i) t[static_cast<size_t>(i)] = std::log(1 - std::clamp(std::pow(10.0, -(i == 255 ? 20 : i) / 10.0), 1e-3, .7));
            return t;
        }();
        return table[q];
    }
    static constexpr double kNever = -1e300;
    static double sum_of(double a, double b) {
        if (a < b) std::swap(a, b);
        return b <= kNever / 2 ? a : a + std::log1p(std::exp(b - a));
    }
    int segment_at(const Read& r, int64_t p) const {  // the read's aligned bases that cover p, or -1
        const auto first = segments.begin() + r.segment[0], last = segments.begin() + r.segment[1];
        auto z = std::upper_bound(first, last, p, [](int64_t x, const Segment& s) { return x < s.r; });
        if (z == first) return -1;
        --z;
        return p < z->r + z->n ? static_cast<int>(z - segments.begin()) : -1;
    }

    // To hold a molecule on both sides of a place takes kPlenty bases. Where fewer than twice as many lie between two
    // places, a molecule that ends there cannot tell one from the other, and an inherited change of several bases casts
    // shadows: the aligner writes its molecules in many ways. Such places are one region, the nearest first, as long as
    // half of the molecules that reach it can span it.
    void join(std::vector<Region>& region) const {
        int64_t most = 2 * kWindow;
        for (int l = 0; l < 2; ++l) {
            std::vector<int64_t> n;
            for (const Read& r : reads)
                if (r.library == l) n.push_back(back(r).r + back(r).n - front(r).r);
            if (n.empty()) continue;
            std::nth_element(n.begin(), n.begin() + static_cast<std::ptrdiff_t>(n.size() / 2), n.end());
            most = std::min(most, n[n.size() / 2] / 2 - kFlank);
        }
        std::vector<std::pair<int64_t, size_t>> near;
        for (size_t i = 1; i < region.size(); ++i)
            if (const int64_t d = region[i].from - region[i - 1].to; d < 2 * kPlenty) near.push_back({d, i});
        std::sort(near.begin(), near.end());
        std::vector<size_t> head(region.size()), tail(region.size());  // first and last region of every group, kept at its last and first
        for (size_t i = 0; i < region.size(); ++i) head[i] = tail[i] = i;
        for (const auto& [d, i] : near) {
            const size_t a = head[i - 1], b = tail[i];
            if (region[b].to - region[a].from > most) continue;
            head[b] = a;
            tail[a] = b;
        }
        std::vector<Region> out;
        for (size_t i = 0; i < region.size(); i = tail[i] + 1) {
            Region g = std::move(region[i]);
            for (size_t j = i + 1; j <= tail[i]; ++j) {
                g.to = std::max(g.to, region[j].to);
                g.part.insert(g.part.end(), region[j].part.begin(), region[j].part.end());
            }
            out.push_back(std::move(g));
        }
        region = std::move(out);
    }

    void tell_stretches(std::vector<Part>& all, std::vector<Stretch>& found, Totals& totals) {
        std::stable_sort(all.begin(), all.end(), [](const Part& a, const Part& b) { return a.p->from != b.p->from ? a.p->from < b.p->from : a.p->to < b.p->to; });
        std::vector<Region> region;
        for (const Part& t : all) {  // places that touch are one region
            if (region.empty() || t.p->from > region.back().to) {
                region.emplace_back();
                region.back().from = t.p->from;
                region.back().to = t.p->to;
            }
            region.back().to = std::max(region.back().to, t.p->to);
            region.back().part.push_back(t);
        }
        join(region);
        for (size_t i = 0; i < reads.size(); ++i) {
            const Read& r = reads[i];
            const int64_t lo = front(r).r - r.clip[0], hi = back(r).r + back(r).n + r.clip[1];
            auto g = std::lower_bound(region.begin(), region.end(), lo, [](const Region& z, int64_t v) { return z.to < v; });
            for (; g != region.end() && g->from <= hi; ++g)
                if (!mate_speaks(r, g->from, g->to)) g->read.push_back(static_cast<int32_t>(i));
        }
        for (Region& g : region) weigh(g);
        for (Region& g : region) {  // looks come last: molecules laid anew take back the mismatches that the aligner gave them
            if (g.allele.empty()) continue;
            Stretch t;
            t.chrom = span.chrom;
            t.from = g.from;
            t.to = g.to;
            t.before = at(g.from - 1);
            // one voice for every molecule; alleles and sets of them in an order of their own, whatever that of the reads
            const auto last = [&](const Say& v) { return mate_end(reads[static_cast<size_t>(v.read)]); };
            std::sort(g.say.begin(), g.say.end(), [&](const Say& a, const Say& b) { return a.pair != b.pair ? a.pair < b.pair : a.sure != b.sure ? a.sure > b.sure : last(a) < last(b); });
            g.say.erase(std::unique(g.say.begin(), g.say.end(), [](const Say& a, const Say& b) { return a.pair == b.pair; }), g.say.end());
            if (g.say.empty()) continue;
            std::vector<int> used;
            for (const Say& v : g.say)
                for (int a : v.set)
                    if (a) used.push_back(a);
            const auto text = [&](int a) -> const std::string& { return g.allele[static_cast<size_t>(a)]; };
            std::sort(used.begin(), used.end(), [&](int a, int b) { return text(a) != text(b) ? text(a) < text(b) : a < b; });
            used.erase(std::unique(used.begin(), used.end()), used.end());
            used.insert(used.begin(), 0);
            std::vector<uint16_t> number(g.allele.size(), 0);
            for (size_t k = 0; k < used.size(); ++k) {
                number[static_cast<size_t>(used[k])] = static_cast<uint16_t>(k);
                const std::string& s = text(used[k]);
                t.allele.push_back(s);
                t.intron.push_back(0);
                if (s.size() + kLeastIntron <= g.allele[0].size())
                    for (const Gap& z : gaps_of(g.allele[0], s))
                        if (const auto [ways, ends] = like_intron(g.from + z.at, z.in.empty() ? z.out : 0); ends && ways <= kWays) t.intron.back() = static_cast<uint8_t>(ways);
            }
            std::map<std::vector<uint16_t>, std::map<std::array<int, 2>, double>> n;
            for (const Say& v : g.say) {
                const Read& r = reads[static_cast<size_t>(v.read)];
                std::vector<uint16_t> s;
                for (int a : v.set) s.push_back(number[static_cast<size_t>(a)]);
                std::sort(s.begin(), s.end());
                n[s][{r.library, lowest_level(r, v.qa, v.qb)}] += 1;
                if (s.size() == 1) look(t, r, s[0], v);
            }
            // Keep sorted sets in one contiguous strip per stretch. The order
            // of both levels of the map determines the order of the fit.
            t.first.reserve(n.size() + 1);
            t.first.push_back(0);
            for (const auto& [s, of] : n) {
                const auto id = static_cast<int>(t.first.size() - 1);
                for (const auto& [k, x] : of)
                    t.seen.push_back({id, static_cast<uint8_t>(k[0]), static_cast<uint8_t>(k[1]), x});
                t.set.insert(t.set.end(), s.begin(), s.end());
                t.first.push_back(t.set.size());
            }
            std::sort(t.marks.begin(), t.marks.end(), [](const Marks& a, const Marks& b) { return a.allele < b.allele; });
            found.push_back(std::move(t));
            for (const Part& u : g.part)
                if (u.repeat) ++totals.in_stretches[static_cast<size_t>(context_of(u.p->unit, u.p->copies))];
        }
    }

    void look(Stretch& t, const Read& r, int allele, const Say& v) const {
        auto m = std::find_if(t.marks.begin(), t.marks.end(), [&](const Marks& x) { return x.allele == allele; });
        if (m == t.marks.end()) {
            t.marks.emplace_back();
            m = t.marks.end() - 1;
            m->allele = allele;
        }
        // Mismatches and gaps nearby, others than those that its allele explains: on the side where the molecule was laid anew
        // along it, those that are left then
        int own = 0, company = 0;
        const int64_t lo = t.from - kReach, hi = t.to + kReach;
        const auto differs = [&](size_t p, int base) {
            const auto& n = shared[p * 4 + static_cast<size_t>(base)];
            if (n[0] + n[1] <= 2)
                ++own;
            else if (n[1] * 5 < over_at(1, static_cast<int64_t>(p) + start))
                ++company;
        };
        const auto laid_anew = [&](int64_t p) { return v.anew > 0 ? p >= t.from : v.anew < 0 && p < t.to; };
        for (auto x = std::lower_bound(misses.begin() + r.miss[0], misses.begin() + r.miss[1], lo - start, [](const Miss& y, int64_t p) { return y.at < p; }); x != misses.begin() + r.miss[1] && x->at + start < hi; ++x)
            if (!x->gone && !laid_anew(x->at + start)) differs(static_cast<size_t>(x->at), x->base);
        for (uint32_t k = r.jump[0]; k < r.jump[1]; ++k)  // those inside have been told
            if (jumps[k].r >= lo && jumps[k].r < hi && (jumps[k].r < t.from || jumps[k].r > t.to) && !laid_anew(jumps[k].r)) ++own;
        const int32_t first = front(r).q, last = back(r).q + back(r).n - 1;  // of its aligned bases
        for (int32_t q = v.anew > 0 ? v.qb : v.qa; v.anew && q >= first && q <= last; q += v.anew) {
            const int64_t p = v.anew > 0 ? t.to + q - v.qb : t.from - 1 - (v.qa - q);
            if (p < std::max(lo, start) || p >= std::min(hi, start + static_cast<int64_t>(reference.text.size()))) break;
            const int code = noise::base_code(base(r, q));
            if (code >= 0 && code < 4 && at(p) != 'N' && at(p) != "ACGT"[code] && !std::binary_search(known_from, known_to, known_key(span.chrom, p, code))) differs(static_cast<size_t>(p - start), code);
        }
        int beside = 255;
        for (int k = 0; k <= kFlank; ++k) {
            if (v.qa - k >= 0) beside = std::min<int>(beside, quality(r, v.qa - k));
            if (v.qb + k < r.length) beside = std::min<int>(beside, quality(r, v.qb + k));
        }
        const int level[kLooks] = {
            r.mapping,
            static_cast<int>(std::upper_bound(kEndLevels + 1, kEndLevels + kLevels[kEnd], v.end) - kEndLevels) - 1,
            !v.clipped,
            own > 3   ? 0
            : own > 1 ? 1
            : own     ? 2
                      : 3,
            company > 1 ? 0
            : company   ? 1
                        : 2,
            beside < 15   ? 0
            : beside < 25 ? 1
            : beside < 35 ? 2
                          : 3,
            r.reverse,
            r.first};
        for (int k = 0; k < kLooks; ++k) {
            uint16_t& n = m->n[r.library][first_level(k) + level[k]];
            n = static_cast<uint16_t>(std::min(n + 1, 65535));
        }
        const double middle = std::max(
            kFlank + 1.0,
            .5 * static_cast<double>(back(r).r + back(r).n - front(r).r - (t.to - t.from)));  // as far from both ends
        for (int j = 0; j < kLevels[kEnd]; ++j) {
            const double lo = std::max(kFlank, kEndLevels[j]), hi = kEndLevels[j + 1];
            m->ends[r.library][j] +=
                static_cast<float>((std::min(hi, middle) - std::min(lo, middle)) / (middle - kFlank));
        }
    }

    // Every molecule of a region against every shape that two molecules show whole
    void weigh(Region& g) {
        const int64_t a = g.from - 1, b = g.to;  // the bases beside the region
        if (g.from - start < 1 || b - start >= static_cast<int64_t>(reference.text.size())) return;
        const std::string plain = reference.text.substr(static_cast<size_t>(g.from - start), static_cast<size_t>(b - g.from));
        struct Own {
            int x = -1, y = -1;  // aligned bases that cover the base before and the one behind
            int32_t qa = 0, qb = 0;
            bool passes = false, gaps = false;
            int inserted = 0;
            std::string shape;  // what it shows between the two, if it passes the region
        };
        std::vector<Own> own(g.read.size());
        std::map<std::string, int> seen;
        for (size_t k = 0; k < own.size(); ++k) {
            const Read& r = reads[static_cast<size_t>(g.read[k])];
            Own& o = own[k];
            o.x = segment_at(r, a);
            o.y = segment_at(r, b);
            if (o.x >= 0) o.qa = segments[static_cast<size_t>(o.x)].q + static_cast<int32_t>(a - segments[static_cast<size_t>(o.x)].r);
            if (o.y >= 0) o.qb = segments[static_cast<size_t>(o.y)].q + static_cast<int32_t>(b - segments[static_cast<size_t>(o.y)].r);
            for (uint32_t z = r.jump[0]; z < r.jump[1] && jumps[z].r <= g.to; ++z)
                if (jumps[z].r >= g.from) {
                    o.gaps = true;
                    o.inserted += std::max(0, jumps[z].n);
                }
            o.passes = o.x >= 0 && o.y >= 0 && o.qa - front(r).q >= kFlank - 1 && back(r).q + back(r).n - o.qb >= kFlank;
            if (!o.passes) continue;
            o.shape = text(r, o.qa + 1, o.qb - o.qa - 1);
            ++seen[o.shape];
        }
        // the shape of the reference, those with one unit more or less of every repeat, and what two molecules show
        std::vector<std::string> shape;
        const auto include = [&](const std::string& s) {
            if (std::find(shape.begin(), shape.end(), s) == shape.end()) shape.push_back(s);
        };
        include(plain);
        for (const Part& t : g.part)
            if (t.repeat) {
                const size_t f = static_cast<size_t>(t.p->from - g.from), u = static_cast<size_t>(t.p->unit);
                include(plain.substr(0, f) + plain.substr(f, u) + plain.substr(f));
                include(plain.substr(0, f) + plain.substr(f + u));
            }
        for (const Part& t : g.part)
            for (const GapSeen& x : t.p->proposed) {
                const size_t f = static_cast<size_t>(x.at - g.from), n = static_cast<size_t>(std::abs(x.length)), u = static_cast<size_t>(t.p->unit);
                std::string in = x.in;
                if (t.repeat)
                    for (size_t i = 0; x.length > 0 && i < n; ++i) in += plain[f + i % u];
                if (x.length > 0 || f + n <= plain.size()) include(plain.substr(0, f) + in + plain.substr(f + (x.length > 0 ? 0 : n)));
            }
        std::vector<std::pair<int, const std::string*>> more;
        for (const auto& [s, n] : seen)
            if (n > 1) more.push_back({n, &s});
        std::stable_sort(more.begin(), more.end(), [](const auto& x, const auto& y) { return x.first > y.first; });
        for (size_t i = 0; i < std::min(more.size(), kShapes); ++i) include(*more[i].second);
        size_t longest = 0;
        for (const std::string& s : shape) longest = std::max(longest, s.size());
        // Sequences that the same gaps make of the reference's, exchanged bases aside, are one allele. A person has two at most,
        // and each has copies with a misread base: beside its gap that may be written as another gap of the same length. So what
        // only exchanged bases part from one of the two sequences that most molecules show is that one's allele, unless changes
        // of repeats' lengths alone make it
        std::unordered_map<std::string, int> met;
        std::vector<std::vector<Gap>> made;
        const auto original = [&](const std::string& s, const std::vector<Gap>& gaps) -> const std::string* {
            if (std::all_of(gaps.begin(), gaps.end(), [&](const Gap& z) { return repeat_of(plain, z).unit > 0; })) return nullptr;
            for (size_t i = 0; i < std::min<size_t>(2, more.size()) && *more[i].second != s; ++i)
                if (only_exchanged(*more[i].second, s)) return more[i].second;
            return nullptr;
        };
        const auto allele_of = [&](const std::string& s, bool add) {
            if (const auto z = met.find(s); z != met.end()) return z->second;
            std::vector<Gap> gaps = s == plain ? std::vector<Gap>{} : gaps_of(plain, s);
            for (const std::string* o = original(s, gaps); o; o = original(*o, gaps)) gaps = gaps_of(plain, *o);
            for (size_t c = 0; c < made.size(); ++c)
                if (same_gaps(made[c], gaps)) return met[s] = static_cast<int>(c);
            if (!add) return -1;
            g.allele.push_back(with_gaps(plain, gaps));
            made.push_back(gaps);
            return met[s] = static_cast<int>(g.allele.size()) - 1;
        };
        const size_t K = shape.size();
        std::vector<int> of(K);
        for (size_t h = 0; h < K; ++h) of[h] = allele_of(shape[h], true);
        const size_t C = g.allele.size();
        enum How : char { kAsAligned, kFromLeft, kFromRight };
        std::vector<double> fit(K), by_allele(C);
        std::vector<char> how(K), covered(K);  // covered: what was clipped there matches the shape
        std::vector<std::pair<double, int>> order;
        const double junk = std::log(.25), few = std::log(.01);  // bases that match nothing, and how rare it is that some do
        for (size_t k = 0; k < own.size(); ++k) {
            Read& r = reads[static_cast<size_t>(g.read[k])];
            const Own& o = own[k];
            const Segment first = front(r), last = back(r);
            const auto seg = [&](int i) -> const Segment& { return segments[static_cast<size_t>(i)]; };
            const bool left = o.x >= 0 && a - seg(o.x).r + 1 >= kFlank, right = o.y >= 0 && seg(o.y).r + seg(o.y).n - b >= kFlank;  // held on that side
            int32_t t0 = 0, t1 = 0;                              // the bases that have a say, clipped ones included
            const auto say = [&](std::vector<int> set, double sure, size_t by) {  // by: the shape that the molecule is laid along, K for its own
                Say z{r.pair, g.read[k], static_cast<float>(sure), std::move(set), o.qa, o.qb, static_cast<int>(std::min(g.from - first.r, last.r + last.n - g.to)), r.clip_far[0] || r.clip_far[1]};
                if (by < K && how[by] != kAsAligned) {
                    const int32_t L = static_cast<int32_t>(shape[by].size());
                    const bool all = covered[by];
                    if (how[by] == kFromRight) {
                        z.qa = std::max(0, o.qb - L - 1);
                        z.qb = o.qb;
                        z.end = static_cast<int>(std::min<int64_t>(last.r + last.n - b, o.qb - (all ? t0 : first.q)));
                        z.clipped = r.clip_far[1] || (r.clip_far[0] && !all);
                        z.anew = -1;
                    } else {
                        z.qa = o.qa;
                        z.qb = std::min(r.length - 1, o.qa + L + 1);
                        z.end = static_cast<int>(std::min<int64_t>(a - first.r + 1, (all ? t1 : last.q + last.n - 1) - o.qa));
                        z.clipped = r.clip_far[0] || (r.clip_far[1] && !all);
                        z.anew = 1;
                    }
                }
                g.say.push_back(std::move(z));
            };
            if (!left && !right) {
                if (o.passes) say({allele_of(o.shape, true)}, .99, K);
                continue;
            }
            if ((o.x < 0 && first.r <= a) || (o.y < 0 && last.r + last.n > b)) continue;  // the base beside the stretch is deleted: another event
            // On either side up to the next gap, the end of the read or that of the window; what was clipped there may
            // match a shape or nothing
            const int32_t reach = static_cast<int32_t>(longest) + 1 + kWindow;
            const int final = static_cast<int>(r.segment[1]) - 1, initial = static_cast<int>(r.segment[0]);
            int32_t q0 = seg(std::max(initial, o.x)).q, q1 = o.y >= 0 ? seg(o.y).q + seg(o.y).n - 1 : last.q + last.n - 1;
            t0 = o.x <= initial ? q0 - r.clip[0] : q0;
            t1 = o.y < 0 || o.y == final ? q1 + r.clip[1] : q1;
            const int32_t l0 = std::max(0, o.x >= 0 ? o.qa - kWindow : o.qb - reach), l1 = std::min(r.length - 1, o.y >= 0 ? o.qb + kWindow : o.qa + reach);
            t0 = q0 > l0 ? std::max(t0, l0) : l0;
            q0 = std::max(q0, l0);
            t1 = q1 < l1 ? std::min(t1, l1) : l1;
            q1 = std::min(q1, l1);
            const auto off = [&](int32_t q, char c) {
                const char y = base(r, q);
                return y == c || y == 'N' || c == 'N' ? 0.0 : wrong(quality(r, q));
            };
            double before = 0, behind = 0;
            if (o.x >= 0)
                for (int32_t q = q0; q <= o.qa; ++q) before += off(q, at(a - (o.qa - q)));
            if (o.y >= 0)
                for (int32_t q = o.qb; q <= q1; ++q) behind += off(q, at(b + q - o.qb));
            const auto known = std::find(shape.begin(), shape.end(), o.shape);
            if (o.passes && left && right && before == 0 && behind == 0 && t0 == q0 && t1 == q1 && o.qa - q0 + 1 >= kPlenty && q1 - o.qb + 1 >= kPlenty) {
                say({known != shape.end() ? of[static_cast<size_t>(known - shape.begin())] : allele_of(o.shape, true)}, 1, K);
                continue;
            }
            const double head = t0 < q0 ? (q0 - t0) * junk + few : 0, tail = t1 > q1 ? (t1 - q1) * junk + few : 0;
            double best = kNever;
            bool as_seen = false;
            constexpr double kHopeless = 20;
            for (size_t h = 0; h < K; ++h) {
                const std::string& s = shape[h];
                const int32_t L = static_cast<int32_t>(s.size());
                fit[h] = kNever;
                how[h] = kAsAligned;
                covered[h] = 0;
                if (o.passes && o.shape == s) {
                    fit[h] = before + behind + head + tail;
                    as_seen = true;
                }
                if (left) {  // held on the left, laid anew to the right
                    const auto next = [&](int32_t q) {
                        const int32_t j = q - o.qa - 1;
                        return off(q, j < L ? s[static_cast<size_t>(j)] : at(b + j - L));
                    };
                    double v = before + head, c = 0;
                    for (int32_t q = o.qa + 1; q <= q1 && v > best - kHopeless; ++q) v += next(q);
                    for (int32_t q = q1 + 1; q <= t1 && c > tail; ++q) c += next(q);
                    if (t1 == q1) c = 0;
                    v += std::max(c, tail);
                    if (v > fit[h]) {
                        fit[h] = v;
                        how[h] = kFromLeft;
                        covered[h] = t1 > q1 && c > tail;
                    }
                }
                if (right) {  // held on the right, laid anew to the left
                    const auto next = [&](int32_t q) {
                        const int32_t j = o.qb - 1 - q;
                        return off(q, j < L ? s[static_cast<size_t>(L - 1 - j)] : at(a - (j - L)));
                    };
                    double v = behind + tail, c = 0;
                    for (int32_t q = o.qb - 1; q >= q0 && v > best - kHopeless; --q) v += next(q);
                    for (int32_t q = q0 - 1; q >= t0 && c > head; --q) c += next(q);
                    if (t0 == q0) c = 0;
                    v += std::max(c, head);
                    if (v > fit[h]) {
                        fit[h] = v;
                        how[h] = kFromRight;
                        covered[h] = t0 < q0 && c > head;
                    }
                }
                best = std::max(best, fit[h]);
            }
            double own_shape = kNever, none = kNever;
            if (o.passes) {
                if (!as_seen && o.gaps) own_shape = before + behind + head + tail + std::log(std::min(.5, lone_gap[r.library] * static_cast<double>(b - g.from + 2 * kFlank))) + o.inserted * junk;
            } else {  // a shape that no molecule shows whole
                none = (left ? t1 - o.qa : o.qb - t0) * junk + few;
                double v = 0;
                if (left && t1 > q1) {
                    int x = o.x;
                    for (int32_t q = o.qa + 1; q <= q1; ++q) {
                        while (x < final && q >= seg(x).q + seg(x).n) ++x;
                        if (q >= seg(x).q && q < seg(x).q + seg(x).n) v += off(q, at(seg(x).r + q - seg(x).q));
                    }
                    none = std::max(none, v + tail);
                }
                if (!left && t0 < q0) {
                    int x = o.y;
                    for (int32_t q = o.qb - 1; q >= q0; --q) {
                        while (x > initial && q < seg(x).q) --x;
                        if (q >= seg(x).q && q < seg(x).q + seg(x).n) v += off(q, at(seg(x).r + q - seg(x).q));
                    }
                    none = std::max(none, v + head);
                }
            }
            // Every shape counts alike: a molecule tells an allele only by its bases. It agrees with the fewest alleles
            // that hold 99 % of what could be
            constexpr double kSure = .99;
            std::fill(by_allele.begin(), by_allele.end(), kNever);
            for (size_t h = 0; h < K; ++h) by_allele[static_cast<size_t>(of[h])] = sum_of(by_allele[static_cast<size_t>(of[h])], fit[h]);
            if (own_shape > kNever)
                if (const int mine = allele_of(o.shape, false); mine >= 0 && mine < static_cast<int>(C)) {
                    by_allele[static_cast<size_t>(mine)] = sum_of(by_allele[static_cast<size_t>(mine)], own_shape);
                    own_shape = kNever;
                }
            double total = sum_of(own_shape, none);
            order.clear();
            for (size_t c = 0; c < C; ++c) {
                total = sum_of(total, by_allele[c]);
                order.push_back({-by_allele[c], static_cast<int>(c)});
            }
            if (own_shape > kNever) order.push_back({-own_shape, -1});
            std::sort(order.begin(), order.end());
            double sum = kNever;
            std::vector<int> set;
            for (const auto& [v, c] : order) {
                if (std::exp(sum - total) >= kSure || -v < -order.front().first - kHopeless) break;
                sum = sum_of(sum, -v);
                set.push_back(c);
            }
            const double sure = std::exp(sum - total);
            if (sure < kSure || set.size() >= C + (own_shape > kNever)) continue;
            for (int& c : set)
                if (c < 0) c = allele_of(o.shape, true);
            const size_t top = static_cast<size_t>(std::max_element(fit.begin(), fit.end()) - fit.begin());
            say(set, sure, fit[top] >= own_shape ? top : K);
            if (how[top] != kAsAligned && fit[top] > own_shape && (o.passes ? shape[top] != o.shape : shape[top] != plain || o.gaps)) {  // laid anew: its mismatches there were the aligner's
                const int64_t lo = how[top] == kFromLeft ? a + 1 : o.x >= 0 ? seg(o.x).r : first.r, hi = how[top] == kFromRight ? b : o.y >= 0 ? seg(o.y).r + seg(o.y).n : last.r + last.n;
                for (uint32_t z = r.miss[0]; z < r.miss[1]; ++z) {
                    Miss& x = misses[z];
                    if (x.gone || x.at + start < lo || x.at + start >= hi) continue;
                    uint16_t& n = shared[static_cast<size_t>(x.at) * 4 + x.base][static_cast<size_t>(r.library)];
                    if (n) --n;
                    x.gone = true;
                }
            }
        }
    }
};

// ----------------------------------------------------------------------------------------------------------------
struct Collected {
    std::vector<Stretch> stretch;
    Totals totals;
};
// use: gets what is seen, first over stretches of four million bases spread evenly over the regions, as many as hold
// `enough` places, or over everything; that is what a model learns from. Then, part by part, over the rest of a large
// genome. Only one part is held at a time.
template <class F>
void collect(const std::string& tumour, const std::string& normal, const std::string& fasta, const std::vector<Interval>& regions, const std::vector<std::string>& chroms, const Known& known, [[maybe_unused]] int threads, double enough, F&& use) {
    const Alignments opened[2] = {Alignments(tumour, fasta), Alignments(normal, fasta)};
    std::string failure;
    Collected all;
    // calls body(worker, i) for every i below n
    const auto in_parallel = [&](int64_t n, auto&& body) {
        NOISE_OMP(omp parallel num_threads(std::max(1, threads))) {
            bool ok = true;
            const auto guard = [&](auto&& f) {  // the first failure is reported after the loop
                try {
                    f();
                } catch (const std::exception& e) {
                    ok = false;
                    NOISE_OMP(omp critical(indel_failure))
                    if (failure.empty()) failure = e.what();
                }
            };
            std::unique_ptr<Worker> w;
            guard([&] { w = std::make_unique<Worker>(tumour, normal, fasta, opened); });
            NOISE_OMP(omp for schedule(dynamic, 1))
            for (int64_t i = 0; i < n; ++i)
                if (ok) guard([&] { body(*w, static_cast<size_t>(i)); });
            if (w) {
                NOISE_OMP(omp critical(indel_totals))
                all.totals += w->totals;
            }
        }
        if (!failure.empty()) throw std::runtime_error(failure);
    };
    // Cut at multiples of the length, pile-ups in smaller pieces; neighbouring small intervals go together
    const auto tile = [&](int64_t length) {
        std::vector<Span> out;
        int chrom = -1;
        for (const Interval& r : regions) {
            chrom = static_cast<int>(std::find(chroms.begin(), chroms.end(), r.chrom) - chroms.begin());
            for (int64_t s = r.start, e, step = length; s < r.end; s = e) {
                for (;; step /= 2) {
                    e = std::min(r.end, (s / step + 1) * step);
                    const Interval iv{r.chrom, s, e};
                    if (step <= noise::kIndexCell / 4 || noise::stored_bytes(opened[0], iv) + noise::stored_bytes(opened[1], iv) <= noise::kPileUp) break;
                }
                if (e % length == 0) step = length;
                if (!out.empty() && out.back().chrom == chrom && s - out.back().to() < 2 * kPad && e - out.back().from() <= length && s != out.back().to())
                    out.back().piece.push_back({s, e});
                else
                    out.push_back({chrom, {{s, e}}});
            }
        }
        return out;
    };
    Habits habits;
    {  // told by some hundred stretches of 16 kb
        const std::vector<Span> probe = tile(noise::kIndexCell);
        const size_t skip = std::max<size_t>(1, probe.size() / 300);
        std::vector<Habits> h((probe.size() + skip - 1) / skip);
        in_parallel(static_cast<int64_t>(h.size()), [&](Worker& w, size_t i) {
            const Span& s = probe[i * skip];
            Tile(s, chroms[static_cast<size_t>(s.chrom)], known, w).tell_habits(h[i]);
        });
        for (const Habits& x : h) habits += x;
    }
    const std::vector<Span> tiles = tile(kTile);
    // stretches of four million bases; the first ones as evenly spread as the multiples of the golden ratio
    std::vector<std::vector<size_t>> group;
    int64_t length = INT64_MAX;
    for (size_t t = 0; t < tiles.size(); ++t) {
        if (length >= 4000000) group.emplace_back(), length = 0;
        group.back().push_back(t);
        length += tiles[t].size();
    }
    std::vector<size_t> order(group.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [](size_t a, size_t b) { return static_cast<uint32_t>(a) * 2654435769u < static_cast<uint32_t>(b) * 2654435769u; });
    std::map<size_t, std::vector<Stretch>> held;  // by tile
    const auto read = [&](size_t from, size_t to) {
        std::vector<size_t> which;
        for (size_t i = from; i < to; ++i) which.insert(which.end(), group[order[i]].begin(), group[order[i]].end());
        std::sort(which.begin(), which.end());
        std::vector<std::vector<Stretch>> part(which.size());
        in_parallel(static_cast<int64_t>(which.size()), [&](Worker& w, size_t i) {
            const Span& s = tiles[which[i]];
            Tile(s, chroms[static_cast<size_t>(s.chrom)], known, w).examine(habits, w.totals, part[i]);
        });
        double places = 0;
        for (size_t i = 0; i < which.size(); ++i) {
            places += static_cast<double>(part[i].size());
            held.emplace(which[i], std::move(part[i]));
        }
        return places;
    };
    const auto hand_over = [&] {
        size_t n = 0;
        for (const auto& [t, x] : held) n += x.size();
        all.stretch.reserve(n);
        for (auto& [t, x] : held) std::move(x.begin(), x.end(), std::back_inserter(all.stretch));
        held.clear();
        trim_heap_pages();
        use(std::move(all));
        all = Collected();
    };
    size_t done = 0;
    double places = 0;
    while (done < order.size() && places < enough) {
        const double wanted = done ? std::min(4.0 * static_cast<double>(done), std::ceil((enough - places) / std::max(1.0, places) * static_cast<double>(done))) : 8;
        const size_t to = std::min(order.size(), done + std::max<size_t>(8, static_cast<size_t>(wanted)));
        places += read(done, to);
        done = to;
    }
    hand_over();
    std::sort(order.begin() + static_cast<std::ptrdiff_t>(done), order.end());
    const size_t together = std::max<size_t>(8, done);
    for (size_t to; done < order.size(); done = to) {
        to = std::min(order.size(), done + together);
        read(done, to);
        hand_over();
    }
}

}  // namespace solvus::indel
