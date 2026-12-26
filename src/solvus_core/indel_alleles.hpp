#pragma once
// Alleles of a stretch of the genome as whole sequences, and what turns one into another: gaps, written as the usual
// aligners write them.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace solvus::indel {

struct Gap {  // between two sequences: where in the first, bases gone, bases put in
    int at = 0, out = 0;
    std::string in;
    bool operator==(const Gap&) const = default;
};
inline char base_at(const std::string& s, int i) {
    return s[static_cast<size_t>(i)];
}
inline std::string piece(const std::string& s, int from, int n) {
    return s.substr(static_cast<size_t>(from), static_cast<size_t>(n));
}

// The gaps that turn a into b, exchanged bases aside, each at its left-most place
inline std::vector<Gap> gaps_of(const std::string& a, const std::string& b) {
    const int la = static_cast<int>(a.size()), lb = static_cast<int>(b.size()), shorter = std::min(la, lb);
    int i = 0, j = 0;  // equal bases before and behind
    while (i < shorter && base_at(a, i) == base_at(b, i)) ++i;
    while (j < shorter - i && base_at(a, la - 1 - j) == base_at(b, lb - 1 - j)) ++j;
    const int n = la - i - j, k = lb - i - j;
    std::vector<Gap> out;
    constexpr double kMostCells = 4e6;  // longer ones are not aligned: all of the one for all of the other
    if (!n || !k || static_cast<double>(n) * k > kMostCells) {
        if (n || k) out.push_back({i, n, piece(b, i, k)});
    } else {  // best alignment with the usual weights: 5 for an exchanged base, 6 for a gap and 1 for each of its bases
        constexpr float kSwap = 5, kOpen = 6, kBase = 1, kNever = 1e9f;
        enum : uint8_t { kGone = 1, kCome = 2, kMoreGone = 4, kMoreCome = 8 };
        const size_t w = static_cast<size_t>(k) + 1;
        std::vector<float> best(w), gone(w);
        std::vector<uint8_t> way((static_cast<size_t>(n) + 1) * w, 0);
        for (size_t y = 0; y < w; ++y) {
            best[y] = y ? kOpen + kBase * static_cast<float>(y) : 0;
            gone[y] = kNever;
            way[y] = static_cast<uint8_t>(y ? kCome | (y > 1 ? kMoreCome : 0) : 0);
        }
        for (int x = 1; x <= n; ++x) {
            float corner = best[0], come = kNever;
            best[0] = kOpen + kBase * static_cast<float>(x);
            uint8_t* row = &way[static_cast<size_t>(x) * w];
            row[0] = static_cast<uint8_t>(kGone | (x > 1 ? kMoreGone : 0));
            for (int y = 1; y <= k; ++y) {
                const size_t c = static_cast<size_t>(y);
                uint8_t t = 0;
                const float open_gone = best[c] + kOpen + kBase, more_gone = gone[c] + kBase;
                if (more_gone <= open_gone) t |= kMoreGone;
                gone[c] = std::min(more_gone, open_gone);
                const float open_come = best[c - 1] + kOpen + kBase, more_come = come + kBase;
                if (more_come <= open_come) t |= kMoreCome;
                come = std::min(more_come, open_come);
                float v = corner + (base_at(a, i + x - 1) == base_at(b, i + y - 1) ? 0.f : kSwap);
                corner = best[c];
                if (gone[c] < v) v = gone[c], t |= kGone;
                if (come < v) v = come, t = static_cast<uint8_t>((t & ~kGone) | kCome);
                best[c] = v;
                row[c] = t;
            }
        }
        std::vector<Gap> back;
        Gap now;
        const auto close = [&] {
            if (now.out || !now.in.empty()) back.push_back(now);
            now = {};
        };
        for (int x = n, y = k, in = 0; x > 0 || y > 0;) {
            const uint8_t t = way[static_cast<size_t>(x) * w + static_cast<size_t>(y)];
            if (!in) in = t & (kGone | kCome);
            if (!in) {
                close();
                --x, --y;
            } else if (in == kGone) {
                now.at = --x;
                ++now.out;
                in = t & kMoreGone ? kGone : 0;
            } else {
                now.at = x;
                now.in.insert(now.in.begin(), base_at(b, i + --y));
                in = t & kMoreCome ? kCome : 0;
            }
        }
        close();
        for (auto z = back.rbegin(); z != back.rend(); ++z) {
            z->at += i;
            out.push_back(*z);
        }
    }
    for (Gap& z : out) {
        if (z.out && !z.in.empty()) continue;
        while (z.at > 0 && base_at(a, z.at - 1) == (z.out ? base_at(a, z.at + z.out - 1) : z.in.back())) {
            --z.at;
            if (!z.out) std::rotate(z.in.begin(), z.in.end() - 1, z.in.end());
        }
    }
    return out;
}

// Do only exchanged bases part these two, no gap? With the weights of the alignment two of them cost less than any two
// gaps
inline bool only_exchanged(const std::string& a, const std::string& b) {
    if (a.size() != b.size()) return false;
    int n = 0;
    for (size_t i = 0; i < a.size() && n < 3; ++i) n += a[i] != b[i];
    return n < 3 || gaps_of(a, b).empty();
}

inline std::string with_gaps(const std::string& a, const std::vector<Gap>& gaps) {
    std::string out;
    int at = 0;
    for (const Gap& z : gaps) {
        if (z.at < at) continue;
        out += piece(a, at, z.at - at);
        out += z.in;
        at = z.at + z.out;
    }
    return out + a.substr(static_cast<size_t>(at));
}

// The same gaps, and what is put in differs in fewer than one base of ten: one allele, read with errors
inline bool same_gaps(const std::vector<Gap>& a, const std::vector<Gap>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].at != b[i].at || a[i].out != b[i].out || a[i].in.size() != b[i].in.size()) return false;
        size_t differ = 0;
        for (size_t j = 0; j < a[i].in.size(); ++j) differ += a[i].in[j] != b[i].in[j];
        if (differ * 10 > a[i].in.size()) return false;
    }
    return true;
}

// What turns the allele that the gaps `a` make of the reference's sequence into the one that `b` make of it, as gaps of
// the former. Gaps that both have are none, those that touch are taken together, all others are undone or added one by
// one: two alleles of one length may differ by a base less here and one more there, though laid upon each other they
// differ by one exchanged base.
inline std::vector<Gap> between(const std::string& ref, const std::vector<Gap>& a, const std::vector<Gap>& b) {
    std::vector<Gap> out;
    int shift = 0;  // how much longer the first allele is than the reference up to here
    for (size_t i = 0, j = 0; i < a.size() || j < b.size();) {
        const size_t i0 = i, j0 = j;
        const int lo = i == a.size() ? b[j].at : j == b.size() ? a[i].at : std::min(a[i].at, b[j].at);
        int hi = lo;
        for (bool more = true; more;) {
            more = false;
            if (i < a.size() && a[i].at <= hi) hi = std::max(hi, a[i].at + a[i].out), ++i, more = true;
            if (j < b.size() && b[j].at <= hi) hi = std::max(hi, b[j].at + b[j].out), ++j, more = true;
        }
        const auto made = [&](const std::vector<Gap>& gaps, size_t from, size_t to) {  // of the reference's [lo, hi)
            std::string s;
            int at = lo;
            for (size_t k = from; k < to; ++k) {
                s += piece(ref, at, gaps[k].at - at);
                s += gaps[k].in;
                at = gaps[k].at + gaps[k].out;
            }
            return s + piece(ref, at, hi - at);
        };
        const std::string x = made(a, i0, i), y = made(b, j0, j);
        const int lx = static_cast<int>(x.size()), ly = static_cast<int>(y.size());
        if (x != y) {
            int p = 0, q = 0;
            while (p < lx && p < ly && base_at(x, p) == base_at(y, p)) ++p;
            while (q < lx - p && q < ly - p && base_at(x, lx - 1 - q) == base_at(y, ly - 1 - q)) ++q;
            const std::string gone = piece(x, p, lx - p - q), come = piece(y, p, ly - p - q);
            const int at = lo + shift + p;
            std::vector<Gap> gaps;
            if (!gone.empty() && !come.empty()) gaps = gaps_of(gone, come);
            if (gaps.empty() || with_gaps(gone, gaps) != come) {
                out.push_back({at, static_cast<int>(gone.size()), come});
            } else {
                for (Gap& z : gaps) {
                    z.at += at;
                    out.push_back(std::move(z));
                }
            }
        }
        shift += lx - (hi - lo);
    }
    return out;
}

// ----------------------------------------------------------------------------------------------------------------
// repeats
constexpr int kLongestUnit = 6;
constexpr int least_bases(int unit) {
    return unit == 1 ? 4 : 3 * unit;
}  // that make a repeat
struct Repeat {
    int unit = 0, bases = 0;  // no repeat: 0
};
// the repeat of `a` whose length a gap changes
inline Repeat repeat_of(const std::string& a, const Gap& gap) {
    if (gap.out && !gap.in.empty()) return {};
    const std::string z = gap.out ? piece(a, gap.at, gap.out) : gap.in;
    const int n = static_cast<int>(z.size()), size = static_cast<int>(a.size());
    int unit = 0;
    for (int v = 1; v <= kLongestUnit && v <= n && !unit; ++v) {
        bool same = n % v == 0;
        for (int i = v; i < n && same; ++i) same = base_at(z, i) == base_at(z, i - v);
        if (same) unit = v;
    }
    if (!unit) return {};
    int lo = gap.at, hi = gap.at + gap.out;
    while (hi < size && base_at(a, hi) == base_at(z, (hi - gap.at) % unit)) ++hi;
    while (lo > 0 && base_at(a, lo - 1) == base_at(z, ((lo - 1 - gap.at) % unit + unit) % unit)) --lo;
    return hi - lo >= least_bases(unit) ? Repeat{unit, hi - lo} : Repeat{};
}
// Do the bases from p on repeat with this period, and with no shorter one? `at` gives a base by its place, `same` says
// whether two known bases are equal.
template <class At>
bool starts_repeat(const At& at, int64_t p, int unit) {
    if (at(p) != at(p + unit)) return false;
    for (int v = 1; v < unit; ++v) {
        if (unit % v) continue;
        bool shorter = true;
        for (int i = 0; i + v < 2 * unit && shorter; ++i) shorter = at(p + i) == at(p + i + v);
        if (shorter) return false;
    }
    return true;
}

// Contexts: by unit (1, 2, 3, 4, more) and number of units, and one for everything away from repeats
constexpr int kUnits = 5, kCopies = 32, kPlain = kUnits * kCopies, kContexts = kPlain + 1;
inline int unit_class(int unit) {
    return std::min(unit, kUnits) - 1;
}
inline int context_of(int unit, int copies) {
    return unit_class(unit) * kCopies + std::min(kCopies - 1, copies);
}
constexpr int kLengthClasses = 8;
inline int length_class(int n) {  // 1, 2, 3-4, 5-8, ...
    int b = 0;
    while (b < kLengthClasses - 1 && (1 << b) < n) ++b;
    return b;
}
inline double lengths_in_class(int b) {
    return b < 2 ? 1 : 1 << (b - 1);
}

}  // namespace solvus::indel
