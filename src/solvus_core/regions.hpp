#pragma once
// The regions that were asked for, segment by segment
#include <algorithm>

#include "solvus_core/noise_reads.hpp"
#include "solvus_core/snv_caller.hpp"

namespace solvus {

inline std::vector<SnvInterval> in_order(std::vector<SnvInterval> intervals) {  // by contig name and start
    std::stable_sort(intervals.begin(), intervals.end(), [](const SnvInterval& a, const SnvInterval& b) {
        return a.chrom != b.chrom ? a.chrom < b.chrom : a.start < b.start;
    });
    return intervals;
}
inline std::vector<noise::Interval> joined(const std::vector<SnvInterval>& sorted) {  // those that touch are one
    std::vector<noise::Interval> out;
    for (const SnvInterval& v : sorted) {
        if (v.end <= v.start) continue;
        if (!out.empty() && out.back().chrom == v.chrom && v.start <= out.back().end)
            out.back().end = std::max(out.back().end, v.end);
        else
            out.push_back({v.chrom, v.start, v.end});
    }
    return out;
}
// the segment of the interval that holds a position
inline int segment_of(const std::vector<SnvInterval>& sorted, const std::string& chrom, int64_t pos0) {
    auto it = std::upper_bound(sorted.begin(), sorted.end(), pos0, [&](int64_t p, const SnvInterval& v) {
        return chrom != v.chrom ? chrom < v.chrom : p < v.start;
    });
    while (it != sorted.begin()) {
        --it;
        if (it->chrom != chrom) break;
        if (pos0 < it->end) return it->segment;
    }
    return 0;
}

}  // namespace solvus
