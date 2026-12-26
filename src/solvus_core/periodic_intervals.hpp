#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

namespace solvus {

// Bit j means that the two strings agree at byte j.
inline std::uint32_t equal_bytes(const char* a, const char* b) {
#if defined(__SSE2__)
    const auto x = _mm_loadu_si128(reinterpret_cast<const __m128i*>(a));
    const auto y = _mm_loadu_si128(reinterpret_cast<const __m128i*>(b));
    return static_cast<std::uint32_t>(_mm_movemask_epi8(_mm_cmpeq_epi8(x, y)));
#else
    std::uint32_t bits = 0;
    for (int j = 0; j < 16; ++j) bits |= static_cast<std::uint32_t>(a[j] == b[j]) << j;
    return bits;
#endif
}

// Emit the maximal periodic intervals [start, end) of at least minimum
// bases, ordered by start. Each run of r equal comparisons of sequence
// with sequence + period spans r + period bases. Ambiguity and clamping
// rules belong to the consumer, not to this raw comparison.
template <class F>
inline void periodic_intervals(const char* sequence, std::int64_t n, int period, int minimum, F emit) {
    if (period < 1 || minimum <= period || n < minimum) return;
    const int need = minimum - period;
    const std::int64_t stop = n - period;
    if (stop < need) return;
    const char* other = sequence + period;
    const auto end_of = [&](std::int64_t j) {
        while (j < stop && sequence[j] == other[j]) ++j;
        return j;
    };
    std::int64_t i = 0;
    if (need <= 16 && stop >= 32) {
        std::uint32_t left = equal_bytes(sequence, other), previous = 0;
        for (; i <= stop - 32; i += 16) {
            // The high half supplies lookahead into the next block.
            const std::uint32_t pairs = left | (equal_bytes(sequence + i + 16, other + i + 16) << 16);
            std::uint32_t starts = left & ~((left << 1) | previous);
            previous = left >> 15;
            left = pairs >> 16;
            // If run marks u consecutive matches, run & (run >> v)
            // marks u + v matches for 0 < v <= u.
            std::uint32_t run = pairs;
            for (int u = 1; u < need; u *= 2) run &= run >> std::min(u, need - u);
            starts &= run;
            while (starts) {
                const auto a = i + std::countr_zero(starts);
                emit(a, end_of(a + need) + period);
                starts &= starts - 1;
            }
        }
    }
    // A run crossing into the tail has already been emitted.
    if (i && sequence[i - 1] == other[i - 1]) i = end_of(i);
    while (i < stop) {
        if (sequence[i] != other[i]) {
            ++i;
            continue;
        }
        const auto a = i;
        i = end_of(a + 1);
        if (i - a >= need) emit(a, i + period);
    }
}

}  // namespace solvus
