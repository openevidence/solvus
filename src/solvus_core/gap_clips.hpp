#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
#include <immintrin.h>
#endif

namespace solvus::gap::clips {

struct Fit {
    float gain = -1e9f;
    int diagonal = 0, own = 0, end = 0;
};
struct Best {
    Fit best, second;
    void operator()(Fit here) {
        if (here.gain > best.gain) std::swap(here, best);
        if (here.gain > second.gain) second = here;
    }
};

// At each offset, score a free start, the whole prefix, or a prefix
// beginning after exactly the insertion. Each has two possible ends:
// the best attained prefix (charged for another cut) and the last base.
struct Range {
    int n, longest, beside;
    float shift, after, other;
    Range(int size, int span, int flank)
        : n(size), longest(span), beside(flank), shift(static_cast<float>(std::log(3. * 2 * span))),
          after(static_cast<float>(std::log(static_cast<double>(size)))), other(static_cast<float>(std::log(1000.))) {}

    template<class Base>
    Fit single(const std::vector<Base>& s, const int8_t* ref, int width, int at, bool behind, int off) const {
        Fit here;
        const auto take = [&](float sum, int own, int end) {
            const int moved = own + off;
            if (std::abs(moved) > longest || end - own < beside) return;
            const float price = !off && !own ? 0 : !moved ? std::log(3.f) + after : own ? shift + after : shift;
            sum -= price + (end < n ? other : 0);
            if (sum > here.gain) here = {sum, off, own, end};
        };
        const int g0 = behind ? at + off : at - 1 - off, way = behind ? 1 : -1;
        const int enter = std::max(0, behind ? -g0 : g0 - width + 1);
        const int stop = std::min(n, behind ? width - g0 : g0 + 1);
        float free = 0, whole = 0, back = 0, best_free = 0, best_whole = 0, best_back = 0;
        int from = 0, start = 0, end_free = 0, end_whole = 0, end_back = 0;
        for (int j = enter; j < stop; ++j) {
            const int c = ref[g0 + way * j];
            const Base& x = s[static_cast<size_t>(j)];
            const float gain = c >= 0 ? x.odds[x.base == c] : 0;
            if (free <= 0) free = 0, from = j;
            free += gain;
            whole += gain;
            if (free > best_free) best_free = free, start = from, end_free = j + 1;
            if (whole > best_whole) best_whole = whole, end_whole = j + 1;
            if (off < 0 && j >= -off) {
                back += gain;
                if (back > best_back) best_back = back, end_back = j + 1;
            }
        }
        if (stop > enter) {
            take(best_free, start, end_free);
            take(free, from, stop);
        }
        if (!enter && stop > 0) {
            take(best_whole, 0, end_whole);
            take(whole, 0, stop);
        }
        if (off < 0 && enter <= -off && stop > -off) {
            take(best_back, -off, end_back);
            take(back, -off, stop);
        }
        return here;
    }

#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
    static bool available() {
        static const bool ok = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("ssse3");
        return ok;
    }
    static constexpr int lanes = 16;
    // Across columns the *diagonal* varies, not the query index. No horizontal sums.
    struct Packet {
        __m512 gain;
        __m512i start, stop, off;
        __attribute__((target("avx512f"))) void take(const Range& r, __mmask16 valid, __m512 sum, __m512i own, __m512i end) {
            const __m512i zero = _mm512_setzero_si512(), moved = _mm512_add_epi32(own, off);
            valid &= _mm512_cmpge_epi32_mask(_mm512_sub_epi32(end, own), _mm512_set1_epi32(r.beside));
            valid &= _mm512_cmple_epi32_mask(moved, _mm512_set1_epi32(r.longest));
            valid &= _mm512_cmpge_epi32_mask(moved, _mm512_set1_epi32(-r.longest));
            const auto head = _mm512_cmpeq_epi32_mask(own, zero);
            __m512 price = _mm512_mask_blend_ps(head, _mm512_set1_ps(r.shift + r.after), _mm512_set1_ps(r.shift));
            price = _mm512_mask_mov_ps(price, _mm512_cmpeq_epi32_mask(moved, zero), _mm512_set1_ps(std::log(3.f) + r.after));
            price = _mm512_mask_mov_ps(price, head & _mm512_cmpeq_epi32_mask(off, zero), _mm512_setzero_ps());
            const auto extra = _mm512_cmplt_epi32_mask(end, _mm512_set1_epi32(r.n));
            const __m512 cost = _mm512_mask_add_ps(price, extra, price, _mm512_set1_ps(r.other));
            sum = _mm512_sub_ps(sum, cost);
            valid &= _mm512_cmp_ps_mask(sum, gain, _CMP_GT_OQ);
            gain = _mm512_mask_mov_ps(gain, valid, sum);
            start = _mm512_mask_mov_epi32(start, valid, own);
            stop = _mm512_mask_mov_epi32(stop, valid, end);
        }
    };

    template<class Base>
    __attribute__((target("avx512f,ssse3"))) void packet(const Base* s, const int8_t* ref, int at, bool behind,
                                                        int first, Fit* results) const {
        const __m512i z = _mm512_setzero_si512();
        const __m512i lanes_at = _mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
        Packet trial{_mm512_set1_ps(Fit{}.gain), z, z, _mm512_add_epi32(_mm512_set1_epi32(first), lanes_at)};
        const __m512i minus = _mm512_sub_epi32(z, trial.off), last = _mm512_set1_epi32(n);
        const __mmask16 later = _mm512_cmpgt_epi32_mask(minus, z) & _mm512_cmplt_epi32_mask(minus, last);
        const __m512 nil = _mm512_setzero_ps();
        __m512 free = nil, whole = nil, back = nil, best_free = nil, best_whole = nil, best_back = nil;
        __m512i from = z, start = z, end_free = z, end_whole = z, end_back = z;
        for (int j = 0; j < n; ++j) {
            const int lo = behind ? at + first + j : at - lanes - first - j;
            __m128i span = _mm_loadu_si128(reinterpret_cast<const __m128i*>(ref + lo));
            if (!behind) span = _mm_shuffle_epi8(span, _mm_setr_epi8(15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0));
            const __m512i c = _mm512_maskz_cvtepi8_epi32(65535, span);
            const auto same = _mm512_cmpeq_epi32_mask(c, _mm512_set1_epi32(s[j].base));
            const __m512 value = _mm512_mask_blend_ps(same, _mm512_set1_ps(s[j].odds[0]), _mm512_set1_ps(s[j].odds[1]));
            const __m512 gain = _mm512_maskz_mov_ps(_mm512_cmpge_epi32_mask(c, z), value);
            const __m512i here = _mm512_set1_epi32(j), next = _mm512_set1_epi32(j + 1);
            const auto reset = _mm512_cmp_ps_mask(free, nil, _CMP_LE_OQ);
            from = _mm512_mask_mov_epi32(from, reset, here);
            free = _mm512_add_ps(_mm512_mask_mov_ps(free, reset, nil), gain);
            whole = _mm512_add_ps(whole, gain);
            const auto f = _mm512_cmp_ps_mask(free, best_free, _CMP_GT_OQ);
            const auto w = _mm512_cmp_ps_mask(whole, best_whole, _CMP_GT_OQ);
            best_free = _mm512_mask_mov_ps(best_free, f, free);
            best_whole = _mm512_mask_mov_ps(best_whole, w, whole);
            start = _mm512_mask_mov_epi32(start, f, from);
            end_free = _mm512_mask_mov_epi32(end_free, f, next);
            end_whole = _mm512_mask_mov_epi32(end_whole, w, next);
            if (later) {
                back = _mm512_mask_add_ps(back, later & _mm512_cmpge_epi32_mask(here, minus), back, gain);
                const auto b = _mm512_cmp_ps_mask(back, best_back, _CMP_GT_OQ);
                best_back = _mm512_mask_mov_ps(best_back, b, back);
                end_back = _mm512_mask_mov_epi32(end_back, b, next);
            }
        }
        trial.take(*this, 65535, best_free, start, end_free);
        trial.take(*this, 65535, free, from, last);
        trial.take(*this, 65535, best_whole, z, end_whole);
        trial.take(*this, 65535, whole, z, last);
        if (later) {
            trial.take(*this, later, best_back, minus, end_back);
            trial.take(*this, later, back, minus, last);
        }
        float gain[lanes];
        int a[lanes], b[lanes];
        _mm512_storeu_ps(gain, trial.gain);
        _mm512_storeu_si512(a, trial.start);
        _mm512_storeu_si512(b, trial.stop);
        for (int i = 0; i < lanes; ++i) results[i] = {gain[i], gain[i] > Fit{}.gain ? first + i : 0, a[i], b[i]};
    }
#endif

    template<class Base, class Accept>
    void visit(const std::vector<Base>& s, const int8_t* ref, int width, int at, bool behind, Accept& accept) const {
        int off = -std::max(longest, n - beside);
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
        if (available()) {
            // In the oriented reference both directions now start at origin + offset.
            const int origin = behind ? at : width - at;
            const int last = std::min(longest, width - n - origin);
            const int start = std::min(longest + 1, -origin);
            while (off < start) {
                accept(single(s, ref, width, at, behind, off));
                ++off;
            }
            for (; off + lanes - 1 <= last; off += lanes) {
                Fit here[lanes];
                packet(s.data(), ref, at, behind, off, here);
                for (const Fit& x : here) accept(x);
            }
        }
#endif
        for (; off <= longest; ++off) accept(single(s, ref, width, at, behind, off));
    }
};

}  // namespace solvus::gap::clips
