#pragma once

#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace solvus {

// A parallel phase can leave a large amount of unused space between the
// results in its worker arenas. Return whole free pages before the next phase.
inline void trim_heap_pages() noexcept {
#if defined(__GLIBC__)
    (void)::malloc_trim(0);
#endif
}

// Memory that a thread gives back is asked for again at once, and the kernel lets one thread at a time do either. Up to
// sixteen threads give back what is large, which keeps little in memory; more keep up to some tens of megabytes each
inline void hold_memory([[maybe_unused]] int threads) noexcept {
#if defined(__GLIBC__)
    (void)::mallopt(M_MMAP_THRESHOLD, threads > 16 ? 32 << 20 : 512 << 10);
    (void)::mallopt(M_TRIM_THRESHOLD, threads > 16 ? 64 << 20 : 128 << 10);
    (void)::mallopt(M_TOP_PAD, threads > 16 ? 4 << 20 : 128 << 10);
#endif
}

}  // namespace solvus
