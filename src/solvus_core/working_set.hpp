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

}  // namespace solvus
