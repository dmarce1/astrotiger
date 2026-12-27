// Single-process allocation meter. Count allocator size classes without
// keeping a hash table or adding a header to every measured allocation.
#include <atomic>
#include <cstddef>
#include <cstdlib>
#include <new>

#include <malloc.h>

namespace {
std::atomic<std::ptrdiff_t> live{0}, peak{0};
std::ptrdiff_t base;

void *allocate(std::size_t n, std::size_t align = 0) {
    if (!n) n = 1;
    void *ptr = nullptr;
    if (align) {
        if (posix_memalign(&ptr, align, n)) throw std::bad_alloc();
    } else {
        ptr = std::malloc(n);
        if (!ptr) throw std::bad_alloc();
    }
    auto const bytes = std::ptrdiff_t(malloc_usable_size(ptr));
    auto const now = live.fetch_add(bytes, std::memory_order_relaxed) + bytes;
    auto old = peak.load(std::memory_order_relaxed);
    while (old < now && !peak.compare_exchange_weak(old, now, std::memory_order_relaxed)) {}
    return ptr;
}
void release(void *p) noexcept {
    if (!p) return;
    live.fetch_sub(malloc_usable_size(p), std::memory_order_relaxed);
    std::free(p);
}
} // namespace

void startMeter() { base = live.load(); peak = base; }
std::ptrdiff_t peakBytes() { return peak.load() - base; }
void *operator new(std::size_t n) { return allocate(n); }
void *operator new[](std::size_t n) { return allocate(n); }
void *operator new(std::size_t n, std::align_val_t a) { return allocate(n, std::size_t(a)); }
void *operator new[](std::size_t n, std::align_val_t a) { return allocate(n, std::size_t(a)); }
void operator delete(void *p) noexcept { release(p); }
void operator delete[](void *p) noexcept { release(p); }
void operator delete(void *p, std::size_t) noexcept { release(p); }
void operator delete[](void *p, std::size_t) noexcept { release(p); }
void operator delete(void *p, std::align_val_t) noexcept { release(p); }
void operator delete[](void *p, std::align_val_t) noexcept { release(p); }
void operator delete(void *p, std::size_t, std::align_val_t) noexcept { release(p); }
void operator delete[](void *p, std::size_t, std::align_val_t) noexcept { release(p); }
