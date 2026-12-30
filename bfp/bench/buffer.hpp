#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <new>
#include <stdexcept>
#include <vector>

namespace cpu_bench {

// Match the low 12 address bits of independent streams. A small positive
// offset of the output can make a later input load alias an earlier store.
inline constexpr std::size_t page_bytes = 4096;

template <class T>
struct page_allocator {
    using value_type = T;
    static_assert(alignof(T) <= page_bytes);

    page_allocator() = default;
    template <class U>
    page_allocator(page_allocator<U> const &) noexcept {}

    T *allocate(std::size_t n) {
        if (n > std::numeric_limits<std::size_t>::max() / sizeof(T))
            throw std::bad_array_new_length();
        return static_cast<T *>(::operator new(n * sizeof(T), std::align_val_t{page_bytes}));
    }
    void deallocate(T *p, std::size_t) noexcept {
        ::operator delete(p, std::align_val_t{page_bytes});
    }
};

template <class T, class U>
bool operator==(page_allocator<T>, page_allocator<U>) noexcept { return true; }

template <class T, class U>
bool operator!=(page_allocator<T>, page_allocator<U>) noexcept { return false; }

template <class T>
using buffer = std::vector<T, page_allocator<T>>;

// Check the actual arrays outside the timer, including in release builds.
template <class... Arrays>
void check_alignment(Arrays const &...arrays) {
    if (((arrays.empty() || reinterpret_cast<std::uintptr_t>(arrays.data()) % page_bytes != 0) || ...))
        throw std::runtime_error("benchmark requires nonempty 4 KiB aligned buffers");
}

} // namespace cpu_bench
