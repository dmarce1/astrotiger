#pragma once

#include <array>
#include <cstddef>
#include <experimental/simd>
#include <valarray>

namespace cell_simd {

template <typename T>
inline constexpr bool isStorage = false;

template <typename T>
inline constexpr bool isStorage<std::valarray<T>> = true;

// A lane always represents one cell (or one face). Never read beyond a row:
// the scalar ABI runs the same calculation for leftover cells without padding.
template <typename T>
inline void forEach(size_t count, auto&& kernel) {
    using Pack = std::experimental::native_simd<T>;
    using Tail = std::experimental::simd<T, std::experimental::simd_abi::scalar>;
    size_t const full = count - count % Pack::size();
    size_t i = 0;
    for (; i < full; i += Pack::size()) {
        kernel.template operator()<Pack>(i);
    }
    for (; i < count; ++i) {
        kernel.template operator()<Tail>(i);
    }
}

template <typename V, typename T>
inline V load(std::valarray<T> const& row, size_t i) {
    return V(&row[i], std::experimental::element_aligned);
}

template <typename V, typename T>
inline void store(std::valarray<T>& row, size_t i, V const& value) {
    value.copy_to(&row[i], std::experimental::element_aligned);
}

template <typename V, typename T, size_t count>
inline std::array<V, count> load(std::array<std::valarray<T>, count> const& rows, size_t i) {
    std::array<V, count> values;
    for (size_t row = 0; row < count; ++row) {
        values[row] = load<V>(rows[row], i);
    }
    return values;
}

template <typename V, typename T, size_t count>
inline void store(
    std::array<std::valarray<T>, count>& rows, size_t i, std::array<V, count> const& values) {
    for (size_t row = 0; row < count; ++row) {
        store(rows[row], i, values[row]);
    }
}

}    // namespace cell_simd
