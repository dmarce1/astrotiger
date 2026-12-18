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

template <typename V, typename T>
inline V load(std::valarray<T> const& row, size_t i) {
    if constexpr (std::experimental::is_simd_v<V>) {
        return V(&row[i], std::experimental::element_aligned);
    } else {
        return row[i];
    }
}

template <typename V, typename T>
inline void store(std::valarray<T>& row, size_t i, V const& value) {
    if constexpr (std::experimental::is_simd_v<V>) {
        value.copy_to(&row[i], std::experimental::element_aligned);
    } else {
        row[i] = value;
    }
}

template <typename V, typename T, size_t count>
inline std::array<V, count> load(std::array<std::valarray<T>, count> const& rows, size_t i) {
    std::array<V, count> values;
    for (size_t row = 0; row < count; ++row) {
        values[row] = load<V>(rows[row], i);
    }
    return values;
}

template <typename V, typename T, size_t count, size_t capacity>
    requires(capacity >= count)
inline void storePrefix(
    std::array<std::valarray<T>, count>& rows, size_t i, std::array<V, capacity> const& values) {
    for (size_t row = 0; row < count; ++row) {
        store(rows[row], i, values[row]);
    }
}

template <typename V, typename T, size_t count>
inline void store(
    std::array<std::valarray<T>, count>& rows, size_t i, std::array<V, count> const& values) {
    storePrefix(rows, i, values);
}

}    // namespace cell_simd
