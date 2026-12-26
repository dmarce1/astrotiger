#pragma once

#include <array>
#include <bit>
#include <cstddef>
#include <experimental/simd>
#include <type_traits>
#include <valarray>

namespace cell_simd {

// Use the widest whole packs that fit a short, fixed-size row. Only the
// widths needed for this extent are instantiated (e.g. 8 + 1 for M2).
template <typename T, size_t count, typename F>
inline void forEachPack(F&& body) {
    using Native = std::experimental::native_simd<T>;
    constexpr auto visit = []<size_t offset, typename Self>(Self const& self, auto& f) {
        if constexpr (offset < count) {
            constexpr size_t remaining = count - offset;
            constexpr size_t width = remaining >= Native::size() ?
                Native::size() : std::bit_floor(remaining);
            using V = std::conditional_t<width == 1, T,
                std::experimental::resize_simd_t<width, Native>>;
            constexpr size_t end = offset + remaining / width * width;
            for (size_t i = offset; i < end; i += width) {
                f.template operator()<V>(i);
            }
            self.template operator()<end>(self, f);
        }
    };
    visit.template operator()<0>(visit, body);
}

template <typename V, typename T>
inline V load(T const* ptr) {
    if constexpr (std::experimental::is_simd_v<V>) {
        return V(ptr, std::experimental::element_aligned);
    } else {
        return *ptr;
    }
}

template <typename V, typename T>
inline void store(T* ptr, V const& value) {
    if constexpr (std::experimental::is_simd_v<V>) {
        value.copy_to(ptr, std::experimental::element_aligned);
    } else {
        *ptr = value;
    }
}

template <typename V, typename T>
inline V load(std::valarray<T> const& row, size_t i) {
    return load<V>(&row[i]);
}

template <typename V, typename T>
inline void store(std::valarray<T>& row, size_t i, V const& value) {
    store(&row[i], value);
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
