#pragma once

#include <array>
#include <cstddef>
#include <type_traits>
#include <valarray>

#if __has_include(<experimental/simd>)
#include <experimental/simd>

namespace dg_detail {

// Apply one generated kernel to a SIMD pack of cells, keeping parity values local.
template <size_t outputSize, typename T, size_t inputSize>
auto transformBatch(std::array<std::valarray<T>, inputSize> const& input, auto transform) {
    using Pack = std::experimental::native_simd<T>;
    constexpr auto kAlignment = std::experimental::element_aligned;
    size_t const count = input[0].size();
    std::array<std::valarray<T>, outputSize> output;
    for (auto& row : output) {
        row.resize(count);
    }
    size_t cell = 0;
    for (; cell + Pack::size() <= count; cell += Pack::size()) {
        std::array<Pack, inputSize> values;
        for (size_t i = 0; i < inputSize; ++i) {
            values[i].copy_from(&input[i][cell], kAlignment);
        }
        auto const result = transform(values);
        for (size_t i = 0; i < outputSize; ++i) {
            result[i].copy_to(&output[i][cell], kAlignment);
        }
    }
    for (; cell < count; ++cell) {
        std::array<T, inputSize> values;
        for (size_t i = 0; i < inputSize; ++i) {
            values[i] = input[i][cell];
        }
        auto const result = transform(values);
        for (size_t i = 0; i < outputSize; ++i) {
            output[i][cell] = result[i];
        }
    }
    return output;
}

}    // namespace dg_detail
#endif
