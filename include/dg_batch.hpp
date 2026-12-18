#pragma once

#include <array>
#include <cstddef>
#include <valarray>

#include "simd.hpp"

namespace dg_detail {

// One SIMD lane holds one cell at every stage of the transform.
template <size_t outputSize, typename T, size_t inputSize>
auto transformBatch(std::array<std::valarray<T>, inputSize> const& input, auto transform) {
    std::array<std::valarray<T>, outputSize> output;
    if constexpr (outputSize == 0) {
        return output;
    }
    size_t const count = input[0].size();
    for (auto& row : output) {
        row.resize(count);
    }
    cell_simd::forEach<T>(count, [&]<typename Pack>(size_t cell) {
        auto const values = cell_simd::load<Pack>(input, cell);
        cell_simd::store(output, cell, transform(values));
    });
    return output;
}

}    // namespace dg_detail
