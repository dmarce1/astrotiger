// Separable tensor contractions. A line is the only scratch needed for a square map.
#pragma once

#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <type_traits>

#include "dg/dg_matrices.hpp"

namespace dg_detail {

template <Placement placement, typename T, size_t size, size_t capacity = size>
using BufferInput = std::conditional_t<placement == Placement::inPlace, std::array<T, capacity>&,
    std::array<T, size> const&>;

template <typename T>
using Scalar = typename ElementType<T>::type;

template <typename T, size_t N>
constexpr auto narrow(std::array<long double, N> const& values) {
    std::array<Scalar<T>, N> result{};
    for (size_t i = 0; i < N; ++i) {
        result[i] = static_cast<Scalar<T>>(values[i]);
    }
    return result;
}

template <typename T, auto const& matrix>
inline constexpr auto coefficients = [] {
    std::array<std::array<Scalar<T>, matrix[0].size()>, matrix.size()> rows{};
    for (size_t i = 0; i < matrix.size(); ++i) {
        rows[i] = narrow<T>(matrix[i]);
    }
    return rows;
}();

template <typename T, size_t N>
inline T dot(std::array<Scalar<T>, N> const& row, T const* x, int stride = 1) {
    using std::fma;
    T value = row[0] * x[0];
    for (int k = 1; k < int(N); ++k) {
        value = fma(row[k], x[k * stride], value);
    }
    return value;
}

// Copy before writing so the source and destination may share a prefix.
// Changes of extent shift whole lines, never different offsets within a stride.
template <auto const& matrix, typename T>
inline void sweep(int blocks, int stride, T const* input, T* output) {
    constexpr int rows = matrix.size();
    constexpr int cols = matrix[0].size();
    auto const& weights = coefficients<T, matrix>;
    for (int i = 0; i < blocks; ++i) {
        int const b = rows > cols ? blocks - 1 - i : i;
        for (int j = 0; j < stride; ++j) {
            std::array<T, cols> line;
            for (int k = 0; k < cols; ++k) {
                line[k] = input[(b * cols + k) * stride + j];
            }
            for (int k = 0; k < rows; ++k) {
                output[(b * rows + k) * stride + j] = dot(weights[k], line.data());
            }
        }
    }
}

template <int D, int N, auto const& matrix, typename T>
inline void axisSweep(dg::Axis axis, T const* input, T* output) {
    assert(axis >= 0 && axis < D);
    sweep<matrix>(ipow(N, int(axis)), ipow(N, D - 1 - axis), input, output);
}

// The last axis is contiguous. After the first sweep the output is the workspace.
template <int D, auto const& matrix, typename T>
inline void tensorMap(T const* input, T* output) {
    constexpr int N = matrix.size();
    static_assert(N == int(matrix[0].size()));
    if constexpr (D == 0) {
        output[0] = input[0];
    } else {
        for (int stride = 1, d = 0; d < D; ++d, stride *= N) {
            sweep<matrix>(ipow(N, D - 1) / stride, stride, input, output);
            input = output;
        }
    }
}

template <Placement placement, typename T, size_t count, typename Apply>
decltype(auto) mapBuffer(BufferInput<placement, T, count> data, Apply apply) {
    if constexpr (placement == Placement::inPlace) {
        apply(data.data(), data.data());
        return data;
    } else {
        std::array<T, count> result;
        apply(data.data(), result.data());
        return result;
    }
}

}    // namespace dg_detail
