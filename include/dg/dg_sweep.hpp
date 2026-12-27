// Separable tensor contractions. A line is the only scratch needed for a square map.
#pragma once

#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <type_traits>

#if defined(__AVX512F__)
#include <immintrin.h>
#endif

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

// GCC 13 can split a native 512-bit SIMD fma into four 128-bit operations.
template <typename T>
inline T multiplyAdd(Scalar<T> a, T const& x, T const& y) {
#if defined(__AVX512F__)
    if constexpr (std::is_same_v<T, std::experimental::native_simd<double>> && sizeof(T) == 64) {
        return std::bit_cast<T>(_mm512_fmadd_pd(
            _mm512_set1_pd(a), std::bit_cast<__m512d>(x), std::bit_cast<__m512d>(y)));
    } else if constexpr (std::is_same_v<T, std::experimental::native_simd<float>> &&
        sizeof(T) == 64) {
        return std::bit_cast<T>(
            _mm512_fmadd_ps(_mm512_set1_ps(a), std::bit_cast<__m512>(x), std::bit_cast<__m512>(y)));
    }
#endif
    using std::fma;
    return fma(a, x, y);
}

template <bool zeroSum = false, typename T, size_t N>
[[gnu::always_inline]] inline T dot(
    std::array<Scalar<T>, N> const& row, T const* x, int stride = 1) {
    // Strong derivative rows sum to zero. Subtract a common value to make
    // the derivative of a constant exactly zero, including in the sensor.
    T value = zeroSum ? T(0) : row[0] * x[0];
    for (int k = 1; k < int(N); ++k) {
        T const sample = zeroSum ? x[k * stride] - x[0] : x[k * stride];
        value = multiplyAdd(row[k], sample, value);
    }
    return value;
}

// Test the line once for all derivative rows. Each difference is bounded
// by twice the largest sample, so a power of two covering twice the row
// norm bounds every partial sum, including those that cancel later.
template <auto const& matrix, typename T, typename Emit>
inline void strongLine(T const* x, int stride, Emit emit) {
    constexpr int n = matrix.size();
    auto const& rows = coefficients<T, matrix>;
    if constexpr (n > 1) {
        using S = Scalar<T>;
        using std::abs;
        using std::experimental::where;
        constexpr S scale = [] {
            S factor = 2;
            for (auto const& row : coefficients<T, matrix>) {
                long double bound = 0;
                for (int k = 1; k < n; ++k) {
                    bound += 2.L * std::abs(row[k]);
                }
                while (factor <= bound) {
                    factor *= 2;
                }
            }
            return factor;
        }();
        constexpr S limit = std::numeric_limits<S>::max() / scale;
        auto large = abs(x[0]) > limit;
        for (int i = 1; i < n; ++i) {
            large = large || abs(x[i * stride]) > limit;
        }
        if (std::experimental::any_of(large)) [[unlikely]] {
            // Leave small values in neighboring SIMD lanes untouched.
            std::array<T, n> scaled;
            for (int i = 0; i < n; ++i) {
                scaled[i] = x[i * stride];
                where(large, scaled[i]) *= S(1) / scale;
            }
            for (int i = 0; i < n; ++i) {
                T value = dot<true>(rows[i], scaled.data());
                where(large, value) *= scale;
                emit(i, value);
            }
            return;
        }
    }
    for (int i = 0; i < n; ++i) {
        emit(i, dot<true>(rows[i], x, stride));
    }
}

// Copy before writing so the source and destination may share a prefix.
// Changes of extent shift whole lines, never different offsets within a stride.
template <auto const& matrix, bool zeroSum = false, typename T>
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
            if constexpr (zeroSum) {
                strongLine<matrix>(line.data(), 1,
                    [&](int k, T value) { output[(b * rows + k) * stride + j] = value; });
            } else {
                for (int k = 0; k < rows; ++k) {
                    output[(b * rows + k) * stride + j] = dot(weights[k], line.data());
                }
            }
        }
    }
}

template <int D, int N, auto const& matrix, bool zeroSum = false, typename T>
inline void axisSweep(dg::Axis axis, T const* input, T* output) {
    assert(axis >= 0 && axis < D);
    int const stride = N == 1 ? 1 : ipow(N, D - 1 - axis);
    sweep<matrix, zeroSum>(ipow(N, D - 1) / stride, stride, input, output);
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
