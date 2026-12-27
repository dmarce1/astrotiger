// Finite-volume CWENO reconstruction in the modal solver's Legendre basis.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

#include "dg/dg_tables.hpp"

namespace weno {

// Even orders retain the first N modes of the next odd-order reconstruction.
template <int N>
inline constexpr int radius = N / 2;

namespace detail {

// Invert the cell averages of P_k(xi) on cells of reference width 2.
// Integral P_k dxi = (P_{k+1} - P_{k-1}) / (2k+1), k > 0.
template <typename T, int M>
constexpr auto inverseAverages(int first) {
    dg_detail::Matrix<M> averages{};
    for (int i = 0; i < M; ++i) {
        averages[i][0] = 1;
        for (int k = 1; k < M; ++k) {
            auto const primitive = [k](int x) {
                return dg_detail::legendre(k + 1, x) - dg_detail::legendre(k - 1, x);
            };
            int const center = 2 * (first + i);
            averages[i][k] = (primitive(center + 1) - primitive(center - 1)) / (4 * k + 2);
        }
    }
    auto const inverse = dg_detail::inverse(averages);
    std::array<std::array<T, M>, M - 1> rows{};
    for (int k = 1; k < M; ++k) {
        rows[k - 1] = dg_detail::narrow<T>(inverse[k]);
    }
    return rows;
}

// Jiang-Shu indicator in cell-width units. Differentiate the Legendre series
// in place, using 2 d/dxi and the mean square norm 1/(2k+1) of each mode.
template <typename T, size_t M>
T indicator(std::array<T, M> modes) {
    T beta = 0;
    for (int d = 1; d < int(M); ++d) {
        // The coefficient of P_k in derivative d occupies slot k + d.
        T sums[2]{};
        for (int k = int(M) - d - 1; k >= 0; --k) {
            T const term = (sums[k % 2] += modes[k + d]);
            modes[k + d] = T(4 * k + 2) * term;
            beta = std::fma(T(2) * term, modes[k + d], beta);
        }
    }
    return beta;
}

template <typename T>
T zWeight(T tau, T smoothness, T epsilon) {
    T const ratio = tau / (smoothness + epsilon);
    return std::fma(ratio, ratio, T(1));
}

// CWENOZ3, equations (19) and (6b) of Cravero, Semplice & Visconti,
// https://arxiv.org/abs/1811.08688. Left/right linear weights are 1/8 each.
// The smoothness of the optimal polynomial sets the central weight.
template <typename T>
std::array<T, 3> quadratic(T left, T right, T epsilon) {
    T const slope = (left + right) * T(0.5);
    T const curvature = right - left;
    T const square = sqr(curvature);
    T const beta = std::fma(T(13) / T(12), square, sqr(slope));
    T const tau = (T(5) / T(3)) * square;
    T const center = zWeight(tau, beta, epsilon);
    T const central = T(3) * center;
    T const a = central + zWeight(tau, sqr(left), epsilon);
    T const b = central + zWeight(tau, sqr(right), epsilon);
    // Round both signed products alike so mirror stencils cancel exactly.
    T const inverse = T(1) / (a + b);
    return {T(0), T(0.5) * (a * left + b * right) * inverse,
        (T(2) / T(3)) * center * curvature * inverse};
}

// Full degree 2R stencil and R+1 overlapping degree R substencils.
// P0 = (Popt - sum(d_k Pk)) / d0 with d0 = 3/4. Eliminate P0 algebraically
// from the final blend. See Cravero et al., https://arxiv.org/abs/1607.07319,
// equations (8)-(10). The constant mode is carried separately throughout.
template <typename T, int R>
auto highOrder(std::array<T, 2 * R + 1> const& v, T epsilon) {
    constexpr int width = 2 * R + 1;
    constexpr int count = R + 1;
    static constexpr auto full = inverseAverages<T, width>(-R);
    static constexpr auto parts = [] {
        std::array<decltype(inverseAverages<T, count>(0)), count> result{};
        for (int j = 0; j < count; ++j) {
            result[j] = inverseAverages<T, count>(j - R);
        }
        return result;
    }();
    auto const fit = [&]<size_t M>(std::array<std::array<T, M>, M - 1> const& rows, int start) {
        constexpr int size = int(M);
        std::array<T, size> modes{};
        for (int k = 1; k < size; ++k) {
            for (int i = 0; i < size; ++i) {
                modes[k] += rows[k - 1][i] * v[start + i];
            }
        }
        return modes;
    };
    auto result = fit(full, 0);
    T const central = indicator(result);
    std::array<std::array<T, count>, count> candidates;
    std::array<T, count> beta;
    for (int j = 0; j < count; ++j) {
        candidates[j] = fit(parts[j], j);
        beta[j] = indicator(candidates[j]);
    }
    // CWENOZ5 (eq. 20) and CWENOZ7 in Cravero, Semplice & Visconti.
    // Above seventh order use the original inverse-square CWENO weights.
    T tau = 0;
    if constexpr (R == 2) {
        tau = beta[0] + beta[2] + T(4) * beta[1] - T(6) * central;
    } else if constexpr (R == 3) {
        tau = beta[3] - beta[0] + T(3) * (beta[2] - beta[1]);
    }
    auto const weight = [&](T smoothness) {
        if constexpr (R <= 3) {
            return zWeight(tau, smoothness, epsilon);
        } else {
            return sqr(T(1) / (smoothness + epsilon));
        }
    };
    T const ref = weight(central);
    T sum = T(3 * count) * ref;
    T const factor = T(4 * count) * ref;
    for (int k = 1; k < width; ++k) {
        result[k] *= factor;
    }
    for (int j = 0; j < count; ++j) {
        T const w = weight(beta[j]);
        sum += w;
        T const delta = w - ref;
        for (int k = 1; k < count; ++k) {
            result[k] += delta * candidates[j][k];
        }
    }
    T const inverse = T(1) / sum;
    for (int k = 1; k < width; ++k) {
        result[k] *= inverse;
    }
    return result;
}

template <typename T, int N>
auto line(std::array<T, 2 * radius<N> + 1> values, T epsilon) {
    constexpr int r = radius<N>;
    std::array<T, N> result{};
    T const mean = result[0] = values[r];
    T scale = std::abs(mean);
    bool constant = true;
    for (T const value : values) {
        constant &= value == mean;
        scale = std::max(scale, std::abs(value));
    }
    if (constant) {
        return result;
    }
    // Work with dimensionless differences so squaring neither overflows at
    // large amplitudes nor erases smoothness information near vacuum.
    if (scale > std::numeric_limits<T>::max() / 2 || scale < std::numeric_limits<T>::min()) {
        T const center = mean / scale;
        for (T& x : values) {
            x = x / scale - center;
        }
    } else {
        T const inverse = T(1) / scale;
        for (T& x : values) {
            x = (x - mean) * inverse;
        }
    }
    auto const modes = [&] {
        if constexpr (r == 1) {
            return quadratic(-values[0], values[2], epsilon);
        } else {
            return highOrder<T, r>(values, epsilon);
        }
    }();
    for (int k = 1; k < N; ++k) {
        result[k] = modes[k] * scale;
    }
    return result;
}

// Reconstruct the innermost axis first. Each tangential coefficient then
// supplies a line of cell averages for the next axis. No repeated sampling
// and no tensor-sized modal intermediate for total-degree output.
template <typename T, int D, int N, Degree degree, int axis>
auto sweep(auto& sample, std::array<int, D>& offset, T epsilon) {
    constexpr int r = radius<N>;
    constexpr int width = 2 * r + 1;
    constexpr int left = D - axis;
    std::array<T, width> values;
    if constexpr (left == 1) {
        for (int i = 0; i < width; ++i) {
            offset[axis] = i - r;
            values[i] = sample(offset);
        }
        return line<T, N>(values, epsilon);
    } else {
        using Lines = dg_detail::ModeLines<left, N, degree>;
        std::array<std::array<T, Lines::count>, width> planes;
        for (int i = 0; i < width; ++i) {
            offset[axis] = i - r;
            planes[i] = sweep<T, D, N, degree, axis + 1>(sample, offset, epsilon);
        }
        std::array<T, kModeSize<left, N, degree>> result;
        for (int j = 0; j < Lines::count; ++j) {
            int const length = Lines::length(0, j);
            if (length == 1) {
                result[Lines::template index<0>(j, 0)] = planes[r][j];
                continue;
            }
            for (int i = 0; i < width; ++i) {
                values[i] = planes[i][j];
            }
            auto const modes = line<T, N>(values, epsilon);
            for (int k = 0; k < length; ++k) {
                result[Lines::template index<0>(j, k)] = modes[k];
            }
        }
        return result;
    }
}

}    // namespace detail

// sample(offset) supplies the cell average at a signed offset from the target.
// h is the dimensionless cell width, used for regularization near extrema.
// All coefficients multiply ordinary Legendre polynomials on [-1,1]^D.
template <typename T, int D, int N, Degree degree = Degree::total>
std::array<T, kModeSize<D, N, degree>> reconstruct(auto&& sample, T h = T(0)) {
    static_assert(D > 0 && N > 0);
    std::array<int, D> offset{};
    if constexpr (N == 1) {
        return {sample(offset)};
    } else {
        T const epsilon = std::max(std::numeric_limits<T>::epsilon(), sqr(h) * (N <= 3 ? T(1) : h));
        return detail::sweep<T, D, N, degree, 0>(sample, offset, epsilon);
    }
}

}    // namespace weno
