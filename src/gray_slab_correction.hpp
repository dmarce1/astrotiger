// Guarded Newton correction for the closing moment of a gray slab.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

#include "gray_closure.hpp"
#include "gray_simd.hpp"
#include "m34_predict.hpp"

namespace radiation::gray::predict {

// LDL^T with one division per pivot. Keep the original Hankel entries
// for a separate check of the linear solve and the last derivative row.
template <std::size_t N>
bool direction(std::array<double, 2 * N> const& h, std::array<double, N>& step) {
    std::array<std::array<double, N>, N> a;
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            a[i][j] = h[i + j];
        }
    }
    for (std::size_t k = 0; k < N; ++k) {
        if (!(a[k][k] > 0)) {
            return false;
        }
        double const inv = 1 / a[k][k];
        // Traverse backwards so a[j][k] is still the unscaled column.
        for (std::size_t i = N; i-- > k + 1;) {
            double const l = a[i][k] * inv;
            for (std::size_t j = k + 1; j <= i; ++j) {
                a[i][j] = std::fma(-l, a[j][k], a[i][j]);
            }
            step[i] = std::fma(-l, step[k], step[i]);
            a[i][k] = l;
        }
        step[k] *= inv;
    }
    for (std::size_t i = N; i-- > 0;) {
        for (std::size_t j = i + 1; j < N; ++j) {
            step[i] = std::fma(-a[j][i], step[j], step[i]);
        }
    }
    return true;
}

template <typename Rule, std::size_t N>
bool corrected(std::array<double, N> const& target, double& result) {
    static_assert(Rule::nodes.size() == 64 && (N == 4 || N == 5));
    using Slab = std::array<double, N>;
    Slab a;
    if (!initial(target, a)) {
        return false;
    }
    double const odd = std::max(std::abs(target[1]), std::abs(target[3]));
    double descent = 0;
    for (std::size_t i = 1; i < N; ++i) {
        double const iso = i % 2 ? 0. : 1. / (i + 1);
        descent = std::fma(a[i], iso - target[i], descent);
    }
    double bound = 4. / 3 + kRoundoff * (7. / 3);
    for (int pass = 0; pass < 5; ++pass) {
        std::array<double, N + 1> u;
        std::array<double, 2 * N> h;
        if (!(descent >= 0) || !angular::slab<Rule>(a, u, h)) {
            return false;
        }
        Slab r;
        // A new starting point can change the final Newton iterate.
        // Reserve two extra decimal digits before returning an uncorrected
        // moment, limiting accumulation over many successive DG stages.
        bool converged = true;
        double objective = 0;
        for (std::size_t i = 0; i < N; ++i) {
            r[i] = u[i] - target[i];
            converged &= std::abs(r[i]) <= (i % 2 ? 5.e-15 * odd : 3.e-15);
            objective += a[i] * (target[i] + u[i] / 3);
        }
        if (!(objective <= bound - 1.e-4 * descent)) {
            return false;
        }
        if (converged) {
            result = u[N];
            return true;
        }
        Slab step = r;
        if (!direction(h, step)) {
            return false;
        }
        double norm = 0;
        descent = 0;
        for (std::size_t i = 0; i < N; ++i) {
            norm += std::abs(step[i]);
            descent = std::fma(step[i], r[i], descent);
        }
        // As in M2, GL64 weights and u[0] < 1.01 imply z > .15.
        // For |delta z| < .001 the angular mass Taylor remainder is
        // bounded by 20 step^T H step. Preserve relative odd accuracy.
        if (u[0] < 1.01 && norm < .001 && descent <= 1.e-14 * odd) {
            auto const product = [&](std::size_t i) {
                double sum = 0;
                for (std::size_t j = 0; j < N; ++j) {
                    sum = std::fma(step[j], h[i + j], sum);
                }
                return sum;
            };
            double curvature = 0;
            bool resolved = true;
            for (std::size_t i = 0; i < N; ++i) {
                double const change = product(i);
                curvature = std::fma(step[i], change, curvature);
                resolved &= std::abs(change - r[i]) <= (i % 2 ? 1.e-14 * odd : 1.e-14);
            }
            if (resolved && curvature >= 0 && curvature <= 1.5 * descent &&
                20 * curvature <= 1.e-13 * odd) {
                result = u[N] - product(N);
                return true;
            }
        }
        // Try another full step. Any rejected step or exhausted pass
        // budget returns to the original damped solve from isotropy.
        double scale = std::abs(objective);
        for (std::size_t i = 0; i < N; ++i) {
            scale += std::abs(a[i] * target[i]);
            a[i] += step[i];
        }
        bound = objective + kRoundoff * scale;
    }
    return false;
}

}    // namespace radiation::gray::predict
