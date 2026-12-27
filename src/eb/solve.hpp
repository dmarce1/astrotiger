// Partial-pivot solve adapted from CosmicTiger's math/matrix.hpp.
// Copyright (C) 2026 Dominic C. Marcello. Distributed under BSL-1.0.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

namespace cosmology::eb_detail {

template <std::size_t N>
using Matrix = std::array<std::array<double, N>, N>;

// Each stage consumes its matrix and a single RHS. Apply the row exchanges and
// elimination directly to the RHS, so no pivot array or second matrix is needed.
// The stiff drag and gravitational rows can differ by many orders of magnitude.
// Retain CosmicTiger's absolute pivot floors instead of a matrix-wide cutoff.
template <std::size_t N>
bool solvePivoted(Matrix<N>& a, std::array<double, N>& b, double floor) {
    for (std::size_t j = 0; j < N; ++j) {
        auto pivot = j;
        for (auto i = j + 1; i < N; ++i) {
            if (std::abs(a[i][j]) > std::abs(a[pivot][j])) {
                pivot = i;
            }
        }
        if (!std::isfinite(a[pivot][j]) || std::abs(a[pivot][j]) <= floor) {
            return false;
        }
        if (pivot != j) {
            std::swap(a[j], a[pivot]);
            std::swap(b[j], b[pivot]);
        }
        for (auto i = j + 1; i < N; ++i) {
            double const factor = a[i][j] / a[j][j];
            for (auto k = j + 1; k < N; ++k) {
                a[i][k] = std::fma(-factor, a[j][k], a[i][k]);
            }
            b[i] = std::fma(-factor, b[j], b[i]);
        }
    }
    for (auto i = N; i-- > 0;) {
        for (auto j = i + 1; j < N; ++j) {
            b[i] = std::fma(-a[i][j], b[j], b[i]);
        }
        b[i] /= a[i][i];
        if (!std::isfinite(b[i])) {
            return false;
        }
    }
    return true;
}

}    // namespace cosmology::eb_detail
