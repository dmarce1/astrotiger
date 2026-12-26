// Diagnostic for the periodic 64 x 64, total-degree P2 Sedov benchmark only.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <experimental/simd>
#include <limits>
#include <stdexcept>

#include "dg/dg_transforms.hpp"
#include "simd.hpp"

namespace density_test {

constexpr int width = 64;
inline bool const enabled = std::getenv("SEDOV_CONTROL") == nullptr;
inline bool const diagonals = std::getenv("SEDOV_DIAGONALS") != nullptr;
inline bool const common = enabled && diagonals && std::getenv("SEDOV_COMMON") != nullptr;
inline std::size_t zero = 0, ringResets = 0;
inline std::size_t checked = 0, limited = 0, flattened = 0;
inline double worst = 0;
inline double peak = 0, ratio = 1;

template <typename V>
constexpr int lanes() {
    if constexpr (std::experimental::is_simd_v<V>) {
        return V::size();
    } else {
        return 1;
    }
}

template <typename V>
double get(V const &v, int l) {
    if constexpr (std::experimental::is_simd_v<V>) {
        return v[l];
    } else {
        return v;
    }
}

template <typename V>
void countResets(V const &theta, std::size_t first) {
    for (int l = 0; l < lanes<V>(); ++l) {
        if (get(theta, l) == 0) {
            ++flattened;
            // Cell centers with 9/64 <= radius < 10/64, in half-cell units.
            int const k = int(first) + l;
            int const x = 2 * (k / width) + 1 - width;
            int const y = 2 * (k % width) + 1 - width;
            int const r2 = x * x + y * y;
            ringResets += 18 * 18 <= r2 && r2 < 20 * 20;
        }
    }
}

// Keep the diagnostic directional even if the numerical solution loses symmetry.
// Record just the x winner for the same diagnostic as the control runs.
template <typename V>
void observe(V const &speed, V const &rho, V const &mean) {
    if (std::experimental::any_of(speed > V(peak))) {
        for (int l = 0; l < lanes<V>(); ++l) {
            if (get(speed, l) > peak) {
                peak = get(speed, l);
                ratio = get(rho, l) / get(mean, l);
            }
        }
    }
}

// One scalar per cell for the whole density polynomial. No mean is
// overwritten, so neighboring means always belong to this very RK stage.
template <typename V>
void bound(auto &grid, std::size_t first, auto &values) {
    if (!enabled) {
        return;
    }
    auto const &mean = grid[2][0];
    auto const &nodes = values[2];
    auto const extrema = [&] {
        V lo = nodes.front(), hi = lo;
        using std::max;
        using std::min;
        for (int q = 1; q < 16; ++q) {
            lo = min(lo, nodes[q]);
            hi = max(hi, nodes[q]);
        }
        return std::array{lo, hi};
    };
    auto const [low, high] = extrema();
    std::array<double, lanes<V>()> lower, upper, scale;
    bool changed = false;
    for (int l = 0; l < lanes<V>(); ++l) {
        int const k = int(first) + l;
        int const x = k % width;
        int const row = k - x;
        int const left = (x + width - 1) % width;
        int const right = (x + 1) % width;
        int const below = (row + width * width - width) % (width * width);
        int const above = (row + width) % (width * width);
        double const avg = mean[k];
        auto [a, b] = std::minmax({avg, mean[below + x], mean[above + x], mean[row + left], mean[row + right]});
        if (diagonals) {
            auto const [lo, hi] = std::minmax({mean[below + left], mean[below + right],
                mean[above + left], mean[above + right]});
            a = std::min(a, lo);
            b = std::max(b, hi);
        }
        lower[l] = a;
        upper[l] = b;
        double theta = 1;
        if (get(low, l) < a) {
            theta = (avg - a) / (avg - get(low, l));
        }
        if (get(high, l) > b) {
            theta = std::min(theta, (b - avg) / (get(high, l) - avg));
        }
        scale[l] = theta;
        if (theta < 1) {
            ++limited;
            zero += theta == 0;
            changed = true;
        }
    }
    checked += lanes<V>();
    if (!changed) {
        return;
    }
    V const factor = [&] {
        if constexpr (std::experimental::is_simd_v<V>) {
            return V(scale.data(), std::experimental::element_aligned);
        } else {
            return scale[0];
        }
    }();
    // Use the same per-lane density factor for each selected field.
    // EOS recovery below must see the modified nodes of every field.
    for (std::size_t f = 0; f < grid.size(); ++f) {
        if (!common && f != 2) {
            continue;
        }
        auto modes = cell_simd::load<V>(grid[f], first);
        for (std::size_t m = 1; m < modes.size(); ++m) {
            modes[m] *= factor;
            cell_simd::store(grid[f][m], first, modes[m]);
        }
        values[f] = dgSynthesize<V, 2, 3, Quadrature::gaussLobatto>(modes);
    }
    auto const [lo, hi] = extrema();
    for (int l = 0; l < lanes<V>(); ++l) {
        double const miss = std::max(lower[l] - get(lo, l), get(hi, l) - upper[l]);
        worst = std::max(worst, miss / mean[first + l]);
        if (!(miss <= 64 * std::numeric_limits<double>::epsilon() * mean[first + l])) {
            throw std::runtime_error("Density outside the local mean bounds");
        }
    }
}
}    // namespace density_test
