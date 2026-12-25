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
void countResets(V const &theta) {
    for (int l = 0; l < lanes<V>(); ++l) {
        flattened += get(theta, l) == 0;
    }
}

// The two directions have symmetry-related maxima in this problem.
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
void bound(auto &density, std::size_t first, std::array<V, 16> &nodes) {
    if (!enabled) {
        return;
    }
    auto const &mean = density[0];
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
    auto modes = cell_simd::load<V>(density, first);
    for (std::size_t m = 1; m < modes.size(); ++m) {
        modes[m] *= factor;
        cell_simd::store(density[m], first, modes[m]);
    }
    // Check the re-synthesized polynomial that actually enters EOS recovery.
    nodes = dgSynthesize<V, 2, 3, Quadrature::gaussLobatto>(modes);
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
