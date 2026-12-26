// Diagnostic for the periodic 64 x 64, total-degree P2 Sedov benchmark only.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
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
inline bool const smooth = enabled && diagonals && std::getenv("SEDOV_SMOOTH") != nullptr;
inline bool const common = enabled && diagonals && !smooth && std::getenv("SEDOV_COMMON") != nullptr;
inline double const transition = [] {
    char const *value = std::getenv("SEDOV_EPSILON");
    if (!smooth || !value) {
        return 0.01;
    }
    char *end = nullptr;
    double const epsilon = std::strtod(value, &end);
    if (*end != '\0' || !std::isfinite(epsilon) || epsilon <= 0) {
        std::fprintf(stderr, "SEDOV_EPSILON must be finite and positive\n");
        std::exit(EXIT_FAILURE);
    }
    return epsilon;
}();
inline std::size_t coupledZero = 0, retained = 0;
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

// Use the post-minmod, pre-bound variation within this cell. When it is
// small, the deviation of the momentum and energy factor from 1 is quadratic.
inline double coupledFactor(double theta, double amplitude, double avg) {
    if (theta == 1) {
        return 1;
    }
    double const reference = transition * avg;
    double const r2 = reference * reference;
    double const a2 = amplitude * amplitude;
    return (r2 + theta * a2) / (r2 + a2);
}

// Absolute errors in density means. These means are unchanged throughout
// this limiter visit, including the subsequent EOS check.
inline void recordSymmetry(auto const &mean) {
    double swap = 0, mirrorX = 0, mirrorY = 0;
    for (int i = 0; i < width; ++i) {
        for (int j = 0; j < width; ++j) {
            double const rho = mean[i * width + j];
            swap = std::max(swap, std::abs(rho - mean[j * width + i]));
            mirrorX = std::max(mirrorX, std::abs(rho - mean[(width - 1 - i) * width + j]));
            mirrorY = std::max(mirrorY, std::abs(rho - mean[i * width + width - 1 - j]));
        }
    }
    std::printf("symmetry,%zu,%.17g,%.17g,%.17g\n", checked / (width * width), swap, mirrorX, mirrorY);
}

// One scalar per cell for the whole density polynomial. No mean is
// overwritten, so neighboring means always belong to this very RK stage.
template <typename V>
void bound(auto &grid, std::size_t first, auto &values) {
    if (!enabled) {
        return;
    }
    auto const &mean = grid[2][0];
    if (smooth && first == 0) {
        recordSymmetry(mean);
    }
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
    std::array<double, lanes<V>()> lower, upper, scale, coupled;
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
        if (smooth) {
            double const amplitude = std::max(avg - get(low, l), get(high, l) - avg);
            coupled[l] = coupledFactor(theta, amplitude, avg);
            coupledZero += coupled[l] == 0;
            retained += theta == 0 && coupled[l] == 1;
        }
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
    auto const pack = [](auto const &factors) -> V {
        if constexpr (std::experimental::is_simd_v<V>) {
            return V(factors.data(), std::experimental::element_aligned);
        } else {
            return factors[0];
        }
    };
    V const densityFactor = pack(scale);
    V const otherFactor = smooth ? pack(coupled) : densityFactor;
    // EOS recovery below must see the modified nodes of every field.
    for (std::size_t f = 0; f < grid.size(); ++f) {
        if (!common && !smooth && f != 2) {
            continue;
        }
        V const factor = f == 2 ? densityFactor : otherFactor;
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
