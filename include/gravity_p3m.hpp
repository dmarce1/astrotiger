// Periodic particle split in units of the mesh spacing h.
#pragma once

#include <cmath>
#include <numbers>
#include <vector>

namespace gravity::p3m {

inline constexpr int radius = 5;    // Truncate the Gaussian complement at 5 h.
inline constexpr int refinement = 4;    // Softening radius h / 4.

// Springel (2005), equations 20-21. Each CIC transfer contributes a
// sinc^2 per axis. Deconvolve both on the exponentially damped spectrum.
inline std::vector<double> cloudFilter(int n) {
    std::vector<double> filter(n / 2 + 1);
    filter[0] = 1;
    for (int i = 1; i <= n / 2; ++i) {
        double const u = std::numbers::pi * i / n;
        double const inverse = u / std::sin(u);
        double const square = inverse * inverse;
        filter[i] = std::exp(-4 * u * u) * square * square;
    }
    return filter;
}

}    // namespace gravity::p3m
