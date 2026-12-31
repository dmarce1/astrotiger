#pragma once

#include <array>
#include <cmath>
#include <cstddef>

#include "fo_ccz4.hpp"
#include "fo_ccz4_metric.hpp"

namespace amr::relativistic {

template <class Action>
inline void quadraticLines(Action const &action) {
    for (int s = 1; s <= 9; s *= 3) {
        for (int i = 0; i < 27; i += 3 * s) {
            for (int j = i; j < i + s; ++j) action(j, j + s, j + 2 * s);
        }
    }
}

// A positive definite tensor Bernstein net certifies the whole quadratic
// element by convexity. Failure means only that the certificate is lost.
inline bool resolvedMetric(auto const &e) {
    std::array<std::array<double, 6>, 27> b;
    for (int i = 0; i < 27; ++i) {
        for (int f = 0; f < 6; ++f) b[i][f] = e[i].geometry[f];
    }
    quadraticLines([&](int l, int m, int r) {
        for (int f = 0; f < 6; ++f) b[m][f] += 0.5 * ((b[m][f] - b[l][f]) + (b[m][f] - b[r][f]));
    });
    for (auto const &[a, bxy, c, d, f, g] : b) {
        double const det = a * (d * g - f * f) + bxy * (c * f - bxy * g) + c * (bxy * f - c * d);
        if (!(a > 0 && a * d > bxy * bxy && det > 0 && std::isfinite(det))) return false;
    }
    return true;
}

// For each line use the convex Bernstein controls ((l+m)/2, m, (m+r)/2).
// Evaluation at the Lobatto nodes preserves l+4m+r before projection.
inline bool limitMetric(auto &e) {
    if (resolvedMetric(e)) return false;
    for (auto const &u : e) (void)fo_ccz4::Metric(u.geometry);
    quadraticLines([&](int l, int m, int r) {
        for (std::size_t f = 0; f < fo_ccz4::State{}.size(); ++f) {
            double const x = e[l].geometry[f], y = e[m].geometry[f], z = e[r].geometry[f];
            e[l].geometry[f] = 0.5 * (x + y);
            e[m].geometry[f] = y + 0.125 * ((x - y) + (z - y));
            e[r].geometry[f] = 0.5 * (z + y);
        }
    });
    for (auto &u : e) fo_ccz4::project(u.geometry);
    return true;
}

} // namespace amr::relativistic
