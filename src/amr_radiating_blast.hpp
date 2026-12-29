// Native Ensman driver geometry and Octo-Tiger blast initialization.
// The Gaussian heat is part of ensman::initial, never a continuing source.
#pragma once

#include <cmath>
#include <numbers>

#include "benchmark_slab.hpp"

namespace problems::radial_blast {

// Preserve the tail luminosity with the same angular margin for the
// finite polar quadrature used by the uniform and mixed M2/M3 paths.
inline void margin(slab::Cell& cell) {
    if (cell.u.h > 0.99 * cell.u.e) {
        cell.u.e = cell.u.h / 0.99;
        cell.u.p = cell.u.m1().flux(0)[0];
    }
}

inline double shell(double i) {
    return i * (i + 1) + 1.0 / 3;
}

inline double volume(int i, double dr) {
    return 4 * std::numbers::pi * dr * dr * dr * shell(i);
}

inline double surface(double r) {
    return 4 * std::numbers::pi * r * r;
}

// Shell-integrated geometric terms as in the uniform driver. The
// pressure term cancels the area difference for a stationary gas.
// See Mignone (2014) section 4.2 and Pons et al. (2000) equations 4-5.
template <int N>
void advance(slab::Cell& cell, slab::Face const& left, slab::Face const& right, double r,
    double i, double courant, double ratio) {
    double const a = i * i, b = (i + 1) * (i + 1);
    double const weight = courant / shell(i);
    double const w = weight / ratio;
    auto& u = cell.u;
    double const transverse = (u.e - u.p) / 2;
    double const angular = u.h - u.q;
    if constexpr (N == 3)
        u.q += w * (a * left.rad.q - b * right.rad.q + 1.5 * (b - a) * (u.p - r));
    u.e += w * (a * left.rad.e - b * right.rad.e);
    u.h += w * (a * left.rad.h - b * right.rad.h + (b - a) * transverse);
    if constexpr (N >= 2)
        u.p += w * (a * left.rad.p - b * right.rad.p + (b - a) * angular);
    auto& g = cell.gas;
    double const pressure = g.getPressure();
    for (int k = 0; k < slab::Gas::kFields; ++k)
        g[k] += weight * (a * left.gas[k] - b * right.gas[k]);
    g[0] += weight * (b - a) * pressure;
}

}    // namespace problems::radial_blast
