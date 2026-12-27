// Del Zanna et al., A&A 473 (2007), Sec. 4.1, Eqs. (82)–(85).
#pragma once

#include <cmath>
#include <numbers>
#include <stdexcept>

#include "grmhd.hpp"

namespace grmhd {

// One right-moving circularly polarized Alfvén wave in Minkowski spacetime.
// rho = p = B_x = eta = 1. Use the smaller root of v_A^4 - a v_A^2 + 1 = 0,
// where a = rho h + 2 includes the inertia of the transverse field.
inline Primitive alfvenWave(double x, double time, double gamma) {
    if (!(gamma > 1 && gamma <= 2)) {
        throw std::invalid_argument("Alfvén wave requires 1 < gamma <= 2");
    }
    double const a = 3 + gamma / (gamma - 1);
    double const speed = std::sqrt(2 / (a + std::sqrt(a * a - 4)));
    double const phase = 2 * std::numbers::pi * (x - speed * time);
    double const by = std::cos(phase), bz = std::sin(phase);
    return {1, {0, -speed * by, -speed * bz}, 1, {1, by, bz}, 0};
}

} // namespace grmhd
