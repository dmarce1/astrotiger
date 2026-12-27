// Planar angular data for the Jiang, Stone & Davis beam and shadow tests.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "gray_scattering.hpp"
#include "m4_closure.hpp"
#include "radiation_state.hpp"

namespace problems::plane {

using M1 = std::array<double, 4>;    // E, Hx, Hy, Hz

template <class State>
State beam(double x, double y) {
    State u{1, x, y, 0};
    if constexpr (std::tuple_size_v<State> >= 9) {
        u[4] = x * x;
        u[5] = x * y;
        u[7] = y * y;
    }
    if constexpr (std::tuple_size_v<State> >= 16) {
        u[9] = x * u[4];
        u[10] = y * u[4];
        u[12] = x * u[7];
        u[14] = y * u[7];
    }
    if constexpr (std::tuple_size_v<State> == 25) {
        u[16] = x * u[9];
        u[17] = x * u[10];
        u[19] = x * u[12];
        u[21] = x * u[14];
        u[23] = y * u[14];
    }
    return u;
}

template <class State>
void add(State& u, double weight, State const& v) {
    for (std::size_t k = 0; k < u.size(); ++k) {
        u[k] += weight * v[k];
    }
}

// Each closure is inverted only once per cell, including in two dimensions.
template <class State>
std::array<State, 2> fluxes(State const& u) {
    if (u[0] == 0) {
        return {};
    }
    if constexpr (std::tuple_size_v<State> == 4) {
        RadiationState<double, 3> const a({u[1], u[2], u[3], u[0]});
        auto const x = a.flux(0);
        auto const y = a.flux(1);
        return {M1{x[3], x[0], x[1], x[2]}, M1{y[3], y[0], y[1], y[2]}};
    } else if constexpr (std::tuple_size_v<State> == 9) {
        auto const q = radiation::closeM2(u);
        return {radiation::m2Flux(u, q, 0), radiation::m2Flux(u, q, 1)};
    } else if constexpr (std::tuple_size_v<State> == 25) {
        auto const s = radiation::closeM4(u);
        return {radiation::m4Flux(u, s, 0), radiation::m4Flux(u, s, 1)};
    } else {
        auto const r = radiation::closeM3(u);
        return {radiation::m3Flux(u, r, 0), radiation::m3Flux(u, r, 1)};
    }
}

// In the absence of scattering or re-emission all numerical fluxes in the
// two-beam limit preserve the span of the two incident directions. As in
// periodic streaming, remove roundoff in that identity only after checking it.
template <class State>
void align(State& u, State const& a, State const& b, int axis) {
    if constexpr (std::tuple_size_v<State> > 4) {
        double const first = std::clamp(0.5 * (u[0] + u[axis + 1] / a[axis + 1]), 0., u[0]);
        State exact{};
        add(exact, first, a);
        add(exact, u[0] - first, b);
        for (std::size_t k = 1; k < u.size(); ++k) {
            if (!(std::abs(exact[k] - u[k]) <= 2e-12 * u[0])) {
                throw std::runtime_error("Planar moments left the two-beam subspace");
            }
            u[k] = exact[k];
        }
    }
}

// Outward flux at a y face, in fixed x,y,z coordinates. Factor the
// hemispherical M1 integral of Kanno et al. (2013), eqs. 24-29, to
// avoid cancellation when almost all photons travel into the box.
inline M1 outgoingY(M1 const& u, int sign) {
    if (u[0] == 0) {
        return {};
    }
    double const x = u[1] / u[0], y = u[2] / u[0], z = u[3] / u[0];
    double const k = 3 / (2 + std::sqrt(4 - 3 * (x * x + y * y + z * z)));
    double const bx = k * x, by = sign * k * y, bz = k * z;
    double const q = std::sqrt(std::max(by * by, 1 - bx * bx - bz * bz));
    if (q == 0) {
        return {};
    }
    double const a = 1 + by / q;
    double const weight = a * a * a / (4 * (3 + bx * bx + by * by + bz * bz));
    double const flux = weight * (3 * q - by);
    return {flux * u[0], bx * flux * u[0], sign * 2 * q * q * weight * u[0],
        bz * flux * u[0]};
}

// At the leading edge of a beam even a single unit in the last place
// of a subnormal moment can exceed the closure's normalized tolerance.
// Remove only underflowed states and return the exact lost energy density.
template <class State>
double clearUnderflow(State& u) {
    constexpr double tiny = std::numeric_limits<double>::min();
    if (u[0] >= 0 && u[0] < tiny) {
        for (double const m : u) {
            if (!(std::abs(m) <= tiny)) {
                throw std::runtime_error("Non-vacuum moment at beam underflow");
            }
        }
        double const lost = u[0];
        u = {};
        return lost;
    }
    return 0;
}

template <class State>
void scatter(State& u, double depth) {
    auto const factors = radiation::scatteringFactors(depth);
    for (std::size_t k = 1; k < u.size(); ++k) {
        u[k] *= factors.damping;
    }
    if constexpr (std::tuple_size_v<State> > 4) {
        double const scattered = factors.fraction * u[0];
        double const isotropic = scattered / 3;
        u[4] += isotropic;
        u[7] += isotropic;
        if constexpr (std::tuple_size_v<State> == 25) {
            radiation::addIsotropicFourth(u, scattered);
        }
    }
}

inline double cloud(double x, double y) {
    double const r = x * x / 0.01 + y * y / 0.0036;
    // At r >= 5 the excess 9/(1+exp(40)) is below half an ulp of
    // ambient density. Do not evaluate exp at distant 3D corners.
    if (r >= 5) {
        return 1;
    }
    double const rho = 1 + 9 / (1 + std::exp(10 * (r - 1)));
    return std::pow(rho, 5.5);    // T = 1/rho, chi = rho^2 T^(-3.5)
}

// Periodic top-hat at the foot of an upward ray. Return its cell average.
inline double aperture(double x, double dx, double center) {
    double const d = std::remainder(x - center, 1.);
    return std::max(0., std::min(d + dx / 2, .05) - std::max(d - dx / 2, -.05)) / dx;
}

}    // namespace problems::plane
