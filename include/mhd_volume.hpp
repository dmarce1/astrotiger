// Three-dimensional MHD test data on the unit computational cube.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string_view>

#include "mhd_literature.hpp"
#include "mhd_problems.hpp"

namespace mhd::volume {

using State = MHDState<double, 3>;
using Point = State::Vector;
using literature::Case;
using std::numbers::pi;
using std::numbers::sqrt2;
using std::numbers::sqrt3;

inline Point diagonal(Point const& a) {
    // Rotate the normal/tangent pair of the 2D wave to (1,1,1)/sqrt(3)
    // and (-1,1,0)/sqrt(2). Its third polarization stays right-handed.
    double const n = (a[0] + a[1]) / std::sqrt(6.);
    double const t = (a[1] - a[0]) / 2;
    double const b = a[2] / std::sqrt(6.);
    return {n - t - b, n + t - b, n + 2 * b};
}

inline State rotate(literature::State const& u) {
    auto const m = diagonal({u[0], u[1], u[2]});
    auto const b = diagonal({u[5], u[6], u[7]});
    return {m[0], m[1], m[2], u[3], u[4], b[0], b[1], b[2], 0};
}

inline Point background(Case kind) {
    if (!literature::wave(kind))
        return {};
    auto const b = literature::background(kind);
    return diagonal({b[0], b[1], 0.5});
}

inline double phase(Case kind, Point const& x, double time) {
    return 2 * pi * (x[0] + x[1] + x[2] - sqrt3 * literature::speed(kind) * time);
}

struct WaveProfile {
    State base = rotate(literature::waveBase());
    State mode;
    double attenuation, amplitude;

    WaveProfile(Case kind, double h) : mode(rotate(literature::eigenvector(kind))) {
        double const sinc = h ? std::sin(pi * h) / (pi * h) : 1.;
        attenuation = sinc * sinc * sinc;
        // Keep the same multiplication order as the analytic initial data.
        amplitude = literature::amplitude * sinc * sinc * sinc;
    }

    State mean(double cosine) const {
        auto u = base;
        double const scale = amplitude * cosine;
        for (int f = 0; f < State::kPsi; ++f)
            u[f] += scale * mode[f];
        return u;
    }
};

inline State waveMean(Case kind, Point const& x, double time, double h) {
    return WaveProfile(kind, h).mean(std::cos(phase(kind, x, time)));
}

// Orthogonal distances to a periodically wrapped cylinder along (-1,0,1).
// The transverse period in the tilted direction is L/sqrt(2).
inline literature::Point offset(Case kind, Point const& x, double time) {
    double const l = literature::length(kind);
    double const vx = kind == Case::loop ? 2. : 1.;
    return {std::remainder(l * (x[0] + x[2] - 1) - (vx + 1) * time, l) / sqrt2,
        std::remainder(l * (x[1] - .5) - time, l)};
}

inline State smoothState(Case kind, Point const& x, double time = 0) {
    if (literature::wave(kind))
        return waveMean(kind, x, time, 0.);
    auto const [a, b] = offset(kind, x, time);
    double const r2 = a * a + b * b;
    if (kind == Case::loop) {
        double const f = r2 > 0 && r2 < .09 ? .001 / std::sqrt(r2) : 0.;
        return State::fromPrimitive(1, {2, 1, 1}, 1, {-b * f / sqrt2, a * f, -b * f / sqrt2});
    }
    double const f = std::exp(.5 * (1 - r2)) / (2 * pi);
    Point const field{-b * f / sqrt2, a * f, -b * f / sqrt2};
    return State::fromPrimitive(1, {1 + field[0], 1 + field[1], 1 + field[2]},
        1 - .5 * r2 * f * f, field);
}

// Patch CT uses the antisymmetric form (Az,-Ay,Ax).
inline Point potential(Case kind, Point const& x) {
    if (literature::wave(kind)) {
        auto const u = rotate(literature::eigenvector(kind));
        double const s = literature::amplitude * std::sin(phase(kind, x, 0)) / (6 * pi);
        return {s * (u[5] - u[6]), s * (u[5] - u[7]), s * (u[6] - u[7])};
    }
    auto const [a, b] = offset(kind, x, 0);
    double const az = kind == Case::loop ? .001 * std::max(0., .3 - std::hypot(a, b)) :
        std::exp(.5 * (1 - a * a - b * b)) / (2 * pi);
    double const v = az / (sqrt2 * literature::length(kind));
    return {v, 0, -v};
}

enum class Shock { brio, ryu, ot, rotor, blast, axial, sheet };

inline Shock identify(std::string_view name) {
    if (name == "brio_wu_3d")
        return Shock::brio;
    if (name == "ryu_jones_2a_3d")
        return Shock::ryu;
    if (name == "orszag_tang_3d")
        return Shock::ot;
    if (name == "mhd_rotor_3d")
        return Shock::rotor;
    if (name == "mhd_blast_3d")
        return Shock::blast;
    if (name == "mhd_blast_axis_3d")
        return Shock::axial;
    if (name == "current_sheet_3d")
        return Shock::sheet;
    throw std::invalid_argument("Unknown 3D MHD problem");
}

inline bool tube(Shock kind) {
    return kind == Shock::brio || kind == Shock::ryu;
}

// Every initial field component is independent of its own coordinate.
// Its face average therefore also equals its volume average.
inline State shockState(Shock kind, Point const& x) {
    constexpr double b = literature::fieldUnit;
    if (tube(kind)) {
        auto const state = kind == Shock::brio ? brioWu({x[0]}) : literature::ryuJones({x[0]});
        State u;
        std::copy(state.begin(), state.end(), u.begin());
        return u;
    }
    if (kind == Shock::ot) {
        double const sx = std::sin(2 * pi * x[0]), sy = std::sin(2 * pi * x[1]);
        double const sz = std::sin(2 * pi * x[2]);
        // Scaled three-dimensional Orszag-Tang modes of Eq. (5.21)
        // in arXiv:1905.13722, with compressible benchmark normalization.
        return State::fromPrimitive(25 / (36 * pi), {-sy, sx, 0}, 5 / (12 * pi),
            {b * (-std::sin(4 * pi * x[1]) + .5 * sz), b * (sx + .5 * sz), .5 * b * (sx + sy)});
    }
    if (kind == Shock::sheet) {
        double const vx = .1 * std::sin(2 * pi * x[1]) * std::cos(2 * pi * x[2]);
        double const by = x[0] < .25 || x[0] > .75 ? b : -b;
        return State::fromPrimitive(1, {vx, 0, 0}, .05 * b * b, {0, by, 0});
    }
    double const dx = x[0] - .5, dy = x[1] - .5, dz = x[2] - .5;
    double const r = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (kind == Shock::rotor) {
        double const taper = std::clamp((.115 - r) / .015, 0., 1.);
        double const omega = 2 * taper / std::max(r, .1);
        return State::fromPrimitive(1 + 9 * taper, {-omega * dy, omega * dx, 0}, 1, {5 * b, 0, 0});
    }
    double const s = 1 / sqrt3;
    return State::fromPrimitive(1, {}, r < .1 ? 10 : .1,
        kind == Shock::blast ? Point{s, s, s} : Point{1, 0, 0});
}

}    // namespace mhd::volume
