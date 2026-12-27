// Ideal MHD benchmarks on the unit computational mesh. User times are physical.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <string_view>

#include "mhd_state.hpp"

namespace mhd::literature {

using State = MHDState<double, 2>;
using Point = std::array<double, 2>;
using Tube = MHDState<double, 1>;

inline constexpr double pi = std::numbers::pi;
inline constexpr double root2 = std::numbers::sqrt2;
inline constexpr double amplitude = 1.e-6;
inline constexpr double fieldUnit = 0.5 * std::numbers::inv_sqrtpi;

enum class Case { vortex, fast, slow, rotor, loop, blast, alignedBlast, sheet };

inline Case identify(std::string_view name) {
    if (name == "mhd_vortex")
        return Case::vortex;
    if (name == "fast_magnetosonic")
        return Case::fast;
    if (name == "slow_magnetosonic")
        return Case::slow;
    if (name == "mhd_rotor")
        return Case::rotor;
    if (name == "field_loop")
        return Case::loop;
    if (name == "mhd_blast")
        return Case::blast;
    if (name == "mhd_blast_axis")
        return Case::alignedBlast;
    if (name == "current_sheet")
        return Case::sheet;
    throw std::invalid_argument("Unknown MHD benchmark");
}

inline bool wave(Case problem) {
    return problem == Case::fast || problem == Case::slow;
}

inline bool smooth(Case problem) {
    return wave(problem) || problem == Case::vortex;
}

inline double length(Case problem) {
    return problem == Case::vortex ? 20 : problem == Case::loop ? 2 : 1;
}

// The unit-box solver can advance from zero even when the converted
// increment is smaller than the spacing at the physical restart time.
inline double stepEndTime(double time, double dt, double target, double boxLength) {
    double const end = dt == (target - time) / boxLength ? target : time + dt * boxLength;
    if (!(end > time))
        throw std::runtime_error("Patch MHD physical time step stalled");
    return end;
}

inline double speed(Case problem) {
    return problem == Case::fast ? 2 : 0.5;
}

// The normal (1,1)/sqrt(2) and tangent (-1,1)/sqrt(2) form a right-handed frame.
inline Point rotate(double normal, double tangent) {
    return {(normal - tangent) / root2, (normal + tangent) / root2};
}

inline Point background(Case problem) {
    if (wave(problem))
        return rotate(1, root2);
    if (problem == Case::rotor)
        return {5 * fieldUnit, 0};
    if (problem == Case::blast)
        return {1 / root2, 1 / root2};
    if (problem == Case::alignedBlast)
        return {1, 0};
    return {};
}

// Gardiner & Stone (2005), Appendix A. Positive speed, in conserved variables.
// Magnetic and momentum components are rotated to the Cartesian grid.
inline State eigenvector(Case problem) {
    bool const fast = problem == Case::fast;
    auto const m = fast ? rotate(12, -4 * root2) : rotate(6, 8 * root2);
    auto const b = rotate(0, fast ? 8 * root2 : -4 * root2);
    State mode{};
    mode[0] = m[0];
    mode[1] = m[1];
    mode[2] = fast ? -2 : 4;
    mode[3] = fast ? 6 : 12;
    mode[4] = fast ? 27 : 9;
    mode[5] = b[0];
    mode[6] = b[1];
    mode[7] = fast ? 4 : -2;
    for (double& value : mode)
        value /= 6 * std::sqrt(5.);
    return mode;
}

inline State waveBase() {
    auto const b = background(Case::fast);
    return State::fromPrimitive(1, {}, 0.6, {b[0], b[1], 0.5});
}

inline double phase(Case problem, Point const& x, double time) {
    return 2 * pi * (x[0] + x[1] - root2 * speed(problem) * time);
}

inline double attenuation(double width) {
    if (width == 0)
        return 1;
    double const z = pi * width;
    double const sinc = std::sin(z) / z;
    return sinc * sinc;
}

inline State waveMean(Case problem, Point const& x, double time, double width) {
    auto u = waveBase();
    auto const mode = eigenvector(problem);
    double const w = amplitude * attenuation(width) * std::cos(phase(problem, x, time));
    for (int f = 0; f < State::kPsi; ++f)
        u[f] += w * mode[f];
    return u;
}

// Physical coordinates relative to the periodically translated center.
inline Point offset(Case problem, Point const& x, double time) {
    double const size = length(problem);
    return {std::remainder((x[0] - 0.5) * size - (problem == Case::loop ? 2 : 1) * time, size),
        std::remainder((x[1] - 0.5) * size - time, size)};
}

// Guillet et al., Eqs. (59)-(61) with eta=xi=1. Total pressure is constant.
inline State vortex(Point const& x, double time) {
    auto const [a, b] = offset(Case::vortex, x, time);
    double const r2 = a * a + b * b;
    double const f = std::exp(0.5 * (1 - r2)) / (2 * pi);
    return State::fromPrimitive(
        1, {1 - b * f, 1 + a * f, 0}, 1 - 0.5 * r2 * f * f, {-b * f, a * f, 0});
}

inline State::Vector loopField(Point const& x, double time) {
    auto const [a, b] = offset(Case::loop, x, time);
    double const r = std::hypot(a, b);
    if (r >= 0.3 || r == 0)
        return {};
    return {-1.e-3 * b / r, 1.e-3 * a / r, 0};
}

inline State initial(Case problem, Point const& x) {
    if (wave(problem))
        return waveMean(problem, x, 0, 0);
    if (problem == Case::vortex)
        return vortex(x, 0);
    if (problem == Case::loop)
        return State::fromPrimitive(1, {2, 1, 0}, 1, loopField(x, 0));
    if (problem == Case::sheet) {
        double const by = (x[0] < 0.25 || x[0] > 0.75) ? fieldUnit : -fieldUnit;
        return State::fromPrimitive(
            1, {0.1 * std::sin(2 * pi * x[1]), 0, 0}, 0.05 * by * by, {0, by, 0});
    }
    double const a = x[0] - 0.5, b = x[1] - 0.5;
    double const r = std::hypot(a, b);
    auto const field = background(problem);
    if (problem == Case::rotor) {
        double const taper = std::clamp((0.115 - r) / 0.015, 0., 1.);
        double const omega = 2 * taper / std::max(r, 0.1);
        return State::fromPrimitive(1 + 9 * taper, {-omega * b, omega * a, 0}, 1, {field[0], 0, 0});
    }
    return State::fromPrimitive(1, {}, r < 0.1 ? 10 : 0.1, {field[0], field[1], 0});
}

// The patch curl differentiates with respect to unit-box coordinates, so
// divide a physical vector potential by the physical length of the box.
inline std::array<double, 1> potential(Case problem, Point const& x) {
    if (wave(problem)) {
        auto const mode = eigenvector(problem);
        return {mode[5] * amplitude * std::sin(phase(problem, x, 0)) / (2 * pi)};
    }
    if (problem == Case::vortex) {
        auto const [a, b] = offset(problem, x, 0);
        return {std::exp(0.5 * (1 - a * a - b * b)) / (2 * pi * length(problem))};
    }
    if (problem == Case::loop) {
        auto const [a, b] = offset(problem, x, 0);
        return {1.e-3 * std::max(0., 0.3 - std::hypot(a, b)) / length(problem)};
    }
    if (problem == Case::sheet) {
        return {fieldUnit * (0.25 - std::abs(std::abs(x[0] - 0.5) - 0.25)) * (x[0] < 0.5 ? -1 : 1)};
    }
    return {};
}

// Ryu & Jones (1995), Fig. 2a. The left reservoir supplies mass, momentum,
// energy and transverse magnetic flux. The right reservoir is at rest.
inline Tube ryuJones(std::array<double, 1> const& x) {
    if (x[0] < 0.5) {
        return Tube::fromPrimitive(
            1.08, {1.2, 0.01, 0.5}, 0.95, {2 * fieldUnit, 3.6 * fieldUnit, 2 * fieldUnit});
    }
    return Tube::fromPrimitive(1, {}, 1, {2 * fieldUnit, 4 * fieldUnit, 2 * fieldUnit});
}

struct Reservoir {
    static constexpr bool physical(int) {
        return true;
    }
    static Tube state(int side) {
        return ryuJones({side < 0 ? 0. : 1.});
    }
    static void ghost(auto& edge, int, int side, double, int modes) {
        auto const u = state(side);
        for (int f = 0; f < Tube::fieldCount(); ++f) {
            for (int m = 0; m < modes; ++m) {
                edge[f][m] = m ? 0. : u[f];
            }
        }
    }
    static Tube flux(Tube const&, double ch, int side) {
        return state(side).flux(0, ch);
    }
};

// Solution of [F] = speed * [U] for the seven discontinuities of Fig. 2a.
// Order: fast, rotational, slow, contact, slow, rotational, fast. The tests
// independently check all 49 jump relations and identify the wave families.
inline constexpr std::array<double, 7> tubeSpeed{-0.9578398051857641, 0.1437284727692484,
    0.2596910625605303, 0.5753833154690522, 0.9021239815679085, 1.0274524286197264,
    2.2637875353410326};

inline std::array<Tube, 8> plateaus() {
    double const bx = 2 * fieldUnit;
    return {Reservoir::state(-1),
        Tube::fromPrimitive(1.490336998007926,
            {0.605878328844102, 0.112350738344856, 0.556861521302698}, 1.655769759778260,
            {bx, 1.438315835435968, 0.799064353019982}),
        Tube::fromPrimitive(1.490336998007926,
            {0.605878328844102, 0.221567077743880, 0.301249745407081}, 1.655769759778260,
            {bx, 1.571646442883275, 0.487015134575364}),
        Tube::fromPrimitive(1.634299500314723,
            {0.575383315469053, 0.047600605424102, 0.247341752733495}, 1.931671563070996,
            {bx, 1.412558939752978, 0.437717773774469}),
        Tube::fromPrimitive(1.473453156107264,
            {0.575383315469053, 0.047600605424102, 0.247341752733495}, 1.931671563070996,
            {bx, 1.412558939752978, 0.437717773774469}),
        Tube::fromPrimitive(1.308950705708654,
            {0.534320164669164, -0.184106873935122, 0.175541221670523}, 1.584366051799207,
            {bx, 1.610280720187338, 0.498986960583472}),
        Tube::fromPrimitive(1.308950705708654,
            {0.534320164669164, -0.094571647653943, -0.047285823826972}, 1.584366051799207,
            {bx, 1.507844019688876, 0.753922009844438}),
        Reservoir::state(1)};
}

inline Tube tubeMean(std::array<Tube, 8> const& states, double lo, double hi, double time) {
    Tube mean{};
    double left = lo;
    for (std::size_t i = 0; i < states.size(); ++i) {
        double const right =
            i == tubeSpeed.size() ? hi : std::clamp(0.5 + tubeSpeed[i] * time, lo, hi);
        if (right > left) {
            double const fraction = (right - left) / (hi - lo);
            for (int f = 0; f < Tube::kPsi; ++f)
                mean[f] += fraction * states[i][f];
        }
        if (right >= hi)
            break;
        left = right;
    }
    return mean;
}

}    // namespace mhd::literature
