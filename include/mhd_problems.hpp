#pragma once

#include <array>
#include <cmath>
#include <numbers>

#include "mhd_state.hpp"

namespace mhd {

inline MHDState<double, 1> brioWu(std::array<double, 1> const &x) {
    bool const left = x[0] < 0.5;
    return MHDState<double, 1>::fromPrimitive(
        left ? 1 : 0.125, {}, left ? 1 : 0.1, {0.75, left ? 1.0 : -1.0, 0});
}

// Constant extrapolation. The limiter already copied the adjacent interior
// cell. Its zero one-sided difference flattens the boundary slope.
struct Outflow {
    static constexpr bool physical(int) {
        return true;
    }
    static void ghost(auto &, int, int, double, int) {}
    static auto flux(MHDState<double, 1> const &inside, double ch) {
        return inside.flux(0, ch);
    }
};

// A circularly polarized wave traveling along (1,1,0)/sqrt(2) at unit speed.
// The mean field is parallel to the wave vector, with v_perp = -B_perp.
inline MHDState<double, 2> alfvenWave(std::array<double, 2> const &x, double time = 0) {
    constexpr double s = 1 / std::numbers::sqrt2;
    double const phase = 2 * std::numbers::pi * (x[0] + x[1] - std::numbers::sqrt2 * time);
    double const b = 0.1 * s * std::sin(phase);
    double const bz = 0.1 * std::cos(phase);
    return MHDState<double, 2>::fromPrimitive(1, {b, -b, -bz}, 0.1, {s - b, s + b, bz});
}

struct AlfvenError {
    double wave;
    double density;
};

template <int n>
AlfvenError alfvenError(auto const &state, double time) {
    // Exact cell averages of the transverse, out-of-plane components.
    double const h = std::numbers::pi / n;
    double const sinc = std::sin(h) / h;
    double error = 0, density = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            auto const exact = alfvenWave({(i + 0.5) / n, (j + 0.5) / n}, time);
            density += std::abs(state.getDensity()[0][i * n + j] - 1);
            for (int f : {2, 7}) {
                error += std::abs(state[f][0][i * n + j] - sinc * sinc * exact[f]);
            }
        }
    }
    return {error / (2 * n * n), density / (n * n)};
}

inline MHDState<double, 2> orszagTang(std::array<double, 2> const &x) {
    constexpr double pi = std::numbers::pi;
    double const vx = -std::sin(2 * pi * x[1]);
    double const vy = std::sin(2 * pi * x[0]);
    double const b = 1 / std::sqrt(4 * pi);
    return MHDState<double, 2>::fromPrimitive(
        25 / (36 * pi), {vx, vy, 0}, 5 / (12 * pi), {b * vx, b * std::sin(4 * pi * x[0]), 0});
}

}    // namespace mhd
