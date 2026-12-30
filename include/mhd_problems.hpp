#pragma once

#include <array>
#include <cmath>
#include <numbers>
#include <type_traits>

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

// Circularly polarized waves travel at unit speed along the box diagonal.
// The mean field is parallel to the wave vector, with v_perp = -B_perp.
template <int D>
inline constexpr std::array<double, D> alfvenBackground = [] {
    static_assert(D == 2 || D == 3);
    std::array<double, D> b{};
    b.fill(1 / (D == 2 ? std::numbers::sqrt2 : std::numbers::sqrt3));
    return b;
}();

inline MHDState<double, 2> alfvenWave(std::array<double, 2> const &x, double time = 0) {
    constexpr double s = alfvenBackground<2>[0];
    double const phase = 2 * std::numbers::pi * (x[0] + x[1] - std::numbers::sqrt2 * time);
    double const b = 0.1 * s * std::sin(phase);
    double const bz = 0.1 * std::cos(phase);
    return MHDState<double, 2>::fromPrimitive(1, {b, -b, -bz}, 0.1, {s - b, s + b, bz});
}

inline std::array<double, 1> alfvenPotential(std::array<double, 2> const &x) {
    constexpr double k = 2 * std::numbers::pi;
    return {0.1 * std::cos(k * (x[0] + x[1])) / (k * std::numbers::sqrt2)};
}

// Orthogonal transverse directions (-1,1,0)/sqrt(2) and (-1,-1,2)/sqrt(6).
inline std::array<double, 3> alfvenTransverse(std::array<double, 3> const &x, double time) {
    double const phase = 2 * std::numbers::pi * (x[0] + x[1] + x[2] - std::numbers::sqrt3 * time);
    double const a = 0.1 * std::sin(phase) / std::numbers::sqrt2;
    double const b = 0.1 * std::cos(phase) / std::sqrt(6.0);
    return {-a - b, a - b, 2 * b};
}

inline MHDState<double, 3> alfvenWave3D(std::array<double, 3> const &x, double time = 0) {
    constexpr double s = alfvenBackground<3>[0];
    auto const b = alfvenTransverse(x, time);
    return MHDState<double, 3>::fromPrimitive(
        1, {-b[0], -b[1], -b[2]}, 0.1, {s + b[0], s + b[1], s + b[2]});
}

inline std::array<double, 3> alfvenPotential(std::array<double, 3> const &x) {
    // curl B_perp = |k| B_perp. Store A^{01}, A^{02}, A^{12} = Az, -Ay, Ax.
    constexpr double k = 2 * std::numbers::pi * std::numbers::sqrt3;
    auto const b = alfvenTransverse(x, 0);
    return {b[2] / k, -b[1] / k, b[0] / k};
}

struct AlfvenError {
    double wave;
    double density;
};

// Each coordinate contributes one sinc factor to the cell average.
// All leaves in a patch have the same spacing and phase shift.
template <int D>
class AlfvenCellReference {
    double amplitude_, shift_, magnetic_ = 1, momentum_ = 1, sine_ = 0;
    bool resistive_;

public:
    AlfvenCellReference(double h, double time, double diffusivity = 0)
      : resistive_(diffusivity != 0) {
        double const angle = std::numbers::pi * h;
        double const sinc = std::sin(angle) / angle;
        double factor = sinc * sinc;
        if constexpr (D == 3)
            factor *= sinc;
        amplitude_ = 0.1 * factor;
        constexpr double speed = D == 3 ? std::numbers::sqrt3 : std::numbers::sqrt2;
        shift_ = speed * time;
        if (!resistive_)
            return;
        // The initial ideal travelling wave excites both damped modes.
        // b' = ik v - eta k^2 b, v' = ik b with b(0) = -v(0).
        constexpr double k = 2 * std::numbers::pi * speed;
        double const decay = (0.5 * k * k) * diffusivity;
        double c, s;
        if (decay <= k) {
            double const w = std::sqrt((k - decay) * (k + decay));
            double const envelope = std::exp(-decay * time);
            c = envelope * std::cos(w * time);
            s = envelope * (w == 0 ? time : std::sin(w * time) / w);
        } else {
            // Evaluate the two real exponentials without growing cosh terms.
            double const w = std::sqrt(decay - k) * std::sqrt(decay + k);
            double const slow = std::exp((-k * k / (decay + w)) * time);
            double const difference = -std::expm1(-2 * w * time);
            c = slow * (1 - 0.5 * difference);
            s = (0.5 * slow * difference) / w;
        }
        magnetic_ = c - decay * s;
        momentum_ = c + decay * s;
        sine_ = k * s;
    }

    AlfvenError operator()(MHDState<double, D> const &mean, std::array<double, D> const &x) const {
        double phase = x[0] + x[1];
        double m = mean.getMomentum(2), b = mean.getMagnetic(2);
        if constexpr (D == 3) {
            phase += x[2];
            m = (2 * m - mean.getMomentum(0) - mean.getMomentum(1)) / std::sqrt(6.0);
            b = (2 * b - mean.getMagnetic(0) - mean.getMagnetic(1)) / std::sqrt(6.0);
        }
        if (resistive_) {
            double const angle = 2 * std::numbers::pi * phase;
            double const c = amplitude_ * std::cos(angle);
            double const s = amplitude_ * sine_ * std::sin(angle);
            return {0.5 * (std::abs(m + (momentum_ * c + s)) + std::abs(b - (magnetic_ * c + s))),
                std::abs(mean.getDensity() - 1)};
        }
        double const exact = amplitude_ * std::cos(2 * std::numbers::pi * (phase - shift_));
        return {0.5 * (std::abs(m + exact) + std::abs(b - exact)), std::abs(mean.getDensity() - 1)};
    }
};

template <int D>
AlfvenError alfvenCellError(MHDState<double, D> const &mean,
    std::type_identity_t<std::array<double, D>> const &x, double h, double time) {
    return AlfvenCellReference<D>(h, time)(mean, x);
}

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

inline std::array<double, 1> orszagTangPotential(std::array<double, 2> const &x) {
    constexpr double k = 2 * std::numbers::pi;
    return {(std::cos(k * x[1]) + 0.5 * std::cos(2 * k * x[0])) / (k * std::sqrt(2 * k))};
}

}    // namespace mhd
