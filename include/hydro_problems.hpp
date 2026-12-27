// Ideal-gas initial data on the unit square or cube.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <numbers>

#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"

namespace problems {

inline EulerState<double, 2> hydroState(double rho, double vx, double vy, double pressure) {
    EulerState<double, 2> state;
    state.setDensity(rho);
    state.setMomentum({rho * vx, rho * vy});
    double const thermal = pressure * state.kInverseGammaMinusOne;
    state.setTau(state.entropyTracer(thermal));
    state.setEnergy(thermal + 0.5 * rho * (vx * vx + vy * vy));
    return state;
}

inline bool sedovCenter(std::array<double, 2> const &x, int width) {
    assert(width > 0 && width % 2 == 0);
    return std::max(std::abs(x[0] - 0.5), std::abs(x[1] - 0.5)) * width < 1.0;
}

inline EulerState<double, 2> sedov(std::array<double, 2> const& x, int width) {
    auto state = hydroState(1.0, 0.0, 0.0, 1e-4);
    // The four central cells each receive one quarter of the unit explosion energy.
    if (sedovCenter(x, width)) {
        state.setEnergy(state.getEnergy() + 0.25 * width * width);
        state.setTau(state.entropyTracer(state.getEnergy()));
    }
    return state;
}

inline EulerState<double, 3> sedov3D(std::array<double, 3> const& x, int width) {
    assert(width > 0 && width % 2 == 0);
    EulerState<double, 3> state;
    state.setDensity(1);
    state.setMomentum({0, 0, 0});
    // Deposit unit energy on the eight base cells touching the center.
    double energy = 1e-4 * state.kInverseGammaMinusOne;
    if (std::ranges::all_of(x, [width](double r) { return std::abs(r - 0.5) * width < 1; })) {
        energy += 0.125 * width * width * width;
    }
    state.setEnergy(energy);
    state.setTau(state.entropyTracer(energy));
    return state;
}

inline constexpr double kNohPressure = 1e-6;

// Liska & Wendroff (2003), section 4.5, on the full square. Only the unshocked
// solution is prescribed, initially and on the four supersonic inflow faces.
inline EulerState<double, 2> noh(std::array<double, 2> const& x, double time = 0) {
    double const dx = x[0] - 0.5;
    double const dy = x[1] - 0.5;
    double const r = std::sqrt(dx * dx + dy * dy);
    if (r == 0) {
        return hydroState(1, 0, 0, kNohPressure);
    }
    return hydroState(1 + time / r, -dx / r, -dy / r, kNohPressure);
}

// Integrate rho |v_n| and (E + p) |v_n| along all four unit edges and in time.
inline std::array<double, 2> nohInflow(double start, double end) {
    double const speedIntegral = 4 * std::asinh(1.0) * (end - start);
    double const mass = speedIntegral + std::numbers::pi * (end - start) * (end + start);
    return {mass, 0.5 * mass + 2.5 * kNohPressure * speedIntegral};
}

// The cold preshock flow can develop large velocity overshoots even with
// positive density, energy and tau. Thermal energy is concave at positive
// density, so scaling toward the mean bounds all Bernstein controls together.
template <int order>
struct NohLimiter {
    template <typename Gas, typename V>
    static V limit(Gas const& mean, auto const& modes, V theta, V *momentRoom = nullptr) {
        using std::min;
        using std::experimental::where;
        auto const controls = [&](int f) { return dgLegendre2Bernstein<V, 2, order>(modes[f]); };
        std::array const points{controls(0), controls(1), controls(2), controls(3)};
        V const center = mean.energyResidual(1.0 / mean.getDensity());
        V minimum = center;
        auto const control = [&](std::size_t q) {
            Gas u;
            for (std::size_t f = 0; f < points.size(); ++f) {
                u[f] = mean[f] + theta * (points[f][q] - mean[f]);
            }
            return u;
        };
        for (std::size_t q = 0; q < points.front().size(); ++q) {
            auto const u = control(q);
            minimum = min(minimum, u.energyResidual(1.0 / u.getDensity()));
        }
        // If the mean itself needs the tracer, retain it without any slopes.
        V safe = center;
        where(center <= 0, safe) = V(1.0);
        // In the cold implosion an almost vanishing control pressure
        // leaves no room for a transverse momentum correction. Limit
        // the drop in thermal energy to a tenth of its cell-mean value.
        constexpr double thermalFraction = 0.9;
        theta *= Gas::positiveTheta(safe, minimum, thermalFraction);
        where(center <= 0, theta) = V(0.0);
        if (momentRoom) {
            // Use the final pressure-limited controls. Before scaling even
            // a resolved cold flow can have no admissible controls at all.
            for (std::size_t q = 0; q < points.front().size(); ++q) {
                auto const u = control(q);
                V const thermal = u.energyResidual(1.0 / u.getDensity());
                // In units of mean density and energy the projection can
                // change r,e by at most w, and |m| by less than 3w. With
                // |m| <= sqrt(2re), w <= min(r,e), the determinant
                // re - |m|^2/2 decreases by less than 6w(r+e).
                // Normalize first: products of two dimensional densities
                // can overflow or underflow even for constant controls.
                V const r = u.getDensity() / mean.getDensity();
                V const e = u.getEnergy() / mean.getEnergy();
                V const bound = (thermal / mean.getEnergy()) * r / (6.0 * (r + e));
                *momentRoom = min(*momentRoom, bound);
            }
            where(center <= 0, *momentRoom) = V(0.0);
        }
        return theta;
    }
};

inline constexpr double kRayleighTaylorGravity = -0.5;

// Springel (2010), section 8.8, with one wavelength across the unit square.
inline EulerState<double, 2> rayleighTaylor(
    std::array<double, 2> const& x, double amplitude = 0.0025) {
    double const rho = x[1] < 0.5 ? 1.0 : 2.0;
    double const pressure = 2.5 + kRayleighTaylorGravity * rho * (x[1] - 0.5);
    double const vy = amplitude * (1 - std::cos(2 * std::numbers::pi * x[0])) *
        (1 - std::cos(2 * std::numbers::pi * x[1]));
    return hydroState(rho, 0, vy, pressure);
}

inline auto kelvinHelmholtzProfile(std::array<double, 2> const &x, auto makeState) {
    // McNally et al. (2012), equations 1–5. Distance is negative in the dense layer.
    double const distance = std::abs(x[1] - 0.5) - 0.25;
    double const vx = std::copysign(0.5 * (1.0 - std::exp(-std::abs(distance) / 0.025)), distance);
    double const vy = 0.01 * std::sin(4.0 * std::numbers::pi * x[0]);
    return makeState(1.5 - vx, vx, vy, 2.5);
}

inline EulerState<double, 2> kelvinHelmholtz(std::array<double, 2> const& x) {
    return kelvinHelmholtzProfile(x, hydroState);
}

inline auto greshoProfile(std::array<double, 2> const &x, auto makeState) {
    // Springel (2010), equations 121–122. Use angular velocity to include the origin.
    double const dx = x[0] - 0.5;
    double const dy = x[1] - 0.5;
    double const r2 = dx * dx + dy * dy;
    if (r2 < 0.04) {
        return makeState(1.0, -5.0 * dy, 5.0 * dx, 5.0 + 12.5 * r2);
    }
    if (r2 < 0.16) {
        double const r = std::sqrt(r2);
        double const omega = 2.0 / r - 5.0;
        double const pressure = 9.0 + 12.5 * r2 - 20.0 * r + 4.0 * std::log(5.0 * r);
        return makeState(1.0, -omega * dy, omega * dx, pressure);
    }
    return makeState(1.0, 0.0, 0.0, 3.0 + 4.0 * std::numbers::ln2);
}

inline EulerState<double, 2> gresho(std::array<double, 2> const& x) {
    return greshoProfile(x, hydroState);
}

}    // namespace problems
