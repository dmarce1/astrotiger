#pragma once

#include <array>
#include <cmath>
#include <cstddef>

#include "grmhd.hpp"
#include "valencia.hpp"

namespace valencia::detail {

inline bool wideFlux(auto const &gas, auto const &u, double shift, int d) {
    if (gas.energy >= fluxLimit || gas.lapse >= fluxLimit || gas.volume >= fluxLimit
        || std::abs(shift) >= fluxLimit || largeFields(u)) {
        return true;
    }
    if constexpr (requires { gas.totalPressure; }) {
        return gas.phi2 >= fluxLimit || largeFields(gas.metric.inv[d])
            || largeFields(gas.primitive.velocity) || largeFields(gas.lowerTension)
            || std::abs(gas.magneticVelocity()) >= fluxLimit;
    }
    return std::abs(gas.primitive.velocity[d]) >= fluxLimit;
}

// Densitized Valencia flux, including the divergence-cleaning terms for
// GRMHD. Widen the operands before forming pressure, advection or tension.
template <class Real, class Fields, class Gas>
auto physicalFlux(Gas const &gas, Fields const &u, double shift, int d) {
    std::array<Real, Fields{}.size()> f;
    Real const v = gas.primitive.velocity[d];
    Real const alpha = gas.lapse;
    Real const transport = alpha * v - shift;
    Real const scale = alpha * gas.volume;
    f[mass] = u[mass] * transport;
    if constexpr (requires { gas.totalPressure; }) {
        Real const pressure = scale * gas.totalPressure;
        Real const normal = alpha * u[grmhd::magnetic + d];
        Real const cleaningFlux = alpha * gas.phi2 * u[grmhd::cleaning];
        for (int j = 0; j < 3; ++j) {
            f[j] = u[j] * transport - normal * gas.lowerTension[j];
            f[grmhd::magnetic + j] = u[grmhd::magnetic + j] * transport
                - normal * gas.primitive.velocity[j] + cleaningFlux * gas.metric.inv[d][j];
        }
        f[d] += pressure;
        f[tau] = std::fma(pressure, v, u[tau] * transport) - normal * gas.magneticVelocity();
        f[grmhd::cleaning] = normal - Real(shift) * u[grmhd::cleaning];
    } else {
        Real const pressure = scale * gas.primitive.pressure;
        for (int j = 0; j < 3; ++j) {
            f[j] = u[j] * transport;
        }
        f[d] += pressure;
        f[tau] = std::fma(pressure, v, u[tau] * transport);
    }
    return f;
}

template <class Fields, class Gas>
Fields pointFlux(Gas const &gas, Fields const &u, double shift, int d) {
    if (wideFlux(gas, u, shift, d)) [[unlikely]] {
        auto const f = physicalFlux<long double>(gas, u, shift, d);
        Fields result;
        for (std::size_t i = 0; i < result.size(); ++i) {
            result[i] = double(f[i]);
        }
        return result;
    }
    return physicalFlux<double>(gas, u, shift, d);
}

// Keep both physical fluxes in the same units through the Riemann solve.
// In particular, identical traces give exactly zero DG corrections even
// when the one-sided pressure flux itself is unrepresentable in double.
template <class Fields, class Gas, class Store>
void faceFlux(fo_ccz4::State const &gl, Fields const &ul, Gas const &left,
    fo_ccz4::State const &gr, Fields const &ur, Gas const &right, int d,
    double lower, double upper, Store store) {
    double const bl = gl[fo_ccz4::beta + d], br = gr[fo_ccz4::beta + d];
    auto const solve = [&]<class Real>() {
        auto const fl = physicalFlux<Real>(left, ul, bl, d);
        auto const fr = physicalFlux<Real>(right, ur, br, d);
        applyHll<Real>(ul, ur, fl, fr, lower, upper,
            [&](std::size_t i, Real f) { store(i, f, fl[i], fr[i]); });
    };
    if (lower <= -fluxLimit || upper >= fluxLimit || wideFlux(left, ul, bl, d)
        || wideFlux(right, ur, br, d)) [[unlikely]] {
        solve.template operator()<long double>();
    } else {
        solve.template operator()<double>();
    }
}

} // namespace valencia::detail
