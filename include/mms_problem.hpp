#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>

#include "mms_profile.hpp"
#include "options.hpp"
#include "radiation_exchange.hpp"

namespace mms {

using Fields = std::array<double, 9>;    // mx, my, mz, rho, Eg, Fx, Fy, Fz, Er

inline constexpr double kKappa = 0.2;
inline constexpr double kChi = 0.4;
inline constexpr double kEmission = 1.0;
inline constexpr double kGamma = 5.0 / 3;

Fields conservedValues(Fields const& primitive);
Fields conserved(Sample const& sample);
std::array<double, 6> hydroForcing(Sample const& sample);    // mx, my, mz, rho, Eg, tau
Fields forcing(Sample const& sample, bool coupled, double* tauSource = nullptr,
    double radiationScale = 1 / getOptions().radiation.clightRsla);

class ImplicitExchange {
    double mu_;

public:
    ImplicitExchange();
    void operator()(Fields& state, double dt, double* tau = nullptr) const;
    Fields stageRate(Fields const& state, double dt, double tau, double& tauRate) const;
};

template <typename T>
std::array<T, 9> exchange(std::array<T, 9> const& state, T const* tau = nullptr,
    T* tauRate = nullptr) {
    using std::abs;
    using std::max;
    T const momentum = max(abs(state[0]), max(abs(state[1]), abs(state[2])));
    T kinetic(0);
    auto const wide = RadiationState<T>::squareScale(momentum) != T(1) && momentum > T(0);
    if (std::experimental::any_of(wide)) {
        // As in radiationGasKinetic, keep m/rho finite before multiplying by m.
        for (int d = 0; d < 3; ++d)
            kinetic += T(0.5f) * (state[d] / state[3]) * state[d];
        if (!std::experimental::all_of(wide)) {
            // Preserve the scalar rounding of the thermal residual in ordinary
            // lanes, without evaluating unsafe squares in their neighbors.
            auto const square = [&](T m) {
                std::experimental::where(wide, m) = T(0);
                return sqr(m);
            };
            std::experimental::where(!wide, kinetic) =
                (square(state[0]) + square(state[1]) + square(state[2])) * T(0.5f) / state[3];
        }
    } else {
        kinetic = (sqr(state[0]) + sqr(state[1]) + sqr(state[2])) * T(0.5f) / state[3];
    }
    T const thermal = radiationThermalEnergy(state[4], kinetic, tau, kGamma);
    return radiationExchange(state, kKappa, kChi, kEmission, &thermal, tauRate, kGamma);
}

}    // namespace mms
