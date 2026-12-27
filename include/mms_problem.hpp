#pragma once

#include <array>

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
    T const kinetic = (sqr(state[0]) + sqr(state[1]) + sqr(state[2])) * T(0.5) / state[3];
    T const thermal = radiationThermalEnergy(state[4], kinetic, tau, kGamma);
    return radiationExchange(state, kKappa, kChi, kEmission, &thermal, tauRate, kGamma);
}

}    // namespace mms
