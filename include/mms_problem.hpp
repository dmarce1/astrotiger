#pragma once

#include <array>

#include "mms_profile.hpp"
#include "radiation_exchange.hpp"

namespace mms {

using Fields = std::array<double, 9>;    // mx, my, mz, rho, Eg, Fx, Fy, Fz, Er

inline constexpr double kKappa = 0.2;
inline constexpr double kChi = 0.4;
inline constexpr double kEmission = 1.0;

Fields conserved(Sample const& sample);
std::array<double, 5> hydroForcing(Sample const& sample);
Fields forcing(Sample const& sample, bool coupled);

class ImplicitExchange {
    double mu_;

public:
    ImplicitExchange();
    void operator()(Fields& state, double dt) const;
};

template <typename T>
std::array<T, 9> exchange(std::array<T, 9> const& state) {
    return radiationExchange(state, kKappa, kChi, kEmission);
}

}    // namespace mms
