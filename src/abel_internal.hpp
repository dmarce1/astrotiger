#pragma once

#include <cmath>
#include <cstddef>

#include "abel_modern.hpp"

namespace abel::detail {

// Constant coefficient first. Fuse only the Horner steps, leaving the
// exponential or power of ten to the caller.
template <std::size_t N>
double polynomial(double x, double const (&a)[N]) {
    double value = a[N - 1];
    for (std::size_t i = N - 1; i > 0; --i)
        value = std::fma(value, x, a[i - 1]);
    return value;
}

// The modern rates and the original molecular fallbacks use the same
// temperature in several units. Validate it once before taking logarithms.
struct RateTemperature {
    double kelvin, ev, logKelvin, root;
    explicit RateTemperature(double temperature);
};

// The modern fit has unit weight throughout this closed interval.
// Outside it we still need the original rate for the blend or fallback.
struct FitRange {
    double low, high;
    bool outside(double t) const {
        return t < low || t > high;
    }
};

inline constexpr FitRange attachment{10., 1.e4};
inline constexpr FitRange chargeTransfer{100., 30000.};
inline constexpr FitRange electronImpact{3000., 15000.};
inline constexpr FitRange neutralImpact{500., 45000.};
inline constexpr FitRange detachment{30., 30000.};
inline constexpr double associativeDetachmentEnd = 1.e5;
inline constexpr double radiativeAssociationEnd = 32000.;
inline constexpr double dissociativeRecombinationEnd = 4000.;

// Keep the full original network for abel::rates. In the modern network
// unused slots stay zero until molecular() replaces them.
void checkPhoto(PhotoRates const& photo);
Rates baseRates(RateTemperature const& temperature, PhotoRates const& photo, bool original);

}    // namespace abel::detail

namespace abel::modern {
// Only for states validated at entry or accepted by Kinetics::trial.
Rates ratesForStage(double kelvin, Densities const& n, PhotoRates const& photo);
void applyShield(Rates& k, double t, Densities const& n, Environment const& field);
ThermalRates molecularTerms(Densities const& n, double kelvin, Rates const& rates,
    Environment const& field, abel::ThermalRates base);
}    // namespace abel::modern
