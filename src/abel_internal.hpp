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

// Shared molecular fallback coefficients. Skip the old atomic fits in the
// modern solver, which evaluates its own k1 through k6.
Rates baseRates(RateTemperature const& temperature, PhotoRates const& photo, bool original);

}    // namespace abel::detail

namespace abel::modern {
ThermalRates molecularTerms(Densities const& n, double kelvin, Rates const& rates,
    Environment const& field, abel::ThermalRates base);
}    // namespace abel::modern
