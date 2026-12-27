#pragma once

#include "abel_modern.hpp"

namespace abel::detail {

// Shared molecular fallback coefficients. Skip the old atomic fits in the
// modern solver, which evaluates its own k1 through k6.
Rates baseRates(double kelvin, PhotoRates const& photo, bool original);

}    // namespace abel::detail

namespace abel::modern {
ThermalRates molecularTerms(Densities const& n, double kelvin, Rates const& rates,
    Environment const& field, abel::ThermalRates base);
}    // namespace abel::modern
