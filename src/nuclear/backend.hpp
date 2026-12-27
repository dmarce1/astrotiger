#pragma once

#include <helmholtz/eos.hpp>

#include "nuclear.hpp"

namespace nuclear::detail {

inline helmholtz::Eos const& eos() {
    static helmholtz::Eos const table;
    return table;
}

helmholtz::Composition composition(Fractions const& x);
double integrate(double rho, double temperature, double dt, Fractions& x);

}    // namespace nuclear::detail
