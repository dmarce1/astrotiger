#pragma once

#include <helmholtz/eos.hpp>

#include "nuclear.hpp"

namespace nuclear::detail {

inline helmholtz::Eos const& eos() {
    static helmholtz::Eos const table;
    return table;
}

helmholtz::Composition composition(Fractions const& x);
bool negligible(double rho, double temperature, double seconds, double energy,
    helmholtz::Composition mix, Fractions const &x, double limit);
double integrate(double rho, double temperature, double dt, Fractions& x);

}    // namespace nuclear::detail
