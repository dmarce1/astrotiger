// Valencia fluid closures, in units G = c = M_sun = 1.
#pragma once

namespace valencia {

struct Eos {
    double gamma; // thermal index for BSk24, adiabatic index otherwise
    bool hybrid;

    // Existing gamma-law callers only supply the adiabatic index.
    constexpr Eos(double index, bool bsk24 = false) : gamma(index), hybrid(bsk24) {}
};

// Solve M(rho_c) = 1.4 on the stable branch of the cold TOV sequence.
inline constexpr double bsk24CentralDensity = 0.00109478934;

struct Cold {
    double pressure;
    double epsilon;    // specific internal energy, excluding rest mass
    double derivative; // dP / d(rho), not dP / d(total energy density)
};

Cold cold(double rho);
double maxDensity();
double densityFromLogH(double logH);

} // namespace valencia
