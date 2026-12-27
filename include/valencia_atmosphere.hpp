// Pointwise low-density treatment shared by the two Valencia systems.
#pragma once

#include "grmhd.hpp"
#include "valencia.hpp"

namespace valencia {

struct Atmosphere {
    double density = 0; // proper rest-mass density
    double pressure = 0;
    double cutoff = 1.01; // reset at or below this multiple of the local density floor
    double maxMagnetization = 0; // optional Eulerian B^2/rho ceiling in GRMHD

    bool enabled() const {
        return density > 0;
    }
    void validate() const;
};

// Validate the parameters once at setup. A reset is nonconservative and returns
// true only when the conserved fluid state changes. Magnetic and cleaning fields
// are never rewritten. Failed interior recovery is left to the caller.
bool applyAtmosphere(
    fo_ccz4::State const &g, Conserved &u, double gamma, Atmosphere const &a);
bool applyAtmosphere(
    fo_ccz4::State const &g, grmhd::Conserved &u, double gamma, Atmosphere const &a);

// No floors or mutations. An exact vacuum is an admissible state. The
// limiter can reuse the recovered pressure for the shock sensor.
bool admissible(fo_ccz4::State const &g, Conserved const &u, double gamma,
    double *pressure = nullptr);
bool admissible(fo_ccz4::State const &g, grmhd::Conserved const &u, double gamma,
    double *pressure = nullptr);

} // namespace valencia
