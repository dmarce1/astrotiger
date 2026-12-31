// Local controls for compressible reacting flow. Use one consistent unit system
// for length, time, sound and velocity. Temperature is always in K.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

namespace detonation {

struct Policy {
    double fraction = 0.1; // Per sound crossing, both |de|/e and converted mass fraction.
    double heliumTemperature = 3.e8;
    double carbonTemperature = 1.5e9;
    double minimumFuel = 0.01;

    void validate() const {
        if (!(fraction > 0 && fraction <= 1 && heliumTemperature > 0 &&
                heliumTemperature < 1.e11 && carbonTemperature > 0 &&
                carbonTemperature < 1.e11 && minimumFuel > 0 && minimumFuel <= 1))
            throw std::invalid_argument("Invalid detonation controls");
    }

    // A refinement request, never an ignition decision.
    bool hot(double temperature, double helium, double carbon) const {
        return (helium >= minimumFuel && temperature >= heliumTemperature) ||
            (carbon >= minimumFuel && temperature >= carbonTemperature);
    }
};

// Orient velocities along the normal from left to right. Both neighbors of
// a compressive pressure jump must see the same veto.
inline bool shock(double pl, double pr, double ul, double ur) {
    return ul > ur && 3 * std::abs(pr - pl) > std::min(pl, pr);
}

struct BurnResult {
    double heat; // Same units as incoming internal energy.
    double elapsed; // Effective reaction time, zero in the captured shock.
};

struct Patch {
    std::span<double const> rates{}; // per-cell c_s/dx, zero for a shock
    double fraction = 0;
};

inline constexpr int maxBurnAttempts = 32;

inline double burnBound(double crossings, double fraction) {
    return fraction * std::min(1., crossings);
}

// Trials are measured against the original conserved partial densities,
// including any repair of roundoff in empty slots. Shorten only on failure.
#ifdef __CUDACC__
__host__ __device__
#endif
inline bool acceptBurn(double bound, double rho, double internal, double heat, double moved,
    double &duration) {
    double const change = std::max(std::abs(heat) / internal, 0.5 * moved / rho);
    if (change <= bound)
        return true;
    duration *= std::min(0.8, 0.95 * bound / change);
    return false;
}

// Solve the complete network for a shorter duration if necessary. A single
// accepted solve supplies both heat and species. The callback may throw
// to request the hydro solver's usual rollback. Composition sums to rho.
// Provide disjoint scratch and composition buffers of the same length.
template <typename Solve>
BurnResult burn(double dt, double crossings, double fraction, bool shocked, double rho,
    double internal, std::span<double> composition, std::span<double> scratch, Solve &&solve) {
    if (shocked || dt == 0)
        return {};
    if (scratch.size() != composition.size())
        throw std::invalid_argument("Incorrect nuclear scratch size");
    double const bound = burnBound(crossings, fraction);
    std::ranges::copy(composition, scratch.begin());
    double duration = dt;
    for (int attempt = 0; attempt < maxBurnAttempts; ++attempt) {
        double const heat = solve(duration, composition);
        double moved = 0;
        for (std::size_t i = 0; i < composition.size(); ++i)
            moved += std::abs(composition[i] - scratch[i]);
        if (acceptBurn(bound, rho, internal, heat, moved, duration))
            return {heat, duration};
        std::ranges::copy(scratch, composition.begin());
        if (!(duration > 0))
            break;
    }
    throw std::runtime_error("Nuclear source could not satisfy sound crossing limit");
}

}    // namespace detonation
