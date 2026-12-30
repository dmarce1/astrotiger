// Enzo StarParticleCreation = 1, Cen & Ostriker (1992), star_maker2.F.
#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace star_formation {

struct Parameters {
    bool enabled = false;
    bool useJeans = true;
    double overdensityThreshold = 100;
    double efficiency = 1;
    double minimumMass = 1.e9;         // Solar masses
    double minimumTime = 1.e6;         // Years
    double temperatureThreshold = 11000;    // Kelvin
    double coolingTime = -1;          // Code time, -1 for adiabatic gas

    void validate() const {
        auto const nonnegative = [](double x) { return x >= 0 && std::isfinite(x); };
        if (!(nonnegative(overdensityThreshold) && efficiency >= 0 && efficiency <= 1 &&
                nonnegative(minimumMass) && nonnegative(minimumTime) &&
                nonnegative(temperatureThreshold) && (coolingTime == -1 || nonnegative(coolingTime))))
            throw std::invalid_argument("Invalid starFormation threshold, efficiency or time");
    }

    void serialize(auto &ar, unsigned) {
        ar & enabled;
        if (enabled)
            ar & useJeans & overdensityThreshold & efficiency & minimumMass & minimumTime &
                temperatureThreshold & coolingTime;
    }
};

// One record per star, in the same order as the stellar suffix of the
// collisionless particle vector. Birth masses stay in the particle rows.
struct Birth {
    double time, dynamicalTime, metallicity;
    bool operator==(Birth const &) const = default;
};

struct Population {
    std::vector<Birth> births;
    double referenceDensity = 1;
};

struct Conversion {
    double fraction = 0, dynamicalTime = 0;
};

// All dimensional quantities except temperature are in consistent code units.
// The caller supplies uncovered cells only. The cooling input is per cell.
struct Model {
    double gravity, densityThreshold, efficiency, minimumMass, minimumTime;
    double temperatureThreshold, soundSpeedSquaredPerKelvin;
    bool useJeans;

    bool eligible(double rho, double width, double kelvin, double divergence) const {
        if (rho < densityThreshold || !(rho > 0 && divergence < 0)) return false;
        // Mgas >= pi/(6 sqrt(rho_gas)) (pi c_iso^2/G)^(3/2), raised to 2/3.
        // Dark matter contributes to free fall, but not to this Jeans test.
        constexpr double jeans = 2.0408713117328876;    // pi (pi/6)^(2/3)
        return !useJeans || gravity * rho * width * width >=
            jeans * soundSpeedSquaredPerKelvin * kelvin;
    }

    Conversion convert(double rho, double particleDensity, double gasMass, double kelvin,
        double coolingTime, double dt) const {
        double const freeFall = std::sqrt((3 * std::numbers::pi / 32) /
            (gravity * (rho + particleDensity)));
        if (kelvin > temperatureThreshold && coolingTime > freeFall) return {};
        // Enzo floors the time stored on the particle, not the mass denominator.
        double const fraction = std::min(efficiency * dt / freeFall, 0.9);
        if (fraction * gasMass < minimumMass) return {};
        return {fraction, std::max(freeFall, minimumTime)};
    }
};

}    // namespace star_formation
