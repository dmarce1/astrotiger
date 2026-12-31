// Enzo StarParticleCreation = 1, Cen & Ostriker (1992), star_maker2.F.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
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

    bool feedback = false;
    double ejectionFraction = 0.25;
    double metalYield = 0.02;
    double thermalEfficiency = 1.e-5;

    int feedbackDistRadius = 0;
    int feedbackDistCellStep = 0;
    bool radiativeFeedback = false;
    double stellarUV = 3.e-6;
    double uvOpacity = 0;    // Effective neutral hydrogen mass opacity in code units

    bool ionizationChemistry = false;
    bool radiationPressure = false;
    double initialIonizedFraction = 0;
    double heliumFraction = 0;

    bool interacts() const { return ionizationChemistry || radiationPressure; }

    bool extendedFeedback() const {
        return feedback && (feedbackDistRadius || feedbackDistCellStep || radiativeFeedback);
    }

    void validate() const {
        auto const nonnegative = [](double x) { return x >= 0 && std::isfinite(x); };
        if (!(nonnegative(overdensityThreshold) && efficiency >= 0 && efficiency <= 1 &&
                nonnegative(minimumMass) && nonnegative(minimumTime) &&
                nonnegative(temperatureThreshold) && (coolingTime == -1 || nonnegative(coolingTime))))
            throw std::invalid_argument("Invalid starFormation threshold, efficiency or time");
        // Stellar remnants need positive mass and newly synthesized
        // metals must fit inside the returned gas.
        if (feedback && !(ejectionFraction >= 0 && ejectionFraction < 1 &&
                metalYield >= 0 && metalYield <= ejectionFraction &&
                thermalEfficiency >= 0 && thermalEfficiency <= 1))
            throw std::invalid_argument("Invalid stellar ejection fraction, metal yield or thermal efficiency");
        if (feedbackDistRadius < 0 || feedbackDistCellStep < 0 ||
                (!feedback && (feedbackDistRadius || feedbackDistCellStep || radiativeFeedback)))
            throw std::invalid_argument("Invalid stellar feedback stencil or disabled feedback");
        if (radiativeFeedback && !(stellarUV > 0 && stellarUV <= 1 && nonnegative(uvOpacity)))
            throw std::invalid_argument("Invalid stellar UV efficiency or opacity");
        if (interacts() && (!radiativeFeedback || (ionizationChemistry ? uvOpacity != 0 : uvOpacity <= 0)))
            throw std::invalid_argument("Stellar interactions require radiation and either live H or fixed opacity");
        if (ionizationChemistry && !(initialIonizedFraction >= 0 && initialIonizedFraction <= 1 &&
                heliumFraction >= 0 && heliumFraction < 1))
            throw std::invalid_argument("Invalid initial stellar ionization or helium mass fraction");
    }

    void serialize(auto &ar, unsigned) {
        ar & enabled;
        if (enabled) {
            ar & useJeans & overdensityThreshold & efficiency & minimumMass & minimumTime &
                temperatureThreshold & coolingTime & feedback;
            if (feedback) {
                ar & ejectionFraction & metalYield & thermalEfficiency & feedbackDistRadius &
                    feedbackDistCellStep & radiativeFeedback;
                if (radiativeFeedback) {
                    ar & stellarUV & uvOpacity & ionizationChemistry & radiationPressure;
                    if (ionizationChemistry) ar & initialIonizedFraction & heliumFraction;
                }
            }
        }
    }
};

// One record per star, in the same order as the stellar suffix of the
// collisionless particle vector. Particle rows store current masses.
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

// Enzo star_feedback2 (star_maker2.F). Integrate x exp(-x) starting at
// the source time. Reconstruct the initial mass from the surviving fraction
// so a restart needs no extra particle attribute.
struct Feedback {
    double ejection = 0, yield = 0, heat = 0;    // heat per unit formed mass
    std::vector<double> metallicity{};
    std::size_t poor = 0, rich = 0;

    int radius = 0, cellStep = 0;
    double uv = 0, lightSpeed = 0;    // Integrated M1 source per formed mass, physical c in code units

    // One code density of pure H in cm^-3, one time in seconds,
    // and one eV per H nucleus in code specific energy.
    double hydrogenNumber = 0, seconds = 0, electronVolt = 0;

    bool gas() const { return ejection > 0 || heat > 0; }
    bool active() const { return gas() || uv > 0; }

    double formedMass(Birth const &birth, double mass, double time, double dt) const {
        double const age = time - birth.time;
        if (birth.time <= 0 || age < 0 || age / 12 > birth.dynamicalTime) return 0;
        double const x = age / birth.dynamicalTime;
        double const decay = std::exp(-x);
        double const remaining = (1 + x) * decay;
        double const retained = (1 - ejection) + ejection * remaining;
        double integral = remaining;
        // At h > 64 the upper tail cannot change the rounded integral.
        if (dt / 64 <= birth.dynamicalTime) {
            double const h = dt / birth.dynamicalTime;
            if (h >= 1) {
                integral = decay * ((1 + x) - (1 + x + h) * std::exp(-h));
            } else {
                double const loss = -std::expm1(-h);
                // 1 - (1+h) exp(-h) starts at h^2/2 for a newborn.
                double const young = h < 1.e-3 ?
                    h * h * (0.5 + h * (-1. / 3 + h * (1. / 8 + h * (-1. / 30 + h / 144)))) :
                    loss - h * (1 - loss);
                integral = decay * (x * loss + young);
            }
        }
        return mass * std::min(1., integral / retained);
    }
};

// All dimensional quantities except temperature are in consistent code units.
// The caller supplies uncovered cells only. The cooling input is per cell.
struct Model {
    double gravity, densityThreshold, efficiency, minimumMass, minimumTime;
    double temperatureThreshold, soundSpeedSquaredPerKelvin;
    bool useJeans;
    Feedback feedback{};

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
