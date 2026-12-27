// Signed linear amplitudes from the CosmicTiger Einstein–Boltzmann initializer.
// Copyright (C) 2026 Dominic C. Marcello. Distributed under BSL-1.0.
#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

#include "grid.hpp"
#include "lpt_parameters.hpp"

namespace dark_matter::lpt {

struct Amplitude {
    double density;
    double derivative;    // d(delta_cb)/d ln a
};

struct Spectrum {
    double logMin;
    double logStep;
    std::vector<Amplitude> values;

    Amplitude operator()(double k) const;
};

Spectrum linearSpectrum(cosmology::LptParameters const& parameters, double scaleFactor,
    double length, Grid grid);

inline double matterTransfer(double deltaCdm, double deltaBaryon, double baryonFraction) {
    return (1.0 - baryonFraction) * deltaCdm + baryonFraction * deltaBaryon;
}

// Synchronous CDM is at rest in this gauge. Its displacement still grows.
// Ma & Bertschinger (29), (66), with primes denoting d/d ln a.
inline double matterDerivative(double hPrime, double thetaBaryonOverK,
    double wavenumberOverConformalHubble, double baryonFraction) {
    return -0.5 * hPrime - baryonFraction * wavenumberOverConformalHubble * thetaBaryonOverK;
}

inline double topHatWindow(double argument) {
    double const squared = argument * argument;
    if (std::abs(argument) < 0.05) {
        return 1.0 + squared *
            (-1.0 / 10.0 + squared * (1.0 / 280.0 + squared * (-1.0 / 15120.0 + squared / 1330560.0)));
    }
    return 3.0 * (std::sin(argument) - argument * std::cos(argument)) / (argument * squared);
}

// Integrate the z=0 spectrum, including modes outside the particle box.
// This normalizes the ensemble, without rescaling each finite realization.
double sigmaSquared(double logMin, double logMax, double radius, auto const& power) {
    constexpr int intervals = 16384;
    double const step = (logMax - logMin) / intervals;
    double integral = 0;
    for (int i = 0; i <= intervals; ++i) {
        double const logK = logMin + i * step;
        double const k = std::exp(logK);
        double const window = topHatWindow(k * radius);
        double const weight = (i == 0 || i == intervals) ? 1. : (i % 2 ? 4. : 2.);
        integral += weight * k * k * k * power(logK) * window * window;
    }
    return integral * step / (6.0 * std::numbers::pi * std::numbers::pi);
}

}    // namespace dark_matter::lpt
