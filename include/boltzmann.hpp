/*
CosmicTiger - A cosmological N-Body code
Copyright (C) 2021  Dominic C. Marcello

Distributed under the Boost Software License, Version 1.0.
See LICENSE_1_0.txt or https://www.boost.org/LICENSE_1_0.txt.
*/

#pragma once

#include <cstddef>
#include <vector>

#include "cosmology.hpp"

namespace cosmology {

// Flat Lambda CDM. Radiation densities follow from the present temperature
// and the effective number of massless neutrino species.
struct BoltzmannParameters {
    double hubble = 0.6732;    // H0 / (100 km s^-1 Mpc^-1)
    double omegaB = 0.049389;
    double omegaC = 0.26503;
    double heliumMassFraction = 0.2454006;
    double cmbTemperature = 2.7255;    // K
    double nEff = 3.046;

    // The same flat background as the transfer solver, with time in Mpc/c.
    // No thermal history or mode integration is needed for a restart.
    ScaleFactor expansion(double initial) const;
    // Homogeneous pressure / (proper baryon mass density times c squared).
    double baryonPressureRatio(double a) const;
};

namespace eb_detail {
    class BoltzmannIntegrator;
}

// Build once and share read-only across modes. Only the opacity and baryon
// sound speed tables survive the homogeneous H/He recombination solve.
class BoltzmannBackground {
    friend class eb_detail::BoltzmannIntegrator;

    struct ThermalSample {
        double opacity;        // c sigma_T n_e / H
        double soundSpeed2;    // (dP_b / d rho_b) / c^2
    };

    BoltzmannParameters params;
    double omegaGam, omegaNu, hubbleToday;
    double amin, amax, logMin, logStep;
    std::vector<ThermalSample> samples;
    ThermalSample thermal(double logScale) const;
    double hubble(double a) const;    // H/c in Mpc^-1

public:
    explicit BoltzmannBackground(
        BoltzmannParameters const& parameters = {}, double maxScaleFactor = 1.1);
    double minScaleFactor() const {
        return amin;
    }
    double maxScaleFactor() const {
        return amax;
    }
    double omegaPhoton() const {
        return omegaGam;
    }
    double omegaNeutrino() const {
        return omegaNu;
    }
};

struct BoltzmannSolverOptions {
    // Local error control for matter/metric transfers; tiny radiation tails
    // use an amplitude floor. CMB spectra require separate hierarchy studies.
    double relativeTolerance = 1.e-6;
    double absoluteTolerance = 1.e-10;
    double maxLogStep = 0.1;
    int maxMultipole = 64;
    std::size_t maxSteps = 2000000;
};

// Signed synchronous-gauge transfers for initial eta=+1 (MB C=1/2).
// k is in Mpc^-1; thetaBaryonOverK is theta_b/k; primes denote d/dln(a).
// CAMB's unit-curvature convention has initial eta=-1, hence opposite signs.
struct BoltzmannTransfer {
    double scaleFactor;
    double deltaCdm;
    double deltaBaryon;
    double deltaNeutrino;
    double thetaBaryonOverK;
    double hPrime;
    double eta;
    double etaPrime;
    double photonShear;
    double neutrinoShear;
    double conformalTime;    // Mpc
    // Hamiltonian constraint compared with an independently integrated
    // Einstein trace equation, divided by the sum of absolute terms.
    double constraintResidual;
    std::size_t acceptedSteps;
    std::size_t rejectedSteps;
};

// Flat CDM+baryon+photon+massless-neutrino cosmologies only. Scale factors
// must be nondecreasing and inside the supplied background's domain.
std::vector<BoltzmannTransfer> solveBoltzmannTransfers(BoltzmannBackground const& universe,
    double k, std::vector<double> const& scaleFactors, BoltzmannSolverOptions const& options = {});

}    // namespace cosmology
