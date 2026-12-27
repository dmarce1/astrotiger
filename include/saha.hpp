// Multistage ionization equilibrium for a fixed nuclear composition.
#pragma once

#include <helmholtz/types.hpp>

#include "options.hpp"

namespace stellar_eos {

// CGS, including the two partial derivatives at equilibrium.
struct SahaState {
    struct Quantity {
        double value;
        double dTemperature;
        double dDensity;
    };
    Quantity pressure;
    Quantity energy;
    double entropy;
    double freeCharge;    // Net free electrons per nucleus
    double eta;           // Kinetic electron chemical potential / kT
    double ionizationEnergy;
    double coupling;
    double soundSquared;
};

// h contains the validated nuclear mass fractions and their means Abar and Zbar.
bool evaluateSaha(helmholtz::TableView const& table, Options::Hydro const& h, double rho,
    double temperature, SahaState& state);

bool invertSaha(helmholtz::TableView const& table, Options::Hydro const& h, double rho,
    double target, helmholtz::Variable variable, double& temperature, SahaState& state);

}    // namespace stellar_eos
