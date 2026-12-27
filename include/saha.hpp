// Multistage ionization equilibrium at the supplied nuclear abundances.
#pragma once

#include <span>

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
    // Fractions of all hydrogen isotope nuclei in each molecule.
    double h2Fraction, hdFraction, d2Fraction;
    double molecularWeight;    // Mass per heavy particle or free electron, u
    double eta;           // Kinetic electron chemical potential / kT
    double ionizationEnergy;
    double coupling;
    double soundSquared;
};

// A read-only view for the entire temperature and free-charge solve.
// The nuclear means stay fixed during differentiation at this point.
struct SahaMixture {
    double abar, zbar;
    bool sahaH2, sahaDeuterium;
    std::span<Options::Hydro::Nucleus const> fixed;
    std::span<chemistry::IonAbundance const> local;

    SahaMixture(Options::Hydro const& h)
      : abar(h.abar), zbar(h.zbar), sahaH2(h.sahaH2), sahaDeuterium(h.sahaDeuterium),
        fixed(h.sahaMixture) {}
    SahaMixture(chemistry::Plasma<double> plasma, bool molecules = false, bool isotopes = false)
      : abar(plasma.abar), zbar(plasma.zbar), sahaH2(molecules), sahaDeuterium(isotopes),
        local(plasma.elements) {}
};

bool evaluateSaha(helmholtz::TableView const& table, SahaMixture const& h, double rho,
    double temperature, SahaState& state);

bool invertSaha(helmholtz::TableView const& table, SahaMixture const& h, double rho,
    double target, helmholtz::Variable variable, double& temperature, SahaState& state);

}    // namespace stellar_eos
