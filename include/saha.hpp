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
    // Fractions of all hydrogen isotope nuclei in each species.
    double h2Fraction, hdFraction, d2Fraction;
    double hMinusFraction, h2PlusFraction, h3PlusFraction;
    double dMinusFraction, hdPlusFraction, d2PlusFraction;
    double h2dPlusFraction, hd2PlusFraction, d3PlusFraction;
    double hehPlusFraction, hedPlusFraction;    // One H or D nucleus each, divided by total H+D
    double lihFraction, lidFraction, lihPlusFraction, lidPlusFraction;
    double coFraction, ohFraction, h2oFraction;    // Fractions of all oxygen nuclei
    double odFraction, hdoFraction, d2oFraction;    // Same oxygen denominator
    double coPlusFraction, ohPlusFraction, h2oPlusFraction, h3oPlusFraction;
    double odPlusFraction, hdoPlusFraction, d2oPlusFraction;
    double h2doPlusFraction, hd2oPlusFraction, d3oPlusFraction;
    double hcoPlusFraction, dcoPlusFraction, hocPlusFraction, docPlusFraction;    // Per oxygen nucleus
    double chFraction, cdFraction, chPlusFraction, cdPlusFraction;    // Per carbon nucleus
    double ch2Fraction, chdFraction, cd2Fraction, ch2PlusFraction, chdPlusFraction, cd2PlusFraction;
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
    bool sahaH2, sahaDeuterium, sahaHydrogenIons, sahaDeuteriumIons, sahaHeliumHydrides, sahaLithiumHydrides;
    bool sahaOxygenMolecules, sahaDeuteratedOxygen, sahaOxygenIons, sahaDeuteratedOxygenIons;
    bool sahaFormylIons, sahaIsoformylIons, sahaCarbonHydrides, sahaMethylene;
    std::span<Options::Hydro::Nucleus const> fixed;
    std::span<chemistry::IonAbundance const> local;

    SahaMixture(Options::Hydro const& h)
      : abar(h.abar), zbar(h.zbar), sahaH2(h.sahaH2), sahaDeuterium(h.sahaDeuterium),
        sahaHydrogenIons(h.sahaHydrogenIons), sahaDeuteriumIons(h.sahaDeuteriumIons),
        sahaHeliumHydrides(h.sahaHeliumHydrides), sahaLithiumHydrides(h.sahaLithiumHydrides),
        sahaOxygenMolecules(h.sahaOxygenMolecules), sahaDeuteratedOxygen(h.sahaDeuteratedOxygen),
        sahaOxygenIons(h.sahaOxygenIons), sahaDeuteratedOxygenIons(h.sahaDeuteratedOxygenIons),
        sahaFormylIons(h.sahaFormylIons), sahaIsoformylIons(h.sahaIsoformylIons),
        sahaCarbonHydrides(h.sahaCarbonHydrides), sahaMethylene(h.sahaMethylene), fixed(h.sahaMixture) {}
    SahaMixture(chemistry::Plasma<double> plasma, bool molecules = false, bool isotopes = false,
        bool ions = false, bool deuteratedIons = false, bool heliumHydrides = false,
        bool lithiumHydrides = false, bool oxygenMolecules = false, bool deuteratedOxygen = false,
        bool oxygenIons = false, bool deuteratedOxygenIons = false, bool formylIons = false,
        bool isoformylIons = false, bool carbonHydrides = false, bool methylene = false)
      : abar(plasma.abar), zbar(plasma.zbar), sahaH2(molecules), sahaDeuterium(isotopes),
        sahaHydrogenIons(ions), sahaDeuteriumIons(deuteratedIons),
        sahaHeliumHydrides(heliumHydrides), sahaLithiumHydrides(lithiumHydrides),
        sahaOxygenMolecules(oxygenMolecules), sahaDeuteratedOxygen(deuteratedOxygen),
        sahaOxygenIons(oxygenIons), sahaDeuteratedOxygenIons(deuteratedOxygenIons),
        sahaFormylIons(formylIons), sahaIsoformylIons(isoformylIons),
        sahaCarbonHydrides(carbonHydrides), sahaMethylene(methylene), local(plasma.elements) {}
};

bool evaluateSaha(helmholtz::TableView const& table, SahaMixture const& h, double rho,
    double temperature, SahaState& state);

bool invertSaha(helmholtz::TableView const& table, SahaMixture const& h, double rho,
    double target, helmholtz::Variable variable, double& temperature, SahaState& state);

}    // namespace stellar_eos
