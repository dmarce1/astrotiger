// Independent populations of mixed grains in contact with a common gas.
#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "dust_phase.hpp"

namespace dust {

struct Condensate {
    double density = 1., vaporConstant = 1., latentHeat = 1.;
    double referenceTemperature = 1., referencePressure = 1., activationTemperature = 4.;
    double sticking = 1.;
    // Multiplier on the homogeneous nucleation rate. Zero disables births.
    double nucleation = 0., moleculeMass = 1., surfaceTension = 1.;
    HeatCapacity heat{1.5};
};

struct PhaseMixture {
    std::vector<Condensate> materials;
    double gasConstant = 1., accommodation = 0.;
    double coreDensity = 1.;
    HeatCapacity coreHeat{1.5};
    bool drag = true, rebin = true;
};

struct MixtureGas {
    double rho{};
    Vector momentum{};
    double thermal{};
};

class MixtureSystem {
    ThermalModel const &model_;
    PhaseMixture const &mix_;
    double gm_;

public:
    using Link = PhaseSystem::Link;
    MixtureSystem(ThermalModel const &, PhaseMixture const &, double gammaMinusOne);
    MixtureSystem(ThermalModel &&, PhaseMixture const &, double) = delete;
    MixtureSystem(ThermalModel const &, PhaseMixture &&, double) = delete;

    std::vector<MixtureGas> gas;
    std::vector<double> vapor;    // Gas cell, then material. Included in gas.rho.
    std::vector<State> dust;
    std::vector<double> number, core;    // Per dust cell and size. Core mass density is inert.
    std::vector<double> solid;           // Dust cell, then size, then material.
    std::vector<RadiationPressure::Light> light;
    std::vector<Link> gasLinks, lightLinks;

    void clear();
    void solve(double dt);
    double radius(std::size_t i) const;
    double temperature(std::size_t i) const;
    static double radius(PhaseMixture const &, double count, double inert, std::span<double const>);
    static double temperature(PhaseMixture const &, double energy, double inert, std::span<double const>);
};

}    // namespace dust
