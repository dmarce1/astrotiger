// One condensable material, with an optional refractory core in each population.
#pragma once

#include <cstddef>
#include <vector>

#include "dust_thermal.hpp"

namespace dust {

struct PhaseMaterial {
    // Code units. gasConstant and vaporConstant are k_B per unit mass.
    double gasConstant = 1., vaporConstant = 1.;
    double latentHeat = 1.;    // Vapor minus solid internal energy at zero K.
    double referenceTemperature = 1., referencePressure = 1., activationTemperature = 4.;
    double sticking = 1., accommodation = 0.;
    bool drag = true;
    bool interpolateRadii = false;    // Use ordered grain radii as optical sample points.
    std::vector<double> core;          // Core radius / reference radius. Empty means bare.
};

struct PhaseGas {
    double rho{}, vapor{};    // Vapor is included in total gas density.
    Vector momentum{};
    double thermal{};         // Sensible energy density. The phase offset is tracked by vapor.
};

class PhaseSystem {
public:
    struct Link {
        std::size_t dustCell, partner;
        double dustFraction, partnerFraction;
    };

    PhaseSystem(ThermalModel const &model, PhaseMaterial const &material, double gammaMinusOne);
    PhaseSystem(ThermalModel &&, PhaseMaterial const &, double) = delete;

    // Each link is one physical intersection. Gas and light have independent
    // cell indices. Dust bins and radiation groups are contiguous per cell.
    std::vector<PhaseGas> gas;
    std::vector<State> dust;
    std::vector<double> seeds;    // Number density times mass at reference radius.
    std::vector<RadiationPressure::Light> light;
    std::vector<Link> gasLinks, lightLinks;

    void clear();
    void solve(double dt);
    double radius(std::size_t i) const;

private:
    ThermalModel const &model_;
    PhaseMaterial material_;
    double gammaMinusOne_;
};

}    // namespace dust
