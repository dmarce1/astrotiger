// Adapted from CosmicTiger's zero_order.cpp and native_recombination.hpp.
// Copyright (C) 2021 Dominic C. Marcello. Distributed under BSL-1.0.

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "physical_constants.hpp"
#include "boltzmann.hpp"
#include "recombination.hpp"

namespace cosmology {
namespace {
    // The background uses CGS. The RECFAST equations convert these constants to SI.
    constexpr double c = PhysicalConstants::speedOfLight<double>();
    constexpr double gravity = PhysicalConstants::gravitationalConstant<double>();
    constexpr double stefanBoltzmann = PhysicalConstants::stefanBoltzmann<double>();
    constexpr double thomson = PhysicalConstants::thomsonCrossSection<double>();
    constexpr double kelvinPerEv = PhysicalConstants::kelvinPerEv<double>();
    constexpr double hubbleUnit = PhysicalConstants::hubbleUnit<double>();    // s^-1 for h=1
    constexpr double inverseMpc = PhysicalConstants::reducedHubblePerMpc<double>();
    constexpr int intervals = 4096;

    struct Densities {
        double critical, photons, neutrinos;
    };

    Densities densities(BoltzmannParameters const& p) {
        if (!(p.hubble > 0 && p.omegaB > 0 && p.omegaC >= 0 && p.nEff >= 0 &&
                p.cmbTemperature > 0 && p.heliumMassFraction >= 0 && p.heliumMassFraction < 1) ||
            !std::isfinite(p.omegaB + p.omegaC)) {
            throw std::invalid_argument("Invalid Boltzmann cosmology");
        }
        double const critical =
            3.0 * std::pow(p.hubble * hubbleUnit, 2) / (8.0 * std::numbers::pi * gravity);
        double const photons = 4.0 * stefanBoltzmann * std::pow(p.cmbTemperature, 4) /
            (std::pow(c, 3) * critical);
        double const neutrinos = photons * p.nEff * 7.0 / 8.0 * std::pow(4.0 / 11.0, 4.0 / 3.0);
        if (!(photons > 0) || !std::isfinite(photons + neutrinos)) {
            throw std::invalid_argument("Invalid Boltzmann radiation density");
        }
        return {critical, photons, neutrinos};
    }
}    // namespace

ScaleFactor BoltzmannParameters::expansion(double initial) const {
    auto const density = densities(*this);
    double const matter = omegaB + omegaC;
    double const radiation = density.photons + density.neutrinos;
    ScaleFactor scale{.initial = initial, .hubbleConstant = hubble * inverseMpc,
        .omegaRadiation = radiation, .omegaMatter = matter, .omegaLambda = 1.0 - radiation - matter};
    scale.state(initial);
    return scale;
}

double BoltzmannParameters::baryonPressureRatio(double a) const {
    auto const density = densities(*this);
    eb_detail::RecombinationHistory const history(
        {hubble, omegaB, omegaC, density.photons + density.neutrinos, heliumMassFraction, cmbTemperature},
        {.maxScaleFactor = std::max(1.1, a)});
    double const rho = density.critical * omegaB / (a * a * a);
    return history.at(a).pressure / (rho * c * c);
}

double BoltzmannBackground::hubble(double a) const {
    double const matter = params.omegaB + params.omegaC;
    double const radiation = omegaGam + omegaNu;
    return hubbleToday *
        std::sqrt(radiation / (a * a * a * a) + matter / (a * a * a) + (1.0 - radiation - matter));
}

BoltzmannBackground::BoltzmannBackground(BoltzmannParameters const& p, double maxScaleFactor)
  : params(p)
  , hubbleToday(p.hubble * inverseMpc)
  , amin(p.cmbTemperature / (0.07e6 * kelvinPerEv))
  , amax(maxScaleFactor) {
    if (!std::isfinite(amax) || !(amax > amin)) {
        throw std::invalid_argument("Invalid Boltzmann scale interval");
    }
    auto const density = densities(p);
    double const critical = density.critical;
    omegaGam = density.photons;
    omegaNu = density.neutrinos;

    eb_detail::RecombinationHistory const history(
        {p.hubble, p.omegaB, p.omegaC, omegaGam + omegaNu, p.heliumMassFraction, p.cmbTemperature},
        {.maxScaleFactor = amax});
    logMin = std::log(amin);
    logStep = (std::log(amax) - logMin) / intervals;
    samples.resize(intervals + 1);

    // Center dP/d(rho) on each interior sample. Keep just the preceding two
    // states for the stencil and use one-sided differences at the endpoints.
    struct Gas {
        double pressure;
        double density;
    };
    auto const soundSpeed2 = [](Gas left, Gas right) {
        double const value =
            (right.pressure - left.pressure) / (right.density - left.density) / (c * c);
        if (!(value >= 0.0) || !std::isfinite(value)) {
            throw std::invalid_argument("Invalid Boltzmann sound speed");
        }
        return value;
    };
    Gas previous{}, older{};
    for (int i = 0; i <= intervals; ++i) {
        double const a = i == 0 ? amin : (i == intervals ? amax : std::exp(logMin + i * logStep));
        auto const gas = history.at(a);
        double const expansion = hubbleUnit / inverseMpc * hubble(a);
        double const opacity = c * thomson * gas.electronDensity / expansion;
        if (!(opacity >= 0.0) || !std::isfinite(opacity)) {
            throw std::invalid_argument("Invalid Boltzmann Thomson opacity");
        }
        samples[i].opacity = opacity;
        Gas const current{gas.pressure, critical * p.omegaB / (a * a * a)};
        if (i > 0) {
            samples[i - 1].soundSpeed2 = soundSpeed2(i == 1 ? previous : older, current);
        }
        older = previous;
        previous = current;
    }
    samples.back().soundSpeed2 = soundSpeed2(older, previous);
}

// CosmicTiger's four-point cubic on a uniform log(a) grid. Both coefficients
// share a stencil and the integrator already has the logarithmic coordinate.
BoltzmannBackground::ThermalSample BoltzmannBackground::thermal(double logScale) const {
    int const i = std::clamp(int((logScale - logMin) / logStep), 1, intervals - 2);
    double const x = (logScale - i * logStep - logMin) / logStep;
    auto const interpolate = [&](double ThermalSample::* field) {
        double const y0 = samples[i - 1].*field;
        double const y1 = samples[i].*field;
        double const y2 = samples[i + 1].*field;
        double const y3 = samples[i + 2].*field;
        double const c1 = -y0 / 3.0 - 0.5 * y1 + y2 - y3 / 6.0;
        double const c2 = 0.5 * y0 - y1 + 0.5 * y2;
        double const c3 = -y0 / 6.0 + 0.5 * y1 - 0.5 * y2 + y3 / 6.0;
        double const linear = std::fma(c1, x, y1);
        double const quadratic = std::fma(c2 * x, x, linear);
        return std::fma(c3 * x * x, x, quadratic);
    };
    return {interpolate(&ThermalSample::opacity), interpolate(&ThermalSample::soundSpeed2)};
}

}    // namespace cosmology
