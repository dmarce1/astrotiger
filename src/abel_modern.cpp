#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string_view>

#include "physical_constants.hpp"
#include "abel_internal.hpp"

namespace abel::modern {
namespace {
    constexpr double kB = PhysicalConstants::boltzmann<double>(), eV = PhysicalConstants::electronVolt<double>(), mH = PhysicalConstants::hydrogenMass<double>();

    // Transport omits free electrons, which are reconstructed from charge.
    constexpr std::size_t particleIndex(std::size_t s) {
        return s < electron ? s : s + 1;
    }
}    // namespace

Rates shieldedRates(double t, Densities const& n, Environment const& field) {
    auto k = rates(t, n, field.photo);
    double const length = field.shieldingLength;
    if (!(length >= 0. && std::isfinite(length)))
        throw std::invalid_argument("Invalid shielding length");
    applyShield(k, t, n, field);
    return k;
}

void applyShield(Rates& k, double t, Densities const& n, Environment const& field) {
    double const length = field.shieldingLength;
    if (length == 0. || field.photo[7] == 0.)
        return;
    // Wolcott-Green, Haiman & Bryan (2011), eq. 10. Thermal Doppler width.
    double const column = n[H2] * length;
    double const x = column / 5.e14;
    double const b = std::sqrt(kB * t / mH) * 1.e-5;
    double const root = std::sqrt(1. + x);
    k.base.photo[7] *= 0.965 / std::pow(1. + x / b, 1.1) + 0.035 / root * std::exp(-8.5e-4 * root);

    // Wolcott-Green & Haiman (2011), eqs. 8, 11-12 and Table 1.
    double const y = n[HD] * length / 8.465e13;
    double const hi = n[H] * length / 2.848e23;
    double const h2 = column / 2.339e19;
    double const onePlusY = 1. + y;
    double const self = 0.9379 / std::pow(1. + y / (std::sqrt(2. / 3.) * b), 1.879) +
        0.03465 * std::exp(-2.293e-4 * std::sqrt(onePlusY)) / std::pow(onePlusY, 0.473);
    k.hdDissociation *= self * std::exp(std::fma(-0.00520, h2, -0.149 * hi)) /
        (std::pow(1. + hi, 1.620) * std::pow(1. + h2, 0.238));
}

ThermalRates molecularTerms(Densities const& n, double t, Rates const& rates,
    Environment const& field, abel::ThermalRates base) {
    auto const& k = rates.base.collision;
    auto const& d = rates.deuterium;
    auto const lines = lineCooling(n, t, field.redshift);
    base.lines = lines.hydrogen;
    base.ionization += PhysicalConstants::hydrogenIonization<double>() * n[H] *
        std::fma(rates.ionizeHe, n[He], rates.ionizeH * n[H]);
    base.photoheating += 6.4e-13 * rates.hdDissociation * n[HD];

    // Galli & Palla (2002), section 2. The neutral exchange energy is
    // the difference between the ionic and charge-transfer energy defects.
    double const exchange = kB *
        (43. * (d[1] * n[Dp] * n[H] - d[0] * n[D] * n[Hp]) +
            462. * (d[2] * n[Dp] * n[H2] - d[3] * n[HD] * n[Hp]) +
            419. * (d[4] * n[D] * n[H2] - d[5] * n[HD] * n[H]));
    // Glover & Savin (2009), molecular formation heating. Apply the HD
    // binding-energy shift to associative detachment on deuterium as well.
    double const formation = thermalization(n, t) *
            (eV * n[H] * std::fma(1.83 * k[9], n[H2p], 3.73 * k[7] * n[Hm]) +
                (3.73 * eV + 419. * kB) * d[6] * n[D] * n[Hm]) +
        4.48 * eV * n[H] * n[H] * (rates.threeH * n[H] + rates.threeH2 * n[H2]);

    // Ripamonti & Abel (2004). Density-only escape probability and
    // collision-induced emission for dense, predominantly molecular gas.
    double const rho = mH *
        (n[H] + n[Hp] + n[Hm] + 2. * (n[H2] + n[H2p] + n[D] + n[Dp]) + 3. * n[HD] +
            4. * (n[He] + n[Hep] + n[Hepp]));
    double cie = 0.;
    if (rho > 1.34e-14) {
        base.lines *= std::pow(rho / 1.34e-14, -0.45);
        double const tau = std::pow(rho / 3.3e-8, 2.8);
        double const temp = std::min(t, 1.e4);
        cie =
            0.054 * rho * (2. * mH * n[H2]) * temp * temp * temp * temp * (-std::expm1(-tau) / tau);
    }
    ThermalRates q{base, lines.deuterium, exchange, formation, cie};
#ifndef NDEBUG
    if (!std::isfinite(q.net()))
        throw std::overflow_error("Modern thermal source overflow");
#endif
    return q;
}

Network::Network(chemistry::Composition const& composition) {
    constexpr std::array<std::string_view, massive> names{
        "H", "H+", "H-", "H2", "H2+", "He", "He+", "He++", "D", "D+", "HD"};
    constexpr double amu = PhysicalConstants::atomicMass<double>();    // g, CODATA 2022
    if (composition.size() != names.size()) {
        throw std::invalid_argument("Abel chemistry requires eleven transported species");
    }
    for (std::size_t s = 0; s < names.size(); ++s) {
        auto const particle = chemistry::Particle::parse(names[s]);
        for (unsigned char i = 0; i < names.size(); ++i) {
            auto const slot = composition[i];
            if (slot.size() == 1 && slot[0].particle == particle) {
                index_[s] = i;
                mass_[s] = amu * particle.mass();
                break;
            }
        }
        if (mass_[s] == 0.) {
            throw std::invalid_argument(
                "Abel chemistry requires one pure field for each H/He/D species");
        }
    }
}

Densities Network::densities(std::span<double const> species, std::size_t cell) const {
    std::size_t const cells = species.size() / massive;
    if (species.size() % massive != 0 || cell >= cells) {
        throw std::invalid_argument("Invalid Abel species planes or cell");
    }
    Densities n{};
    for (std::size_t s = 0; s < massive; ++s) {
        n[particleIndex(s)] = species[index_[s] * cells + cell] / mass_[s];
    }
    n[electron] = n[Hp] + n[H2p] + n[Hep] + 2. * n[Hepp] + n[Dp] - n[Hm];
    if (!std::ranges::all_of(n, [](double x) { return x >= 0. && std::isfinite(x); })) {
        throw std::invalid_argument("Invalid Abel density or negative free electron count");
    }
    return n;
}

double Network::react(std::span<double, massive> partial, double internal, double gamma,
    double seconds, Environment const& field, double tolerance) const {
    return react(partial, internal, detail::ThermalStep(gamma, seconds, field, tolerance));
}

double Network::react(std::span<double, massive> partial, double internal,
    detail::ThermalStep const& step) const {
    auto const initial = densities(partial, 0);
    auto n = initial;
    double energy = internal;
    step.advance(n, energy);
    for (std::size_t s = 0; s < massive; ++s) {
        auto const i = particleIndex(s);
        if (n[i] != initial[i])
            partial[index_[s]] = n[i] * mass_[s];
    }
    return energy - internal;
}

}    // namespace abel::modern
