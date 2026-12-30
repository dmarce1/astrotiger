// Updated primordial chemistry. Number densities are particles per cm^3.
#pragma once

#include <array>
#include <cstddef>
#include <span>

#include "abel.hpp"

namespace abel::modern {

// Keep the first nine indices identical to the Abel model, including electrons.
enum : unsigned char { D = abel::count, Dp, HD, count };
constexpr std::size_t massive = count - 1;
using Densities = std::array<double, count>;

struct Rates {
    abel::Rates base;
    std::array<double, 7> deuterium{};     // Grackle k50..56 in cm^3/s
    double hdDissociation = 0.;            // HD Solomon process, s^-1
    double threeH = 0., threeH2 = 0.;      // H + H + (H or H2) in cm^6/s
    double ionizeH = 0., ionizeHe = 0.;    // H + (H or He) in cm^3/s
};

Rates rates(double kelvin, Densities const& n, PhotoRates const& photo = {});
Rates shieldedRates(double kelvin, Densities const& n, Environment const& field);
Densities source(Densities const& n, Rates const& k);

struct Lines {
    double hydrogen, deuterium;    // H2 and HD, erg cm^-3 s^-1
};

Lines lineCooling(Densities const& n, double kelvin, double redshift);
double thermalization(Densities const& n, double kelvin);

struct ThermalRates {
    abel::ThermalRates base;
    double hdLines, exchange, formationHeating, collisionInduced;
    double net() const {
        return base.net() - hdLines + exchange + formationHeating - collisionInduced;
    }
};

ThermalRates thermalRates(Densities const& n, double kelvin, Environment const& field = {});
void advanceThermal(Densities& n, double& internal, double gamma, double seconds,
    Environment const& field = {}, double tolerance = 1.e-4);

// Eleven massive species in transport order. Infer the electrons from charge.
class Network {
public:
    explicit Network(chemistry::Composition const& composition);
    Densities densities(std::span<double const> species, std::size_t cell) const;
    double react(std::span<double, massive> partial, double internal, double gamma, double seconds,
        Environment const& field, double tolerance) const;
    double react(std::span<double, massive> partial, double internal,
        detail::ThermalStep const& step) const;

private:
    std::array<unsigned char, massive> index_{};
    std::array<double, massive> mass_{};
};

}    // namespace abel::modern
