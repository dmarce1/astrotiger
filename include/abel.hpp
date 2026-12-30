// Low-density primordial chemistry, Abel et al. (1997), Appendix A.
#pragma once

#include <array>
#include <cstddef>
#include <span>

#include "chemistry.hpp"

namespace abel {

enum Species : unsigned char { H, Hp, Hm, H2, H2p, He, Hep, Hepp, electron, count };
using Densities = std::array<double, count>;    // cm^-3

// Each array follows the reaction numbers in the paper, starting at index zero.
using PhotoRates = std::array<double, 9>;    // k20..k28, s^-1
struct Rates {
    std::array<double, 19> collision{};    // k1..k19, cm^3/s
    PhotoRates photo{};
};

struct PhotonBin {
    double energy;    // representative photon energy, eV
    double flux;      // angle- and bin-integrated photon flux, cm^-2 s^-1
};

struct Environment {
    PhotoRates photo{};
    std::array<double, 4> heating{};    // erg/s per H, He, He+, H2
    double redshift = 0.;
    double shieldingLength = 0.;    // cm, modern LW column, zero for optically thin
};

namespace detail {
// A DG patch shares the radiation field, equation of state and time interval.
// The referenced field must remain unchanged for the duration of the step.
struct ThermalStep {
    double const gamma, seconds, tolerance;
    Environment const& field;
    ThermalStep(double gamma, double seconds, Environment const& field, double tolerance);

    template <class State>
    void advance(State& n, double& internal) const;
};
}    // namespace detail

// The Solomon rate uses the specific energy flux at 12.87 eV (erg/cm^2/s/Hz).
Environment environment(std::span<PhotonBin const> bins, double lymanWernerFlux,
    double orthoParaRatio, double redshift = 0.);
PhotoRates photoRates(
    std::span<PhotonBin const> bins, double lymanWernerFlux, double orthoParaRatio);
Rates rates(double kelvin, PhotoRates const& photo = {});
Densities source(Densities const& n, Rates const& k);    // cm^-3 s^-1

// Advance all nine number densities with fixed rate coefficients.
Densities advance(Densities n, Rates const& k, double seconds, double tolerance = 1.e-4);

// Volume rates in erg cm^-3 s^-1. Positive Compton means cooling.
struct ThermalRates {
    double excitation, ionization, recombination, bremsstrahlung, compton;
    double lines, formation, dissociation, detachment, photoheating;

    double net() const {
        return photoheating -
            (excitation + ionization + recombination + bremsstrahlung + compton + lines +
                formation + dissociation + detachment);
    }
};

ThermalRates thermalRates(Densities const& n, double kelvin, Environment const& field = {});

// Evolve abundances and internal energy density (erg/cm^3) together at fixed volume.
void advanceThermal(Densities& n, double& internal, double gamma, double seconds,
    Environment const& field = {}, double tolerance = 1.e-4);

// Bind once per run to the eight massive species in any order. Densities are
// species-major partial mass densities in g/cm^3. Electrons follow charge balance.
class Network {
public:
    explicit Network(chemistry::Composition const& composition);
    Densities densities(std::span<double const> species, std::size_t cell) const;
    void advance(std::span<double> species, std::size_t cell, Rates const& k, double seconds,
        double tolerance = 1.e-4) const;

    double react(std::span<double, electron> partial, double internal, double gamma, double seconds,
        Environment const& field, double tolerance) const;
    double react(std::span<double, electron> partial, double internal,
        detail::ThermalStep const& step) const;

private:
    std::array<unsigned char, electron> index_{};
    std::array<double, electron> mass_{};
};

}    // namespace abel
