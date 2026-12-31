// Non-equilibrium atomic hydrogen for the 21 eV normal-star group.
// All energies in the rate solve are eV per hydrogen nucleus.
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>

#include "physical_constants.hpp"
#include "amr_stellar_feedback.hpp"
#include "star_formation.hpp"

namespace star_formation::hydrogen {

inline constexpr double photon = 21.;
inline constexpr double threshold = 13.6;
inline constexpr double excess = photon - threshold;
inline constexpr double boltzmann = PhysicalConstants::boltzmannEv<double>();    // eV/K
// Verner H I fit at 21 eV (Enzo FindCrossSection.C), cm^2.
inline constexpr double crossSection = 1.93017177413e-18;

struct Rates {
    double collision, recombination;    // cm^3/s
    double neutralCooling, ionCooling;    // eV cm^3/s
};

// Hydrogen terms from Enzo calc_rates.F. Case B assumes local
// reabsorption of photons from recombinations to the ground state.
inline Rates rates(double kelvin) {
    double const t = std::clamp(kelvin, 1., 1.e8);
    double const ev = t * boltzmann;
    double const root = std::sqrt(t);
    double const x = std::log(ev);
    double const ion = ev <= .8 ? 0. :
        std::exp(-32.71396786375 + x * (13.53655609057 + x * (-5.739328757388 +
            x * (1.563154982022 + x * (-.2877056004391 + x * (.03482559773737 +
            x * (-.00263197617559 + x * (.0001119543953861 - x * 2.039149852002e-6))))))));
    double const rec = 4.881357e-6 / (t * root) *
        std::pow(1 + 114.813 * std::pow(t, -.407), -2.242);
    double const excitation = 7.5e-19 * std::exp(-118348 / t) / (1 + std::sqrt(t / 1.e5));
    double const recombination = 8.7e-27 * root * std::pow(t / 1000., -.2) /
        (1 + std::pow(t / 1.e6, .7));
    double const gaunt = 5.5 - std::log10(t);
    double const freeFree = 1.43e-27 * root * (1.1 + .34 * std::exp(-gaunt * gaunt / 3));
    constexpr double erg = PhysicalConstants::electronVolt<double>();
    // Continue the cooling to zero below the table floor.
    return {ion, rec, threshold * ion + excitation / erg,
        (recombination + freeFree) * std::min(kelvin, 1.) / erg};
}

struct Fractions {
    double neutral, ionized, absorbed;
};

// Coupled backward rate balance with exponential photon attenuation.
// z is the new neutral fraction, x = 1-z. Every lost photon makes
// one ion, including atoms that recombine during this same step.
// z - z0 + a*x*z - b*x*x + q*(1-exp(-tau*z)) = 0
// The residual is concave. Starting from the all-photons-absorbed
// lower bound, Newton approaches the physical root from below.
inline Fractions balance(double z0, double x0, double a, double b, double q, double tau) {
    if (!x0 && (!q || !tau)) return {1., 0., 0.};
    auto const discriminant = [&](double ions) {
        return std::sqrt((1 - a) * (1 - a) + 4 * (a + b) * ions);
    };
    double z = q >= z0 + b ? 0. :
        2 * (z0 + b - q) / (1 + a + 2 * b + discriminant(x0 + q));
    double loss = 0;
    if (q) {
        for (int iteration = 0; iteration < 64; ++iteration) {
            loss = -std::expm1(-tau * z);
            if (loss == 1) break;
            double const x = 1 - z;
            double const residual = (z - z0) + x * (a * z - b * x) + q * loss;
            double const slope = 1 + a * (x - z) + 2 * b * x + q * (1 - loss) * tau;
            if (residual >= 0 || slope <= 0) break;
            double const next = std::min(1., z - residual / slope);
            if (next == z) break;
            z = next;
        }
    }
    if (z < .5) return {z, 1 - z, loss};
    // Solve the complementary quadratic to retain trace electrons.
    double const ions = x0 + q * loss;
    double const root = discriminant(ions);
    double const x = a >= 1 ? (root + (a - 1)) / (2 * (a + b)) : 2 * ions / (root + (1 - a));
    return {1 - x, x, loss};
}

struct Solution {
    Fractions fractions;
    double thermal;
};

// Solve the thermal equation at the same temperature as the reaction
// rates. Bracket from the old temperature, then use safeguarded secants.
// No explicit cooling-time restriction or per-cell work arrays.
inline Solution evolve(double z0, double x0, double energy, double particles,
    double gammaMinusOne, double densityTime, double photons, double tau) {
    double const cv = boltzmann / gammaMinusOne;
    Solution state{};
    auto const residual = [&](double t) {
        auto const k = rates(t);
        state.fractions = balance(z0, x0, densityTime * k.collision,
            densityTime * k.recombination, photons, tau);
        auto const [z, x, loss] = state.fractions;
        double const cooling = densityTime * x * (z * k.neutralCooling + x * k.ionCooling);
        state.thermal = cv * t * (particles + x);
        return (state.thermal - energy) + (cooling - excess * photons * loss);
    };
    double hi = energy / (cv * (particles + x0));
    double top = residual(hi);
    if (top == 0) return state;
    double lo = 0., bottom = -energy;
    if (top < 0) {
        // A nearly transparent cell can have a huge photon reservoir.
        // Expand only until we bracket the local thermal balance.
        double const bound = (energy + excess * photons) / (cv * particles);
        do {
            lo = hi;
            bottom = top;
            hi = std::min(bound, 2 * hi + 1);
            top = residual(hi);
        } while (top < 0 && hi < bound);
        if (top <= 0) return state;
    } else {
        bottom = residual(0.);
    }
    for (int iteration = 0; iteration < 128; ++iteration) {
        double const fraction = -bottom / (top - bottom);
        // Every other iteration halves the bracket even near a stiff rate cutoff.
        double const trial = lo + (hi - lo) * (iteration % 2 ? .5 : fraction);
        double const f = residual(trial);
        if (std::abs(f) <= 2.e-13 * state.thermal || hi - lo < 2.e-13 * trial) return state;
        if (f > 0) {
            hi = trial;
            top = f;
        } else {
            lo = trial;
            bottom = f;
        }
    }
    assert(false && "Stellar hydrogen thermal bracket did not converge");
    return state;
}

// Convert the same proportion of every donor mode. This preserves
// the total hydrogen polynomial even in a nearly exhausted donor.
inline void convert(auto &field, std::size_t i, Fractions result) {
    auto &neutral = field.density[i];
    auto &ion = field.density[field.cells + i];
    double const total = neutral + ion;
    double const nextNeutral = result.neutral * total;
    double const nextIon = result.ionized * total;
    bool const ionizing = nextNeutral < neutral;
    double const donor = ionizing ? neutral : ion;
    if (donor && !field.higher.empty()) {
        double const keep = std::min(1., (ionizing ? nextNeutral : nextIon) / donor);
        auto const modes = field.higher.size() / field.density.size();
        for (std::size_t m = 0; m < modes; ++m) {
            auto &a = field.higher[m * field.cells + i];
            auto &b = field.higher[(m + modes) * field.cells + i];
            auto &from = ionizing ? a : b;
            auto &to = ionizing ? b : a;
            to += (1 - keep) * from;
            from *= keep;
        }
    }
    neutral = nextNeutral;
    ion = nextIon;
}

// Local source, co-partitioned with the gas. Even in darkness, an
// initially ionized parcel recombines and cools.
template <class Mesh>
void advance(Mesh &mesh, auto &light, Feedback const &source, auto const &composition,
    double dt, double ratio, double floor, bool pressure) {
    double const densityTime = source.hydrogenNumber * (dt * source.seconds);
    double const depth = densityTime * (crossSection * PhysicalConstants::speedOfLight<double>() / ratio);
    double const photonScale = ratio / photon;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto &fields = mesh.state(p);
        auto &field = mesh.speciesField(p);
        auto &cells = light.state(p);
        for (std::size_t i = 0; i < cells.size(); ++i) {
            auto &u = cells[i];
            double const neutral = field.density[i], ion = field.density[field.cells + i];
            if (!ion && u[3] <= floor) continue;
            double const hydrogen = neutral + ion;
            if (hydrogen <= 0) continue;
            double particles = 1;
            for (std::size_t s = 2; s < composition.size(); ++s)
                particles += (field.density[s * field.cells + i] / hydrogen) *
                    (composition.abundances(s).particles / composition.abundances(0).particles);
            double const unit = hydrogen * source.electronVolt;
            double const photons = photonScale * std::max(0., u[3] - floor) / unit;
            typename Mesh::State gas;
            for (int f = 0; f < 6; ++f) gas[f] = fields[f][0][i];
            double const rho = gas[3];
            double const energy = gas.recoverInternalEnergy(gas.energyResidual(1 / rho));
            auto const result = evolve(neutral / hydrogen, ion / hydrogen, energy / unit, particles,
                Mesh::State::kGammaMinusOne, densityTime * hydrogen, photons, depth * hydrogen);
            convert(field, i, result.fractions);
            detail::absorb(fields, i, u, result.fractions.absorbed, floor,
                pressure ? ratio / source.lightSpeed : 0.);
            double const thermal = result.thermal * unit;
            double kinetic = 0;
            for (int d = 0; d < 3; ++d)
                kinetic += fields[d][0][i] * fields[d][0][i];
            fields[4][0][i] = thermal + .5 * kinetic / rho;
            fields[5][0][i] = Mesh::State::entropyTracer(thermal);
        }
    }
}

}    // namespace star_formation::hydrogen
