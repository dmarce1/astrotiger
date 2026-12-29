// Optional collisional heat exchange, split from momentum and radiation.
#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include "constants.hpp"
#include "dust.hpp"

namespace dust {

// Muley et al. (2026), Eqs. 8 and 10, with subsonic Epstein stopping.
// Freeze only the gas thermal speed. Simultaneously update all temperatures
// sharing a coarse cell, including when some gas patches have been refined.
template <class Gas>
class Collisions {
    using Cell = typename Hydro<Gas>::Cell;
    using Euler = typename Gas::State;
    Hydro<Gas> overlap_;
    std::vector<double> cv_;
    long double gasCv_, coefficient_;

    // Integrated conductance between leaves i and j, per coarse volume,
    // factors as K (V_i rho_i speed_i) (V_j rho_j / column_j). Keep the
    // volume fractions V outside the per-leaf temperature equations.
    struct Reservoir {
        long double rate, capacity, energy;

        long double next(long double scale, long double target) const {
            long double const z = scale * rate / capacity;
            return (energy + z * (capacity * target)) / (1 + z);
        }
    };

    Reservoir gas(Cell const& g) const {
        long double const rho = g.rho;
        return {rho * g.speed(), rho * gasCv_, g.internal};
    }

    Reservoir dust(State const& u, std::size_t k) const {
        long double const rho = u.rho;
        return {rho / overlap_.rates_.column(k), rho * cv_[k], u.thermal};
    }

    static void setGas(Cell const& g, double next, bool publish) {
        if (next == g.internal) return;
        // Subtract the old heat first to retain a small remaining energy
        // after strong cooling. Synchronize the mean dual-energy tracer.
        double const total = (g.u[4][0][g.i] - g.internal) + next;
        if (!(next > 0 && std::isfinite(next) && std::isfinite(total)))
            throw std::range_error("Unrepresentable gas energy after thermal collisions");
        if (publish) {
            g.u[4][0][g.i] = total;
            g.u[5][0][g.i] = Euler::entropyTracer(next);
        }
    }

    static void setDust(State& u, double next, bool publish) {
        if (!(next >= 0 && std::isfinite(next)))
            throw std::range_error("Unrepresentable dust energy after thermal collisions");
        if (publish) u.thermal = next;
    }

    // Eliminate each fine grain temperature against the same new gas
    // temperature. Only the fraction z/(1+z) of its heat capacity enters.
    void coarseGas(Cell const& g, auto const& visit, long double K, bool publish) const {
        auto const gasCell = gas(g);
        long double const scale = K * gasCell.rate;
        long double energy = gasCell.energy, capacity = gasCell.capacity;
        visit([&](State const& u, std::size_t k, double volume, Vector&) {
            auto const d = dust(u, k);
            long double const z = scale * d.rate / d.capacity;
            long double const weight = volume * (z / (1 + z));
            energy += weight * d.energy;
            capacity += weight * d.capacity;
        });
        long double const target = energy / capacity;
        visit([&](State& u, std::size_t k, double, Vector&) {
            setDust(u, double(dust(u, k).next(scale, target)), publish);
        });
        setGas(g, double(gasCell.capacity * target), publish);
    }

    // The new rate-weighted mean X of a phase depends only on the new
    // partner mean Y: (a+b) X = e + b Y. Retain a directly even if the
    // stiff relaxation fraction has rounded to one.
    struct Mean {
        long double a = 0, b = 0, e = 0;

        void add(Reservoir r, long double scale, double volume) {
            long double const z = scale * r.rate / r.capacity;
            long double const weight = volume * r.rate / (1 + z);
            a += weight;
            b += weight * z;
            e += weight * (r.energy / r.capacity);
        }

        long double solve(Mean const& other) const {
            long double const sum = other.a + other.b;
            return (e * sum + b * other.e) / (a * sum + b * other.a);
        }
    };

    void coarseDust(std::span<State> bins, auto const& visit, long double K, bool publish) const {
        long double scaleGas = 0;
        for (std::size_t k = 0; k < bins.size(); ++k)
            scaleGas += dust(bins[k], k).rate;
        if (!scaleGas) return;
        scaleGas *= K;
        Mean gasMean, dustMean;
        visit([&](Cell const& g, double volume, auto const&) {
            gasMean.add(gas(g), scaleGas, volume);
        });
        long double const scaleDust = K * (gasMean.a + gasMean.b);
        for (std::size_t k = 0; k < bins.size(); ++k)
            if (bins[k].rho) dustMean.add(dust(bins[k], k), scaleDust, 1.);
        long double const dustTarget = gasMean.solve(dustMean);
        long double const gasTarget = dustMean.solve(gasMean);
        visit([&](Cell const& g, double, auto const&) {
            setGas(g, double(gas(g).next(scaleGas, gasTarget)), publish);
        });
        for (std::size_t k = 0; k < bins.size(); ++k)
            if (bins[k].rho)
                setDust(bins[k], double(dust(bins[k], k).next(scaleDust, dustTarget)), publish);
    }

public:
    Collisions(Gas& gas, Mesh& mesh, std::span<Grain const> grains, std::span<double const> cv,
        double mu, double accommodation)
      : overlap_(gas, mesh, grains), cv_(cv.begin(), cv.end()) {
        if (!(mu > 0 && std::isfinite(mu) && accommodation >= 0 && accommodation <= 1 &&
                cv.size() == mesh.bins()))
            throw std::invalid_argument("Invalid gas-dust thermal coupling");
        for (double c : cv)
            if (!(c > 0 && std::isfinite(c)))
                throw std::invalid_argument("Invalid grain heat capacity");
        auto const units = getCodeConstants();
        long double const specific = units.kB / (static_cast<long double>(mu) * units.amu);
        gasCv_ = specific / Euler::kGammaMinusOne;
        if (!(gasCv_ > 0 && std::isfinite(gasCv_)))
            throw std::invalid_argument("Invalid gas heat capacity");
        coefficient_ = 1.5L * accommodation * specific * std::sqrt(8. / std::numbers::pi);
    }

    void exchange(double dt) {
        if (!(dt >= 0 && std::isfinite(dt)) || cv_.size() != overlap_.mesh_.bins())
            throw std::invalid_argument("Invalid collision interval or changed dust bins");
        if (!dt || !coefficient_) return;
        for (std::size_t i = 0; i < overlap_.mesh_.size(); ++i)
            for (auto const& u : overlap_.mesh_.cell(i)) validate(u);
        long double const K = coefficient_ * dt;
        // Preflight all means before writing either mesh. Replay the
        // reduction to avoid another array of every gas and grain energy.
        for (bool publish : {false, true}) {
            overlap_.groups([&](Cell const& g, bool, auto const& visit) {
                coarseGas(g, visit, K, publish);
            }, [&](std::span<State> bins, auto const& visit) {
                coarseDust(bins, visit, K, publish);
            });
        }
    }
};

}    // namespace dust
