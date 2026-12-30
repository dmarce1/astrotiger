// Local 1D finite-volume problem in cgs, using OctoII's Helmholtz HLLC flux
// and nuclear network. No external energy or momentum input after t = 0.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <helmholtz/eos.hpp>

#include "detonation.hpp"
#include "helmholtz_state.hpp"
#include "nuclear.hpp"

namespace detonation {

enum class Start { gradient, slab };
enum class Fuel { carbonOxygen, helium, polluted };

struct Problem {
    Fuel fuel;
    Start start;
    double radius; // Half width of the disturbance, cm
    int zones;     // Finest cells per radius
    double cfl = 0.6;
    Policy policy{};
    bool adaptive = false;
    bool reactions = true;
    bool mask = true; // Disable source suppression independently of shock detection.
    int interface = 0; // Fixed fine-to-coarse transition in R, zero for none.
    int extent = 12; // Domain length in R.

    bool carbon() const { return fuel == Fuel::carbonOxygen; }
    double density() const { return carbon() ? 1.e7 : 1.e6; }
    double ambient() const {
        return start == Start::slab ? 2.e8 : (carbon() ? 1.e9 : 1.e7);
    }
    double temperature(double x) const {
        if (x >= radius)
            return ambient();
        if (start == Start::slab)
            return carbon() ? 3.5e9 : 2.e9;
        return std::lerp(carbon() ? 2.4e9 : 1.e9, ambient(), x / radius);
    }
    nuclear::Fractions mixture() const {
        return nuclear::fuel(chemistry::Composition::parse(carbon() ?
            "{{0.5,C-12},{0.5,O-16}}" : (fuel == Fuel::helium ?
                "He-4" : "{{0.9,He-4},{0.05,C-12},{0.05,O-16}}")));
    }
    void validate() const {
        policy.validate();
        if (!(radius > 0 && radius <= 1.e11 && radius >= 1.e-4 && zones >= 6 &&
                zones <= 1000000 && zones % 2 == 0 &&
                extent >= 12 && extent <= 100 && interface >= 0 && interface < extent &&
                !(interface && adaptive) && cfl >= 1.e-4 && cfl <= 0.8))
            throw std::invalid_argument("Check radius, even zones per radius and CFL");
    }
};

inline std::size_t isotope(unsigned z, unsigned a) {
    auto const &ids = nuclear::isotopes();
    auto const it = std::ranges::find(ids, chemistry::Nuclide{z, a});
    if (it == ids.end())
        throw std::invalid_argument("Fuel or ash missing from network");
    return it - ids.begin();
}

inline helmholtz::Composition plasma(nuclear::Fractions const &x) {
    double ions = 0, electrons = 0;
    auto const &ids = nuclear::isotopes();
    for (std::size_t s = 0; s < x.size(); ++s) {
        double const y = x[s] / ids[s].A;
        ions += y;
        electrons += y * ids[s].Z;
    }
    return {1 / ions, electrons / ions};
}

struct Zone {
    using State = HelmholtzState<double, 1>;
    State u{}; // momentum, mass and total energy per volume
    State::Closure gas{};
    nuclear::Fractions x{};
    double original = 0; // advected mass fraction of material initially inside R
    double released = 0; // advected cumulative nuclear heat per gram
    double temperature = 0;
    int index = 0, width = 1; // in finest cells
    bool veto = false;

    double rho() const { return u[1]; }
    double speed() const { return u[0] / rho(); }
    double internal() const { return (u[2] - 0.5 * u[0] * speed()) / rho(); }
    double center() const { return index + 0.5 * width; }

    void close(helmholtz::Eos const &eos, bool invert) {
        auto const mix = plasma(x);
        if (invert)
            temperature = eos.temperature_from_energy(rho(), internal(), mix, temperature);
        auto const result = eos.evaluate({temperature, rho(), mix.abar, mix.zbar});
        gas = {result.total.pressure.value, result.response.newtonian_sound_speed};
#ifndef NDEBUG
        assert(gas.pressure > 0 && gas.sound > 0);
        assert(*std::ranges::min_element(x) >= 0);
        assert(std::abs(std::accumulate(x.begin(), x.end(), 0.) - 1) < 1.e-12);
        assert(original >= -1.e-12 && original <= 1 + 1.e-12);
#endif
    }
};

struct Totals {
    double mass = 0, momentum = 0, energy = 0, marker = 0, heat = 0;
};

class Planar {
    Problem const problem;
    helmholtz::Eos eos;
    nuclear::Network network;
    std::size_t const helium = isotope(2, 4), carbon = isotope(6, 12);
    std::vector<Zone> cells, work;
    std::vector<unsigned char> tags;
    double const dx;
    Totals initial{}, loss{};
    double source = 0;

    static bool jump(Zone const &a, Zone const &b) {
        return shock(a.gas.pressure, b.gas.pressure, a.speed(), b.speed());
    }

    // Conservative restriction. Children share equal volumes. The specific
    // tracers, unlike the Euler densities, require mass weights.
    void restrictPair(Zone &a, Zone const &b) const {
        double const w = b.rho() / (a.rho() + b.rho());
        for (std::size_t s = 0; s < a.x.size(); ++s)
            a.x[s] = std::lerp(a.x[s], b.x[s], w);
        a.original = std::lerp(a.original, b.original, w);
        a.released = std::lerp(a.released, b.released, w);
        for (int k = 0; k < 3; ++k)
            a.u[k] = 0.5 * (a.u[k] + b.u[k]);
        a.width = 2;
        a.close(eos, true);
    }

    // One level, ratio two. Regrid only between complete steps. A two-parent
    // buffer lets the shock enter already refined, initially cold fuel.
    void adapt() {
        std::ranges::fill(tags, 0);
        for (std::size_t i = 0; i < cells.size(); ++i) {
            auto const &a = cells[i];
            if (!problem.policy.hot(a.temperature, a.x[helium], a.x[carbon]) &&
                !(i && jump(cells[i - 1], a)) &&
                !(i + 1 < cells.size() && jump(a, cells[i + 1])))
                continue;
            auto const j = a.index / 2;
            std::fill(tags.begin() + std::max(0, j - 2),
                tags.begin() + std::min(int(tags.size()), j + 3), 1);
        }
        work.clear();
        for (std::size_t i = 0; i < cells.size(); ++i) {
            auto const &a = cells[i];
            work.push_back(a);
            if (tags[a.index / 2]) {
                if (a.width == 2) {
                    work.back().width = 1;
                    work.push_back(a);
                    ++work.back().index;
                    work.back().width = 1;
                    ++splits;
                }
            } else if (a.width == 1) {
                restrictPair(work.back(), cells[++i]);
                ++joins;
            }
        }
        cells.swap(work);
    }

    // One HLLC solve per face, including mixed faces. Advect mass fractions
    // with the same signed transfer as the gas. The reflecting wall does no
    // work. Its momentum impulse and the open boundary enter the budget.
    void transport(double dt) {
        work.resize(cells.size());
        auto wall = cells.front().u;
        wall[0] = -wall[0];
        auto left = solveRiemannProblem(wall, cells.front().u, 0,
            cells.front().gas, cells.front().gas);
        left[1] = left[2] = 0;
        loss.momentum -= dt * left[0];
        for (std::size_t i = 0; i < cells.size(); ++i) {
            auto const &a = cells[i];
            auto const &b = cells[std::min(i + 1, cells.size() - 1)];
            auto const right = solveRiemannProblem(a.u, b.u, 0, a.gas, b.gas);
            auto &out = work[i];
            out = a;
            double const ratio = dt / (a.width * dx);
            for (int k = 0; k < 3; ++k)
                out.u[k] += ratio * (left[k] - right[k]);
            if (!(out.rho() > 0 && out.internal() > 0))
                throw std::domain_error("Inadmissible hydro update");
            double const l = ratio * std::max(left[1], 0.) / out.rho();
            double const r = -ratio * std::min(right[1], 0.) / out.rho();
            auto const &prev = cells[i ? i - 1 : i];
            auto advect = [&](double c, double minus, double plus) {
                return c + l * (minus - c) + r * (plus - c);
            };
            for (std::size_t s = 0; s < a.x.size(); ++s)
                out.x[s] = advect(a.x[s], prev.x[s], b.x[s]);
            out.original = advect(a.original, prev.original, b.original);
            out.released = advect(a.released, prev.released, b.released);
            if (left != right || l > 0 || r > 0)
                out.close(eos, true);
            out.veto = false;
            if (i && jump(work[i - 1], out))
                work[i - 1].veto = out.veto = true;
            left = right;
        }
        loss.mass += dt * left[1];
        loss.momentum += dt * left[0];
        loss.energy += dt * left[2];
        loss.marker += dt * left[1] * cells.back().original;
        loss.heat += dt * left[1] * cells.back().released;
        cells.swap(work);
    }

    void react(double dt) {
        nuclear::Fractions scratch;
        for (auto &a : cells) {
            if (a.veto && problem.mask) {
                ++suppressed;
                continue;
            }
            // Cold fuel cutoff is below both refinement triggers. The
            // hydro step always recovers the temperature before this gate.
            if (a.temperature < (problem.carbon() ? 1.1e9 : 2.1e8))
                continue;
            double t = a.temperature;
            auto const result = burn(dt, dt * a.gas.sound / (a.width * dx),
                problem.policy.fraction, false, 1, a.internal(), a.x, scratch,
                [&](double duration, auto x) {
                    auto const z = network.burn(a.rho(), a.temperature, duration, x);
                    t = z.temperature;
                    return z.specificHeatRelease;
                });
            if (result.elapsed < dt) {
                ++limited;
                minRatio = std::min(minRatio, result.elapsed / dt);
            }
            a.released += result.heat;
            source += result.heat * a.rho() * (dx * a.width);
            a.u[2] += result.heat * a.rho();
            a.temperature = t;
            a.close(eos, false);
        }
    }

    Totals totals() const {
        Totals result = loss;
        for (auto const &a : cells) {
            double const volume = dx * a.width;
            result.mass += volume * a.rho();
            result.momentum += volume * a.u[0];
            result.energy += volume * a.u[2];
            result.marker += volume * a.rho() * a.original;
            result.heat += volume * a.rho() * a.released;
        }
        return result;
    }

public:
    double time = 0, minRatio = 1;
    std::size_t steps = 0, splits = 0, joins = 0, suppressed = 0, limited = 0;
    Zone::State::Closure ambient;

    explicit Planar(Problem p) : problem(p), dx((p.validate(), p.radius / p.zones)) {
        auto const x = problem.mixture();
        auto const mix = plasma(x);
        Zone a;
        a.x = x;
        a.u[1] = problem.density();
        if (p.adaptive)
            tags.resize(p.extent * p.zones / 2);
        for (int j = 0; j < p.extent * p.zones; j += a.width) {
            a.index = j;
            a.original = j < p.zones;
            a.width = (p.adaptive && !a.original) ||
                (p.interface && j >= p.interface * p.zones) ? 2 : 1;
            if (j <= p.zones) {
                a.temperature = p.temperature(a.center() * dx);
                auto const z = eos.evaluate({a.temperature, a.rho(), mix.abar, mix.zbar});
                a.u[2] = a.rho() * z.total.energy.value;
                a.gas = {z.total.pressure.value, z.response.newtonian_sound_speed};
            }
            cells.push_back(a);
        }
        ambient = a.gas;
        initial = totals();
    }

    std::span<Zone const> profile() const { return cells; }
    double spacing() const { return dx; }
    double nuclearHeat() const { return source; }

    Totals errors() const {
        auto const out = totals();
        return {(out.mass - initial.mass) / initial.mass, out.momentum / (initial.mass * ambient.sound),
            (out.energy - initial.energy - source) / initial.energy,
            (out.marker - initial.marker) / initial.marker, (out.heat - source) / initial.energy};
    }

    // First-order Godunov splitting. Advance the physical time only after
    // the complete sweep. Any EOS/network failure invalidates the run.
    void step(bool allowBurn = true) {
        if (problem.adaptive && steps % 2 == 0)
            adapt();
        double rate = 0;
        for (auto const &a : cells)
            rate = std::max(rate, (std::abs(a.speed()) + a.gas.sound) / a.width);
        double const dt = problem.cfl * dx / rate;
        if (!(time + dt > time))
            throw std::runtime_error("Planar timestep stalled");
        transport(dt);
        if (problem.reactions && allowBurn)
            react(dt);
        time += dt;
        ++steps;
    }
};

}    // namespace detonation
