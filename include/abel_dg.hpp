// Split Abel chemistry on the same volume quadrature as Newtonian DG transport.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>

#include "abel.hpp"
#include "abel_modern.hpp"
#include "euler_state.hpp"
#include "options.hpp"
#include "species.hpp"

namespace abel {

namespace dg_detail {

    // Resolve the transport layout once per patch. Neither a deuterium
    // buffer nor a network-selection branch is needed in the original kernel.
    decltype(auto) withNetwork(auto const& apply) {
        auto const& a = getOptions().abel;
        if (a.modern) {
            if (a.modernNetwork)
                return apply.template operator()<modern::massive>(*a.modernNetwork);
        } else if (a.network) {
            return apply.template operator()<electron>(*a.network);
        }
        throw std::invalid_argument("Missing Abel hydro network");
    }

    // Hydro stores a^3 rho and a^5 E. Convert only the source inputs
    // and increments. Expansion cooling is already in the Euler variables.
    struct Units {
        double density, energy;

        explicit Units(double scale) {
            auto const& h = getOptions().hydro;
            density = h.densityUnit;
            energy = density * (h.velocityUnit * h.velocityUnit);
            if (scale != 1.) {
                double const a2 = scale * scale;
                density /= a2 * scale;
                energy /= a2 * a2 * scale;
            }
        }
    };
    template <int N>
    double node(double density, double internal, detail::ThermalStep const& step,
        std::span<double, N> partial, auto const& network, Units const& units) {
        double const rhoUnit = units.density;
        double const energyUnit = units.energy;
        if (
#ifndef NDEBUG
            !std::isfinite(density) ||
#endif
            !(density > 0.))
            throw std::invalid_argument("Invalid Abel hydro density");
        std::array<double, N> mass;
        for (int s = 0; s < N; ++s)
            mass[s] = partial[s] * rhoUnit;
        double const delta = network.react(mass, internal * energyUnit, step);
        for (int s = 0; s < N; ++s)
            if (mass[s] != partial[s] * rhoUnit)
                partial[s] = mass[s] / rhoUnit;
        return delta / energyUnit;
    }

    // The free-electron abundance is another linear positivity constraint.
    // Weights are signed charges per u in the run's transport order.
    template <int N>
    struct Charge {
        using Partial = std::array<double, N>;
        Partial weight{};
        int negative = -1;
        int neutral = -1;

        explicit Charge(chemistry::Composition const& c) {
            if (c.size() != N)
                throw std::invalid_argument("Missing Abel composition");
            for (int s = 0; s < N; ++s) {
                weight[s] = c.abundances(s).charge;
                if (weight[s] < 0.)
                    negative = s;
                if (c[s].size() == 1 && c[s][0].particle.nuclide() == chemistry::Nuclide{1, 0})
                    neutral = s;
            }
            if (negative < 0 || neutral < 0)
                throw std::invalid_argument("Missing atomic hydrogen or hydride field");
        }

        // Remove only roundoff from synthesis or projection. A tiny excess
        // of H- returns to H, preserving both hydrogen nuclei and mass.
        template <typename Reject>
        void balance(Partial& x, double rho) const {
            double sum = 0.;
            int largest = 0;
            for (int s = 0; s < N; ++s) {
                if (!(x[s] >= -1.e-12 * rho))
                    throw Reject("Negative Abel partial density");
                x[s] = std::max(0., x[s]);
                sum += x[s];
                if (x[s] > x[largest])
                    largest = s;
            }
            if (!(rho > 0. && std::abs(sum - rho) <= 1.e-12 * rho))
                throw Reject("Inconsistent Abel density");
            x[largest] += rho - sum;
            if (x[negative] > 0.) {
                double charge = 0.;
                for (int s = 0; s < N; ++s)
                    charge += weight[s] * x[s];
                if (charge < 0.) {
                    double const excess = charge / weight[negative];
                    if (excess > 1.e-12 * rho)
                        throw Reject("Negative Abel electron density");
                    double const transfer = std::min(x[negative],
                        excess + 16. * std::numeric_limits<double>::epsilon() * x[negative]);
                    x[negative] -= transfer;
                    x[neutral] += transfer;
                }
            }
        }

        // Contract all deviations toward constant cell fractions with one
        // factor, preserving each mean and the sum of the density modes.
        template <int D, int P, Degree G, typename Reject>
        void limit(species::Block& block, std::size_t i, auto const& rho) const {
            constexpr int M = kModeSize<D, P, G>;
            if (M == 1 || block.density[negative * block.cells + i] == 0.)
                return;
            std::array<double, M> net{};
            for (int s = 0; s < N; ++s) {
                if (weight[s] == 0.)
                    continue;
                auto const modes = block.load<double, M>(s, i);
                for (int m = 0; m < M; ++m)
                    net[m] += weight[s] * modes[m];
            }
            if (net[0] < -1.e-12 * rho[0])
                throw Reject("Negative mean Abel electron density");
            auto const charge = dgLegendre2Bernstein<double, D, P, G>(net);
            if (std::ranges::min(charge) >= 0.)
                return;
            auto const density = dgLegendre2Bernstein<double, D, P, G>(rho);
            double const fraction = std::max(0., net[0]) / rho[0];
            double theta = 1.;
            for (std::size_t j = 0; j < charge.size(); ++j) {
                if (charge[j] < 0.) {
                    double const base = fraction * std::max(0., density[j]);
                    theta = std::min(theta, base / (base - charge[j]));
                }
            }
            for (int s = 0; s < N; ++s) {
                auto modes = block.load<double, M>(s, i);
                double const mean = modes[0] / rho[0];
                for (int m = 1; m < M; ++m)
                    modes[m] = std::lerp(mean * rho[m], modes[m], theta);
                block.store(s, i, modes);
            }
        }
    };

}    // namespace dg_detail

// A half step at fixed density and momentum. The caller owns rollback and
// the post-source CFL test. Return the sum of signed cell-mean heat changes.
template <int D, int P, Degree G, typename Reject, int N>
double reactBlock(auto& gas, species::Block& species, double dt, bool before, auto const& network,
    double scale) {
    using Partial = std::array<double, N>;
    using State = EulerStateHLLC<double, D>;
    constexpr auto rule = kSolverQuadrature;
    constexpr int Q = kNodeSize<D, P, rule>;
    constexpr int M = kModeSize<D, P, G>;
    using Nodes = std::array<double, Q>;
    auto const& options = getOptions();
    if (species.count != N || species.cells != gas[D][0].size() ||
        species.density.size() != N * species.cells ||
        species.higher.size() != N * species.cells * (M - 1))
        throw std::invalid_argument("Inconsistent Abel hydro fields");
    dg_detail::Charge<N> const charge(options.hydro.composition);
    auto const& a = options.abel;
    dg_detail::Units const units(scale);
    Environment field = a.field;
    if (options.grid.scale.enabled())
        field.redshift = 1. / scale - 1.;
    detail::ThermalStep const step(State::kGamma, dt * a.timeUnit, field, a.tolerance);
    double heat = 0.;
    for (std::size_t i = 0; i < species.cells; ++i) {
        auto const rho = cell_simd::load<double>(gas[D], i);
        charge.template limit<D, P, G, Reject>(species, i, rho);
        std::array<Nodes, State::kFields> values;
        for (int f = 0; f < State::kFields; ++f)
            values[f] = dgSynthesize<double, D, P, rule, G>(cell_simd::load<double>(gas[f], i));
        std::array<Partial, Q> partial;
        for (int s = 0; s < N; ++s) {
            auto const x = dgSynthesize<double, D, P, rule, G>(species.load<double, M>(s, i));
            for (int q = 0; q < Q; ++q)
                partial[q][s] = x[q];
        }
        for (int q = 0; q < Q; ++q) {
            State u;
            for (int f = 0; f < State::kFields; ++f)
                u[f] = values[f][q];
            if (!u.sanityCheck())
                throw Reject("Invalid Abel hydro node");
            double const thermal = u.recoverInternalEnergy(u.energyResidual(1. / u.getDensity()));
            if (!(thermal > 0. && std::isfinite(thermal)))
                throw Reject("Invalid Abel thermal energy");
            auto const initial = partial[q];
            charge.template balance<Reject>(partial[q], u.getDensity());
            double delta;
            try {
                delta = dg_detail::node<N>(
                    u.getDensity(), thermal, step, partial[q], network, units);
            } catch (std::out_of_range const& error) {
                if (before)
                    throw;
                throw Reject(error.what());
            } catch (std::domain_error const& error) {
                throw Reject(error.what());
            } catch (std::runtime_error const& error) {
                throw Reject(error.what());
            }
            if (!(std::abs(delta) <= 0.5 * options.abel.maxEnergyFraction * thermal &&
                    thermal + delta > 0.))
                throw Reject("Abel heating or cooling exceeds abel.maxEnergyFraction");
            // Reuse consumed nodal storage for increments. A resolved source
            // must reach tau even if kinetic energy hides the change in E.
            values[D + 1][q] = delta;
            values[D + 2][q] =
                delta == 0. ? 0. : State::entropyTracer(thermal + delta) - u.getTau();
            for (int s = 0; s < N; ++s)
                partial[q][s] -= initial[s];
        }
        for (int f : {D + 1, D + 2}) {
            auto const change = dgAnalyze<double, D, P, rule, G>(values[f]);
            for (int m = 0; m < M; ++m)
                gas[f][m][i] += change[m];
            if (f == D + 1)
                heat += change[0];
        }
        Partial means;
        for (int s = 0; s < N; ++s) {
            Nodes x;
            for (int q = 0; q < Q; ++q)
                x[q] = partial[q][s];
            auto const change = dgAnalyze<double, D, P, rule, G>(x);
            species.add<double, M>(s, i, change, 1.);
            means[s] = species.density[s * species.cells + i];
        }
        charge.template balance<Reject>(means, rho[0]);
        for (int s = 0; s < N; ++s)
            species.density[s * species.cells + i] = means[s];
    }
    species.limit<D, P, G>(N, gas.getDensity());
    for (std::size_t i = 0; i < species.cells; ++i)
        charge.template limit<D, P, G, Reject>(species, i, cell_simd::load<double>(gas[D], i));
    return heat;
}

inline double reactNode(
    double density, double internal, double dt, double gamma, std::span<double> partial) {
    return dg_detail::withNetwork([&]<int N>(auto const& network) {
        if (partial.size() != N)
            throw std::invalid_argument("Inconsistent Abel node fields");
        auto const& a = getOptions().abel;
        detail::ThermalStep const step(gamma, dt * a.timeUnit, a.field, a.tolerance);
        return dg_detail::node<N>(density, internal, step, partial.first<N>(), network, dg_detail::Units(1.));
    });
}

template <int D, int P, Degree G, typename Reject>
double react(auto& gas, species::Block& species, double dt, bool before, double scale = 1.) {
    return dg_detail::withNetwork([&]<int N>(auto const& network) {
        return reactBlock<D, P, G, Reject, N>(gas, species, dt, before, network, scale);
    });
}

}    // namespace abel
