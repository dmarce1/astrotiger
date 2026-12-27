// Periodic DG transport of frequency groups coupled to one modal material state.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <valarray>
#include <vector>

#include "compton_gas.hpp"
#include "constants.hpp"
#include "dg/dg_transforms.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "multigroup.hpp"
#include "simd.hpp"
#include "util.hpp"

namespace problems {

template <int order, int dimensions, int rank>
struct MultigroupDG {
    static_assert(rank >= 1 && rank <= 4);
    using RK = ImexTransport<order>;
    using Exchange = radiation::MultigroupExchange<rank>;
    static constexpr int fields = rank == 1 ? dimensions + 1 : (rank + 1) * (rank + 1);
    static constexpr int modes = kModeSize<dimensions, order>;
    static constexpr int points = order == 1 ? 1 : kNodeSize<dimensions, order, kSolverQuadrature>;
    using Field = std::array<std::valarray<double>, modes>;
    using Material = std::array<Field, 4>;
    using Modal = std::array<Field, fields>;
    Material gas;    // mx, my, mz, Eg including any created rest mass

    double pairFraction(std::size_t i) const {
        return pairs.empty() ? 0. : pairs[0][0][i];
    }

    MultigroupDG(std::size_t cells, std::array<double, 4> const& uniformGas,
        std::span<radiation::FrequencyGroup const> groups, radiation::Redistribution redistribution,
        bool compton)
      : MultigroupDG(cells, uniformGas, groups, redistribution,
            compton ? radiation::Compton::kompaneets : radiation::Compton::none) {}

    MultigroupDG(std::size_t cells, std::array<double, 4> const& uniformGas,
        std::span<radiation::FrequencyGroup const> groups,
        radiation::Redistribution redistribution = radiation::Redistribution::doppler,
        radiation::Compton compton = radiation::Compton::none,
        std::optional<double> initialPairs = std::nullopt)
      : exchange(groups, redistribution, compton)
      , state(groups.size())
      , nodes(groups.size() * points) {
        if (cells == 0 || groups.empty()) {
            throw std::invalid_argument("Multigroup DG needs cells and frequency groups");
        }
        if constexpr (rank == 1) {
            for (int d = dimensions; d < 3; ++d) {
                if (uniformGas[d] != 0) {
                    throw std::invalid_argument(
                        "Reduced-dimensional M1 requires zero transverse velocity");
                }
            }
        }
        for (int f = 0; f < 4; ++f) {
            for (int m = 0; m < modes; ++m) {
                gas[f][m].resize(cells, m == 0 ? uniformGas[f] : 0.);
                nextGas[f][m].resize(cells);
            }
        }
        if (initialPairs) {
            if (!exchange.full() || !(*initialPairs >= 0 && std::isfinite(*initialPairs))) {
                throw std::invalid_argument("Pair abundance requires full Comptonization and z >= 0");
            }
            pairs.resize(1 + RK::stageCount());
            for (auto& field : pairs) {
                for (auto& row : field) {
                    row.resize(cells);
                }
            }
            pairs[0][0] = *initialPairs;
        }
        for (auto& stage : source) {
            stage.resize(groups.size());
            for (auto& group : stage) {
                for (auto& field : group) {
                    for (auto& row : field) {
                        row.resize(cells);
                    }
                }
            }
        }
    }

    void advance(
        auto& grids, double dt, double rho, double mu, double gamma, double ratio, double dx) {
        using Grid = std::remove_cvref_t<decltype(grids[0])>;
        using State = std::remove_cvref_t<decltype(grids[0].state())>;
        if constexpr (rank == 1) {
            static_assert(State::kM1);
        } else {
            static_assert(State::kMomentOrder == rank);
        }
        static_assert(Grid::kDimensionCount == dimensions && Grid::kModeCount == order);
        static_assert(std::is_same_v<typename Grid::RungeKutta, RK>);
        static_assert(std::is_same_v<typename State::value_type, Field>);
        if (!(dt >= 0 && std::isfinite(dt) && dx > 0 && std::isfinite(dx) && ratio >= 1 &&
                std::isfinite(ratio) && rho > 0 && std::isfinite(rho) && mu > 0 &&
                std::isfinite(mu) && gamma > 1 && std::isfinite(gamma) &&
                (!exchange.full() || gamma <= 2))) {
            throw std::invalid_argument("Invalid multigroup DG parameters");
        }
        if (grids.size() != state.size()) {
            throw std::invalid_argument("Expected one grid per frequency group");
        }
        for (auto const& grid : grids) {
            if (grid.state()[0][0].size() != gas[0][0].size()) {
                throw std::invalid_argument("Multigroup gas and radiation grids must match");
            }
        }
        auto const constants = getCodeConstants();
        double const c = constants.c;
        if (exchange.full()) {
            // The lab density is fixed during exchange. Recover the proper
            // temperature of each cell before averaging for the face opacity.
            double sum = 0, abundance = 0;
            double const mass = pairs.empty() ? 0 : 2 * radiation::pairMassUnit(mu, constants);
            auto const cells = gas[0][0].size();
            for (std::size_t i = 0; i < cells; ++i) {
                std::array const u{gas[0][0][i], gas[1][0][i], gas[2][0][i], gas[3][0][i]};
                double const z = pairFraction(i);
                auto const state = radiation::comptonGas(u, rho, c, mass * z);
                sum += radiation::comptonTemperature(state.primitive(gamma), constants, mu, state[3], z);
                abundance += z;
            }
            exchange.updateTransport(sum / cells, abundance / cells);
        } else if (exchange.relativistic()) {
            double heat = 0;
            auto const cells = gas[0][0].size();
            for (std::size_t i = 0; i < cells; ++i) {
                double internal = gas[3][0][i];
                for (int d = 0; d < 3; ++d) {
                    internal -= 0.5 * (gas[d][0][i] / rho) * gas[d][0][i];
                }
                heat += internal;
            }
            exchange.updateTransport((gamma - 1) * mu * constants.amu / constants.kB *
                (heat / cells / rho));
        }
        double time = 0;
        while (time < dt) {
            double step = dt - time;
            for (auto& grid : grids) {
                step = std::min(step, grid.beginStep() * ratio / c);
            }
            time += grids[0].advanceRadiation(time, step, [&](double h) {
                try {
                    if constexpr (order == 1) {
                        firstOrder(grids, h, rho, mu, gamma, ratio, c, dx);
                    } else {
                        higherOrder(grids, h, rho, mu, gamma, ratio, c, dx);
                    }
                } catch (...) {
                    // advanceRadiation restores the first grid and halves h on InvalidMean.
                    for (std::size_t g = 1; g < grids.size(); ++g) {
                        grids[g].prepareStage(0);
                    }
                    throw;
                }
                gas.swap(nextGas);
                if (!pairs.empty()) {
                    pairs[0].swap(pairs[1]);
                }
            });
        }
    }

private:
    // M1 stores H followed by E and omits transverse components. The
    // local collision operator uses E,Hx,Hy,Hz for every angular order.
    static constexpr int moment(int field) {
        return rank == 1 ? (field + 1) % fields : field;
    }

    Exchange exchange;
    Material nextGas;
    // Optional scalar per cell and mode. Current, accepted trial, then
    // implicit source history. Rollback never changes the current field.
    std::vector<Field> pairs;
    std::vector<Modal*> state;                        // Borrow each grid's stage buffers.
    std::vector<typename Exchange::Moments> nodes;    // One cell, contiguous groups per node.
    std::array<std::vector<Modal>, RK::stageCount() - 1> source;

    void firstOrder(auto& grids, double dt, double rho, double mu, double gamma, double ratio,
        double c, double dx) {
        // ARS(1,1,1) needs every transported group before the backward Euler solve.
        for (std::size_t g = 0; g < grids.size(); ++g) {
            grids[g].stageDerivative(dt * c / ratio, 0, dx * exchange.transportExtinction(g));
            state[g] = &grids[g].template endStep<false>();
        }
        for (std::size_t i = 0; i < gas[0][0].size(); ++i) {
            std::array<double, 4> material;
            for (int f = 0; f < 4; ++f) {
                material[f] = gas[f][0][i];
            }
            for (std::size_t g = 0; g < grids.size(); ++g) {
                for (int f = 0; f < fields; ++f) {
                    nodes[g][moment(f)] = (*state[g])[f][0][i];
                }
            }
            double z = pairFraction(i);
            exchange.solve(nodes, material, rho, mu, gamma, dt, ratio, dimensions == 1,
                pairs.empty() ? nullptr : &z);
            if (!pairs.empty()) {
                pairs[1][0][i] = z;
            }
            for (std::size_t g = 0; g < grids.size(); ++g) {
                for (int f = 0; f < fields; ++f) {
                    (*state[g])[f][0][i] = nodes[g][moment(f)];
                }
            }
            for (int f = 0; f < 4; ++f) {
                nextGas[f][0][i] = material[f];
            }
        }
        for (auto& grid : grids) {
            grid.enforceRealizability();
        }
    }

    void higherOrder(auto& grids, double dt, double rho, double mu, double gamma, double ratio,
        double c, double dx) {
        using Grid = std::remove_cvref_t<decltype(grids[0])>;
        using Nodes = std::array<double, points>;
        // Sum small transfers before adding them to the (possibly much larger) gas state.
        auto const addExchange = [&](auto& predicted, int f, std::size_t i, int row, double a) {
            if constexpr (rank == 1) {
                if (f >= dimensions && f < 3) {
                    return;
                }
            }
            int const index = rank == 1 ? (f == 3 ? dimensions : f) : (f + 1) % 4;
            std::array<double, modes> total{};
            for (auto const& group : source[row]) {
                auto const& field = group[index];
                for (int m = 0; m < modes; ++m) {
                    total[m] += field[m][i];
                }
            }
            double const weight = a * (f == 3 ? -ratio : -ratio / c);
            for (int m = 0; m < modes; ++m) {
                predicted[m] += weight * total[m];
            }
        };
        // Test positive material heat as in GrayExchange, including very dilute cells.
        int exponent;
        std::frexp(rho, &exponent);
        double const scale = std::ldexp(1., std::clamp(-1 - exponent, -1022, 1023));
        double const twiceDensity = 2 * (scale * rho);
        double const mass = pairs.empty() ? 0 : 2 * radiation::pairMassUnit(mu, getCodeConstants());
        auto const checkMaterial = [&](std::array<Nodes, 4> const& u, int q, double z) {
            if (exchange.full()) {
                std::array const material{u[0][q], u[1][q], u[2][q], u[3][q]};
                if (!radiation::comptonGas(material, rho, c, mass * z).realizable()) {
                    throw typename Grid::InvalidMean();
                }
                return;
            }
            double const m2 = sqr(scale * u[0][q]) + sqr(scale * u[1][q]) + sqr(scale * u[2][q]);
            if (!(twiceDensity * (scale * u[3][q]) > m2 && sqr(scale * rho * c) > m2)) {
                throw typename Grid::InvalidMean();
            }
        };
        // Preserve the pair mean and contract high modes only when the
        // polynomial undershoots zero at a source node.
        auto const synthesizePairs = [&](auto& modal) {
            if (!(modal[0] >= 0)) {
                throw typename Grid::InvalidMean();
            }
            auto values = dgSynthesize<double, dimensions, order, kSolverQuadrature>(modal);
            double const lo = *std::min_element(values.begin(), values.end());
            if (lo < 0) {
                double const scale = (1 - 1e-12) * modal[0] / (modal[0] - lo);
                for (int m = 1; m < modes; ++m) {
                    modal[m] *= scale;
                }
                values = dgSynthesize<double, dimensions, order, kSolverQuadrature>(modal);
            }
            return values;
        };
        for (int s = 0; s < RK::stageCount(); ++s) {
            bool const last = s + 1 == RK::stageCount();
            double const diagonal = RK::implicitA(s, s);
            for (std::size_t g = 0; g < grids.size(); ++g) {
                auto& u = grids[g].prepareStage(s);
                state[g] = &u;
                // prepareStage combined transport and sources with the explicit tableau.
                for (int j = 0; j < s; ++j) {
                    double const correction = RK::implicitA(s, j) - RK::a(s, j);
                    for (int f = 0; f < fields; ++f) {
                        for (int m = 0; m < modes; ++m) {
                            u[f][m] += correction * source[j][g][f][m];
                        }
                    }
                }
                grids[g].enforceRealizability();
            }
            // The final stage may overwrite row zero after reading each cell's predictor.
            auto& current = source[last ? 0 : s];
            for (std::size_t i = 0; i < gas[0][0].size(); ++i) {
                std::array<Nodes, 4> gasNodes;
                for (int f = 0; f < 4; ++f) {
                    auto predicted = cell_simd::load<double>(gas[f], i);
                    for (int j = 0; j < s; ++j) {
                        addExchange(predicted, f, i, j, RK::implicitA(s, j));
                    }
                    // The last implicit row equals b, so only its diagonal is still missing.
                    if (last) {
                        cell_simd::store(nextGas[f], i, predicted);
                    }
                    gasNodes[f] =
                        dgSynthesize<double, dimensions, order, kSolverQuadrature>(predicted);
                }
                for (std::size_t g = 0; g < grids.size(); ++g) {
                    for (int f = 0; f < fields; ++f) {
                        auto const values =
                            dgSynthesize<double, dimensions, order, kSolverQuadrature>(
                                cell_simd::load<double>((*state[g])[f], i));
                        for (int q = 0; q < points; ++q) {
                            nodes[q * grids.size() + g][moment(f)] = values[q];
                        }
                    }
                }
                Nodes z{};
                if (!pairs.empty()) {
                    auto predicted = cell_simd::load<double>(pairs[0], i);
                    for (int j = 0; j < s; ++j) {
                        for (int m = 0; m < modes; ++m) {
                            predicted[m] += RK::implicitA(s, j) * pairs[j + 2][m][i];
                        }
                    }
                    z = synthesizePairs(predicted);
                    if (last) {
                        cell_simd::store(pairs[1], i, predicted);
                    }
                }
                for (int q = 0; q < points; ++q) {
                    std::array<double, 4> material;
                    for (int f = 0; f < 4; ++f) {
                        material[f] = gasNodes[f][q];
                    }
                    if (s > 0) {
                        checkMaterial(gasNodes, q, z[q]);
                    }
                    exchange.stageRate(std::span(nodes).subspan(q * grids.size(), grids.size()),
                        material, rho, mu, gamma, dt * diagonal, ratio, dimensions == 1,
                        pairs.empty() ? nullptr : &z[q]);
                }
                if (!pairs.empty()) {
                    auto const change = dgAnalyze<double, dimensions, order, kSolverQuadrature>(z);
                    for (int m = 0; m < modes; ++m) {
                        if (last) {
                            pairs[1][m][i] += dt * diagonal * change[m];
                        } else {
                            pairs[s + 2][m][i] = dt * change[m];
                        }
                    }
                }
                for (std::size_t g = 0; g < grids.size(); ++g) {
                    for (int f = 0; f < fields; ++f) {
                        Nodes values;
                        for (int q = 0; q < points; ++q) {
                            values[q] = dt * nodes[q * grids.size() + g][moment(f)];
                        }
                        auto const increment =
                            dgAnalyze<double, dimensions, order, kSolverQuadrature>(values);
                        cell_simd::store(current[g][f], i, increment);
                        for (int m = 0; m < modes; ++m) {
                            (*state[g])[f][m][i] += diagonal * increment[m];
                        }
                    }
                }
            }
            for (std::size_t g = 0; g < grids.size(); ++g) {
                auto const onScale = [&]<typename V>(std::size_t i, V theta) {
                    for (auto& field : current[g]) {
                        for (int m = 1; m < modes; ++m) {
                            auto& row = field[m];
                            cell_simd::store(row, i, theta * cell_simd::load<V>(row, i));
                        }
                    }
                };
                auto& delta = grids[g].stageDerivativeWithScaling(
                    dt * c / ratio, s, onScale, dx * exchange.transportExtinction(g));
                for (int f = 0; f < fields; ++f) {
                    for (int m = 0; m < modes; ++m) {
                        delta[f][m] += current[g][f][m];
                    }
                }
                if (last) {
                    grids[g].template endStep<false>();
                }
            }
            if (last) {
                // Projection and limiting need not preserve the gas margin at every node.
                for (std::size_t i = 0; i < gas[0][0].size(); ++i) {
                    std::array<Nodes, 4> gasNodes;
                    for (int f = 0; f < 4; ++f) {
                        auto accepted = cell_simd::load<double>(nextGas[f], i);
                        addExchange(accepted, f, i, 0, diagonal);
                        cell_simd::store(nextGas[f], i, accepted);
                        gasNodes[f] =
                            dgSynthesize<double, dimensions, order, kSolverQuadrature>(accepted);
                    }
                    Nodes z{};
                    if (!pairs.empty()) {
                        auto accepted = cell_simd::load<double>(pairs[1], i);
                        z = synthesizePairs(accepted);
                        cell_simd::store(pairs[1], i, accepted);
                    }
                    for (int q = 0; q < points; ++q) {
                        checkMaterial(gasNodes, q, z[q]);
                    }
                }
            }
        }
    }
};

}    // namespace problems
