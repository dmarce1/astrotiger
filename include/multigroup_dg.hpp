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

#include "amr_apex.hpp"
#include "compton_gas.hpp"
#include "constants.hpp"
#include "dg/dg_transforms.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "lepton_dg.hpp"
#include "lepton_transport.hpp"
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

    double pairBin(std::size_t i, std::size_t k) const {
        return pairs.at(k)[0][0][i];
    }

    double pairMoment(std::size_t i, std::size_t k, int field) const {
        if (k >= freeBins || field < 0 || field >= (rank + 1) * (rank + 1)) {
            throw std::out_of_range("Invalid lepton bin or angular component");
        }
        return pairBin(i, exchange.pairModel().index(k, field));
    }

    double pairFlux(std::size_t i, std::size_t k, int d) const {
        return pairMoment(i, k, d + 1);
    }

    double pairFraction(std::size_t i) const {
        double sum = 0;
        for (std::size_t k = 0; k < freeBins; ++k) {
            sum += pairs[k][0][0][i];
        }
        return sum;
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
        std::optional<double> initialPairs = std::nullopt,
        radiation::PairModel const& pairSettings = {}, std::span<double const> initialBins = {},
        std::array<double, 2> initialPs = {}, std::array<double, 4> excited = {},
        std::array<double, 6> third = {}, double initialDipole = 0.)
      : exchange(groups, redistribution, compton, pairSettings)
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
        auto const& model = exchange.pairModel();
        if (!(std::abs(initialDipole) <= 1) || (!model.leptonTransport && initialDipole != 0)) {
            throw std::invalid_argument("Invalid lepton reduced flux");
        }
        auto const gammas = exchange.pairGammas();
        if (!initialPairs &&
            (model.positronium || model.cutoff != 0 || !gammas.empty() || !initialBins.empty())) {
            throw std::invalid_argument("Kinetic bins require a pair abundance");
        }
        for (double count : initialPs) {
            if (!(count >= 0 && std::isfinite(count) && (model.positronium || count == 0))) {
                throw std::invalid_argument("Invalid initial positronium population");
            }
        }
        for (double count : excited) {
            if (!(count >= 0 && std::isfinite(count) && (model.excitedPositronium || count == 0))) {
                throw std::invalid_argument("Invalid excited positronium population");
            }
        }
        for (double count : third) {
            if (!(count >= 0 && std::isfinite(count) && (model.higherPositronium || count == 0))) {
                throw std::invalid_argument("Invalid initial n=3 positronium population");
            }
        }
        if (initialPairs) {
            if (!exchange.full() || !(*initialPairs >= 0 && std::isfinite(*initialPairs))) {
                throw std::invalid_argument("Pair abundance requires full Comptonization and z >= 0");
            }
            if (initialBins.size() != gammas.size() &&
                !(initialBins.empty() && *initialPairs == 0)) {
                throw std::invalid_argument("Expected one abundance per kinetic energy bin");
            }
            double sum = 0;
            for (double z : initialBins) {
                if (!(z >= 0 && std::isfinite(z))) {
                    throw std::invalid_argument("Invalid initial kinetic pair abundance");
                }
                sum += z;
            }
            if (!gammas.empty() && std::abs(sum - *initialPairs) > 1e-12 * *initialPairs) {
                throw std::invalid_argument("Kinetic bins must sum to the initial pair abundance");
            }
            freeBins = model.freeBins();
            pairs.resize(model.bins(rank));
            pairNodes.resize(points * pairs.size());
            for (auto& bin : pairs) {
                for (auto& field : bin) {
                    for (auto& row : field) {
                        row.resize(cells);
                    }
                }
            }
            for (std::size_t k = 0; k < model.counts(); ++k) {
                pairs[k][0][0] = k >= freeBins + 6 ? third[k - freeBins - 6] :
                    k >= freeBins + 2 ? excited[k - freeBins - 2] :
                    k >= freeBins ? initialPs[k - freeBins] :
                    initialBins.empty() ? *initialPairs : initialBins[k];
            }
            if (model.leptonTransport) {
                // The rest bin has no direction. Give the moving bins the
                // same mixture of an isotropic distribution and an x beam.
                for (int f = 1; f < (rank + 1) * (rank + 1); ++f) {
                    double const moment = radiation::leptons::initialMoment(f, initialDipole);
                    if (moment != 0) {
                        for (std::size_t k = 1; k < freeBins; ++k) {
                            pairs[model.index(k, f)][0][0] = moment * pairs[k][0][0];
                        }
                    }
                }
            }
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
        OCTOII_APEX_SCOPE(multigroupTime, "radiation.multigroup");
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
            double const b = pairs.empty() ? 0 : radiation::pairMassUnit(mu, constants);
            auto const cells = gas[0][0].size();
            for (std::size_t i = 0; i < cells; ++i) {
                std::array const u{gas[0][0][i], gas[1][0][i], gas[2][0][i], gas[3][0][i]};
                auto const& model = exchange.pairModel();
                auto const z = pairMeans(i);
                auto const mix = radiation::leptons::mixture(z, model, b, gamma);
                auto const state = radiation::leptons::background(u, rho, c, mix, model, z, b);
                double const temperature = radiation::comptonTemperature(
                    state.primitive(gamma), constants, mu, state[3], mix.thermal, mix.pressure);
                if (!(temperature > 0)) {
                    throw std::domain_error("Insufficient thermal gas energy");
                }
                sum += temperature;
                abundance += mix.thermal;
            }
            auto kinetic = pairNode(0).first(exchange.cooling() ? freeBins : 0);
            for (std::size_t k = 0; k < kinetic.size(); ++k) {
                kinetic[k] = pairs[k][0][0].sum() / cells;
            }
            auto atoms = pairNode(0).subspan(kinetic.size(), exchange.ionizingBins());
            for (std::size_t k = 0; k < atoms.size(); ++k) {
                atoms[k] = pairs[freeBins + k][0][0].sum() / cells;
            }
            exchange.updateTransport(sum / cells, abundance / cells, kinetic, atoms);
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
            if (exchange.pairModel().leptonTransport) {
                step = std::min(step, dx / (dimensions * c));
            }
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
                    if (exchange.pairModel().leptonTransport) {
                        streamLeptons(h, rho, c, radiation::pairMassUnit(mu, constants), dx);
                    }
                } catch (...) {
                    // advanceRadiation restores the first grid and halves h on InvalidMean.
                    for (std::size_t g = 1; g < grids.size(); ++g) {
                        grids[g].prepareStage(0);
                    }
                    throw;
                }
                gas.swap(nextGas);
                for (auto& bin : pairs) {
                    bin[0].swap(bin[1]);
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
    // Per bin, slot 0 is the rollback state. Higher orders keep source history
    // in slots 1..s. The final row reuses slot 1 after reading its predictor.
    std::vector<std::array<Field, order == 1 ? 2 : RK::stageCount()>> pairs;
    std::size_t freeBins = 0;
    std::vector<double> pairNodes;                   // One cell, contiguous bins per source node.
    std::vector<Modal*> state;                        // Borrow each grid's stage buffers.
    std::vector<typename Exchange::Moments> nodes;    // One cell, contiguous groups per node.
    std::array<std::vector<Modal>, RK::stageCount() - 1> source;

    // Reuse three SSPRK buffers across all moving shells. The material
    // includes the shell stress in every mode, including limited modes.
    using Streaming = radiation::leptons::StreamingDG<dimensions, rank, order>;
    std::vector<typename Streaming::Cell> streaming;
    void streamLeptons(double dt, double rho, double c, double b, double dx) {
        auto const& model = exchange.pairModel();
        auto const cells = gas[0][0].size();
        auto const width = std::size_t(std::llround(std::pow(cells, 1. / dimensions)));
        streaming.resize(3 * cells);
        auto initial = std::span(streaming).first(cells);
        auto next = std::span(streaming).subspan(cells, cells);
        auto work = std::span(streaming).last(cells);
        for (std::size_t k = 1; k < freeBins; ++k) {
            double const g = model.gammas[k], p = radiation::leptons::momentum(g);
            double const nu = (p / g) * (dt * c / dx);
            for (int f = 0; f < Streaming::fields; ++f) {
                auto const& u = pairs[model.index(k, f)][1];
                for (std::size_t i = 0; i < cells; ++i) {
                    initial[i][f] = cell_simd::load<double>(u, i);
                }
            }
            auto const accepted = Streaming::advance(initial, next, work, width, nu);
            for (int f = 0; f < Streaming::fields; ++f) {
                auto& u = pairs[model.index(k, f)][1];
                // Only number and dipole contribute to material four-momentum.
                auto* total = f < 4 ? &nextGas[f == 0 ? 3 : f - 1] : nullptr;
                double const unit = 2 * b * rho * c * (f == 0 ? g * c : p);
                for (int m = 0; m < modes; ++m) {
                    for (std::size_t i = 0; i < cells; ++i) {
                        double const v = accepted[i][f][m];
                        if (total) {
                            (*total)[m][i] += unit * (v - u[m][i]);
                        }
                        u[m][i] = v;
                    }
                }
            }
        }
    }

    std::span<double> pairNode(int q) {
        return std::span(pairNodes).subspan(q * pairs.size(), pairs.size());
    }

    std::span<double> pairMeans(std::size_t i) {
        auto z = pairNode(0);
        for (std::size_t k = 0; k < pairs.size(); ++k) {
            z[k] = pairs[k][0][0][i];
        }
        return z;
    }

    void firstOrder(auto& grids, double dt, double rho, double mu, double gamma, double ratio,
        double c, double dx) {
        // ARS(1,1,1) needs every transported group before the backward Euler solve.
        for (std::size_t g = 0; g < grids.size(); ++g) {
            grids[g].stageDerivative(dt * c / ratio, 0, dx * exchange.transportExtinction(g));
            state[g] = &grids[g].template endStep<false>();
        }
        radiation::MultigroupStep const step(rho, mu, gamma, dt, ratio);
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
            auto z = pairMeans(i);
            exchange.solve(nodes, material, step, dimensions == 1, z);
            for (std::size_t k = 0; k < pairs.size(); ++k) {
                pairs[k][1][0][i] = z[k];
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
        double const b = pairs.empty() ? 0 : radiation::pairMassUnit(mu, getCodeConstants());
        auto const gammas = exchange.pairGammas();
        auto const checkMaterial = [&](std::array<Nodes, 4> const& u, int q) {
            if (exchange.full()) {
                std::array const material{u[0][q], u[1][q], u[2][q], u[3][q]};
                auto const& model = exchange.pairModel();
                auto const mix = radiation::leptons::mixture(pairNode(q), model, b, gamma);
                auto const state = radiation::leptons::background(
                    material, rho, c, mix, model, pairNode(q), b);
                if (!state.realizable()) {
                    throw typename Grid::InvalidMean();
                }
                if (!gammas.empty()) {
                    // Subtract the kinetic pressure per proper background density.
                    auto const fluid = state.primitive(gamma);
                    if (!(fluid.pressure * (state[3] / fluid.rho) > mix.pressure)) {
                        throw typename Grid::InvalidMean();
                    }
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
        auto const synthesizePairs = [&](auto& modal, std::size_t k) {
            bool const signedFlux = k >= exchange.pairModel().counts();
            if (!signedFlux && !(modal[0] >= 0)) {
                throw typename Grid::InvalidMean();
            }
            auto values = dgSynthesize<double, dimensions, order, kSolverQuadrature>(modal);
            double const lo = *std::min_element(values.begin(), values.end());
            if (!signedFlux && lo < 0) {
                double const scale = (1 - 1e-12) * modal[0] / (modal[0] - lo);
                for (int m = 1; m < modes; ++m) {
                    modal[m] *= scale;
                }
                values = dgSynthesize<double, dimensions, order, kSolverQuadrature>(modal);
            }
            for (int q = 0; q < points; ++q) {
                pairNode(q)[k] = values[q];
            }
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
            radiation::MultigroupStep const step(rho, mu, gamma, dt * diagonal, ratio);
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
                for (std::size_t k = 0; k < pairs.size(); ++k) {
                    auto& bin = pairs[k];
                    auto predicted = cell_simd::load<double>(bin[0], i);
                    for (int j = 0; j < s; ++j) {
                        for (int m = 0; m < modes; ++m) {
                            predicted[m] += RK::implicitA(s, j) * bin[j + 1][m][i];
                        }
                    }
                    synthesizePairs(predicted, k);
                    if (last) {
                        cell_simd::store(bin[1], i, predicted);
                    }
                }
                for (int q = 0; q < points; ++q) {
                    auto const bins = pairNode(q);
                    bool const transport = exchange.pairModel().leptonTransport;
                    if (transport && !radiation::leptons::admissible(bins, exchange.pairModel(), dimensions == 1)) {
                        throw typename Grid::InvalidMean();
                    }
                    std::array<double, 4> material;
                    for (int f = 0; f < 4; ++f) {
                        material[f] = gasNodes[f][q];
                    }
                    if (s > 0) {
                        checkMaterial(gasNodes, q);
                    }
                    auto const bands = std::span(nodes).subspan(q * grids.size(), grids.size());
#ifdef NDEBUG
                    // checkMaterial only reads the lepton predictor. Its size and
                    // realizability were checked above for timestep rejection.
                    if (transport) {
                        exchange.exchangeValidatedPairs(bands, material, step, dimensions == 1, nullptr, bins);
                        continue;
                    }
#endif
                    exchange.stageRate(bands, material, step, dimensions == 1, bins);
                }
                for (std::size_t k = 0; k < pairs.size(); ++k) {
                    Nodes z;
                    for (int q = 0; q < points; ++q) {
                        z[q] = pairNode(q)[k];
                    }
                    auto const change = dgAnalyze<double, dimensions, order, kSolverQuadrature>(z);
                    for (int m = 0; m < modes; ++m) {
                        if (last) {
                            pairs[k][1][m][i] += dt * diagonal * change[m];
                        } else {
                            pairs[k][s + 1][m][i] = dt * change[m];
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
                    for (std::size_t k = 0; k < pairs.size(); ++k) {
                        auto accepted = cell_simd::load<double>(pairs[k][1], i);
                        synthesizePairs(accepted, k);
                        cell_simd::store(pairs[k][1], i, accepted);
                    }
                    for (int q = 0; q < points; ++q) {
                        if (exchange.pairModel().leptonTransport &&
                            !radiation::leptons::admissible(pairNode(q), exchange.pairModel(), dimensions == 1)) {
                            throw typename Grid::InvalidMean();
                        }
                        checkMaterial(gasNodes, q);
                    }
                }
            }
        }
    }
};

}    // namespace problems
