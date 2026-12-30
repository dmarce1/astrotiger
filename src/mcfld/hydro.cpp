#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "hydro_faces.hpp"
#include "step_checks.hpp"

namespace mcfld {
namespace {

    using Primitive = HydroPrimitive;
    using hydro_detail::Flux;
    using hydro_detail::HydroFlux;
    using hydro_detail::LeafFlux;
    using hydro_detail::solveLeafFace;
    using hydro_detail::synchronizeEntropy;
    using GasRate = decltype(Conserved{} / Time{});
    using EnergyDensityRate = decltype(EnergyDensity{} / Time{});

    bool coupledDiffusion(Grid const& grid) {
        return std::any_of(
            grid.diffusion.begin(), grid.diffusion.end(), [](auto value) { return value != 0; });
    }

    bool physicalRadiation(Grid const& grid, std::vector<EnergyDensity> const& radiation) {
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            if (grid.diffusion[cell] &&
                !(radiation[cell] >= EnergyDensity{} && units::isfinite(radiation[cell]))) {
                return false;
            }
        }
        return true;
    }

    EnergyDensity kineticEnergy(Conserved const& gas) {
        auto const& m = gas.momentum;
        double const peak = std::max({std::abs(m[0].value()), std::abs(m[1].value()),
            std::abs(m[2].value())});
        // Leave room for three squares and the half factor. Scale only
        // extreme states, as in Anderson, Algorithm 978 (doi:10.1145/3061665).
        if ((peak > 0x1p511 || (peak > 0. && peak < 0x1p-510)) &&
            std::isfinite(peak) && units::isfinite(gas.density)) [[unlikely]] {
            int k = 0, r = 0;
            std::frexp(peak, &k);
            double const rho = std::frexp(gas.density.value(), &r);
            double const x = std::scalbn(m[0].value(), -k);
            double const y = std::scalbn(m[1].value(), -k);
            double const z = std::scalbn(m[2].value(), -k);
            return make<EnergyDensity>(
                std::scalbn(.5 * (x * x + y * y + z * z) / rho, 2 * k - r));
        }
        return .5 * (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) / gas.density;
    }

    bool reliableThermalEnergy(
        Conserved const& gas, EnergyDensity thermal, bool shockHeating = false) {
        return units::isfinite(thermal) && thermal > EnergyDensity{} &&
            (thermal >= 1.0e-3 * abs(gas.energy) ||
                (shockHeating &&
                    thermal > 64.0 * std::numeric_limits<double>::epsilon() * abs(gas.energy)));
    }

    EnergyDensity entropyDensity(Pressure p, double gamma) {
        Pressure const reference = make<Pressure>(1.0);
        return reference * std::pow(static_cast<double>(p / reference), 1.0 / gamma);
    }

}    // namespace
namespace hydro_detail {

    // Recover thermal energy from the advected pressure-root entropy. Reliable total
    // energy captures shock heating and resets the auxiliary without changing the
    // conservative gas energy. Low thermal fractions retain the entropy reservoir.
    bool synchronizeEntropy(
        Conserved& gas, EnergyDensity& entropy, double gamma, bool shockHeating) {
        if (!(gas.density > Density{}) || !units::isfinite(gas.density) ||
            !(entropy > EnergyDensity{}) || !units::isfinite(entropy)) {
            return false;
        }
        Pressure const reference = make<Pressure>(1.0);
        gas.thermalEnergy =
            reference * std::pow(static_cast<double>(entropy / reference), gamma) / (gamma - 1.0);
        if (!(gas.thermalEnergy > EnergyDensity{}) || !units::isfinite(gas.thermalEnergy)) {
            return false;
        }
        EnergyDensity const conservativeThermal = gas.energy - kineticEnergy(gas);
        if (reliableThermalEnergy(gas, conservativeThermal, shockHeating)) {
            gas.thermalEnergy = conservativeThermal;
            entropy = entropyDensity((gamma - 1.0) * conservativeThermal, gamma);
#ifdef NDEBUG
        } else {
            // The unmodified tracer was checked on entry.
            return true;
#endif
        }
        return entropy > EnergyDensity{} && units::isfinite(entropy);
    }

}    // namespace hydro_detail
namespace {

    bool physicalEnergyAndMomentum(Conserved const& gas) {
        if (!units::isfinite(gas.energy) || !(gas.energy > EnergyDensity{})) {
            return false;
        }
        for (auto const& momentum : gas.momentum) {
            if (!units::isfinite(momentum)) {
                return false;
            }
        }
        return true;
    }

    bool physical(Conserved const& gas) {
        if (!units::isfinite(gas.density) || !(gas.density > Density{}) ||
            !units::isfinite(gas.thermalEnergy) || gas.thermalEnergy < EnergyDensity{} ||
            !physicalEnergyAndMomentum(gas)) {
            return false;
        }
        EnergyDensity const thermal = internalEnergy(gas);
        return thermal > EnergyDensity{} && units::isfinite(thermal);
    }

    bool synchronizePhysical(
        Conserved& gas, EnergyDensity& entropy, double gamma, bool shockHeating) {
        if (!synchronizeEntropy(gas, entropy, gamma, shockHeating)) {
            return false;
        }
#ifdef NDEBUG
        // Synchronization checked density and left a finite positive auxiliary.
        // internalEnergy can only select that or a reliable conservative value.
        return physicalEnergyAndMomentum(gas);
#else
        return physical(gas);
#endif
    }

    bool physical(std::vector<Conserved> const& gas) {
        for (auto const& cell : gas) {
            if (!physical(cell)) {
                return false;
            }
        }
        return true;
    }

    Conserved conserved(Primitive const& state, double gamma) {
        auto const velocitySquared = state.velocity[0] * state.velocity[0] +
            state.velocity[1] * state.velocity[1] + state.velocity[2] * state.velocity[2];
        return {state.density,
            {state.density * state.velocity[0], state.density * state.velocity[1],
                state.density * state.velocity[2]},
            state.pressure / (gamma - 1.0) + 0.5 * state.density * velocitySquared,
            state.pressure / (gamma - 1.0)};
    }

    Velocity soundSpeed(Primitive const& state, double gamma) {
        return sqrt((gamma * state.pressure + (4.0 / 9.0) * state.radiation) / state.density);
    }

    Flux rusanov(Primitive const& left, Primitive const& right, int axis, double gamma,
        bool radiationFace, bool evolveGas) {
        Velocity const vLeft = left.velocity[axis];
        Velocity const vRight = right.velocity[axis];
        Velocity const acousticLeft = !evolveGas ?
            Velocity{} :
            (radiationFace ? soundSpeed(left, gamma) : sqrt(gamma * left.pressure / left.density));
        Velocity const acousticRight = !evolveGas ?
            Velocity{} :
            (radiationFace ? soundSpeed(right, gamma) :
                             sqrt(gamma * right.pressure / right.density));
        Velocity const speed = std::max(abs(vLeft) + acousticLeft, abs(vRight) + acousticRight);
        Flux result;
        if (evolveGas) {
            Conserved const uLeft = conserved(left, gamma);
            Conserved const uRight = conserved(right, gamma);
            Pressure const pressureLeft =
                left.pressure + (radiationFace ? left.radiation / 3.0 : Pressure{});
            Pressure const pressureRight =
                right.pressure + (radiationFace ? right.radiation / 3.0 : Pressure{});
            HydroFlux fluxLeft = uLeft * vLeft;
            HydroFlux fluxRight = uRight * vRight;
            fluxLeft.momentum[axis] += pressureLeft;
            fluxRight.momentum[axis] += pressureRight;
            fluxLeft.energy += pressureLeft * vLeft;
            fluxRight.energy += pressureRight * vRight;
            result.gas = 0.5 * (fluxLeft + fluxRight - speed * (uRight - uLeft));
            // Reconstruct q as a pressure-derived primitive. A constant q at an
            // isobaric contact stays constant; for constant A=q/rho the homogeneous
            // primitive limiter makes this exactly A times the gas mass flux.
            EnergyDensity const qLeft = left.pressureRoot;
            EnergyDensity const qRight = right.pressureRoot;
            result.entropy = 0.5 * (qLeft * vLeft + qRight * vRight - speed * (qRight - qLeft));
            // The auxiliary is recovered from the separately evolved entropy;
            // it is neither another conservative total energy nor a passive e.
            result.gas.thermalEnergy = {};
        }
        if (radiationFace) {
            result.radiation = 0.5 *
                (left.radiation * vLeft + right.radiation * vRight -
                    speed * (right.radiation - left.radiation));
        }
        result.velocity = 0.5 * (vLeft + vRight);
        return result;
    }

    size_t faceIndex(std::array<int, 3> const& position, std::array<int, 3> const& dimensions) {
        return static_cast<size_t>(position[0]) +
            static_cast<size_t>(dimensions[0]) *
            (static_cast<size_t>(position[1]) + static_cast<size_t>(dimensions[1]) * position[2]);
    }

    void advanceCoordinates(std::array<int, 3>& position, std::array<int, 3> const& dimensions) {
        if (++position[0] == dimensions[0]) {
            position[0] = 0;
            if (++position[1] == dimensions[1]) {
                position[1] = 0;
                ++position[2];
            }
        }
    }

    struct Derivative {
        std::vector<GasRate> gas;
        std::vector<EnergyDensityRate> radiation;
        std::vector<EnergyDensityRate> entropy;
        std::vector<unsigned char> shockHeating;
        Power outwardGasEnergyRate{};
        Power outwardRadiationEnergyRate{};
        Power externalWorkRate{};
    };

    bool synchronizeStage(Grid const& grid, Config const& config, bool coupled,
        std::vector<Conserved>& gas, std::vector<EnergyDensity> const& radiation,
        std::vector<EnergyDensity>& entropy, Derivative const& first,
        Derivative const* second = nullptr) {
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            bool const shockHeating =
                first.shockHeating[cell] || (second && second->shockHeating[cell]);
            bool const valid = config.hydro ?
                synchronizePhysical(gas[cell], entropy[cell], config.gamma, shockHeating) :
                physical(gas[cell]);
            if (!valid ||
                (coupled && grid.diffusion[cell] &&
                    !(radiation[cell] >= EnergyDensity{} && units::isfinite(radiation[cell])))) {
                return false;
            }
        }
        return true;
    }

}    // namespace

hydro_detail::LeafFlux hydro_detail::solveLeafFace(Face face, HydroPrimitive const& interior,
    HydroPrimitive const& exterior, double gamma, bool evolveGas) {
    int const axis = face.axis();
    Primitive ghost;
    if (face.wall()) {
        ghost = interior;
        ghost.velocity[axis] = -ghost.velocity[axis];
    }
    Primitive const& remote = face.wall() ? ghost : exterior;
    Primitive const& left = face.side() > 0 ? interior : remote;
    Primitive const& right = face.side() > 0 ? remote : interior;
    Velocity const compression = left.velocity[axis] - right.velocity[axis];
    bool const shock = evolveGas && compression > Velocity{} &&
        compression > 0.1 * std::max(soundSpeed(left, gamma), soundSpeed(right, gamma));
    return {rusanov(left, right, axis, gamma, face.radiation(), evolveGas), shock};
}

namespace {

    // All leaves use the same SSP RK stage. A leaf owns its positive faces,
    // including the periodic seam, and any negative physical boundaries.
    // Integrate each subface once so a coarse leaf sees exactly the fluxes
    // used by its four fine neighbors, without a separate reflux register.
    Derivative adaptiveDerivative(Grid const& grid, Config const& config,
        std::vector<Conserved> const& gas, std::vector<EnergyDensity> const& radiation,
        bool coupled) {
        Derivative result;
        if (config.hydro) {
            result.gas.resize(grid.size());
            result.entropy.resize(grid.size());
        }
        if (coupled) {
            result.radiation.resize(grid.size());
        }
        result.shockHeating.resize(grid.size());

        // Piecewise constant leaf states require no Cartesian ghost stencils.
        std::vector<Primitive> states;
        states.reserve(grid.size());
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            states.push_back(makeHydroPrimitive(
                gas[cell], config.gamma, grid.diffusion[cell] ? radiation[cell] : EnergyDensity{}));
        }

        auto deposit = [&](size_t cell, int axis, int side, int neighbor, Area area,
                           LeafFlux const& resultFace, Primitive const&) {
            bool const boundary = neighbor < 0;
            size_t const other = boundary ? cell : static_cast<size_t>(neighbor);
            auto const& [flux, shock] = resultFace;

            auto apply = [&](size_t leaf, Area outwardArea) {
                Volume const volume = grid.cellVolume(leaf);
                auto const weight = outwardArea / volume;
                if (config.hydro) {
                    result.gas[leaf] = result.gas[leaf] - flux.gas * weight;
                    result.entropy[leaf] -= flux.entropy * weight;
                    result.shockHeating[leaf] |= shock;
                }
                if (grid.diffusion[leaf]) {
                    // Subtracting the cell velocity leaves the closed-surface
                    // divergence unchanged and gives zero work for a uniform
                    // translation, even when the face is split into quarters.
                    Frequency const divergence =
                        (flux.velocity - states[leaf].velocity[axis]) * weight;
                    double const f = diffusionFraction(grid, leaf);
                    EnergyDensityRate const work = (f * radiation[leaf] / 3.0) * divergence;
                    result.radiation[leaf] -= (flux.radiation * weight + work) / f;
                    if (config.hydro) {
                        result.gas[leaf].energy += work;
                    } else {
                        result.externalWorkRate += volume * work;
                    }
                }
            };

            Area const outward = side > 0 ? area : -area;
            apply(cell, outward);
            if (boundary) {
                result.outwardGasEnergyRate += outward * flux.gas.energy;
                result.outwardRadiationEnergyRate += outward * flux.radiation;
            } else {
                apply(other, -outward);
            }
        };

        auto visit = [&](auto const& face) {
            for (size_t cell = 0; cell < grid.size(); ++cell) {
                Position const width = grid.spacing(cell);
                for (int axis = 0; axis < 3; ++axis) {
                    Area const area = width[(axis + 1) % 3] * width[(axis + 2) % 3];
                    if (grid.adjacent(cell, axis, -1).front() < 0) {
                        face(cell, axis, -1, -1, area);
                    }
                    auto const neighbors = grid.adjacent(cell, axis, 1);
                    // A fine owner already spans only its share of a coarse face.
                    Area const subface = area / static_cast<double>(neighbors.size());
                    for (int const neighbor : neighbors) {
                        if (neighbor != static_cast<int>(cell)) {
                            face(cell, axis, 1, neighbor, subface);
                        }
                    }
                }
            }
        };
        hydro_detail::stage(
            grid, config, states, visit, [&](size_t i) -> Primitive const& { return states[i]; },
            deposit);
        return result;
    }

    // Each parent level takes one SSP RK2 step while its children take two.
    // A coarse Euler prediction supplies time-interpolated ghost states. The
    // actual coarse/fine fluxes come exclusively from the two fine steps,
    // including their matching pressure work and entropy transfer.
    class HydroSubcycle {
        struct Change {
            Conserved gas{};
            EnergyDensity radiation{};
            EnergyDensity entropy{};
            bool shock = false;
        };

        Grid& grid;
        Config const& config;
        std::vector<std::vector<size_t>> levels;
        // The accepted fields remain untouched until all levels succeed.
        std::vector<Conserved> gas;
        std::vector<EnergyDensity> radiation;
        std::vector<Primitive> state;
        std::vector<Change> changes;
        Energy escapedGas{}, escapedRadiation{}, externalWork{};
        size_t leafSteps = 0;

        Primitive current(size_t i) const {
            return makeHydroPrimitive(config.hydro ? gas[i] : grid.gas[i], config.gamma,
                grid.diffusion[i] ? radiation[i] : EnergyDensity{});
        }

        // The parent has formed its predictor at the end of the coarse
        // interval, but its conservative fields are still at the start.
        Primitive parentState(size_t i, int phase) const {
            if (phase == 2) {
                return state[i];
            }
            auto const start = current(i);
            if (phase == 0) {
                return start;
            }
            return detail::combinePrimitives(
                start, state[i], [](auto a, auto b) { return .5 * (a + b); });
        }

        void deposit(Change& change, size_t i, Primitive const& local, int axis, Area outward,
            Time weight, LeafFlux const& face, bool predictor = false) {
            auto const volume = grid.cellVolume(i);
            auto const scale = weight * (outward / volume);
            if (config.hydro) {
                change.gas = change.gas - face.flux.gas * scale;
                change.entropy -= face.flux.entropy * scale;
                change.shock |= face.shock;
            }
            if (grid.diffusion[i]) {
                double const f = diffusionFraction(grid, i);
                EnergyDensity const work =
                    (f * local.radiation / 3.) * (face.flux.velocity - local.velocity[axis]) * scale;
                change.radiation -= (face.flux.radiation * scale + work) / f;
                if (config.hydro) {
                    change.gas.energy += work;
                } else if (!predictor) {
                    externalWork += volume * work;
                }
            }
        }

        // Same-level pairs use the positive face. At a level jump only
        // the finer leaf owns the face, in either orientation. Its area is
        // exactly the common subface area, including across periodic seams.
        void sweep(int level, int phase, Time weight) {
            if (levels[level].empty()) {
                return;
            }
            auto visit = [&](auto const& face) {
                for (size_t i : levels[level]) {
                    auto const width = grid.spacing(i)[0];
                    for (int axis = 0; axis < 3; ++axis) {
                        for (int side : {-1, 1}) {
                            auto const neighbors = grid.adjacent(i, axis, side);
                            if (neighbors.size() > 1) {
                                continue;
                            }
                            int const neighbor = neighbors.front();
                            bool const boundary = neighbor < 0;
                            size_t const j = boundary ? i : static_cast<size_t>(neighbor);
                            bool const parent = grid.level(j) < level;
                            if (!boundary && (j == i || (!parent && side < 0))) {
                                continue;
                            }
                            face(i, axis, side, neighbor, width * width);
                        }
                    }
                }
            };
            auto neighborState = [&](size_t j) {
                return grid.level(j) < level ? parentState(j, phase) : state[j];
            };
            auto apply = [&](size_t i, int axis, int side, int neighbor, Area area,
                             LeafFlux const& face, Primitive const& remote) {
                Area const outward = side > 0 ? area : -area;
                deposit(changes[i], i, state[i], axis, outward, weight, face);
                if (neighbor < 0) {
                    escapedGas += weight * outward * face.flux.gas.energy;
                    escapedRadiation += weight * outward * face.flux.radiation;
                } else {
                    deposit(changes[neighbor], neighbor, remote, axis, -outward, weight, face);
                }
            };
            hydro_detail::stage(grid, config, state, visit, neighborState, apply);
        }

        // Entropy includes the old pressure-root density, while conservative
        // changes are increments from the untouched start of this interval.
        bool update(size_t i, Change const& change, bool commit) {
            Conserved next = config.hydro ? gas[i] + change.gas : grid.gas[i];
            EnergyDensity entropy = change.entropy;
            if (config.hydro &&
                !synchronizePhysical(next, entropy, config.gamma, change.shock)) {
                return false;
            }
            EnergyDensity energy{};
            if (grid.diffusion[i]) {
                energy = radiation[i] + change.radiation;
                if (!(energy >= EnergyDensity{}) || !units::isfinite(energy)) {
                    return false;
                }
            }
            state[i] = makeHydroPrimitive(next, config.gamma, energy);
            if (commit) {
                if (config.hydro) {
                    gas[i] = next;
                }
                if (grid.diffusion[i]) {
                    radiation[i] = energy;
                }
            }
            return true;
        }

        bool advance(int level, int phase, Time dt) {
            for (size_t i : levels[level]) {
                changes[i] = {};
            }
            sweep(level, phase, .5 * dt);
            for (size_t i : levels[level]) {
                // Double the first RK weight for the Euler predictor. Its
                // subfaces only predict this level and never enter a ledger.
                auto trial = changes[i];
                trial.gas = trial.gas * 2.;
                trial.radiation *= 2.;
                trial.entropy = state[i].pressureRoot + 2. * trial.entropy;
                changes[i].entropy += state[i].pressureRoot;
                if (static_cast<size_t>(level + 1) < levels.size()) {
                    auto const width = grid.spacing(i)[0];
                    for (int axis = 0; axis < 3; ++axis) {
                        for (int side : {-1, 1}) {
                            auto const neighbors = grid.adjacent(i, axis, side);
                            if (neighbors.size() == 1) {
                                continue;
                            }
                            Area const area = (.25 * side) * width * width;
                            for (int const j : neighbors) {
                                auto const id =
                                    hydro_detail::descriptor(grid, config, i, axis, side, j);
                                auto face =
                                    solveLeafFace(id, state[i], state[j], config.gamma, config.hydro);
                                hydro_detail::applyAperture(
                                    grid, config, id, state[i], state[j], abs(area), face);
                                deposit(trial, i, state[i], axis, area, dt, face, true);
                            }
                        }
                    }
                }
                if (!update(i, trial, false)) {
                    return false;
                }
            }
            if (static_cast<size_t>(level + 1) < levels.size() &&
                (!advance(level + 1, 0, .5 * dt) || !advance(level + 1, 1, .5 * dt))) {
                return false;
            }
            sweep(level, phase + 1, .5 * dt);
            for (size_t i : levels[level]) {
                if (!update(i, changes[i], true)) {
                    return false;
                }
            }
            leafSteps += levels[level].size();
            return true;
        }

    public:
        HydroSubcycle(Grid& meshGrid, Config const& settings, bool coupled)
          : grid(meshGrid)
          , config(settings)
          , gas(config.hydro ? grid.gas : std::vector<Conserved>{})
          , radiation(coupled ? grid.radiation : std::vector<EnergyDensity>{})
          , changes(grid.size()) {
            state.reserve(grid.size());
            for (size_t i = 0; i < grid.size(); ++i) {
                size_t const level = grid.level(i);
                if (levels.size() <= level) {
                    levels.resize(level + 1);
                }
                levels[level].push_back(i);
                state.push_back(current(i));
            }
        }

        void step(Time dt, Diagnostics& diagnostics) {
            if (!advance(0, 0, dt)) {
                throw std::runtime_error("Nonphysical subcycled hydro stage; reduce the timestep");
            }
            if (config.hydro) {
                grid.gas.swap(gas);
            }
            if (!radiation.empty()) {
                grid.radiation.swap(radiation);
            }
            diagnostics.escapedGas += escapedGas;
            diagnostics.escapedRadiation += escapedRadiation;
            diagnostics.externalWork += externalWork;
            diagnostics.hydroLeafSteps += leafSteps;
        }
    };

    Derivative derivative(Grid const& grid, Config const& config, std::vector<Conserved> const& gas,
        std::vector<EnergyDensity> const& radiation, bool coupled, bool secondOrder,
        std::vector<Flux>& fluxes) {
        if (grid.mesh) {
            return adaptiveDerivative(grid, config, gas, radiation, coupled);
        }
        HydroReconstruction const reconstruction =
            reconstructHydro(grid, config, gas, radiation, secondOrder);
        std::vector<EnergyDensityRate> externalWork(config.hydro ? 0 : grid.size());

        Derivative result;
        result.gas.resize(grid.size());
        result.radiation.resize(grid.size());
        result.entropy.resize(grid.size());
        result.shockHeating.resize(grid.size());
        std::array<int, 3> const cells{grid.nx, grid.ny, grid.nz};
        for (int axis = 0; axis < 3; ++axis) {
            auto dimensions = cells;
            ++dimensions[axis];
            size_t const count = static_cast<size_t>(dimensions[0]) * dimensions[1] * dimensions[2];
            {
                std::array<int, 3> position{};
                for (size_t face = 0; face < count; ++face) {
                    auto leftPosition = position;
                    auto rightPosition = position;
                    --leftPosition[axis];
                    bool const lowBoundary = position[axis] == 0;
                    bool const highBoundary = position[axis] == cells[axis];
                    Primitive left{}, right{};
                    bool radiationFace = false;
                    double radiationArea = 1.0;
                    if ((lowBoundary || highBoundary) && config.boundary != Boundary::periodic) {
                        auto const inside = lowBoundary ? rightPosition : leftPosition;
                        size_t const cell = grid.index(inside[0], inside[1], inside[2]);
                        // Reflecting walls carry diffusion pressure traction.
                        // Open boundaries receive radiation momentum/energy from
                        // their transport leakage, including the advective part.
                        radiationFace =
                            grid.diffusion[cell] && config.boundary == Boundary::reflecting;
                        if (radiationFace && !grid.diffusionRegion.empty()) {
                            auto polygon = cut_cell::cartesianFace(
                                cellLower(grid, cell), grid.h, axis, lowBoundary ? -1 : 1);
                            if (grid.diffusionRegion[cell].cut) {
                                polygon = cut_cell::clip(polygon, grid.diffusionRegion[cell].plane);
                            }
                            radiationArea = cut_cell::area(polygon) / (grid.volume / grid.h[axis]);
                        }
                        left = reconstruction.face(cell, axis, lowBoundary ? -1.0 : 1.0);
                        right = left;
                        if (config.boundary == Boundary::reflecting) {
                            if (lowBoundary) {
                                left.velocity[axis] = -left.velocity[axis];
                            }
                            if (highBoundary) {
                                right.velocity[axis] = -right.velocity[axis];
                            }
                        }
                    } else {
                        if (lowBoundary) {
                            leftPosition[axis] = cells[axis] - 1;
                        }
                        if (highBoundary) {
                            rightPosition[axis] = 0;
                        }
                        size_t const leftCell =
                            grid.index(leftPosition[0], leftPosition[1], leftPosition[2]);
                        size_t const rightCell =
                            grid.index(rightPosition[0], rightPosition[1], rightPosition[2]);
                        // Radiation transport owns the complete fixed-face current
                        // and its gas impulse/work at diffusion/streaming faces.
                        radiationFace = grid.diffusion[leftCell] && grid.diffusion[rightCell];
                        if (radiationFace && !grid.diffusionRegion.empty()) {
                            radiationArea = sharedDiffusionArea(grid, config, leftCell, axis, 1) /
                                (grid.volume / grid.h[axis]);
                            radiationFace = radiationArea > 0.0;
                        }
                        left = reconstruction.face(leftCell, axis, 1.0);
                        right = reconstruction.face(rightCell, axis, -1.0);
                    }
                    fluxes[face] =
                        rusanov(left, right, axis, config.gamma, radiationFace, config.hydro);
                    if (radiationFace && radiationArea < 1.0) {
                        // Material occupies the full face; radiation pressure and
                        // advection act only across its shared diffusion aperture.
                        Flux const material =
                            rusanov(left, right, axis, config.gamma, false, config.hydro);
                        fluxes[face].gas =
                            material.gas + radiationArea * (fluxes[face].gas - material.gas);
                        fluxes[face].entropy = material.entropy +
                            radiationArea * (fluxes[face].entropy - material.entropy);
                        fluxes[face].radiation *= radiationArea;
                    }
                    advanceCoordinates(position, dimensions);
                }
            }
            {
                std::array<int, 3> position{};
                for (size_t cell = 0; cell < grid.size(); ++cell) {
                    size_t const lowFace = faceIndex(position, dimensions);
                    ++position[axis];
                    size_t const highFace = faceIndex(position, dimensions);
                    --position[axis];
                    if (config.hydro) {
                        int const low = grid.neighbor(cell, axis, -1, config.boundary);
                        int const high = grid.neighbor(cell, axis, 1, config.boundary);
                        Primitive left = low < 0 ? reconstruction.states[cell] :
                                                   reconstruction.states[static_cast<size_t>(low)];
                        Primitive right = high < 0 ?
                            reconstruction.states[cell] :
                            reconstruction.states[static_cast<size_t>(high)];
                        if (config.boundary == Boundary::reflecting) {
                            if (low < 0) {
                                left.velocity[axis] = -left.velocity[axis];
                            }
                            if (high < 0) {
                                right.velocity[axis] = -right.velocity[axis];
                            }
                        }
                        // Relative contraction is unchanged by a uniform boost.
                        // A resolved compressive stencil marks shock heating even
                        // when the lab kinetic energy hides it from the e/E test.
                        if (left.velocity[axis] - right.velocity[axis] > 0.1 *
                                std::max(soundSpeed(left, config.gamma),
                                    soundSpeed(right, config.gamma))) {
                            result.shockHeating[cell] = 1;
                        }
                        result.gas[cell] = result.gas[cell] -
                            (fluxes[highFace].gas - fluxes[lowFace].gas) / grid.h[axis];
                        result.entropy[cell] -=
                            (fluxes[highFace].entropy - fluxes[lowFace].entropy) / grid.h[axis];
                    }
                    if (coupled && grid.diffusion[cell]) {
                        // The gas flux contains P_r u. Pairing these local sources
                        // leaves a conservative total-energy flux and implements
                        // -u.grad(P_r) in gas energy, -P_r div(u) in radiation.
                        double const fraction = diffusionFraction(grid, cell);
                        EnergyDensityRate const work = (fraction * radiation[cell] / 3.0) *
                            (fluxes[highFace].velocity - fluxes[lowFace].velocity) / grid.h[axis];
                        if (config.hydro) {
                            result.gas[cell].energy += work;
                        } else {
                            externalWork[cell] += work;
                        }
                        result.radiation[cell] -=
                            (work +
                                (fluxes[highFace].radiation - fluxes[lowFace].radiation) /
                                    grid.h[axis]) /
                            fraction;
                    }
                    advanceCoordinates(position, cells);
                }
            }
            if (config.boundary != Boundary::periodic) {
                // The surface integral includes possible boundary inflow.
                int const tangentA = (axis + 1) % 3;
                int const tangentB = (axis + 2) % 3;
                Area const area = grid.volume / grid.h[axis];
                for (int a = 0; a < cells[tangentA]; ++a) {
                    for (int b = 0; b < cells[tangentB]; ++b) {
                        std::array<int, 3> position{};
                        position[tangentA] = a;
                        position[tangentB] = b;
                        auto const& lowFlux = fluxes[faceIndex(position, dimensions)];
                        position[axis] = cells[axis];
                        auto const& highFlux = fluxes[faceIndex(position, dimensions)];
                        result.outwardGasEnergyRate +=
                            area * (highFlux.gas.energy - lowFlux.gas.energy);
                        result.outwardRadiationEnergyRate +=
                            area * (highFlux.radiation - lowFlux.radiation);
                    }
                }
            }
        }
        if (!config.hydro) {
            for (EnergyDensityRate const& work : externalWork) {
                result.externalWorkRate += grid.volume * work;
            }
        }
        return result;
    }

    bool tryStep(Grid& grid, Config const& config, Time dt, bool coupled, bool secondOrder,
        Energy& escapedGas, Energy& escapedRadiation, Energy& externalWork) {
        // All three sweeps and both RK stages share one face buffer. Only the
        // current axis's prefix is read, and every face in that prefix is rewritten.
        size_t const largestFaceCount = grid.size() +
            std::max({static_cast<size_t>(grid.ny) * grid.nz,
                static_cast<size_t>(grid.nx) * grid.nz, static_cast<size_t>(grid.nx) * grid.ny});
        std::vector<Flux> fluxes(grid.mesh ? 0 : largestFaceCount);
        std::vector<EnergyDensity> initialEntropy(grid.size()), entropyStage(grid.size());
        if (config.hydro) {
            for (size_t cell = 0; cell < grid.size(); ++cell) {
                initialEntropy[cell] =
                    entropyDensity(pressure(grid.gas[cell], config.gamma), config.gamma);
            }
        }
        auto const firstDerivative =
            derivative(grid, config, grid.gas, grid.radiation, coupled, secondOrder, fluxes);
        std::vector<Conserved> stage = grid.gas;
        std::vector<EnergyDensity> radiationStage = grid.radiation;
        {
            Conserved* stageValues = stage.data();
            Conserved const* initialValues = grid.gas.data();
            GasRate const* gasRate = firstDerivative.gas.data();
            EnergyDensity* radiationValues = radiationStage.data();
#pragma omp simd
            for (size_t cell = 0; cell < grid.size(); ++cell) {
                if (config.hydro) {
                    stageValues[cell] = initialValues[cell] + dt * gasRate[cell];
                    entropyStage[cell] = initialEntropy[cell] + dt * firstDerivative.entropy[cell];
                }
                if (coupled && grid.diffusion[cell]) {
                    radiationValues[cell] += dt * firstDerivative.radiation[cell];
                }
            }
        }
        if (!synchronizeStage(
                grid, config, coupled, stage, radiationStage, entropyStage, firstDerivative)) {
            return false;
        }
        auto const secondDerivative =
            derivative(grid, config, stage, radiationStage, coupled, secondOrder, fluxes);
        {
            Conserved* stageValues = stage.data();
            Conserved const* initialValues = grid.gas.data();
            GasRate const* gasRate = secondDerivative.gas.data();
            EnergyDensity* radiationValues = radiationStage.data();
#pragma omp simd
            for (size_t cell = 0; cell < grid.size(); ++cell) {
                if (config.hydro) {
                    stageValues[cell] =
                        0.5 * (initialValues[cell] + stageValues[cell] + dt * gasRate[cell]);
                    entropyStage[cell] = 0.5 *
                        (initialEntropy[cell] + entropyStage[cell] +
                            dt * secondDerivative.entropy[cell]);
                }
                if (coupled && grid.diffusion[cell]) {
                    radiationValues[cell] = 0.5 *
                        (grid.radiation[cell] + radiationValues[cell] +
                            dt * secondDerivative.radiation[cell]);
                }
            }
        }
        if (!synchronizeStage(grid, config, coupled, stage, radiationStage, entropyStage,
                firstDerivative, &secondDerivative)) {
            return false;
        }
        escapedGas = 0.5 * dt *
            (firstDerivative.outwardGasEnergyRate + secondDerivative.outwardGasEnergyRate);
        escapedRadiation = 0.5 * dt *
            (firstDerivative.outwardRadiationEnergyRate +
                secondDerivative.outwardRadiationEnergyRate);
        externalWork =
            0.5 * dt * (firstDerivative.externalWorkRate + secondDerivative.externalWorkRate);
        if (config.hydro) {
            grid.gas.swap(stage);
        }
        if (coupled) {
            grid.radiation.swap(radiationStage);
        }
        return true;
    }

}    // namespace

EnergyDensity internalEnergy(Conserved const& gas) {
    if (!(gas.density > Density{})) {
        return units::make<EnergyDensity>(std::numeric_limits<double>::quiet_NaN());
    }
    // Invalid evolved auxiliaries must remain invalid, rather than being
    // silently replaced by a different energy estimate. Exact zero denotes
    // the default auxiliary in pre-dual-energy aggregate initializers.
    if (gas.thermalEnergy != EnergyDensity{} &&
        (!(gas.thermalEnergy > EnergyDensity{}) || !units::isfinite(gas.thermalEnergy))) {
        return gas.thermalEnergy;
    }
    EnergyDensity const thermal = gas.energy - kineticEnergy(gas);
    return reliableThermalEnergy(gas, thermal) || gas.thermalEnergy == EnergyDensity{} ?
        thermal : gas.thermalEnergy;
}

Pressure pressure(Conserved const& gas, double gamma) {
    if (!(gas.density > Density{})) {
        return units::make<Pressure>(std::numeric_limits<double>::quiet_NaN());
    }
    return (gamma - 1.0) * internalEnergy(gas);
}

Temperature temperature(Conserved const& gas, SpecificHeat cv) {
    if (!(gas.density > Density{})) {
        return units::make<Temperature>(std::numeric_limits<double>::quiet_NaN());
    }
    return internalEnergy(gas) / (gas.density * cv);
}

Time hydroTimeStep(Grid const& grid, Config const& config) {
    bool const coupled = coupledDiffusion(grid);
    if (!config.hydro && !coupled) {
        return units::make<Time>(std::numeric_limits<double>::infinity());
    }
    if (coupled && !physicalRadiation(grid, grid.radiation)) {
        throw std::runtime_error(
            "Cannot calculate hydro timestep from a nonphysical radiation state");
    }
    Frequency maximum{};
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        if (!physical(grid.gas[cell])) {
            throw std::runtime_error(
                "Cannot calculate hydro timestep from a nonphysical gas state");
        }
        // CFL needs pressure and velocity, not the expensive pressure-root
        // entropy primitive used for reconstructed fluxes.
        Conserved const& gas = grid.gas[cell];
        // The aperture Rusanov solver uses intrinsic diffusion pressure.
        // Match that wave-speed bound before applying the fV small-cell CFL.
        EnergyDensity const radiationEnergy =
            grid.diffusion[cell] ? grid.radiation[cell] : EnergyDensity{};
        Velocity const acousticSpeed = config.hydro ?
            sqrt((config.gamma * pressure(gas, config.gamma) + (4.0 / 9.0) * radiationEnergy) /
                gas.density) :
            Velocity{};
        Position const width = grid.mesh ? grid.spacing(cell) : grid.h;
        Frequency rate{};
        for (int axis = 0; axis < 3; ++axis) {
            rate += (abs(gas.momentum[axis] / gas.density) + acousticSpeed) / width[axis];
        }
        if (!grid.diffusionRegion.empty() && grid.diffusion[cell]) {
            // Explicit aperture advection evolves intrinsic E in fV.
            // A conservative small-cell bound protects both RK stages.
            rate /= diffusionFraction(grid, cell);
        }
        // A level-L leaf takes 2^L steps during one root interval.
        if (config.subcycle && grid.mesh) {
            rate /= static_cast<double>(1u << grid.level(cell));
        }
        maximum = std::max(maximum, rate);
    }
    return maximum > Frequency{} ? config.cfl / maximum :
                                   units::make<Time>(std::numeric_limits<double>::infinity());
}

void hydroStep(Grid& grid, Config const& config, Time dt, Diagnostics& diagnostics) {
    step_detail::advanceHydro(grid, config, dt, diagnostics, step_detail::Input::unchecked);
}

void step_detail::advanceHydro(
    Grid& grid, Config const& config, Time dt, Diagnostics& diagnostics, Input input) {
    if (dt == Time{}) {
        return;
    }
    bool const coupled = coupledDiffusion(grid);
    if (!config.hydro && !coupled) {
        return;
    }
    if (!(dt > Time{}) || !units::isfinite(dt)) {
        throw std::runtime_error("Hydro timestep must be finite and positive");
    }
#ifndef NDEBUG
    input = Input::unchecked;
#endif
    if (input == Input::unchecked) {
        if (!physical(grid.gas)) {
            throw std::runtime_error("Hydro input contains nonphysical gas states");
        }
        if (coupled && !physicalRadiation(grid, grid.radiation)) {
            throw std::runtime_error("Hydro input contains nonphysical radiation states");
        }
    }
    if (config.subcycle && grid.mesh) {
        HydroSubcycle(grid, config, coupled).step(dt, diagnostics);
        return;
    }
    Energy escapedGas{}, escapedRadiation{}, externalWork{};
    // The leaf solver is already first order in space. If positivity fails,
    // advanceStep retries the synchronized interval at a smaller timestep.
    if ((grid.mesh ||
            !tryStep(
                grid, config, dt, coupled, true, escapedGas, escapedRadiation, externalWork)) &&
        !tryStep(grid, config, dt, coupled, false, escapedGas, escapedRadiation, externalWork)) {
        throw std::runtime_error(
            "Hydro positivity failed even at first order; reduce the timestep or CFL number");
    }
    if (config.hydro) {
        diagnostics.escapedGas += escapedGas;
    }
    diagnostics.escapedRadiation += escapedRadiation;
    diagnostics.externalWork += externalWork;
    diagnostics.hydroLeafSteps += grid.size();
}

}    // namespace mcfld
