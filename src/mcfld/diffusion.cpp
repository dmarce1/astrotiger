#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "distribution.hpp"
#include "mcfld/simd.hpp"
#include "p1_interface.hpp"
#include "radiation_detail.hpp"

namespace mcfld {
using namespace radiation_detail;

namespace {
    // Integrate the two P1 half-cell resistances in the same order on
    // local and remote uniform faces. Keep the common case unscaled.
    double uniformWeight(Length travel, Extinction a, Extinction b, Length width) {
        double const peak = std::max(a.value(), b.value());
        double const h = width.value();
        if (peak >= 0x1p-510 && peak <= 0x1p510 && h >= 0x1p-254 && h <= 0x1p254) {
            Extinction const faceSigma = .5 * (a + b);
            return travel / (3. * faceSigma * width * width);
        }
        if (!units::isfinite(a) || !units::isfinite(b) || !units::isfinite(travel) ||
            !std::isfinite(h) || !(peak > 0. && h > 0.)) {
            throw RetryRadiationStep("invalid uniform optical resistance");
        }
        // The resistance may be finite even when a+b or 3*faceSigma
        // overflows. Normalize before adding and restore the exponent
        // only after division, so the two widths also stay in range.
        int s = 0, w = 0, t = 0;
        std::frexp(peak, &s);
        double const face = .5 * (std::scalbn(a.value(), -s) + std::scalbn(b.value(), -s));
        double const dx = std::frexp(h, &w);
        double const path = std::frexp(travel.value(), &t);
        return std::scalbn(path / (3. * face * dx * dx), t - s - 2 * w);
    }

    void solveDiffusion(Config const& config, Time dt, Diagnostics& diagnostics,
        std::vector<double> const& diagonal, std::vector<EnergyDensity> const& rhs,
        std::vector<EnergyDensity>& x, auto const& apply,
        DiffusionMatrix const* matrix = nullptr, Grid const* mesh = nullptr) {
        size_t const count = rhs.size();
        auto dot = [count](auto const& a, auto const& b) {
            return simdDot(a.data(), b.data(), 0, count);
        };
        EnergyDensity const sourceNorm =
            std::max(sqrt(dot(rhs, rhs)), units::make<EnergyDensity>(1e-99));
        EnergyDensity const target = config.linearTolerance * sourceNorm;
        auto verify = [&](auto& product, int iteration, EnergyDensity initialResidualNorm,
                          EnergyDensity recursiveResidualNorm) {
            apply(x, product);
            for (size_t cell = 0; cell < count; ++cell) {
                product[cell] = rhs[cell] - product[cell];
                if (x[cell] < EnergyDensity{} || !units::isfinite(x[cell])) {
                    throw RetryRadiationStep("negative/nonfinite diffusion stage energy");
                }
            }
            EnergyDensity const residualNorm = sqrt(dot(product, product));
            if (!units::isfinite(residualNorm) || residualNorm > 2.0 * target) {
                auto const [minimumDiagonal, maximumDiagonal] =
                    std::minmax_element(diagonal.begin(), diagonal.end());
                std::ostringstream detail;
                detail.precision(17);
                detail << "diffusion linear solve failed to converge: dt=" << dt.value()
                       << " s, iterations=" << iteration << '/' << config.linearIterations
                       << ", true relative residual=" << residualNorm / sourceNorm
                       << ", recursive relative residual=" << recursiveResidualNorm / sourceNorm
                       << ", initial relative residual=" << initialResidualNorm / sourceNorm
                       << ", target=" << target.value() << ", rhs norm=" << sourceNorm.value()
                       << " erg/cm^3, diagonal range=[" << *minimumDiagonal << ','
                       << *maximumDiagonal << ']';
                throw RetryRadiationStep(detail.str());
            }
            diagnostics.linearIterations += iteration;
            diagnostics.linearResidual = residualNorm / sourceNorm;
        };
        if (config.distribution || config.cuda) {
            if (!matrix)
                throw std::logic_error("Missing MCFLD diffusion stencil");
            std::vector<double> packed(count);
            for (size_t i = 0; i < count; ++i)
                packed[i] = rhs[i].value();
            CgResult result{};
            if (config.distribution) {
                result = config.distribution->solve(*mesh, *matrix, diagonal, packed,
                    target.value(), config.linearIterations);
                diagnostics.diffusionGhostValues += result.ghostValues;
                diagnostics.diffusionGhostReads += result.ghostReads;
            }
#ifdef OCTOII_MCFLD_CUDA
            else {
                result = solveDiffusionCuda(
                    *matrix, diagonal, packed, target.value(), config.linearIterations);
            }
#endif
            for (size_t i = 0; i < count; ++i)
                x[i] = make<EnergyDensity>(packed[i]);
            std::vector<EnergyDensity> product(count);
            verify(product, result.iterations, make<EnergyDensity>(result.initialNorm),
                make<EnergyDensity>(result.recursiveNorm));
            return;
        }
        std::vector<EnergyDensity> residual(count), direction(count), product(count);
        // Jacobi-preconditioned conjugate gradients on the symmetric positive
        // implicit-stage matrix. A source-scaled initial guess avoids subtracting
        // enormous absorption terms from the old radiation state in stiff cells.
#pragma omp simd
        for (size_t cell = 0; cell < count; ++cell) {
            x[cell] = rhs[cell] / diagonal[cell];
        }
        apply(x, product);
#pragma omp simd
        for (size_t cell = 0; cell < count; ++cell) {
            residual[cell] = rhs[cell] - product[cell];
            direction[cell] = residual[cell] / diagonal[cell];
        }
        auto rz = dot(residual, direction);
        EnergyDensity const initialResidualNorm = sqrt(dot(residual, residual));
        auto recursiveResidualNorm = initialResidualNorm;
        int iteration = 0;
        while (iteration < config.linearIterations) {
            if (recursiveResidualNorm <= target) {
                // Recursive CG residuals can drift through cancellation. Verify
                // against the actual matrix and restart the correction if needed,
                // keeping all corrections within the configured iteration budget.
                apply(x, product);
#pragma omp simd
                for (size_t cell = 0; cell < count; ++cell) {
                    residual[cell] = rhs[cell] - product[cell];
                }
                recursiveResidualNorm = sqrt(dot(residual, residual));
                if (recursiveResidualNorm <= target) {
                    break;
                }
#pragma omp simd
                for (size_t cell = 0; cell < count; ++cell) {
                    direction[cell] = residual[cell] / diagonal[cell];
                }
                rz = dot(residual, direction);
            }
            apply(direction, product);
            auto const denominator = dot(direction, product);
            if (!(denominator > decltype(denominator){})) {
                throw std::runtime_error("diffusion linear solve lost positive definiteness");
            }
            double const alpha = rz / denominator;
            // Once A*p has updated the residual its storage is free for
            // z = M^-1*r. Fuse x and p only, keeping the residual subtraction
            // and the dot products in the same order on all backends.
#pragma omp simd
            for (size_t cell = 0; cell < count; ++cell) {
                x[cell] = make<EnergyDensity>(
                    std::fma(alpha, direction[cell].value(), x[cell].value()));
                residual[cell] -= alpha * product[cell];
                product[cell] = residual[cell] / diagonal[cell];
            }
            auto const& z = product;
            auto const nextRz = dot(residual, z);
            double const beta = nextRz / rz;
#pragma omp simd
            for (size_t cell = 0; cell < count; ++cell) {
                direction[cell] = make<EnergyDensity>(
                    std::fma(beta, direction[cell].value(), z[cell].value()));
            }
            rz = nextRz;
            recursiveResidualNorm = sqrt(dot(residual, residual));
            ++iteration;
        }
        verify(product, iteration, initialResidualNorm, recursiveResidualNorm);
    }

    void solveRows(Config const& config, Grid const& grid, Time dt, Diagnostics& diagnostics,
        DiffusionMatrix const& rows, std::vector<double> const& diagonal,
        std::vector<EnergyDensity> const& rhs, std::vector<EnergyDensity>& x) {
        auto apply = [&](auto const& in, auto& out) {
            for (size_t cell = 0; cell < grid.size(); ++cell) {
                auto value = diagonal[cell] * in[cell];
                for (int k = rows.offset[cell]; k < rows.offset[cell + 1]; ++k)
                    value -= rows.weight[k] * in[rows.column[k]];
                out[cell] = value;
            }
        };
        solveDiffusion(config, dt, diagnostics, diagonal, rhs, x, apply, &rows, &grid);
    }
}    // namespace

void Radiation::diffuseSubcell(Grid& grid, Time dt, std::vector<double> const& fleck,
    std::vector<EnergyDensity> const& emission, std::vector<EnergyDensity> const& incomingMoment,
    Diagnostics& diagnostics, double implicitness, RadiationClock clock, P1Currents* currents) {
    diagnostics.linearIterations = 0;
    diagnostics.linearResidual = 0.0;
    size_t const count = grid.size();
    // Scale by sqrt(diffusive volume / root volume). Both owners use
    // the same aperture and clock span, so the transformed matrix stays
    // symmetric across a split face even for unequal cut fractions.
    auto relativeVolume = [&](size_t i) {
        return diffusionFraction(grid, i) * double(grid.cellVolume(i) / grid.volume);
    };
    std::vector<double> rootVolume(count), diagonal(count, 1.0);
    DiffusionMatrix rows;
    rows.offset.reserve(count + 1);
    std::vector<EnergyDensity> rhs(count), x(count);
    for (size_t cell = 0; cell < count; ++cell) {
        rows.offset.push_back(static_cast<int>(rows.column.size()));
        double const fraction = relativeVolume(cell);
        rootVolume[cell] = std::sqrt(fraction);
        if (!(fraction > 0.0)) {
            continue;
        }
        if (!(sigmaTotal(grid, config_, cell) > Extinction{})) {
            throw std::runtime_error("cut-cell diffusion requires positive extinction");
        }
        rhs[cell] = rootVolume[cell] *
            (grid.radiation[cell] + implicitness * emission[cell] + incomingMoment[cell]);
        diagonal[cell] += implicitness * clock.material(grid, cell, dt) * config_.lightSpeed * fleck[cell] *
            grid.gas[cell].density * grid.kappaAbsorption[cell];
        for (auto const& face : faces_[cell]) {
            if (face.coupled) {
                size_t const adjacent = static_cast<size_t>(face.other);
                if (adjacent == cell) {
                    continue;
                }
                double const resistance = face.opticalDepth + face.neighborOpticalDepth;
                if (!(resistance > 0.0) || !std::isfinite(resistance)) {
                    throw RetryRadiationStep("invalid paired cut-cell optical resistance");
                }
                Time const span = clock.connection(grid, cell, adjacent, dt);
                if (span == Time{}) continue;
                double const conductance = implicitness * span * config_.lightSpeed * face.area /
                    (3.0 * resistance * grid.volume);
                diagonal[cell] += conductance / fraction;
                rows.column.push_back(static_cast<int>(adjacent));
                rows.weight.push_back(
                    conductance / std::sqrt(fraction * relativeVolume(adjacent)));
            } else if (face.other >= 0 || config_.boundary == Boundary::outflow) {
                auto const coefficients =
                    moving_interface::coefficients(frameVelocity_[cell], config_.lightSpeed,
                        face.opticalDepth / face.distance, 2.0 * face.distance, face.normal);
                if (!currents && face.other >= 0 &&
                    !(coefficients.acceptance >= 0.0 && coefficients.acceptance <= 1.0)) {
                    throw RetryRadiationStep("iterated cut-cell leakage is not admissible");
                }
                diagonal[cell] +=
                    implicitness * dt * coefficients.leakage * face.area / (fraction * grid.volume);
            }
        }
    }
    rows.offset.push_back(static_cast<int>(rows.column.size()));
    solveRows(config_, grid, dt, diagnostics, rows, diagonal, rhs, x);
    for (size_t cell = 0; cell < count; ++cell) {
        double const fraction = relativeVolume(cell);
        if (!(fraction > 0.0)) {
            continue;
        }
        grid.radiation[cell] = x[cell] / rootVolume[cell];
        EnergyDensity const absorbed = clock.material(grid, cell, dt) * config_.lightSpeed * fleck[cell] *
            grid.gas[cell].density * grid.kappaAbsorption[cell] * grid.radiation[cell];
        exchange(grid, config_, cell, frameVelocity_[cell], absorbed * (fraction * grid.volume),
            MomentumVector{}, diagnostics);
        for (size_t faceIndex = 0; faceIndex < faces_[cell].size(); ++faceIndex) {
            auto const& face = faces_[cell][faceIndex];
            if (face.coupled || (face.other < 0 && config_.boundary != Boundary::outflow)) {
                continue;
            }
            auto const coefficients =
                moving_interface::coefficients(frameVelocity_[cell], config_.lightSpeed,
                    face.opticalDepth / face.distance, 2.0 * face.distance, face.normal);
            Energy const leakage = dt * face.area * coefficients.leakage * grid.radiation[cell];
            Energy incident{};
            double arrival = 0.;
            Energy const energy = currents && face.other >= 0 ?
                currents->outgoing(P1Currents::cut(cell, faceIndex), leakage,
                    coefficients.acceptance, incident, arrival) : leakage;
            if (face.other < 0) {
                auto const escaped = radiation_frame::toLab(energy *
                        radiation_frame::lorentzFactor(frameVelocity_[cell], config_.lightSpeed),
                    moving_interface::meanDirection(
                        frameVelocity_[cell], config_.lightSpeed, face.normal),
                    frameVelocity_[cell], config_.lightSpeed);
                diagnostics.escapedRadiation += escaped.energy;
                exchange(grid, config_, cell, frameVelocity_[cell], energy - escaped.energy,
                    photonMomentum(-escaped.energy, escaped.direction, config_.lightSpeed),
                    diagnostics);
                continue;
            }
            if (!(energy > Energy{})) {
                continue;
            }
            P1Emission const angular = currents ?
                P1Emission(cell, energy, incident, leakage, arrival, frameVelocity_[cell],
                    config_.lightSpeed, face.normal) :
                P1Emission{};
            checkBatch(packets_);
            diagnostics.diffusionToMc += energy;
            Energy remainingEnergy = energy;
            for (size_t n = 0; n < config_.packetsPerCell; ++n) {
                Packet packet;
                packet.randomState =
                    mix(config_.seed ^ mix(cell + 0x123456789ULL) ^ mix(n + 0x987654321ULL) ^
                        mix(7 * step_ + 3 + 0xabcdefULL) ^ mix(faceIndex + 123));
                packet.cell = static_cast<size_t>(face.other);
                packet.energy = n + 1 == config_.packetsPerCell ?
                    remainingEnergy :
                    energy / static_cast<double>(config_.packetsPerCell);
                remainingEnergy -= packet.energy;
                std::array<double, 3> samples{};
                for (double& sample : samples) {
                    sample = uniform(packet.randomState);
                }
                packet.position = cut_cell::sampleArea(face.polygon, samples);
                if (face.axis >= 0 && grid.wraps(cell, face.axis, face.side)) {
                    packet.position[face.axis] =
                        grid.lower[face.axis] + (face.side > 0 ? Length{} : config_.length);
                }
                placeStreaming(packet, grid);
                auto const emitted = radiation_frame::toLab(packet.energy *
                        radiation_frame::lorentzFactor(frameVelocity_[cell], config_.lightSpeed),
                    angular.sample(
                        frameVelocity_[cell], config_.lightSpeed, face.normal, packet.randomState),
                    frameVelocity_[cell], config_.lightSpeed);
                exchange(grid, config_, cell, frameVelocity_[cell], packet.energy - emitted.energy,
                    photonMomentum(-emitted.energy, emitted.direction, config_.lightSpeed),
                    diagnostics);
                packet.energy = emitted.energy;
                packet.direction = emitted.direction;
                packet.remaining = dt * angular.remaining(uniform(packet.randomState));
                packets_.push_back(packet);
            }
        }
    }
}

void Radiation::diffuse(Grid& grid, Time dt, std::vector<double> const& fleck,
    std::vector<EnergyDensity> const& emission, std::vector<EnergyDensity> const& incomingMoment,
    Diagnostics& diagnostics, double implicitness, RadiationClock clock, P1Currents* currents) {
    if (config_.subcellInterface) {
        diffuseSubcell(grid, dt, fleck, emission, incomingMoment, diagnostics, implicitness, clock,
            currents);
        return;
    }
    diagnostics.linearIterations = 0;
    diagnostics.linearResidual = 0.0;
    size_t const count = grid.size();
    std::vector<double> diagonal(count);
    std::vector<EnergyDensity> rhs(count), x(count);
    if (grid.mesh || config_.cuda || config_.distribution) {
        // Integrate each row over its leaf and normalize by the common
        // root volume. Both sides use the same subface area and two half
        // optical depths, so the matrix passed to CG remains symmetric.
        DiffusionMatrix rows;
        rows.offset.reserve(count + 1);
        for (size_t cell = 0; cell < count; ++cell) {
            rows.offset.push_back(static_cast<int>(rows.column.size()));
            if (!grid.diffusion[cell]) {
                diagonal[cell] = 1.;
                continue;
            }
            if (!(sigmaTotal(grid, config_, cell) > Extinction{})) {
                throw std::runtime_error(
                    "pure diffusion requires positive extinction in every cell");
            }
            double const volume = grid.cellVolume(cell) / grid.volume;
            rhs[cell] = volume *
                (grid.radiation[cell] + implicitness * emission[cell] + incomingMoment[cell]);
            diagonal[cell] = volume *
                (1. +
                    implicitness * clock.material(grid, cell, dt) * config_.lightSpeed *
                        fleck[cell] * grid.gas[cell].density *
                        grid.kappaAbsorption[cell]);
            for (int axis = 0; axis < 3; ++axis) {
                Length const width = grid.spacing(cell)[axis];
                for (int side : {-1, 1}) {
                    int const single =
                        grid.mesh ? -1 : grid.neighbor(cell, axis, side, config_.boundary);
                    auto const neighbors = grid.mesh ? grid.adjacent(cell, axis, side) :
                                                       std::span<int const>(&single, 1);
                    Area const area = grid.cellVolume(cell) / width / double(neighbors.size());
                    auto const sigma = halfCellSigma(grid, config_, cell, axis, side);
                    for (int other : neighbors) {
                        if (other >= 0 && grid.diffusion[other]) {
                            if (cell == size_t(other))
                                continue;
                            // Integrate each shared face on the finer clock. The
                            // same weight enters both rows with opposite flux.
                            Time const span = clock.connection(grid, cell, other, dt);
                            if (span == Time{})
                                continue;
                            auto const remote = halfCellSigma(grid, config_, other, axis, -side);
                            double weight;
                            if (!grid.mesh && config_.distribution) {
                                weight = uniformWeight(
                                    implicitness * span * config_.lightSpeed, sigma, remote, width);
                            } else {
                                double const tau = .5 *
                                    (sigma * width + remote * grid.spacing(other)[axis]);
                                if (!(tau > 0. && std::isfinite(tau)))
                                    throw RetryRadiationStep("invalid paired optical resistance");
                                weight = implicitness * span * config_.lightSpeed * area /
                                    (3. * tau * grid.volume);
                            }
                            diagonal[cell] += weight;
                            rows.column.push_back(other);
                            rows.weight.push_back(weight);
                        } else if (other >= 0 || config_.boundary == Boundary::outflow) {
                            auto const face = moving_interface::coefficients(
                                frameVelocity_[cell], config_.lightSpeed, sigma, width, axis, side);
                            diagonal[cell] += !grid.mesh && config_.distribution ?
                                implicitness * dt * face.leakage / width :
                                implicitness * dt * face.leakage * area / grid.volume;
                        }
                    }
                }
            }
        }
        rows.offset.push_back(static_cast<int>(rows.column.size()));
        solveRows(config_, grid, dt, diagnostics, rows, diagonal, rhs, x);
    } else {
        std::array<std::vector<double>, 6> coupling;
        std::array<std::vector<uint32_t>, 6> neighbors;
        for (int face = 0; face < 6; ++face) {
            coupling[face].resize(count);
            neighbors[face].resize(count);
        }
        for (size_t cell = 0; cell < count; ++cell) {
            for (int face = 0; face < 6; ++face) {
                neighbors[face][cell] = static_cast<uint32_t>(cell);
            }
            diagonal[cell] = 1.0;
            if (!grid.diffusion[cell]) {
                continue;
            }
            if (!(sigmaTotal(grid, config_, cell) > Extinction{})) {
                throw std::runtime_error(
                    "pure diffusion requires positive extinction in every cell");
            }
            rhs[cell] = grid.radiation[cell] + implicitness * emission[cell] + incomingMoment[cell];
            diagonal[cell] += implicitness * dt * config_.lightSpeed * fleck[cell] *
                grid.gas[cell].density * grid.kappaAbsorption[cell];
            for (int axis = 0; axis < 3; ++axis) {
                for (int side : {-1, 1}) {
                    int const face = 2 * axis + (side > 0 ? 1 : 0);
                    int const other = grid.neighbor(cell, axis, side, config_.boundary);
                    if (other == static_cast<int>(cell)) {
                        continue;
                    }
                    if (other >= 0 && grid.diffusion[static_cast<size_t>(other)]) {
                        size_t const adjacent = static_cast<size_t>(other);
                        double const value = uniformWeight(implicitness * dt * config_.lightSpeed,
                            halfCellSigma(grid, config_, cell, axis, side),
                            halfCellSigma(grid, config_, adjacent, axis, -side), grid.h[axis]);
                        diagonal[cell] += value;
                        coupling[face][cell] = value;
                        neighbors[face][cell] = static_cast<uint32_t>(other);
                    } else if (other >= 0 || config_.boundary == Boundary::outflow) {
                        diagonal[cell] += implicitness * dt *
                            moving_interface::coefficients(frameVelocity_[cell], config_.lightSpeed,
                                halfCellSigma(grid, config_, cell, axis, side), grid.h[axis], axis,
                                side)
                                .leakage /
                            grid.h[axis];
                    }
                }
            }
        }
        auto apply = [&](std::vector<EnergyDensity> const& input,
                         std::vector<EnergyDensity>& output) {
            EnergyDensity const* in = input.data();
            EnergyDensity* out = output.data();
            double const* diag = diagonal.data();
            // The six face arrays are contiguous. Zero coefficients point to the
            // same cell, eliminating masked branches from the sparse stencil.
            std::array<double const*, 6> coefficient{};
            std::array<uint32_t const*, 6> adjacent{};
            for (int face = 0; face < 6; ++face) {
                coefficient[face] = coupling[face].data();
                adjacent[face] = neighbors[face].data();
            }
#pragma omp simd
            for (size_t cell = 0; cell < count; ++cell) {
                EnergyDensity value = diag[cell] * in[cell];
                for (int face = 0; face < 6; ++face) {
                    value -= coefficient[face][cell] * in[adjacent[face][cell]];
                }
                out[cell] = value;
            }
        };
        solveDiffusion(config_, dt, diagnostics, diagonal, rhs, x, apply);
    }
    for (size_t cell = 0; cell < count; ++cell) {
        if (!grid.diffusion[cell]) {
            continue;
        }
        grid.radiation[cell] = x[cell];
        EnergyDensity const absorbed =
            clock.material(grid, cell, dt) * config_.lightSpeed * fleck[cell] *
            grid.gas[cell].density * grid.kappaAbsorption[cell] * x[cell];
        exchange(grid, config_, cell, frameVelocity_[cell], absorbed * grid.cellVolume(cell),
            MomentumVector{}, diagnostics);
        for (int axis = 0; axis < 3; ++axis) {
            for (int side : {-1, 1}) {
                int const single =
                    grid.mesh ? -1 : grid.neighbor(cell, axis, side, config_.boundary);
                auto const neighbors =
                    grid.mesh ? grid.adjacent(cell, axis, side) : std::span<int const>(&single, 1);
                for (size_t part = 0; part < neighbors.size(); ++part) {
                    int const other = neighbors[part];
                    if (other >= 0 && grid.diffusion[static_cast<size_t>(other)]) {
                        continue;
                    }
                    if (other < 0 && config_.boundary != Boundary::outflow) {
                        continue;
                    }
                    auto const coefficients = moving_interface::coefficients(frameVelocity_[cell],
                        config_.lightSpeed, halfCellSigma(grid, config_, cell, axis, side),
                        grid.spacing(cell)[axis], axis, side);
                    Energy const leakage = dt * grid.cellVolume(cell) / grid.spacing(cell)[axis] /
                        double(neighbors.size()) * coefficients.leakage * x[cell];
                    Energy incident{};
                    double arrival = 0.;
                    Energy const energy = currents && other >= 0 ?
                        currents->outgoing(P1Currents::face(cell, axis, side, other), leakage,
                            coefficients.acceptance, incident, arrival) : leakage;
                    if (other < 0) {
                        // Lorentz boosts are linear in photon four-momentum, so
                        // boosting the mean direction yields the exact mean recoil.
                        auto const escaped = radiation_frame::toLab(energy *
                                radiation_frame::lorentzFactor(
                                    frameVelocity_[cell], config_.lightSpeed),
                            moving_interface::meanDirection(
                                frameVelocity_[cell], config_.lightSpeed, axis, side),
                            frameVelocity_[cell], config_.lightSpeed);
                        diagnostics.escapedRadiation += escaped.energy;
                        exchange(grid, config_, cell, frameVelocity_[cell], energy - escaped.energy,
                            photonMomentum(-escaped.energy, escaped.direction, config_.lightSpeed),
                            diagnostics);
                        continue;
                    }
                    if (energy <= Energy{}) {
                        continue;
                    }
                    auto const normal = moving_interface::axisNormal(axis, side);
                    P1Emission const angular = currents ?
                        P1Emission(cell, energy, incident, leakage, arrival, frameVelocity_[cell],
                            config_.lightSpeed, normal) :
                        P1Emission{};
                    checkBatch(packets_);
                    diagnostics.diffusionToMc += energy;
                    auto const ijk = grid.coordinates(cell);
                    Energy remainingEnergy = energy;
                    for (size_t n = 0; n < config_.packetsPerCell; ++n) {
                        Packet packet;
                        packet.randomState = mix(config_.seed ^ mix(cell + 0x123456789ULL) ^
                            mix(n + 0x987654321ULL) ^ mix(7 * step_ + 3 + 0xabcdefULL) ^
                            mix(static_cast<uint64_t>(axis * 2 + (side > 0)) + 123 + 6 * part));
                        packet.cell = static_cast<size_t>(other);
                        packet.energy = n + 1 == config_.packetsPerCell ?
                            remainingEnergy :
                            energy / static_cast<double>(config_.packetsPerCell);
                        remainingEnergy -= packet.energy;
                        // Sample the finer footprint, then set the normal
                        // coordinate on the emitting leaf's actual boundary.
                        size_t const footprint = neighbors.size() > 1 ? packet.cell : cell;
                        auto const origin = grid.coordinates(footprint);
                        auto const width = grid.spacing(footprint);
                        for (int d = 0; d < 3; ++d) {
                            packet.position[d] = grid.lower[d] +
                                (origin[d] + uniform(packet.randomState)) * width[d];
                        }
                        packet.position[axis] = grid.lower[axis] +
                            static_cast<double>(ijk[axis] + (side > 0 ? 1 : 0)) *
                                grid.spacing(cell)[axis];
                        if (grid.wraps(cell, axis, side)) {
                            packet.position[axis] =
                                grid.lower[axis] + (side > 0 ? Length{} : config_.length);
                        }
                        placeInside(packet, grid);
                        // Inverse of the incoming work reservation: the boosted
                        // photon must obey L - u_frame.P = reservoir energy.
                        auto const emitted = radiation_frame::toLab(packet.energy *
                                radiation_frame::lorentzFactor(
                                    frameVelocity_[cell], config_.lightSpeed),
                            angular.sample(frameVelocity_[cell], config_.lightSpeed, normal,
                                packet.randomState),
                            frameVelocity_[cell], config_.lightSpeed);
                        exchange(grid, config_, cell, frameVelocity_[cell],
                            packet.energy - emitted.energy,
                            photonMomentum(-emitted.energy, emitted.direction, config_.lightSpeed),
                            diagnostics);
                        packet.energy = emitted.energy;
                        packet.direction = emitted.direction;
                        packet.remaining = dt * angular.remaining(uniform(packet.randomState));
                        packets_.push_back(packet);
                    }
                }
            }
        }
    }
}

}    // namespace mcfld
