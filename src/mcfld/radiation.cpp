#include <algorithm>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "p1_interface.hpp"
#include "radiation_detail.hpp"
#include "step_checks.hpp"

namespace mcfld {
using namespace radiation_detail;
constexpr int radiationSubdivisionLimit = 12;

void Radiation::attemptStep(Grid& grid, Time dt, Diagnostics& diagnostics, double implicitness,
    RadiationClock clock, std::span<size_t const> kinetic) {
    updateMaterialOpacity(grid, config_);
    ++step_;
    frameVelocity_.resize(grid.size());
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        frameVelocity_[cell] = radiation_frame::velocity(grid.gas[cell]);
        radiation_frame::lorentzFactor(frameVelocity_[cell], config_.lightSpeed);
    }
    // Keep the representation fixed until all pending coarse operators
    // have integrated their share of the synchronization interval.
    if (clock.tick == 1) {
        classify(grid, &diagnostics, kinetic);
    } else if (config_.subcellInterface) {
        // The planes are frozen for the cycle, but the previous tick
        // released its faces and the material extinction may have changed.
        faces_ = buildDiffusionFaces(grid, config_);
    }
    for (Packet& packet : packets_) {
        packet.remaining = dt;
    }
    Grid const& initial = grid;
    auto const initialPackets = std::move(packets_);
    std::vector<double> fleck(grid.size());
    std::vector<EnergyDensity> emission(grid.size()), thermalEmission(grid.size());
    auto sourceEnergy = [&](size_t i) {
        return config_.problem == "sphere" ?
            config_.sphereLuminosity * clock.material(grid, i, dt) : Energy{};
    };
    auto sourceGas = grid.gas;
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        auto const duration = clock.material(grid, cell, dt);
        if (grid.diffusion[cell] && duration > Time{})
            ++diagnostics.diffusionLeafSteps;
        Temperature const temp = temperature(grid.gas[cell], config_.cv);
        Extinction const sigmaA = grid.gas[cell].density * grid.kappaAbsorption[cell];
        double const beta = 4.0 * config_.radiationConstant * temp * temp * temp /
            (grid.gas[cell].density * config_.cv);
        // Centered Fleck linearization normally retains second order. A
        // rejected stiff centered endpoint is retried with alpha=1, together
        // with backward Euler diffusion, to damp unresolved thermal relaxation.
        fleck[cell] = 1.0 / (1.0 + implicitness * beta * config_.lightSpeed * sigmaA * duration);
        emission[cell] = duration * config_.lightSpeed * sigmaA * fleck[cell] *
            config_.radiationConstant * boost::units::pow<4>(temp);
        thermalEmission[cell] = emission[cell];
        if (emission[cell] > EnergyDensity{} || grid.gas[cell].thermalEnergy != EnergyDensity{}) {
            sourceGas[cell].thermalEnergy = internalEnergy(grid.gas[cell]) - emission[cell];
        }
        sourceGas[cell].energy -= emission[cell];
        // External radiation is not drawn from the gas thermal reservoir.
        // It enters the diffusion right-hand side or time-sampled IMC volume sources.
        if (sourceEnergy(cell) > Energy{}) {
            emission[cell] += sourceEnergy(cell) * sourceWeights_[cell] / grid.cellVolume(cell);
        }
    }
    bool const hasDiffusion = std::any_of(
        grid.diffusion.begin(), grid.diffusion.end(), [](auto value) { return value != 0; });
    std::vector<EnergyDensity> moment(grid.size()), incoming(grid.size()), nextMoment(grid.size());
    std::vector<VelocityVector> previousFrameCorrection(config_.hydro ? grid.size() : 0);
    // Only gas and the intrinsic radiation field change within a failed
    // replay. All opacity, geometry and census storage can be reused.
    Grid trial = initial;
    std::optional<P1Currents> p1;
    if (config_.p1Interface && hasDiffusion) p1.emplace().backward = implicitness == 1.;
    auto* currents = p1 ? &*p1 : nullptr;
    int linearWork = 0;
    bool facesConverged = true, momentConverged = true, frameConverged = true;
    for (int iteration = 0; iteration < config_.couplingIterations; ++iteration) {
        trial.gas = sourceGas;
        if (iteration != 0) {
            trial.radiation = initial.radiation;
        }
        // Reuse exactly the same census and source random streams on every
        // replay. Trial absorption, escape, and conversion are never committed.
        packets_ = initialPackets;
        Diagnostics pass;
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            double const streamingFraction = config_.subcellInterface ?
                1.0 - diffusionFraction(trial, cell) :
                (trial.diffusion[cell] ? 0.0 : 1.0);
            if (streamingFraction > 0.0) {
                size_t const first = packets_.size();
                if (config_.subcellInterface) {
                    populateRegion(packets_, trial, cell, streamingPolyhedron(trial, cell),
                        streamingFraction * emission[cell] * trial.cellVolume(cell), dt, true,
                        7 * step_ + 2);
                } else {
                    populateCell(packets_, trial, cell, emission[cell] * trial.cellVolume(cell), dt,
                        true, 7 * step_ + 2);
                }
                Energy labEnergy = Energy{};
                MomentumVector momentum{};
                for (size_t n = first; n < packets_.size(); ++n) {
                    Packet const& packet = packets_[n];
                    labEnergy += packet.energy;
                    for (int d = 0; d < 3; ++d) {
                        momentum[d] -= packet.energy * packet.direction[d] / config_.lightSpeed;
                    }
                }
                Energy const totalComoving =
                    streamingFraction * emission[cell] * trial.cellVolume(cell);
                Energy const thermalComoving =
                    streamingFraction * thermalEmission[cell] * trial.cellVolume(cell);
                double const thermalFraction = totalComoving > Energy{} ?
                    static_cast<double>(thermalComoving / totalComoving) :
                    0.0;
                for (Momentum& component : momentum) {
                    component *= thermalFraction;
                }
                // External luminosity supplies its own photon four-momentum.
                // Only photons emitted by the gas give the gas a recoil; the
                // external source ledger records the actually sampled lab energy.
                exchange(trial, config_, cell, frameVelocity_[cell],
                    thermalComoving - thermalFraction * labEnergy, momentum, pass);
                pass.injectedRadiation += (1.0 - thermalFraction) * labEnergy;
            }
            if (trial.diffusion[cell] && sourceEnergy(cell) > Energy{}) {
                // The deterministic reservoir uses E0 at diffusion order.
                double const fraction =
                    config_.subcellInterface ? diffusionFraction(trial, cell) : 1.0;
                pass.injectedRadiation += fraction * sourceEnergy(cell) * sourceWeights_[cell];
            }
        }
        if (hasDiffusion) {
            diffuse(trial, dt, fleck, emission, moment, pass, implicitness, clock, currents);
        }
        linearWork += pass.linearIterations;
        std::fill(incoming.begin(), incoming.end(), EnergyDensity{});
        std::fill(nextMoment.begin(), nextMoment.end(), EnergyDensity{});
        transport(trial, packets_, dt, fleck, incoming, nextMoment, pass, currents);
        facesConverged = !p1 || p1->finish(trial, incoming, config_.couplingTolerance);
        // Backward Euler treats all accepted energy as an endpoint source.
        // Centered steps retain the actual arrival-time moment instead.
        if (!p1 && implicitness == 1.0) {
            nextMoment = incoming;
        }
        decltype(EnergyDensity{} * EnergyDensity{}) change2{}, scale2{};
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            if (!trial.diffusion[cell]) {
                continue;
            }
            EnergyDensity const change = nextMoment[cell] - moment[cell];
            change2 += change * change;
            EnergyDensity const scale = std::max(
                {initial.radiation[cell], trial.radiation[cell], incoming[cell], emission[cell]});
            scale2 += scale * scale;
        }
        frameConverged = true;
        std::vector<VelocityVector> nextFrame;
        if (config_.hydro) {
            nextFrame = frameVelocity_;
        }
        if (config_.hydro) {
            for (size_t cell = 0; cell < grid.size(); ++cell) {
                VelocityVector const initialVelocity = radiation_frame::velocity(initial.gas[cell]);
                VelocityVector const finalVelocity = radiation_frame::velocity(trial.gas[cell]);
                auto const finalSpeedSquared = radiation_frame::dot(finalVelocity, finalVelocity);
                if (!units::isfinite(finalSpeedSquared) ||
                    finalSpeedSquared >= pow<2>(config_.lightSpeed)) {
                    throw RetryRadiationStep(
                        "radiation recoil requires a smaller subluminal material step");
                }
                VelocityVector correction{};
                for (int axis = 0; axis < 3; ++axis) {
                    correction[axis] = 0.5 * (initialVelocity[axis] + finalVelocity[axis]) -
                        frameVelocity_[cell][axis];
                }
                // Elastic scattering gives dE = v_frame.dp. Using the
                // material midpoint makes this the exact finite kinetic-energy
                // change, instead of consuming |dp|^2/(2M) from cold gas.
                // Test every cell against its thermal speed, so a bright/hot
                // cell cannot hide unresolved work in the dilute exterior.
                Velocity const thermalSpeed =
                    sqrt(config_.cv * temperature(initial.gas[cell], config_.cv));
                Velocity const tolerance = std::max(config_.couplingTolerance * thermalSpeed,
                    64.0 * std::numeric_limits<double>::epsilon() * config_.lightSpeed);
                auto const correctionSquared = radiation_frame::dot(correction, correction);
                frameConverged = frameConverged && correctionSquared <= pow<2>(tolerance);
                auto const previousSquared = radiation_frame::dot(
                    previousFrameCorrection[cell], previousFrameCorrection[cell]);
                bool const oscillating = iteration > 0 &&
                    correctionSquared > 0.25 * previousSquared &&
                    radiation_frame::dot(correction, previousFrameCorrection[cell]) <
                        decltype(correctionSquared){};
                double const damping = oscillating ? 0.5 : 1.0;
                for (int axis = 0; axis < 3; ++axis) {
                    nextFrame[cell][axis] += damping * correction[axis];
                }
                if (!p1 && initial.diffusion[cell] && config_.subcellInterface) {
                    for (auto const& face : faces_[cell]) {
                        if (face.coupled ||
                            (face.other < 0 && config_.boundary != Boundary::outflow)) {
                            continue;
                        }
                        auto const coefficient = moving_interface::coefficients(nextFrame[cell],
                            config_.lightSpeed, face.opticalDepth / face.distance,
                            2.0 * face.distance, face.normal);
                        if (face.other >= 0 &&
                            !(coefficient.acceptance >= 0.0 && coefficient.acceptance <= 1.0)) {
                            throw RetryRadiationStep(
                                "midpoint cut-cell interface is not admissible");
                        }
                    }
                } else if (!p1 && initial.diffusion[cell]) {
                    for (int axis = 0; axis < 3; ++axis) {
                        for (int side : {-1, 1}) {
                            if (!bordersTransport(initial, cell, axis, side)) {
                                continue;
                            }
                            auto const face =
                                moving_interface::coefficients(nextFrame[cell], config_.lightSpeed,
                                    halfCellSigma(initial, config_, cell, axis, side),
                                    initial.spacing(cell)[axis], axis, side);
                            if (!(face.acceptance >= 0.0 && face.acceptance <= 1.0)) {
                                throw RetryRadiationStep(
                                    "midpoint moving diffusion interface is not admissible");
                            }
                        }
                    }
                }
                previousFrameCorrection[cell] = correction;
            }
        }
        momentConverged = !hasDiffusion ||
            sqrt(change2) <= config_.couplingTolerance *
                    std::max(sqrt(scale2), units::make<EnergyDensity>(1e-99));
        if (facesConverged && momentConverged && frameConverged) {
            for (size_t cell = 0; cell < grid.size(); ++cell) {
                if (trial.diffusion[cell]) {
                    // Use the moment actually used in the stage solve. This
                    // preserves the energy ledger even at finite coupling
                    // tolerance; nextMoment differs only by the checked residual.
                    EnergyDensity const midpoint = trial.radiation[cell];
                    trial.radiation[cell] =
                        (midpoint - (1.0 - implicitness) * initial.radiation[cell]) / implicitness +
                        incoming[cell] - moment[cell] / implicitness;
                    if (!(trial.radiation[cell] >= EnergyDensity{}) ||
                        !units::isfinite(trial.radiation[cell])) {
#ifndef NDEBUG
                        std::ostringstream detail;
                        detail.precision(17);
                        detail << "negative/nonfinite centered diffusion endpoint at cell " << cell
                               << ": dt=" << dt.value()
                               << " s, initial=" << initial.radiation[cell].value()
                               << ", midpoint=" << midpoint.value()
                               << ", incoming=" << incoming[cell].value()
                               << ", moment=" << moment[cell].value()
                               << ", endpoint=" << trial.radiation[cell].value()
                               << " erg/cm^3, relative linear residual=" << pass.linearResidual
                               << ", Fleck=" << fleck[cell] << ", absorption step="
                               << (dt * config_.lightSpeed * initial.gas[cell].density *
                                      initial.kappaAbsorption[cell])
                               << ", LTE="
                               << (config_.radiationConstant *
                                      boost::units::pow<4>(
                                          temperature(initial.gas[cell], config_.cv)))
                                      .value();
                    auto const message = detail.str();
#else
                    auto const message = "invalid centered diffusion endpoint";
#endif
                        double const effectiveAbsorption = clock.material(grid, cell, dt) *
                            config_.lightSpeed * fleck[cell] *
                            initial.gas[cell].density * initial.kappaAbsorption[cell];
                        if (implicitness == 0.5 && effectiveAbsorption > 2.0 &&
                            units::isfinite(trial.radiation[cell])) {
                            throw StiffRadiationStep(message);
                        }
                        throw RetryRadiationStep(message);
                    }
                }
                if (initial.gas[cell].thermalEnergy != EnergyDensity{} &&
                    (!(trial.gas[cell].thermalEnergy > EnergyDensity{}) ||
                        !units::isfinite(trial.gas[cell].thermalEnergy))) {
#ifndef NDEBUG
                    auto const ijk = trial.coordinates(cell);
                    Position const center = trial.center(cell);
                    EnergyDensity const auxiliary = trial.gas[cell].thermalEnergy;
                    char const* reason = !units::isfinite(auxiliary) ? "nonfinite" :
                        auxiliary == EnergyDensity{}                 ? "zero" :
                                                                       "negative";
                    std::ostringstream detail;
                    detail.precision(17);
                    detail << "nonphysical auxiliary material endpoint\n"
                           << "  Failed check: auxiliary thermal energy is " << reason
                           << " (require finite and strictly positive)\n"
                           << "  Cell: " << cell << "; (x,y,z) indices=(" << ijk[0] << ',' << ijk[1]
                           << ',' << ijk[2]
                           << ") (zero-based); diffusion=" << (trial.diffusion[cell] ? "yes" : "no")
                           << '\n'
                           << "  Cell center (x,y,z)=(" << center[0].value() << ','
                           << center[1].value() << ',' << center[2].value() << ") cm\n"
                           << "  Attempt: substep=" << dt.value()
                           << " s; coupling pass=" << iteration + 1 << '/'
                           << config_.couplingIterations << "; implicitness=" << implicitness
                           << (implicitness == 0.5 ? " (centered)" : " (backward Euler)") << '\n';
                    auto materialState = [&](char const* label, Conserved const& gas) {
                        VelocityVector const velocity = radiation_frame::velocity(gas);
                        EnergyDensity const kinetic =
                            radiation_frame::dot(gas.momentum, gas.momentum) / (2.0 * gas.density);
                        detail << "  " << label << ":\n"
                               << "    density=" << gas.density.value()
                               << " g/cm^3; temperature used by solver="
                               << temperature(gas, config_.cv).value()
                               << " K; auxiliary temperature="
                               << (gas.thermalEnergy / (gas.density * config_.cv)).value() << " K\n"
                               << "    Energy densities (erg/cm^3): auxiliary thermal="
                               << gas.thermalEnergy.value() << "; total=" << gas.energy.value()
                               << "; kinetic=" << kinetic.value()
                               << "; total minus kinetic=" << (gas.energy - kinetic).value()
                               << "; selected internal=" << internalEnergy(gas).value() << '\n'
                               << "    Velocity (x,y,z)=(" << velocity[0].value() << ','
                               << velocity[1].value() << ',' << velocity[2].value()
                               << ") cm/s; gas pressure=" << pressure(gas, config_.gamma).value()
                               << " dyn/cm^2\n";
                    };
                    materialState("Initial gas", initial.gas[cell]);
                    materialState(
                        "Gas after thermal emission, before radiation exchange", sourceGas[cell]);
                    materialState("Failed trial gas", trial.gas[cell]);
                    detail
                        << "  Auxiliary thermal-energy changes: initial to emission state="
                        << (sourceGas[cell].thermalEnergy - initial.gas[cell].thermalEnergy).value()
                        << "; emission state to trial="
                        << (trial.gas[cell].thermalEnergy - sourceGas[cell].thermalEnergy).value()
                        << " erg/cm^3\n"
                        << "  Radiation terms (erg/cm^3): initial="
                        << initial.radiation[cell].value()
                        << "; trial endpoint=" << trial.radiation[cell].value()
                        << "; thermal emission=" << thermalEmission[cell].value()
                        << "; total emission=" << emission[cell].value()
                        << "; incoming=" << incoming[cell].value()
                        << "; arrival-time moment used=" << moment[cell].value()
                        << "; recomputed moment=" << nextMoment[cell].value() << '\n'
                        << "  Frozen mass opacity: absorption="
                        << initial.kappaAbsorption[cell].value()
                        << " cm^2/g; scattering=" << initial.kappaScattering[cell].value()
                        << " cm^2/g; Fleck factor=" << fleck[cell] << '\n'
                        << "  Exchange frame velocity (x,y,z)=(" << frameVelocity_[cell][0].value()
                        << ',' << frameVelocity_[cell][1].value() << ','
                        << frameVelocity_[cell][2].value() << ") cm/s\n"
                        << "  Linear solve: iterations this pass=" << pass.linearIterations
                        << "; across coupling passes=" << linearWork
                        << "; relative residual=" << pass.linearResidual;
                    throw RetryRadiationStep(detail.str());
#else
                    throw RetryRadiationStep("invalid auxiliary thermal energy");
#endif
                }
                auto const endpoint = temperature(trial.gas[cell], config_.cv);
                if (!(endpoint > Temperature{}) || !units::isfinite(endpoint)) {
                    throw RetryRadiationStep("nonphysical centered material endpoint");
                }
            }
            updateCensus(trial);
            try {
                updateMaterialOpacity(trial, config_);
            } catch (std::runtime_error const& error) {
                throw RetryRadiationStep(std::string("material opacity endpoint: ") + error.what());
            }
            // The retry check above already validated the unchanged gas temperature.
            step_detail::validateEndpoint(trial, config_, step_detail::Endpoint::radiation);
            faces_.clear();
            grid = std::move(trial);
            diagnostics.escapedRadiation += pass.escapedRadiation;
            diagnostics.externalWork += pass.externalWork;
            diagnostics.mcToDiffusion += pass.mcToDiffusion;
            diagnostics.diffusionToMc += pass.diffusionToMc;
            diagnostics.crossings += pass.crossings;
            diagnostics.migrations += pass.migrations;
            diagnostics.diffusionGhostValues += pass.diffusionGhostValues;
            diagnostics.diffusionGhostReads += pass.diffusionGhostReads;
            diagnostics.interfaceUnderflowTerminations += pass.interfaceUnderflowTerminations;
            diagnostics.interfaceAnalogTailEncounters += pass.interfaceAnalogTailEncounters;
            diagnostics.interfaceAnalogTailConversions += pass.interfaceAnalogTailConversions;
            diagnostics.injectedRadiation += pass.injectedRadiation;
            diagnostics.linearIterations += linearWork;
            diagnostics.linearResidual = std::max(diagnostics.linearResidual, pass.linearResidual);
            diagnostics.couplingIterations += iteration + 1;
            ++diagnostics.radiationSubsteps;
            if (implicitness == 1.0) {
                ++diagnostics.stiffRadiationSteps;
            }
            return;
        }
        moment.swap(nextMoment);
        if (config_.hydro) {
            frameVelocity_.swap(nextFrame);
        }
    }
    std::ostringstream detail;
    detail << "MC-diffusion source iteration failed to converge after " << config_.couplingIterations
           << (config_.couplingIterations == 1 ? " pass" : " passes");
    if (!facesConverged) detail << " [P1 face currents]";
    if (!momentConverged) detail << " [diffusion cell moment]";
    if (!frameConverged) detail << " [material frame velocity]";
    throw RetryRadiationStep(detail.str());
}

void Radiation::step(Grid& grid, Time dt, Diagnostics& diagnostics) {
    if (!(dt > Time{}) || !units::isfinite(dt)) {
        throw std::invalid_argument("radiation dt must be positive");
    }
    checkGrid(grid);
    if (frameVelocity_.size() != grid.size()) {
        throw std::invalid_argument("Initialize MCFLD radiation on this grid before stepping");
    }
    auto original = grid;
    auto originalPackets = packets_;
    auto const originalStep = step_;
    auto const originalDiagnostics = diagnostics;
    diagnostics.linearIterations = 0;
    diagnostics.linearResidual = 0.0;
    diagnostics.couplingIterations = 0;
    diagnostics.radiationSubsteps = 0;
    diagnostics.radiationRetries = 0;
    int const finest = config_.subcycle ? grid.mesh->deepestLevel() : 0;
    auto advance = [&](auto&& self, Time duration, int depth) -> void {
        // Share the root checkpoint and free local snapshots before subdivision.
        {
            std::optional<Grid> local;
            if (depth) {
                local.emplace(grid);
            }
            auto localPackets = depth ? packets_ : std::vector<Packet>{};
            auto const savedStep = step_;
            auto const savedDiagnostics = diagnostics;
            auto restore = [&] {
                grid = depth ? *local : original;
                packets_ = depth ? localPackets : originalPackets;
                step_ = savedStep;
                diagnostics = savedDiagnostics;
                ++diagnostics.radiationRetries;
            };
            // Retry the entire synchronized interval. Splitting one tick in
            // isolation would double count or omit a pending coarse update.
            std::vector<size_t> kinetic;
            auto cycle = [&](double alpha) {
                int const ticks = 1 << finest;
                Time const flight = duration / double(ticks);
                if (!(flight > Time{}))
                    throw std::runtime_error("MCFLD flight interval underflow");
                for (int tick = 1; tick <= ticks; ++tick)
                    attemptStep(grid, flight, diagnostics, alpha, {tick, finest}, kinetic);
            };
            try {
                double alpha = .5;
                for (;;) {
                    try {
                        cycle(alpha);
                        return;
                    } catch (KineticFace const& bad) {
                        // Classify again from the original state so the existing
                        // conservative remap also handles the rejected fragment.
                        restore();
                        if (std::find(kinetic.begin(), kinetic.end(), bad.cell) != kinetic.end())
                            throw std::logic_error("repeated P1 fallback on a packet cell");
                        kinetic.push_back(bad.cell);
                    } catch (StiffRadiationStep const&) {
                        if (alpha == 1.) throw;
                        restore();
                        alpha = 1.;
                    }
                }
            } catch (RetryRadiationStep const& error) {
                restore();
                if (depth >= radiationSubdivisionLimit || duration * 0.5 == Time{}) {
                    std::ostringstream detail;
                    detail.precision(10);
                    detail << "radiation subdivision limit reached: " << error.what()
                           << "\n  Radiation subdivision: " << depth << '/'
                           << radiationSubdivisionLimit
                           << " halvings; requested timestep=" << dt.value()
                           << " s; failed substep=" << duration.value() << " s";
                    throw std::runtime_error(detail.str());
                }
            }
        }
        self(self, duration * 0.5, depth + 1);
        self(self, duration * 0.5, depth + 1);
    };
    try {
        advance(advance, dt, 0);
    } catch (...) {
        grid = std::move(original);
        packets_ = std::move(originalPackets);
        step_ = originalStep;
        diagnostics = originalDiagnostics;
        throw;
    }
}

}    // namespace mcfld
