#include <limits>
#include <span>
#include <sstream>
#include <stdexcept>
#include <utility>

#ifdef OCTOII_MCFLD_CUDA
#include "mcfld/cuda_transport.hpp"
#endif
#include "distribution.hpp"
#include "p1_interface.hpp"
#include "radiation_detail.hpp"

namespace mcfld {
using namespace radiation_detail;

namespace {
    constexpr size_t packetEventLimit = 1000000;

    // The event count travels with the packet. Only Debug records its flight history.
    struct PacketTransportHistory {
        size_t events = 0;
#ifndef NDEBUG
        size_t scatterings = 0, cellCrossings = 0, periodicWraps = 0;
        size_t boundaryReflections = 0, diffusionInterfaces = 0, escapes = 0, censusStops = 0;
        size_t zeroDistanceFlights = 0, noTimeProgress = 0;
        size_t consecutiveNoTimeProgress = 0, maximumNoTimeProgress = 0;
        Length pathLength{}, lastDistance{}, lastFaceDistance{}, lastCollisionDistance{},
            lastCensusDistance{};
        Time lastRemainingBefore{}, lastRemainingAfter{};
        size_t lastCell = 0;
        int lastFaceAxis = 0, lastFaceSide = 1;
        char const* lastEvent = "none";
#endif
    };

#ifndef NDEBUG
    std::string packetEventLimitMessage(Grid const& grid, Config const& config,
        Packet const& initial, Packet const& packet, size_t packetIndex, Time dt, double fleck,
        VelocityVector const& frameVelocity, PacketTransportHistory const& history) {
        size_t const cell = packet.cell;
        auto const ijk = grid.coordinates(cell);
        auto const lastIjk = grid.coordinates(history.lastCell);
        Position const center = grid.center(cell);
        Vec3 offset{};
        for (int axis = 0; axis < 3; ++axis) {
            offset[axis] = (packet.position[axis] - center[axis]) / grid.spacing(cell)[axis];
        }
        auto const absorption = absorptionPolynomial(grid, config, cell);
        auto const scattering = scatteringPolynomial(grid, config, cell);
        Extinction const sigmaA = absorption.at(offset), sigmaS = scattering.at(offset);
        double const doppler =
            radiation_frame::doppler(packet.direction, frameVelocity, config.lightSpeed);
        Extinction const effectiveAbsorption = (doppler * fleck) * sigmaA;
        Extinction const effectiveScattering = doppler * (sigmaS + (1.0 - fleck) * sigmaA);
        char const* mode = config.mode == RadiationMode::hybrid ? "hybrid" :
            config.mode == RadiationMode::imc                   ? "Monte Carlo" :
                                                                  "diffusion";
        char const* boundary = config.boundary == Boundary::periodic ? "periodic" :
            config.boundary == Boundary::reflecting                  ? "reflecting" :
                                                                       "outflow";
        std::ostringstream detail;
        detail.precision(10);
        detail << "packet exceeded 1 million events\n"
               << "  Packet: index " << packetIndex
               << " in this transport batch (zero-based); initial cell=" << initial.cell
               << "; random state: initial=" << initial.randomState
               << ", current=" << packet.randomState << '\n'
               << "  Cell: " << cell << "; (x,y,z) indices=(" << ijk[0] << ',' << ijk[1] << ','
               << ijk[2] << ") (zero-based); diffusion=" << (grid.diffusion[cell] ? "yes" : "no")
               << "; configured mode=" << mode << "; boundary=" << boundary << '\n'
               << "  Position (x,y,z)=(" << packet.position[0].value() << ','
               << packet.position[1].value() << ',' << packet.position[2].value()
               << ") cm; direction=(" << packet.direction[0] << ',' << packet.direction[1] << ','
               << packet.direction[2] << ")\n"
               << "  Cell widths (x,y,z)=(" << grid.spacing(cell)[0].value() << ','
               << grid.spacing(cell)[1].value() << ',' << grid.spacing(cell)[2].value()
               << ") cm; offset from center in cell widths=(" << offset[0] << ',' << offset[1]
               << ',' << offset[2] << ")\n"
               << "  Time: attempted substep=" << dt.value()
               << " s; packet started with=" << initial.remaining.value()
               << " s; advanced=" << (initial.remaining - packet.remaining).value()
               << " s; remaining=" << packet.remaining.value() << " s\n"
               << "  Packet energy: initial=" << initial.energy.value()
               << " erg; current=" << packet.energy.value() << " erg\n"
               << "  Cell mean mass opacity: absorption=" << grid.kappaAbsorption[cell].value()
               << " cm^2/g; scattering=" << grid.kappaScattering[cell].value() << " cm^2/g\n"
               << "  Local extinction at packet: absorption=" << sigmaA.value()
               << " cm^-1; scattering=" << sigmaS.value() << " cm^-1\n"
               << "  Effective Monte Carlo extinction: absorption=" << effectiveAbsorption.value()
               << " cm^-1; scattering=" << effectiveScattering.value()
               << " cm^-1; Fleck factor=" << fleck << "; Doppler factor=" << doppler << '\n'
               << "  Cell mean optical depths (x,y,z)=("
               << (absorption.mean + scattering.mean) * grid.spacing(cell)[0] << ','
               << (absorption.mean + scattering.mean) * grid.spacing(cell)[1] << ','
               << (absorption.mean + scattering.mean) * grid.spacing(cell)[2]
               << "); diffusion threshold=" << config.diffusionThreshold << '\n'
               << "  Local scattering mean free path=";
        if (effectiveScattering > Extinction{}) {
            Length const meanFreePath = 1.0 / effectiveScattering;
            detail << meanFreePath.value() << " cm";
        } else {
            detail << "infinite (no effective scattering)";
        }
        detail << "; estimated remaining scatterings at current rate="
               << effectiveScattering * config.lightSpeed * packet.remaining << '\n'
               << "  Completed events=" << history.events << " (limit=" << packetEventLimit
               << "):\n"
               << "    scatterings=" << history.scatterings
               << "; cell crossings=" << history.cellCrossings
               << " (periodic wraps=" << history.periodicWraps << ")\n"
               << "    boundary reflections=" << history.boundaryReflections
               << "; diffusion-interface encounters=" << history.diffusionInterfaces
               << "; escapes=" << history.escapes
               << "; end-of-substep stops=" << history.censusStops << '\n'
               << "  Progress: accumulated flight distance=" << history.pathLength.value()
               << " cm; zero-distance flights=" << history.zeroDistanceFlights << '\n'
               << "    flights with no representable time decrease=" << history.noTimeProgress
               << "; consecutive=" << history.consecutiveNoTimeProgress
               << "; maximum consecutive=" << history.maximumNoTimeProgress << '\n'
               << "  Last event: " << history.lastEvent << "; from cell " << history.lastCell
               << " (" << lastIjk[0] << ',' << lastIjk[1] << ',' << lastIjk[2] << ") to cell "
               << packet.cell << '\n'
               << "    flight distance=" << history.lastDistance.value()
               << " cm; remaining before=" << history.lastRemainingBefore.value()
               << " s; after=" << history.lastRemainingAfter.value() << " s\n"
               << "    candidate distances before that event: face="
               << history.lastFaceDistance.value() << " cm (" << "xyz"[history.lastFaceAxis]
               << (history.lastFaceSide > 0 ? '+' : '-')
               << "); scattering=" << history.lastCollisionDistance.value()
               << " cm; end of substep=" << history.lastCensusDistance.value() << " cm";
        if (!grid.diffusionRegion.empty()) {
            auto const& region = grid.diffusionRegion[cell];
            detail << "\n  Cut-cell partition: diffusion fraction=" << region.fraction
                   << "; mixed=" << (region.cut ? "yes" : "no");
            if (region.cut) {
                detail << "; signed plane distance="
                       << region.plane.signedDistance(packet.position).value()
                       << " cm; streaming geometric fraction="
                       << cut_cell::volume(streamingPolyhedron(grid, cell)) / grid.cellVolume(cell);
            }
        }
        return detail.str();
    }
#endif

    bool onPolygon(cut_cell::Polygon const& polygon, Position const& point, Length scale) {
        double const tolerance =
            128.0 * std::numeric_limits<double>::epsilon() * scale.value() * scale.value();
        for (size_t i = 0; i < polygon.vertices.size(); ++i) {
            Position const& a = polygon.vertices[i];
            Position const& b = polygon.vertices[(i + 1) % polygon.vertices.size()];
            Vec3 edge{}, offset{};
            for (int d = 0; d < 3; ++d) {
                edge[d] = (b[d] - a[d]).value();
                offset[d] = (point[d] - a[d]).value();
            }
            Vec3 const product{edge[1] * offset[2] - edge[2] * offset[1],
                edge[2] * offset[0] - edge[0] * offset[2],
                edge[0] * offset[1] - edge[1] * offset[0]};
            if (radiation_frame::dot(product, polygon.normal) < -tolerance) {
                return false;
            }
        }
        return !polygon.vertices.empty();
    }

}    // namespace

void Radiation::transport(Grid& grid, std::vector<Packet>& packets, Time dt,
    std::vector<double> const& fleck, std::vector<EnergyDensity>& incoming,
    std::vector<EnergyDensity>& incomingMoment, Diagnostics& diagnostics, P1Currents* currents) {
    if (packets.empty()) {
        return;
    }
    auto commit = [&](auto const& tally) {
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            exchange(grid, config_, cell, frameVelocity_[cell], tally.materialEnergy[cell],
                tally.materialMomentum[cell], diagnostics);
            double const fraction = config_.subcellInterface ? diffusionFraction(grid, cell) : 1.0;
            if (fraction > 0.0) {
                incoming[cell] += tally.incoming[cell] / (fraction * grid.cellVolume(cell));
                incomingMoment[cell] +=
                    tally.incomingMoment[cell] / (fraction * grid.cellVolume(cell));
            }
        }
        diagnostics.escapedRadiation += tally.escaped;
        diagnostics.mcToDiffusion += tally.converted;
        diagnostics.crossings += tally.crossings;
        diagnostics.interfaceUnderflowTerminations += tally.interfaceUnderflowTerminations;
        diagnostics.interfaceAnalogTailEncounters += tally.interfaceAnalogTailEncounters;
        diagnostics.interfaceAnalogTailConversions += tally.interfaceAnalogTailConversions;
    };
    if (config_.distribution) {
        commit(config_.distribution->stream(
            grid, config_, packets, dt, fleck, frameVelocity_, diagnostics));
        return;
    }
#ifdef OCTOII_MCFLD_CUDA
    if (config_.cuda) {
        try {
            commit(transportCuda(grid, config_, packets, fleck, frameVelocity_, dt, &faces_));
        } catch (CudaTransportRetry const& error) {
            throw RetryRadiationStep(error.what());
        }
        return;
    }
#endif
    commit(tracePackets(grid, config_, faces_, packets, dt, fleck, frameVelocity_, grid.size(),
        nullptr, {}, currents));
}

PacketTally tracePackets(Grid const& grid, Config const& config, DiffusionFaces const& faces,
    std::vector<Packet>& packets, Time dt, std::vector<double> const& fleck,
    std::vector<VelocityVector> const& frame, size_t owned, std::vector<Ticket>* tickets,
    std::span<flight::Reference const> references, P1Currents* currents) {
    if (!references.empty() && references.size() != packets.size())
        throw std::logic_error("MCFLD migration history count mismatch");
    std::vector<double> frameGamma(grid.size());
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        frameGamma[cell] = radiation_frame::lorentzFactor(frame[cell], config.lightSpeed);
    }
    bool const affineOpacity = usesMaterialOpacity(config);
    PacketTally tally(grid.size());
    // Compact in place. Each history survives at most once, in census order.
    size_t survivors = 0;
    for (size_t n = 0; n < packets.size(); ++n) {
        Packet packet = packets[n];
        PacketTransportHistory history;
        if (tickets)
            history.events = (*tickets)[n].events;
        // Stop inside the first off-owner cell after any periodic wrap.
        // A reflection from a diffusion leaf never changes packet ownership.
        while (packet.cell < owned && packet.remaining > Time{} && packet.energy > Energy{}) {
            if (history.events == packetEventLimit) {
#ifndef NDEBUG
                throw RetryRadiationStep(packetEventLimitMessage(grid, config, packets[n], packet,
                    n, dt, fleck[packet.cell], frame[packet.cell], history));
#else
                throw RetryRadiationStep("packet exceeded 1 million events");
#endif
            }
            ++history.events;
            size_t const cell = packet.cell;
            double const doppler = frameGamma[cell] *
                (1.0 -
                    radiation_frame::dot(packet.direction, frame[cell]) /
                        config.lightSpeed);
            auto const width = grid.spacing(cell);
            opacity_transport::RayExtinction sigmaA{}, sigmaS{};
            if (affineOpacity) {
                Vec3 normalizedOffset{};
                Position const center = grid.center(cell);
                for (int d = 0; d < 3; ++d) {
                    normalizedOffset[d] = (packet.position[d] - center[d]) / width[d];
                }
                sigmaA = opacity_transport::alongRay(
                    grid.absorptionExtinction[cell], normalizedOffset, packet.direction, width);
                sigmaS = opacity_transport::alongRay(
                    grid.scatteringExtinction[cell], normalizedOffset, packet.direction, width);
            } else {
                // Prescribed opacity and owner-local constant leaf data have
                // zero slopes. They need neither a cell center nor ray offsets.
                auto const rho = grid.gas[cell].density;
                sigmaA.start = std::max(Extinction{}, rho * grid.kappaAbsorption[cell]);
                sigmaS.start = std::max(Extinction{}, rho * grid.kappaScattering[cell]);
            }
            opacity_transport::RayExtinction const absorption{
                (doppler * fleck[cell]) * sigmaA.start, (doppler * fleck[cell]) * sigmaA.gradient};
            opacity_transport::RayExtinction const scattering{
                doppler * (sigmaS.start + (1.0 - fleck[cell]) * sigmaA.start),
                doppler * (sigmaS.gradient + (1.0 - fleck[cell]) * sigmaA.gradient)};
            auto const ijk = grid.coordinates(cell);
            Length faceDistance = units::make<Length>(std::numeric_limits<double>::infinity());
            int axis = 0, side = 1;
            for (int d = 0; d < 3; ++d) {
                if (packet.direction[d] == 0.0) {
                    continue;
                }
                int const sign = packet.direction[d] > 0.0 ? 1 : -1;
                Length const face = grid.lower[d] +
                    static_cast<double>(ijk[d] + (sign > 0 ? 1 : 0)) * width[d];
                Length const distance =
                    std::max(Length{}, (face - packet.position[d]) / packet.direction[d]);
                if (distance < faceDistance) {
                    faceDistance = distance;
                    axis = d;
                    side = sign;
                }
            }
            bool embeddedHit = false;
            if (config.subcellInterface && grid.diffusionRegion[cell].cut) {
                auto const& plane = grid.diffusionRegion[cell].plane;
                double const entering = radiation_frame::dot(plane.normal, packet.direction);
                if (entering > 0.0) {
                    Length const distance =
                        std::max(Length{}, -plane.signedDistance(packet.position) / entering);
                    // Cartesian wins an exact edge/corner tie; the destination
                    // position test then resolves which fragment was entered.
                    if (distance < faceDistance) {
                        faceDistance = distance;
                        embeddedHit = true;
                    }
                }
            }
            Length const censusDistance = config.lightSpeed * packet.remaining;
            Length const segmentDistance = std::min(faceDistance, censusDistance);
            // uniform() is in [2^-53, 1-2^-53], so -log(U) is finite and positive.
            Length const collision = scattering.opticalDepth(segmentDistance) > 0.0 ?
                opacity_transport::detail::distanceToOpticalDepth(
                    scattering, -std::log(uniform(packet.randomState)), segmentDistance, true) :
                units::make<Length>(std::numeric_limits<double>::infinity());
            Length const distance = std::min(segmentDistance, collision);
            double const opticalDepth = absorption.opticalDepth(distance);
            double const fraction = -std::expm1(-opticalDepth);
            Energy const absorbed = packet.energy * fraction;
            tally.deposit(cell, absorbed, packet.direction, config.lightSpeed);
            packet.energy -= absorbed;
            for (int d = 0; d < 3; ++d) {
                packet.position[d] += packet.direction[d] * distance;
            }
#ifndef NDEBUG
            history.lastRemainingBefore = packet.remaining;
#endif
            packet.remaining = std::max(Time{}, packet.remaining - distance / config.lightSpeed);
#ifndef NDEBUG
            history.lastCell = cell;
            history.lastDistance = distance;
            history.lastFaceDistance = faceDistance;
            history.lastCollisionDistance = collision;
            history.lastCensusDistance = censusDistance;
            history.lastFaceAxis = axis;
            history.lastFaceSide = side;
            history.pathLength += distance;
            if (distance == Length{}) {
                ++history.zeroDistanceFlights;
            }
            if (packet.remaining == history.lastRemainingBefore) {
                ++history.noTimeProgress;
                ++history.consecutiveNoTimeProgress;
                history.maximumNoTimeProgress =
                    std::max(history.maximumNoTimeProgress, history.consecutiveNoTimeProgress);
            } else {
                history.consecutiveNoTimeProgress = 0;
            }
#endif
            // Face wins a tie: it assigns an exact end-of-step crossing to
            // the destination and prevents a boundary packet being stranded.
            if (faceDistance <= collision && faceDistance <= censusDistance) {
                ++tally.crossings;
                int const next = embeddedHit ? static_cast<int>(cell) :
                                               grid.across(cell, axis, side, packet.position);
                Position targetPosition = packet.position;
                if (!embeddedHit && next >= 0) {
                    if (grid.wraps(cell, axis, side)) {
                        targetPosition[axis] =
                            grid.lower[axis] + (side > 0 ? Length{} : config.length);
                    }
                }
                bool entersDiffusion = next >= 0 &&
                    (config.subcellInterface ?
                            (embeddedHit ||
                                containsDiffusion(
                                    grid, static_cast<size_t>(next), targetPosition)) :
                            grid.diffusion[static_cast<size_t>(next)] != 0);
                if (config.subcellInterface && next >= 0 && !embeddedHit) {
                    auto const& targetRegion = grid.diffusionRegion[static_cast<size_t>(next)];
                    // At the intersection of a Cartesian and embedded face,
                    // use the forward ray to assign the destination region.
                    // Merely touching the closed diffusion polyhedron does
                    // not create an MC-to-diffusion crossing.
                    if (targetRegion.cut &&
                        targetRegion.plane.signedDistance(targetPosition) == Length{}) {
                        entersDiffusion =
                            radiation_frame::dot(targetRegion.plane.normal, packet.direction) > 0.0;
                    }
                }
                if (next < 0) {
                    if (config.boundary == Boundary::outflow) {
#ifndef NDEBUG
                        ++history.escapes;
                        history.lastEvent = "escape through physical boundary";
#endif
                        tally.escaped += packet.energy;
                        packet.energy = Energy{};
                    } else {
#ifndef NDEBUG
                        ++history.boundaryReflections;
                        history.lastEvent = "physical-boundary reflection";
#endif
                        packet.direction[axis] = -packet.direction[axis];
                        if (config.subcellInterface) {
                            placeStreaming(packet, grid);
                        } else {
                            placeInside(packet, grid);
                        }
                    }
                } else if (entersDiffusion) {
#ifndef NDEBUG
                    ++history.diffusionInterfaces;
                    history.lastEvent = "diffusion-interface encounter";
#endif
                    size_t const target = static_cast<size_t>(next);
                    auto key = P1Currents::face(target, axis, -side, cell);
                    Vec3 interfaceNormal{};
                    interfaceNormal[axis] = -side;
                    auto interface = moving_interface::coefficients(frame[target],
                        config.lightSpeed, halfCellSigma(grid, config, target, axis, -side),
                        grid.spacing(target)[axis], axis, -side);
                    if (config.subcellInterface) {
                        DiffusionFace const* selected = nullptr;
                        auto const targetWidth = grid.spacing(target);
                        auto const scale = *std::max_element(targetWidth.begin(), targetWidth.end());
                        for (auto const& face : faces[target]) {
                            // A coarse target can have four distinct source
                            // apertures on the same Cartesian side.
                            if (face.coupled || face.other != static_cast<int>(cell) ||
                                face.axis != (embeddedHit ? -1 : axis) ||
                                (!embeddedHit && face.side != -side)) {
                                continue;
                            }
                            if (onPolygon(face.polygon, targetPosition, scale)) {
                                selected = &face;
                                break;
                            }
                        }
                        if (!selected) {
                            throw RetryRadiationStep(
                                "missing MC entry aperture on cut-cell diffusion boundary");
                        }
                        key = P1Currents::cut(target, selected - faces[target].data());
                        interfaceNormal = selected->normal;
                        interface = moving_interface::coefficients(frame[target],
                            config.lightSpeed, selected->opticalDepth / selected->distance,
                            2.0 * selected->distance, interfaceNormal);
                    }
                    // In the P1 scheme p is the coefficient of the incident
                    // current in the net Marshak flux, never a probability.
                    double const probability = currents ? 1.0 : interface.acceptance;
                    if (!(probability >= 0.0 && probability <= 1.0)) {
                        throw RetryRadiationStep(
                            "iterated moving diffusion interface is not admissible");
                    }
                    Energy const comovingEnergy = packet.energy *
                        radiation_frame::doppler(
                            packet.direction, frame[target], config.lightSpeed);
                    // The diffusion-order ledger omits radiation inertia.
                    // Reserve Newtonian work from the accepted bundle:
                    // R = E_accepted / gamma, where the expected accepted
                    // energy is p * E_comoving. The remaining
                    // gas energy is exactly u_frame.delta_P. At the
                    // converged material midpoint this is finite recoil
                    // work, leaving the thermal reservoir unchanged.
                    auto const initialEnergy = references.empty() ? packets[n].energy :
                        make<Energy>(references[n].energy);
                    auto const& initialDirection = references.empty() ? packets[n].direction :
                        references[n].direction;
                    Energy acceptedComoving = comovingEnergy * probability;
                    Energy reflectedComoving = comovingEnergy - acceptedComoving;
                    if (config.subcellInterface && reflectedComoving > Energy{} &&
                        reflectedComoving.value() < std::numeric_limits<double>::min()) {
                        // Complete only a machine-subnormal residual (native
                        // storage is erg). Repeated deterministic splits can
                        // otherwise round p*E to zero and leave E unchanged
                        // forever. Transfer the tail through the same D-field
                        // and material-work ledger as accepted radiation;
                        // do not discard its energy or photon momentum.
                        // This numerical completion changes neither the
                        // interface probability nor the normal-weight rule.
                        acceptedComoving = comovingEnergy;
                        reflectedComoving = Energy{};
                        ++tally.interfaceUnderflowTerminations;
                    } else if (config.subcellInterface && probability > 0.0 && probability < 1.0 &&
                        packet.energy < config.interfaceTailFraction * initialEnergy &&
                        comovingEnergy < config.interfaceTailFraction * initialEnergy *
                                radiation_frame::doppler(initialDirection,
                                    frame[target], config.lightSpeed)) {
                        // The reference is the immutable photon at the start
                        // of this transport history, including on a replay.
                        // A census starts a new reference. Compare both lab
                        // weights and photons transformed into the same
                        // target frame, so a frame change alone cannot select
                        // a tail. Choose the whole incoming bundle before
                        // tallying any split: its expected accepted energy is
                        // still p*E and its expected reflected energy (1-p)*E.
                        // This avoids following exponentially decaying tails
                        // through millions of finite interface encounters.
                        ++tally.interfaceAnalogTailEncounters;
                        if (uniform(packet.randomState) < probability) {
                            acceptedComoving = comovingEnergy;
                            reflectedComoving = Energy{};
                            ++tally.interfaceAnalogTailConversions;
                        } else {
                            acceptedComoving = Energy{};
                            reflectedComoving = comovingEnergy;
                        }
                    }
                    Energy const converted = acceptedComoving /
                        radiation_frame::lorentzFactor(frame[target], config.lightSpeed);
                    tally.incoming[target] += converted;
                    double const remaining = packet.remaining / dt;
                    if (currents) {
                        auto& record = currents->entries[key];
                        record.next += converted;
                        record.nextMoment += converted * remaining;
                        double const weight = currents->backward ? 1.0 : remaining;
                        tally.incomingMoment[target] += converted * (interface.acceptance * weight);
                    } else {
                        tally.incomingMoment[target] += converted * remaining;
                    }
                    tally.converted += converted;
                    // Remove the complete incoming photon momentum, then
                    // return the reflected momentum. The diffusion reservoir
                    // receives the accepted energy after work reservation.
                    tally.deposit(target, packet.energy, packet.direction, config.lightSpeed);
                    tally.materialEnergy[target] -= converted;
                    if (currents || (config.subcellInterface && reflectedComoving == Energy{})) {
                        // A fully converted bundle has no outgoing photon
                        // to sample or position in a streaming fragment.
                        packet.energy = Energy{};
                    } else {
                        Vec3 const reflectedDirection = config.subcellInterface ?
                            sampleInterfaceDirection(frame[target], config.lightSpeed,
                                interfaceNormal, packet.randomState) :
                            sampleInterfaceDirection(frame[target], config.lightSpeed,
                                axis, -side, packet.randomState);
                        auto const reflected = radiation_frame::toLab(reflectedComoving,
                            reflectedDirection, frame[target], config.lightSpeed);
                        packet.energy = reflected.energy;
                        packet.direction = reflected.direction;
                        tally.deposit(target, -packet.energy, packet.direction, config.lightSpeed);
                        if (config.subcellInterface) {
                            placeStreaming(packet, grid);
                        } else {
                            placeInside(packet, grid);
                        }
                    }
                } else {
#ifndef NDEBUG
                    ++history.cellCrossings;
                    history.lastEvent = "cell crossing";
#endif
                    packet.cell = static_cast<size_t>(next);
                    if (grid.wraps(cell, axis, side)) {
#ifndef NDEBUG
                        ++history.periodicWraps;
                        history.lastEvent = "periodic cell crossing";
#endif
                        packet.position[axis] =
                            grid.lower[axis] + (side > 0 ? Length{} : config.length);
                    }
                    if (config.subcellInterface) {
                        placeStreaming(packet, grid);
                    } else {
                        placeInside(packet, grid);
                    }
                }
            } else if (collision < censusDistance) {
#ifndef NDEBUG
                ++history.scatterings;
                history.lastEvent = "scattering";
#endif
                Energy const comovingEnergy = packet.energy * doppler;
                tally.deposit(cell, packet.energy, packet.direction, config.lightSpeed);
                auto const scattered = radiation_frame::toLab(comovingEnergy,
                    isotropic(packet.randomState), frame[cell], config.lightSpeed);
                packet.energy = scattered.energy;
                packet.direction = scattered.direction;
                tally.deposit(cell, -packet.energy, packet.direction, config.lightSpeed);
            } else {
#ifndef NDEBUG
                ++history.censusStops;
                history.lastEvent = "end of substep";
#endif
                packet.remaining = Time{};
                if (config.subcellInterface) {
                    placeStreaming(packet, grid);
                } else {
                    placeInside(packet, grid);
                }
            }
#ifndef NDEBUG
            history.lastRemainingAfter = packet.remaining;
#endif
        }

        if (packet.energy > Energy{}) {
            if (tickets)
                (*tickets)[survivors] = {(*tickets)[n].index, uint32_t(history.events)};
            packets[survivors++] = packet;
        }
    }
    packets.resize(survivors);
    if (tickets)
        tickets->resize(survivors);
    return tally;
}

}    // namespace mcfld
