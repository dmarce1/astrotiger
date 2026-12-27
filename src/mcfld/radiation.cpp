#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "mcfld/core.hpp"
#include "mcfld/moving_interface.hpp"
#include "mcfld/opacity_transport.hpp"
#include "mcfld/simd.hpp"

namespace mcfld {
namespace {

    class RetryRadiationStep : public std::runtime_error {
    public:
        using std::runtime_error::runtime_error;
    };

    class StiffRadiationStep : public RetryRadiationStep {
    public:
        using RetryRadiationStep::RetryRadiationStep;
    };

    constexpr size_t packetEventLimit = 1000000;
    constexpr int radiationSubdivisionLimit = 12;

    // Per-packet counters only; diagnostics do not consume random draws or change
    // transport decisions. Message formatting is deferred until the limit fails.
    struct PacketTransportHistory {
        size_t events = 0;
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
    };

    uint64_t mix(uint64_t x) {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    double uniform(uint64_t& state) {
        state += 0x9e3779b97f4a7c15ULL;
        // Open interval, including neither zero nor one.
        return (static_cast<double>(mix(state) >> 12) + 0.5) * 0x1.0p-52;
    }

    Vec3 isotropic(uint64_t& state) {
        double const mu = 2.0 * uniform(state) - 1.0;
        Angle const phi = units::make<Angle>(2.0 * std::numbers::pi) * uniform(state);
        double const sine = std::sqrt(std::max(0.0, 1.0 - mu * mu));
        return {mu, sine * units::cos(phi), sine * units::sin(phi)};
    }

    Vec3 sampleInterfaceDirection(
        VelocityVector const& velocity, Velocity lightSpeed, int axis, int side, uint64_t& state) {
        // Fix draw order across compilers; preserve the existing
        // GCC sequence (azimuth before radial) without argument-order dependence.
        double const azimuthSample = uniform(state);
        double const radialSample = uniform(state);
        return moving_interface::direction(
            velocity, lightSpeed, axis, side, radialSample, azimuthSample);
    }

    ExtinctionPolynomial absorptionPolynomial(Grid const& grid, Config const& config, size_t cell) {
        if (usesMaterialOpacity(config)) {
            return grid.absorptionExtinction[cell];
        }
        return {grid.gas[cell].density * grid.kappaAbsorption[cell], {}};
    }

    ExtinctionPolynomial scatteringPolynomial(Grid const& grid, Config const& config, size_t cell) {
        if (usesMaterialOpacity(config)) {
            return grid.scatteringExtinction[cell];
        }
        return {grid.gas[cell].density * grid.kappaScattering[cell], {}};
    }

    Extinction sigmaTotal(Grid const& grid, Config const& config, size_t cell) {
        return absorptionPolynomial(grid, config, cell).mean +
            scatteringPolynomial(grid, config, cell).mean;
    }

    std::string packetEventLimitMessage(Grid const& grid, Config const& config,
        Packet const& initial, Packet const& packet, size_t packetIndex, Time dt, double fleck,
        VelocityVector const& frameVelocity, PacketTransportHistory const& history) {
        size_t const cell = packet.cell;
        auto const ijk = grid.coordinates(cell);
        auto const lastIjk = grid.coordinates(history.lastCell);
        Position const center = grid.center(cell);
        Vec3 offset{};
        for (int axis = 0; axis < 3; ++axis) {
            offset[axis] = (packet.position[axis] - center[axis]) / grid.h[axis];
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
               << "  Cell widths (x,y,z)=(" << grid.h[0].value() << ',' << grid.h[1].value() << ','
               << grid.h[2].value() << ") cm; offset from center in cell widths=(" << offset[0]
               << ',' << offset[1] << ',' << offset[2] << ")\n"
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
               << (absorption.mean + scattering.mean) * grid.h[0] << ','
               << (absorption.mean + scattering.mean) * grid.h[1] << ','
               << (absorption.mean + scattering.mean) * grid.h[2]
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
                       << cut_cell::volume(streamingPolyhedron(grid, cell)) / grid.volume;
            }
        }
        return detail.str();
    }

    // Mean extinction on the half-cell center-to-face segment. For P1 this is the
    // exact normal optical resistance, unlike a point value that can vanish at a face.
    Extinction halfCellSigma(
        Grid const& grid, Config const& config, size_t cell, int axis, int side) {
        auto const absorption = absorptionPolynomial(grid, config, cell);
        auto const scattering = scatteringPolynomial(grid, config, cell);
        return absorption.mean + scattering.mean +
            (0.25 * side) * (absorption.slope[axis] + scattering.slope[axis]);
    }

    // Update the auxiliary thermal reservoir with the finite Newtonian recoil.
    // The total-energy ledger remains independent of the entropy/thermal tracer.
    void applyExchange(Conserved& gas, Config const& config, VelocityVector const& velocity,
        Energy energy, MomentumVector const& momentum, Volume volume) {
        if (energy == Energy{} && momentum == MomentumVector{}) {
            return;
        }
        EnergyDensity const thermal = internalEnergy(gas);
        if (config.hydro) {
            VelocityVector const before = radiation_frame::velocity(gas);
            MomentumDensityVector impulse{};
            for (int d = 0; d < 3; ++d) {
                impulse[d] = momentum[d] / volume;
            }
            EnergyDensity const heating = energy / volume - radiation_frame::dot(before, impulse) -
                radiation_frame::dot(impulse, impulse) / (2.0 * gas.density);
            gas.energy += energy / volume;
            for (int d = 0; d < 3; ++d) {
                gas.momentum[d] += impulse[d];
            }
            gas.thermalEnergy = thermal + heating;
        } else {
            EnergyDensity const heating =
                (energy - radiation_frame::dot(velocity, momentum)) / volume;
            gas.energy += heating;
            if (heating != EnergyDensity{} || gas.thermalEnergy != EnergyDensity{}) {
                gas.thermalEnergy = thermal + heating;
            }
        }
    }

    // Prescribed-velocity calculations record mechanical work separately.
    void exchange(Grid& grid, Config const& config, size_t cell, VelocityVector const& velocity,
        Energy energy, MomentumVector const& momentum, Diagnostics& diagnostics) {
        applyExchange(grid.gas[cell], config, velocity, energy, momentum, grid.volume);
        if (!config.hydro) {
            diagnostics.externalWork += radiation_frame::dot(velocity, momentum);
        }
    }

    MomentumVector photonMomentum(Energy energy, Vec3 const& direction, Velocity lightSpeed) {
        MomentumVector momentum{};
        for (int d = 0; d < 3; ++d) {
            momentum[d] = energy * direction[d] / lightSpeed;
        }
        return momentum;
    }

    bool admissibleProjection(Conserved const& gas, Config const& config,
        VelocityVector const& velocity, Energy energy, MomentumVector const& momentum,
        Volume volume) {
        Conserved projected = gas;
        applyExchange(projected, config, velocity, energy, momentum, volume);
        if (!units::isfinite(projected.density) || !units::isfinite(projected.energy) ||
            !units::isfinite(projected.thermalEnergy) ||
            projected.thermalEnergy < EnergyDensity{}) {
            return false;
        }
        for (MomentumDensity value : projected.momentum) {
            if (!units::isfinite(value)) {
                return false;
            }
        }
        if (!(projected.density > Density{})) {
            return false;
        }
        Temperature const temp = temperature(projected, config.cv);
        Pressure const p = pressure(projected, config.gamma);
        VelocityVector const projectedVelocity = radiation_frame::velocity(projected);
        auto const speedSquared = radiation_frame::dot(projectedVelocity, projectedVelocity);
        return units::isfinite(temp) && temp > Temperature{} && units::isfinite(p) &&
            p > Pressure{} && units::isfinite(speedSquared) &&
            speedSquared < config.lightSpeed * config.lightSpeed;
    }

    void placeInside(Packet& packet, Grid const& grid) {
        auto const ijk = grid.coordinates(packet.cell);
        for (int axis = 0; axis < 3; ++axis) {
            Length const lo = grid.lower[axis] + static_cast<double>(ijk[axis]) * grid.h[axis];
            Length const hi = grid.lower[axis] + static_cast<double>(ijk[axis] + 1) * grid.h[axis];
            packet.position[axis] = std::clamp(
                packet.position[axis], units::nextafter(lo, hi), units::nextafter(hi, lo));
        }
    }

    Vec3 sampleInterfaceDirection(
        VelocityVector const& velocity, Velocity lightSpeed, Vec3 const& normal, uint64_t& state) {
        double const azimuthSample = uniform(state);
        double const radialSample = uniform(state);
        return moving_interface::direction(
            velocity, lightSpeed, normal, radialSample, azimuthSample);
    }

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

    // An embedded-face ray is placed on the MC side with representable coordinates.
    // The displacement is purely roundoff-scale; finite transport still begins at
    // the sampled face and retains the original remaining flight time.
    void placeStreaming(Packet& packet, Grid const& grid) {
        placeInside(packet, grid);
        if (grid.diffusionRegion.empty() || !grid.diffusionRegion[packet.cell].cut) {
            return;
        }
        auto const& plane = grid.diffusionRegion[packet.cell].plane;
        if (plane.signedDistance(packet.position) < Length{}) {
            return;
        }
        Position const original = packet.position;
        Position const lower = cellLower(grid, packet.cell);
        Length arithmeticScale =
            *std::max_element(grid.h.begin(), grid.h.end()) + abs(plane.offset);
        for (int d = 0; d < 3; ++d) {
            arithmeticScale += abs(plane.normal[d] * original[d]);
        }
        Length const roundoff = 64.0 * std::numeric_limits<double>::epsilon() * arithmeticScale;
        if (plane.signedDistance(packet.position) > roundoff) {
            throw RetryRadiationStep("packet lies beyond roundoff inside a diffusion fragment");
        }
        std::array<int, 3> axes{0, 1, 2};
        std::sort(axes.begin(), axes.end(),
            [&](int a, int b) { return std::abs(plane.normal[a]) > std::abs(plane.normal[b]); });
        for (int iteration = 0; iteration < 16 && plane.signedDistance(packet.position) >= Length{};
            ++iteration) {
            for (int d : axes) {
                if (plane.normal[d] == 0.0) {
                    continue;
                }
                Length const residual = plane.signedDistance(packet.position);
                if (residual < Length{}) {
                    break;
                }
                Length const upper = lower[d] + grid.h[d];
                Length const toward = plane.normal[d] > 0.0 ? lower[d] : upper;
                // Flight subtraction can leave a small positive x at the plane
                // x=0; stepping a few ulps of that residual can never reach zero.
                // First remove the signed residue, then take a directed ulp into
                // MC. Bound the correction by arithmetic roundoff and the box,
                // including when a nearly tangential component is the only free
                // direction at an edge. Never relocate across a finite fragment.
                Length const projected = std::clamp(packet.position[d] - residual / plane.normal[d],
                    original[d] - 4.0 * roundoff, original[d] + 4.0 * roundoff);
                packet.position[d] = std::clamp(units::nextafter(projected, toward),
                    units::nextafter(lower[d], upper), units::nextafter(upper, lower[d]));
            }
        }
        if (plane.signedDistance(packet.position) >= Length{}) {
            throw RetryRadiationStep(
                "could not place embedded-face packet in its streaming fragment");
        }
    }

}    // namespace

void Radiation::populateCell(std::vector<Packet>& destination, Grid const& grid, size_t cell,
    Energy energy, Time duration, bool volumeSource, uint64_t salt) const {
    if (energy <= Energy{}) {
        return;
    }
    checkBatch(destination);
    Energy remainingEnergy = energy;
    auto const ijk = grid.coordinates(cell);
    Vec3 pairedDirection{};
    for (size_t n = 0; n < config_.packetsPerCell; ++n) {
        Packet packet;
        packet.randomState = mix(config_.seed ^ mix(cell + 0x123456789ULL) ^
            mix(n + 0x987654321ULL) ^ mix(salt + 0xabcdefULL));
        packet.cell = cell;
        packet.energy = n + 1 == config_.packetsPerCell ?
            remainingEnergy :
            energy / static_cast<double>(config_.packetsPerCell);
        remainingEnergy -= packet.energy;
        for (int axis = 0; axis < 3; ++axis) {
            packet.position[axis] =
                grid.lower[axis] + (ijk[axis] + uniform(packet.randomState)) * grid.h[axis];
        }
        Vec3 comovingDirection = isotropic(packet.randomState);
        if (!volumeSource && config_.packetsPerCell % 2 == 0) {
            // An isotropic census carries no net comoving flux. Pair directions
            // to remove sampling recoil at rest when changing representations.
            if (n % 2 == 0) {
                pairedDirection = comovingDirection;
            } else {
                for (int d = 0; d < 3; ++d) {
                    comovingDirection[d] = -pairedDirection[d];
                }
            }
        }
        auto const photon = radiation_frame::toLab(
            packet.energy, comovingDirection, frameVelocity_[cell], config_.lightSpeed);
        packet.direction = photon.direction;
        packet.energy = photon.energy;
        if (!volumeSource) {
            // A census represents E0 on a lab-time slice, not an emission event.
            packet.energy /= radiation_frame::doppler(
                packet.direction, frameVelocity_[cell], config_.lightSpeed);
        }
        packet.remaining = volumeSource ? duration * uniform(packet.randomState) : duration;
        destination.push_back(packet);
    }
}

void Radiation::populateRegion(std::vector<Packet>& destination, Grid const&, size_t cell,
    cut_cell::Polyhedron const& region, Energy energy, Time duration, bool volumeSource,
    uint64_t salt) const {
    if (energy <= Energy{}) {
        return;
    }
    checkBatch(destination);
    Energy remainingEnergy = energy;
    Vec3 pairedDirection{};
    for (size_t n = 0; n < config_.packetsPerCell; ++n) {
        Packet packet;
        packet.randomState = mix(config_.seed ^ mix(cell + 0x123456789ULL) ^
            mix(n + 0x987654321ULL) ^ mix(salt + 0xabcdefULL));
        packet.cell = cell;
        packet.energy = n + 1 == config_.packetsPerCell ?
            remainingEnergy :
            energy / static_cast<double>(config_.packetsPerCell);
        remainingEnergy -= packet.energy;
        std::array<double, 4> samples{};
        for (double& sample : samples) {
            sample = uniform(packet.randomState);
        }
        packet.position = cut_cell::sampleVolume(region, samples);
        Vec3 comovingDirection = isotropic(packet.randomState);
        if (!volumeSource && config_.packetsPerCell % 2 == 0) {
            // An isotropic census carries no net comoving flux. Pair directions
            // to remove sampling recoil at rest when changing representations.
            if (n % 2 == 0) {
                pairedDirection = comovingDirection;
            } else {
                for (int d = 0; d < 3; ++d) {
                    comovingDirection[d] = -pairedDirection[d];
                }
            }
        }
        auto const photon = radiation_frame::toLab(
            packet.energy, comovingDirection, frameVelocity_[cell], config_.lightSpeed);
        packet.direction = photon.direction;
        packet.energy = photon.energy;
        if (!volumeSource) {
            // A census represents E0 on a lab-time slice, not an emission event.
            packet.energy /= radiation_frame::doppler(
                packet.direction, frameVelocity_[cell], config_.lightSpeed);
        }
        packet.remaining = volumeSource ? duration * uniform(packet.randomState) : duration;
        destination.push_back(packet);
    }
}

void Radiation::classifySubcell(Grid& grid, Diagnostics* diagnostics) {
    // Each remap reads only its own old reservoir. Save just the geometry.
    auto const previous = grid.diffusionRegion;
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        grid.diffusionRegion[cell] = reconstructDiffusionRegion(grid, config_, cell);
        grid.diffusion[cell] =
            static_cast<unsigned char>(grid.diffusionRegion[cell].fraction > 0.0);
    }
    std::vector<Energy> converted(grid.size()), work(grid.size());
    std::vector<MomentumVector> momentum(grid.size());
    bool changed;
    do {
        changed = false;
        faces_.clear();
        faces_ = buildDiffusionFaces(grid, config_);
        std::fill(converted.begin(), converted.end(), Energy{});
        std::fill(momentum.begin(), momentum.end(), MomentumVector{});
        std::fill(work.begin(), work.end(), Energy{});
        for (Packet const& packet : packets_) {
            if (!containsDiffusion(grid, packet.cell, packet.position)) {
                continue;
            }
            converted[packet.cell] += packet.energy;
            for (int d = 0; d < 3; ++d) {
                momentum[packet.cell][d] +=
                    packet.energy * packet.direction[d] / config_.lightSpeed;
            }
        }
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            if (!grid.diffusion[cell]) {
                continue;
            }
            work[cell] = radiation_frame::dot(frameVelocity_[cell], momentum[cell]);
            if (config_.hydro) {
                work[cell] += radiation_frame::dot(momentum[cell], momentum[cell]) /
                    (2.0 * grid.gas[cell].density * grid.volume);
            }
            converted[cell] -= work[cell];
            bool admissible = converted[cell] >= Energy{} && units::isfinite(converted[cell]) &&
                admissibleProjection(grid.gas[cell], config_, frameVelocity_[cell], work[cell],
                    momentum[cell], grid.volume);
            for (auto const& face : faces_[cell]) {
                if (face.coupled || (face.other < 0 && config_.boundary != Boundary::outflow)) {
                    continue;
                }
                if (!(face.distance > Length{}) || !(face.opticalDepth > 0.0)) {
                    admissible = false;
                    break;
                }
                auto const coefficients =
                    moving_interface::coefficients(frameVelocity_[cell], config_.lightSpeed,
                        face.opticalDepth / face.distance, 2.0 * face.distance, face.normal);
                admissible = admissible && units::isfinite(coefficients.leakage) &&
                    coefficients.leakage >= Velocity{} &&
                    (face.other < 0 ||
                        (coefficients.acceptance >= 0.0 && coefficients.acceptance <= 1.0));
            }
            if (!admissible) {
                if (config_.mode == RadiationMode::diffusion) {
                    throw std::runtime_error(
                        "cut-cell diffusion fragment requires kinetic transport");
                }
                grid.diffusionRegion[cell] = DiffusionRegion{};
                grid.diffusionRegion[cell].centroid = grid.center(cell);
                grid.diffusion[cell] = 0;
                changed = true;
                if (diagnostics) {
                    ++diagnostics->interfaceFallbackCells;
                }
            }
        }
    } while (changed);
    if (diagnostics) {
        for (auto const& region : grid.diffusionRegion) {
            if (region.regularizedStreamingFraction > 0.0) {
                ++diagnostics->cutCellRegularizations;
            }
        }
    }
    // Retain exactly the old/new overlap. Newly uncovered old diffusion volume
    // becomes a packet census; packets inside newly covered volume isotropize.
    std::vector<cut_cell::Polyhedron> released(grid.size());
    std::vector<Energy> releasedEnergy(grid.size());
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        double const oldFraction = previous[cell].fraction;
        double const newFraction = diffusionFraction(grid, cell);
        Volume overlap{};
        if (oldFraction > 0.0) {
            auto const& oldGeometry = previous[cell];
            auto const& newGeometry = grid.diffusionRegion[cell];
            bool const identical = oldFraction == newFraction &&
                oldGeometry.cut == newGeometry.cut &&
                (!oldGeometry.cut ||
                    (oldGeometry.plane.normal == newGeometry.plane.normal &&
                        oldGeometry.plane.offset == newGeometry.plane.offset));
            cut_cell::Polyhedron oldRegion;
            if (identical || newFraction >= 1.0) {
                overlap = oldFraction * grid.volume;
            } else {
                oldRegion = cut_cell::box(cellLower(grid, cell), grid.h);
                if (oldGeometry.cut) {
                    oldRegion = cut_cell::clip(oldRegion, oldGeometry.plane);
                }
                if (newFraction <= 0.0) {
                    released[cell] = std::move(oldRegion);
                } else {
                    overlap = cut_cell::volume(
                        cut_cell::clip(oldRegion, grid.diffusionRegion[cell].plane));
                    released[cell] =
                        cut_cell::clip(oldRegion, grid.diffusionRegion[cell].plane.flipped());
                }
            }
            // Difference of volumes keeps the energy partition exact even
            // when complementary polyhedron sums differ at machine precision.
            Volume removed = oldFraction * grid.volume - overlap;
            Volume const roundoff = 256.0 * std::numeric_limits<double>::epsilon() * grid.volume;
            if ((removed < Volume{} && removed >= -roundoff) ||
                (removed <= roundoff && cut_cell::volume(released[cell]) == Volume{})) {
                removed = Volume{};
                overlap = oldFraction * grid.volume;
            }
            if (removed < Volume{}) {
                std::ostringstream detail;
                detail.precision(17);
                detail << "negative cut-cell remap volume: cell=" << cell
                       << ", old f=" << oldFraction << ", new f=" << newFraction
                       << ", overlap/V=" << static_cast<double>(overlap / grid.volume)
                       << ", old geometry/V="
                       << static_cast<double>(cut_cell::volume(oldRegion) / grid.volume)
                       << ", released geometry/V="
                       << static_cast<double>(cut_cell::volume(released[cell]) / grid.volume)
                       << ", removed/V=" << static_cast<double>(removed / grid.volume)
                       << ", tolerance/V=" << static_cast<double>(roundoff / grid.volume)
                       << "; old plane n=(" << oldGeometry.plane.normal[0] << ','
                       << oldGeometry.plane.normal[1] << ',' << oldGeometry.plane.normal[2]
                       << "), offset=" << oldGeometry.plane.offset.value() << "; new plane n=("
                       << newGeometry.plane.normal[0] << ',' << newGeometry.plane.normal[1] << ','
                       << newGeometry.plane.normal[2]
                       << "), offset=" << newGeometry.plane.offset.value();
                Position const lower = cellLower(grid, cell);
                detail << "; lower=(" << lower[0].value() << ',' << lower[1].value() << ','
                       << lower[2].value() << "), h=(" << grid.h[0].value() << ','
                       << grid.h[1].value() << ',' << grid.h[2].value() << ") cm";
                throw std::runtime_error(detail.str());
            }
            releasedEnergy[cell] = grid.radiation[cell] * removed;
        }
        grid.radiation[cell] = newFraction > 0.0 ?
            (grid.radiation[cell] * overlap + converted[cell]) / (newFraction * grid.volume) :
            EnergyDensity{};
        if (diagnostics && newFraction > 0.0) {
            exchange(grid, config_, cell, frameVelocity_[cell], work[cell], momentum[cell],
                *diagnostics);
        }
    }
    std::erase_if(packets_, [&](Packet const& packet) {
        return containsDiffusion(grid, packet.cell, packet.position);
    });
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        Energy const energy = releasedEnergy[cell];
        if (!(energy > Energy{})) {
            continue;
        }
        size_t const first = packets_.size();
        populateRegion(packets_, grid, cell, released[cell], energy, Time{}, false, 7 * step_ + 1);
        if (!diagnostics) {
            continue;
        }
        Energy labEnergy{};
        MomentumVector recoil{};
        for (size_t n = first; n < packets_.size(); ++n) {
            labEnergy += packets_[n].energy;
            for (int d = 0; d < 3; ++d) {
                recoil[d] -= packets_[n].energy * packets_[n].direction[d] / config_.lightSpeed;
            }
        }
        if (!admissibleProjection(grid.gas[cell], config_, frameVelocity_[cell], energy - labEnergy,
                recoil, grid.volume)) {
            Mass const mass = grid.gas[cell].density * grid.volume;
            Energy const linear = labEnergy + radiation_frame::dot(frameVelocity_[cell], recoil);
            Momentum const norm = units::hypot(recoil[0], recoil[1], recoil[2]);
            auto const rootQuadratic = norm / sqrt(2.0 * mass);
            Energy const denominator = config_.hydro ?
                0.5 * linear + 0.5 * units::hypot(linear, 2.0 * rootQuadratic * sqrt(energy)) :
                linear;
            double const scale = energy / denominator;
            if (!(linear > Energy{}) || !(scale > 0.0) || !units::isfinite(scale)) {
                throw std::runtime_error("cut-cell remap recoil has no admissible projection");
            }
            labEnergy = Energy{};
            recoil.fill(Momentum{});
            for (size_t n = first; n < packets_.size(); ++n) {
                packets_[n].energy *= scale;
                labEnergy += packets_[n].energy;
                for (int d = 0; d < 3; ++d) {
                    recoil[d] -= packets_[n].energy * packets_[n].direction[d] / config_.lightSpeed;
                }
            }
            if (!admissibleProjection(grid.gas[cell], config_, frameVelocity_[cell],
                    energy - labEnergy, recoil, grid.volume)) {
                throw std::runtime_error("cut-cell remap recoil exceeds material limits");
            }
            ++diagnostics->censusRecoilCorrections;
        }
        exchange(
            grid, config_, cell, frameVelocity_[cell], energy - labEnergy, recoil, *diagnostics);
    }
    updateCensus(grid);
}

void Radiation::classify(Grid& grid, Diagnostics* diagnostics) {
    if (config_.subcellInterface) {
        classifySubcell(grid, diagnostics);
        return;
    }
    auto const previous = grid.diffusion;
    Length const h = *std::min_element(grid.h.begin(), grid.h.end());
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        grid.diffusion[cell] =
            static_cast<unsigned char>(config_.mode == RadiationMode::diffusion ||
                (config_.mode == RadiationMode::hybrid &&
                    sigmaTotal(grid, config_, cell) * h >= config_.diffusionThreshold));
    }
    // Reserve the full gas impulse's kinetic work from the new diffusion
    // reservoir. The diffusion-order model omits radiation inertia; retaining
    // gamma*(L-u.P) here spuriously cools Newtonian material by O(v^2/c^2).
    // Test complete cell transfers before changing gas or consuming packets.
    std::vector<Energy> projectedRadiation(grid.size()), projectedEnergy(grid.size());
    std::vector<MomentumVector> projectedMomentum(grid.size());
    for (Packet const& packet : packets_) {
        if (previous[packet.cell] || !grid.diffusion[packet.cell]) {
            continue;
        }
        projectedRadiation[packet.cell] += packet.energy;
        for (int d = 0; d < 3; ++d) {
            projectedMomentum[packet.cell][d] +=
                packet.energy * packet.direction[d] / config_.lightSpeed;
        }
    }
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        if (previous[cell] || !grid.diffusion[cell]) {
            continue;
        }
        projectedEnergy[cell] = radiation_frame::dot(frameVelocity_[cell], projectedMomentum[cell]);
        if (config_.hydro) {
            projectedEnergy[cell] +=
                radiation_frame::dot(projectedMomentum[cell], projectedMomentum[cell]) /
                (2.0 * grid.gas[cell].density * grid.volume);
        }
        projectedRadiation[cell] -= projectedEnergy[cell];
    }
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        if (previous[cell] || !grid.diffusion[cell]) {
            continue;
        }
        if (!(projectedRadiation[cell] >= Energy{}) || !units::isfinite(projectedRadiation[cell]) ||
            !admissibleProjection(grid.gas[cell], config_, frameVelocity_[cell],
                projectedEnergy[cell], projectedMomentum[cell], grid.volume)) {
            if (config_.mode == RadiationMode::diffusion) {
                throw std::runtime_error(
                    "radiation isotropization would make the material nonphysical");
            }
            grid.diffusion[cell] = 0;
            if (diagnostics) {
                ++diagnostics->interfaceFallbackCells;
            }
        }
    }
    // The positive stochastic realization of the moving Marshak condition has
    // a restricted current range. Resolve unsupported interfaces with IMC;
    // repeat because demotion exposes additional diffusion faces.
    bool changed;
    do {
        changed = false;
        std::vector<size_t> demote;
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            if (!grid.diffusion[cell]) {
                continue;
            }
            bool admissible = true;
            for (int axis = 0; axis < 3; ++axis) {
                for (int side : {-1, 1}) {
                    int const other = grid.neighbor(cell, axis, side, config_.boundary);
                    if (other < 0 || grid.diffusion[static_cast<size_t>(other)]) {
                        continue;
                    }
                    auto const face = moving_interface::coefficients(frameVelocity_[cell],
                        config_.lightSpeed, halfCellSigma(grid, config_, cell, axis, side),
                        grid.h[axis], axis, side);
                    admissible = admissible && face.acceptance >= 0.0 && face.acceptance <= 1.0;
                }
            }
            if (!admissible) {
                demote.push_back(cell);
            }
        }
        for (size_t cell : demote) {
            if (config_.mode == RadiationMode::diffusion) {
                throw std::runtime_error("moving diffusion interface requires kinetic transport");
            }
            grid.diffusion[cell] = 0;
            if (diagnostics) {
                ++diagnostics->interfaceFallbackCells;
            }
            changed = true;
        }
    } while (changed);

    // The removed photon momentum goes to material, and its finite kinetic
    // work has already been reserved from the diffusion energy above.
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        if (!previous[cell] && grid.diffusion[cell]) {
            grid.radiation[cell] = projectedRadiation[cell] / grid.volume;
            if (diagnostics) {
                exchange(grid, config_, cell, frameVelocity_[cell], projectedEnergy[cell],
                    projectedMomentum[cell], *diagnostics);
            }
        }
    }
    std::erase_if(packets_, [&](Packet const& packet) { return grid.diffusion[packet.cell] != 0; });
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        if (!previous[cell] || grid.diffusion[cell]) {
            continue;
        }
        size_t const first = packets_.size();
        Energy const energy = grid.radiation[cell] * grid.volume;
        populateCell(packets_, grid, cell, energy, Time{}, false, 7 * step_ + 1);
        if (diagnostics) {
            Energy labEnergy = Energy{};
            MomentumVector momentum{};
            for (size_t n = first; n < packets_.size(); ++n) {
                Packet const& packet = packets_[n];
                labEnergy += packet.energy;
                for (int d = 0; d < 3; ++d) {
                    momentum[d] -= packet.energy * packet.direction[d] / config_.lightSpeed;
                }
            }
            if (!admissibleProjection(grid.gas[cell], config_, frameVelocity_[cell],
                    energy - labEnergy, momentum, grid.volume)) {
                // A sampled census can carry a finite net momentum. If its
                // unmodified recoil exhausts the thermal reservoir, determine
                // its amplitude from conserved energy and momentum while
                // preserving the original material internal energy:
                // E0 = s (L - u.P) + s^2 |P|^2/(2 M).
                Mass const mass = grid.gas[cell].density * grid.volume;
                Energy const linear =
                    labEnergy + radiation_frame::dot(frameVelocity_[cell], momentum);
                Momentum const momentumNorm = units::hypot(momentum[0], momentum[1], momentum[2]);
                auto const rootQuadratic = momentumNorm / sqrt(2.0 * mass);
                Energy const denominator = config_.hydro ?
                    0.5 * linear + 0.5 * units::hypot(linear, 2.0 * rootQuadratic * sqrt(energy)) :
                    linear;
                double const scale = energy / denominator;
                if (!(mass > Mass{}) || !(linear > Energy{}) || !(scale > 0.0) ||
                    !units::isfinite(scale)) {
                    throw std::runtime_error(
                        "census recoil has no admissible nonrelativistic material projection");
                }
                labEnergy = Energy{};
                momentum.fill(Momentum{});
                for (size_t n = first; n < packets_.size(); ++n) {
                    Packet& packet = packets_[n];
                    packet.energy *= scale;
                    labEnergy += packet.energy;
                    for (int d = 0; d < 3; ++d) {
                        momentum[d] -= packet.energy * packet.direction[d] / config_.lightSpeed;
                    }
                }
                if (!admissibleProjection(grid.gas[cell], config_, frameVelocity_[cell],
                        energy - labEnergy, momentum, grid.volume)) {
                    throw std::runtime_error(
                        "census recoil exceeds nonrelativistic material limits");
                }
                ++diagnostics->censusRecoilCorrections;
            }
            exchange(grid, config_, cell, frameVelocity_[cell], energy - labEnergy, momentum,
                *diagnostics);
        }
    }
    updateCensus(grid);
}

void Radiation::checkGrid(Grid const& grid) const {
    Length const low = config_.problem == "sphere" ? -0.5 * config_.length : Length{};
    if (config_.subcellInterface != !grid.diffusionRegion.empty() || grid.nx != config_.nx ||
        grid.ny != config_.ny || grid.nz != config_.nz ||
        grid.size() != static_cast<size_t>(config_.nx) * config_.ny * config_.nz ||
        grid.lower != Position{low, low, low} ||
        grid.h[0] != config_.length / static_cast<double>(grid.nx) ||
        grid.h[1] != config_.length / static_cast<double>(grid.ny) ||
        grid.h[2] != config_.length / static_cast<double>(grid.nz)) {
        throw std::invalid_argument("MCFLD grid and radiation geometry differ");
    }
}

void Radiation::checkBatch(std::vector<Packet> const& packets) const {
    if (packets.size() > config_.maxPackets ||
        config_.packetsPerCell > config_.maxPackets - packets.size()) {
        throw std::length_error("MCFLD packet limit exceeded. Reduce mcfld.packetsPerCell "
                                "or increase mcfld.maxPackets");
    }
}

void Radiation::initialize(Grid& grid, Diagnostics* diagnostics) {
    checkGrid(grid);
    for (auto const& gas : grid.gas) {
        if (!(gas.density > Density{} && units::isfinite(gas.density))) {
            throw std::invalid_argument("MCFLD requires positive finite density");
        }
    }
    sourceWeights_.clear();
    bool const equilibriumSphere = config_.problem == "sphere" && usesMaterialOpacity(config_);
    if (equilibriumSphere) {
        // Select the actual diffusion mask without creating a streaming census.
        std::fill(grid.radiation.begin(), grid.radiation.end(), EnergyDensity{});
    }
    updateMaterialOpacity(grid, config_);
    packets_.clear();
    step_ = 0;
    frameVelocity_.resize(grid.size());
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        frameVelocity_[cell] = radiation_frame::velocity(grid.gas[cell]);
        radiation_frame::lorentzFactor(frameVelocity_[cell], config_.lightSpeed);
    }
    if (config_.problem == "sphere" && config_.sphereLuminosity > Power{}) {
        sourceWeights_.assign(grid.size(), 0.0);
        // Normalize the cell-centered Gaussian to a prescribed luminosity.
        // Restrict its support to the opaque sphere, without heating the exterior.
        constexpr double radiusSquared = 0.25 * 0.25;
        constexpr double widthSquared = 0.05 * 0.05;
        double nearestSquared = std::numeric_limits<double>::infinity();
        auto radiusAt = [&](size_t cell) {
            auto const position = grid.center(cell);
            double squared = 0.0;
            for (Length coordinate : position) {
                double const scaled = coordinate / config_.length;
                squared += scaled * scaled;
            }
            return squared;
        };
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            nearestSquared = std::min(nearestSquared, radiusAt(cell));
        }
        if (nearestSquared > radiusSquared) {
            throw std::invalid_argument(
                "sphere source has no cells inside the sphere; increase grid resolution");
        }
        double sum = 0.0;
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            double const squared = radiusAt(cell);
            if (squared <= radiusSquared) {
                // Shifting all exponents equally preserves normalized weights
                // and avoids underflow when the central profile is unresolved.
                sourceWeights_[cell] = std::exp(-(squared - nearestSquared) / widthSquared);
                sum += sourceWeights_[cell];
            }
        }
        for (double& weight : sourceWeights_) {
            weight /= sum;
        }
    }
    // Treat the supplied initial E as a grid field, then convert streaming cells.
    std::fill(grid.diffusion.begin(), grid.diffusion.end(), 1);
    if (config_.subcellInterface) {
        grid.diffusionRegion.resize(grid.size());
        grid.radiationStreaming.assign(grid.size(), EnergyDensity{});
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            grid.diffusionRegion[cell] = DiffusionRegion{};
            grid.diffusionRegion[cell].fraction = 1.0;
            grid.diffusionRegion[cell].cut = false;
            grid.diffusionRegion[cell].centroid = grid.center(cell);
        }
    }
    classify(grid);
    faces_.clear();
    if (diagnostics && config_.subcellInterface) {
        for (auto const& region : grid.diffusionRegion) {
            if (region.regularizedStreamingFraction > 0.0) {
                ++diagnostics->cutCellRegularizations;
            }
        }
    }
    if (diagnostics && config_.mode == RadiationMode::hybrid) {
        Length const h = *std::min_element(grid.h.begin(), grid.h.end());
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            if (!grid.diffusion[cell] &&
                sigmaTotal(grid, config_, cell) * h >= config_.diffusionThreshold) {
                ++diagnostics->interfaceFallbackCells;
            }
        }
    }
    if (equilibriumSphere) {
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            if (grid.diffusion[cell]) {
                grid.radiation[cell] =
                    config_.radiationConstant * pow<4>(temperature(grid.gas[cell], config_.cv));
                if (!units::isfinite(grid.radiation[cell])) {
                    throw std::runtime_error("nonfinite initial sphere LTE radiation");
                }
            }
        }
        updateCensus(grid);
    }
}

void Radiation::updateCensus(Grid& grid) const {
    checkGrid(grid);
    size_t const count = grid.size();
    auto& streaming = config_.subcellInterface ? grid.radiationStreaming : grid.radiation;
    for (size_t cell = 0; cell < count; ++cell) {
        if (config_.subcellInterface || !grid.diffusion[cell]) {
            streaming[cell] = EnergyDensity{};
            grid.radiationLab[cell] = EnergyDensity{};
        } else {
            grid.radiationLab[cell] = grid.radiation[cell];
        }
    }
    // A lab-time census needs two Doppler factors. A photon crossing an
    // interface transfers just one factor of its lab energy.
    for (auto const& packet : packets_) {
        size_t const cell = packet.cell;
        auto const velocity = radiation_frame::velocity(grid.gas[cell]);
        double const factor =
            radiation_frame::doppler(packet.direction, velocity, config_.lightSpeed);
        auto const density = packet.energy / grid.volume;
        streaming[cell] += (factor * factor) * density;
        grid.radiationLab[cell] += density;
    }
}

void Radiation::transport(Grid& grid, std::vector<Packet>& packets, Time dt,
    std::vector<double> const& fleck, std::vector<EnergyDensity>& incoming,
    std::vector<EnergyDensity>& incomingMoment, Diagnostics& diagnostics) {
    if (packets.empty()) {
        return;
    }
    struct Tally {
        std::vector<Energy> materialEnergy, incoming, incomingMoment;
        std::vector<MomentumVector> materialMomentum;
        Energy escaped{}, converted{};
        size_t crossings = 0;
        size_t interfaceUnderflowTerminations = 0;
        size_t interfaceAnalogTailEncounters = 0;
        size_t interfaceAnalogTailConversions = 0;
        explicit Tally(size_t size)
          : materialEnergy(size)
          , incoming(size)
          , incomingMoment(size)
          , materialMomentum(size) {}
        void deposit(size_t cell, Energy energy, Vec3 const& direction, Velocity lightSpeed) {
            materialEnergy[cell] += energy;
            for (int d = 0; d < 3; ++d) {
                materialMomentum[cell][d] += energy * direction[d] / lightSpeed;
            }
        }
    };
    std::vector<double> frameGamma(grid.size());
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        frameGamma[cell] = radiation_frame::lorentzFactor(frameVelocity_[cell], config_.lightSpeed);
    }
    Tally tally(grid.size());
    // Compact in place. Each history survives at most once, in census order.
    size_t survivors = 0;
    for (size_t n = 0; n < packets.size(); ++n) {
        Packet packet = packets[n];
        PacketTransportHistory history;
        while (packet.remaining > Time{} && packet.energy > Energy{}) {
            if (history.events == packetEventLimit) {
                throw RetryRadiationStep(packetEventLimitMessage(grid, config_, packets[n], packet,
                    n, dt, fleck[packet.cell], frameVelocity_[packet.cell], history));
            }
            ++history.events;
            size_t const cell = packet.cell;
            double const doppler = frameGamma[cell] *
                (1.0 -
                    radiation_frame::dot(packet.direction, frameVelocity_[cell]) /
                        config_.lightSpeed);
            Vec3 normalizedOffset{};
            Position const center = grid.center(cell);
            for (int d = 0; d < 3; ++d) {
                normalizedOffset[d] = (packet.position[d] - center[d]) / grid.h[d];
            }
            auto const sigmaA =
                opacity_transport::alongRay(absorptionPolynomial(grid, config_, cell),
                    normalizedOffset, packet.direction, grid.h);
            auto const sigmaS =
                opacity_transport::alongRay(scatteringPolynomial(grid, config_, cell),
                    normalizedOffset, packet.direction, grid.h);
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
                Length const face =
                    grid.lower[d] + static_cast<double>(ijk[d] + (sign > 0 ? 1 : 0)) * grid.h[d];
                Length const distance =
                    std::max(Length{}, (face - packet.position[d]) / packet.direction[d]);
                if (distance < faceDistance) {
                    faceDistance = distance;
                    axis = d;
                    side = sign;
                }
            }
            bool embeddedHit = false;
            if (config_.subcellInterface && grid.diffusionRegion[cell].cut) {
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
            Length const censusDistance = config_.lightSpeed * packet.remaining;
            Length const segmentDistance = std::min(faceDistance, censusDistance);
            Length const collision = scattering.opticalDepth(segmentDistance) > 0.0 ?
                opacity_transport::distanceToOpticalDepth(
                    scattering, -std::log(uniform(packet.randomState)), segmentDistance) :
                units::make<Length>(std::numeric_limits<double>::infinity());
            Length const distance = std::min(segmentDistance, collision);
            double const opticalDepth = absorption.opticalDepth(distance);
            double const fraction = -std::expm1(-opticalDepth);
            Energy const absorbed = packet.energy * fraction;
            tally.deposit(cell, absorbed, packet.direction, config_.lightSpeed);
            packet.energy -= absorbed;
            for (int d = 0; d < 3; ++d) {
                packet.position[d] += packet.direction[d] * distance;
            }
            history.lastRemainingBefore = packet.remaining;
            packet.remaining = std::max(Time{}, packet.remaining - distance / config_.lightSpeed);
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
            // Face wins a tie: it assigns an exact end-of-step crossing to
            // the destination and prevents a boundary packet being stranded.
            if (faceDistance <= collision && faceDistance <= censusDistance) {
                ++tally.crossings;
                int const next = embeddedHit ? static_cast<int>(cell) :
                                               grid.neighbor(cell, axis, side, config_.boundary);
                Position targetPosition = packet.position;
                if (!embeddedHit && next >= 0) {
                    auto const targetCoordinates = grid.coordinates(static_cast<size_t>(next));
                    if (targetCoordinates[axis] != ijk[axis] + side) {
                        targetPosition[axis] =
                            grid.lower[axis] + (side > 0 ? Length{} : config_.length);
                    }
                }
                bool entersDiffusion = next >= 0 &&
                    (config_.subcellInterface ?
                            (embeddedHit ||
                                containsDiffusion(
                                    grid, static_cast<size_t>(next), targetPosition)) :
                            grid.diffusion[static_cast<size_t>(next)] != 0);
                if (config_.subcellInterface && next >= 0 && !embeddedHit) {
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
                    if (config_.boundary == Boundary::outflow) {
                        ++history.escapes;
                        history.lastEvent = "escape through physical boundary";
                        tally.escaped += packet.energy;
                        packet.energy = Energy{};
                    } else {
                        ++history.boundaryReflections;
                        history.lastEvent = "physical-boundary reflection";
                        packet.direction[axis] = -packet.direction[axis];
                        if (config_.subcellInterface) {
                            placeStreaming(packet, grid);
                        } else {
                            placeInside(packet, grid);
                        }
                    }
                } else if (entersDiffusion) {
                    ++history.diffusionInterfaces;
                    history.lastEvent = "diffusion-interface encounter";
                    size_t const target = static_cast<size_t>(next);
                    Vec3 interfaceNormal{};
                    interfaceNormal[axis] = -side;
                    auto interface = moving_interface::coefficients(frameVelocity_[target],
                        config_.lightSpeed, halfCellSigma(grid, config_, target, axis, -side),
                        grid.h[axis], axis, -side);
                    if (config_.subcellInterface) {
                        DiffusionFace const* selected = nullptr;
                        for (auto const& face : faces_[target]) {
                            if (face.coupled || face.axis != (embeddedHit ? -1 : axis) ||
                                (!embeddedHit && face.side != -side)) {
                                continue;
                            }
                            if (onPolygon(face.polygon, targetPosition,
                                    *std::max_element(grid.h.begin(), grid.h.end()))) {
                                selected = &face;
                                break;
                            }
                        }
                        if (!selected) {
                            throw RetryRadiationStep(
                                "missing MC entry aperture on cut-cell diffusion boundary");
                        }
                        interfaceNormal = selected->normal;
                        interface = moving_interface::coefficients(frameVelocity_[target],
                            config_.lightSpeed, selected->opticalDepth / selected->distance,
                            2.0 * selected->distance, interfaceNormal);
                    }
                    double const probability = interface.acceptance;
                    if (!(probability >= 0.0 && probability <= 1.0)) {
                        throw RetryRadiationStep(
                            "iterated moving diffusion interface is not admissible");
                    }
                    Energy const comovingEnergy = packet.energy *
                        radiation_frame::doppler(
                            packet.direction, frameVelocity_[target], config_.lightSpeed);
                    // The diffusion-order ledger omits radiation inertia.
                    // Reserve Newtonian work from the accepted bundle:
                    // R = E_accepted / gamma, where the expected accepted
                    // energy is p * E_comoving. The remaining
                    // gas energy is exactly u_frame.delta_P. At the
                    // converged material midpoint this is finite recoil
                    // work, leaving the thermal reservoir unchanged.
                    Energy acceptedComoving = comovingEnergy * probability;
                    Energy reflectedComoving = comovingEnergy - acceptedComoving;
                    if (config_.subcellInterface && reflectedComoving > Energy{} &&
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
                    } else if (config_.subcellInterface && probability > 0.0 && probability < 1.0 &&
                        packet.energy < config_.interfaceTailFraction * packets[n].energy &&
                        comovingEnergy < config_.interfaceTailFraction * packets[n].energy *
                                radiation_frame::doppler(packets[n].direction,
                                    frameVelocity_[target], config_.lightSpeed)) {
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
                        radiation_frame::lorentzFactor(frameVelocity_[target], config_.lightSpeed);
                    tally.incoming[target] += converted;
                    tally.incomingMoment[target] += converted * (packet.remaining / dt);
                    tally.converted += converted;
                    // Remove the complete incoming photon momentum, then
                    // return the reflected momentum. The diffusion reservoir
                    // receives the accepted energy after work reservation.
                    tally.deposit(target, packet.energy, packet.direction, config_.lightSpeed);
                    tally.materialEnergy[target] -= converted;
                    if (config_.subcellInterface && reflectedComoving == Energy{}) {
                        // A fully converted bundle has no outgoing photon
                        // to sample or position in a streaming fragment.
                        packet.energy = Energy{};
                    } else {
                        Vec3 const reflectedDirection = config_.subcellInterface ?
                            sampleInterfaceDirection(frameVelocity_[target], config_.lightSpeed,
                                interfaceNormal, packet.randomState) :
                            sampleInterfaceDirection(frameVelocity_[target], config_.lightSpeed,
                                axis, -side, packet.randomState);
                        auto const reflected = radiation_frame::toLab(reflectedComoving,
                            reflectedDirection, frameVelocity_[target], config_.lightSpeed);
                        packet.energy = reflected.energy;
                        packet.direction = reflected.direction;
                        tally.deposit(target, -packet.energy, packet.direction, config_.lightSpeed);
                        if (config_.subcellInterface) {
                            placeStreaming(packet, grid);
                        } else {
                            placeInside(packet, grid);
                        }
                    }
                } else {
                    ++history.cellCrossings;
                    history.lastEvent = "cell crossing";
                    packet.cell = static_cast<size_t>(next);
                    auto const nextIjk = grid.coordinates(packet.cell);
                    if (nextIjk[axis] != ijk[axis] + side) {
                        ++history.periodicWraps;
                        history.lastEvent = "periodic cell crossing";
                        packet.position[axis] =
                            grid.lower[axis] + (side > 0 ? Length{} : config_.length);
                    }
                    if (config_.subcellInterface) {
                        placeStreaming(packet, grid);
                    } else {
                        placeInside(packet, grid);
                    }
                }
            } else if (collision < censusDistance) {
                ++history.scatterings;
                history.lastEvent = "scattering";
                Energy const comovingEnergy = packet.energy * doppler;
                tally.deposit(cell, packet.energy, packet.direction, config_.lightSpeed);
                auto const scattered = radiation_frame::toLab(comovingEnergy,
                    isotropic(packet.randomState), frameVelocity_[cell], config_.lightSpeed);
                packet.energy = scattered.energy;
                packet.direction = scattered.direction;
                tally.deposit(cell, -packet.energy, packet.direction, config_.lightSpeed);
            } else {
                ++history.censusStops;
                history.lastEvent = "end of substep";
                packet.remaining = Time{};
                if (config_.subcellInterface) {
                    placeStreaming(packet, grid);
                } else {
                    placeInside(packet, grid);
                }
            }
            history.lastRemainingAfter = packet.remaining;
        }

        if (packet.energy > Energy{}) {
            packets[survivors++] = packet;
        }
    }
    packets.resize(survivors);
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        exchange(grid, config_, cell, frameVelocity_[cell], tally.materialEnergy[cell],
            tally.materialMomentum[cell], diagnostics);
        double const fraction = config_.subcellInterface ? diffusionFraction(grid, cell) : 1.0;
        if (fraction > 0.0) {
            incoming[cell] += tally.incoming[cell] / (fraction * grid.volume);
            incomingMoment[cell] += tally.incomingMoment[cell] / (fraction * grid.volume);
        }
    }
    diagnostics.escapedRadiation += tally.escaped;
    diagnostics.mcToDiffusion += tally.converted;
    diagnostics.crossings += tally.crossings;
    diagnostics.interfaceUnderflowTerminations += tally.interfaceUnderflowTerminations;
    diagnostics.interfaceAnalogTailEncounters += tally.interfaceAnalogTailEncounters;
    diagnostics.interfaceAnalogTailConversions += tally.interfaceAnalogTailConversions;
}

namespace {
    void solveDiffusion(Config const& config, Time dt, Diagnostics& diagnostics,
        std::vector<double> const& diagonal, std::vector<EnergyDensity> const& rhs,
        std::vector<EnergyDensity>& x, auto const& apply) {
        size_t const count = rhs.size();
        auto dot = [count](auto const& a, auto const& b) {
            return simdDot(a.data(), b.data(), 0, count);
        };
        EnergyDensity const sourceNorm =
            std::max(sqrt(dot(rhs, rhs)), units::make<EnergyDensity>(1e-99));
        EnergyDensity const target = config.linearTolerance * sourceNorm;
        std::vector<EnergyDensity> residual(count), z(count), direction(count), product(count);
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
            z[cell] = residual[cell] / diagonal[cell];
        }
        direction = z;
        auto rz = dot(residual, z);
        EnergyDensity const initialResidualNorm = sqrt(dot(residual, residual));
        int iteration = 0;
        while (iteration < config.linearIterations) {
            if (sqrt(dot(residual, residual)) <= target) {
                // Recursive CG residuals can drift through cancellation. Verify
                // against the actual matrix and restart the correction if needed,
                // keeping all corrections within the configured iteration budget.
                apply(x, product);
#pragma omp simd
                for (size_t cell = 0; cell < count; ++cell) {
                    residual[cell] = rhs[cell] - product[cell];
                }
                if (sqrt(dot(residual, residual)) <= target) {
                    break;
                }
#pragma omp simd
                for (size_t cell = 0; cell < count; ++cell) {
                    z[cell] = residual[cell] / diagonal[cell];
                }
                direction = z;
                rz = dot(residual, z);
            }
            apply(direction, product);
            auto const denominator = dot(direction, product);
            if (!(denominator > decltype(denominator){})) {
                throw std::runtime_error("diffusion linear solve lost positive definiteness");
            }
            double const alpha = rz / denominator;
#pragma omp simd
            for (size_t cell = 0; cell < count; ++cell) {
                x[cell] += alpha * direction[cell];
                residual[cell] -= alpha * product[cell];
                z[cell] = residual[cell] / diagonal[cell];
            }
            auto const nextRz = dot(residual, z);
            double const beta = nextRz / rz;
#pragma omp simd
            for (size_t cell = 0; cell < count; ++cell) {
                direction[cell] = z[cell] + beta * direction[cell];
            }
            rz = nextRz;
            ++iteration;
        }
        EnergyDensity const recursiveResidualNorm = sqrt(dot(residual, residual));
        apply(x, product);
        for (size_t cell = 0; cell < count; ++cell) {
            residual[cell] = rhs[cell] - product[cell];
            if (x[cell] < EnergyDensity{} || !units::isfinite(x[cell])) {
                throw RetryRadiationStep("negative/nonfinite diffusion stage energy");
            }
        }
        EnergyDensity const residualNorm = sqrt(dot(residual, residual));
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
                   << " erg/cm^3, diagonal range=[" << *minimumDiagonal << ',' << *maximumDiagonal
                   << ']';
            throw RetryRadiationStep(detail.str());
        }
        diagnostics.linearIterations += iteration;
        diagnostics.linearResidual = residualNorm / sourceNorm;
    }
}    // namespace

void Radiation::diffuseSubcell(Grid& grid, Time dt, std::vector<double> const& fleck,
    std::vector<EnergyDensity> const& emission, std::vector<EnergyDensity> const& incomingMoment,
    Diagnostics& diagnostics, double implicitness) {
    diagnostics.linearIterations = 0;
    diagnostics.linearResidual = 0.0;
    size_t const count = grid.size();
    // y_i=sqrt(f_i) E_i converts the conservative finite-volume matrix to
    // Euclidean SPD form. K_ij is one paired face conductance divided by the
    // common Cartesian volume, so K_ij=K_ji even for unequal fragment volumes.
    std::vector<double> rootFraction(count), diagonal(count, 1.0);
    std::vector<std::vector<std::pair<size_t, double>>> coupling(count);
    std::vector<EnergyDensity> rhs(count), x(count);
    for (size_t cell = 0; cell < count; ++cell) {
        double const fraction = diffusionFraction(grid, cell);
        rootFraction[cell] = std::sqrt(fraction);
        if (!(fraction > 0.0)) {
            continue;
        }
        if (!(sigmaTotal(grid, config_, cell) > Extinction{})) {
            throw std::runtime_error("cut-cell diffusion requires positive extinction");
        }
        rhs[cell] = rootFraction[cell] *
            (grid.radiation[cell] + implicitness * emission[cell] + incomingMoment[cell]);
        diagonal[cell] += implicitness * dt * config_.lightSpeed * fleck[cell] *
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
                double const conductance = implicitness * dt * config_.lightSpeed * face.area /
                    (3.0 * resistance * grid.volume);
                diagonal[cell] += conductance / fraction;
                coupling[cell].emplace_back(adjacent,
                    conductance / std::sqrt(fraction * diffusionFraction(grid, adjacent)));
            } else if (face.other >= 0 || config_.boundary == Boundary::outflow) {
                auto const coefficients =
                    moving_interface::coefficients(frameVelocity_[cell], config_.lightSpeed,
                        face.opticalDepth / face.distance, 2.0 * face.distance, face.normal);
                if (face.other >= 0 &&
                    !(coefficients.acceptance >= 0.0 && coefficients.acceptance <= 1.0)) {
                    throw RetryRadiationStep("iterated cut-cell leakage is not admissible");
                }
                diagonal[cell] +=
                    implicitness * dt * coefficients.leakage * face.area / (fraction * grid.volume);
            }
        }
    }
    auto apply = [&](std::vector<EnergyDensity> const& input, std::vector<EnergyDensity>& output) {
        for (size_t cell = 0; cell < count; ++cell) {
            EnergyDensity value = diagonal[cell] * input[cell];
            for (auto const& [adjacent, coefficient] : coupling[cell]) {
                value -= coefficient * input[adjacent];
            }
            output[cell] = value;
        }
    };
    solveDiffusion(config_, dt, diagnostics, diagonal, rhs, x, apply);
    for (size_t cell = 0; cell < count; ++cell) {
        double const fraction = diffusionFraction(grid, cell);
        if (!(fraction > 0.0)) {
            continue;
        }
        grid.radiation[cell] = x[cell] / rootFraction[cell];
        EnergyDensity const absorbed = dt * config_.lightSpeed * fleck[cell] *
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
            Energy const energy = dt * face.area * coefficients.leakage * grid.radiation[cell];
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
                if (face.axis >= 0) {
                    auto const owner = grid.coordinates(cell);
                    auto const target = grid.coordinates(packet.cell);
                    if (target[face.axis] != owner[face.axis] + face.side) {
                        packet.position[face.axis] =
                            grid.lower[face.axis] + (face.side > 0 ? Length{} : config_.length);
                    }
                }
                placeStreaming(packet, grid);
                auto const emitted = radiation_frame::toLab(packet.energy *
                        radiation_frame::lorentzFactor(frameVelocity_[cell], config_.lightSpeed),
                    sampleInterfaceDirection(
                        frameVelocity_[cell], config_.lightSpeed, face.normal, packet.randomState),
                    frameVelocity_[cell], config_.lightSpeed);
                exchange(grid, config_, cell, frameVelocity_[cell], packet.energy - emitted.energy,
                    photonMomentum(-emitted.energy, emitted.direction, config_.lightSpeed),
                    diagnostics);
                packet.energy = emitted.energy;
                packet.direction = emitted.direction;
                packet.remaining = dt * uniform(packet.randomState);
                packets_.push_back(packet);
            }
        }
    }
}

void Radiation::diffuse(Grid& grid, Time dt, std::vector<double> const& fleck,
    std::vector<EnergyDensity> const& emission, std::vector<EnergyDensity> const& incomingMoment,
    Diagnostics& diagnostics, double implicitness) {
    if (config_.subcellInterface) {
        diffuseSubcell(grid, dt, fleck, emission, incomingMoment, diagnostics, implicitness);
        return;
    }
    diagnostics.linearIterations = 0;
    diagnostics.linearResidual = 0.0;
    size_t const count = grid.size();
    std::vector<double> diagonal(count);
    std::vector<EnergyDensity> rhs(count), x(count);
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
            throw std::runtime_error("pure diffusion requires positive extinction in every cell");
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
                    Extinction const faceSigma = 0.5 *
                        (halfCellSigma(grid, config_, cell, axis, side) +
                            halfCellSigma(grid, config_, adjacent, axis, -side));
                    // Integrate the two P1 half-cell optical resistances.
                    // Constant coefficients recover the usual harmonic face D.
                    double const value = implicitness * dt * config_.lightSpeed /
                        (3.0 * faceSigma * grid.h[axis] * grid.h[axis]);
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
    auto apply = [&](std::vector<EnergyDensity> const& input, std::vector<EnergyDensity>& output) {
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
    for (size_t cell = 0; cell < count; ++cell) {
        if (!grid.diffusion[cell]) {
            continue;
        }
        grid.radiation[cell] = x[cell];
        EnergyDensity const absorbed = dt * config_.lightSpeed * fleck[cell] *
            grid.gas[cell].density * grid.kappaAbsorption[cell] * x[cell];
        exchange(grid, config_, cell, frameVelocity_[cell], absorbed * grid.volume,
            MomentumVector{}, diagnostics);
        for (int axis = 0; axis < 3; ++axis) {
            for (int side : {-1, 1}) {
                int const other = grid.neighbor(cell, axis, side, config_.boundary);
                if (other >= 0 && grid.diffusion[static_cast<size_t>(other)]) {
                    continue;
                }
                if (other < 0 && config_.boundary != Boundary::outflow) {
                    continue;
                }
                Energy const energy = dt * grid.volume / grid.h[axis] *
                    moving_interface::coefficients(frameVelocity_[cell], config_.lightSpeed,
                        halfCellSigma(grid, config_, cell, axis, side), grid.h[axis], axis, side)
                        .leakage *
                    x[cell];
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
                checkBatch(packets_);
                diagnostics.diffusionToMc += energy;
                auto const ijk = grid.coordinates(cell);
                Energy remainingEnergy = energy;
                for (size_t n = 0; n < config_.packetsPerCell; ++n) {
                    Packet packet;
                    packet.randomState = mix(config_.seed ^ mix(cell + 0x123456789ULL) ^
                        mix(n + 0x987654321ULL) ^ mix(7 * step_ + 3 + 0xabcdefULL) ^
                        mix(static_cast<uint64_t>(axis * 2 + (side > 0)) + 123));
                    packet.cell = static_cast<size_t>(other);
                    packet.energy = n + 1 == config_.packetsPerCell ?
                        remainingEnergy :
                        energy / static_cast<double>(config_.packetsPerCell);
                    remainingEnergy -= packet.energy;
                    for (int d = 0; d < 3; ++d) {
                        packet.position[d] =
                            grid.lower[d] + (ijk[d] + uniform(packet.randomState)) * grid.h[d];
                    }
                    packet.position[axis] = grid.lower[axis] +
                        static_cast<double>(ijk[axis] + (side > 0 ? 1 : 0)) * grid.h[axis];
                    auto const target = grid.coordinates(packet.cell);
                    if (target[axis] != ijk[axis] + side) {
                        packet.position[axis] =
                            grid.lower[axis] + (side > 0 ? Length{} : config_.length);
                    }
                    placeInside(packet, grid);
                    // Inverse of the incoming work reservation: the boosted
                    // photon must obey L - u_frame.P = reservoir energy.
                    auto const emitted = radiation_frame::toLab(packet.energy *
                            radiation_frame::lorentzFactor(
                                frameVelocity_[cell], config_.lightSpeed),
                        sampleInterfaceDirection(frameVelocity_[cell], config_.lightSpeed, axis,
                            side, packet.randomState),
                        frameVelocity_[cell], config_.lightSpeed);
                    exchange(grid, config_, cell, frameVelocity_[cell],
                        packet.energy - emitted.energy,
                        photonMomentum(-emitted.energy, emitted.direction, config_.lightSpeed),
                        diagnostics);
                    packet.energy = emitted.energy;
                    packet.direction = emitted.direction;
                    packet.remaining = dt * uniform(packet.randomState);
                    packets_.push_back(packet);
                }
            }
        }
    }
}

void Radiation::attemptStep(Grid& grid, Time dt, Diagnostics& diagnostics, double implicitness) {
    updateMaterialOpacity(grid, config_);
    ++step_;
    frameVelocity_.resize(grid.size());
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        frameVelocity_[cell] = radiation_frame::velocity(grid.gas[cell]);
        radiation_frame::lorentzFactor(frameVelocity_[cell], config_.lightSpeed);
    }
    classify(grid, &diagnostics);
    for (Packet& packet : packets_) {
        packet.remaining = dt;
    }
    Grid const& initial = grid;
    auto const initialPackets = std::move(packets_);
    std::vector<double> fleck(grid.size());
    std::vector<EnergyDensity> emission(grid.size()), thermalEmission(grid.size());
    Energy const sourceEnergy =
        config_.problem == "sphere" ? config_.sphereLuminosity * dt : Energy{};
    auto sourceGas = grid.gas;
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        Temperature const temp = temperature(grid.gas[cell], config_.cv);
        Extinction const sigmaA = grid.gas[cell].density * grid.kappaAbsorption[cell];
        double const beta = 4.0 * config_.radiationConstant * temp * temp * temp /
            (grid.gas[cell].density * config_.cv);
        // Centered Fleck linearization normally retains second order. A
        // rejected stiff centered endpoint is retried with alpha=1, together
        // with backward Euler diffusion, to damp unresolved thermal relaxation.
        fleck[cell] = 1.0 / (1.0 + implicitness * beta * config_.lightSpeed * sigmaA * dt);
        emission[cell] = dt * config_.lightSpeed * sigmaA * fleck[cell] *
            config_.radiationConstant * boost::units::pow<4>(temp);
        thermalEmission[cell] = emission[cell];
        if (emission[cell] > EnergyDensity{} || grid.gas[cell].thermalEnergy != EnergyDensity{}) {
            sourceGas[cell].thermalEnergy = internalEnergy(grid.gas[cell]) - emission[cell];
        }
        sourceGas[cell].energy -= emission[cell];
        // External radiation is not drawn from the gas thermal reservoir.
        // It enters the diffusion right-hand side or time-sampled IMC volume sources.
        if (sourceEnergy > Energy{}) {
            emission[cell] += sourceEnergy * sourceWeights_[cell] / grid.volume;
        }
    }
    bool const hasDiffusion = std::any_of(
        grid.diffusion.begin(), grid.diffusion.end(), [](auto value) { return value != 0; });
    std::vector<EnergyDensity> moment(grid.size()), incoming(grid.size()), nextMoment(grid.size());
    std::vector<VelocityVector> previousFrameCorrection(config_.hydro ? grid.size() : 0);
    // Only gas and the intrinsic radiation field change within a failed
    // replay. All opacity, geometry and census storage can be reused.
    Grid trial = initial;
    int linearWork = 0;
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
                        streamingFraction * emission[cell] * trial.volume, dt, true, 7 * step_ + 2);
                } else {
                    populateCell(packets_, trial, cell, emission[cell] * trial.volume, dt, true,
                        7 * step_ + 2);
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
                Energy const totalComoving = streamingFraction * emission[cell] * trial.volume;
                Energy const thermalComoving =
                    streamingFraction * thermalEmission[cell] * trial.volume;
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
            if (trial.diffusion[cell] && sourceEnergy > Energy{}) {
                // The deterministic reservoir uses E0 at diffusion order.
                double const fraction =
                    config_.subcellInterface ? diffusionFraction(trial, cell) : 1.0;
                pass.injectedRadiation += fraction * sourceEnergy * sourceWeights_[cell];
            }
        }
        if (hasDiffusion) {
            diffuse(trial, dt, fleck, emission, moment, pass, implicitness);
        }
        linearWork += pass.linearIterations;
        std::fill(incoming.begin(), incoming.end(), EnergyDensity{});
        std::fill(nextMoment.begin(), nextMoment.end(), EnergyDensity{});
        transport(trial, packets_, dt, fleck, incoming, nextMoment, pass);
        // Backward Euler treats all accepted energy as an endpoint source.
        // Centered steps retain the actual arrival-time moment instead.
        if (implicitness == 1.0) {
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
        bool frameConverged = true;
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
                if (initial.diffusion[cell] && config_.subcellInterface) {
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
                } else if (initial.diffusion[cell]) {
                    for (int axis = 0; axis < 3; ++axis) {
                        for (int side : {-1, 1}) {
                            int const other = initial.neighbor(cell, axis, side, config_.boundary);
                            if (other < 0 || initial.diffusion[static_cast<size_t>(other)]) {
                                continue;
                            }
                            auto const face =
                                moving_interface::coefficients(nextFrame[cell], config_.lightSpeed,
                                    halfCellSigma(initial, config_, cell, axis, side),
                                    initial.h[axis], axis, side);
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
        bool const momentConverged = !hasDiffusion ||
            sqrt(change2) <= config_.couplingTolerance *
                    std::max(sqrt(scale2), units::make<EnergyDensity>(1e-99));
        if (momentConverged && frameConverged) {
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
                        double const effectiveAbsorption = dt * config_.lightSpeed * fleck[cell] *
                            initial.gas[cell].density * initial.kappaAbsorption[cell];
                        if (implicitness == 0.5 && effectiveAbsorption > 2.0 &&
                            units::isfinite(trial.radiation[cell])) {
                            throw StiffRadiationStep(detail.str());
                        }
                        throw RetryRadiationStep(detail.str());
                    }
                }
                if (initial.gas[cell].thermalEnergy != EnergyDensity{} &&
                    (!(trial.gas[cell].thermalEnergy > EnergyDensity{}) ||
                        !units::isfinite(trial.gas[cell].thermalEnergy))) {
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
                }
                if (!(temperature(trial.gas[cell], config_.cv) > Temperature{}) ||
                    !units::isfinite(temperature(trial.gas[cell], config_.cv))) {
                    throw RetryRadiationStep("nonphysical centered material endpoint");
                }
            }
            updateCensus(trial);
            try {
                updateMaterialOpacity(trial, config_);
            } catch (std::runtime_error const& error) {
                throw RetryRadiationStep(std::string("material opacity endpoint: ") + error.what());
            }
            validateState(trial, config_);
            faces_.clear();
            grid = std::move(trial);
            diagnostics.escapedRadiation += pass.escapedRadiation;
            diagnostics.externalWork += pass.externalWork;
            diagnostics.mcToDiffusion += pass.mcToDiffusion;
            diagnostics.diffusionToMc += pass.diffusionToMc;
            diagnostics.crossings += pass.crossings;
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
    throw RetryRadiationStep("MC-diffusion source iteration failed to converge");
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
            try {
                try {
                    attemptStep(grid, duration, diagnostics, 0.5);
                } catch (StiffRadiationStep const&) {
                    // An unresolved stiff relaxation can reverse under centering.
                    restore();
                    attemptStep(grid, duration, diagnostics, 1.0);
                }
                return;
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
