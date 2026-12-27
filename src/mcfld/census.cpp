#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

#ifdef ASTROTIGER_MCFLD_CUDA
#include "mcfld/cuda_transport.hpp"
#endif
#include "radiation_detail.hpp"

namespace mcfld {
using namespace radiation_detail;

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
            packet.position[axis] = grid.lower[axis] +
                (ijk[axis] + uniform(packet.randomState)) * grid.spacing(cell)[axis];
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
                    sigmaTotal(grid, config_, cell) * (grid.mesh ? grid.spacing(cell)[0] : h) >=
                        config_.diffusionThreshold));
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
                (2.0 * grid.gas[cell].density * grid.cellVolume(cell));
        }
        projectedRadiation[cell] -= projectedEnergy[cell];
    }
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        if (previous[cell] || !grid.diffusion[cell]) {
            continue;
        }
        if (!(projectedRadiation[cell] >= Energy{}) || !units::isfinite(projectedRadiation[cell]) ||
            !admissibleProjection(grid.gas[cell], config_, frameVelocity_[cell],
                projectedEnergy[cell], projectedMomentum[cell], grid.cellVolume(cell))) {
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
                    if (!bordersTransport(grid, cell, axis, side)) {
                        continue;
                    }
                    auto const face = moving_interface::coefficients(frameVelocity_[cell],
                        config_.lightSpeed, halfCellSigma(grid, config_, cell, axis, side),
                        grid.spacing(cell)[axis], axis, side);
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
            grid.radiation[cell] = projectedRadiation[cell] / grid.cellVolume(cell);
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
        Energy const energy = grid.radiation[cell] * grid.cellVolume(cell);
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
                    energy - labEnergy, momentum, grid.cellVolume(cell))) {
                // A sampled census can carry a finite net momentum. If its
                // unmodified recoil exhausts the thermal reservoir, determine
                // its amplitude from conserved energy and momentum while
                // preserving the original material internal energy:
                // E0 = s (L - u.P) + s^2 |P|^2/(2 M).
                Mass const mass = grid.gas[cell].density * grid.cellVolume(cell);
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
                        energy - labEnergy, momentum, grid.cellVolume(cell))) {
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
        bool(grid.mesh) != (config_.amrLevels > 0) ||
        (grid.mesh && grid.boundary != config_.boundary) ||
        grid.size() !=
            (grid.mesh ? grid.mesh->leaves.size() :
                         static_cast<size_t>(config_.nx) * config_.ny * config_.nz) ||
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

void Radiation::updateSource(Grid const& grid) {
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
                sourceWeights_[cell] = std::exp(-(squared - nearestSquared) / widthSquared) *
                    (grid.cellVolume(cell) / grid.volume);
                sum += sourceWeights_[cell];
            }
        }
        for (double& weight : sourceWeights_) {
            weight /= sum;
        }
    }
}

void Radiation::initialize(Grid& grid, Diagnostics* diagnostics) {
    checkGrid(grid);
#ifdef ASTROTIGER_MCFLD_CUDA
    if (config_.cuda && !cudaTransportAvailable()) {
        throw std::runtime_error("MCFLD CUDA backend requested but no usable device is available");
    }
#endif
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
    updateSource(grid);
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
                sigmaTotal(grid, config_, cell) * (grid.mesh ? grid.spacing(cell)[0] : h) >=
                    config_.diffusionThreshold) {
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
        auto const density = packet.energy / grid.cellVolume(cell);
        streaming[cell] += (factor * factor) * density;
        grid.radiationLab[cell] += density;
    }
}

}    // namespace mcfld
