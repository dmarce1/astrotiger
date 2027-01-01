#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

#ifdef OCTOII_MCFLD_CUDA
#include "mcfld/cuda_transport.hpp"
#endif
#include "radiation_detail.hpp"
#include "volume_sampler.hpp"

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
    cut_cell::VolumeSampler const sampler(region);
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
        packet.position = sampler.draw(samples);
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

void Radiation::classifySubcell(Grid& grid, Diagnostics* diagnostics, Grid const* oldMesh,
    std::span<size_t const> kinetic) {
    // Each remap reads only its own old reservoir. Save just the geometry.
    std::vector<DiffusionRegion> previous;
    if (!oldMesh) previous = grid.diffusionRegion;
#ifdef OCTOII_MCFLD_CUDA
    if (config_.cuda && grid.mesh)
        reconstructDiffusionRegionsCuda(grid, config_);
    else
#endif
    {
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            grid.diffusionRegion[cell] = reconstructDiffusionRegion(grid, config_, cell);
            grid.diffusion[cell] =
                static_cast<unsigned char>(grid.diffusionRegion[cell].fraction > 0.0);
        }
    }
    for (size_t cell : kinetic) {
        grid.diffusionRegion[cell] = DiffusionRegion{};
        grid.diffusionRegion[cell].centroid = grid.center(cell);
        grid.diffusion[cell] = 0;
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
                    (2.0 * grid.gas[cell].density * grid.cellVolume(cell));
            }
            converted[cell] -= work[cell];
            bool admissible = converted[cell] >= Energy{} && units::isfinite(converted[cell]) &&
                admissibleProjection(grid.gas[cell], config_, frameVelocity_[cell], work[cell],
                    momentum[cell], grid.cellVolume(cell));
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
                        (coefficients.acceptance >= 0.0 &&
                            (config_.p1Interface || coefficients.acceptance <= 1.0)));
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
    // Convert only the old diffusion fragment outside the new half-space.
    // When a family collapses the eight reservoirs can have distinct
    // intensities and planes. Integrate each before averaging anything.
    std::erase_if(packets_, [&](Packet const& packet) {
        return containsDiffusion(grid, packet.cell, packet.position);
    });
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        auto const& region = grid.diffusionRegion[cell];
        Volume const volume = grid.cellVolume(cell);
        size_t const first = packets_.size();
        Energy retained{}, energy{};
        auto project = [&](size_t src, unsigned piece) {
            auto const& source = oldMesh ? *oldMesh : grid;
            auto const& old = oldMesh ? source.diffusionRegion[src] : previous[src];
            if (old.fraction == 0. || source.radiation[src] == EnergyDensity{}) return;
            // A balanced remap only splits or joins one octet at a time.
            bool const refine = source.level(src) < grid.level(cell);
            Volume const base = refine ? volume : source.cellVolume(src);
            Volume occupied = old.fraction * base;
            bool const samePlane = old.cut && region.cut &&
                old.plane.normal == region.plane.normal && old.plane.offset == region.plane.offset;
            cut_cell::Polyhedron fragment;
            if ((refine && old.cut) || (region.fraction < 1. && !samePlane)) {
                fragment = refine ? cut_cell::box(cellLower(grid, cell), grid.spacing(cell)) :
                    cut_cell::box(cellLower(source, src), source.spacing(src));
                if (old.cut) {
                    fragment = cut_cell::clip(fragment, old.plane);
                    if (refine) occupied = cut_cell::volume(fragment);
                }
            }
            if (occupied == Volume{}) return;
            Volume overlap = occupied;
            if (region.fraction == 0.) {
                overlap = Volume{};
            } else if (region.cut && !samePlane) {
                overlap = cut_cell::volume(cut_cell::clip(fragment, region.plane));
                fragment = cut_cell::clip(fragment, region.plane.flipped());
            }
            Volume removed = occupied - overlap;
            Volume const tolerance = 256. * std::numeric_limits<double>::epsilon() * base;
            if (removed < -tolerance || !units::isfinite(removed))
                throw std::runtime_error("invalid cut-cell remap overlap");
            if (removed < Volume{} ||
                (removed <= tolerance && cut_cell::volume(fragment) == Volume{})) {
                removed = Volume{};
                overlap = occupied;
            }
            retained += source.radiation[src] * overlap;
            Energy const release = source.radiation[src] * removed;
            if (release > Energy{}) {
                // Distinct histories for each old sibling in one new leaf.
                uint64_t const salt = (7 * step_ + (oldMesh ? 4 : 1)) ^ (piece ? mix(piece) : 0);
                populateRegion(packets_, grid, cell, fragment, release, Time{}, false, salt);
                energy += release;
            }
        };
        if (!oldMesh) {
            project(cell, 0);
        } else {
            auto const& leaf = grid.mesh->leaves[cell];
            auto const src = oldMesh->mesh->locate(leaf.index, leaf.level);
            if (oldMesh->level(src) <= leaf.level) {
                project(src, 0);
            } else {
                for (unsigned octant = 0; octant < 8; ++octant) {
                    auto key = leaf.index;
                    for (int axis = 0; axis < 3; ++axis)
                        key[axis] = 2 * key[axis] + int((octant >> axis) & 1u);
                    project(oldMesh->mesh->locate(key, leaf.level + 1), octant + 1);
                }
            }
        }
        grid.radiation[cell] = region.fraction > 0. ?
            (retained + converted[cell]) / (region.fraction * volume) : EnergyDensity{};
        if (diagnostics && region.fraction > 0.) {
            exchange(grid, config_, cell, frameVelocity_[cell], work[cell], momentum[cell],
                *diagnostics);
        }
        if (!diagnostics || energy == Energy{}) continue;
        Energy labEnergy{};
        MomentumVector recoil{};
        for (size_t n = first; n < packets_.size(); ++n) {
            labEnergy += packets_[n].energy;
            for (int d = 0; d < 3; ++d) {
                recoil[d] -= packets_[n].energy * packets_[n].direction[d] / config_.lightSpeed;
            }
        }
        if (!admissibleProjection(grid.gas[cell], config_, frameVelocity_[cell], energy - labEnergy,
                recoil, grid.cellVolume(cell))) {
            Mass const mass = grid.gas[cell].density * grid.cellVolume(cell);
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
                    energy - labEnergy, recoil, grid.cellVolume(cell))) {
                throw std::runtime_error("cut-cell remap recoil exceeds material limits");
            }
            ++diagnostics->censusRecoilCorrections;
        }
        exchange(
            grid, config_, cell, frameVelocity_[cell], energy - labEnergy, recoil, *diagnostics);
    }
    updateCensus(grid);
}

void Radiation::classify(Grid& grid, Diagnostics* diagnostics, std::span<size_t const> kinetic) {
    if (diagnostics) diagnostics->interfaceFallbackCells += kinetic.size();
    if (config_.subcellInterface) {
        classifySubcell(grid, diagnostics, nullptr, kinetic);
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
    for (size_t cell : kinetic) grid.diffusion[cell] = 0;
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
    bool changed = !config_.p1Interface;
    while (changed) {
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
    }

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
#ifdef OCTOII_MCFLD_CUDA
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
