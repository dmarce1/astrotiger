#pragma once

#include <limits>
#include <numbers>
#include <stdexcept>

#include "mcfld/core.hpp"
#include "mcfld/moving_interface.hpp"
#include "mcfld/opacity_transport.hpp"

namespace mcfld {

// A composite tick is one flight interval. Each thick-cell source and each
// diffusion face integrates its own dyadic time span when that span ends.
// A face uses a single coefficient on both sides, even on a partial tick.
struct RadiationClock {
    int tick;
    int depth;

    Time interval(Time flight, int level) const {
        int const stride = 1 << (depth - level);
        return tick % stride == 0 ? flight * double(stride) : Time{};
    }

    Time material(Grid const& grid, size_t i, Time flight) const {
        // The streaming and diffusion fragments share one material
        // reservoir. Its sources synchronize on the packet flight clock.
        if (!grid.diffusionRegion.empty() && grid.diffusionRegion[i].cut)
            return flight;
        return depth && grid.diffusion[i] ? interval(flight, grid.level(i)) : flight;
    }

    Time connection(Grid const& grid, size_t i, size_t j, Time flight) const {
        if (!grid.diffusionRegion.empty() &&
            (grid.diffusionRegion[i].cut || grid.diffusionRegion[j].cut))
            return flight;
        return depth ? interval(flight, std::max(grid.level(i), grid.level(j))) : flight;
    }
};

}    // namespace mcfld

namespace mcfld::radiation_detail {

class RetryRadiationStep : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

class StiffRadiationStep : public RetryRadiationStep {
public:
    using RetryRadiationStep::RetryRadiationStep;
};

inline uint64_t mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline double uniform(uint64_t& state) {
    state += 0x9e3779b97f4a7c15ULL;
    // Open interval, including neither zero nor one.
    return (static_cast<double>(mix(state) >> 12) + 0.5) * 0x1.0p-52;
}

inline Vec3 isotropic(uint64_t& state) {
    double const mu = 2.0 * uniform(state) - 1.0;
    Angle const phi = units::make<Angle>(2.0 * std::numbers::pi) * uniform(state);
    double const sine = std::sqrt(std::max(0.0, 1.0 - mu * mu));
    return {mu, sine * units::cos(phi), sine * units::sin(phi)};
}

inline Vec3 sampleInterfaceDirection(
    VelocityVector const& velocity, Velocity lightSpeed, int axis, int side, uint64_t& state) {
    // Fix draw order across compilers; preserve the existing
    // GCC sequence (azimuth before radial) without argument-order dependence.
    double const azimuthSample = uniform(state);
    double const radialSample = uniform(state);
    return moving_interface::direction(
        velocity, lightSpeed, axis, side, radialSample, azimuthSample);
}

inline ExtinctionPolynomial absorptionPolynomial(
    Grid const& grid, Config const& config, size_t cell) {
    if (usesMaterialOpacity(config)) {
        return grid.absorptionExtinction[cell];
    }
    return {grid.gas[cell].density * grid.kappaAbsorption[cell], {}};
}

inline ExtinctionPolynomial scatteringPolynomial(
    Grid const& grid, Config const& config, size_t cell) {
    if (usesMaterialOpacity(config)) {
        return grid.scatteringExtinction[cell];
    }
    return {grid.gas[cell].density * grid.kappaScattering[cell], {}};
}

inline Extinction sigmaTotal(Grid const& grid, Config const& config, size_t cell) {
    return absorptionPolynomial(grid, config, cell).mean +
        scatteringPolynomial(grid, config, cell).mean;
}

// Mean extinction on the half-cell center-to-face segment. For P1 this is the
// exact normal optical resistance, unlike a point value that can vanish at a face.
inline Extinction halfCellSigma(
    Grid const& grid, Config const& config, size_t cell, int axis, int side) {
    auto const absorption = absorptionPolynomial(grid, config, cell);
    auto const scattering = scatteringPolynomial(grid, config, cell);
    return absorption.mean + scattering.mean +
        (0.25 * side) * (absorption.slope[axis] + scattering.slope[axis]);
}

// Update the auxiliary thermal reservoir with the finite Newtonian recoil.
// The total-energy ledger remains independent of the entropy/thermal tracer.
inline void applyExchange(Conserved& gas, Config const& config, VelocityVector const& velocity,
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
        EnergyDensity const heating = (energy - radiation_frame::dot(velocity, momentum)) / volume;
        gas.energy += heating;
        if (heating != EnergyDensity{} || gas.thermalEnergy != EnergyDensity{}) {
            gas.thermalEnergy = thermal + heating;
        }
    }
}

// Prescribed-velocity calculations record mechanical work separately.
inline void exchange(Grid& grid, Config const& config, size_t cell, VelocityVector const& velocity,
    Energy energy, MomentumVector const& momentum, Diagnostics& diagnostics) {
    applyExchange(grid.gas[cell], config, velocity, energy, momentum, grid.cellVolume(cell));
    if (!config.hydro) {
        diagnostics.externalWork += radiation_frame::dot(velocity, momentum);
    }
}

inline MomentumVector photonMomentum(Energy energy, Vec3 const& direction, Velocity lightSpeed) {
    MomentumVector momentum{};
    for (int d = 0; d < 3; ++d) {
        momentum[d] = energy * direction[d] / lightSpeed;
    }
    return momentum;
}

inline bool admissibleProjection(Conserved const& gas, Config const& config,
    VelocityVector const& velocity, Energy energy, MomentumVector const& momentum, Volume volume) {
    Conserved projected = gas;
    applyExchange(projected, config, velocity, energy, momentum, volume);
    if (!units::isfinite(projected.density) || !units::isfinite(projected.energy) ||
        !units::isfinite(projected.thermalEnergy) || projected.thermalEnergy < EnergyDensity{}) {
        return false;
    }
#ifndef NDEBUG
    for (MomentumDensity value : projected.momentum) {
        if (!units::isfinite(value)) {
            return false;
        }
    }
#endif
    if (!(projected.density > Density{})) {
        return false;
    }
    // With finite positive density, a nonfinite momentum makes the sum of
    // squared velocities infinite or NaN. Neither can pass the strict bound.
    VelocityVector const projectedVelocity = radiation_frame::velocity(projected);
    auto const speedSquared = radiation_frame::dot(projectedVelocity, projectedVelocity);
#ifndef NDEBUG
    if (!units::isfinite(speedSquared)) {
        return false;
    }
#endif
    if (!(speedSquared < config.lightSpeed * config.lightSpeed)) {
        return false;
    }
    Temperature const temp = temperature(projected, config.cv);
    Pressure const p = pressure(projected, config.gamma);
    return units::isfinite(temp) && temp > Temperature{} && units::isfinite(p) && p > Pressure{};
}

inline void placeInside(Packet& packet, Grid const& grid) {
    auto const ijk = grid.coordinates(packet.cell);
    auto const width = grid.spacing(packet.cell);
    for (int axis = 0; axis < 3; ++axis) {
        Length const lo = grid.lower[axis] + static_cast<double>(ijk[axis]) * width[axis];
        Length const hi = grid.lower[axis] + static_cast<double>(ijk[axis] + 1) * width[axis];
        packet.position[axis] =
            std::clamp(packet.position[axis], units::nextafter(lo, hi), units::nextafter(hi, lo));
    }
}

inline Vec3 sampleInterfaceDirection(
    VelocityVector const& velocity, Velocity lightSpeed, Vec3 const& normal, uint64_t& state) {
    double const azimuthSample = uniform(state);
    double const radialSample = uniform(state);
    return moving_interface::direction(velocity, lightSpeed, normal, radialSample, azimuthSample);
}

// An embedded-face ray is placed on the MC side with representable coordinates.
// The displacement is purely roundoff-scale; finite transport still begins at
// the sampled face and retains the original remaining flight time.
inline void placeStreaming(Packet& packet, Grid const& grid) {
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
    auto const width = grid.spacing(packet.cell);
    Length arithmeticScale = *std::max_element(width.begin(), width.end()) + abs(plane.offset);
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
            Length const upper = lower[d] + width[d];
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
        throw RetryRadiationStep("could not place embedded-face packet in its streaming fragment");
    }
}

// A coarse face may look into a mixture of packet and diffusion leaves.
inline bool bordersTransport(Grid const& grid, size_t cell, int axis, int side) {
    auto streaming = [&](int other) { return other >= 0 && !grid.diffusion[other]; };
    if (!grid.mesh)
        return streaming(grid.neighbor(cell, axis, side, grid.boundary));
    auto const adjacent = grid.adjacent(cell, axis, side);
    return std::any_of(adjacent.begin(), adjacent.end(), streaming);
}

}    // namespace mcfld::radiation_detail
