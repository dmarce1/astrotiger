#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <vector>

#include "radiation_detail.hpp"

namespace mcfld {

// A smaller timestep cannot fix an inadmissible angular distribution.
struct KineticFace {
    size_t cell;
};

// Currents are integrated over one aperture and one flight interval, in
// reservoir energy units. Keep only apertures actually struck on a replay.
// Each Cartesian subface is uniquely identified by the two leaves and the
// diffusion side (periodic neighbors can repeat). Cuts use their polygon index.
struct P1Currents {
    using Key = std::uint64_t;
    static Key cut(size_t cell, size_t polygon) {
        return (Key(cell) << 32) | Key(polygon);
    }
    static Key face(size_t cell, int axis, int side, size_t other) {
        return cut(cell, 6 * other + 2 * axis + (side > 0));
    }

    struct Record {
        Energy previous{}, next{}, response{};
        Energy previousMoment{}, nextMoment{};
    };
    std::unordered_map<Key, Record> entries;
    bool backward = false;

    // Use the signed correction once in the aggregate outgoing current.
    // It is never interpreted as a packet weight or conversion probability.
    Energy outgoing(Key key, Energy leakage, double p, Energy& incident, double& arrival) {
        auto const found = entries.find(key);
        if (found == entries.end()) return leakage;
        auto& state = found->second;
        incident = state.previous;
        if (incident > Energy{}) arrival = state.previousMoment / incident;
        state.response = (1.0 - p) * incident;
        Energy const total = leakage + state.response;
        if (!(total >= Energy{}) || !units::isfinite(total) ||
            (total == Energy{} && incident > Energy{}))
            throw KineticFace{size_t(key >> 32)};
        return total;
    }

    bool finish(Grid const& grid, std::vector<EnergyDensity>& incoming, double tolerance) {
        bool converged = true;
        for (auto& [key, state] : entries) {
            size_t const cell = key >> 32;
            Volume const volume = grid.cellVolume(cell) * diffusionFraction(grid, cell);
            // The stage already used p times the arrival moment. At the
            // endpoint charge exactly the outgoing energy actually sampled,
            // even when this replay stopped at a finite tolerance.
            incoming[cell] -= state.response / volume;
            auto const scale = std::max(state.previous, state.next);
            if (abs(state.next - state.previous) > tolerance * scale ||
                abs(state.nextMoment - state.previousMoment) > tolerance * scale)
                converged = false;
            state.previousMoment = state.nextMoment;
            state.nextMoment = Energy{};
            state.previous = state.next;
            state.next = Energy{};
            state.response = Energy{};
        }
        return converged;
    }
};

// Face-normal P1 in the comoving frame. The fixed lab face is crossed for
// mu > -r, where mu is relative to its boosted normal and r = b/sqrt(1+b^2).
// Divide each half current by its isotropic angular factor before fitting
// I(mu) = A + B mu. At rest A is proportional to 2(J+ + J-), B to 3(J+ - J-).
struct P1Emission {
    double slope = 0.0;
    double uniformFraction = 1., arrival = 0.;

    P1Emission() = default;
    P1Emission(size_t cell, Energy outward, Energy inward, Energy leakage, double time,
        VelocityVector const& velocity, Velocity c, Vec3 const& normal) {
        uniformFraction = leakage / outward;
        arrival = time;
        if (uniformFraction > 1.) {
            // A negative response cannot be sampled as a separate source.
            // Use the widest uniform interval about the aggregate mean.
            // Equal, steady half currents retain uniform emission times.
            arrival = .5 + (1. - uniformFraction) * (time - .5);
            if (!(arrival >= 0. && arrival <= 1.)) throw KineticFace{cell};
            uniformFraction = -1.;
        }
        double const b = radiation_frame::lorentzFactor(velocity, c) *
            radiation_frame::dot(velocity, normal) / c;
        double const r = b / std::sqrt(1.0 + b * b);
        double const scale = std::max(outward, inward).value();
        if (scale == 0.) return;
        double const x = (outward.value() / scale) / ((1. + r) * (1. + r));
        double const y = (inward.value() / scale) / ((1. - r) * (1. - r));
        double const low = 2. * ((1. - r) * x + (1. + r) * y);
        double const high = (5. + r) * x - (1. + r) * y;
        if (!(high >= 0.)) throw KineticFace{cell};
        slope = 2. * (high - low) / (low + 2. * high);
    }

    // Uniform diffusion leakage plus an atom at the measured mean time
    // of the incident energy. This preserves the first time moment in
    // expectation without storing individual crossings or extra RNG draws.
    double remaining(double u) const {
        if (uniformFraction == 1.) return u;
        if (uniformFraction < 0.)
            return arrival + (2. * u - 1.) * std::min(arrival, 1. - arrival);
        if (u < uniformFraction * arrival) return u / uniformFraction;
        if (1. - u < uniformFraction * (1. - arrival)) return 1. - (1. - u) / uniformFraction;
        return arrival;
    }

    // Invert the crossing CDF z^2 [1 + slope (z-1)] in z=(mu+r)/(1+r).
    // The isotropic sampler takes the square of z. Fixed random draws and a
    // continuous inverse keep neighboring midpoint replays correlated.
    double radial(double u) const {
        if (slope == 0.) return u;
        double lo = 0., hi = 1., z = std::sqrt(u);
        for (int i = 0; i < 60; ++i) {
            double const f = z * z * (1. + slope * (z - 1.)) - u;
            if (f == 0.) break;
            if (f < 0.) lo = z;
            else hi = z;
            double const derivative = z * (2. + slope * (3. * z - 2.));
            double const next = z - f / derivative;
            if (next == z) break;
            z = next > lo && next < hi ? next : .5 * (lo + hi);
        }
        return z * z;
    }

    Vec3 sample(VelocityVector const& velocity, Velocity c, Vec3 const& normal,
        uint64_t& state) const {
        double const azimuth = radiation_detail::uniform(state);
        double const u = radiation_detail::uniform(state);
        // Both emitters checked the face once, via coefficients or axisNormal.
#ifndef NDEBUG
        moving_interface::validateNormal(normal);
#endif
        return moving_interface::detail::direction(velocity, c, normal, radial(u), azimuth);
    }
};

}    // namespace mcfld
