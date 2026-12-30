// Common periodic particle-mesh arithmetic for serial and patch-owned particles.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>

#include "dark_matter.hpp"
#include "lightcone.hpp"

namespace dark_matter::detail {

// Both transfers use exactly these eight weights, including across seams.
struct Cloud {
    int width;
    double inverseSpacing;
    double boxLength;

    Cloud(int n, double length)
      : width(n)
      , inverseSpacing(n / length)
      , boxLength(length) {}

    Cloud(int n, double length, auto const &field)
      : Cloud(n, length) {
        if (n < 4 || field.potentialRow(0, 0).size() != std::size_t(n)) {
            throw std::logic_error("Dark matter transfer requires the deposited mesh width");
        }
    }

    gravity::CicStencil stencil(Vector const &position) const {
        gravity::CicStencil cloud;
        for (int d = 0; d < 3; ++d) {
            // The caller owns the particle storage and may have changed a
            // coordinate since construction. Check before conversion to int.
            if (!(position[d] >= 0 && position[d] < boxLength)) {
                throw std::invalid_argument("Particle outside the periodic box");
            }
            double const u = position[d] * inverseSpacing - 0.5;
            int const left = int(std::floor(u));
            cloud.index[d][0] = left < 0 ? width - 1 : left;
            cloud.index[d][1] = left + 1 == width ? 0 : left + 1;
            cloud.weight[d][1] = u - left;
            cloud.weight[d][0] = 1 - cloud.weight[d][1];
        }
        return cloud;
    }

    void visit(Vector const &position, auto const &apply) const {
        stencil(position).visit(apply);
    }

    Vector acceleration(gravity::Solver const &field, Vector const &position) const {
        return field.interpolateAcceleration(stencil(position));
    }

    Vector acceleration(auto const &field, Vector const &position) const {
        return stencil(position).gather(
            [&](int i, int j, int k) { return field.acceleration(i, j, k); });
    }
};

inline double wrap(double x, double length) {
    if (x >= 0 && x < length) {
        return x;
    }
    if (!std::isfinite(x)) {
        throw std::overflow_error("Dark matter drift out of range");
    }
    x = std::fmod(x, length);
    if (x < 0) {
        x += length;
    }
    // A tiny negative displacement can round back to the upper face.
    return x == length ? 0 : x;
}

inline long double inverseCellVolume(int width, double length) {
    long double const r = static_cast<long double>(width) / length;
    long double const factor = r * r * r;
    if (factor < std::numeric_limits<double>::denorm_min() ||
        factor > std::numeric_limits<double>::max()) {
        throw std::overflow_error("Dark matter cell volume out of range");
    }
    return factor;
}

// Prepare the density conversion once per mesh. A subnormal inverse volume
// can lose significant bits before multiplication by a large particle mass.
class CloudDensity {
    long double factor;
    double inverseVolume;
    double massLimit;

public:
    CloudDensity(int width, double length)
      : factor(inverseCellVolume(width, length))
      , inverseVolume(factor < std::numeric_limits<double>::min() ? 0. : double(factor))
      , massLimit(inverseVolume == 0 ? 0. :
            std::numeric_limits<double>::max() / std::max(1., inverseVolume)) {}

    void apply(double mass, auto const &add) const {
        if (mass < massLimit)
            add(mass * inverseVolume);
        else
            // The unweighted density can exceed double range even when
            // every corner contribution fits. Keep it wide through weighting.
            add(mass * factor);
    }
};

// The same ordered CIC arithmetic applies on a full grid and on a slab.
// A slab skips the other owner's corners of a straddling cloud.
double depositPlanes(auto const &sources, std::span<double> density, int width, double length,
    int first, int planes) {
    CloudDensity const scale(width, length);
    Cloud const cloud(width, length);
    double peak = 0;
    for (auto const &particle : sources) {
        scale.apply(particle.mass, [&](auto rho) {
            cloud.visit(particle.position, [&](int i, int j, int k, double w) {
                if (i < first || i >= first + planes) {
                    return;
                }
                auto &cell = density[(std::size_t(i - first) * width + j) * width + k];
                cell += w * rho;
                peak = std::max(peak, cell);
            });
        });
    }
    return peak;
}

double deposit(auto const &sources, std::span<double> density, int width, double length) {
    if (width < 4 || std::size_t(width) > density.size() / width / width ||
        density.size() != std::size_t(width) * width * width) {
        throw std::invalid_argument("Expected one density per dark matter mesh cell");
    }
    return depositPlanes(sources, density, width, length, 0, width);
}

inline gravity::KickCorrection standaloneCorrection(
    gravity::KickMoments const &moments, Vector const &origin) {
    auto correction = moments.correction();
    correction.translation = correction.apply({}, {});
    correction.center = origin;
    return correction;
}

gravity::KickCorrection balance(auto const &sources, Cloud const &cloud,
    auto const &field, gravity::KickMoments moments, std::span<double> forces = {}) {
    // Use a nearby origin for an isolated group of almost coincident
    // particles. Otherwise subtracting the centroid can round the entire
    // inertia tensor to zero. Gas moments already use the box origin.
    bool const standalone = moments.mass == 0 && !sources.empty();
    Vector const origin = standalone ? sources.front().position : Vector{};
    for (auto const &body : sources) {
        Vector x;
        for (int d = 0; d < 3; ++d) {
            x[d] = body.position[d] - origin[d];
        }
        Vector const g = cloud.acceleration(field, body.position);
        moments.add(x, body.mass, g);
        if (forces.size() >= g.size()) {
            std::copy(g.begin(), g.end(), forces.begin());
            forces = forces.subspan(g.size());
        }
    }
    return standalone ? standaloneCorrection(moments, origin) : moments.correction();
}

inline double stepLimit(double constant, double a, int width, double length,
    double peak, double maxSpeed, double maxForce) {
    if (maxSpeed < 0) {
        throw std::logic_error("Dark matter time step requires synchronized momenta");
    }
    if (!(constant > 0 && a > 0 && std::isfinite(constant) && std::isfinite(a))) {
        throw std::invalid_argument("Invalid dark matter gravitational constant or scale");
    }
    // In supercomoving time dx/ds = p and dp/ds = a g. Limit motion
    // from velocity and acceleration, and resolve cold, small-amplitude
    // modes even when the displacement constraint is initially inactive.
    // The squared frequency and even the frequency can exceed double
    // range while the reciprocal is still a positive representable step.
    long double const r = static_cast<long double>(width) / length;
    long double const frequency = std::max({2.5L * maxSpeed * r, std::sqrt(4.L * a * maxForce * r),
        5 * std::sqrt(4 * std::numbers::pi_v<long double> * constant * a * peak)});
    return frequency == 0 ? std::numeric_limits<double>::infinity() : 1 / frequency;
}

inline void kickDrift(auto &particle, Vector const &g, double kick, double drift, double length) {
    for (int d = 0; d < 3; ++d) {
        particle.momentum[d] += kick * g[d];
        auto &x = particle.position[d];
        x = wrap(x + drift * particle.momentum[d], length);
    }
}

inline void kickDrift(auto &particle, Vector const &g, double kick, double drift, double length,
    lightcone::Shell const *shell) {
    if (!shell)
        return kickDrift(particle, g, kick, drift, length);
    Vector const before = particle.position;
    kickDrift(particle, g, kick, drift, length);
    auto const &p = particle.momentum;
    shell->observe(before, {drift * p[0], drift * p[1], drift * p[2]}, particle.mass,
        particle.position);
}

inline void finishKick(auto &particle, Vector const &g, double kick,
    double &maxSpeed, double &maxForce) {
    for (int d = 0; d < 3; ++d) {
        particle.momentum[d] += kick * g[d];
        maxSpeed = std::max(maxSpeed, std::abs(particle.momentum[d]));
        maxForce = std::max(maxForce, std::abs(g[d]));
    }
}

// Accumulate the binding energy itself. Neither the unhalved product nor
// its sum need fit. Scale the potential instead for a subnormal mass.
inline double bindingEnergy(double mass, double phi) {
    return mass < 2 * std::numeric_limits<double>::min() ? mass * (0.5 * phi) : (0.5 * mass) * phi;
}

double potentialEnergy(auto const &sources, Cloud const &cloud, auto const &field) {
    double sum = 0;
    for (auto const &particle : sources) {
        double phi = 0;
        cloud.visit(particle.position,
            [&](int i, int j, int k, double w) { phi += w * field.potential(i, j, k); });
        sum += bindingEnergy(particle.mass, phi);
    }
    return sum;
}

}    // namespace dark_matter::detail
