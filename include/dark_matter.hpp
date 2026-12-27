// Collisionless particles in a periodic, cell-centered Newtonian gravity field.
#pragma once

#include <array>
#include <cmath>
#include <span>
#include <stdexcept>

#include "cosmology.hpp"
#include "gravity.hpp"
#include "gravity_kick.hpp"

namespace dark_matter {

using Vector = std::array<double, 3>;

struct Particle {
    Vector position;    // Comoving coordinates in [0,L).
    Vector momentum;    // Specific canonical momentum p = a^2 dx/dt.
    double mass;

    bool operator==(Particle const &) const = default;
};

inline void validate(std::span<Particle const> particles, double length) {
    if (!(length > 0 && std::isfinite(length))) {
        throw std::invalid_argument("Invalid dark matter box length");
    }
    for (auto const &particle : particles) {
        if (!(particle.mass > 0 && std::isfinite(particle.mass))) {
            throw std::invalid_argument("Dark matter masses must be positive and finite");
        }
        for (int d = 0; d < 3; ++d) {
            double const x = particle.position[d];
            if (!(x >= 0 && x < length && std::isfinite(particle.momentum[d]))) {
                throw std::invalid_argument("Invalid dark matter position or momentum");
            }
        }
    }
}

// The caller owns the particles and keeps their storage and ordering stable.
// Density is additive so gas and particles can use the same Poisson solve.
// Gather directly from the potential instead of storing a second mesh or
// a per-particle force array.
class Particles {
public:
    Particles(std::span<Particle> particles, double length);

    void deposit(std::span<double> density, int width);
    // Self-gravity only. Use a single correction for particles and any
    // gas that contributed to the field, for both kicks at this position.
    gravity::KickCorrection balance(gravity::Solver const &field, gravity::KickMoments gas = {});
    // After deposit and solve, finish the kick and update the next step's
    // bounds. Use a zero kick for initialization, restart and remeshing.
    void finishKick(gravity::Solver const &field, double kick);
    double stepLimit(double constant, double a = 1) const;    // In dt/a^2.
    void kickDrift(gravity::Solver const &field, double kick, double drift);
    double potentialEnergy(gravity::Solver const &field) const;    // sum m phi / 2

private:
    friend class Evolution;
    void balanceAndKick(gravity::Solver &field, double kick);
    void finishKickFrom(gravity::Solver const &field, double kick, std::span<double const> forces);

    std::span<Particle> particles_;
    double length_;
    int width_ = 0;
    double peak_ = 0;
    double maxSpeed_ = -1;    // Negative until the next synchronized kick.
    double maxForce_ = 0;
    gravity::KickCorrection correction_;
};

// Particle-only evolution. The field and momenta are synchronized at
// every endpoint. One new Poisson solve per step after initialization.
class Evolution {
public:
    Evolution(std::span<Particle> particles, int width, double length, double constant,
        int order = 2, gravity::Method method = gravity::Method::multigrid);

    // Advance at most remaining physical time, updating the signed scale state.
    double advance(cosmology::ScaleFactor const &scale, cosmology::State &state, double remaining);
    double potentialEnergy() const {
        return particles_.potentialEnergy(field_);
    }
    double residual() const {
        return residual_;
    }

private:
    void solve(double kick);

    Particles particles_;
    int width_;
    double constant_;
    gravity::Solver field_;
    double residual_;
};

}    // namespace dark_matter
