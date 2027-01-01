// Collisionless particles in a periodic, cell-centered Newtonian gravity field.
#pragma once

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <ranges>
#include <span>
#include <stdexcept>
#include <vector>

#include "cosmology.hpp"
#include "gravity.hpp"
#include "gravity_kick.hpp"

namespace lightcone {
class View;
class Shell;
}

namespace dark_matter {

using Vector = std::array<double, 3>;

struct Particle {
    Vector position;    // Comoving coordinates in [0,L).
    Vector momentum;    // Specific canonical momentum p = a^2 dx/dt.
    double mass;

    bool operator==(Particle const &) const = default;
};

// Standalone KDK owns consecutive IDs. Keep the six evolving numbers
// contiguous, with an optional mass column for unequal-mass checkpoints.
// Public spans and on-disk rows keep their original seven-double layout.
class ParticleBlock {
    struct State {
        Vector position, momentum;
    };
    std::vector<State> state_;
    std::vector<double> masses_;
    double shared_ = 0;

public:
    struct Reference {
        Vector &position, &momentum;
        double mass;
    };
    void resize(std::size_t count) {
        auto const prefix = size() - masses_.size();
        state_.resize(count);
        if (!masses_.empty())
            masses_.resize(count > prefix ? count - prefix : 0, shared_);
    }
    std::size_t size() const { return state_.size(); }
    std::size_t bytes() const {
        return sizeof(shared_) + state_.capacity() * sizeof(State) + masses_.capacity() * sizeof(double);
    }
    double mass(std::size_t i) const {
        auto const prefix = size() - masses_.size();
        return i < prefix ? shared_ : masses_[i - prefix];
    }

    // Import in ID order. Only the suffix starting with the first
    // unequal mass needs a separate column, even on checkpoint restart.
    void put(std::size_t i, Particle const &body) {
        if (!i) {
            shared_ = body.mass;
            masses_.clear();
        }
        if (masses_.empty() && std::bit_cast<std::uint64_t>(body.mass) !=
                std::bit_cast<std::uint64_t>(shared_))
            masses_.resize(size() - i);
        if (!masses_.empty())
            masses_[i - (size() - masses_.size())] = body.mass;
        state_[i] = {body.position, body.momentum};
    }
    Reference operator[](std::size_t i) {
        return {state_[i].position, state_[i].momentum, mass(i)};
    }
    Particle operator[](std::size_t i) const {
        return {state_[i].position, state_[i].momentum, mass(i)};
    }
    auto rows() {
        return std::views::iota(std::size_t{}, size()) |
            std::views::transform([this](std::size_t i) { return (*this)[i]; });
    }
    void extract(std::size_t first, std::span<Particle> dest) const {
        for (auto &body : dest)
            body = (*this)[first++];
    }
};

inline void validateRows(auto const &particles, double length) {
    if (!std::isfinite(length) || length <= 0) {
        throw std::invalid_argument("Invalid dark matter box length");
    }
    for (auto const &particle : particles) {
        if (!std::isfinite(particle.mass) || particle.mass <= 0) {
            throw std::invalid_argument("Dark matter masses must be positive and finite");
        }
        for (int d = 0; d < 3; ++d) {
            double const x = particle.position[d];
            if (!std::isfinite(x) || x < 0 || x >= length || !std::isfinite(particle.momentum[d])) {
                throw std::invalid_argument("Invalid dark matter position or momentum");
            }
        }
    }
}

inline void validate(std::span<Particle const> particles, double length) {
    validateRows(particles, length);
}

// The caller owns the particles and keeps their storage and ordering stable.
// Density is additive so gas and particles can use the same Poisson solve.
// Gather directly from the potential instead of storing a second mesh or
// a per-particle force array.
class Particles {
public:
    Particles(std::span<Particle> particles, double length);
    Particles(ParticleBlock &particles, double length);

    void deposit(std::span<double> density, int width);
    // Self-gravity only. Use a single correction for particles and any
    // gas that contributed to the field, for both kicks at this position.
    gravity::KickCorrection balance(gravity::Solver const &field, gravity::KickMoments gas = {});
    // After deposit and solve, finish the kick and update the next step's
    // bounds. Use a zero kick for initialization, restart and remeshing.
    void finishKick(gravity::Solver const &field, double kick);
    double stepLimit(double constant, double a = 1) const;    // In dt/a^2.
    void kickDrift(gravity::Solver const &field, double kick, double drift,
        lightcone::Shell const *shell = nullptr);
    double potentialEnergy(gravity::Solver const &field) const;    // sum m phi / 2

private:
    friend class Evolution;
    void balanceAndKick(gravity::Solver &field, double kick);
    void finishKickFrom(gravity::Solver const &field, double kick, std::span<double const> forces);

    std::span<Particle> particles_;
    ParticleBlock *block_ = nullptr;
    auto rows() const {
        auto const count = block_ ? block_->size() : particles_.size();
        return std::views::iota(std::size_t{}, count) |
            std::views::transform([this](std::size_t i) {
                if (block_)
                    return (*block_)[i];
                auto &body = particles_[i];
                return ParticleBlock::Reference{body.position, body.momentum, body.mass};
            });
    }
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
    Evolution(ParticleBlock &particles, int width, double length, double constant,
        int order = 2, gravity::Method method = gravity::Method::multigrid);

    // Advance at most remaining physical time, updating the signed scale state.
    double advance(cosmology::ScaleFactor const &scale, cosmology::State &state, double remaining,
        lightcone::View *view = nullptr);
    double potentialEnergy() const {
        return particles_.potentialEnergy(field_) + pairEnergy_;
    }
    double residual() const {
        return residual_;
    }

private:
    Evolution(Particles particles, int width, double length, double constant,
        int order, gravity::Method method);
    void solve(double kick);
    void pairKick(double kick);
    double *pairForce(std::span<double> storage, std::size_t i);

    Particles particles_;
    int width_;
    double constant_;
    gravity::Solver field_;
    double residual_;
    gravity::Method method_;
    double pairEnergy_ = 0;
    // Retain synchronized accelerations for the next drift. Most runs
    // fit entirely in the consumed mesh RHS, so allocate only overflow.
    std::vector<double> extra_;
};

}    // namespace dark_matter
