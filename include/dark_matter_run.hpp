#pragma once

#include <span>
#include <string>
#include <vector>

#include "dark_matter_io.hpp"

struct Options;

namespace problems {

struct ParticleTotals {
    long double mass = 0;
    dark_matter::Vector momentum{};
    double kinetic = 0;

    ParticleTotals() = default;

    explicit ParticleTotals(std::span<dark_matter::Particle const> particles, double a = 1) {
        long double sum = 0;
        append(particles, sum);
        kinetic = 0.5L * sum / a / a;
    }

    explicit ParticleTotals(dark_matter::ParticleBlock &particles, double a = 1) {
        long double sum = 0;
        appendRows(particles.rows(), sum);
        kinetic = 0.5L * sum / a / a;
    }

    void append(std::span<dark_matter::Particle const> particles, long double &sum) {
        appendRows(particles, sum);
    }

    void appendRows(auto const &particles, long double &sum) {
        // The individual squares can overflow or underflow before their
        // quotient is formed, even for unit physical speeds.
        for (auto const &body : particles) {
            mass += body.mass;
            for (int d = 0; d < 3; ++d) {
                double const p = body.momentum[d];
                momentum[d] += body.mass * p;
                sum += static_cast<long double>(body.mass) * p * p;
            }
        }
    }
};

std::vector<dark_matter::Particle> initialParticles(Options const &options, double length);
void particleSnapshot(std::string const &base, dark_matter::Snapshot step,
    std::span<dark_matter::Particle const> particles);

}    // namespace problems
