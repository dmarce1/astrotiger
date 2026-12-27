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

    explicit ParticleTotals(std::span<dark_matter::Particle const> particles, double a = 1) {
        // The individual squares can overflow or underflow before their
        // quotient is formed, even for unit physical speeds.
        long double sum = 0;
        for (auto const &body : particles) {
            mass += body.mass;
            for (int d = 0; d < 3; ++d) {
                double const p = body.momentum[d];
                momentum[d] += body.mass * p;
                sum += static_cast<long double>(body.mass) * p * p;
            }
        }
        kinetic = 0.5L * sum / a / a;
    }
};

std::vector<dark_matter::Particle> initialParticles(Options const &options, double length);
void particleSnapshot(std::string const &base, dark_matter::Snapshot step,
    std::span<dark_matter::Particle const> particles);

}    // namespace problems
