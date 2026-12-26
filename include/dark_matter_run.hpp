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

    explicit ParticleTotals(std::span<dark_matter::Particle const> particles, double a = 1);
};

std::vector<dark_matter::Particle> initialParticles(Options const &options, double length);
void particleSnapshot(std::string const &base, dark_matter::Snapshot step,
    std::span<dark_matter::Particle const> particles);

}    // namespace problems
