// Restart a synchronized particle step. The Poisson field is rebuilt from the particles.
#pragma once

#include <span>
#include <string>
#include <vector>

#include "cosmology.hpp"
#include "dark_matter.hpp"

namespace dark_matter {

struct Parameters {
    int width;
    int order;
    double length;
    double constant;
    cosmology::ScaleFactor scale;
    gravity::Method method = gravity::Method::multigrid;
};

struct Snapshot {
    int cycle;
    double time;
    cosmology::State expansion;
};

void writeCheckpoint(std::string const &path, Parameters const &config, Snapshot state,
    std::span<Particle const> particles);

// The checkpoint supplies the particle count and masses. Replace the caller's
// particles only after validating the full state against the requested run.
Snapshot readCheckpoint(std::string const &path, Parameters const &config, double finalTime,
    std::vector<Particle> &particles);

}    // namespace dark_matter
