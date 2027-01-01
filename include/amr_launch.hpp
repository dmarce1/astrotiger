#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "amr_exchange.hpp"
#include "amr_regrid.hpp"

namespace dark_matter {
struct Particle;
}

namespace amr::distributed {

// Optional synchronized data for a regrid. The console assembles
// sampled leaf potentials and particle bindings without a uniform grid.
struct Endpoint {
    std::vector<std::vector<double>> phi;
    std::vector<double> particles;
    bool device = false;
    // The accepted step weights binding energy by a. Reintegrating the
    // clock from the initial epoch can round to a different endpoint.
    double frameScale = 1.;
};

struct Result {
    double time = 0;
    int cycles = 0;
    std::size_t fineSteps = 0, updates = 0;
    // Logical payloads summed over all sites. Halo exchanges and the
    // initial/final distribution of patch fields are counted separately.
    std::size_t bytes = 0, packets = 0;
    std::size_t transferBytes = 0, transferPackets = 0;
    std::size_t gravityBytes = 0, gravityPackets = 0;
    std::size_t particleMigrations = 0, remoteParticleSteps = 0;
    // Diagnostics combined across the slab owners.
    // Count fine cells once per solve, including batch initialization.
    // Solver traffic is a subset of the gravity payload above.
    std::size_t poissonCells = 0, remotePoissonCells = 0, poissonCycles = 0;
    std::size_t poissonBytes = 0, poissonPackets = 0;
    std::size_t gpuPoissonCells = 0;
    double initialPotential = 0, finalPotential = 0, residual = 0;
    int poissonWidth = 0;
    double sourceHeat = 0;    // Signed heat on owned leaves, integrated over accepted steps.
    double expansionWork = 0; // Console only, like the global binding energies.
};

// End an ownership interval at the first event that needs a complete mesh.
// Each cycle includes all fine steps and any split source updates.
inline int batchLimit(int step, auto const &options, auto const &run, RegridSchedule const &regrid) {
    int count = std::min(std::numeric_limits<int>::max() - step, regrid.until(step));
    auto const stop = [&](int interval) {
        if (interval > 0) {
            count = std::min(count, interval - step % interval);
        }
    };
    if (run.output) {
        stop(run.outputEvery);
        stop(run.checkpointInterval);
    }
    if (options.batchCycles) {
        count = std::min(count, options.batchCycles);
    }
    if (count <= 0) {
        throw std::overflow_error("AMR cycle limit reached");
    }
    return count;
}

// Called on locality zero with a synchronized mesh. The same mesh receives
// every updated patch before the next regrid, checkpoint or output. Particle
// owners follow the leaf partition and return records in checkpoint order.
template <typename Mesh>
Result advance(Mesh &grid, double time, double end, int maxCycles, TimeStepping stepping,
    double length = 0, double constant = 0, std::span<dark_matter::Particle> particles = {},
    Endpoint *endpoint = nullptr);

// Rebuild distributed gravity at fixed time. For a regrid, return the
// potential for the new hierarchy before settling local binding work.
template <typename Mesh>
Result refreshGravity(Mesh &grid, double time, TimeStepping stepping, double length,
    double constant, std::span<dark_matter::Particle> particles = {},
    Endpoint *endpoint = nullptr);

}    // namespace amr::distributed
