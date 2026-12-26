#pragma once

#include <cstddef>

#include "amr_exchange.hpp"

namespace amr::distributed {

struct Result {
    double time = 0;
    int cycles = 0;
    std::size_t fineSteps = 0, updates = 0;
    // Logical payloads summed over all sites. Halo exchanges and the
    // initial/final distribution of patch fields are counted separately.
    std::size_t bytes = 0, packets = 0;
    std::size_t transferBytes = 0, transferPackets = 0;
};

// Called on locality zero with a synchronized mesh. The same mesh receives
// every updated patch before the next regrid, checkpoint or output.
template <typename Mesh>
Result advance(Mesh &grid, double time, double end, int maxCycles, TimeStepping stepping);

}    // namespace amr::distributed
