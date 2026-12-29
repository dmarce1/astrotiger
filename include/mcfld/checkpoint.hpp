#pragma once

#include <cstddef>
#include <string>

#include "mcfld/core.hpp"

namespace mcfld {

// One synchronized endpoint. Keep the last layout change (origin) rather
// than restarting the regrid cadence at the checkpoint. Counts are cumulative.
struct CheckpointClock {
    Time time{};
    Energy initial{};
    std::size_t steps = 0, regrids = 0, ticks = 0, replays = 0, retries = 0, origin = 0;
    double residual = 0.;
    int regridInterval = 0;
    bool regridByFineStep = false;
};

// The console owns the composite grid and the ordered end-of-step census.
// Ownership maps and HPX worker caches are rebuilt by the current backend.
// Set the two regrid controls before load. A rejected file leaves all four
// output arguments untouched. Saving publishes only after a successful close.
struct Checkpoint {
    static void save(std::string const &path, Grid const &grid, Radiation const &radiation,
        Diagnostics const &diagnostics, CheckpointClock const &clock);
    static void load(std::string const &path, Grid &grid, Radiation &radiation,
        Diagnostics &diagnostics, CheckpointClock &clock);
};

} // namespace mcfld
