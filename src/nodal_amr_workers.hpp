// Advance a fixed layout up to a synchronized driver event.
#pragma once

#include <cstddef>

#include "amr_launch.hpp"
#include "nodal_amr.hpp"
#include "nodal_amr_policy.hpp"

namespace nodal::adaptive {

struct Interval {
    amr::distributed::Result result;
    Statistics stats;
    std::size_t retries = 0, remoteMixed = 0;
};

Interval advanceOwners(Mesh &mesh, int width, bool ader, int cycle, double time, double end, int maxCycles,
    Subcells policy = Subcells::llf);

}    // namespace nodal::adaptive
