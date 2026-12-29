#pragma once

#include <array>

#include "fo_ccz4.hpp"

namespace fo_ccz4::detail {

// Combine geometry and Eulerian matter before restoring physical units.
Constraints matterConstraints(State const &u, Gradient const &du, double energy,
    std::array<double, 3> const &momentum);

} // namespace fo_ccz4::detail
