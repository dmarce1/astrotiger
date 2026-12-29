#pragma once

#include "mcfld/core.hpp"

namespace mcfld::step_detail {

// Internal only. A new input or a retry still needs the full preflight.
enum class Input { unchecked, checkedByCfl };
void advanceHydro(Grid& grid, Config const& config, Time dt, Diagnostics& diagnostics, Input input);

// Both internal endpoints immediately follow updateMaterialOpacity.
enum class Endpoint { external, radiation, hydro };
void validateEndpoint(Grid const& grid, Config const& config, Endpoint endpoint);

}    // namespace mcfld::step_detail
