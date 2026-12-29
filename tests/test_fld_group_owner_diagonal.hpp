// Pre-include only on the isolated CPU control's fld_amr.cpp compilation.
// Keep the same matrix, PCG, halo exchange and stopping test. Replace
// just the owner-local V-cycle by its damped point Jacobi diagonal.
// Barrett et al., Templates for the Solution of Linear Systems, §3.2.
#pragma once

#include <cstddef>

#include "../src/fld_levels.hpp"

namespace multigrid {

template <>
inline void cycle<2, false>(fld::detail::Level *level, bool, bool) {
    for (std::size_t i = 0; i < level->rows; ++i)
        level->phi[i] = level->inverse[i] * level->rhs[i];
}

}    // namespace multigrid
