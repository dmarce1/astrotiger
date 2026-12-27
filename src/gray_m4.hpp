#pragma once

#include "gray_closure.hpp"
#include "m4_closure.hpp"

namespace radiation::gray {

#ifndef ASTROTIGER_M4_LATITUDES
#define ASTROTIGER_M4_LATITUDES 64
#endif
inline constexpr int n4 = ASTROTIGER_M4_LATITUDES;
static_assert(n4 >= 6 && n4 % 2 == 0);
using Rule4 = dg_detail::Rule<n4, Quadrature::gaussLegendre>;

FifthMoment fitM4(M4 const& u, bool interior, double roundoff, bool slab);

}    // namespace radiation::gray
