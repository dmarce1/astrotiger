// The command-line solver keeps cubic LLF. The bounded policies assume
// the two fixed initial Sod states, independent of the current patch owners.
#pragma once

#include <limits>

#include "nodal_bounds.hpp"

namespace nodal::adaptive {

enum class Subcells : unsigned char { llf, hllc, boundedLlf, boundedHllc };

constexpr bool usesHllc(Subcells policy) {
    return policy == Subcells::hllc || policy == Subcells::boundedHllc;
}

constexpr bool bounded(Subcells policy) {
    return policy == Subcells::boundedLlf || policy == Subcells::boundedHllc;
}

inline detail::InitialBounds const &sodBounds() {
    static detail::InitialBounds const bounds{detail::values(initSodShockTube<double, 2>({0.5, 0.5}))};
    return bounds;
}

inline bool meetsSodBounds(EulerState<double, 2> const &u) {
    if (!(u.getDensity() > 0)) return false;
    auto const v = detail::values(u);
    auto const b = sodBounds().lower;
    constexpr double slack = 1 - 64 * std::numeric_limits<double>::epsilon();
    return v.rho >= slack * b.rho && v.p >= slack * b.p && v.tau >= slack * b.tau;
}

}    // namespace nodal::adaptive
