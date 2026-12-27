// All levels and HPX localities in a run use the same isotropic refinement.
#pragma once

#include <bit>
#include <limits>
#include <stdexcept>

#include "options.hpp"

namespace amr {

inline int refinementRatio() {
    return getOptions().amr.ratio;
}

// Check before multiplying. Level caps are user input and r need not be a power of two.
inline bool fitsRefinement(int base, int levels, int limit = 32768) {
    int const r = refinementRatio();
    if (r < 2 || base <= 0 || base > limit || levels < 0) return false;
    if (r == 2)
        return levels < std::numeric_limits<int>::digits && base <= (limit >> levels);
    while (levels-- > 0) {
        if (base > limit / r) return false;
        base *= r;
    }
    return true;
}

// A child index packs all D base-r digits, independently of the grid width.
template <int D>
inline bool fitsHierarchy(int base, int levels, int limit = 32768) {
    return fitsRefinement(base, levels, limit) &&
        (!levels || refinementRatio() == 2 || fitsRefinement(1, D, std::numeric_limits<int>::max()));
}

inline int refinementPower(int exponent) {
    int const r = refinementRatio();
    if (r == 2 && unsigned(exponent) < std::numeric_limits<int>::digits)
        return 1 << exponent;
    if (exponent < 0 || r < 2)
        throw std::invalid_argument("Invalid AMR refinement ratio or level");
    int scale = 1;
    for (int i = 0; i < exponent; ++i) {
        if (scale > std::numeric_limits<int>::max() / r)
            throw std::overflow_error("AMR scale exceeds integer index range");
        scale *= r;
    }
    return scale;
}

// Count complete groups of r child steps at this fine-grid endpoint.
inline int firstActiveLevel(int tick, int coarsest, int finest) {
    if (!tick) return coarsest;
    int const r = refinementRatio();
    if (r == 2) return finest - std::countr_zero(unsigned(tick));
    while (finest > coarsest && tick % r == 0) {
        --finest;
        tick /= r;
    }
    return finest;
}

}    // namespace amr
