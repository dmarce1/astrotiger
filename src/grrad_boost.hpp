#pragma once

#include "grrad.hpp"

namespace grrad::detail {

// Reuse the validated Lorentz factor across all directions of a quadrature.
inline Force boostVector(Force const &f, Vec const &v, double w) {
    double const vf = dot(v, f.momentum);
    Force out{w * (f.energy + vf), f.momentum};
    double const scale = w * (f.energy + (w / (1 + w)) * vf);
    for (int i = 0; i < 3; ++i) {
        out.momentum[i] += scale * v[i];
    }
    return out;
}

} // namespace grrad::detail
