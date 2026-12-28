#pragma once

#include "mhd_volume.hpp"

namespace mhd::volume {

// Use the original spherical transition and angular velocity. The entire
// magnetic field is the constant background, with zero periodic potential.
struct PatchRotor {
    State operator()(Point const &x) const {
        return shockState(Shock::rotor, x);
    }

    static Point background() {
        return {5 * literature::fieldUnit, 0., 0.};
    }

    static Point potential(Point const &) {
        return {};
    }
};

}    // namespace mhd::volume
