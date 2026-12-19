#pragma once

#include <array>

namespace mms {

struct Sample {
    // Density, three velocities, gas internal energy density, three fluxes, radiation energy.
    std::array<double, 9> value;
    std::array<std::array<double, 9>, 4> derivative;    // t, x, y, z
};

class Profile {
    struct Wave {
        std::array<double, 9> cosine, sine;
    };
    // Four single harmonics and two harmonics per pair of coordinates.
    std::array<Wave, 16> waves_;

public:
    Profile();
    Sample operator()(std::array<double, 3> const& x, double time) const;
    // Precomputed cosines and sines of 2 pi times (t, x, y, z).
    Sample evaluate(std::array<double, 4> const& cosine, std::array<double, 4> const& sine) const;
};

}    // namespace mms
