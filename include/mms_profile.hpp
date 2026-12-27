#pragma once

#include <array>
#include <vector>

namespace mms {

struct Sample {
    // Density, three velocities, gas internal energy density, three fluxes, radiation energy.
    std::array<double, 9> value;
    std::array<std::array<double, 9>, 4> derivative;    // t, x, y, z
};

enum class Filter { original, wide };

class Profile {
    struct Wave {
        std::array<double, 9> cosine, sine;
    };
    // Four single harmonics and two harmonics per pair of coordinates.
    std::array<Wave, 16> waves_;

    struct Harmonic {
        std::array<int, 4> frequency;
        Wave wave;
    };
    std::vector<Harmonic> extra_;

    template <bool slopes>
    auto compute(std::array<double, 4> const& cosine, std::array<double, 4> const& sine) const;

public:
    explicit Profile(Filter filter = Filter::original);
    Sample operator()(std::array<double, 3> const& x, double time) const;
    // Skip all four derivative arrays when only the physical state is needed.
    std::array<double, 9> valuesAt(std::array<double, 3> const& x, double time) const;
    std::array<double, 9> values(
        std::array<double, 4> const& cosine, std::array<double, 4> const& sine) const;
    // Precomputed cosines and sines of 2 pi times (t, x, y, z).
    Sample evaluate(std::array<double, 4> const& cosine, std::array<double, 4> const& sine) const;
};

}    // namespace mms
