// Cell averages on the periodic cube [-1,1]^3.
#pragma once

#include <array>
#include <vector>

namespace problems::periodic {

using Sample = std::array<double, 4>;    // E, Fx/c, Fy/c, Fz/c
inline constexpr std::array<int, 3> kMode{2, -3, 1};

Sample wave(int phase, int width, double time);
Sample front(int index, int width, double time);
double gaussianAverage(int index, int width);

// Linear, isotropic-pressure comparison for the scattering pulse. Store
// only the nonnegative octant, with the other fluxes obtained by permutation.
class Telegraph {
    int half_;
    std::vector<std::array<double, 2>> values_;

public:
    Telegraph(int width, double time);
    Sample operator()(int i, int j, int k) const;
};

}    // namespace problems::periodic
