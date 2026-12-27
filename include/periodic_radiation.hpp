// Cell averages on the periodic cube [-1,1]^3.
#pragma once

#include <array>
#include <cstddef>
#include <vector>

namespace problems::periodic {

using Sample = std::array<double, 4>;    // E, Fx/c, Fy/c, Fz/c
inline constexpr std::array<int, 3> kMode{2, -3, 1};

Sample wave(int phase, int width, double time);
Sample front(int index, int width, double time);
double gaussianAverage(int index, int width);

// Mirror a Gaussian halo across a coordinate plane. A component changes
// sign exactly when its tensor indices contain an odd number of normals.
template <std::size_t count>
void reflectTensor(std::array<double, count>& u, int d) {
    static_assert(count == 9 || count == 16 || count == 25);
    constexpr int pressure[3][2] = {{5, 6}, {5, 8}, {6, 8}};
    u[1 + d] = -u[1 + d];
    for (int f : pressure[d]) {
        u[f] = -u[f];
    }
    if constexpr (count >= 16) {
        // xxx, xxy, xxz, xyy, xyz, yyy, yyz
        constexpr int cubic[3][3] = {{9, 12, 13}, {10, 13, 14}, {11, 13, 15}};
        for (int f : cubic[d]) {
            u[f] = -u[f];
        }
    }
    if constexpr (count == 25) {
        constexpr int quartic[3][4] = {{17, 18, 21, 22}, {17, 20, 21, 24}, {18, 20, 22, 24}};
        for (int f : quartic[d]) {
            u[f] = -u[f];
        }
    }
}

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
