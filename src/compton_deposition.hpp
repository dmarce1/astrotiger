#pragma once

#include <cstddef>

namespace radiation::angular {

// At fixed angles the outgoing energy increases with the incident one.
// Walk both sorted grids once. The open tails go to the end bins. The
// stride is one for dense rows and the ray tile width for CUDA scattering.
template <class Band, class Index>
#ifdef __CUDACC__
__host__ __device__
#endif
inline void depositPhoton(double *row, std::size_t stride, Band const *bands, Index n,
    double energy, double weight, Index &receiver) {
    while (receiver < n && bands[receiver].photon < energy) {
        ++receiver;
    }
    if (!receiver) {
        row[0] += weight;
    } else if (receiver == n) {
        row[(n - 1) * stride] += weight;
    } else {
        double const lo = bands[receiver - 1].photon;
        double const hi = bands[receiver].photon;
        // At the upper knot (weight * width) / width can round above
        // weight. Split the bounded fraction first, then use its exact
        // endpoint complement. This also avoids overflow of weight * width.
        double const fraction = energy <= lo ? 0. : energy >= hi ? 1. : (energy - lo) / (hi - lo);
        double const up = weight * fraction;
        row[(receiver - 1) * stride] += weight - up;
        row[receiver * stride] += up;
    }
}

} // namespace radiation::angular
