#pragma once

#include <cmath>

namespace radiation::leptons {

// Each M1 split state can carry twice its donor density. Reserve three
// bits for the pressure terms and sum of two faces. Scale each donor
// independently so a large outgoing beam cannot erase a tiny incoming one.
#ifdef __CUDACC__
__host__ __device__
#endif
inline double prepareFace(double *u, double courant) {
    if (u[0] >= 0x1p1021) {
        for (int f = 0; f < 4; ++f) {
            u[f] *= .125;
        }
        return 4 * courant;
    }
    return .5 * courant;
}

#ifdef __CUDACC__
__host__ __device__
#endif
inline double weightedPair(double a, double b, double left, double right) {
    // Keep the original addition order for equally scaled donors.
    return a == b ? a * (left + right) : a * left + b * right;
}

// The two higher-rank faces share a scale. Halve large operands before
// forming either sum, retaining the ordinary path for small components.
#ifdef __CUDACC__
__host__ __device__
#endif
inline double prepareMoment(double &u, double &flux, double courant) {
    if (std::abs(u) >= 0x1p1022 || std::abs(flux) >= 0x1p1022) {
        u *= .5;
        flux *= .5;
        return courant;
    }
    return .5 * courant;
}

#ifdef __CUDACC__
__host__ __device__
#endif
inline double weightedFace(double u, double flux, double courant) {
    double const weight = prepareMoment(u, flux, courant);
    return weight * (u + flux);
}

} // namespace radiation::leptons
