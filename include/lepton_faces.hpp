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

// Higher ranks accumulate one face at a time. Halve large operands
// before addition, retaining the ordinary path for small components.
#ifdef __CUDACC__
__host__ __device__
#endif
inline double weightedFace(double u, double flux, double courant) {
    if (std::abs(u) >= 0x1p1022 || std::abs(flux) >= 0x1p1022) {
        return courant * (.5 * u + .5 * flux);
    }
    return (.5 * courant) * (u + flux);
}

} // namespace radiation::leptons
