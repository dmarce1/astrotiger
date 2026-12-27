#pragma once

#include <cfloat>
#include <cmath>

#include "cuda_hydro.hpp"

namespace astro_cuda::hydro {

// Mirror amr::gravity_work::reserve. Bound the thermal energy of the
// whole polynomial in its mean-velocity frame, including kinetic energy
// from the nonconstant momentum modes.
__device__ inline double reserve(Modes<3, false> const &state) {
    auto const &u = state.value;
    double const rho = u[3][0];
    if (!(rho > 0)) return 0;
    double v[3], fluctuation[3]{};
    double speed2 = 0;
    for (int d = 0; d < 3; ++d) {
        v[d] = u[d][0] / rho;
        speed2 += v[d] * v[d];
    }
    double lower = rho;
    double thermal = u[4][0] - 0.5 * rho * speed2;
    for (int m = 1; m < Basis<3>::modes; ++m) {
        double const r = u[3][m];
        lower -= fabs(r);
        double e = u[4][m] + 0.5 * speed2 * r;
        for (int d = 0; d < 3; ++d) {
            double const p = u[d][m];
            e -= v[d] * p;
            fluctuation[d] += fabs(p - v[d] * r);
        }
        thermal -= fabs(e);
    }
    if (!(lower > 0 && thermal > 0)) return 0;
    double kinetic = 0;
    for (double p : fluctuation) kinetic += p * p;
    return fmax(0., thermal - 0.5 * kinetic / lower - 32 * DBL_EPSILON * u[4][0]);
}

}    // namespace astro_cuda::hydro
