// Conservative projection and binding work between resident Euler hierarchies.
#pragma once

#include "cuda_hydro.hpp"

namespace astro_cuda::hydro {

// The finer cell supplies the coordinates. Positive depth prolongs the
// old cell, negative depth restricts one old leaf into the target cell.
struct EulerDonor {
    int cell, depth, x, y, z;
};

// offsets and donors form a host CSR table in target batch order. All
// field buffers are on the device. Reserve next.count + 1 doubles for
// work, including the old mean density needed by eulerRemapBinding.
bool eulerRemap(EulerView oldView, EulerView next, int const *offsets, EulerDonor const *donors,
    double const *oldPhi, double *work);
void eulerRemapBinding(EulerView next, double const *phi, double *work);

}    // namespace astro_cuda::hydro
