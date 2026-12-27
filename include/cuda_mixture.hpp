// Compact CUDA views of the gas batch's runtime composition.
// The last index is the DG mode. Only ADER's state uses space-time modes.
#pragma once

namespace astro_cuda::hydro {

struct Mixture {
    int count = 0, cells = 0;
    double *initial = nullptr, *state = nullptr, *k0 = nullptr, *k1 = nullptr, *out = nullptr;
    double *transfers = nullptr, *correction = nullptr, *flux = nullptr, *scale = nullptr;
    double *baseRho = nullptr;
    int *error = nullptr;
};

enum class Partial { initial, state, first, second, result, transfers };

}    // namespace astro_cuda::hydro
