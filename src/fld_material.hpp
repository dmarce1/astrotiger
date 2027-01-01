// Device data for the static FLD source step. Frequency edges are fixed in
// code temperature units. Only true absorption enters this local solve.
#pragma once

#include <cstddef>

#ifdef __CUDACC__
#include <cuda_runtime_api.h>
#endif

namespace fld::gpu {

struct MaterialBand {
    double upper, absorption;
};

struct MaterialUnits {
    double gasUnit, radUnit, tempFactor, aR;
};

#ifdef __CUDACC__
// Launch asynchronously on the solver stream. All pointers are device
// addresses. Each cell stores E_g followed by gas internal energy density.
// The caller clears status before the launch and checks it before accepting
// the batch. Bit zero means at least one material solve failed.
void couple(double *values, std::size_t cells, MaterialBand const *bands, std::size_t groups,
    MaterialUnits units, double lightTravel, int *status, cudaStream_t stream,
    double const *specificVolume = nullptr);
#endif

}    // namespace fld::gpu
