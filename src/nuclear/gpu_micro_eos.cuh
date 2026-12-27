// The upstream EOS callback carries no context argument. These pointers are
// installed once per device. The table itself stays in read-only global data.
#pragma once

#include <cuda_runtime.h>
#include <helmholtz/device.hpp>

#include "nuclear_gpu.hpp"

namespace nuclear::gpu {

static __constant__ helmholtz::TableView microTable{};

// Both burn_t and the temporary Jacobian EOS state call eos(). The latter
// has no success field. Keep the first error until the entire burn returns.
// Each thread owns one slot and never observes a neighbor's slot.
__device__ inline unsigned char& microError() {
    __shared__ unsigned char error[blockSize];
    return error[threadIdx.x];
}

}    // namespace nuclear::gpu
