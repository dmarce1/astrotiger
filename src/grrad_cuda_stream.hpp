#pragma once

#include <cstddef>

#include "grrad_cuda_moment_data.hpp"

namespace grrad::gpu::lepton_detail {

void advect(void const *initial, void *next, std::size_t count, std::size_t width, int dimensions,
    int rank, double courant, moments::Sample const *samples, int half);

} // namespace grrad::gpu::lepton_detail
