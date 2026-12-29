#pragma once

#ifdef OCTOII_CUDA
#include <algorithm>
#include <cstddef>
#include <unordered_map>

#include <cuda_runtime_api.h>

// Peak concurrent successful cudaMalloc requests from this single-threaded
// driver. Excludes the context, driver rounding and third-party allocators.
static std::unordered_map<void *, std::size_t> sizes;
static std::size_t live, peak;

extern "C" cudaError_t __real_cudaMalloc(void **, std::size_t);
extern "C" cudaError_t __real_cudaFree(void *);
extern "C" cudaError_t __wrap_cudaMalloc(void **p, std::size_t n) {
    auto const result = __real_cudaMalloc(p, n);
    if (result == cudaSuccess) {
        sizes.emplace(*p, n);
        live += n;
        peak = std::max(live, peak);
    }
    return result;
}
extern "C" cudaError_t __wrap_cudaFree(void *p) {
    auto const result = __real_cudaFree(p);
    if (result == cudaSuccess) {
        if (auto it = sizes.find(p); it != sizes.end()) {
            live -= it->second;
            sizes.erase(it);
        }
    }
    return result;
}
#endif
