// These probe hooks are called only around the untimed GPU reference sample.
#ifndef LAUNCH_PROBE
void startProbe() {}
void endProbe(char const*, int) {}
#else
#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <unordered_map>

#include <cuda_runtime.h>

#include "cuda_hydro.hpp"

namespace {
struct Stats {
    bool active = false;
    std::size_t launches = 0, graphs = 0, copies = 0, copied = 0;
    std::size_t allocations = 0, live = 0, peak = 0;
    std::size_t batches = 0, limits = 0, mortars = 0;
    std::unordered_map<void*, std::size_t> sizes;
};
thread_local Stats stats;

void record(std::size_t bytes, cudaMemcpyKind kind, cudaError_t rc) {
    if (stats.active && rc == cudaSuccess && kind == cudaMemcpyDeviceToDevice) {
        ++stats.copies;
        stats.copied += bytes;
    }
}
}    // namespace

extern "C" {
cudaError_t __real_cudaMalloc(void**, std::size_t);
cudaError_t __real_cudaFree(void*);
cudaError_t __real_cudaMemcpy(void*, void const*, std::size_t, cudaMemcpyKind);
cudaError_t __real_cudaMemcpyAsync(void*, void const*, std::size_t, cudaMemcpyKind, cudaStream_t);
cudaError_t __real_cudaLaunchKernel(void const*, dim3, dim3, void**, std::size_t, cudaStream_t);
cudaError_t __real_cudaGraphLaunch(cudaGraphExec_t, cudaStream_t);

cudaError_t __wrap_cudaMalloc(void** ptr, std::size_t bytes) {
    auto const rc = __real_cudaMalloc(ptr, bytes);
    if (stats.active && rc == cudaSuccess) {
        ++stats.allocations;
        stats.sizes.emplace(*ptr, bytes);
        stats.live += bytes;
        stats.peak = std::max(stats.peak, stats.live);
    }
    return rc;
}

cudaError_t __wrap_cudaFree(void* ptr) {
    auto const rc = __real_cudaFree(ptr);
    if (stats.active && rc == cudaSuccess) {
        auto const it = stats.sizes.find(ptr);
        if (it != stats.sizes.end()) {
            stats.live -= it->second;
            stats.sizes.erase(it);
        }
    }
    return rc;
}

cudaError_t __wrap_cudaMemcpy(void* dst, void const* src, std::size_t bytes, cudaMemcpyKind kind) {
    auto const rc = __real_cudaMemcpy(dst, src, bytes, kind);
    record(bytes, kind, rc);
    return rc;
}

cudaError_t __wrap_cudaMemcpyAsync(
    void* dst, void const* src, std::size_t bytes, cudaMemcpyKind kind, cudaStream_t stream) {
    auto const rc = __real_cudaMemcpyAsync(dst, src, bytes, kind, stream);
    record(bytes, kind, rc);
    return rc;
}

cudaError_t __wrap_cudaLaunchKernel(
    void const* func, dim3 grid, dim3 block, void** args, std::size_t bytes, cudaStream_t stream) {
    auto const rc = __real_cudaLaunchKernel(func, grid, block, args, bytes, stream);
    if (stats.active && rc == cudaSuccess)
        ++stats.launches;
    return rc;
}

cudaError_t __wrap_cudaGraphLaunch(cudaGraphExec_t graph, cudaStream_t stream) {
    auto const rc = __real_cudaGraphLaunch(graph, stream);
    if (stats.active && rc == cudaSuccess)
        ++stats.graphs;
    return rc;
}
}    // extern "C"

void startProbe() {
    using namespace astro_cuda::hydro;
    stats = Stats{};
    stats.batches = completedBatches();
    stats.limits = completedLimits();
    stats.mortars = completedMortars();
    stats.active = true;
}

void endProbe(char const* kernel, int side) {
    using namespace astro_cuda::hydro;
    stats.active = false;
    if (!stats.allocations || (!stats.launches && !stats.graphs))
        throw std::runtime_error("Missing CUDA runtime probe events. Check linker interception");
    std::fprintf(stderr, "PROBE,%s,%d,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu\n", kernel, side,
        stats.launches, stats.graphs, stats.copies, stats.copied, stats.allocations, stats.peak,
        stats.live, completedBatches() - stats.batches, completedLimits() - stats.limits,
        completedMortars() - stats.mortars);
}
#endif
