// Observe explicit runtime API requests, separate from the timed binary.
#include <cstdlib>

#include <cuda_runtime.h>

#include "wrap.hpp"

Audit audit;
namespace {
struct Item {
    void *p;
    std::size_t n;
};
Item items[32]{};
}    // namespace

extern "C" cudaError_t __real_cudaMalloc(void **, std::size_t);
extern "C" cudaError_t __real_cudaFree(void *);
extern "C" cudaError_t __real_cudaMemcpy(void *, void const *, std::size_t, cudaMemcpyKind);
extern "C" cudaError_t __real_cudaGetDevice(int *);

extern "C" cudaError_t __wrap_cudaMalloc(void **p, std::size_t n) {
    if (audit.failedAllocation && !--audit.failedAllocation)
        return cudaErrorMemoryAllocation;
    auto const e = __real_cudaMalloc(p, n);
    if (e != cudaSuccess)
        return e;
    for (auto &item : items) {
        if (!item.p) {
            item = {*p, n};
            ++audit.allocations;
            audit.bytes += n;
            if (audit.bytes > audit.peak)
                audit.peak = audit.bytes;
            return e;
        }
    }
    std::abort();
}
extern "C" cudaError_t __wrap_cudaFree(void *p) {
    auto const e = __real_cudaFree(p);
    if (e != cudaSuccess || !p)
        return e;
    for (auto &item : items) {
        if (item.p == p) {
            ++audit.frees;
            audit.bytes -= item.n;
            item = {};
            return e;
        }
    }
    std::abort();
}
extern "C" cudaError_t __wrap_cudaMemcpy(void *dst, void const *src, std::size_t n, cudaMemcpyKind kind) {
    if (audit.failedCopy && !--audit.failedCopy)
        return cudaErrorInvalidValue;
    return __real_cudaMemcpy(dst, src, n, kind);
}
extern "C" cudaError_t __wrap_cudaGetDevice(int *p) {
    auto const e = __real_cudaGetDevice(p);
    if (e == cudaSuccess)
        *p += audit.shift;
    return e;
}
extern "C" cudaError_t __real_cudaMemcpy3D(cudaMemcpy3DParms const *);
extern "C" cudaError_t __real_cudaMemset(void *, int, std::size_t);

extern "C" cudaError_t __wrap_cudaMemcpy3D(cudaMemcpy3DParms const *params) {
    if (audit.failedCopy && !--audit.failedCopy)
        return cudaErrorInvalidValue;
    return __real_cudaMemcpy3D(params);
}
extern "C" cudaError_t __wrap_cudaMemset(void *ptr, int value, std::size_t n) {
    if (audit.failedReset && !--audit.failedReset)
        return cudaErrorInvalidValue;
    return __real_cudaMemset(ptr, value, n);
}
