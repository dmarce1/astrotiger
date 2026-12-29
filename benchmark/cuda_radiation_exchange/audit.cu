// Optional link wrappers for an isolated native radiation_m1 audit build.
// Only H2D -> one launch -> D2H on the very same pointer is a candidate.
// No wrappers in the timed production binary.
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include <cuda_runtime.h>

namespace {

void checked(cudaError_t rc) {
    if (rc != cudaSuccess) {
        std::fprintf(stderr, "slab audit failed (%s)\n", cudaGetErrorString(rc));
        std::abort();
    }
}

struct Probe {
    void *buffer = nullptr;
    std::size_t bytes = 0;
    cudaEvent_t start{}, stop{};
    void const *function = nullptr;
    unsigned launches = 0;

    void release() {
        if (start) checked(cudaEventDestroy(start));
        if (stop) checked(cudaEventDestroy(stop));
        start = stop = nullptr;
    }
};

thread_local Probe probe;

}    // namespace

extern "C" cudaError_t __real_cudaMemcpy(void *, void const *, std::size_t, cudaMemcpyKind);
extern "C" cudaError_t __real_cudaLaunchKernel(
    void const *, dim3, dim3, void **, std::size_t, cudaStream_t);

extern "C" cudaError_t __wrap_cudaLaunchKernel(void const *f, dim3 grid, dim3 block,
    void **args, std::size_t shared, cudaStream_t stream) {
    auto &p = probe;
    if (!p.buffer || p.launches++ > 0)
        return __real_cudaLaunchKernel(f, grid, block, args, shared, stream);
    p.function = f;
    checked(cudaEventRecord(p.start, stream));
    auto const rc = __real_cudaLaunchKernel(f, grid, block, args, shared, stream);
    if (rc == cudaSuccess) checked(cudaEventRecord(p.stop, stream));
    return rc;
}

extern "C" cudaError_t __wrap_cudaMemcpy(
    void *dst, void const *src, std::size_t bytes, cudaMemcpyKind kind) {
    auto const rc = __real_cudaMemcpy(dst, src, bytes, kind);
    if (rc != cudaSuccess) return rc;
    auto &p = probe;
    if (kind == cudaMemcpyHostToDevice && bytes && bytes % 32 == 0) {
        p.release();
        p.buffer = dst;
        p.bytes = bytes;
        p.launches = 0;
        checked(cudaEventCreate(&p.start));
        checked(cudaEventCreate(&p.stop));
    } else if (kind == cudaMemcpyDeviceToHost && src == p.buffer && bytes == p.bytes &&
        p.launches == 1) {
        checked(cudaEventSynchronize(p.stop));
        float ms;
        checked(cudaEventElapsedTime(&ms, p.start, p.stop));
        cudaFuncAttributes attrs{};
        checked(cudaFuncGetAttributes(&attrs, p.function));
        std::size_t rejected = 0;
        auto const *raw = static_cast<unsigned char const *>(dst);
        for (std::size_t offset = 16; offset < bytes; offset += 32) {
            double gas;
            std::memcpy(&gas, raw + offset, sizeof(gas));
            rejected += !(gas > 0);
        }
        std::fprintf(stderr, "slab_audit h2d=%zu d2h=%zu rejected=%zu kernel_ms=%.9g "
            "registers=%d local_bytes=%zu shared_bytes=%zu\n", p.bytes, bytes, rejected,
            double(ms), attrs.numRegs, attrs.localSizeBytes, attrs.sharedSizeBytes);
        p.release();
        p.buffer = nullptr;
    }
    return rc;
}
