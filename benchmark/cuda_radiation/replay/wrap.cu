#include <cstddef>

#include <cuda_runtime.h>

#include "wrap.hpp"

Audit audit;

extern "C" cudaError_t __real_cudaGraphCreate(cudaGraph_t *, unsigned);
extern "C" cudaError_t __real_cudaGraphAddKernelNode(cudaGraphNode_t *, cudaGraph_t,
    cudaGraphNode_t const *, std::size_t, cudaKernelNodeParams const *);
extern "C" cudaError_t __real_cudaGraphInstantiateWithFlags(cudaGraphExec_t *, cudaGraph_t, unsigned long long);
extern "C" cudaError_t __real_cudaGraphLaunch(cudaGraphExec_t, cudaStream_t);
extern "C" cudaError_t __real_cudaGraphDestroy(cudaGraph_t);
extern "C" cudaError_t __real_cudaGraphExecDestroy(cudaGraphExec_t);
extern "C" cudaError_t __real_cudaLaunchKernel(void const *, dim3, dim3, void **, std::size_t, cudaStream_t);

extern "C" cudaError_t __wrap_cudaGraphCreate(cudaGraph_t *graph, unsigned flags) {
    if (audit.fault == Fault::create)
        return cudaErrorNotSupported;
    std::size_t total;
    cudaMemGetInfo(&audit.before, &total);
    auto const status = __real_cudaGraphCreate(graph, flags);
    audit.graphs += status == cudaSuccess;
    return status;
}
extern "C" cudaError_t __wrap_cudaGraphAddKernelNode(cudaGraphNode_t *p, cudaGraph_t g,
    cudaGraphNode_t const *prev, std::size_t n, cudaKernelNodeParams const *params) {
    if (audit.fault == Fault::node && audit.nodes == 2)
        return cudaErrorNotSupported;
    auto const status = __real_cudaGraphAddKernelNode(p, g, prev, n, params);
    audit.nodes += status == cudaSuccess;
    return status;
}
extern "C" cudaError_t __wrap_cudaGraphInstantiateWithFlags(cudaGraphExec_t *exec, cudaGraph_t graph,
    unsigned long long flags) {
    if (audit.fault == Fault::instantiate)
        return cudaErrorNotSupported;
    auto const status = __real_cudaGraphInstantiateWithFlags(exec, graph, flags);
    audit.instances += status == cudaSuccess;
    return status;
}
extern "C" cudaError_t __wrap_cudaGraphLaunch(cudaGraphExec_t exec, cudaStream_t stream) {
    if (audit.fault == Fault::launch && audit.launches == 1)
        return cudaErrorInvalidValue;
    auto const status = __real_cudaGraphLaunch(exec, stream);
    if (!audit.launches) {
        std::size_t total;
        cudaMemGetInfo(&audit.during, &total);
    }
    audit.launches += status == cudaSuccess;
    return status;
}
extern "C" cudaError_t __wrap_cudaGraphDestroy(cudaGraph_t g) {
    auto const status = __real_cudaGraphDestroy(g);
    audit.destroys += status == cudaSuccess;
    return status;
}
extern "C" cudaError_t __wrap_cudaGraphExecDestroy(cudaGraphExec_t exec) {
    auto const status = __real_cudaGraphExecDestroy(exec);
    audit.releases += status == cudaSuccess;
    return status;
}
extern "C" cudaError_t __wrap_cudaLaunchKernel(void const *f, dim3 grid, dim3 block, void **args,
    std::size_t smem, cudaStream_t stream) {
    ++audit.direct;
    return __real_cudaLaunchKernel(f, grid, block, args, smem, stream);
}
