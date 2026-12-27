// Include the real implementation to launch its private validation kernel.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>

#include "cuda_mhd.cu"
#include "check_cases.cuh"

template <int D, int N>
void measureStage(astro_cuda::mhd::Basis<D, N> const &table, int calls, bool ct, int stride) {
    using namespace astro_cuda;
    using namespace astro_cuda::mhd;
    using T = Basis<D, N>;
    int const cells = D == 3 ? 1408 : 4096;
    int const width = ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
    Parameters const p{5./3., 1., 0., {.12, .13, .14}, ct, true};
    std::vector<Geometry<D>> layout(cells);
    std::vector<double> state(cells * width);
    for (int i = 0; i < cells; ++i) {
        layout[i].inverseH = 8.;
        double *u = state.data() + i*width;
        u[0] = .001 * (i % 17);
        u[3*T::modes] = 1.;
        u[3*T::modes+1] = stride && !(i % stride) ? 1.25 : .02;
        u[4*T::modes] = 2. + .1 * (i % 11);
        if (ct)
            u[(8-D)*T::modes] = .00001;
    }
    Buffer<T> basis;
    Buffer<Geometry<D>> geometry;
    Buffer<double> original, data(state.size());
    Buffer<int> failed;
    basis.upload(&table, 1);
    geometry.upload(layout.data(), layout.size());
    original.upload(state.data(), state.size());
    int flag = 0;
    failed.upload(&flag, 1);
    cudaEvent_t start, stop;
    check(cudaEventCreate(&start), "start event");
    check(cudaEventCreate(&stop), "stop event");
    double elapsed = 0;
    for (int i = calls ? -5 : -1; i < calls; ++i) {
        // Limiting modifies its input. Restore it before each timed launch.
        check(cudaMemcpyAsync(data.data(), original.data(), state.size()*sizeof(double),
                  cudaMemcpyDeviceToDevice), "reset");
        if (i >= 0)
            check(cudaEventRecord(start), "start");
        checkStage<D, N><<<cells, T::nodes>>>(basis.data(), geometry.data(), data.data(),
            p, N == 2, failed.data());
        check(cudaGetLastError(), "stage validation");
        if (i >= 0) {
            check(cudaEventRecord(stop), "stop");
            check(cudaEventSynchronize(stop), "wait");
            float ms;
            check(cudaEventElapsedTime(&ms, start, stop), "elapsed");
            elapsed += 1000.*ms;
        }
    }
    check(cudaEventDestroy(start), "destroy start");
    check(cudaEventDestroy(stop), "destroy stop");
    failed.download(&flag, 1);
    if (flag)
        throw std::runtime_error("Failed stage in timing fixture");
    data.download(state.data(), state.size());
    int changed = 0;
    for (int i = 0; i < cells; ++i) {
        double const slope = state[i*width + 3*T::modes+1];
        if (stride && i % stride == 0) {
            if (!(slope > 0. && slope < 1.25))
                throw std::runtime_error("Missed troubled cell");
            ++changed;
        } else if (slope != .02) {
            throw std::runtime_error("Limited smooth cell");
        }
    }
    if (!calls)
        return;
    cudaFuncAttributes attr;
    check(cudaFuncGetAttributes(&attr, checkStage<D, N>), "attributes");
    std::printf("kernel=%d%d count=%d ct=%d stride=%d changed=%d calls=%d us=%.7f "
                "regs=%d shared=%zu local=%zu\n",
        D, N, cells, ct, stride, changed, calls, elapsed/calls,
        attr.numRegs, attr.sharedSizeBytes, attr.localSizeBytes);
}

template void measureStage(astro_cuda::mhd::Basis<2, 2> const &, int, bool, int);
template void measureStage(astro_cuda::mhd::Basis<2, 3> const &, int, bool, int);
template void measureStage(astro_cuda::mhd::Basis<3, 3> const &, int, bool, int);
