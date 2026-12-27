// Compare lane zero to the original device fmin scan, including the sign of zero.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>

#include <cuda_runtime.h>

#include "cuda_hydro_limiter.cuh"

namespace {

constexpr int cases = 14;

__device__ double input(int sample, int lane, int index) {
    bool const here = lane == index;
    double const nan = __longlong_as_double(0x7ff8000000000001LL + lane);
    switch (sample) {
    case 0: return here ? -1. : 2.;
    case 1: return nan;
    case 2: return here ? 1. : nan;
    case 3: return here ? -0. : 0.;
    case 4: return here ? 0. : -0.;
    case 5: return here ? -INFINITY : 0.;
    case 6: return here ? nan : INFINITY;
    case 7: return here ? nan : lane + 1.;
    case 8: return here ? -0. : nan;
    case 9: return here ? 0. : nan;
    case 10: return here ? 0x1.fffffffffffffp-27 : 0x1p-26;
    case 11: return here ? 0x1p-26 : 0x1.0000000000001p-26;
    case 12: return here ? 0x1.9999999999999p-4 : .1;
    default: return here ? .1 : 0x1.999999999999bp-4;
    }
}

template <int controls>
__global__ void compare(int *errors) {
    int const lane = threadIdx.x;
    int const index = blockIdx.x % controls;
    int const sample = blockIdx.x / controls;
    __shared__ double values[controls];
    double result = 0;
    if (lane < controls) {
        double const x = input(sample, lane, index);
        values[lane] = x;
        result = astro_cuda::hydro::limiter::controlMinimum<controls>(x, lane);
    }
    __syncthreads();
    if (lane == 0) {
        double reference = values[0];
        for (int i = 1; i < controls; ++i)
            reference = fmin(reference, values[i]);
        if (__double_as_longlong(reference) != __double_as_longlong(result) ||
            (sample == 1 && !isnan(result))) {
            printf("N=%d threads=%u sample=%d index=%d expected=%a got=%a\n",
                controls, blockDim.x, sample, index, reference, result);
            atomicAdd(errors, 1);
        }
    }
}

void check(cudaError_t status) {
    if (status != cudaSuccess) {
        std::fprintf(stderr, "%s\n", cudaGetErrorString(status));
        std::exit(1);
    }
}

}    // namespace

int main() {
    int *errors;
    check(cudaMalloc(&errors, sizeof(int)));
    check(cudaMemset(errors, 0, sizeof(int)));
    for (int threads : {9, 24, 30, 32, 64}) {
        compare<9><<<9 * cases, threads>>>(errors);
        check(cudaGetLastError());
    }
    for (int threads : {27, 32, 60, 64}) {
        compare<27><<<27 * cases, threads>>>(errors);
        check(cudaGetLastError());
    }
    int count;
    check(cudaMemcpy(&count, errors, sizeof(int), cudaMemcpyDeviceToHost));
    check(cudaFree(errors));
    std::printf("9 controls %d cases, 27 controls %d cases, %d mismatches\n",
        9 * cases * 5, 27 * cases * 4, count);
    return count != 0;
}
