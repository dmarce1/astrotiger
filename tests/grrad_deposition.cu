#include <cuda_runtime.h>

#include "../src/compton_deposition.hpp"
#include "../src/grrad_device.cuh"

namespace {

struct Band {
    double photon;
};

// Both CUDA layouts use this operator. Pair spectra have contiguous rows
// while Compton histograms interleave the same bin across ray pairs.
__global__ void deposit(double const *energies, int count, double weight, double *out) {
    int const i = threadIdx.x;
    if (i < count) {
        Band const bands[]{{1.}, {4.}, {10.}};
        int a = 0, b = 0;
        radiation::angular::depositPhoton(out + 3 * i, 1, bands, 3, energies[i], weight, a);
        radiation::angular::depositPhoton(out + 3 * count + i, count, bands, 3, energies[i], weight, b);
    }
}

} // namespace

void grradDepositOnDevice(double const *energies, int count, double weight, double *results) {
    using grrad::detail::checkCuda;
    using grrad::detail::DeviceArray;
    DeviceArray<double> input(count, energies), output(6 * count);
    checkCuda(cudaMemset(output.get(), 0, 6 * count * sizeof(double)));
    deposit<<<1, count>>>(input.get(), count, weight, output.get());
    checkCuda(cudaGetLastError());
    output.read(results);
}
