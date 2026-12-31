#include <cstdio>

#include <cuda_runtime.h>

#include "physical_constants.hpp"

namespace {
using P = PhysicalConstants;
struct Sample {
    double charge, radiation, thomson;
    float speed, boltzmann, field;
};

__global__ void readConstants(Sample *out) {
    *out = {P::elementaryCharge<double>(), P::radiationConstant<double>(), P::thomsonCrossSection<double>(),
        P::speedOfLight<float>(), P::boltzmann<float>(), P::criticalMagneticField<float>()};
}
}

int main() {
    int count = 0;
    auto const status = cudaGetDeviceCount(&count);
    if (status == cudaErrorNoDevice || status == cudaErrorInsufficientDriver ||
        (status == cudaSuccess && count == 0))
        return 77;
    Sample *device = nullptr;
    if (status != cudaSuccess || cudaMalloc(&device, sizeof(Sample)) != cudaSuccess)
        return 1;

    readConstants<<<1, 1>>>(device);
    Sample gpu{};
    auto const copied = cudaMemcpy(&gpu, device, sizeof(Sample), cudaMemcpyDeviceToHost);
    auto const freed = cudaFree(device);
    if (copied != cudaSuccess || freed != cudaSuccess)
        return 1;

    constexpr Sample host{P::elementaryCharge<double>(), P::radiationConstant<double>(), P::thomsonCrossSection<double>(),
        P::speedOfLight<float>(), P::boltzmann<float>(), P::criticalMagneticField<float>()};
    if (gpu.charge == host.charge && gpu.radiation == host.radiation && gpu.thomson == host.thomson &&
        gpu.speed == host.speed && gpu.boltzmann == host.boltzmann && gpu.field == host.field)
        return 0;
    std::fputs("Host and CUDA physical constants differ\n", stderr);
    return 1;
}
