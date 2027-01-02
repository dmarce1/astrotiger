// Periodic finite-volume transport on a lab-frame speed shell.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include <cuda_runtime.h>

#include "grrad_cuda_entropy.cuh"
#include "grrad_cuda_stream.hpp"
#include "grrad_device.hpp"
#include "lepton_faces.hpp"

namespace grrad::gpu::lepton_detail {
namespace {

struct Shell {
    double u[4];
};
static_assert(sizeof(Shell) == 4 * sizeof(double));

// Fixed-speed Levermore pressure in the cancellation-free form used by
// radiation::leptons::upwind. A vacuum cell supplies no face flux.
__device__ Shell upwind(Shell a, int d, double sign) {
    double *u = a.u;
    if (u[0] == 0) {
        return {};
    }
    double const n = u[0], x = u[1] / n, y = u[2] / n, z = u[3] / n;
    double const root = sqrt(fmax(1., 4 - 3 * (x * x + y * y + z * z)));
    double const longitudinal = sign * (3 / (2 + root)) * (u[1 + d] / n);
    u[0] += sign * u[1 + d];
    for (int f = 1; f < 4; ++f) {
        u[f] += longitudinal * u[f];
    }
    u[d + 1] += sign * n * ((root - 1) / 3);
    return a;
}

__global__ void stream(Shell const *initial, Shell *next, std::size_t count, std::size_t width,
    int dimensions, double courant) {
    double const center = fmax(0., 1 - dimensions * courant);
    for (std::size_t i = blockIdx.x * blockDim.x + threadIdx.x; i < count;
            i += gridDim.x * blockDim.x) {
        Shell a = initial[i];
        for (double &v : a.u) {
            v *= center;
        }
        std::size_t stride = 1;
        for (int d = dimensions - 1; d >= 0; --d) {
            auto const x = i / stride % width;
            auto const lo = x ? i - stride : i + (width - 1) * stride;
            auto const hi = x + 1 < width ? i + stride : i - (width - 1) * stride;
            auto left = initial[lo], right = initial[hi];
            double const leftWeight = radiation::leptons::prepareFace(left.u, courant);
            double const rightWeight = radiation::leptons::prepareFace(right.u, courant);
            left = upwind(left, d, 1.);
            right = upwind(right, d, -1.);
            for (int f = 0; f < 4; ++f) {
                a.u[f] += radiation::leptons::weightedPair(
                    leftWeight, rightWeight, left.u[f], right.u[f]);
            }
            stride *= width;
        }
        next[i] = a;
    }
}

} // namespace

void sweep(void const *initial, void *next, std::size_t count, std::size_t width,
    int dimensions, double courant) {
    grrad::detail::DeviceArray<Shell> before(count, static_cast<Shell const *>(initial));
    grrad::detail::DeviceArray<Shell> after(count);
    unsigned const blocks = unsigned(std::min<std::size_t>(65535, (count + 127) / 128));
    stream<<<blocks, 128>>>(before.get(), after.get(), count, width, dimensions, courant);
    grrad::detail::checkCuda(cudaGetLastError());
    after.read(static_cast<Shell *>(next));
}

namespace {

using namespace moments;

// Store only the missing moments. Each warp solves for one shell and
// integrates all its outgoing fluxes with the same antipodal quadrature.
template <int rank>
__global__ void closeShell(double const *initial, double *flux, int dimensions,
    Sample const *samples, int half, unsigned *failure) {
    constexpr int fields = (rank + 1) * (rank + 1), first = rank * rank;
    __shared__ entropy::Fit<rank> fit;
    __shared__ entropy::Mode mode;
    int const lane = threadIdx.x;
    auto const *u = initial + std::size_t(blockIdx.x) * fields;
    auto const status = fit.invert(u, samples, half, fit.shared, mode);
    if (status != entropy::success) {
        if (!lane) {
            atomicMax(failure, unsigned(status));
        }
        return;
    }
    __syncwarp();
    double value[3]{};
    if (mode == entropy::Mode::interior) {
        for (int base = 0; base < half; base += 32) {
            int const count = min(half - base, 32);
            if (lane < count) {
                fit.pair(samples[base + lane], lane);
            }
            __syncwarp();
            if (lane < fields - first) {
                for (int q = 0; q < count; ++q) {
                    auto const &p = fit.mass[q];
                    double const m = fit.table[first + lane][q] * (rank % 2 ? p.even : p.odd);
                    for (int d = 0; d < dimensions; ++d) {
                        value[d] += m * fit.table[1 + d][q];
                    }
                }
            }
            __syncwarp();
        }
    }
    if (lane < fields - first) {
        for (int d = 0; d < dimensions; ++d) {
            flux[(std::size_t(blockIdx.x) * dimensions + d) * (fields - first) + lane] =
                mode == entropy::Mode::beam ? u[first + lane] * fit.shared[d] : u[0] * value[d];
        }
    }
}

// For degrees below rank the next moment is already present. Independent
// monomials have at most one power of z. Eliminate z² using the unit trace.
__device__ double shellFlux(double const *u, double const *top, int rank, int d, int f) {
    if (f >= rank * rank) {
        return top[f - rank * rank];
    }
    int const l = f >= 9 ? 3 : f >= 4 ? 2 : f > 0 ? 1 : 0;
    int const j = f - l * l, base = (l + 1) * (l + 1);
    if (d == 0 || j == 0) {
        return u[base + j + d];
    }
    if (d == 1 || j % 2) {
        return u[base + j + d + 1];
    }
    int const reduced = j == 2 ? 0 : j - 3;
    return u[(l - 1) * (l - 1) + reduced] - u[base + reduced] - u[base + j + 1];
}

__global__ void gather(double const *initial, double *next, std::size_t count, std::size_t width,
    int dimensions, int rank, double courant, double const *flux) {
    int const fields = (rank + 1) * (rank + 1);
    double const center = fmax(0., 1 - dimensions * courant);
    for (std::size_t k = blockIdx.x * blockDim.x + threadIdx.x; k < count * fields;
            k += gridDim.x * blockDim.x) {
        int const f = k % fields;
        std::size_t const i = k / fields;
        double value = center * initial[k];
        std::size_t stride = 1;
        for (int d = dimensions - 1; d >= 0; --d) {
            auto const x = i / stride % width;
            auto const lo = x ? i - stride : i + (width - 1) * stride;
            auto const hi = x + 1 < width ? i + stride : i - (width - 1) * stride;
            auto const upwind = [&](std::size_t j, double sign) {
                auto const *u = initial + j * fields;
                auto const *top = flux + (j * dimensions + d) * (2 * rank + 1);
                double const signedFlux = sign * shellFlux(u, top, rank, d, f);
                return radiation::leptons::weightedFace(u[f], signedFlux, courant);
            };
            value += upwind(lo, 1.);
            value += upwind(hi, -1.);
            stride *= width;
        }
        next[k] = value;
    }
}

} // namespace

void advect(void const *initial, void *next, std::size_t count, std::size_t width,
    int dimensions, int rank, double courant, moments::Sample const *samples, int half) {
    using grrad::detail::checkCuda;
    using grrad::detail::DeviceArray;
    std::size_t const size = count * (rank + 1) * (rank + 1);
    DeviceArray<double> before(size, static_cast<double const *>(initial)), after(size);
    DeviceArray<double> flux(count * dimensions * (2 * rank + 1));
    DeviceArray<moments::Sample> angles(half, samples);
    DeviceArray<unsigned> failure(1);
    checkCuda(cudaMemset(failure.get(), 0, sizeof(unsigned)));
    switch (rank) {
    case 2:
        closeShell<2><<<count, 32>>>(before.get(), flux.get(), dimensions, angles.get(), half, failure.get());
        break;
    case 3:
        closeShell<3><<<count, 32>>>(before.get(), flux.get(), dimensions, angles.get(), half, failure.get());
        break;
    case 4:
        closeShell<4><<<count, 32>>>(before.get(), flux.get(), dimensions, angles.get(), half, failure.get());
        break;
    default:
        throw std::invalid_argument("Unsupported CUDA lepton angular order");
    }
    checkCuda(cudaGetLastError());
    unsigned status;
    failure.read(&status);
    if (status) {
        throw std::domain_error("Unresolved CUDA lepton moments");
    }
    unsigned const blocks = unsigned(std::min<std::size_t>(65535, (size + 127) / 128));
    gather<<<blocks, 128>>>(before.get(), after.get(), count, width, dimensions, rank, courant, flux.get());
    checkCuda(cudaGetLastError());
    after.read(static_cast<double *>(next));
}

} // namespace grrad::gpu::lepton_detail
