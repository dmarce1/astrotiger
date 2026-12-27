#include "grrad_device.cuh"
#include "grrad_stencil.hpp"

namespace grrad::gpu {

bool available() noexcept {
    int n = 0;
    return cudaGetDeviceCount(&n) == cudaSuccess && n > 0;
}

} // namespace grrad::gpu

namespace grrad::detail {
namespace {

__global__ void stencil(Grid grid, Fields fields, double *result) {
    size_t const n = grid.points * grid.width();
    for (size_t i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x) {
        result[i] = fields.rate(grid, i);
    }
}

} // namespace

void launchStencil(Grid const &g, Fields const &f, double *result) {
    auto const n = g.width() * g.points;
    DeviceArray<double> u(n, f.u), flux(3 * n, f.flux), rhs(n, f.rhs), out(n);
    DeviceArray<double> halo(g.split ? 4 * g.plane() * g.width() : 0, f.halo);
    DeviceArray<double> blue(g.bands > 1 ? n : 0, f.blue), red(g.bands > 1 ? n : 0, f.red);
    DeviceArray<Projection> projection(g.bands > 1 ? g.points : 0, f.projection);
    DeviceArray<EdgeWeights> edges(g.bands - 1, f.edge);
    Fields const fields{u.get(), flux.get(), rhs.get(), halo.get(), blue.get(), red.get(),
        projection.get(), edges.get()};
    stencil<<<(n + 127) / 128, 128>>>(g, fields, out.get());
    checkCuda(cudaGetLastError());
    out.read(result);
}

} // namespace grrad::detail
