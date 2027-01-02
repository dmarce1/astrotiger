#include <limits>
#include <stdexcept>

#include <cuda_runtime.h>

#include "grrad_cuda_stage.hpp"
#include "grrad_device.hpp"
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

namespace grrad::gpu {
namespace {

using grrad::detail::checkCuda;
using grrad::detail::DeviceArray;
using grrad::detail::Grid;

// HPX may resume the stage on another worker after the collective.
struct DeviceScope {
    int previous;
    bool changed;

    explicit DeviceScope(int device) {
        checkCuda(cudaGetDevice(&previous));
        changed = previous != device;
        if (changed) checkCuda(cudaSetDevice(device));
    }
    ~DeviceScope() {
        if (changed) cudaSetDevice(previous);
    }
};

__global__ void normalFlux(Grid grid, double const *flux, double *trace) {
    auto const width = grid.width();
    auto const n = 2 * grid.plane() * width;
    for (std::size_t i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x) {
        auto const point = grid.tracePoint(i / width);
        auto const k = i % width;
        trace[i] = flux[3 * (point * width + k / grid.fields * grid.fields) + k % grid.fields];
    }
}

} // namespace

void ResidentStage::allocate(std::size_t fields, bool grouped) {
    if (data) throw std::logic_error("CUDA radiation stage already allocated");
    std::size_t const stride = grouped ? 6 : 4;
    if (fields > std::numeric_limits<std::size_t>::max() / sizeof(double) / stride)
        throw std::length_error("CUDA radiation stage too large");
    checkCuda(cudaGetDevice(&device));
    checkCuda(cudaMalloc(&data, fields * stride * sizeof(double)));
    size = fields;
    spectral = grouped;
}

ResidentStage::~ResidentStage() {
    if (!data) return;
    int previous;
    bool const changed = cudaGetDevice(&previous) == cudaSuccess && previous != device;
    if (changed) cudaSetDevice(device);
    cudaFree(data);
    if (changed) cudaSetDevice(previous);
}

void ResidentStage::copyFaces(Grid const &grid, double *traces) const {
    auto const rows = 2 * grid.plane(), width = grid.width();
    DeviceArray<double> packed(rows * width);
    normalFlux<<<(rows * width + 127) / 128, 128>>>(grid, slice(0).flux, packed.get());
    checkCuda(cudaGetLastError());
    // The state already lives on the host. Fill only the flux half of each
    // HPX record, preserving the existing two-sided trace layout.
    auto const pitch = width * sizeof(double);
    checkCuda(cudaMemcpy2D(traces + width, 2 * pitch, packed.get(), pitch, pitch, rows,
        cudaMemcpyDeviceToHost));
}

void ResidentStage::apply(Grid const &grid, double const *input, double const *halo,
    grrad::detail::Projection const *projection, grrad::detail::EdgeWeights const *edge, double *result) {
    DeviceScope const scope(device);
    DeviceArray<double> u(size, input);
    DeviceArray<double> exterior(grid.split ? 4 * grid.plane() * grid.width() : 0, halo);
    DeviceArray<grrad::detail::Projection> project(spectral ? grid.points : 0, projection);
    DeviceArray<grrad::detail::EdgeWeights> weights(grid.bands - 1, edge);
    auto const values = slice(0);
    grrad::detail::Fields const fields{u.get(), values.flux, values.rhs, exterior.get(),
        values.positive, values.negative, project.get(), weights.get()};
    // rate reads only its own rhs entry. All neighbor reads use other arrays.
    grrad::detail::stencil<<<(size + 127) / 128, 128>>>(grid, fields, values.rhs);
    checkCuda(cudaGetLastError());
    checkCuda(cudaMemcpy(result, values.rhs, size * sizeof(double), cudaMemcpyDeviceToHost));
}

} // namespace grrad::gpu
