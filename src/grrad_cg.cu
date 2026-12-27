#include <cmath>
#include <cstddef>
#include <memory>
#include <vector>

#include "grrad_cg.hpp"
#include "grrad_device.cuh"

namespace grrad::detail {
namespace {

using std::size_t;
constexpr unsigned threads = 128;

template <bool product>
__global__ void measure(DiffusionGrid grid, Row const *row, double const *r,
    double const *p, double *ap, Norm *partial) {
    __shared__ Norm sums[threads];
    unsigned const j = threadIdx.x;
    size_t const i = blockIdx.x * threads + j;
    Norm v{};
    if (i < grid.count) {
        if (product) {
            ap[i] = row[i].apply(grid, i, p);
            v.product = p[i] * ap[i];
        } else {
            ap[i] = r[i] / row[i].diagonal;
            v.product = r[i] * ap[i];
            v.residual = isfinite(r[i]) ? fabs(r[i]) : INFINITY;
        }
    }
    sums[j] = v;
    for (unsigned s = threads / 2; s; s >>= 1) {
        __syncthreads();
        if (j < s) {
            sums[j].product += sums[j + s].product;
            sums[j].residual = fmax(sums[j].residual, sums[j + s].residual);
        }
    }
    if (!j) partial[blockIdx.x] = sums[0];
}

__global__ void direction(DiffusionGrid grid, double beta, double *p, double const *ap, double *traces) {
    size_t const i = blockIdx.x * threads + threadIdx.x;
    if (i >= grid.count) return;
    double const value = beta == 0 ? ap[i] : fma(beta, p[i], ap[i]);
    p[i] = value;
    if (grid.split) {
        auto const j = i / grid.n[0];
        if (i % grid.n[0] == 0) traces[j] = value;
        if (i % grid.n[0] == grid.n[0] - 1) traces[grid.count / grid.n[0] + j] = value;
    }
}

__global__ void correction(size_t n, double alpha, double const *p, double const *ap,
    double *x, double *r) {
    size_t const i = blockIdx.x * threads + threadIdx.x;
    if (i < n) {
        x[i] = fma(alpha, p[i], x[i]);
        r[i] -= alpha * ap[i];
    }
}

} // namespace

struct DeviceCG::Storage {
    DiffusionGrid g;
    size_t blocks, boundary;
    DeviceArray<Row> rows;
    DeviceArray<double> x, r, p, ap, trace;
    DeviceArray<Norm> partial;
    std::vector<Norm> host;

    Storage(DiffusionGrid grid, Row const *a, double const *solution, double const *rhs)
      : g(grid), blocks((g.count + threads - 1) / threads),
        boundary(g.split ? 2 * (g.count / g.n[0]) : 0), rows(g.count, a),
        x(g.count, solution), r(g.count, rhs), p(g.count + boundary), ap(g.count),
        trace(boundary), partial(blocks), host(blocks) {}

    template <bool product>
    Norm reduction() {
        measure<product><<<blocks, threads>>>(g, rows.get(), r.get(), p.get(), ap.get(), partial.get());
        checkCuda(cudaGetLastError());
        partial.read(host.data());
        Norm result{};
        for (Norm const &v : host) {
            result.residual = fmax(result.residual, v.residual);
            result.product += v.product;
        }
        return result;
    }
};

DeviceCG::DeviceCG(DiffusionGrid g, Row const *a, double const *x, double const *r)
  : data(std::make_unique<Storage>(g, a, x, r)) {}
DeviceCG::~DeviceCG() = default;
Norm DeviceCG::norm() { return data->reduction<false>(); }

void DeviceCG::search(double beta, double *traces) {
    auto &s = *data;
    direction<<<s.blocks, threads>>>(s.g, beta, s.p.get(), s.ap.get(), s.trace.get());
    checkCuda(cudaGetLastError());
    if (s.boundary) s.trace.read(traces);
}

double DeviceCG::apply(double const *halo) {
    auto &s = *data;
    if (s.boundary) {
        checkCuda(cudaMemcpy(s.p.get() + s.g.count, halo, s.boundary * sizeof(double), cudaMemcpyHostToDevice));
    }
    return s.reduction<true>().product;
}

void DeviceCG::update(double alpha) {
    auto &s = *data;
    correction<<<s.blocks, threads>>>(s.g.count, alpha, s.p.get(), s.ap.get(), s.x.get(), s.r.get());
    checkCuda(cudaGetLastError());
    // HPX can resume the next iteration on another OS thread and stream.
    checkCuda(cudaStreamSynchronize(nullptr));
}

void DeviceCG::finish(double *x) { data->x.read(x); }

} // namespace grrad::detail
