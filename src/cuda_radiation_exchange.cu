#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <memory>
#include <type_traits>
#include <vector>

#include <cuda_runtime.h>

#ifdef OCTOII_AUDIT_SLAB_EXCHANGE
#include "../benchmark/cuda_radiation_exchange/audit.hpp"
#endif
#include "cuda_common.hpp"
#include "cuda_radiation_exchange.hpp"
#include "cuda_radiation_exchange_detail.hpp"

namespace astro_cuda {
namespace {

struct Coefficients {
    double c, c2, unit, ratio, kappa, chi, scattering, temperature, emission;
};

bool prepare(SlabExchange const &p, Coefficients &a) {
    auto const op = p.opacity;
    if (op.marshak || !(p.c > 0 && p.amu > 0 && p.kB > 0 && p.aR > 0 && p.mu > 0 &&
            p.gamma > 1 && p.ratio >= 1 && p.dt > 0 && op.kappa >= 0 &&
            op.chi >= op.scattering && op.scattering >= 0 && (op.kappa || op.chi)) ||
        !std::isfinite(p.c) || !std::isfinite(p.amu) || !std::isfinite(p.kB) ||
        !std::isfinite(p.aR) || !std::isfinite(p.mu) || !std::isfinite(p.gamma) ||
        !std::isfinite(p.ratio) || !std::isfinite(p.dt) || !std::isfinite(op.kappa) ||
        !std::isfinite(op.chi))
        return false;
    double const c2 = p.c * p.c;
    double const cdt = p.c * p.dt / p.ratio;
    double const unit = c2 / p.ratio;
    if (!(unit > 0 && cdt > 0 && std::isfinite(c2) && std::isfinite(cdt))) return false;
    a = {p.c, c2, unit, p.ratio, op.kappa * cdt, op.chi * cdt, op.scattering * cdt,
        (p.gamma - 1) * p.mu * p.amu / p.kB * c2, p.aR / unit};
    return std::isfinite(a.kappa) && std::isfinite(a.chi) && std::isfinite(a.temperature) &&
        std::isfinite(a.emission);
}

// Use the same equation and storage conversions as solveImplicitRadiationStage.
// Cold stationary roots, cone repair and exceptional trials stay on the host.
__device__ bool moving(SlabCell &cell, Coefficients const &a) {
    double moments[2];
    static_assert(sizeof(moments) == sizeof(cell.u));
    memcpy(moments, &cell.u, sizeof(moments));
    double const e = moments[0], h = moments[1];
    m1_implicit::ImplicitEqs eq;
    eq.er0 = e / a.unit;
    eq.f0[0] = h / a.unit;
    eq.beta0[0] = cell.mx / a.c;
    double const b2 = eq.beta0[0] * eq.beta0[0];
    eq.eps0 = (cell.gas - 0.5 * a.c2 * b2) / a.c2;
    if (!(eq.er0 > 0 && eq.eps0 > 0 && isfinite(eq.eps0) && b2 < 1 &&
            eq.beta0[0] != 0 && m1_implicit::causal(eq.er0, eq.f0)))
        return false;

    eq.kappa = a.kappa;
    eq.chi = a.chi;
    eq.tempFactor = a.temperature;
    eq.emission = a.emission;
    eq.boundFluxMean(a.scattering, b2);
    m1_implicit::Trial y;
    if (eq.solve(y, b2) < 0 || !(y.Er > 0 && y.eps > 0 && isfinite(y.eps) &&
            m1_implicit::causal(y.Er, y.F)))
        return false;

    double const nextE = y.Er == eq.er0 ? e : y.Er * a.unit;
    double const nextH = y.F[0] == eq.f0[0] ? h : y.F[0] * a.unit;
    if (!(nextE > 0 && isfinite(nextE) && fabs(nextH) <= nextE)) return false;
    double const mx = cell.mx + a.ratio * (h - nextH) / a.c;
    double const gas = cell.gas + a.ratio * (e - nextE);
    if (!(fabs(mx) < a.c && isfinite(gas) && gas > .5 * mx * mx)) return false;
    cell = {{nextE, nextH}, gas, mx};
    return true;
}

__global__ void solveSlab(SlabCell *cells, std::size_t count, Coefficients a) {
    std::size_t const i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= count) return;
    SlabCell cell = cells[i];
    // Gas energy must be strictly positive. Reserve zero as a rejection
    // marker in the trial only, avoiding an atomic and a status transfer.
    if (!moving(cell, a)) cell.gas = 0;
    cells[i] = cell;
}

}    // namespace

struct SlabWorkspace::Storage {
    int device;
    Buffer<SlabCell> deviceCells;
    std::vector<SlabCell> trial;

    explicit Storage(int index) : device(index) {}
};

SlabWorkspace::SlabWorkspace() = default;
SlabWorkspace::~SlabWorkspace() = default;

bool SlabWorkspace::exchange(std::vector<SlabCell> &cells, SlabExchange const &p) {
    static_assert(std::is_trivially_copyable_v<SlabCell> && sizeof(SlabCell) == 4 * sizeof(double));
    auto const count = cells.size();
    if (count > std::size_t(std::numeric_limits<int>::max()) || !enabled(count)) return false;
    Coefficients a;
    if (!prepare(p, a)) return false;
    int const device = deviceIndex();
    if (!storage_ || storage_->device != device)
        storage_ = std::make_unique<Storage>(device);
    auto &s = *storage_;
    s.trial.resize(count);
#ifdef OCTOII_AUDIT_SLAB_EXCHANGE
    SlabAudit audit;
#endif
    s.deviceCells.upload(cells.data(), count);
    constexpr unsigned threads = 128;
    unsigned const blocks = (count + threads - 1) / threads;
#ifdef OCTOII_AUDIT_SLAB_EXCHANGE
    audit.start();
#endif
    solveSlab<<<blocks, threads>>>(s.deviceCells.data(), count, a);
#ifdef OCTOII_AUDIT_SLAB_EXCHANGE
    audit.stop();
#endif
    check(cudaGetLastError(), "M1 slab implicit exchange");
    s.deviceCells.download(s.trial.data(), count);
#ifdef OCTOII_AUDIT_SLAB_EXCHANGE
    audit.report(reinterpret_cast<void const *>(solveSlab), s.trial.data(), count);
#endif
    for (auto const &cell : s.trial) {
        if (!(cell.gas > 0)) return false;
    }
    cells.swap(s.trial);
    return true;
}

}    // namespace astro_cuda
