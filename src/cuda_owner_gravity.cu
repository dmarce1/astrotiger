#include <cmath>
#include <cstddef>
#include <memory>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_gravity_heat.cuh"
#include "cuda_owner_gravity.hpp"

namespace astro_cuda::hydro {
namespace {

using State = Modes<3, false>;
constexpr int threads = 128;
int blocks(int n) { return 1 + (n - 1) / threads; }

struct Fit {
    double v[9];
};

__global__ void correct(int n, GravityCenter const *centers, Fit fit, double *g) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n || isnan(centers[i].x[0])) return;
    double r[3];
    for (int d = 0; d < 3; ++d)
        r[d] = centers[i].x[d] - fit.v[d];
    for (int d = 0; d < 3; ++d) {
        int const a = (d + 1) % 3, b = (d + 2) % 3;
        double const spin = fit.v[6 + a] * r[b] - fit.v[6 + b] * r[a];
        g[3 * std::size_t(i) + d] += fit.v[3 + d] + spin;
    }
}

// One writer per DG polynomial. Do not change tracer or density modes.
__global__ void shift(int n, State *cells, double const *g, double dt, double *work,
    double *heat, double *oldPhi, double const *newPhi) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    auto &u = cells[i].value;
    for (int m = 0; m < Basis<3>::modes; ++m) {
        double e = 0;
        for (int d = 0; d < 3; ++d) {
            double const dv = dt * g[3 * std::size_t(i) + d];
            double const dp = u[3][m] * dv;
            e += dv * (u[d][m] + 0.5 * dp);
            u[d][m] += dp;
        }
        u[4][m] += e;
        if (!m) work[i] = heat ? work[i] - e : -e;
    }
    if (heat) {
        heat[i] = reserve(cells[i]);
        oldPhi[i] = 0.5 * (oldPhi[i] + newPhi[i]);
    }
}

enum { deficit = 1, invalid = 2, moved = 4 };
struct Rows {
    int n;
    int const *row, *other, *level;
    double const *energy, *heat;
    double *work;
    int *flags;

    __device__ void checkCell(int i, double delta) const {
        double const next = energy[i] + delta;
        if (!isfinite(next)) atomicOr(flags, invalid);
        else if (delta < 0 && next < energy[i] - heat[i]) atomicOr(flags, deficit);
        work[i] = delta;
    }
};

__global__ void accumulate(Rows r, double const *mid, double const *flux) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= r.n) return;
    double delta = r.work[i];
    for (int k = r.row[i]; k < r.row[i + 1]; ++k)
        delta += flux[k] * (0.5 * (mid[i] - mid[r.other[k]]));
    r.checkCell(i, delta);
}

__global__ void availableHeat(Rows r, double *balance) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < r.n) balance[i] = ldexp(r.heat[i] + r.work[i], -3 * r.level[i]);
}

__device__ double offer(double a, double b) {
    if (a > 0 && b < 0) return fmin(a, -b);
    if (b > 0 && a < 0) return fmin(b, -a);
    return 0;
}

__global__ void budget(Rows r, double const *balance, double *share) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= r.n) return;
    double total = 0;
    for (int k = r.row[i]; k < r.row[i + 1]; ++k)
        total += offer(balance[i], balance[r.other[k]]);
    share[i] = total == 0 ? 0 : fmin(1., fabs(balance[i]) / total);
}

__global__ void borrow(Rows r, double const *balance, double const *share) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= r.n) return;
    double delta = r.work[i];
    for (int k = r.row[i]; k < r.row[i + 1]; ++k) {
        int const j = r.other[k];
        double const amount = offer(balance[i], balance[j]) * fmin(share[i], share[j]);
        double const prior = delta;
        delta += ldexp(balance[i] > 0 ? -amount : amount, 3 * r.level[i]);
        if (prior != delta) atomicOr(r.flags, moved);
    }
    r.checkCell(i, delta);
}

__global__ void finish(int n, double *energy, double const *work) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) energy[i] += work[i];
}

}    // namespace

void correctOwnerGravity(int n, GravityCenter const *centers, double const *fit, double *g) {
    if (!n) return;
    Buffer<GravityCenter> x;
    Buffer<double> a;
    x.upload(centers, n);
    a.upload(g, 3 * std::size_t(n));
    Fit f;
    for (int i = 0; i < 9; ++i) f.v[i] = fit[i];
    correct<<<blocks(n), threads>>>(n, x.data(), f, a.data());
    check(cudaGetLastError(), "HPX Euler gravity fit");
    a.download(g, 3 * std::size_t(n));
}

void kickOwnerGravity(int n, State *cells, double const *g, double dt,
    double *work, double *heat, double *oldPhi, double const *newPhi) {
    if (!n) return;
    Buffer<State> state;
    Buffer<double> acceleration, delta(n), capacity, old, next;
    state.upload(cells, n);
    acceleration.upload(g, 3 * std::size_t(n));
    if (heat) {
        delta.upload(work, n);
        capacity.reserve(n);
        old.upload(oldPhi, n);
        next.upload(newPhi, n);
    }
    shift<<<blocks(n), threads>>>(n, state.data(), acceleration.data(), dt, delta.data(),
        capacity.data(), old.data(), next.data());
    check(cudaGetLastError(), "HPX Euler gravity kick");
    state.download(cells, n);
    delta.download(work, n);
    if (heat) {
        capacity.download(heat, n);
        old.download(oldPhi, n);
    }
}

struct OwnerWork::Impl {
    int n = 0, total = 0;
    Buffer<int> row, other, level, flags;
    Buffer<double> energy, heat, work, balance, share;
    Rows rows() {
        return {n, row.data(), other.data(), level.data(), energy.data(), heat.data(),
            work.data(), flags.data()};
    }
    int status() {
        check(cudaGetLastError(), "HPX Euler work");
        int value;
        flags.download(&value, 1);
        return value;
    }
};

OwnerWork::OwnerWork() : impl_(std::make_unique<Impl>()) {}
OwnerWork::~OwnerWork() = default;

int OwnerWork::start(int n, int total, int const *row, int const *other, double const *transfer,
    double const *mid, double const *energy, double const *heat, double const *work) {
    if (!n) return 0;
    auto &a = *impl_;
    a.n = n;
    a.total = total;
    a.row.upload(row, std::size_t(n) + 1);
    a.other.upload(other, row[n]);
    a.energy.upload(energy, n);
    a.heat.upload(heat, n);
    a.work.upload(work, n);
    int const zero = 0;
    a.flags.upload(&zero, 1);
    a.balance.upload(mid, total);
    Buffer<double> flux;
    flux.upload(transfer, row[n]);
    accumulate<<<blocks(n), threads>>>(a.rows(), a.balance.data(), flux.data());
    return a.status();
}

void OwnerWork::balance(int const *levels, double *out) {
    auto &a = *impl_;
    if (!a.n) return;
    if (!a.level.data()) a.level.upload(levels, a.n);
    availableHeat<<<blocks(a.n), threads>>>(a.rows(), a.balance.data());
    check(cudaGetLastError(), "HPX Euler heat balance");
    a.balance.download(out, a.n);
}

void OwnerWork::offers(double const *balance, double *out) {
    auto &a = *impl_;
    if (!a.n) return;
    a.balance.upload(balance, a.total);
    a.share.reserve(a.total);
    budget<<<blocks(a.n), threads>>>(a.rows(), a.balance.data(), a.share.data());
    check(cudaGetLastError(), "HPX Euler heat budget");
    a.share.download(out, a.n);
}

int OwnerWork::sweep(double const *share) {
    auto &a = *impl_;
    if (!a.n) return 0;
    int const zero = 0;
    a.flags.upload(&zero, 1);
    a.share.upload(share, a.total);
    borrow<<<blocks(a.n), threads>>>(a.rows(), a.balance.data(), a.share.data());
    return a.status();
}

void OwnerWork::commit(double *energy) {
    auto &a = *impl_;
    if (!a.n) return;
    finish<<<blocks(a.n), threads>>>(a.n, a.energy.data(), a.work.data());
    check(cudaGetLastError(), "HPX Euler work commit");
    a.energy.download(energy, a.n);
}

}    // namespace astro_cuda::hydro
