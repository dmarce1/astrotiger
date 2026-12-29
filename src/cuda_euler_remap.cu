// Conservative gas remapping between synchronized, periodic Euler batches.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_euler_remap.hpp"
#include "cuda_hydro_limiter.cuh"
#include "cuda_hydro_moments.cuh"

namespace astro_cuda::hydro {
namespace {

using State = Modes<3, false>;
constexpr int modes = Basis<3>::modes;
constexpr int threads = euler_step::threads;

// The periodic zero mode is not bound. Reuse one idle face plane while
// reducing the old gas mass on the unit cube. Keep it for both endpoints.
template <bool final>
__global__ void background(EulerView old, int n, double *partial, double *out) {
    int const t = threadIdx.x;
    double value = 0;
    for (std::size_t i = blockIdx.x * threads + t; i < std::size_t(n); i += gridDim.x * threads) {
        if constexpr (final) {
            value += partial[i];
        } else {
            double const h = old.cells[i].metric->h;
            value += old.state[i].value[3][0] * (h * h * h);
        }
    }
    __shared__ double sums[threads / 32];
    value = euler_step::warpSum(value);
    if (!(t % 32)) sums[t / 32] = value;
    __syncthreads();
    if (!t) {
        double total = 0;
        for (double x : sums) total += x;
        out[blockIdx.x] = total;
    }
}

// The same degree-two Legendre lines and axis order as amr::detail::transfer.
// A zero quadratic index denotes a two-term line. Compile-time indices
// keep all ten coefficients in registers across successive levels.
template <bool coarsen, int a, int b, int c = 0>
__device__ inline void line(double (&v)[modes], double sign) {
    if constexpr (coarsen) {
        if constexpr (c != 0) v[c] = .25 * v[c] + 1.25 * sign * v[b];
        v[b] = .5 * v[b] + 1.5 * sign * v[a];
    } else {
        v[a] += .5 * sign * v[b];
        v[b] *= .5;
        if constexpr (c != 0) {
            v[b] += .75 * sign * v[c];
            v[c] *= .25;
        }
    }
}

template <bool coarsen>
__device__ inline void transfer(double (&v)[modes], EulerDonor const &source, int bit) {
    if constexpr (coarsen) {
        // Apply the child Jacobian before the mass ratios.
        for (double &x : v) x *= .125;
    }
    double const x = source.x & (1 << bit) ? 1. : -1.;
    double const y = source.y & (1 << bit) ? 1. : -1.;
    double const z = source.z & (1 << bit) ? 1. : -1.;
    line<coarsen, 0, 3, 9>(v, x);
    line<coarsen, 1, 7>(v, x);
    line<coarsen, 2, 8>(v, x);
    line<coarsen, 0, 2, 6>(v, y);
    line<coarsen, 1, 5>(v, y);
    line<coarsen, 3, 8>(v, y);
    line<coarsen, 0, 1, 4>(v, z);
    line<coarsen, 2, 5>(v, z);
    line<coarsen, 3, 7>(v, z);
}

// Each block owns one new leaf. Copy a repartition exactly, or descend
// through each child in turn. A refined cell inherits the old potential
// at its own projected density, including the parent's spatial variation.
constexpr int projectionThreads = 64;
__global__ void sample(EulerView old, EulerView next, int const *offsets,
    EulerDonor const *donors, double const *phi, double *work) {
    int const i = blockIdx.x, t = threadIdx.x;
    int const begin = offsets[i], end = offsets[i + 1];
    int const field = t / modes, m = t % modes;
    auto &dest = next.state[i].value;
    if (end - begin == 1) {
        auto const source = donors[begin];
        auto const &input = old.state[source.cell].value;
        if (!source.depth) {
            if (field < State::fields) dest[field][m] = input[field][m];
            if (!t) work[i] = .5 * (input[3][0] - work[next.count]) * phi[source.cell];
        } else if (t < State::fields) {
            double v[modes];
#pragma unroll
            for (int k = 0; k < modes; ++k) v[k] = input[t][k];
            for (int bit = source.depth - 1; bit >= 0; --bit)
                transfer<false>(v, source, bit);
#pragma unroll
            for (int k = 0; k < modes; ++k) dest[t][k] = v[k];
            if (t == 3) work[i] = .5 * (v[0] - work[next.count]) * phi[source.cell];
        }
        return;
    }

    // Restriction is linear down to the final parent's positivity check.
    // Apply the mass adjoint to each donor starting at the lowest bit.
    // Sum eight lanes per field, one per sibling for a single-level change.
    // Binding density, unlike potential, averages with the child volume.
    __shared__ State contributions[8];
    __shared__ double binding[8];
    int const lane = t / 8, f = t % 8;
    if (f < State::fields) {
        double total[modes]{};
        double energy = 0;
        for (std::size_t j = std::size_t(begin) + lane; j < std::size_t(end); j += 8) {
            auto const source = donors[j];
            double v[modes];
#pragma unroll
            for (int k = 0; k < modes; ++k) v[k] = old.state[source.cell].value[f][k];
            if (f == 3)
                energy += ldexp(.5 * (v[0] - work[next.count]) * phi[source.cell], 3 * source.depth);
            for (int bit = 0; bit < -source.depth; ++bit)
                transfer<true>(v, source, bit);
#pragma unroll
            for (int k = 0; k < modes; ++k) total[k] += v[k];
        }
#pragma unroll
        for (int k = 0; k < modes; ++k) contributions[lane].value[f][k] = total[k];
        if (f == 3) binding[lane] = energy;
    }
    __syncthreads();
    if (field < State::fields) {
        double total = 0;
        for (auto const &term : contributions) total += term.value[field][m];
        dest[field][m] = total;
    } else if (t == State::fields * modes) {
        double total = 0;
        for (double x : binding) total += x;
        work[i] = total;
    }
}

__device__ double minimum(double const *v) {
    double lower = bernstein<3>(v, 0);
    for (int k = 1; k < 27; ++k) lower = fmin(lower, bernstein<3>(v, k));
    return lower;
}

// Restricting a parent can produce unphysical Bernstein controls even
// when all children were positive. Match HydroImpl::sample and record the
// six P1 defects before scaling. No intermediate parent is ever clipped.
__device__ void clip(State &u, Basis<3> const &b, euler_step::Sums &s, double h4,
    LimiterLoss<3> &bounds) {
    auto &v = u.value;
    double const rho = v[3][0];
    double const theta = bounds.density < 0x1p-26 * rho ? 0. :
        fmin(limiter::positive(rho, bounds.density, .1),
            fmin(limiter::positive(v[4][0], bounds.energy),
                limiter::positive(v[5][0], minimum(v[5]))));
    if (!(theta < 1)) return;
    auto const lost = [&](int f, int d) {
        return (1 - theta) * v[f][b.target[d][0]];
    };
    int k = 3;
    for (int d = 0; d < 3; ++d) {
        s.value[d] = h4 * lost(3, d);
        for (int j = d + 1; j < 3; ++j)
            s.value[k++] = h4 * (lost(j, d) - lost(d, j));
    }
    for (auto &field : v)
        for (int m = 1; m < modes; ++m) field[m] *= theta;
    bounds.density = minimum(v[3]);
    bounds.energy = minimum(v[4]);
}

// Every leaf in the candidate can supply headroom, even when only a
// single parent was clipped. Reuse the two spent face planes as weights.
__global__ void repair(EulerView next, int const *offsets, euler_step::Sums *partial) {
    int const i = blockIdx.x * threads + threadIdx.x;
    euler_step::Sums s{};
    if (i < next.count) {
        auto &u = next.state[i];
        double const h = next.cells[i].metric->h;
        double const h4 = h * (h * h * h);
        LimiterLoss<3> bounds;
        bounds.density = minimum(u.value[3]);
        bounds.energy = minimum(u.value[4]);
        if (offsets[i + 1] - offsets[i] > 1) clip(u, *next.basis, s, h4, bounds);
        euler_step::capacity(s, u, bounds, h4);
        next.mass[i] = bounds.density;
        next.mass[std::size_t(next.count) + i] = bounds.energy;
    }
    euler_step::accumulate<16>(s, partial, true);
}

__global__ void subtractBinding(EulerView next, double const *phi, double *work) {
    int const i = blockIdx.x * threads + threadIdx.x;
    if (i < next.count)
        work[i] -= .5 * (next.state[i].value[3][0] - work[next.count]) * phi[i];
}

__global__ void chargeParticles(RemapCharge const *charges, int count, double *work) {
    int const i = blockIdx.x * threads + threadIdx.x;
    if (i >= count || (i && charges[i - 1].cell == charges[i].cell)) return;
    int const cell = charges[i].cell;
    double delta = work[cell];
    for (int j = i; j < count && charges[j].cell == cell; ++j)
        delta += (charges[j].before - charges[j].after) / charges[j].volume;
    work[cell] = delta;
}

}    // namespace

bool eulerRemap(EulerView oldView, EulerView next, int const *offsets, EulerDonor const *donors,
    double const *oldPhi, double *work, bool hostPotential) {
    if (oldView.count <= 0 || next.count <= 0 || !next.mass || !next.basis ||
        !offsets || !donors || offsets[0] || offsets[next.count] < next.count)
        throw std::invalid_argument("Invalid CUDA Euler remap");
    int const entries = offsets[next.count];
    Buffer<int> rows;
    rows.upload(offsets, std::size_t(next.count) + 1);
    {
        Buffer<EulerDonor> leaves;
        leaves.upload(donors, entries);
        int const groups = std::min({next.count, 1024, 1 + (oldView.count - 1) / threads});
        background<false><<<groups, threads>>>(oldView, oldView.count, nullptr, next.mass);
        background<true><<<1, threads>>>(oldView, groups, next.mass, work + next.count);
        check(cudaGetLastError(), "CUDA Euler remap background");
        Buffer<double> endpoint;
        if (hostPotential) {
            endpoint.upload(oldPhi, oldView.count);
            oldPhi = endpoint.data();
        }
        sample<<<next.count, projectionThreads>>>(oldView, next, rows.data(), leaves.data(),
            oldPhi, work);
        check(cudaGetLastError(), "CUDA Euler remap projection");
    }
    if (entries == next.count) return true;

    int const groups = 1 + (next.count - 1) / threads;
    Buffer<euler_step::Sums> partial(groups);
    Buffer<int> error(1);
    check(cudaMemset(error.data(), 0, sizeof(int)), "CUDA Euler remap status");
    repair<<<groups, threads>>>(next, rows.data(), partial.data());
    check(cudaGetLastError(), "CUDA Euler remap moment bounds");
    euler_step::project<<<1, threads>>>(partial.data(), groups, error.data());
    check(cudaGetLastError(), "CUDA Euler remap moment projection");
    euler_step::restore<<<groups, threads>>>(next.basis, next.state, next.mass,
        next.count, partial.data());
    check(cudaGetLastError(), "CUDA Euler remap moment restoration");
    int status;
    error.download(&status, 1);
    return status == 0;
}

void eulerRemapBinding(EulerView next, double const *phi, double *work) {
    int const groups = 1 + (next.count - 1) / threads;
    subtractBinding<<<groups, threads>>>(next, phi, work);
    check(cudaGetLastError(), "CUDA Euler remap binding");
}

void settleOwnerBinding(EulerView next, double const *phi, double *work,
    RemapCharge const *charges, int count) {
    // Projection has released its scratch mass planes.
    auto const bytes = sizeof(double) * next.count;
    check(cudaMemcpy(next.mass, phi, bytes, cudaMemcpyHostToDevice), "HPX remap potential");
    recordTransfer(cudaMemcpyHostToDevice, bytes);
    eulerRemapBinding(next, next.mass, work);
    if (!count) return;
    Buffer<RemapCharge> packet;
    packet.upload(charges, count);
    chargeParticles<<<1 + (count - 1) / threads, threads>>>(packet.data(), count, work);
    check(cudaGetLastError(), "HPX particle binding remap");
}

void readOwnerEnergy(EulerView next, double *out) {
    check(cudaMemcpy2D(out, sizeof(double), &next.state->value[4][0], sizeof(State),
        sizeof(double), next.count, cudaMemcpyDeviceToHost), "HPX remap energy");
    recordTransfer(cudaMemcpyDeviceToHost, sizeof(double) * next.count);
}

}    // namespace astro_cuda::hydro
