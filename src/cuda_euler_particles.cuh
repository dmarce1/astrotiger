// Shared periodic field geometry and device-resident particle coupling.
#pragma once

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

#include <cub/device/device_radix_sort.cuh>
#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_euler_field.hpp"

namespace astro_cuda::hydro {
namespace {

constexpr int threads = 128;
constexpr int tile = 4;

unsigned blocks(std::size_t n) {
    return unsigned((n + threads - 1) / threads);
}

__device__ std::size_t index() {
    return std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
}

struct Geometry {
    int width, shift, bins;
    double h, length;
    // 4 pi G h^2 in mantissa-exponent form, before source normalization.
    double units;
    int exponent;

    __device__ std::size_t flatten(int i, int j, int k) const {
        return (std::size_t(i) * width + j) * width + k;
    }
};

__device__ std::size_t neighbor(std::size_t p, int x, int n, int stride, int side) {
    int const dx = ((x + side) & (n - 1)) - x;
    return p + std::ptrdiff_t(dx) * stride;
}

struct Correction {
    double center[3], translation[3], rotation[3];
};

namespace particle {

using Key = unsigned long long;
constexpr int idBits = 31;
constexpr Key idMask = (Key(1) << idBits) - 1;

// The same periodic stencil is used for density, acceleration, binding
// and both potentials at each end of the particle drift.
struct Cloud {
    int left[3];
    double fraction[3];

    __device__ Cloud(Geometry g, EulerParticle const &body) {
        for (int d = 0; d < 3; ++d) {
            // Match the host CIC support at exact cell centers. A fused
            // multiply-subtract can move a zero-weight corner by one cell.
            double const u = __dmul_rn(body.position[d], g.width / g.length) - .5;
            int const lower = __double2int_rd(u);
            left[d] = lower & (g.width - 1);
            fraction[d] = u - lower;
        }
    }

    template <class F>
    __device__ void visit(Geometry g, F add) const {
        int const mask = g.width - 1;
        for (int c = 0; c < 8; ++c) {
            int const i = (left[0] + (c >> 2)) & mask;
            int const j = (left[1] + ((c >> 1) & 1)) & mask;
            int const k = (left[2] + (c & 1)) & mask;
            double const x = (c & 4) ? fraction[0] : 1. - fraction[0];
            double const y = (c & 2) ? fraction[1] : 1. - fraction[1];
            double const z = (c & 1) ? fraction[2] : 1. - fraction[2];
            add(i, j, k, (x * y) * z);
        }
    }

    __device__ double sample(Geometry g, double const *phi, double const *other = nullptr) const {
        double value = 0.;
        visit(g, [&](int i, int j, int k, double w) {
            auto const p = g.flatten(i, j, k);
            value += w * (other ? phi[p] + other[p] : phi[p]);
        });
        return value;
    }

    __device__ double gather(Geometry g, double const *phi, double *a) const {
        double value = 0.;
        double const grad = .5 / g.h;
        int const n = g.width;
        visit(g, [&](int i, int j, int k, double w) {
            auto const p = g.flatten(i, j, k);
            auto const component = [&](int x, int stride) {
                return grad * (phi[neighbor(p, x, n, stride, -1)] -
                    phi[neighbor(p, x, n, stride, 1)]);
            };
            value += w * phi[p];
            a[0] += w * component(i, n * n);
            a[1] += w * component(j, n);
            a[2] += w * component(k, 1);
        });
        return value;
    }
};

struct Bounds {
    Key peak, speed, force;
    double limit;
};

// Only nonnegative maxima use atomics. A nonfinite trial cannot silently
// disappear from a maximum reduction.
__device__ void maximum(Key *dest, double value) {
    // Callers supply a nonnegative maximum or the explicit failure sentinel.
#ifndef NDEBUG
    if (!isfinite(value)) value = INFINITY;
#endif
    if (value != 0.)
        atomicMax(dest, static_cast<Key>(__double_as_longlong(value)));
}

template <bool checkMass = true>
__global__ void cloudKeys(Geometry g, EulerParticle const *bodies, int count, Key *keys,
    Bounds *bounds) {
    int const p = int(index());
    if (p >= count) return;
    auto const &body = bodies[p];
    bool valid = true;
    if constexpr (checkMass)
        valid = body.mass > 0 && isfinite(body.mass);
    for (int d = 0; d < 3; ++d)
        valid &= body.position[d] >= 0 && body.position[d] < g.length && isfinite(body.momentum[d]);
    if (!valid) {
        maximum(&bounds->peak, INFINITY);
        keys[p] = ~Key(0);
        return;
    }
    Cloud const cloud(g, body);
    auto const &l = cloud.left;
    keys[p] = (Key(g.flatten(l[0], l[1], l[2])) << idBits) | p;
}

// The eight parity classes of lower corners have disjoint 2x2x2
// stencils within each class, including at the periodic seam. One
// sorted index per particle suffices for all eight contributions.
__global__ void depositClouds(Geometry g, EulerParticle const *bodies, int count, Key const *keys,
    int parity, double inverseVolume, double *rho, Bounds *bounds) {
    int const p = int(index());
    if (p >= count) return;
    if (keys[p] == ~Key(0)) return;
    auto const cell = keys[p] >> idBits;
    if (p && (keys[p - 1] >> idBits) == cell) return;
    int const mask = g.width - 1;
    int const x = int(cell >> (2 * g.shift));
    int const y = int(cell >> g.shift) & mask, z = int(cell) & mask;
    if (((x & 1) * 4 + (y & 1) * 2 + (z & 1)) != parity) return;
    double peak = 0.;
    for (int j = p; j < count && (keys[j] >> idBits) == cell; ++j) {
        auto const &body = bodies[keys[j] & idMask];
        double const density = body.mass * inverseVolume;
        bool const representable = isfinite(density);
        Cloud(g, body).visit(g, [&](int i, int l, int k, double w) {
            auto &v = rho[g.flatten(i, l, k)];
            // A corner can remain representable even if the full particle
            // mass divided by one field cell volume overflows.
            v += representable ? w * density : (w * body.mass) * inverseVolume;
            peak = fmax(peak, v);
        });
    }
    maximum(&bounds->peak, peak);
}

// Search the existing patch bins in normalized coordinates. Determine
// the cell independently at the patch resolution, as in particleCell.
struct Layout {
    Geometry g;
    EulerPatch const *boxes;
    int const *lists;

    __device__ Key host(EulerParticle const &body, int id, double &amount) const {
        int bin = 0;
        double x[3];
        for (int d = 0; d < 3; ++d) {
            x[d] = body.position[d] / g.length;
            int const q = max(0, min(g.width - 1, __double2int_rd(x[d] * g.width)));
            bin = bin * g.bins + q / tile;
        }
        for (int t = lists[bin]; t < lists[bin + 1]; ++t) {
            auto const &box = boxes[lists[t]];
            int i = 0, d = 0;
            for (; d < 3; ++d) {
                int const q = min(box.n - 1, __double2int_rd(x[d] * box.n));
                if (q < box.lo[d] || q >= box.hi[d]) break;
                i = i * (box.hi[d] - box.lo[d]) + (q - box.lo[d]);
            }
            if (d == 3) {
                double const h = g.length / box.n;
                amount /= h * h * h;
                return (Key(box.start + i) << idBits) | id;
            }
        }
        // Reject a missing host through the existing work validity check.
        amount = INFINITY;
        return Key(id);
    }
};

__global__ void charge(Key const *keys, int count, double const *debit, double *work) {
    int const p = int(index());
    if (p >= count) return;
    auto const cell = keys[p] >> idBits;
    if (p && (keys[p - 1] >> idBits) == cell) return;
    double value = work[cell];
    for (int j = p; j < count && (keys[j] >> idBits) == cell; ++j)
        value += debit[keys[j] & idMask];
    work[cell] = value;
}

__device__ double wrap(double x, double length) {
    if (x >= 0 && x < length) return x;
    x = fmod(x, length);
    if (x < 0.) x += length;
    return x == length ? 0. : x;
}

template <bool first>
__global__ void kick(Layout layout, EulerParticle const *input, EulerParticle *output, int count,
    double const *phi, Correction const *c, double half, double *debit, Key *keys, Bounds *bounds) {
    int const p = int(index());
    if (p >= count) return;
    auto body = input[p];
    auto const g = layout.g;
    double a[3]{}, r[3];
    Cloud(g, body).gather(g, phi, a);
    for (int d = 0; d < 3; ++d) r[d] = body.position[d] - c->center[d];
    double energy = 0., speed = 0., force = 0.;
    for (int d = 0; d < 3; ++d) {
        int const i = (d + 1) % 3, j = (d + 2) % 3;
        a[d] += c->translation[d] + (c->rotation[i] * r[j] - c->rotation[j] * r[i]);
        double const dv = half * a[d];
        auto &v = body.momentum[d];
        energy += dv * (v + .5 * dv);
        v += dv;
        if constexpr (first) {
            body.position[d] = wrap(body.position[d] + __dmul_rn(2. * half, v), g.length);
            // Reject an overflowing trial at the next synchronized solve,
            // keeping every transient stencil inside the periodic box.
            if (!isfinite(body.position[d])) {
                body.position[d] = 0.;
                v = INFINITY;
            }
        } else {
            speed = isfinite(v) ? fmax(speed, fabs(v)) : INFINITY;
            force = isfinite(a[d]) ? fmax(force, fabs(a[d])) : INFINITY;
        }
    }
    if constexpr (first) {
        debit[p] = -body.mass * energy;
    } else {
        maximum(&bounds->speed, speed);
        maximum(&bounds->force, force);
        if (debit) {
            double amount = debit[p] - body.mass * energy;
            keys[p] = layout.host(body, p, amount);
            debit[p] = amount;
        }
    }
    // A zero-kick field refresh only samples the force and speed. The
    // candidate hierarchy shares the accepted particle array until commit.
    if (first || debit) output[p] = body;
}

// Both CIC stencils see the same two endpoint fields. Charge one half
// to each AMR host even when the drift changes level or wraps the box.
__global__ void driftWork(Layout layout, EulerParticle const *before, EulerParticle const *after,
    int count, double const *previous, double const *field, double *debit, Key *keys) {
    int const p = int(index());
    if (p >= count) return;
    auto const g = layout.g;
    auto const &body = before[p];
    double const a = Cloud(g, body).sample(g, previous, field);
    double const b = Cloud(g, after[p]).sample(g, previous, field);
    double const half = .25 * body.mass * (a - b);
    double amount = debit[p] + half;
    keys[p] = layout.host(body, p, amount);
    debit[p] = amount;
    debit[std::size_t(p) + count] = half;
}

__global__ void bindings(Layout layout, EulerParticle const *bodies, int count, double const *phi,
    Geometry old, double const *previous, double *out, Key *keys) {
    int const p = int(index());
    if (p >= count) return;
    auto const &body = bodies[p];
    double amount = .5 * body.mass * Cloud(layout.g, body).sample(layout.g, phi);
    if (previous) {
        amount = .5 * body.mass * Cloud(old, body).sample(old, previous) - amount;
        keys[p] = layout.host(body, p, amount);
    }
    out[p] = amount;
}

// Evaluate the reciprocals separately so even a frequency larger than
// DBL_MAX can constrain the next step to a representable interval.
__global__ void stepLimit(Geometry g, double constant, Bounds *bounds) {
    double const peak = __longlong_as_double(bounds->peak);
    double const speed = __longlong_as_double(bounds->speed);
    double const force = __longlong_as_double(bounds->force);
    constexpr double fourPi = 12.56637061435917295385;
    double const crossing = speed > 0. ? (.4 * g.h) / speed : INFINITY;
    double const acceleration = force > 0. ? (.5 * sqrt(g.h)) / sqrt(force) : INFINITY;
    double const freeFall = peak > 0. ? (.2 / sqrt(fourPi)) / sqrt(constant) / sqrt(peak) : INFINITY;
    bounds->limit = fmin(freeFall, fmin(acceleration, crossing));
}

// Regridding changes the field, never the particles or their order. Both
// hierarchies may use the same sorting and work scratch sequentially.
struct Storage {
    Buffer<EulerParticle> state, saved;
    Buffer<double> debit;
    Buffer<Key> keys;
    Buffer<unsigned char> scratch;
    std::size_t bytes = 0;
};

struct System {
    Layout layout;
    int count;
    double constant, inverseVolume;
    std::shared_ptr<Storage> storage;
    Buffer<Bounds> bounds{1};
    double *oldWork = nullptr;
    double limit = 0.;
    bool rollback = false;

    System(Geometry g, EulerPatch const *boxes, int const *lists, double gravitationalConstant,
        void const *particles, int number, System const *prior)
      : layout{g, boxes, lists}
      , count(prior ? prior->count : number)
      , constant(gravitationalConstant)
      , storage(prior ? prior->storage : std::make_shared<Storage>()) {
        if (g.width < 4 || count <= 0 || (number && count != number) ||
            (!prior && !particles) || (prior && prior->layout.g.length != g.length))
            throw std::invalid_argument("Invalid CUDA Euler particle configuration");
        long double const r = static_cast<long double>(g.width) / g.length;
        long double const scale = r * r * r;
        if (scale < std::numeric_limits<double>::denorm_min() || scale > DBL_MAX)
            throw std::overflow_error("Dark matter cell volume out of range");
        inverseVolume = double(scale);
        if (prior) return;
        storage->state.reserve(count);
        auto const size = std::size_t(count) * sizeof(EulerParticle);
        check(cudaMemcpy(storage->state.data(), particles, size, cudaMemcpyHostToDevice),
            "CUDA Euler particle upload");
        recordTransfer(cudaMemcpyHostToDevice, size);
        storage->keys.reserve(2 * std::size_t(count));
        if (count > 1) {
            cub::DoubleBuffer<Key> order(storage->keys.data(), storage->keys.data() + count);
            check(cub::DeviceRadixSort::SortKeys(nullptr, storage->bytes, order, count, idBits, 64),
                "CUDA Euler particle ordering capacity");
            storage->scratch.reserve(storage->bytes);
        }
    }

    // Sort only the high bits. CUB's stable device sort leaves particle
    // IDs ascending within each cell without moving the physical state.
    Key const *ordered() {
        if (count == 1) return storage->keys.data();
        cub::DoubleBuffer<Key> order(storage->keys.data(), storage->keys.data() + count);
        check(cub::DeviceRadixSort::SortKeys(storage->scratch.data(), storage->bytes,
            order, count, idBits, 64), "CUDA Euler particle ordering");
        return order.Current();
    }

    template <bool checkMass = true>
    void deposit(double *rho) {
        check(cudaMemsetAsync(bounds.data(), 0, sizeof(Bounds)), "CUDA Euler particle bounds");
        cloudKeys<checkMass><<<blocks(count), threads>>>(layout.g, storage->state.data(), count,
            storage->keys.data(), bounds.data());
        auto const *order = ordered();
        for (int c = 0; c < 8; ++c)
            depositClouds<<<blocks(count), threads>>>(layout.g, storage->state.data(), count, order,
                c, inverseVolume, rho, bounds.data());
        check(cudaGetLastError(), "CUDA Euler CIC deposition");
    }

    void scatter(double const *values, double *work) {
        auto const *order = ordered();
        charge<<<blocks(count), threads>>>(order, count, values, work);
        check(cudaGetLastError(), "CUDA Euler particle host work");
    }

    void drift(double const *phi, Correction const *correction, double half, double *work) {
        rollback = false;
        storage->saved.reserve(count);
        storage->debit.reserve(2 * std::size_t(count));
        oldWork = work;
        std::swap(storage->saved, storage->state);
        rollback = true;
        kick<true><<<blocks(count), threads>>>(layout, storage->saved.data(), storage->state.data(), count,
            phi, correction, half, storage->debit.data(), nullptr, nullptr);
        check(cudaGetLastError(), "CUDA Euler particle kick and drift");
    }

    void transfer(double const *previous, double const *field) {
        if (!oldWork) throw std::logic_error("Missing CUDA Euler particle drift");
        driftWork<<<blocks(count), threads>>>(layout, storage->saved.data(), storage->state.data(), count,
            previous, field, storage->debit.data(), storage->keys.data());
        scatter(storage->debit.data(), oldWork);
        oldWork = nullptr;
    }

    void finish(double const *phi, Correction const *correction, double half, double *work) {
        double *values = work ? storage->debit.data() + count : nullptr;
        kick<false><<<blocks(count), threads>>>(layout, storage->state.data(), storage->state.data(), count, phi,
            correction, half, values, storage->keys.data(), bounds.data());
        if (work) scatter(values, work);
        stepLimit<<<1, 1>>>(layout.g, constant, bounds.data());
        check(cudaGetLastError(), "CUDA Euler particle final kick and step");
        check(cudaMemcpy(&limit, &bounds.data()->limit, sizeof(double), cudaMemcpyDeviceToHost),
            "CUDA Euler particle time limit");
        recordTransfer(cudaMemcpyDeviceToHost, sizeof(double));
        if (!(limit > 0.)) throw std::domain_error("Invalid CUDA Euler particle step");
    }

    void undo() {
        if (rollback) std::swap(storage->saved, storage->state);
        oldWork = nullptr;
        rollback = false;
    }
};

}    // namespace particle
}    // namespace
}    // namespace astro_cuda::hydro
