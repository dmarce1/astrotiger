// GPU operations for the local particle and CIC portions of HPX gravity.
// No rank allocates a global particle array or a second full field.
#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

#include <cub/device/device_radix_sort.cuh>
#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_slab_particles.hpp"

namespace astro_cuda::slab {
namespace {

constexpr int threads = 128;
using Key = unsigned long long;

int blocks(std::size_t count) {
    if (!count || count > std::size_t(INT_MAX) * threads)
        throw std::length_error("Invalid CUDA particle batch size");
    return int((count + threads - 1) / threads);
}

__device__ std::size_t index() {
    return std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
}

__device__ void maximum(Key *result, double value) {
    if (value > 0.) atomicMax(result, static_cast<Key>(__double_as_longlong(value)));
}

__device__ double wrap(double x, double length) {
    if (x >= 0. && x < length) return x;
    // An overflowing position is rejected by the host routing check.
    x = fmod(x, length);
    if (x < 0.) x += length;
    return x == length ? 0. : x;
}

// Rows carry x and p, without the HPX ID or invariant mass. Routing and
// merging stay on the host, in precisely the original checkpoint order.
__global__ void move(double *rows, double const *forces, std::size_t count, double dt,
    double length) {
    auto const p = index();
    if (p >= count) return;
    auto *x = rows + 6 * p;
    for (int d = 0; d < 3; ++d) {
        auto &v = x[3 + d];
        v += (.5 * dt) * forces[3 * p + d];
        x[d] = wrap(x[d] + __dmul_rn(dt, v), length);
    }
}

__global__ void correct(double *rows, double *forces, std::size_t count,
    Affine fit, double half, Key *bounds) {
    auto const p = index();
    if (p >= count) return;
    auto *x = rows + 6 * p;
    double r[3], speed = 0., force = 0.;
    for (int d = 0; d < 3; ++d) r[d] = x[d] - fit.center[d];
    for (int d = 0; d < 3; ++d) {
        auto &a = forces[3 * p + d];
        int const i = (d + 1) % 3, j = (d + 2) % 3;
        double const spin = fit.rotation[i] * r[j] - fit.rotation[j] * r[i];
        a += fit.translation[d] + spin;
        auto &v = x[3 + d];
        v += half * a;
        speed = isfinite(v) ? fmax(speed, fabs(v)) : INFINITY;
        force = isfinite(a) ? fmax(force, fabs(a)) : INFINITY;
    }
    maximum(bounds, speed);
    maximum(bounds + 1, force);
}

// On the second endpoint half is negative, undoing the final kick only
// for the energy calculation. The stored momentum remains synchronized.
__global__ void kinetic(double *rows, double const *forces, std::size_t count, double half) {
    auto const p = index();
    if (p >= count) return;
    auto *v = rows + 4 * p;
    double work = 0.;
    for (int d = 0; d < 3; ++d) {
        double const dv = half * forces[3 * p + d];
        work += dv * (v[d] + .5 * dv);
    }
    v[0] = -copysign(1., half) * v[3] * work;
}

__global__ void weigh(double const *mass, double *phi, double const *next, std::size_t count) {
    auto const p = index();
    if (p < count)
        phi[p] = .5 * mass[p] * (next ? phi[p] - next[p] : phi[p]);
}

}    // namespace

struct ParticleOwner::Impl {
    Buffer<double> rows, forces;
    Buffer<Key> bounds;

    void upload(void const *input, std::size_t stride, std::size_t n, int width) {
        rows.reserve(n * width);
        auto const bytes = sizeof(double) * width;
        check(cudaMemcpy2D(rows.data(), bytes, input, stride, bytes, n, cudaMemcpyHostToDevice),
            "CUDA particle rows");
        recordTransfer(cudaMemcpyHostToDevice, n * bytes);
    }

    void download(void *output, std::size_t stride, std::size_t n, int width,
        int first, int columns) {
        auto const bytes = sizeof(double) * columns;
        check(cudaMemcpy2D(output, stride, rows.data() + first, width * sizeof(double),
            bytes, n, cudaMemcpyDeviceToHost), "CUDA particle results");
        recordTransfer(cudaMemcpyDeviceToHost, n * bytes);
    }

    void weighRows(void const *mass, std::size_t stride, std::size_t count, double *before,
        double const *after) {
        upload(mass, stride, count, 1);
        forces.reserve(count * (after ? 2 : 1));
        forces.upload(before, count);
        double *next = after ? forces.data() + count : nullptr;
        if (after) {
            auto const bytes = count * sizeof(double);
            check(cudaMemcpy(next, after, bytes, cudaMemcpyHostToDevice), "CUDA particle midpoint");
            recordTransfer(cudaMemcpyHostToDevice, bytes);
        }
        weigh<<<blocks(count), threads>>>(rows.data(), forces.data(), next, count);
        check(cudaGetLastError(), "CUDA particle binding and drift work");
        forces.download(before, count);
    }
};

ParticleOwner::ParticleOwner() : impl_(std::make_unique<Impl>()) {}
ParticleOwner::~ParticleOwner() = default;

void ParticleOwner::kickDrift(void *position, std::size_t stride, std::size_t count,
    double const *forces, double dt, double length) {
    auto &b = *impl_;
    b.upload(position, stride, count, 6);
    b.forces.upload(forces, 3 * count);
    move<<<blocks(count), threads>>>(b.rows.data(), b.forces.data(), count, dt, length);
    check(cudaGetLastError(), "CUDA particle migration drift");
    b.download(position, stride, count, 6, 0, 6);
}

void ParticleOwner::finish(void *position, std::size_t stride, std::size_t count, double *forces,
    Affine correction, double half, double *bounds) {
    auto &b = *impl_;
    b.upload(position, stride, count, 6);
    b.forces.upload(forces, 3 * count);
    b.bounds.reserve(2);
    check(cudaMemsetAsync(b.bounds.data(), 0, 2 * sizeof(Key)), "CUDA particle limits");
    correct<<<blocks(count), threads>>>(b.rows.data(), b.forces.data(), count, correction,
        half, b.bounds.data());
    check(cudaGetLastError(), "CUDA particle force correction");
    b.download(static_cast<double *>(position) + 3, stride, count, 6, 3, 3);
    b.forces.download(forces, 3 * count);
    double maxima[2];
    check(cudaMemcpy(maxima, b.bounds.data(), sizeof(maxima), cudaMemcpyDeviceToHost),
        "CUDA particle maxima");
    recordTransfer(cudaMemcpyDeviceToHost, sizeof(maxima));
    for (int d = 0; d < 2; ++d) {
        if (!std::isfinite(maxima[d])) throw std::overflow_error("Nonfinite particle impulse");
        bounds[d] = std::max(bounds[d], maxima[d]);
    }
}

void ParticleOwner::energy(void const *momentum, std::size_t stride, std::size_t count,
    double const *forces, double half, double *out) {
    auto &b = *impl_;
    b.upload(momentum, stride, count, 4);
    b.forces.upload(forces, 3 * count);
    kinetic<<<blocks(count), threads>>>(b.rows.data(), b.forces.data(), count, half);
    check(cudaGetLastError(), "CUDA particle kinetic work");
    b.download(out, sizeof(double), count, 4, 0, 1);
}

void ParticleOwner::bindings(void const *mass, std::size_t stride, std::size_t count, double *phi) {
    impl_->weighRows(mass, stride, count, phi, nullptr);
}

void ParticleOwner::driftWork(void const *mass, std::size_t stride, std::size_t count,
    double *before, double const *after) {
    impl_->weighRows(mass, stride, count, before, after);
}

namespace {

struct Source {
    double x[3], mass;
};

struct Cloud {
    int left[3];
    double fraction[3];

    __device__ Cloud(Domain s, double const *x) {
        for (int d = 0; d < 3; ++d) {
            double const u = __dmul_rn(x[d], s.width / s.length) - .5;
            left[d] = __double2int_rd(u);
            fraction[d] = u - left[d];
        }
    }

    __device__ double weight(int corner) const {
        double const a = corner & 4 ? fraction[0] : 1. - fraction[0];
        double const b = corner & 2 ? fraction[1] : 1. - fraction[1];
        double const c = corner & 1 ? fraction[2] : 1. - fraction[2];
        return (a * b) * c;
    }
};

// A packet chunk generates at most 2^17 corner records. Sort by target
// cell only. CUB's stable sort preserves source ID order within each cell
// and successive chunks add to the same density in that order.
constexpr int chunk = 1 << 14;
constexpr int orderBits = 17;
constexpr Key orderMask = (Key(1) << orderBits) - 1;

__global__ void targets(Domain stripe, Source const *points, int count, Key *keys) {
    int const p = int(index());
    if (p >= count) return;
    Cloud const cloud(stripe, points[p].x);
    int const n = stripe.width, mask = n - 1;
    for (int c = 0; c < 8; ++c) {
        int const x = (cloud.left[0] + (c >> 2) - stripe.first) & mask;
        int const y = (cloud.left[1] + ((c >> 1) & 1)) & mask;
        int const z = (cloud.left[2] + (c & 1)) & mask;
        Key const cell = (Key(x) * n + y) * n + z;
        int const id = p * 8 + c;
        keys[id] = x < stripe.planes ? (cell << orderBits) | id : ~Key(0);
    }
}

__global__ void accumulate(Domain stripe, Source const *points, int corners, Key const *keys,
    double factor, double *density, Key *peak) {
    int const p = int(index());
    if (p >= corners || keys[p] == ~Key(0)) return;
    auto const cell = keys[p] >> orderBits;
    if (p && (keys[p - 1] >> orderBits) == cell) return;
    double value = density[cell];
    for (int j = p; j < corners && (keys[j] >> orderBits) == cell; ++j) {
        int const id = int(keys[j] & orderMask);
        auto const &body = points[id / 8];
        double const w = Cloud(stripe, body.x).weight(id & 7);
        double const rho = body.mass * factor;
        value += isfinite(rho) ? w * rho : (w * body.mass) * factor;
    }
    density[cell] = value;
    maximum(peak, value);
}

// The right-plane owner has the left ghost but cannot take its normal
// difference. Its neighbor evaluates that one component in corner order.
template <bool normal>
__global__ void interpolate(Domain s, double const *phi, double const *previous,
    Query const *queries, std::size_t count, double const *prefix, double *out) {
    auto const p = index();
    if (p >= count) return;
    auto const &q = queries[p];
    Cloud const cloud(s, q.x);
    int const n = s.width, mask = n - 1;
    std::size_t const plane = std::size_t(n) * n;
    double const scale = .5 / (s.length / n);
    bool const old = q.offset < 0;
    double gx = !normal && q.prefix >= 0 ? prefix[q.prefix] : 0.;
    double gy = 0., gz = 0., value = 0., mid = 0.;
    for (int c = 0; c < (normal ? 4 : 8); ++c) {
        int x = (cloud.left[0] + (c >> 2) - s.first) & mask;
        if (x == mask && s.planes < n) x = -1;
        int const y = (cloud.left[1] + ((c >> 1) & 1)) & mask;
        int const z = (cloud.left[2] + (c & 1)) & mask;
        auto const slab = std::size_t(x + 1) * plane;
        auto const row = slab + std::size_t(y) * n;
        auto const a = row + z;
        double const w = cloud.weight(c);
        if constexpr (!normal) {
            if (previous) {
                auto const b = s.planes < n ? a : a - plane;
                mid += w * (previous[b] + phi[a]);
            }
            if (old) continue;
            value += w * phi[a];
            double const dy = phi[slab + ((y - 1) & mask) * n + z] -
                phi[slab + ((y + 1) & mask) * n + z];
            double const dz = phi[row + ((z - 1) & mask)] - phi[row + ((z + 1) & mask)];
            gy += w * (scale * dy);
            gz += w * (scale * dz);
        }
        if (x >= 0) gx += w * (scale * (phi[a - plane] - phi[a + plane]));
    }
    if constexpr (normal) {
        out[p] = gx;
    } else if (old) {
        out[-1 - q.offset] = .5 * mid;
    } else {
        auto *reply = out + q.offset;
        reply[0] = gx;
        reply[1] = gy;
        reply[2] = gz;
        reply[3] = value;
        if (previous) reply[4] = .5 * mid;
    }
}

}    // namespace

double deposit(Domain s, double const *const *sources, std::size_t count, double *rho) {
    if (!count) return 0.;
    if (s.width < 4 || s.planes <= 0)
        throw std::invalid_argument("Cloud on an empty CUDA Poisson slab");
    long double const r = static_cast<long double>(s.width) / s.length;
    long double const factor = r * r * r;
    if (factor < std::numeric_limits<double>::denorm_min() || factor > DBL_MAX)
        throw std::overflow_error("Dark matter cell volume out of range");

    // Stage only stripes carrying particle requests. A cloud may span
    // two stripes, but their target cells are disjoint.
    std::size_t const plane = std::size_t(s.width) * s.width;
    int const depth = std::max(1, int((1 << 18) / plane));
    int const strips = 1 + (s.planes - 1) / depth;
    std::vector<std::vector<double const *>> bins(strips);
    for (std::size_t i = 0; i < count; ++i) {
        auto const *row = sources[i];
        for (int d = 1; d <= 3; ++d)
            if (!(row[d] >= 0 && row[d] < s.length))
                throw std::invalid_argument("Particle outside the periodic box");
        int const left = int(std::floor(row[1] * (s.width / s.length) - .5));
        int last = -1;
        for (int j = 0; j < 2; ++j) {
            int const x = (left + j - s.first) & (s.width - 1);
            if (x < s.planes && x / depth != last) {
                last = x / depth;
                bins[last].push_back(row);
            }
        }
    }

    auto const batch = std::min<std::size_t>(count, chunk);
    std::vector<Source> host(batch);
    Buffer<Source> points(batch);
    Buffer<Key> keys(16 * batch), peak(1);
    Buffer<double> density(plane * std::min(depth, s.planes));
    Buffer<unsigned char> scratch;
    check(cudaMemsetAsync(peak.data(), 0, sizeof(Key)), "CUDA slab particle density peak");
    for (int i = 0; i < strips; ++i) {
        auto const &rows = bins[i];
        if (rows.empty()) continue;
        int const first = i * depth;
        Domain const stripe{s.width, s.first + first, std::min(depth, s.planes - first), s.length};
        auto *dest = rho + first * plane;
        density.upload(dest, stripe.planes * plane);
        for (std::size_t start = 0; start < rows.size(); start += batch) {
            int const n = int(std::min(batch, rows.size() - start));
            for (int j = 0; j < n; ++j) {
                auto const *v = rows[start + j];
                host[j] = {{v[1], v[2], v[3]}, v[4]};
            }
            points.upload(host.data(), n);
            targets<<<blocks(n), threads>>>(stripe, points.data(), n, keys.data());
            check(cudaGetLastError(), "CUDA slab cloud targets");
            cub::DoubleBuffer<Key> order(keys.data(), keys.data() + 8 * batch);
            if (n > 1) {
                std::size_t bytes = 0;
                auto sizing = order;
                check(cub::DeviceRadixSort::SortKeys(nullptr, bytes, sizing, n * 8, orderBits, 64),
                    "CUDA slab cloud ordering size");
                scratch.reserve(bytes);
                check(cub::DeviceRadixSort::SortKeys(scratch.data(), bytes, order, n * 8,
                    orderBits, 64), "CUDA slab cloud ordering");
            }
            accumulate<<<blocks(n * 8), threads>>>(stripe, points.data(), n * 8, order.Current(),
                double(factor), density.data(), peak.data());
            check(cudaGetLastError(), "CUDA slab CIC deposition");
        }
        density.download(dest, stripe.planes * plane);
    }
    double result;
    check(cudaMemcpy(&result, peak.data(), sizeof(double), cudaMemcpyDeviceToHost),
        "CUDA slab particle density");
    recordTransfer(cudaMemcpyDeviceToHost, sizeof(double));
    return result;
}

void prefixes(Domain s, double const *potential, Query const *queries,
    std::size_t count, double *out) {
    if (!count) return;
    Buffer<Query> q;
    q.upload(queries, count);
    Buffer<double> values(count);
    interpolate<true><<<blocks(count), threads>>>(s, potential, nullptr, q.data(),
        count, nullptr, values.data());
    check(cudaGetLastError(), "CUDA split cloud acceleration");
    values.download(out, count);
}

void sample(Domain s, double const *potential, double const *previous,
    Query const *queries, std::size_t count, double const *prefix, std::size_t prefixCount,
    double *out, std::size_t values) {
    if (!count) return;
    Buffer<Query> q;
    q.upload(queries, count);
    Buffer<double> old, left, result(values);
    if (previous)
        old.upload(previous, std::size_t(s.planes + (s.planes < s.width)) * s.width * s.width);
    if (prefixCount) left.upload(prefix, prefixCount);
    interpolate<false><<<blocks(count), threads>>>(s, potential, old.data(), q.data(),
        count, left.data(), result.data());
    check(cudaGetLastError(), "CUDA slab force and midpoint interpolation");
    result.download(out, values);
}

}    // namespace astro_cuda::slab
