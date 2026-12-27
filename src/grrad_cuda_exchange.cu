#include <cfloat>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <cuda_runtime.h>

#include "grrad_cuda_exchange_data.hpp"
#include "grrad_cuda_kinetics.hpp"

namespace grrad::gpu::collisions {
namespace {

struct Triple {
    double x, y, z;
};

__device__ Triple operator*(double s, Triple a) {
    return {s * a.x, s * a.y, s * a.z};
}

__device__ Triple operator+(Triple a, Triple b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}

__device__ double dot(Triple a, Triple b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

__device__ Triple vector(double const *p) {
    return {p[0], p[1], p[2]};
}

__device__ void store(double *p, Triple x) {
    p[0] = x.x;
    p[1] = x.y;
    p[2] = x.z;
}

__device__ double length(Triple x) {
    return hypot(x.x, hypot(x.y, x.z));
}

struct Triad {
    double a, b, c, d, e, f, volume, lapse;

    // Physical metric L L^T, rows (a), (b,c), (d,e,f).
    __device__ bool build(Site const &site) {
        double const s = exp(-2 * site.logPhi);
        auto const &g = site.metric;
        a = sqrt(s * g[0]);
        b = s * g[1] / a;
        c = sqrt(s * g[3] - b * b);
        d = s * g[2] / a;
        e = (s * g[4] - b * d) / c;
        f = sqrt(s * g[5] - d * d - e * e);
        lapse = exp(site.logAlpha);
        volume = a * c * f;
        return lapse > 0 && isfinite(lapse) && volume > 0 && isfinite(volume);
    }

    __device__ Triple local(Triple p) const {
        double const x = p.x / a;
        double const y = (p.y - b * x) / c;
        return {x, y, (p.z - d * x - e * y) / f};
    }
    __device__ Triple lower(Triple v) const {
        return {a * v.x, b * v.x + c * v.y, d * v.x + e * v.y + f * v.z};
    }
    __device__ Triple field(Triple v) const {
        return {a * v.x + b * v.y + d * v.z, c * v.y + e * v.z, f * v.z};
    }
};

struct Four {
    double q[4];

    __device__ double norm() const {
        return fmax(fmax(fabs(q[0]), fabs(q[1])), fmax(fabs(q[2]), fabs(q[3])));
    }
    __device__ bool valid() const {
        return isfinite(q[0]) && isfinite(q[1]) && isfinite(q[2]) && isfinite(q[3]);
    }
};

struct Fluid {
    Triple velocity;
    double temperature;
};

// Same safeguarded gamma-law inversion as grmhd.cpp, specialized to the
// orthonormal lab. For zero B the electric and magnetic terms vanish.
// Mignone & McKinney (2007), App. A and Kastaun et al. (2021), (28)-(42).
template <bool magnetic>
__device__ bool recover(double density, double excess, Triple momentum, Triple field,
    double gamma, Fluid &fluid) {
    if (!(density > 0 && excess > 0 && isfinite(density + excess))) {
        return false;
    }
    double const unit = fmax(density, excess);
    double const d = density / unit;
    Triple const s = (1 / unit) * momentum;
    Triple const b = magnetic ? (1 / sqrt(unit)) * field : Triple{};
    double const s2 = dot(s, s), b2 = dot(b, b), sb = dot(s, b);
    double const available = excess / unit - 0.5 * b2;
    if (!(available > 0 && isfinite(s2))) {
        return false;
    }
    double const cross2 = fmax(0., b2 * s2 - sb * sb);
    double lo = 0, hi = gamma * available, y = hi;
    for (int iteration = 0; iteration < 80; ++iteration) {
        double const q = d + y, inv = 1 / (q + b2), bv = sb / q;
        double const v2 = (s2 + (2 * q + b2) * bv * bv) * inv * inv;
        double const z = sqrt(fmax(0., 1 - v2));
        if (z > 0 && y * z >= d * v2 / (1 + z)) {
            double const electric2 = cross2 * inv * inv;
            double const energy = available - 0.5 * electric2;
            double const p = (gamma - 1) * (energy - v2 * (y + d * z / (1 + z)));
            double const residual = y - energy - p;
            if (fabs(residual) <= 4 * DBL_EPSILON * available) {
                fluid.velocity = inv * (s + bv * b);
                fluid.temperature = p / (d * z);
                return p > 0 && isfinite(fluid.temperature) && dot(fluid.velocity, fluid.velocity) < 1;
            }
            if (residual > 0) {
                hi = y;
            } else {
                lo = y;
            }
            double const slope = z * z + (v2 - electric2 * inv) *
                ((2 - gamma) + (gamma - 1) * d / (q * z));
            double const trial = y - residual / slope;
            if (trial > lo && trial < hi) {
                y = trial;
                continue;
            }
        } else {
            lo = y;
        }
        y = 0.5 * (lo + hi);
        if (!(y > lo && y < hi)) {
            break;
        }
    }
    return false;
}

struct Problem {
    Four old;
    Triple momentum, field;
    double density, excess, h;
    Physics op;

    template <bool magnetic>
    __device__ bool residual(Four const &x, Four &r) const {
        double const energy = x.q[0];
        Triple const flux = vector(x.q + 1);
        double const magnitude = length(flux);
        if (!x.valid() || !(energy >= 0 && magnitude <= energy * (1 + 64 * DBL_EPSILON))) {
            return false;
        }
        Fluid fluid;
        Triple const delta{old.q[1] - x.q[1], old.q[2] - x.q[2], old.q[3] - x.q[3]};
        if (!recover<magnetic>(density, excess + (old.q[0] - energy), momentum + delta,
                field, op.gamma, fluid)) {
            return false;
        }
        // Contract Levermore pressure with v directly. The four-force is
        // W [(ka B + ks J)(1,v) - (ka + ks)(E-v.F, F-Pv)].
        Triple const v = fluid.velocity;
        double const w = 1 / sqrt(1 - dot(v, v));
        double const f = energy == 0 ? 0 : fmin(1., magnitude / energy);
        double const root = sqrt(4 - 3 * f * f), vf = dot(v, flux);
        double const a = energy == 0 ? 0 : (3 / (2 + root)) * (vf / energy);
        Triple const pv = (energy * (root - 1) / 3) * v + a * flux;
        double const j = w * w * (energy - 2 * vf + dot(v, pv));
        double const t = fluid.temperature;
        double const thermal = op.radiationConstant * t * t * t * t;
        double const emissivity = op.absorption * thermal + op.scattering * j;
        double const extinction = op.absorption + op.scattering;
        Triple const impulse = (h * w) * (emissivity * v + extinction * (pv + (-1.) * flux));
        r.q[0] = energy - old.q[0] - h * w * (emissivity - extinction * (energy - vf));
        r.q[1] = -delta.x - impulse.x;
        r.q[2] = -delta.y - impulse.y;
        r.q[3] = -delta.z - impulse.z;
        return r.valid() && isfinite(thermal);
    }
};

// Partial pivoting, with the residual overwritten by the Newton correction.
__device__ bool eliminate(double (&a)[4][4], Four &r) {
    for (int k = 0; k < 4; ++k) {
        int pivot = k;
        for (int i = k + 1; i < 4; ++i) {
            if (fabs(a[i][k]) > fabs(a[pivot][k])) {
                pivot = i;
            }
        }
        if (pivot != k) {
            for (int j = k; j < 4; ++j) {
                double const v = a[k][j];
                a[k][j] = a[pivot][j];
                a[pivot][j] = v;
            }
            double const v = r.q[k];
            r.q[k] = r.q[pivot];
            r.q[pivot] = v;
        }
        if (!(fabs(a[k][k]) > 0)) {
            return false;
        }
        for (int i = k + 1; i < 4; ++i) {
            double const m = a[i][k] / a[k][k];
            for (int j = k + 1; j < 4; ++j) {
                a[i][j] -= m * a[k][j];
            }
            r.q[i] -= m * r.q[k];
        }
    }
    for (int i = 3; i >= 0; --i) {
        for (int j = i + 1; j < 4; ++j) {
            r.q[i] -= a[i][j] * r.q[j];
        }
        r.q[i] /= a[i][i];
    }
    return r.valid();
}

// Sadowski et al. (2014) §3.3. Eliminate four unknowns by conservation,
// then solve the remaining four using physical one-sided stencils.
template <bool magnetic>
__device__ int newton(Problem const &p, Four &x) {
    Four r;
    if (!p.residual<magnetic>(x, r)) {
        return -1;
    }
    double const scale = fmax(x.q[0], p.excess);
    double const depth = p.h * (p.op.absorption + p.op.scattering);
    for (int iteration = 0; iteration < 50; ++iteration) {
        double const err = r.norm();
        if (err <= 128 * DBL_EPSILON * (scale + depth * x.q[0])) {
            return iteration;
        }
        double a[4][4];
        double h = 1.e-7 * fmax(x.q[0], fmin(scale, err));
        double const magnitude = length(vector(x.q + 1));
        bool valid = false;
        for (int trial = 0; trial < 30 && h > 0; ++trial, h *= .25) {
            Four center = x, value = r;
            center.q[0] = fmax(x.q[0], magnitude + 2 * h);
            if (center.q[0] != x.q[0] && !p.residual<magnetic>(center, value)) {
                continue;
            }
            valid = true;
            for (int j = 0; j < 4; ++j) {
                Four side = center, result;
                side.q[j] += h;
                if (!p.residual<magnetic>(side, result)) {
                    valid = false;
                    break;
                }
                for (int i = 0; i < 4; ++i) {
                    a[i][j] = (result.q[i] - value.q[i]) / h;
                }
            }
            if (valid) {
                break;
            }
        }
        if (!valid || !eliminate(a, r)) {
            return -2;
        }
        bool accepted = false;
        for (double fraction = 1; fraction >= 1.e-10; fraction *= .5) {
            Four trial, value;
            for (int i = 0; i < 4; ++i) {
                trial.q[i] = x.q[i] - fraction * r.q[i];
            }
            if (p.residual<magnetic>(trial, value) && value.norm() < err) {
                x = trial;
                r = value;
                accepted = true;
                break;
            }
        }
        if (!accepted) {
            return -3;
        }
    }
    return -4;
}

template <class Input>
__global__ void implicit(Input const *input, Result *results, std::size_t n, Physics op) {
    std::size_t const i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= n) {
        return;
    }
    auto const &u = input[i];
    auto const &s = u.site;
    Result out{{}, -1};
    Triad frame;
    if (frame.build(s)) {
        constexpr bool magnetic = std::is_same_v<Input, Magnetized>;
        double const inv = 1 / frame.volume;
        Problem p{};
        p.old.q[0] = u.radiation[0] * inv;
        store(p.old.q + 1, frame.local(inv * vector(u.radiation + 1)));
        p.momentum = frame.local(inv * vector(s.gas));
        if constexpr (magnetic) {
            p.field = frame.field(inv * vector(u.magnetic));
        }
        p.density = s.gas[3] * inv;
        p.excess = s.gas[4] * inv;
        p.h = frame.lapse * op.dt;
        p.op = op;
        Four x = p.old;
        out.iterations = newton<magnetic>(p, x);
        if (out.iterations > 0) {
            out.radiation[0] = frame.volume * x.q[0];
            store(out.radiation + 1, frame.volume * frame.lower(vector(x.q + 1)));
            for (double v : out.radiation) {
                if (!isfinite(v)) {
                    out.iterations = -1;
                }
            }
        }
    }
    results[i] = out;
}

__global__ void toLaboratory(Site const *sites, Local *locals, double *bands, Layout layout) {
    std::size_t const i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= layout.count) {
        return;
    }
    Local local{};
    Triad frame;
    auto const &s = sites[i];
    if (frame.build(s)) {
        double const inv = 1 / frame.volume;
        local.lapse = frame.lapse;
        local.density = inv * s.gas[3];
        local.gas[3] = inv * s.gas[4];
        store(local.gas, frame.local(inv * vector(s.gas)));
        auto *block = bands + i * layout.width;
        for (std::size_t j = 0; j < layout.width; j += layout.fields) {
            auto *u = block + j;
            u[0] *= inv;
            store(u + 1, frame.local(inv * vector(u + 1)));
            for (int k = 4; k < layout.fields; ++k) {
                u[k] *= inv;
            }
        }
    }
    locals[i] = local;
}

__global__ void fromLaboratory(Site const *sites, Local *locals, double *bands, double *pairs,
    Layout layout) {
    std::size_t const i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= layout.count) {
        return;
    }
    Local local = locals[i];
    Triad frame;
    auto const &site = sites[i];
    if (!frame.build(site)) {
        locals[i].lapse = 0;
        return;
    }
    bool valid = true;
    auto *block = bands + i * layout.width;
    if (layout.rate) {
        for (double &v : local.gas) {
            v = 0;
        }
        for (std::size_t j = 0; j < layout.abundances; ++j) {
            double &v = pairs[i * layout.abundances + j];
            v *= frame.lapse;
            valid &= isfinite(v);
        }
    } else {
        // Transform the increment to avoid a null update moving the gas.
        auto const *old = site.gas;
        double const inv = 1 / frame.volume;
        Triple const delta = vector(local.gas) + (-1.) * frame.local(inv * vector(old));
        store(local.gas, vector(old) + frame.volume * frame.lower(delta));
        local.gas[3] = old[4] + frame.volume * (local.gas[3] - inv * old[4]);
    }
    double const scale = layout.rate ? frame.lapse * frame.volume : frame.volume;
    for (std::size_t j = 0; j < layout.width; j += layout.fields) {
        double *u = block + j;
        u[0] *= scale;
        store(u + 1, scale * frame.lower(vector(u + 1)));
        for (int k = 4; k < layout.fields; ++k) {
            u[k] *= scale;
        }
        if (layout.rate) {
            local.gas[3] -= u[0];
            for (int k = 0; k < 3; ++k) {
                local.gas[k] -= u[k + 1];
            }
        }
        for (int k = 0; k < layout.fields; ++k) {
            valid &= isfinite(u[k]);
        }
    }
    for (double v : local.gas) {
        valid &= isfinite(v);
    }
    local.lapse = valid ? frame.lapse : 0;
    locals[i] = local;
}

void check(cudaError_t status, char const *what) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string(what) + ": " + cudaGetErrorString(status));
    }
}

template <class T>
class Device {
    std::size_t count;

public:
    T *ptr = nullptr;
    explicit Device(std::size_t n) : count(n) {
        if (n > std::numeric_limits<std::size_t>::max() / sizeof(T)) {
            throw std::length_error("GR CUDA exchange batch too large");
        }
        if (count) {
            check(cudaMalloc(&ptr, count * sizeof(T)), "Allocate GR CUDA exchange");
        }
    }
    Device(Device const &) = delete;
    Device &operator=(Device const &) = delete;
    ~Device() {
        if (ptr) {
            cudaFree(ptr);
        }
    }
    void upload(T const *data) const {
        if (count) {
            check(cudaMemcpy(ptr, data, count * sizeof(T), cudaMemcpyHostToDevice),
                "Upload GR CUDA exchange");
        }
    }
    void download(T *data) const {
        if (count) {
            check(cudaMemcpy(data, ptr, count * sizeof(T), cudaMemcpyDeviceToHost),
                "Download GR CUDA exchange");
        }
    }
};

constexpr unsigned threads = 64;

unsigned blocks(std::size_t n) {
    std::size_t const count = 1 + (n - 1) / threads;
    if (count > 0x7fffffff) {
        throw std::length_error("GR CUDA exchange grid too large");
    }
    return static_cast<unsigned>(count);
}

template <class Input>
void grayBatch(Input const *input, Result *result, std::size_t n, Physics physics) {
    Device<Input> state(n);
    Device<Result> radiation(n);
    state.upload(input);
    implicit<<<blocks(n), threads>>>(state.ptr, radiation.ptr, n, physics);
    check(cudaGetLastError(), "Launch GR CUDA implicit exchange");
    radiation.download(result);
}

} // namespace

void solve(Gray const *input, Result *result, std::size_t count, Physics physics) {
    grayBatch(input, result, count, physics);
}

void solve(Magnetized const *input, Result *result, std::size_t count, Physics physics) {
    grayBatch(input, result, count, physics);
}

int transform(Site const *sites, Local *local, double *bands, double *pairs,
    Layout layout, double dt, Model const &model, Callback reaction, void *context) {
    auto const n = layout.count;
    Device<Site> metric(n);
    Device<Local> material(n);
    Device<double> photons(n * layout.width);
    metric.upload(sites);
    photons.upload(bands);
    toLaboratory<<<blocks(n), threads>>>(metric.ptr, material.ptr, photons.ptr, layout);
    check(cudaGetLastError(), "Launch GR CUDA transformation to local frame");
    Device<double> chemistry(!reaction || layout.rate ? n * layout.abundances : 0);
    int iterations = 0;
    if (!reaction) {
        chemistry.upload(pairs);
        iterations = react(model, material.ptr, photons.ptr, chemistry.ptr, int(n), dt);
    } else {
        material.download(local);
        photons.download(bands);

        for (std::size_t i = 0; i < n; ++i) {
            auto &q = local[i];
            if (!(q.lapse > 0)) {
                throw std::domain_error("Invalid GR CUDA spectral geometry in cell " + std::to_string(i));
            }
            auto *bins = layout.abundances ? pairs + i * layout.abundances : nullptr;
            int const steps = reaction(context, bands + i * layout.width, q.gas, bins,
                layout.abundances, q.density, q.lapse * dt);
            if (steps > iterations) {
                iterations = steps;
            }
        }
        chemistry.upload(pairs);
        if (!layout.rate) {
            material.upload(local);
        }
        photons.upload(bands);
    }
    if (!layout.rate && dt == 0) {
        return 0;
    }
    fromLaboratory<<<blocks(n), threads>>>(metric.ptr, material.ptr, photons.ptr,
        chemistry.ptr, layout);
    check(cudaGetLastError(), "Launch GR CUDA transformation from local frame");
    material.download(local);
    photons.download(bands);
    chemistry.download(pairs);
    return iterations;
}

} // namespace grrad::gpu::collisions
