#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "cuda_common.hpp"
#include "grrad_cuda_packet_data.hpp"

namespace grrad::gpu::packets {
namespace {

__device__ double dot(Vector a, Vector b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

__device__ Vector scaled(Vector x, double a) {
    return {{x[0] * a, x[1] * a, x[2] * a}};
}

// Match the scaled three-argument libstdc++ hypot used by packetMomentum.
__device__ double length(Vector x) {
    double const a = fmax(fabs(x[0]), fmax(fabs(x[1]), fabs(x[2])));
    if (a == 0) {
        return 0;
    }
    Vector const y{{x[0] / a, x[1] / a, x[2] / a}};
    return a * sqrt(dot(y, y));
}

__device__ Vector multiply(Lower l, Vector x) {
    return {{l.xx * x[0], l.yx * x[0] + l.yy * x[1],
        l.zx * x[0] + l.zy * x[1] + l.zz * x[2]}};
}

__device__ Vector transpose(Lower l, Vector x) {
    return {{l.xx * x[0] + l.yx * x[1] + l.zx * x[2],
        l.yy * x[1] + l.zy * x[2], l.zz * x[2]}};
}

__device__ double lorentz(Vector v) {
    return 1 / sqrt(1 - dot(v, v));
}

__device__ Vector boostMomentum(double energy, Vector p, Vector v, double w, double vp) {
    double const scale = w * (energy + w / (1 + w) * vp);
    for (int i = 0; i < 3; ++i) {
        p[i] += scale * v[i];
    }
    return p;
}

__device__ Vector direction(Vector axis, double mu, double cosine, double sine) {
    int const pivot = fabs(axis[0]) < .8 ? 0 : 1;
    Vector t = scaled(axis, -axis[pivot]);
    t[pivot] += 1;
    t = scaled(t, 1 / length(t));
    double const s = sqrt(fmax(0., 1 - mu * mu));
    double const a = s * cosine, b = s * sine;
    Vector n;
    for (int i = 0; i < 3; ++i) {
        int const j = (i + 1) % 3, k = (i + 2) % 3;
        n[i] = mu * axis[i] + a * t[i] + b * (axis[j] * t[k] - axis[k] * t[j]);
    }
    return n;
}

// Midpoint Hamiltonian stage, evaluated at sample and applied to start.
__device__ Travel solve(Segment const &s) {
    Vector const p = multiply(s.inverse, s.sample.momentum);
    double const energy = length(p);
    if (!(energy > 0 && isfinite(energy))) {
        return {{}, -1};
    }
    Vector const n = scaled(p, 1 / energy);
    Vector const l = transpose(s.inverse, n);
    Travel out;
    out.path = s.lapse * lorentz(s.velocity) * (1 - dot(s.velocity, n));
    for (int i = 0; i < 3; ++i) {
        double const dx = s.lapse * l[i] - s.shift[i];
        double dp = -energy * s.dLapse[i] + dot(s.sample.momentum, s.dShift[i]);
        double metric = 0;
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) {
                int const a = j < k ? j : k, b = j < k ? k : j;
                int const jk = (a == 2 ? 3 : 2 * a) + b;
                metric += l[j] * l[k] * s.dSpatial[i][jk];
            }
        }
        dp += .5 * energy * s.lapse * metric;
        out.end.position[i] = fma(s.duration, dx, s.start.position[i]);
        out.end.momentum[i] = fma(s.duration, dp, s.start.momentum[i]);
    }
    return out;
}

__device__ Exchange solve(Collision const &s) {
    Vector const before = multiply(s.inverse, s.incident);
    double const e = length(before);
    if (!(e > 0 && isfinite(e))) {
        return {{}, NAN, {}};
    }
    if (!s.scatter) {
        return {scaled(s.incident, s.survival), e * s.absorbed, scaled(before, s.absorbed)};
    }
    double const w = lorentz(s.velocity);
    double const nu = s.survival * w * (e - dot(s.velocity, before));
    Vector const n = direction({{0, 0, 1}}, s.mu, s.cosine, s.sine);
    Vector const p = scaled(n, nu);
    double const vp = dot(s.velocity, p);
    Vector const after = boostMomentum(nu, p, s.velocity, w, vp);
    Exchange out{multiply(s.lower, after), e - w * (nu + vp), {}};
    for (int i = 0; i < 3; ++i) {
        out.impulse[i] = before[i] - after[i];
    }
    return out;
}

// The interface geometry and half currents are fixed during a transfer.
// Match weighted packet momentum, including the material recoil.
__device__ Transfer solve(Match const &s) {
    Vector const in = s.admit ? multiply(s.inverse, s.incident) : Vector{};
    double const energy = length(in), w = lorentz(s.velocity);
    double const incoming = w * (energy - dot(s.velocity, in));
    if (s.admit) {
        Vector const v = scaled(s.velocity, -1);
        Vector const rest = boostMomentum(energy, in, v, w, dot(v, in));
        if (!(energy > 0 && dot(rest, s.normal) < s.cutoff * incoming)) {
            return {{}, -1};
        }
    }
    double const delta = s.admit ? incoming * s.fraction : -s.J * s.capacity * s.fraction;
    double const outgoing = incoming - delta;
    double const mu = s.cutoff + (1 - s.cutoff) * sqrt(s.radial);
    Vector const p = scaled(direction(s.normal, mu, s.cosine, s.sine), outgoing);
    double const vp = dot(s.velocity, p);
    Vector const after = boostMomentum(outgoing, p, s.velocity, w, vp);
    double const inertia = 4 * w * delta / 3;
    Transfer result;
    result.J = s.admit ? s.J + delta / s.capacity : s.J * (1 - s.fraction);
    result.exchange.momentum = multiply(s.lower, after);
    result.exchange.energyGain = energy - w * (outgoing + vp) - (inertia - delta / (3 * w));
    for (int i = 0; i < 3; ++i) {
        result.exchange.impulse[i] = in[i] - after[i] - inertia * s.velocity[i];
    }
    return result;
}

__device__ Radiation solve(Closure const &s) {
    Vector const v = s.velocity;
    double const J = s.energy, w = lorentz(v);
    Vector q = s.spatial;
    double const projection = w * (s.normal + w / (w + 1) * dot(v, q));
    for (int i = 0; i < 3; ++i) {
        q[i] += v[i] * projection + 4 * J * s.acceleration[i];
        if (!isfinite(q[i])) {
            return {-1, {}, {}};
        }
    }
    if (J == 0) {
        return {};
    }
    Vector flux{};
    double const norm = length(q);
    double factor = 0, chi = 1. / 3;
    if (norm != 0) {
        if (s.limited) {
            double const scale = fmax(norm, s.opacity * J);
            double const x = norm / scale, y = s.opacity * J / scale;
            double const ratio = (2 * y + x) / (6 * y * y + (3 * y + x) * x);
            factor = ratio * x;
            chi = ratio * y + factor * factor;
        } else {
            factor = norm / (3 * s.opacity * J);
            if (factor * factor > chi) {
                return {-1, {}, {}};
            }
        }
        for (int i = 0; i < 3; ++i) {
            q[i] /= norm;
            flux[i] = -J * factor * q[i];
        }
    }

    Radiation out;
    Vector pv;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            out.pressure[i][j] =
                .5 * J * ((i == j ? 1 - chi : 0) + (3 * chi - 1) * q[i] * q[j]);
        }
        pv[i] = dot(out.pressure[i], v);
    }
    double const a = w * (w / (w + 1));
    double const vpv = dot(v, pv), vf = dot(v, flux);
    double const b = w * w * J + 2 * w * a * vf + a * a * vpv;
    Vector mixed{};
    for (int i = 0; i < 3; ++i) {
        mixed[i] = w * flux[i] + a * pv[i];
    }
    double const coefficient = w * (J + vf) + a * (vf + vpv);
    out.energy = w * w * (J + 2 * vf + vpv);
    for (int i = 0; i < 3; ++i) {
        out.flux[i] = w * (flux[i] + pv[i] + v[i] * coefficient);
        for (int j = 0; j < 3; ++j) {
            out.pressure[i][j] = out.pressure[i][j] + b * v[i] * v[j]
                + v[i] * mixed[j] + v[j] * mixed[i];
        }
    }
    return out;
}

template <class Input, class Output>
__global__ void process(Input const *in, Output *out, std::size_t size) {
    std::size_t const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < size) {
        out[i] = solve(in[i]);
    }
}

} // namespace

struct Device::Storage {
    astro_cuda::Buffer<unsigned char> input, output;
};

Device::Device() : storage(new Storage) {}
Device::~Device() {
    delete storage;
}

template <class Input, class Output>
void Device::run(Input const *input, Output *output, std::size_t size) {
    if (!size) {
        return;
    }
    auto &in = storage->input;
    auto &out = storage->output;
    in.upload(reinterpret_cast<unsigned char const *>(input), sizeof(Input) * size);
    out.reserve(sizeof(Output) * size);
    unsigned constexpr threads = 128;
    unsigned const blocks = static_cast<unsigned>((size + threads - 1) / threads);
    process<<<blocks, threads>>>(reinterpret_cast<Input const *>(in.data()),
        reinterpret_cast<Output *>(out.data()), size);
    astro_cuda::check(cudaGetLastError(), "GR CUDA packet or diffusion kernel");
    out.download(reinterpret_cast<unsigned char *>(output), sizeof(Output) * size);
}

template void Device::run(Segment const *, Travel *, std::size_t);
template void Device::run(Collision const *, Exchange *, std::size_t);
template void Device::run(Match const *, Transfer *, std::size_t);
template void Device::run(Closure const *, Radiation *, std::size_t);

} // namespace grrad::gpu::packets
