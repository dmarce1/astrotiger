#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "grrad_cuda_entropy.cuh"
#include "grrad_cuda_moment_geometry.hpp"
#include "grrad_device.hpp"

namespace grrad::gpu::moments {
namespace {

    // Low-order gray evolution requires neither ordinate storage nor a
    // spatially uniform metric. Each scalar or dipole uses its own triad.
    __global__ void lowOrder(Layout layout, Input in, Output out) {
        std::size_t const cell = blockIdx.x * blockDim.x + threadIdx.x;
        if (cell >= layout.cells)
            return;
        auto const& g = in.metric[layout.singleMetric ? 0 : cell];
        auto const& gas = in.medium[layout.singleMedium ? 0 : cell];
        for (std::size_t band = 0; band < layout.bands; ++band) {
            auto const point = cell * layout.bands + band;
            auto const m = close(layout, gas, in.local + point * layout.fields);
            balance(layout, g, gas, m, out, cell, point);
        }
    }

    // One angular basis recurrence gives its value, derivative along dn/dt,
    // and value for a direction emitted isotropically in the gas frame.
    struct Term {
        double value, derivative, emitted;
    };

    __device__ Term operator*(Term a, Term b) {
        return {a.value * b.value, a.value * b.derivative + a.derivative * b.value,
            a.emitted * b.emitted};
    }
    __device__ Term operator*(double c, Term a) {
        return {c * a.value, c * a.derivative, c * a.emitted};
    }
    __device__ Term operator+(Term a, Term b) {
        return {a.value + b.value, a.derivative + b.derivative, a.emitted + b.emitted};
    }
    __device__ Term operator-(Term a, Term b) {
        return {a.value - b.value, a.derivative - b.derivative, a.emitted - b.emitted};
    }

    // Transpose through shared memory. An extra column avoids mapping
    // every field to the same bank pair during integration (CUDA Best
    // Practices, Sec. 10.2.3.3). P8 uses 32.3 KiB for this table.
    constexpr int tile = 16;
    constexpr int pitch = tile + 1;
    struct Column {
        Term* base;
        __device__ Term& operator[](int i) {
            return base[i * pitch];
        }
    };

    __device__ void basis(
        Layout const& layout, Vector const& n, Vector const& dn, Vector const& emitted, Column m) {
        m[0] = {1, 0, 1};
        Term const x{n[0], dn[0], emitted[0]}, y{n[1], dn[1], emitted[1]},
            z{n[2], dn[2], emitted[2]};
        if (!layout.pn) {
            for (int l = 1; l <= layout.degree; ++l) {
                int const b = l * l;
                for (int k = 0; k < 2 * l - 1; ++k)
                    m[b + k] = x * m[b + k - 2 * l + 1];
                int const iy = l == 1 ? 0 : b - 2;
                m[b + 2 * l - 1] = y * m[iy];
                m[b + 2 * l] = z * m[iy];
            }
            return;
        }
        // Real, orthonormal P_N harmonics in PnCartesian order. Using
        // polynomials avoids longitude singularities after aberration.
        for (int k = 0; k <= layout.degree; ++k) {
            if (k) {
                int const c = k * (k + 2), s = k * k;
                double const w = k == 1 ? sqrt(3.) : sqrt(1. + .5 / k);
                Term const a = w * m[s - 1];
                Term const b = k == 1 ? Term{} : w * m[(k - 1) * (k - 1)];
                m[c] = a * x - b * y;
                m[s] = b * x + a * y;
            }
            double previous = 0;
            for (int l = k + 1; l <= layout.degree; ++l) {
                double const a = sqrt((4. * l * l - 1) / ((l - k) * (l + k))), b = previous * a;
                for (int t = -k; t <= k; t += (k ? 2 * k : 1)) {
                    int const i = l * (l + 1) + t, j = i - 2 * l;
                    int const h = l == k + 1 ? j : j - 2 * (l - 1);
                    m[i] = a * z * m[j] - b * m[h];
                }
                previous = 1. / a;
            }
        }
    }

    struct Profile {
        Vector velocity;
        double w, energy;
        bool beam;
    };

    __device__ Profile restFrame(Radiation const& m, double energy) {
        Profile rest{{}, 1., 0., false};
        if (energy > 0) {
            double const mag = magnitude(m.flux);
            if (mag >= (1 - 8.e-15) * energy) {
                rest.beam = true;
                for (int i = 0; i < 3; ++i)
                    rest.velocity[i] = m.flux[i] / mag;
                rest.energy = energy;
            } else {
                double const f = mag / energy;
                double const scale = 3 / (2 + sqrt(4 - 3 * f * f));
                for (int i = 0; i < 3; ++i)
                    rest.velocity[i] = scale * (m.flux[i] / energy);
                rest.w = 1 / sqrt(1 - inner(rest.velocity, rest.velocity));
                rest.energy = energy * 3 / (4 * rest.w * rest.w - 1);
            }
        }
        return rest;
    }

    __device__ void trace(Layout const& layout, Metric const& g, Medium const& gas, double const* u,
        entropy::Mode mode, double const* dual, Profile const& rest, Sample const& sample, int q,
        Column m, Motion& ray) {
        ray.n = sample.n;
        if (mode == entropy::Mode::beam) {
            ray.n = {{dual[0], dual[1], dual[2]}};
            ray.mass = q == 0 ? u[0] : 0.;
        } else if (mode == entropy::Mode::vacuum) {
            ray.mass = 0;
        } else if (mode == entropy::Mode::none && !layout.pn) {
            if (rest.beam) {
                ray.n = rest.velocity;
                ray.mass = q == 0 ? rest.energy : 0.;
            } else {
                double ratio;
                ray.n = aberrate(sample.n, rest.velocity, rest.w, ratio);
                ray.mass = rest.energy * sample.weight * ratio * ratio;
            }
        }
        auto const dn = trajectory(g, ray, layout.fields > 4);
        Vector emitted{};
        double const chi = gas.absorption + gas.scattering;
        ray.emission = 0;
        if (layout.fields > 4 && chi != 0) {
            double ratio;
            emitted = aberrate(sample.n, gas.velocity, gas.lorentz, ratio);
            ray.emission = sample.weight * ratio;
        }
        basis(layout, ray.n, dn, emitted, m);
        if (mode == entropy::Mode::interior) {
            // Reconstruct from the accepted dual directly on this tile,
            // using the same even/odd split as the antipodal quadrature.
            double a = 0, b = 0;
            for (int i = 0; i < layout.fields; ++i) {
                (entropy::odd(i) ? b : a) += dual[i] * m[i].value;
            }
            double const z = a + b, t = 1 / (z * z);
            ray.mass = sample.weight * (u[0] * (t * t));
        } else if (layout.pn) {
            double even = 0, odd = 0;
            for (int l = 0; l <= layout.degree; ++l) {
                double& sum = (l % 2) ? odd : even;
                for (int k = l * l; k < (l + 1) * (l + 1); ++k)
                    sum = fma(m[k].value, u[k], sum);
            }
            ray.mass = sample.weight * (even + odd);
        }
        ray.net = ray.drift - g.alpha * chi * gas.lorentz * (1 - inner(gas.velocity, ray.n));
    }

    // One block owns all bands of a cell. Threads first trace a tile of
    // rays and then integrate one field each in quadrature order. No atomics
    // or per-direction global-memory work arrays are needed.
    __global__ void angular(Layout layout, Input in, Output out, entropy::Mode const* modes) {
        extern __shared__ Term table[];
        __shared__ Motion rays[tile];
        __shared__ Radiation m;
        __shared__ Profile rest;
        __shared__ double emission;
        int const k = threadIdx.x;
        std::size_t const cell = blockIdx.x;
        auto const& g = in.metric[layout.singleMetric ? 0 : cell];
        auto const& gas = in.medium[layout.singleMedium ? 0 : cell];
        bool const high = k >= 4 && k < layout.fields;
        bool const pressure = layout.pn && layout.degree >= 2 && k < 9;
        for (std::size_t b = 0; b < layout.bands; ++b) {
            auto const point = cell * layout.bands + b, base = point * layout.fields;
            auto const* u = in.local + base;
            auto const mode = modes ? modes[point] : entropy::Mode::none;
            // No thread writes this band's rates until the full angular
            // sum and the block barrier following its last tile.
            double const* dual = modes ? out.rhs + base : nullptr;
            if (k == 0) {
                m = close(layout, gas, u);
                if (!layout.pn && !modes)
                    rest = restFrame(m, u[0]);
            }
            __syncthreads();
            double source = 0, gain = 0, positive = 0, negative = 0, p = 0;
            Vector flux{};
            for (int start = 0; start < layout.directions; start += tile) {
                int const count =
                    layout.directions - start < tile ? layout.directions - start : tile;
                if (k < count) {
                    int const q = start + k;
                    trace(layout, g, gas, u, mode, dual, rest, in.samples[q], q, {table + k},
                        rays[k]);
                }
                __syncthreads();
                if (k < layout.fields) {
                    for (int q = 0; q < count; ++q) {
                        Motion const& ray = rays[q];
                        Term const& a = table[k * pitch + q];
                        if (pressure)
                            p += ray.mass * ray.n[k / 3] * ray.n[k % 3];
                        if (high) {
                            double const density = g.volume * ray.mass;
                            source += density * (a.value * ray.net + a.derivative);
                            gain += ray.emission * a.emitted;
                            if (out.flux) {
                                for (int d = 0; d < 3; ++d)
                                    flux[d] += density * a.value * ray.velocity[d];
                            }
                        }
                        if (out.positive) {
                            double& sum = ray.drift > 0 ? positive : negative;
                            sum += ray.mass * ray.drift * a.value;
                        }
                    }
                }
                __syncthreads();
            }
            if (pressure)
                m.pressure[k / 3][k % 3] = p;
            __syncthreads();
            if (k == 0)
                emission = balance(layout, g, gas, m, out, cell, point);
            __syncthreads();
            if (high) {
                out.rhs[base + k] = source + emission * gain;
                if (out.flux) {
                    for (int d = 0; d < 3; ++d)
                        out.flux[3 * base + d * layout.fields + k] = flux[d];
                }
            }
            if (out.positive && k < layout.fields) {
                out.positive[base + k] = positive;
                out.negative[base + k] = negative;
            }
            __syncthreads();
        }
    }
}    // namespace

void launch(Layout layout, Input in, Output out, Output const *resident) {
    using grrad::detail::checkCuda;
    using grrad::detail::DeviceArray;
    auto const points = layout.cells * layout.bands, fields = points * layout.fields;
    DeviceArray<Metric> metric(layout.singleMetric ? 1 : layout.cells, in.metric);
    DeviceArray<Medium> medium(layout.singleMedium ? 1 : layout.cells, in.medium);
    DeviceArray<Sample> samples(layout.directions, in.samples);
    DeviceArray<double> local(fields, in.local);
    bool const nonlinear = !layout.pn && layout.degree >= 2;
    DeviceArray<entropy::Mode> modes(nonlinear ? points : 0);
    DeviceArray<double> rhs(resident ? 0 : fields), flux(out.flux ? 3 * fields : 0);
    DeviceArray<double> positive(out.positive ? fields : 0), negative(out.negative ? fields : 0);
    DeviceArray<double> totals(layout.cells * layout.totals);
    if (layout.totals) {
        checkCuda(cudaMemset(totals.get(), 0, layout.cells * layout.totals * sizeof(double)));
    }
    Input const device{metric.get(), medium.get(), samples.get(), local.get()};
    Output result = resident ? *resident : Output{rhs.get(), flux.get(), positive.get(), negative.get(), nullptr};
    result.totals = totals.get();
    if (nonlinear) {
        entropy::reconstruct(layout, device, result.rhs, modes.get());
    }
    if (layout.directions) {
        int const threads = ((layout.fields + 31) / 32) * 32;
        angular<<<layout.cells, threads, sizeof(Term) * pitch * layout.fields>>>(
            layout, device, result, modes.get());
    } else {
        lowOrder<<<(layout.cells + 127) / 128, 128>>>(layout, device, result);
    }
    checkCuda(cudaGetLastError());
    if (resident) {
        // Preserve the checked stage boundary even without a totals readback.
        if (layout.totals)
            totals.read(out.totals);
        else
            checkCuda(cudaStreamSynchronize(nullptr));
        return;
    }
    rhs.read(out.rhs);
    if (out.flux)
        flux.read(out.flux);
    if (out.positive) {
        positive.read(out.positive);
        negative.read(out.negative);
    }
    if (layout.totals)
        totals.read(out.totals);
}

}    // namespace grrad::gpu::moments
