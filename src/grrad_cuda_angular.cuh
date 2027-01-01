#pragma once

#include <cfloat>
#include <cmath>

#include <cuda_runtime.h>
#include <math_constants.h>

#include "physical_constants.hpp"
#include "grrad_cuda_kinetics.hpp"

// Collision quadrature is the union of the lab and comoving spheres.
// Its angular inverse is distinct from the transport face closure.
namespace grrad::gpu::collisions::angular {

__device__ double dot(double const *a, double const *b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

__device__ double isotropic(int k) {
    return k == 0 ? 1 : k == 4 || k == 7 ? 1. / 3 :
        k == 16 || k == 23 ? 1. / 5 : k == 19 ? 1. / 15 : 0;
}

__global__ void directions(Model p, Zone *zones) {
    auto &a = zones[blockIdx.x];
    int const i = threadIdx.x;
    if (a.status || i >= p.m) {
        return;
    }
    auto const *axis = p.table->axes[i / 2];
    double const length = dot(a.pole, a.pole);
    double const shift = length ? 2 / length * dot(a.pole, axis) : 0;
    double v[3];
    for (int d = 0; d < 3; ++d) {
        v[d] = axis[d] - shift * a.pole[d];
    }
    double const sign = i % 2 ? 1 : -1;
    double const w = 1 / sqrt(1 - dot(a.beta, a.beta));
    double const b = sign * dot(a.beta, v);
    double const factor = w * (1 + b);
    Ray &ray = a.rays[i];
    for (int d = 0; d < 3; ++d) {
        double const u = (v[d] + sign * w * a.beta[d] * (1 + w / (w + 1) * b)) / factor;
        ray.lab[d] = i % 2 ? u : v[d];
        ray.fluid[d] = i % 2 ? v[d] : u;
    }
    ray.doppler = i % 2 ? 1 / factor : factor;
    double const inv = 1 / ray.doppler;
    ray.weight = axis[3] / (1 + inv * inv);

    auto *m = a.moments + i * p.fields;
    m[0] = 1;
    for (int d = 0; d < 3; ++d) {
        m[d + 1] = ray.lab[d];
    }
    if (p.fields >= 9) {
        m[4] = m[1] * m[1];
        m[5] = m[1] * m[2];
        m[6] = m[1] * m[3];
        m[7] = m[2] * m[2];
        m[8] = m[2] * m[3];
    }
    if (p.fields >= 16) {
        for (int k = 4; k <= 8; ++k) {
            m[k + 5] = m[1] * m[k];
        }
        m[14] = m[2] * m[7];
        m[15] = m[3] * m[7];
    }
    if (p.fields == 25) {
        for (int k = 9; k <= 15; ++k) {
            m[k + 7] = m[1] * m[k];
        }
        m[23] = m[7] * m[7];
        m[24] = m[7] * m[8];
    }
}

struct Fit {
    double h[25][25], step[25], alpha[25], target[25], z[76], mass[76], residual[25], norm;
    int ok;

    __device__ bool solve(int n) {
        for (int i = 0; i < n; ++i) {
            step[i] = residual[i];
            for (int j = 0; j < i; ++j) {
                for (int k = 0; k < j; ++k) {
                    h[i][j] = fma(-h[i][k], h[j][k], h[i][j]);
                }
                h[i][j] /= h[j][j];
                h[i][i] = fma(-h[i][j], h[i][j], h[i][i]);
                step[i] = fma(-h[i][j], step[j], step[i]);
            }
            if (!(h[i][i] > 0)) {
                return false;
            }
            h[i][i] = sqrt(h[i][i]);
            step[i] /= h[i][i];
        }
        for (int i = n; i-- > 0;) {
            for (int j = i + 1; j < n; ++j) {
                step[i] = fma(-h[j][i], step[j], step[i]);
            }
            step[i] /= h[i][i];
        }
        return true;
    }

    // One thread per component, fixed summation order over the rays.
    __device__ void evaluate(Zone const &a, int n, int m, double scale) {
        int const l = threadIdx.x;
        __syncthreads();
        if (l < m) {
            double v = 0;
            for (int k = 0; k < n; ++k) {
                double const t = scale ? alpha[k] + scale * step[k] : alpha[k];
                v += t * a.moments[l * n + k];
            }
            z[l] = v;
            double const v2 = v * v;
            mass[l] = v > 1e-20 ? a.rays[l].weight / (v2 * v2) : CUDART_INF;
        }
        __syncthreads();
        if (l < n) {
            double r = 0;
            for (int i = 0; i < m; ++i) {
                r += mass[i] * a.moments[i * n + l];
            }
            residual[l] = r - target[l];
        }
        if (!scale) {
            for (int t = l; t < n * n; t += blockDim.x) {
                int const k = t / n, j = t % n;
                if (k >= j) {
                    double sum = 0;
                    for (int i = 0; i < m; ++i) {
                        auto const *u = a.moments + i * n;
                        sum += (4 * (mass[i] * u[k]) / z[i]) * u[j];
                    }
                    h[k][j] = sum;
                }
            }
        }
        __syncthreads();
        if (!l) {
            norm = 0;
            for (int k = 0; k < n; ++k) {
                norm = isfinite(residual[k]) ? fmax(norm, fabs(residual[k])) : CUDART_INF;
            }
        }
        __syncthreads();
    }
};

__global__ void invert(Model p, Zone *zones) {
    auto &a = zones[blockIdx.y];
    __shared__ Fit fit;
    int const l = threadIdx.x, n = p.fields;
    if (!l) {
        fit.ok = atomicAdd(&a.status, 0) == 0;
    }
    __syncthreads();
    if (!fit.ok) {
        return;
    }
    auto const *u = a.state + blockIdx.x * n;
    Node *nodes = a.nodes + blockIdx.x * p.m;
    if (l < n) {
        fit.target[l] = u[0] > 0 ? u[l] / u[0] : isotropic(l);
        fit.alpha[l] = l == 0;
    }
    __syncthreads();
    if (dot(fit.target + 1, fit.target + 1) > 1 - 4e-14) {
        if (l < p.m) {
            bool match = true;
            for (int k = 1; k < n; ++k) {
                match &= fabs(fit.target[k] - a.moments[l * n + k]) < 1e-13;
            }
            fit.mass[l] = match ? a.rays[l].weight : 0;
        }
        __syncthreads();
        double sum = 0;
        for (int i = 0; i < p.m; ++i) {
            sum += fit.mass[i];
        }
        if (!(sum > 0)) {
            if (!l) {
                atomicCAS(&a.status, 0, -11);
            }
        } else if (l < p.m) {
            nodes[l].fraction = fit.mass[l] / sum;
        }
        return;
    }
    for (int it = 0; it < 64; ++it) {
        fit.evaluate(a, n, p.m, 0);
        double const norm = fit.norm;
        if (norm < 2e-14) {
            if (l < p.m) {
                nodes[l].fraction = fit.mass[l] / (1 + fit.residual[0]);
            }
            return;
        }
        if (!l) {
            fit.ok = isfinite(norm) && fit.solve(n);
        }
        __syncthreads();
        if (!fit.ok) {
            break;
        }
        double f = 1;
        for (; f > 1e-10; f *= .5) {
            fit.evaluate(a, n, p.m, f);
            if (fit.norm < norm) {
                if (l < n) {
                    fit.alpha[l] += f * fit.step[l];
                }
                break;
            }
        }
        if (f <= 1e-10) {
            break;
        }
    }
    if (!l) {
        atomicCAS(&a.status, 0, -12);
    }
}

// Energy integral only. Match planck.cpp on narrow intervals and in the
// Wien tail, where subtracting rounded cumulative fractions loses mass.
constexpr double pi = PhysicalConstants::pi<double>();
constexpr double normalization = 15 / ((pi * pi) * (pi * pi));

__device__ double narrow(Table const &table, double lo, double width) {
    bool const wien = lo > 40;
    double const scale = wien ? exp(-.5 * lo) : 1;
    double sum = 0;
    for (auto q : table.gauss8) {
        double const dx = width * ((1 + q.x) / 2);
        double const x = lo + dx;
        double const r = wien ? x * exp(-dx) : x / expm1(x);
        sum += q.w * x * x * r;
    }
    return sum * (.5 * normalization * width * scale) * scale;
}

__device__ double tail(Table const &table, double x) {
    if (x >= 800) {
        return 0;
    }
    if (x < 1.25) {
        return x < 1e-110 ? 1 : 1 - narrow(table, 0, x);
    }
    double const q = exp(-.5 * x), z = q * q, x2 = x * x, x3 = x * x2;
    double sum = 0;
    for (int k = 1 + int(37 / x); k > 0; --k) {
        double const y = 1. / k;
        double const term = fma(y, fma(6 * y, x + y, 3 * x2), x3);
        sum = fma(z, sum, y * term);
    }
    return normalization * q * sum * q;
}

__device__ double wienTail(double x) {
    return fma(fma(x + 3, x, 6.), x, 6.);
}

__global__ void populate(Model p, Zone *zones) {
    auto &a = zones[blockIdx.y];
    int const i = threadIdx.x, g = blockIdx.x;
    if (i >= p.m || atomicAdd(&a.status, 0)) {
        return;
    }
    Node &node = a.nodes[g * p.m + i];
    double const d = a.rays[i].doppler, d2 = d * d;
    double const photon = p.bands[g].photon;
    double const lo = g ? d * p.bands[g - 1].upper / a.temperature : 0;
    double const hi = d * p.bands[g].upper / a.temperature;
    double const width = hi - lo;
    double const fraction = lo >= 800 || hi < 1e-110 ? 0 :
        width <= 1.25 ? narrow(*p.table, lo, width) :
        tail(*p.table, lo) - tail(*p.table, hi);
    double logBand;
    if (fraction >= DBL_MIN) {
        logBand = log(fraction);
    } else if (lo >= 40 && hi > lo) {
        double const integral = width < 1e-6 ? width * lo * lo * lo :
            wienTail(lo) - (width > 750 ? 0 : exp(-width) * wienTail(hi));
        logBand = log(normalization * integral) - lo;
    } else {
        atomicCAS(&a.status, 0, -13);
        return;
    }
    double const scale = a.rays[i].weight / (d2 * d2);
    node.x = d * photon / a.temperature;
    double const phase = log(scale) + logBand + log(-expm1(-node.x));
    node.logWeight = phase - log(photon);
    double const energy = a.state[g * p.fields];
    node.occupation = energy > 0 && node.fraction > 0 ?
        exp(log(energy) + log(node.fraction) - a.logBB - node.x - phase) : 0;
    int k = 0;
    while (k < p.n && d * photon >= p.bands[k].upper) {
        ++k;
    }
    if (k == p.n || !isfinite(node.logWeight) || !isfinite(node.occupation)) {
        atomicCAS(&a.status, 0, -14);
        return;
    }
    node.loss = d * p.bands[k].absorption;
    node.emission = node.loss * scale * a.bb * fraction;
}

} // namespace grrad::gpu::collisions::angular
