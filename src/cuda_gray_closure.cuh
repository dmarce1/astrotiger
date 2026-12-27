// Private M2 and M3 angular basis and entropy closure for cuda_radiation.cu.
#pragma once

#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "cuda_radiation.hpp"

namespace astro_cuda {
namespace {

// The independent entries of degree k have z exponent 0 or 1. In each
// rank the pure x term comes first, then xy and xz, then yy and yz, etc.
// Preserve GrayState's ordering in the dual, the Hessian and the flux.
struct Power {
    int k, y, z;
};

__host__ __device__ constexpr Power basis(int f) {
    int const k = f >= 16 ? 4 : f >= 9 ? 3 : f >= 4 ? 2 : f >= 1 ? 1 : 0;
    int const t = f - k * k;
    int const z = t > 0 && t % 2 == 0;
    return {k, (t + 1) / 2 - z, z};
}

__host__ __device__ constexpr int component(int k, int y, int z) {
    return k * k + (z ? 2 * y + 2 : y ? 2 * y - 1 : 0);
}

static_assert(component(1, 1, 0) == 2 && component(2, 2, 0) == 7 &&
    component(3, 1, 1) == 13 && component(4, 2, 0) == 19 && component(4, 4, 0) == 23);
static_assert([] {
    for (int i = 0; i < 25; ++i) {
        auto const p = basis(i);
        if (component(p.k, p.y, p.z) != i)
            return false;
    }
    return true;
}());

__host__ __device__ constexpr int index(int k, int y = 0, int z = 0) {
    return k * (k + 1) * (k + 2) / 6 + (y + z) * (y + z + 1) / 2 + z;
}

__device__ double sumWarp(double v) {
    for (int stride = 16; stride; stride /= 2) {
        v += __shfl_down_sync(0xffffffffu, v, stride);
    }
    return v;
}

// One warp per cell. Integrate antipodal pairs as in the CPU entropy solver,
// retaining the small odd moment when a+b and a-b round to the same value.
// The Gram matrix needs only its two highest tensor ranks. Tracing supplies
// all lower moments, so M3 integrates 49 sums instead of 136 Hessian entries.
template <int order>
struct Fit {
    static constexpr int n = (order + 1) * (order + 1);
    static constexpr int m = (order + 2) * (order + 2);
    static constexpr int top = 2 * order;
    static constexpr int first = index(top - 1);
    double alpha[n], moment[m], gram[index(top + 1)], h[n][n];

    __device__ bool integrate(AngularRule rule) {
        double sums[m]{}, weights[index(top + 1) - first]{};
        bool valid = true;
        double const *ring = rule.data + 3 * (rule.n / 2);
        for (int pair = threadIdx.x; pair < rule.n * rule.n; pair += 32) {
            int const i = pair / (2 * rule.n);
            int const j = pair % (2 * rule.n);
            double const z = rule.data[3 * i], r = rule.data[3 * i + 1];
            double const x = r * ring[2 * j], y = r * ring[2 * j + 1];
            double X[top + 1]{1}, Y[top + 1]{1}, Z[top + 1]{1};
#pragma unroll
            for (int k = 1; k <= top; ++k) {
                X[k] = x * X[k - 1];
                Y[k] = y * Y[k - 1];
                Z[k] = z * Z[k - 1];
            }
            double a = 0, b = 0;
#pragma unroll
            for (int f = 0; f < n; ++f) {
                auto const p = basis(f);
                double const v = X[p.k - p.y - p.z] * Y[p.y] * Z[p.z] * alpha[f];
                (p.k % 2 ? b : a) += v;
            }
            if (!(a > fabs(b))) {
                valid = false;
                continue;
            }
            double const inv = 1 / ((a + b) * (a - b));
            double const inv2 = inv * inv;
            double const factor = 2 * rule.data[3 * i + 2] * (inv2 * inv2);
            double const sum = a * a + b * b, cross = 2 * a * b;
            double const even = factor * (sum * sum + cross * cross);
            double const odd = -2 * factor * sum * cross;
            double const hEven = 4 * inv * (a * even - b * odd);
            double const hOdd = 4 * inv * (a * odd - b * even);
#pragma unroll
            for (int f = 0; f < m; ++f) {
                auto const p = basis(f);
                sums[f] += X[p.k - p.y - p.z] * Y[p.y] * Z[p.z] * (p.k % 2 ? odd : even);
            }
#pragma unroll
            for (int k = 0; k <= top; ++k) {
#pragma unroll
                for (int l = 0; l <= k; ++l) {
                    double const yz = Y[k - l] * Z[l];
                    weights[index(top, k - l, l) - first] += (hEven * X[top - k]) * yz;
                    if (k < top) {
                        weights[index(top - 1, k - l, l) - first] += (hOdd * X[top - 1 - k]) * yz;
                    }
                }
            }
        }
        if (!__all_sync(0xffffffffu, valid)) {
            __syncwarp();    // The next line search trial overwrites the shared multipliers.
            return false;
        }
#pragma unroll
        for (int f = 0; f < m; ++f) {
            double const value = sumWarp(sums[f]);
            if (threadIdx.x == 0) {
                moment[f] = value;
            }
        }
#pragma unroll
        for (int f = first; f < index(top + 1); ++f) {
            double const value = sumWarp(weights[f - first]);
            if (threadIdx.x == 0) {
                gram[f] = value;
            }
        }
        __syncwarp();
        return true;
    }

    // Start at the exact isotropic state. Its Hessian is 4 times the
    // uniform spherical average of the products of the two basis entries.
    __device__ void initialize() {
        int const lane = threadIdx.x;
        if (lane < n) {
            alpha[lane] = lane == 0 ? 1. : 0.;
        }
        if (lane < m) {
            moment[lane] = lane == 0 ? 1. : lane == 4 || lane == 7 ? 1. / 3 :
                lane == 16 || lane == 23 ? 1. / 5 : lane == 19 ? 1. / 15 : 0.;
        }
        for (int f = first + lane; f < index(top + 1); f += 32) {
            gram[f] = 0;
        }
        __syncwarp();
        if (lane == 0) {
            for (int y = 0; y <= top; y += 2) {
                for (int z = 0; z <= top - y; z += 2) {
                    int const maxPower = max(top - y - z, max(y, z));
                    gram[index(top, y, z)] = order == 2 ? 4. / (maxPower == 4 ? 5 : 15) :
                        4. / (maxPower == 6 ? 7 : maxPower == 4 ? 35 : 105);
                }
            }
        }
        __syncwarp();
    }

    // A lane owns a row during Cholesky elimination and the two solves.
    __device__ bool step(double &residual) {
        int const i = threadIdx.x;
        for (int k = top - 2; k >= 0; --k) {
            for (int y = 0; y <= k && i <= k - y; ++y) {
                gram[index(k, y, i)] = gram[index(k + 2, y, i)] +
                    gram[index(k + 2, y + 2, i)] + gram[index(k + 2, y, i + 2)];
            }
            __syncwarp();
        }
        if (i < n) {
            auto const a = basis(i);
            for (int j = 0; j <= i; ++j) {
                auto const b = basis(j);
                h[i][j] = gram[index(a.k + b.k, a.y + b.y, a.z + b.z)];
            }
        }
        __syncwarp();
        for (int j = 0; j < n; ++j) {
            double const pivot = __shfl_sync(0xffffffffu, i == j ? h[j][j] : 0., j);
            if (!(pivot > 0)) {
                return false;
            }
            double const inv = 1 / sqrt(pivot);
            if (i >= j && i < n) {
                h[i][j] *= inv;
            }
            if (i == j) {
                residual *= inv;
            }
            __syncwarp();
            double const rhs = __shfl_sync(0xffffffffu, residual, j);
            if (i > j && i < n) {
                residual -= h[i][j] * rhs;
                for (int k = j + 1; k <= i; ++k) {
                    h[i][k] -= h[i][j] * h[k][j];
                }
            }
            __syncwarp();
        }
        for (int j = n - 1; j >= 0; --j) {
            if (i == j) {
                residual /= h[j][j];
            }
            double const rhs = __shfl_sync(0xffffffffu, residual, j);
            if (i < j) {
                residual -= h[j][i] * rhs;
            }
        }
        return true;
    }
};

__device__ double total(double value) {
    return __shfl_sync(0xffffffffu, sumWarp(value), 0);
}

// Only send well-resolved angular states through the regular Newton path.
// A positive definite covariance excludes analytic beams. Bound the polar
// variance by the widest quadrature gap and stay inside the azimuthal
// polygon's incircle. The host has exact tests for the remaining cases.
__device__ bool interior(double const *u, AngularRule rule) {
    double const e = u[0];
    if (!(e > 0x1p-500 && e < 0x1p500)) {
        return false;
    }
    double const fx = u[1] / e, fy = u[2] / e, fz = u[3] / e;
    double const px = u[4] / e, py = u[7] / e, pz = 1 - px - py;
    double const a = px - fx * fx, b = py - fy * fy, c = pz - fz * fz;
    double const d = u[5] / e - fx * fy, f = u[6] / e - fx * fz, g = u[8] / e - fy * fz;
    double const det = a * (b * c - g * g) - d * (d * c - f * g) + f * (d * g - b * f);
    double const lo = rule.data[0], hi = rule.data[3 * (rule.n / 2 - 1)];
    double const sine = rule.data[3 * (rule.n / 2) + 1];
    double const radius = (1 - 2 * sine * sine) * (px + py);
    double const x = px - py, y = 2 * u[5] / e;
    return a > 0 && a * b > d * d && det > 1e-12 && c > lo * lo && pz < hi * hi &&
        x * x + y * y < radius * radius;
}

template <int order>
__global__ void closeGray(double const *input, double *closure, AngularRule rule, int *failed) {
    using Solver = Fit<order>;
    constexpr int size = Solver::m - Solver::n;
    __shared__ Solver fit;
    int const lane = threadIdx.x;
    auto const *u = input + std::size_t(blockIdx.x) * Solver::n;
    auto *result = closure + std::size_t(blockIdx.x) * size;
    if (__all_sync(0xffffffffu, lane >= Solver::n || u[lane] == 0)) {
        if (lane < size) {
            result[lane] = 0;
        }
        return;
    }
    bool const valid = lane == 0 ? interior(u, rule) :
        lane >= Solver::n || fabs(u[lane]) <= u[0];
    if (!__all_sync(0xffffffffu, valid)) {
        if (lane == 0) {
            atomicExch(failed, 1);
        }
        return;
    }

    double const energy = u[0];
    double const target = lane < Solver::n ? u[lane] / energy : 0;
    bool const odd = lane < Solver::n && basis(lane).k % 2;
    double scale = odd ? fabs(target) : 0;
    for (int offset = 16; offset; offset /= 2) {
        scale = fmax(scale, __shfl_xor_sync(0xffffffffu, scale, offset));
    }
    fit.initialize();
    double objective = 4. / 3;
    for (int iteration = 0; iteration < (order == 2 ? 64 : 80); ++iteration) {
        double const diff = lane < Solver::n ? fit.moment[lane] - target : 0;
        if (__all_sync(0xffffffffu, fabs(diff) <= 3e-13 * (odd ? scale : 1.))) {
            if (lane < size) {
                result[lane] = energy * fit.moment[Solver::n + lane];
            }
            return;
        }

        // Match the CPU dual and Armijo backtracking. The accepted
        // quadrature also supplies the Hessian for the next Newton step.
        double direction = diff;
        if (!fit.step(direction)) {
            break;
        }
        double const descent = total(direction * diff);
        if (!(descent > 0)) {
            break;
        }
        double const saved = lane < Solver::n ? fit.alpha[lane] : 0;
        double const bound = objective + 0x1p-46 * (fabs(objective) + total(fabs(saved * target)));
        bool accepted = false;
        for (double fraction = 1; fraction >= 1e-10; fraction *= .5) {
            double const trial = saved + fraction * direction;
            if (lane < Solver::n) {
                fit.alpha[lane] = trial;
            }
            __syncwarp();
            if (fit.integrate(rule)) {
                objective = total(lane < Solver::n ? trial * (target + fit.moment[lane] / 3) : 0.);
                if (objective > 0 && objective <= bound - 1e-4 * fraction * descent) {
                    accepted = true;
                    break;
                }
            }
        }
        if (!accepted) {
            break;
        }
    }
    if (lane == 0) {
        atomicExch(failed, 1);
    }
}

}    // namespace
}    // namespace astro_cuda
