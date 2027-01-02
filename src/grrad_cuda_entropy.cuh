// Gray photon minimum entropy, Monreal & Frank (arXiv:0812.3063, Eqs. 14-15).
// A warp inverts one Eulerian cell and band. As in the serial GR operator,
// use the actual (possibly odd) Gauss rule and keep its discrete domain.
#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>

#include <cuda_runtime.h>

#include "grrad_cuda_moment_data.hpp"
#include "grrad_device.hpp"

namespace grrad::gpu::moments::entropy {

enum class Mode : unsigned char { none, vacuum, beam, interior };
enum Error : unsigned { success, invalid, inconsistent, unresolved };
constexpr unsigned mask = 0xffffffffu;
constexpr double roundoff = 0x1p-46;    // radiation::kMomentRoundoff<double>

__device__ inline bool odd(int i) {
    return (i >= 1 && i < 4) || (i >= 9 && i < 16);
}

struct Pair {
    double even, odd, hEven, hOdd;
};

template <int degree>
struct Fit {
    static constexpr int fields = (degree + 1) * (degree + 1);
    // While integrating, column i contains angular monomials at ordinate i.
    // Once integrated, column i holds row i of the lower Hessian triangle.
    // Odd pitch avoids bank conflicts in the transposed accesses.
    double table[fields][33], shared[fields];
    Pair mass[32];

    __device__ void basis(Vector const& n, int lane) {
        table[0][lane] = 1;
#pragma unroll
        for (int l = 1; l <= degree; ++l) {
            int const b = l * l;
#pragma unroll
            for (int j = 0; j < 2 * l - 1; ++j) {
                table[b + j][lane] = n[0] * table[b + j - 2 * l + 1][lane];
            }
            int const y = l == 1 ? 0 : b - 2;
            table[b + 2 * l - 1][lane] = n[1] * table[y][lane];
            table[b + 2 * l][lane] = n[2] * table[y][lane];
        }
    }

    // Preserve serial summation order for the objective and Armijo test.
    __device__ double sum(double value, double initial = 0) {
        int const lane = threadIdx.x;
        if (lane < fields)
            shared[lane] = value;
        __syncwarp();
        if (lane == 0) {
            for (int j = 0; j < fields; ++j)
                initial += shared[j];
        }
        __syncwarp();
        return __shfl_sync(mask, initial, 0);
    }

    __device__ bool pair(Sample const& s, int lane) {
        basis(s.n, lane);
        double a = 0, b = 0;
#pragma unroll
        for (int i = 0; i < fields; ++i) {
            (odd(i) ? b : a) += shared[i] * table[i][lane];
        }
        if (!(a > fabs(b)))
            return false;
        // The factored difference resolves odd moments even for a+b == a-b
        // in floating point. See gray::angular::massPair.
        double const inv = 1 / ((a + b) * (a - b)), square = inv * inv;
        double const factor = 2 * s.weight * (square * square);
        double const norm = a * a + b * b, cross = 2 * a * b;
        double const e = factor * (norm * norm + cross * cross), o = -2 * factor * norm * cross;
        double const derivative = 4 * inv;
        mass[lane] = {e, o, derivative * (a * e - b * o), derivative * (a * o - b * e)};
        return true;
    }

    // Negative gradient and Hessian of alpha.target + <1/(3 (alpha.m)^3)>.
    // Each lane integrates one row in quadrature order. The small private
    // triangle rows are indexed by compile-time constants after unrolling.
    __device__ bool evaluate(Sample const* samples, int half, double alpha, double target,
        double& objective, double& residual) {
        int const lane = threadIdx.x;
        double row[fields]{};
        double value = 0;
        if (lane < fields)
            shared[lane] = alpha;
        __syncwarp();
        for (int start = 0; start < half; start += 32) {
            int const count = half - start < 32 ? half - start : 32;
            bool const valid = lane >= count || pair(samples[start + lane], lane);
            __syncwarp();
            if (!__all_sync(mask, valid))
                return false;
            if (lane < fields) {
                for (int q = 0; q < count; ++q) {
                    Pair const& p = mass[q];
                    double const m = table[lane][q];
                    value += (odd(lane) ? p.odd : p.even) * m;
                    double const even = p.hEven * m, cross = p.hOdd * m;
#pragma unroll
                    for (int j = 0; j < fields; ++j) {
                        if (j <= lane)
                            row[j] += (odd(lane) == odd(j) ? even : cross) * table[j][q];
                    }
                }
            }
            __syncwarp();
        }
        if (lane < fields) {
#pragma unroll
            for (int j = 0; j < fields; ++j) {
                if (j <= lane)
                    table[j][lane] = row[j];
            }
        }
        objective = sum(alpha * (target + value / 3));
        residual = value - target;
        return isfinite(objective);
    }

    // Each lane eliminates one row. The lower factor and right-hand side
    // are updated in the same column order as gray::solve.
    __device__ bool solve(double& step) {
        int const i = threadIdx.x;
        for (int j = 0; j < fields; ++j) {
            double const pivot = __shfl_sync(mask, i == j ? table[j][i] : 0., j);
            if (!(pivot > 0 && isfinite(pivot)))
                return false;
            double const diagonal = sqrt(pivot);
            if (i == j) {
                table[j][i] = diagonal;
                step /= diagonal;
            } else if (i > j && i < fields) {
                table[j][i] /= diagonal;
            }
            __syncwarp();
            double const rhs = __shfl_sync(mask, step, j);
            if (i > j && i < fields) {
                double const l = table[j][i];
                step -= l * rhs;
                for (int k = j + 1; k <= i; ++k)
                    table[k][i] -= l * table[j][k];
            }
            __syncwarp();
        }
        for (int j = fields - 1; j >= 0; --j) {
            if (i == j) {
                for (int k = j + 1; k < fields; ++k)
                    step -= table[j][k] * shared[k];
                step /= table[j][j];
                shared[j] = step;
            }
            __syncwarp();
        }
        return __all_sync(mask, isfinite(step));
    }

    __device__ Error invert(
        double const* u, Sample const* samples, int half, double* dual, Mode& mode) {
        int const lane = threadIdx.x;
        double const energy = u[0], component = lane < fields ? u[lane] : 0.;
        if (!__all_sync(mask, isfinite(component)) || energy < 0)
            return invalid;
        if (energy == 0) {
            if (!__all_sync(mask, component == 0))
                return invalid;
            if (!lane)
                mode = Mode::vacuum;
            return success;
        }
        double const target = component / energy;
        Vector n{{u[1] / energy, u[2] / energy, u[3] / energy}};
        double const maxComponent = fmax(fabs(n[0]), fmax(fabs(n[1]), fabs(n[2])));
        if (!(maxComponent <= 1 + roundoff))
            return invalid;
        // Match the scaled three-argument host hypot at the beam threshold.
        double const x = maxComponent ? n[0] / maxComponent : 0.;
        double const y = maxComponent ? n[1] / maxComponent : 0.;
        double const z = maxComponent ? n[2] / maxComponent : 0.;
        double const f = maxComponent * sqrt(x * x + y * y + z * z);
        if (!(f <= 1 + roundoff))
            return invalid;
        if (f >= 1 - roundoff) {
            if (!lane) {
                for (int i = 0; i < 3; ++i)
                    n[i] /= f;
                basis(n, 0);
            }
            __syncwarp();
            if (!__all_sync(mask,
                    lane < 4 || lane >= fields || fabs(target - table[lane][0]) <= 8 * roundoff))
                return inconsistent;
            if (!lane) {
                mode = Mode::beam;
                for (int i = 0; i < 3; ++i)
                    dual[i] = n[i];
            }
            return success;
        }
        if (!__all_sync(mask, fabs(target) <= 1 + roundoff))
            return invalid;
        double scale = odd(lane) ? fabs(target) : 0.;
        for (int stride = 16; stride; stride /= 2) {
            scale = fmax(scale, __shfl_xor_sync(mask, scale, stride));
        }
        double alpha = lane == 0 ? 1. : 0.;
        double objective, residual;
        if (!evaluate(samples, half, alpha, target, objective, residual))
            return unresolved;
        for (int iteration = 0; iteration < 80; ++iteration) {
            if (!(objective > 0))
                return unresolved;
            if (__all_sync(mask, fabs(residual) <= 3.e-13 * (odd(lane) ? scale : 1.))) {
                if (lane < fields)
                    dual[lane] = alpha;
                if (!lane)
                    mode = Mode::interior;
                return success;
            }
            double step = residual;
            if (!solve(step))
                return unresolved;
            double const descent = sum(step * residual);
            double const bound = objective + roundoff * sum(fabs(alpha * target), fabs(objective));
            bool accepted = false;
            for (double fraction = 1.; fraction > 1.e-10; fraction *= .5) {
                double const trial = alpha + fraction * step;
                double next;
                if (evaluate(samples, half, trial, target, next, residual) &&
                    next <= bound - 1.e-4 * fraction * descent) {
                    alpha = trial;
                    objective = next;
                    accepted = true;
                    break;
                }
            }
            if (!accepted)
                return unresolved;
        }
        return unresolved;
    }
};

template <int degree>
__global__ void invert(Input in, int half, double* dual, Mode* modes, unsigned* failure) {
    __shared__ Fit<degree> fit;
    std::size_t const point = blockIdx.x;
    auto const base = point * Fit<degree>::fields;
    auto const error = fit.invert(in.local + base, in.samples, half, dual + base, modes[point]);
    if (error != success && !threadIdx.x)
        atomicMax(failure, unsigned(error));
}

inline void reconstruct(Layout const& layout, Input in, double* dual, Mode* modes) {
    using grrad::detail::checkCuda;
    using grrad::detail::DeviceArray;
    DeviceArray<unsigned> failure(1);
    checkCuda(cudaMemset(failure.get(), 0, sizeof(unsigned)));
    auto const points = layout.cells * layout.bands;
    int const half = layout.directions / 2;
    switch (layout.degree) {
    case 2:
        invert<2><<<points, 32>>>(in, half, dual, modes, failure.get());
        break;
    case 3:
        invert<3><<<points, 32>>>(in, half, dual, modes, failure.get());
        break;
    case 4:
        invert<4><<<points, 32>>>(in, half, dual, modes, failure.get());
        break;
    default:
        throw std::invalid_argument("Unsupported GR gray entropy degree");
    }
    checkCuda(cudaGetLastError());
    unsigned status;
    failure.read(&status);
    if (status == invalid)
        throw std::domain_error("Invalid CUDA GR gray radiation moments");
    if (status == inconsistent)
        throw std::domain_error("Inconsistent CUDA GR beam moments");
    if (status != success)
        throw std::domain_error("CUDA GR gray entropy inversion failed on this angular grid");
}

}    // namespace grrad::gpu::moments::entropy
