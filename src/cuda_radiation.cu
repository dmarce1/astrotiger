// Unsplit Cartesian moment transport. The pulse keeps its independent octant
// resident and reflects the face stencil instead of evolving ghost cells.
#include <cmath>
#include <cstddef>
#include <utility>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_hydro.hpp"
#include "cuda_radiation.hpp"

namespace astro_cuda {
namespace {

thread_local std::size_t completedSteps = 0;

struct Neighbor {
    int index;
    bool reflect;
};

__device__ Neighbor neighbor(RadiationGrid grid, int i, int d, int stride, int side) {
    int const width = grid.extent[d];
    int const pos = i / stride % width;
    if (pos + side >= 0 && pos + side < width) {
        return {i + side * stride, false};
    }
    if (grid.mirror < 0) {
        return {i - side * ((width - 1) * stride), false};
    }
    return {side < 0 ? i + grid.mirror * stride : i, true};
}

// M1 HLL, in the same flux-first order as RadiationState<double, 3>.
// The Gaussian pulse has mean energy near unity. DG nodes that need the
// CPU's extreme-magnitude scaling or free-streaming guards reject the batch.
struct M1 {
    double f[4];
};

struct Wave {
    M1 flux;
    double lo, hi;
};

__device__ Wave wave(M1 u, int d) {
    double const e = u.f[3];
    double const norm2 = u.f[0] * u.f[0] + u.f[1] * u.f[1] + u.f[2] * u.f[2];
    double const f = sqrt(norm2) / e;
    double const gap = (1 - f) * (1 + f);
    double const s = sqrt(1 + 3 * gap);
    double const invH = 3 / ((2 + s) * e);
    double const g = 12 * gap / ((1 + s) * (2 + s));
    double const pressureRoot = sqrt(4 - 3 * (norm2 / (e * e)));
    double const beta = 3 * u.f[d] / ((2 + pressureRoot) * e);
    double transverse = 0;
    M1 flux;
    for (int j = 0; j < 3; ++j) {
        double const b = u.f[j] * invH;
        if (j != d) {
            transverse += b * b;
        }
        flux.f[j] = beta * u.f[j];
    }
    flux.f[d] += (pressureRoot - 1) * e / 3;
    flux.f[3] = u.f[d];
    double const inv = 1 / (2 + g);
    double const center = 2 * (u.f[d] * invH) * inv;
    double const half = sqrt(g * (3 * g + 2 * transverse)) * inv;
    return {flux, center - half, center + half};
}

__device__ M1 hll(M1 left, Wave a, M1 right, Wave b, double invTau2) {
    double const lo = fmin(0., fmin(a.lo, b.lo));
    double const hi = fmax(0., fmax(a.hi, b.hi));
    double const upper = hi == lo ? 1 : hi;
    double const inv = 1 / (upper - lo);
    M1 result;
    for (int f = 0; f < 4; ++f) {
        double const jump = (right.f[f] - left.f[f]) * (f == 3 ? invTau2 : 1);
        result.f[f] = (upper * a.flux.f[f] - lo * b.flux.f[f] + upper * lo * jump) * inv;
    }
    return result;
}

__global__ void updateM1(RadiationGrid grid, int count, M1 const *u, M1 *next,
    double courant, double damping, double invTau2) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) {
        return;
    }
    M1 const cell = u[i];
    M1 out = cell;
    for (int d = 0, stride = 1; d < 3; stride *= grid.extent[d], ++d) {
        Wave const local = wave(cell, d);
        for (int side = -1; side <= 1; side += 2) {
            Neighbor const n = neighbor(grid, i, d, stride, side);
            M1 other = u[n.index];
            if (n.reflect) {
                other.f[d] = -other.f[d];
            }
            Wave const remote = wave(other, d);
            auto const flux = side < 0 ? hll(other, remote, cell, local, invTau2) :
                                         hll(cell, local, other, remote, invTau2);
            for (int f = 0; f < 4; ++f) {
                out.f[f] -= side * courant * flux.f[f];
            }
        }
    }
    for (int d = 0; d < 3; ++d) {
        out.f[d] *= damping;
    }
    next[i] = out;
}

// One block evaluates a whole DG cell. Both cells sharing a face use
// identical left and right operands. Recomputing that small Riemann solve
// avoids a global face array and a second kernel launch per derivative.
template <int D>
__device__ M1 evaluate(hydro::Basis<D> const &basis, RadiationModes<D> const &u, int q) {
    M1 state{};
    for (int m = 0; m < basis.modes; ++m) {
        double const weight = basis.evaluate[m][q];
        for (int f = 0; f <= D; ++f) {
            state.f[f == D ? 3 : f] += weight * u.value[f][m];
        }
    }
    return state;
}

// For total degree two, Bernstein coefficients of 1, P1 and P2 have
// magnitudes at most 1, 1 and 2. Mixed modes are products of two P1s.
// This sufficient condition bounds every control's E - |F| from below
// by more than dgM1MinimumTheta's sqrt(epsilon) * E_mean margin.
// Inconclusive cells must run the host limiter, including its node checks.
template <int D>
__device__ bool unlimited(RadiationModes<D> const &cell) {
    double const e = cell.value[D][0];
    double bound = 0;
    for (int f = 0; f <= D; ++f) {
        if (f != D) {
            bound += fabs(cell.value[f][0]);
        }
        for (int m = 1; m < cell.modes; ++m) {
            bound += 2 * fabs(cell.value[f][m]);
        }
    }
    return e > 0x1p-475 && e < 0x1p475 && bound < (1 - 0x1p-20) * e;
}

template <int D, bool resident>
__device__ double dgIncrement(hydro::Basis<D> const *basis, RadiationModes<D> const *input,
    int width, double scale, double invTau2, int *failed, double speedLimit) {
    using B = hydro::Basis<D>;
    using Cell = RadiationModes<D>;
    static_assert(B::modes == Cell::modes && 2 * B::faceNodes <= B::nodes);
    constexpr int entries = (D + 1) * B::modes;
    int const i = blockIdx.x, t = threadIdx.x;
    int const f = t / B::modes, m = t % B::modes;
    auto const &b = *basis;
    __shared__ Cell modes, adjacent[2], increment;
    __shared__ M1 nodes[B::nodes];
    __shared__ double samples[D + 1][B::nodes], projected[D + 1][2][B::surface];
    if (t < entries) {
        modes.value[f][m] = input[i].value[f][m];
        increment.value[f][m] = 0;
    }
    __syncthreads();
    if constexpr (resident) {
        if (t == 0 && !unlimited(modes)) {
            atomicExch(failed, 1);
        }
    }
    if (t < B::nodes) {
        auto const state = evaluate(b, modes, t);
        auto const &u = state.f;
        double const norm2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
        if (!(u[3] > 0x1p-500 && u[3] < 0x1p500 && norm2 < (1 - 1.e-12) * u[3] * u[3])) {
            atomicExch(failed, 1);
        }
        nodes[t] = state;
    }
    __syncthreads();

    // Box::flatten stores the final axis contiguously.
    for (int d = 0, stride = D == 3 ? width * width : width; d < D; ++d, stride /= width) {
        if (t < entries) {
            int const pos = i / stride % width;
            int const low = i + (pos == 0 ? width - 1 : -1) * stride;
            int const high = i + (pos == width - 1 ? 1 - width : 1) * stride;
            adjacent[0].value[f][m] = input[low].value[f][m];
            adjacent[1].value[f][m] = input[high].value[f][m];
        }
        if (t < B::nodes) {
            auto const local = wave(nodes[t], d);
            if constexpr (resident) {
                // A per-direction bound at stage zero also bounds the sum
                // of directional maxima used by HyperSubgrid::beginStep.
                if (speedLimit > 0 && !(local.lo >= -speedLimit && local.hi <= speedLimit)) {
                    atomicExch(failed, 1);
                }
            }
            for (int j = 0; j <= D; ++j) {
                samples[j][t] = local.flux.f[j == D ? 3 : j];
            }
        }
        __syncthreads();
        if (t < (D + 1) * B::lower) {
            int const field = t / B::lower, j = t % B::lower;
            double value = 0;
            for (int q = 0; q < B::nodes; ++q) {
                value += b.derivative[d][j][q] * samples[field][q];
            }
            increment.value[field][b.target[d][j]] += scale * value;
        }
        __syncthreads();
        if (t < 2 * B::faceNodes) {
            int const side = t / B::faceNodes, q = t % B::faceNodes;
            auto const local = nodes[b.endpoint[d][side][q]];
            auto const other = evaluate(b, adjacent[side], b.endpoint[d][1 - side][q]);
            auto const left = side ? local : other;
            auto const right = side ? other : local;
            auto const flux = hll(left, wave(left, d), right, wave(right, d), invTau2);
            for (int j = 0; j <= D; ++j) {
                samples[j][t] = flux.f[j == D ? 3 : j];
            }
        }
        __syncthreads();
        if (t < 2 * (D + 1) * B::surface) {
            int const field = t / (2 * B::surface), side = (t / B::surface) % 2, j = t % B::surface;
            double value = 0;
            for (int q = 0; q < B::faceNodes; ++q) {
                value += b.project[j][q] * samples[field][side * B::faceNodes + q];
            }
            projected[field][side][j] = value;
        }
        __syncthreads();
        if (t < entries) {
            int const j = b.trace[d][m];
            increment.value[f][m] -= scale * (b.lift[d][1][m] * projected[f][1][j] -
                b.lift[d][0][m] * projected[f][0][j]);
        }
        __syncthreads();
    }
    return t < entries ? increment.value[f][m] : 0.;
}

template <int D>
__global__ void dgM1(hydro::Basis<D> const *basis, RadiationModes<D> const *input,
    RadiationModes<D> *output, int width, double scale, double invTau2, int *failed) {
    constexpr int modes = RadiationModes<D>::modes;
    int const t = threadIdx.x;
    double const change = dgIncrement<D, false>(basis, input, width, scale, invTau2, failed, 0.);
    if (t < (D + 1) * modes) {
        output[blockIdx.x].value[t / modes][t % modes] = change;
    }
}

// Fuse each spatial increment with construction of the next IMEX state.
// Five dense rows suffice: start, stages 1 and 2, and increments 0 and 1.
// Stage 3 reuses stage 1, and its final weighted prefix reuses increment 0.
// Only the current input row has neighbor reads. It is never overwritten.
struct ScatteringStage {
    int index;
    double scale, z, invTau2, speedLimit, damping;
    double weight[4], correction[3], finalWeight[3];
};

template <int D>
__global__ void scatterM1(hydro::Basis<D> const *basis, RadiationModes<D> *rows, int width,
    ScatteringStage step, int *failed) {
    using Cell = RadiationModes<D>;
    std::size_t const n = gridDim.x, i = blockIdx.x;
    int const s = step.index, t = threadIdx.x;
    auto const *input = rows + (s == 3 ? 1 : s) * n;
    auto *output = rows + (s == 3 ? 0 : s == 2 ? 1 : s + 1) * n;
    double const change = dgIncrement<D, true>(
        basis, input, width, step.scale, step.invTau2, failed, step.speedLimit);
    __shared__ Cell result;
    if (t < (D + 1) * Cell::modes) {
        int const f = t / Cell::modes, m = t % Cell::modes;
        double const delta = f == D ? change : change - step.z * input[i].value[f][m];
        auto *history = rows + 3 * n + i;
        double value;
        if (s == 3) {
            value = history->value[f][m] + step.weight[3] * delta;
        } else {
            value = rows[i].value[f][m];
            double partial = value;
            for (int j = 0; j <= s; ++j) {
                double const increment = j == s ? delta : history[j * n].value[f][m];
                value += step.weight[j] * increment;
                if (s == 2) {
                    partial += step.finalWeight[j] * increment;
                }
            }
            if (s == 2) {
                history->value[f][m] = partial;
            } else {
                history[s * n].value[f][m] = delta;
            }
            // M1's source is -chi F. Recompute it from the stored stages
            // in the same order as Scattering::update instead of retaining
            // three more source arrays. Energy is unchanged by scattering.
            if (f != D && step.z != 0) {
                for (int j = 0; j <= s; ++j) {
                    value += step.correction[j] * (-step.z * rows[j * n + i].value[f][m]);
                }
                value *= step.damping;
            }
        }
        output[i].value[f][m] = value;
        if (s == 3) {
            result.value[f][m] = value;
        }
    }
    if (s == 3) {
        __syncthreads();
        if (t == 0 && !unlimited(result)) {
            atomicExch(failed, 1);
        }
    }
}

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

template <int order>
struct State {
    double const *u;
    double const *closure;

    __device__ double value(int k, int y, int z) const {
        int const f = component(k, y, z);
        return k > order ? closure[f - Fit<order>::n] : u[f];
    }

    __device__ double flux(Power p, int d) const {
        int const k = p.k + 1, y = p.y + (d == 1), z = p.z + (d == 2);
        if (z == 2) {
            // xx + yy + zz = 1 on the angular sphere.
            return value(k - 2, y, 0) - value(k, y, 0) - value(k, y + 2, 0);
        }
        return value(k, y, z);
    }
};

template <int order>
__global__ void updateGray(RadiationGrid grid, int count, double const *input, double *output,
    double const *closure, int const *failed, double courant, double center, double damping) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) {
        return;
    }
    constexpr int n = Fit<order>::n, q = Fit<order>::m - n;
    auto const *u = input + std::size_t(i) * n;
    auto *next = output + std::size_t(i) * n;
    if (*failed) {
        // Keep later, already queued steps from reading uninitialized data.
        for (int f = 0; f < n; ++f) {
            next[f] = u[f];
        }
        return;
    }
    double out[n];
#pragma unroll
    for (int f = 0; f < n; ++f) {
        out[f] = center * u[f];
    }
    for (int d = 0, stride = 1; d < 3; stride *= grid.extent[d], ++d) {
        if (grid.extent[d] == 1) {
            continue;
        }
        for (int side = -1; side <= 1; side += 2) {
            auto const nbr = neighbor(grid, i, d, stride, side);
            State<order> const v{input + std::size_t(nbr.index) * n,
                closure + std::size_t(nbr.index) * q};
#pragma unroll
            for (int f = 0; f < n; ++f) {
                auto const p = basis(f);
                int const power = d == 0 ? p.k - p.y - p.z : d == 1 ? p.y : p.z;
                double const sign = nbr.reflect && (power % 2) ? -1 : 1;
                int const orientation = nbr.reflect ? -side : side;
                out[f] += (0.5 * courant * sign) * (v.u[f] - orientation * v.flux(p, d));
            }
        }
    }
    next[0] = out[0];
    double const isotropic = (1 - damping) * out[0] / 3;
#pragma unroll
    for (int f = 1; f < n; ++f) {
        next[f] = out[f] * damping + (f == 4 || f == 7 ? isotropic : 0);
    }
}

template <int order>
bool evolve(RadiationGrid grid, void const *input, void *output, int steps,
    double courant, double damping, double faceDepth, AngularRule rule) {
    constexpr int fields = (order + 1) * (order + 1);
    int const nx = grid.extent[0], ny = grid.extent[1], nz = grid.extent[2];
    int const count = nx * ny * nz;
    int const dimensions = (nx > 1) + (ny > 1) + (nz > 1);
    std::size_t const length = std::size_t(count) * fields;
    Buffer<double> old(length), next(length), angular, closure;
    Buffer<int> failed;
    // Copy only the active region. A halo is present on the host for
    // reflected octants, while the generic periodic API is already packed.
    int const pad = grid.mirror < 0 ? 0 : 2;
    constexpr auto bytes = fields * sizeof(double);
    auto const transfer = [&](void *host, cudaMemcpyKind direction) {
        auto const cpu = make_cudaPitchedPtr(host, (nx + pad) * bytes, nx * bytes, ny + pad);
        auto const gpu = make_cudaPitchedPtr(old.data(), nx * bytes, nx * bytes, ny);
        cudaMemcpy3DParms params{};
        params.srcPtr = direction == cudaMemcpyHostToDevice ? cpu : gpu;
        params.dstPtr = direction == cudaMemcpyHostToDevice ? gpu : cpu;
        params.extent = make_cudaExtent(nx * bytes, ny, nz);
        params.kind = direction;
        check(cudaMemcpy3D(&params), "CUDA radiation grid transfer");
        recordTransfer(direction, std::size_t(count) * bytes);
    };
    transfer(const_cast<void *>(input), cudaMemcpyHostToDevice);
    if constexpr (order > 1) {
        angular.upload(rule.data, 3 * (rule.n / 2) + 4 * rule.n);
        rule.data = angular.data();
        closure.reserve(std::size_t(count) * (2 * order + 3));
        int const zero = 0;
        failed.upload(&zero, 1);
    }

    constexpr int threads = 128;
    int const blocks = (count - 1) / threads + 1;
    for (int step = 0; step < steps; ++step) {
        if constexpr (order == 1) {
            double const invTau = 1 / fmax(1., faceDepth);
            updateM1<<<blocks, threads>>>(grid, count, reinterpret_cast<M1 const *>(old.data()),
                reinterpret_cast<M1 *>(next.data()), courant, damping, invTau * invTau);
        } else {
            closeGray<order><<<count, 32>>>(old.data(), closure.data(), rule, failed.data());
            check(cudaGetLastError(), "CUDA radiation entropy closure");
            updateGray<order><<<blocks, threads>>>(grid, count, old.data(), next.data(),
                closure.data(), failed.data(), courant, 1 - dimensions * courant, damping);
        }
        check(cudaGetLastError(), "CUDA radiation transport");
        std::swap(old, next);
    }
    if constexpr (order > 1) {
        int retry;
        failed.download(&retry, 1);
        if (retry) {
            return false;
        }
    }
    transfer(output, cudaMemcpyDeviceToHost);
    completedSteps += steps;
    return true;
}

}    // namespace

template <int D>
bool radiationDerivative(hydro::Basis<D> const &basis, RadiationModes<D> *cells, int width,
    int count, double scale, double depth) {
    Buffer<hydro::Basis<D>> table;
    Buffer<RadiationModes<D>> input, output(count);
    Buffer<int> failed;
    int retry = 0;
    table.upload(&basis, 1);
    failed.upload(&retry, 1);
    input.upload(cells, count);
    double const invTau = 1 / fmax(1., depth);
    dgM1<D><<<count, D == 3 ? 64 : 32>>>(table.data(), input.data(), output.data(), width,
        scale, invTau * invTau, failed.data());
    check(cudaGetLastError(), "CUDA M1 DG derivative");
    failed.download(&retry, 1);
    if (retry) {
        return false;
    }
    output.download(cells, count);
    ++completedSteps;
    return true;
}

template bool radiationDerivative<2>(
    hydro::Basis<2> const &, RadiationModes<2> *, int, int, double, double);
template bool radiationDerivative<3>(
    hydro::Basis<3> const &, RadiationModes<3> *, int, int, double, double);

template <int D>
bool radiationScattering(hydro::Basis<D> const &basis, RadiationModes<D> *cells, int width,
    int count, double dx, double dt, double chi, double depth, int steps, double lastDt,
    ScatteringTable const &table) {
    static_assert(D == 2 || D == 3);
    if (!(width > 0 && count > 0 && count % width == 0 &&
            std::size_t(count / width) == std::size_t(width) * (D == 2 ? 1 : width) &&
            steps > 0 && dt > 0 && std::isfinite(dt) && lastDt > 0 && lastDt <= dt &&
            dx > 0 && std::isfinite(dx) && chi >= 0 && std::isfinite(chi) &&
            depth >= 0 && std::isfinite(depth))) {
        return false;
    }
    Buffer<hydro::Basis<D>> deviceBasis;
    Buffer<RadiationModes<D>> rows(5 * std::size_t(count));
    Buffer<int> failed(1);
    deviceBasis.upload(&basis, 1);
    rows.upload(cells, count);
    check(cudaMemset(failed.data(), 0, sizeof(int)), "CUDA M1 scattering reset");
    double const invTau = 1 / fmax(1., depth);
    for (int k = 0; k < steps; ++k) {
        double const h = k + 1 == steps ? lastDt : dt;
        double const speedLimit = (1 - 0x1p-20) * (dx / h) / (5 * D);
        double const scale = 2 * h / dx;
        double const z = chi * h;
        if (!(speedLimit > 0 && scale > 0 && std::isfinite(scale) && std::isfinite(z))) {
            return false;
        }
        for (int s = 0; s < 4; ++s) {
            ScatteringStage stage{};
            stage.index = s;
            stage.scale = scale;
            stage.z = z;
            stage.invTau2 = invTau * invTau;
            stage.speedLimit = s == 0 ? speedLimit : 0.;
            for (int j = 0; j <= s; ++j) {
                stage.weight[j] = table.weight[s][j];
            }
            if (s != 3) {
                stage.damping = 1 / (1 + z * table.diagonal[s]);
                for (int j = 0; j <= s; ++j) {
                    stage.correction[j] = table.correction[s][j];
                    stage.finalWeight[j] = table.weight[3][j];
                }
            }
            scatterM1<D><<<count, D == 3 ? 64 : 32>>>(
                deviceBasis.data(), rows.data(), width, stage, failed.data());
            check(cudaGetLastError(), "CUDA M1 scattering stage");
        }
    }
    int retry;
    failed.download(&retry, 1);
    if (retry) {
        return false;
    }
    rows.download(cells, count);
    completedSteps += 4 * std::size_t(steps);
    return true;
}

template bool radiationScattering<2>(hydro::Basis<2> const &, RadiationModes<2> *, int, int,
    double, double, double, double, int, double, ScatteringTable const &);
template bool radiationScattering<3>(hydro::Basis<3> const &, RadiationModes<3> *, int, int,
    double, double, double, double, int, double, ScatteringTable const &);

std::size_t radiationSteps() noexcept {
    return completedSteps;
}

bool radiationTransport(int rank, RadiationGrid grid, void const *input, void *output, int steps,
    double courant, double damping, double faceDepth, AngularRule rule) {
    switch (rank) {
    case 1:
        return evolve<1>(grid, input, output, steps, courant, damping, faceDepth, rule);
    case 2:
        return evolve<2>(grid, input, output, steps, courant, damping, faceDepth, rule);
    case 3:
        return evolve<3>(grid, input, output, steps, courant, damping, faceDepth, rule);
    default:
        return false;
    }
}

}    // namespace astro_cuda
