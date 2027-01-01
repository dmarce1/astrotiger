// Volume-adjoint transfers, field work and joint gas and particle kicks on
// a fixed hierarchy. The Poisson interior never leaves the device.
#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

#include <cuda_runtime.h>

#include "physical_constants.hpp"
#include "cuda_common.cuh"
#include "cuda_euler_field.hpp"
#include "cuda_euler_particles.cuh"
#include "cuda_gravity.hpp"

namespace astro_cuda::hydro {
namespace {

std::size_t cube(int n) {
    return std::size_t(n) * n * n;
}

// A separate donor list per tile, in original mesh order. A field thread
// visits just the intersecting cells in those patches. No atomic density
// updates, nor one reverse index per leaf-field intersection, are needed.
struct Sources {
    Buffer<EulerPatch> boxes;
    Buffer<int> lists;
    int leaves = 0;

    Sources(Geometry g, EulerPatch const *patches, int count) {
        int const n = g.bins;
        int const total = int(cube(n));
        std::vector<int> offsets(total + 1);
        auto const visit = [&](auto const &add) {
            for (int p = 0; p < count; ++p) {
                auto const &box = patches[p];
                int lo[3], hi[3];
                for (int d = 0; d < 3; ++d) {
                    lo[d] = box.lo[d] * g.width / box.n / tile;
                    hi[d] = (box.hi[d] * g.width - 1) / box.n / tile;
                }
                for (int i = lo[0]; i <= hi[0]; ++i)
                    for (int j = lo[1]; j <= hi[1]; ++j)
                        for (int k = lo[2]; k <= hi[2]; ++k)
                            add((i * n + j) * n + k, p);
            }
        };
        for (int p = 0; p < count; ++p) {
            auto const &box = patches[p];
            if (box.n <= 0 || box.n > INT_MAX / g.width)
                throw std::length_error("Periodic gravity overlap exceeds index range");
            int size = 1;
            for (int d = 0; d < 3; ++d)
                size *= box.hi[d] - box.lo[d];
            leaves += size;
        }
        visit([&](int i, int) { ++offsets[i + 1]; });
        std::size_t size = offsets.size();
        for (int &offset : offsets) {
            size += offset;
            if (size > INT_MAX)
                throw std::length_error("Too many CUDA gravity patch intersections");
            offset = int(size);
        }
        std::vector<int> list(offsets);
        list.resize(size);
        visit([&](int i, int p) { list[offsets[i]++] = p; });
        boxes.upload(patches, count);
        lists.upload(list.data(), list.size());
    }
};

// One-dimensional integer overlaps on a common lattice. For deposition
// the leaf width is w and the Poisson cell width is n. For interpolation
// these roles are reversed.
struct Segment {
    int lo, hi;
    __device__ Segment(int i, int h) : lo(i * h), hi(lo + h) {}
    __device__ int width(int i, int h) const {
        return min(hi, (i + 1) * h) - max(lo, i * h);
    }
};

__global__ void deposit(Geometry g, EulerPatch const *boxes, int const *lists,
    Modes<3, false> const *state, double *rhs) {
    auto const p = index();
    int const x = int(p >> (2 * g.shift));
    if (x >= g.width) return;
    int const w = g.width;
    int const y = int(p >> g.shift) & (w - 1), z = int(p) & (w - 1);
    int const b = (x / tile * g.bins + y / tile) * g.bins + z / tile;
    double rho = 0.;
    for (int t = lists[b]; t < lists[b + 1]; ++t) {
        auto const &box = boxes[lists[t]];
        int const n = box.n;
        Segment const a(x, n), c(y, n), d(z, n);
        int const i0 = max(box.lo[0], a.lo >> g.shift);
        int const j0 = max(box.lo[1], c.lo >> g.shift);
        int const k0 = max(box.lo[2], d.lo >> g.shift);
        int const i1 = min(box.hi[0], ((a.hi - 1) >> g.shift) + 1);
        int const j1 = min(box.hi[1], ((c.hi - 1) >> g.shift) + 1);
        int const k1 = min(box.hi[2], ((d.hi - 1) >> g.shift) + 1);
        if (i0 >= i1 || j0 >= j1 || k0 >= k1) continue;
        int const ny = box.hi[1] - box.lo[1], nz = box.hi[2] - box.lo[2];
        double const inv = 1. / (double(n) * n * n);
        for (int i = i0; i < i1; ++i) {
            for (int j = j0; j < j1; ++j) {
                int const row = ((i - box.lo[0]) * ny + j - box.lo[1]) * nz + box.start;
                double const area = double(a.width(i, w)) * c.width(j, w);
                for (int k = k0; k < k1; ++k) {
                    auto const &cell = state[row + (k - box.lo[2])];
                    rho += (cell.value[3][0] * inv) * (area * d.width(k, w));
                }
            }
        }
    }
    rhs[p] = rho;
}

// As in Solver::solveScalar, center twice before power-of-two scaling.
// Only the source norm and convergence scalar cross the device boundary.
struct Scale {
    double background, correction, factor, norm, gauge;
    double units;
    int exponent;
};

enum class Pass { mean, correct, peak, norm, gauge };

template <Pass op>
__device__ double combine(double x, double y) {
    if constexpr (op == Pass::peak) return fmax(x, y);
    return x + y;
}

template <Pass op, bool final>
__global__ void reduce(Geometry g, double *v, std::size_t size, double *partial, Scale *s) {
    __shared__ double sums[threads];
    double local = 0.;
    for (auto p = index(); p < size; p += std::size_t(gridDim.x) * blockDim.x) {
        double x = v[p];
        if constexpr (!final) {
            if constexpr (op == Pass::correct) {
                x -= s->background;
            } else if constexpr (op == Pass::peak) {
                x = (x - s->background) - s->correction;
                v[p] = x;
                x = fabs(x);
            } else if constexpr (op == Pass::norm) {
                x *= s->factor;
                v[p] = x;
                x *= x;
            } else if constexpr (op == Pass::mean) {
                // Scale before summation to avoid overflow of the volume integral.
                x /= double(size);
            }
        }
        local = combine<op>(local, x);
    }
    int const lane = threadIdx.x;
    sums[lane] = local;
    for (int k = threads / 2; k; k /= 2) {
        __syncthreads();
        if (lane < k) sums[lane] = combine<op>(sums[lane], sums[lane + k]);
    }
    if (lane) return;
    double const result = sums[0];
    if constexpr (!final) {
        partial[blockIdx.x] = result;
    } else if constexpr (op == Pass::mean) {
        s->background = result;
    } else if constexpr (op == Pass::correct) {
        s->correction = ldexp(result, -3 * g.shift);
    } else if constexpr (op == Pass::peak) {
        int exponent = 0;
        if (result > 0 && isfinite(result)) frexp(result, &exponent);
        int const shift = max(-1022, min(1023, -exponent));
        s->factor = -ldexp(1., shift);
        int const power = g.exponent - shift;
        bool const ordinary = power >= -1021 && power <= 1023;
        s->units = ordinary ? ldexp(g.units, power) : g.units;
        s->exponent = ordinary ? 0 : power;
    } else if constexpr (op == Pass::norm) {
        s->norm = sqrt(result);
    } else {
        s->gauge = ldexp(result, -3 * g.shift);
    }
}

__global__ void physical(double *phi, std::size_t size, Scale const *s) {
    auto const p = index();
    if (p >= size) return;
    double const value = (phi[p] - s->gauge) * s->units;
    phi[p] = s->exponent ? ldexp(value, s->exponent) : value;
}

// Reconstruct D = rho - mean from the normalized source. Replace it by
// the local field work and update both endpoint arrays in the same pass.
__global__ void finishField(Geometry g, double const *phi, double *rhs, Scale const *s,
    double *previous, double *defect, bool step) {
    auto const p = index();
    int const i = int(p >> (2 * g.shift));
    int const n = g.width;
    if (i >= n) return;
    int const j = int(p >> g.shift) & (n - 1), k = int(p) & (n - 1);
    auto const pair = [&](int x, int stride) {
        return phi[neighbor(p, x, n, stride, -1)] + phi[neighbor(p, x, n, stride, 1)];
    };
    double const lap = pair(i, n * n) + pair(j, n) + pair(k, 1) - 6. * phi[p];
    double const residual = (rhs[p] / s->factor + s->correction) - ldexp(lap / g.units, -g.exponent);
    rhs[p] = step ? 0.5 * (previous[p] * residual - phi[p] * defect[p]) : 0.;
    previous[p] = phi[p];
    defect[p] = residual;
}

__device__ int coordinate(Cell<3> const &cell, int d, int n) {
    return __double2int_rd((cell.center(d) + .5) * n);
}

__global__ void interpolate(Geometry g, EulerView view, double const *phi, double const *rhs,
    double *potential, double *acceleration, double *work, double inv) {
    int const t = int(index());
    if (t >= view.count) return;
    auto const &cell = view.cells[t];
    int const n = __double2int_rn(1. / cell.metric->h), w = g.width;
    Segment const a(coordinate(cell, 0, n), w), b(coordinate(cell, 1, n), w),
        c(coordinate(cell, 2, n), w);
    double const grad = 0.5 / g.h;
    double value = 0., adjust = 0., force[3]{};
    for (int i = a.lo / n; i * n < a.hi; ++i) {
        for (int j = b.lo / n; j * n < b.hi; ++j) {
            double const area = double(a.width(i, n)) * b.width(j, n);
            for (int k = c.lo / n; k * n < c.hi; ++k) {
                auto const p = g.flatten(i, j, k);
                double const weight = area * c.width(k, n) * inv;
                auto const difference = [&](int d, int stride) {
                    return phi[neighbor(p, d, w, stride, -1)] - phi[neighbor(p, d, w, stride, 1)];
                };
                value += weight * phi[p];
                adjust += weight * rhs[p];
                force[0] += weight * (grad * difference(i, w * w));
                force[1] += weight * (grad * difference(j, w));
                force[2] += weight * (grad * difference(k, 1));
            }
        }
    }
    potential[t] = value;
    work[t] = adjust;
    for (int d = 0; d < 3; ++d)
        acceleration[3 * std::size_t(t) + d] = force[d];
}

// Modes 3,2,1 are the three linear Legendre coefficients in x,y,z.
// The constant velocity kick acts at the DG mass centroid.
__device__ void centroid(EulerView view, int i, double length, double *x) {
    auto const &cell = view.cells[i];
    auto const &rho = view.state[i].value[3];
    int const n = __double2int_rn(1. / cell.metric->h);
    double const h = length / n;
    for (int d = 0; d < 3; ++d)
        x[d] = h * (coordinate(cell, d, n) + .5 + (rho[3 - d] / rho[0]) / 6.);
}

struct Report {
    double binding, maximum;
};

__device__ double magnitude(double const *a) {
    return sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
}

// Device counterpart to KickMoments::correction and RotationFit::solve.
// Symmetrically pivot the three inertia axes. A dependent axis has zero
// spin, and every row is checked against the original torque.
__device__ bool fit(double const *sum, Correction &c) {
    if (!(sum[0] > 0.)) return false;
    double inertia[3][3]{}, raw = 0.;
    double const *force = sum + 1, *torque = sum + 4, *first = sum + 7;
    for (int i = 0; i < 3; ++i) {
        c.center[i] = first[i] / sum[0];
        c.translation[i] = -force[i] / sum[0];
        c.rotation[i] = 0.;
    }
    int p = 10;
    double products[3], target[3], rhs[3];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < i; ++j)
            inertia[i][j] = inertia[j][i] = first[i] * c.center[j] - sum[p++];
        raw += sum[p];
        double const diag = fmax(0., sum[p++] - first[i] * c.center[i]);
        int const a = (i + 1) % 3, b = (i + 2) % 3;
        inertia[a][a] += diag;
        inertia[b][b] += diag;
        // Estimate cancellation before subtracting a nearly radial force.
        double const left = c.center[a] * force[b], right = c.center[b] * force[a];
        products[i] = fabs(left) + fabs(right);
        target[i] = rhs[i] = (left - right) - torque[i];
    }
    double matrix[3][3], largest = 0.;
    for (int i = 0; i < 3; ++i) {
        largest = fmax(largest, inertia[i][i]);
        for (int j = 0; j < 3; ++j) matrix[i][j] = inertia[i][j];
    }
    constexpr double tolerance = 2048 * DBL_EPSILON;
    int order[3] = {0, 1, 2}, rank = 0;
    for (int k = 0; k < 3; ++k) {
        for (int i = k + 1; i < 3; ++i) {
            int const a = order[k], b = order[i];
            if (matrix[b][b] > matrix[a][a]) {
                order[i] = a;
                order[k] = b;
            }
        }
        int const a = order[k];
        if (matrix[a][a] <= tolerance * fmax(raw, largest)) break;
        ++rank;
        for (int i = k + 1; i < 3; ++i) {
            int const b = order[i];
            double const f = matrix[b][a] / matrix[a][a];
            rhs[b] -= f * rhs[a];
            for (int j = k + 1; j < 3; ++j)
                matrix[b][order[j]] -= f * matrix[a][order[j]];
        }
    }
    for (int k = rank - 1; k >= 0; --k) {
        int const a = order[k];
        for (int j = k + 1; j < rank; ++j)
            rhs[a] -= matrix[a][order[j]] * c.rotation[order[j]];
        c.rotation[a] = rhs[a] / matrix[a][a];
    }
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            target[i] -= inertia[i][j] * c.rotation[j];
    return magnitude(target) <= tolerance *
        (magnitude(products) + magnitude(torque) + largest * magnitude(c.rotation));
}

// The first 16 entries follow KickMoments::pack. Accumulate binding energy
// and axis-wise acceleration bounds while the cell data are in registers.
constexpr int entries = 20;

template <bool final, bool mixed = false>
__global__ void moments(EulerView view, Geometry grid, double const *potential,
    double const *acceleration, double *partial, EulerParticle const *bodies, int count,
    double const *field) {
    double sums[entries]{};
    auto const total = std::size_t(view.count) + count;
    for (auto p = index(); p < total; p += std::size_t(gridDim.x) * blockDim.x) {
        if constexpr (final) {
#pragma unroll
            for (int d = 0; d < entries; ++d) {
                double const x = partial[d * view.count + p];
                sums[d] = d < 17 ? sums[d] + x : fmax(sums[d], x);
            }
        } else {
            double const length = grid.length;
            double x[3], f[3], g[3]{}, mass;
            if (!mixed || p < std::size_t(view.count)) {
                for (int d = 0; d < 3; ++d) {
                    g[d] = acceleration[3 * p + d];
                    sums[17 + d] = fmax(sums[17 + d], fabs(g[d]));
                }
                double const rho = view.state[p].value[3][0];
                if (rho == 0.) continue;
                int const n = __double2int_rn(1. / view.cells[p].metric->h);
                double const h = length / n;
                mass = h * h * h * rho;
                centroid(view, int(p), length, x);
                sums[16] += .5 * rho * potential[p] / (double(n) * n * n);
            } else {
                auto const &body = bodies[p - view.count];
                mass = body.mass;
                for (int d = 0; d < 3; ++d) x[d] = body.position[d];
                double const phi = particle::Cloud(grid, body).gather(grid, field, g);
                sums[16] += .5 * mass * phi / (length * length * length);
            }
            sums[0] += mass;
            int q = 10;
#pragma unroll
            for (int d = 0; d < 3; ++d) {
                f[d] = mass * g[d];
                sums[1 + d] += f[d];
                sums[7 + d] += mass * x[d];
#pragma unroll
                for (int j = 0; j <= d; ++j) sums[q++] += mass * x[d] * x[j];
            }
            for (int d = 0; d < 3; ++d) {
                int const a = (d + 1) % 3, b = (d + 2) % 3;
                sums[4 + d] += x[a] * f[b] - x[b] * f[a];
            }
        }
    }
    constexpr int warps = threads / 32;
    __shared__ double rows[warps][entries];
    int const lane = threadIdx.x % 32, warp = threadIdx.x / 32;
#pragma unroll
    for (int d = 0; d < entries; ++d) {
        double x = sums[d];
        for (int k = 16; k; k /= 2) {
            double const y = __shfl_down_sync(0xffffffffu, x, k);
            x = d < 17 ? x + y : fmax(x, y);
        }
        if (!lane) rows[warp][d] = x;
    }
    __syncthreads();
    if (threadIdx.x < entries) {
        int const d = threadIdx.x;
        double x = rows[0][d];
        for (int j = 1; j < warps; ++j)
            x = d < 17 ? x + rows[j][d] : fmax(x, rows[j][d]);
        partial[d * gridDim.x + blockIdx.x] = x;
    }
}

__global__ void balance(double const *sums, double length, Correction *c, Report *result) {
    auto &out = *result;
    out.binding = sums[16];
    if (!fit(sums, *c)) {
        out.maximum = -1.;
        return;
    }
    out.maximum = sums[17] + sums[18] + sums[19];
    for (int d = 0; d < 3; ++d)
        out.maximum += fabs(c->translation[d]) + 2 * length * fabs(c->rotation[d]);
}

__global__ void correct(EulerView view, double length, double *acceleration, Correction const *c) {
    auto const p = index();
    if (p >= std::size_t(view.count) || view.state[p].value[3][0] == 0.) return;
    double x[3];
    centroid(view, int(p), length, x);
    for (int d = 0; d < 3; ++d) x[d] -= c->center[d];
    for (int d = 0; d < 3; ++d) {
        int const a = (d + 1) % 3, b = (d + 2) % 3;
        double const spin = c->rotation[a] * x[b] - c->rotation[b] * x[a];
        acceleration[3 * p + d] += c->translation[d] + spin;
    }
}

}    // namespace

struct EulerField::Impl {
    Geometry grid;
    Gravity solver;
    Sources sources;
    std::unique_ptr<particle::System> particles;
    std::size_t cells;
    unsigned fieldGroups, leafGroups;
    Buffer<double> previous, defect, phi, old, force, work, partial;
    Buffer<Scale> scale{1};
    Buffer<Correction> correction{1};
    Buffer<Report> report{1};
    Report diagnostics{};
    double residual = 0.;
    bool initialized = false;

    static Geometry geometry(int width, double length, double constant) {
        if (width < 2 || width > 2048 || (width & (width - 1)) ||
            !(length > 0. && constant > 0. && std::isfinite(length) && std::isfinite(constant)))
            throw std::invalid_argument("Invalid periodic CUDA gravity geometry");
        int shift = 0;
        for (int n = width; n > 1; n /= 2) ++shift;
        double const h = length / width;
        constexpr long double pi = PhysicalConstants::pi();
        int power;
        double const units = double(std::frexp(4 * pi * constant * h * h, &power));
        return {width, shift, (width + tile - 1) / tile, h, length, units, power};
    }

    Impl(int width, double length, double constant, EulerPatch const *patches, int count,
        void const *initial, int number, particle::System const *prior)
      : grid(geometry(width, length, constant))
      , solver(width, 2, true)
      , sources(grid, patches, count)
      , particles(number || prior ? std::make_unique<particle::System>(
            grid, sources.boxes.data(), sources.lists.data(), constant, initial, number, prior) : nullptr)
      , cells(cube(width))
      , fieldGroups(std::min(blocks(cells), 1024u))
      , leafGroups(std::min(blocks(std::size_t(sources.leaves) +
            (particles ? particles->count : 0)), 1024u))
      , previous(cells)
      , defect(cells)
      , phi(sources.leaves)
      , old(sources.leaves)
      , force(3 * std::size_t(sources.leaves))
      , work(sources.leaves)
      , partial(std::max(fieldGroups, entries * leafGroups)) {}

    template <Pass op>
    void reduceField(double *values) {
        reduce<op, false><<<fieldGroups, threads>>>(grid, values, cells, partial.data(), scale.data());
        reduce<op, true><<<1, threads>>>(grid, partial.data(), fieldGroups, nullptr, scale.data());
        check(cudaGetLastError(), "CUDA Euler gravity field reduction");
    }

    void solve(EulerView view, bool step) {
        if (view.count != sources.leaves || (step && !initialized))
            throw std::logic_error("Inconsistent resident Euler gravity layout");
        auto *rhs = solver.periodicSource();
        auto const size = blocks(cells);
        deposit<<<size, threads>>>(grid, sources.boxes.data(), sources.lists.data(), view.state, rhs);
        check(cudaGetLastError(), "CUDA Euler density projection");
        if (particles) {
            // Kicks, drifts and rollback preserve the uploaded masses.
#ifdef NDEBUG
            if (initialized)
                particles->deposit<false>(rhs);
            else
#endif
                particles->deposit<true>(rhs);
        }
        reduceField<Pass::mean>(rhs);
        reduceField<Pass::correct>(rhs);
        reduceField<Pass::peak>(rhs);
        reduceField<Pass::norm>(rhs);
        double norm;
        check(cudaMemcpy(&norm, &scale.data()->norm, sizeof(double), cudaMemcpyDeviceToHost),
            "CUDA Euler gravity source norm");
        recordTransfer(cudaMemcpyDeviceToHost, sizeof(double));
        auto *field = solver.solvePeriodic(norm, 1.e-11, 24, residual);
        reduceField<Pass::gauge>(field);
        physical<<<size, threads>>>(field, cells, scale.data());
        if (particles && step) particles->transfer(previous.data(), field);
        finishField<<<size, threads>>>(grid, field, rhs, scale.data(), previous.data(), defect.data(), step);
        check(cudaGetLastError(), "CUDA Euler field work");
        if (step) std::swap(phi, old);
        auto const count = blocks(view.count);
        // cells is the full Poisson width cubed, exactly representable for every supported grid.
        interpolate<<<count, threads>>>(grid, view, field, rhs, phi.data(), force.data(),
            work.data(), 1. / double(cells));
        check(cudaGetLastError(), "CUDA Euler gravity interpolation");

        if (particles) {
            moments<false, true><<<leafGroups, threads>>>(view, grid, phi.data(), force.data(),
                partial.data(), particles->storage->state.data(), particles->count, field);
        } else {
            moments<false><<<leafGroups, threads>>>(view, grid, phi.data(), force.data(),
                partial.data(), nullptr, 0, nullptr);
        }
        auto totals = view;
        totals.count = int(leafGroups);
        moments<true><<<1, threads>>>(totals, grid, nullptr, nullptr, partial.data(),
            nullptr, 0, nullptr);
        balance<<<1, 1>>>(partial.data(), grid.length, correction.data(), report.data());
        check(cudaGetLastError(), "CUDA Euler gravity force and torque fit");
        report.download(&diagnostics, 1);
        if (diagnostics.maximum < 0. || !std::isfinite(diagnostics.maximum) ||
            !std::isfinite(diagnostics.binding))
            throw std::domain_error("Invalid CUDA gravity impulse");
        correct<<<count, threads>>>(view, grid.length, force.data(), correction.data());
        check(cudaGetLastError(), "CUDA Euler gravity acceleration correction");
        if (particles && !step)
            particles->finish(previous.data(), correction.data(), 0., nullptr);
        initialized = true;
    }
};

EulerField::EulerField(int width, double length, double constant, EulerPatch const *patches, int count,
    void const *particles, int number, EulerField const *prior)
  : impl_(std::make_unique<Impl>(width, length, constant, patches, count, particles, number,
        prior ? prior->impl_->particles.get() : nullptr)) {}

EulerField::~EulerField() = default;

void EulerField::solve(EulerView view, bool step) {
    impl_->solve(view, step);
}

double const *EulerField::potential() const {
    return impl_->phi.data();
}

double const *EulerField::previous() const {
    return impl_->old.data();
}

double const *EulerField::acceleration() const {
    return impl_->force.data();
}

double const *EulerField::residualWork() const {
    return impl_->work.data();
}

double EulerField::particleLimit() const {
    return impl_->particles ? impl_->particles->limit : std::numeric_limits<double>::infinity();
}

void EulerField::readParticles(void *out) const {
    if (!impl_->particles) return;
    auto const &p = *impl_->particles;
    auto const size = std::size_t(p.count) * sizeof(EulerParticle);
    check(cudaMemcpy(out, p.storage->state.data(), size, cudaMemcpyDeviceToHost), "CUDA Euler particles");
    recordTransfer(cudaMemcpyDeviceToHost, size);
}

void EulerField::readBindings(double *out) const {
    if (!impl_->particles) return;
    auto &p = *impl_->particles;
    p.storage->debit.reserve(p.count);
    particle::bindings<<<blocks(p.count), threads>>>(p.layout, p.storage->state.data(), p.count,
        impl_->previous.data(), impl_->grid, nullptr, p.storage->debit.data(), nullptr);
    check(cudaGetLastError(), "CUDA Euler particle bindings");
    p.storage->debit.download(out, p.count);
}

void EulerField::particleDrift(double half, double *work) {
    if (impl_->particles)
        impl_->particles->drift(impl_->previous.data(), impl_->correction.data(), half, work);
}

void EulerField::particleFinish(double half, double *work) {
    if (impl_->particles)
        impl_->particles->finish(impl_->previous.data(), impl_->correction.data(), half, work);
}

void EulerField::particleRollback() {
    if (impl_->particles) impl_->particles->undo();
}

void EulerField::particleRemap(EulerField const &old, double *work) const {
    if (!impl_->particles) return;
    auto &p = *impl_->particles;
    if (!old.impl_->particles || p.count != old.impl_->particles->count)
        throw std::logic_error("Mismatched Euler particle remap");
    p.storage->debit.reserve(p.count);
    particle::bindings<<<blocks(p.count), threads>>>(p.layout, p.storage->state.data(), p.count,
        impl_->previous.data(), old.impl_->grid, old.impl_->previous.data(),
        p.storage->debit.data(), p.storage->keys.data());
    check(cudaGetLastError(), "CUDA Euler particle remap");
    p.scatter(p.storage->debit.data(), work);
}

double EulerField::binding() const {
    return impl_->diagnostics.binding;
}

double EulerField::residual() const {
    return impl_->residual;
}

double EulerField::maximum() const {
    return impl_->diagnostics.maximum;
}

void EulerField::read(double *potential, double *acceleration) const {
    auto const n = std::size_t(impl_->sources.leaves);
    if (potential) impl_->phi.download(potential, n);
    if (acceleration) impl_->force.download(acceleration, 3 * n);
}

}    // namespace astro_cuda::hydro
