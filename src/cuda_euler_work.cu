// Local work at synchronized endpoints. The register contains
// the sum over accepted substeps, including each fine mortar separately.
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <memory>
#include <stdexcept>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_euler_work.hpp"

namespace astro_cuda::hydro {
namespace {

using State = Modes<3, false>;
constexpr int threads = 128;
constexpr int kickCells = 16;
enum Flag { deficit = 1, invalid = 2, moved = 4, incomplete = 8 };
thread_local std::size_t completed = 0, heatSweeps = 0;

// The velocity shift acts on every mode. Only its mean work is replaced
// by mass-flux work. Overwrite the first debit on every attempt.
template <bool first>
__global__ void kick(EulerView view, double const *acceleration, double half, double *work,
    double const *residualWork, int *flags) {
    int const i = blockIdx.x * kickCells + threadIdx.y;
    if (i >= view.count) return;
    int const m = threadIdx.x;
    auto &u = view.state[i].value;
    double const rho = u[3][m];
    double energy = 0;
    for (int d = 0; d < 3; ++d) {
        double const dv = half * acceleration[3 * std::size_t(i) + d];
        double const dp = rho * dv;
        energy += dv * (u[d][m] + 0.5 * dp);
        u[d][m] += dp;
    }
    u[4][m] += energy;
    if (m == 0) {
        if constexpr (first) {
            work[i] = -energy;
        } else {
            work[i] = (work[i] + residualWork[i]) - energy;
            if (!i) *flags = 0;
        }
    }
}

// Mirror amr::gravity_work::reserve. Bound the thermal energy of the
// whole polynomial in its mean-velocity frame, including kinetic energy
// from the nonconstant momentum modes.
__device__ double reserve(State const &state) {
    auto const &u = state.value;
    double const rho = u[3][0];
    if (!(rho > 0)) return 0;
    double v[3], fluctuation[3]{};
    double speed2 = 0;
    for (int d = 0; d < 3; ++d) {
        v[d] = u[d][0] / rho;
        speed2 += v[d] * v[d];
    }
    double lower = rho;
    double thermal = u[4][0] - 0.5 * rho * speed2;
    for (int m = 1; m < Basis<3>::modes; ++m) {
        double const r = u[3][m];
        lower -= fabs(r);
        double e = u[4][m] + 0.5 * speed2 * r;
        for (int d = 0; d < 3; ++d) {
            double const p = u[d][m];
            e -= v[d] * p;
            fluctuation[d] += fabs(p - v[d] * r);
        }
        thermal -= fabs(e);
    }
    if (!(lower > 0 && thermal > 0)) return 0;
    double kinetic = 0;
    for (double p : fluctuation) kinetic += p * p;
    return fmax(0., thermal - 0.5 * kinetic / lower - 32 * DBL_EPSILON * u[4][0]);
}

__device__ int status(State const &state, double delta) {
    double const energy = state.value[4][0];
    double const next = energy + delta;
    if (!isfinite(next)) return invalid;
    return delta < 0 && next < energy - reserve(state) ? deficit : 0;
}

// Gather both orientations of each ordinary face and each incident
// mortar. A positive level difference means the neighbor is finer.
// Only cells touching a level boundary search the sparse row table.
template <class Visit>
__device__ bool neighbors(EulerView const &view, int i, Visit visit) {
    auto const &cell = view.cells[i];
    bool mixed = false;
    for (int d = 0; d < 3; ++d) {
        int const lo = cell.low[d], hi = cell.high[d];
        std::size_t const base = std::size_t(d) * view.count;
        if (lo >= 0) visit(lo, base + lo, false, 0);
        if (hi >= 0) visit(hi, base + i, true, 0);
        mixed |= lo < 0 || hi < 0;
    }
    if (!mixed) return true;
    int l = 0, r = view.rowCount;
    while (l < r) {
        int const j = l + (r - l) / 2;
        if (view.rows[j].cell < i) l = j + 1;
        else r = j;
    }
    // Every missing same-level face in a periodic local batch has a
    // mortar. The row is already ordered for the DG lift.
    if (l == view.rowCount || view.rows[l].cell != i || view.rows[l].first < 0) return false;
    for (int k = view.rows[l].first; k >= 0;) {
        if (k >= view.faces) return false;
        auto const &edge = view.mortars[k];
        bool const coarse = edge.coarse == i;
        visit(coarse ? edge.fine : edge.coarse, 3 * std::size_t(view.count) + k,
            coarse == bool(edge.coarseSide), coarse ? 1 : -1);
        k = coarse ? edge.nextCoarse : edge.nextFine;
    }
    return true;
}

__global__ void gather(EulerView view, double const *previous, double const *potential,
    double *work, int *flags) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= view.count) return;
    double const mid = 0.5 * (previous[i] + potential[i]);
    double delta = work[i];
    bool const complete = neighbors(view, i, [&](int j, std::size_t slot, bool left, int difference) {
        double const other = 0.5 * (previous[j] + potential[j]);
        double const drop = 0.5 * (left ? mid - other : other - mid);
        // Ordinary planes store dt F / h, mortars store dt F. On a mixed
        // subface the same extensive work occupies eight times the volume
        // on the coarse side.
        double mass = view.mass[slot];
        if (difference) {
            mass /= view.cells[difference > 0 ? j : i].h;
            if (difference > 0) mass *= 0.125;
        }
        delta += mass * drop;
    });
    work[i] = delta;
    int const bits = complete ? status(view.state[i], delta) : incomplete;
    if (bits) atomicOr(flags, bits);
}

// The density and energy jump indicator matches HydroImpl::adapt. Each
// cell retains the strongest request from any of its incident subfaces.
// A missing row is reported in the same byte stream as the tags.
__global__ void mark(EulerView view, double threshold, unsigned char *tags) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= view.count) return;
    double indicator = 0;
    bool const complete = neighbors(view, i, [&](int j, std::size_t, bool, int) {
        for (int f = 3; f <= 4; ++f) {
            double const a = view.state[i].value[f][0];
            double const b = view.state[j].value[f][0];
            indicator = fmax(indicator, fabs(b - a) / fmax(a, b));
        }
    });
    tags[i] = !complete ? 255 : indicator >= threshold ? 2 : indicator >= 0.5 * threshold ? 1 : 0;
}

__global__ void checkRemap(EulerView view, double const *work, int *flags) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= view.count) return;
    int const bits = status(view.state[i], work[i]);
    if (bits) atomicOr(flags, bits);
}

// The mass register has been fully consumed. Use its first two planes
// for donor balances and scaling factors only on the cold-cell path.
__global__ void balances(EulerView view, double const *work, int *flags) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= view.count) return;
    view.mass[i] = reserve(view.state[i]) + work[i];
    if (!i) *flags = 0;
}

// Report the same extensive offer to each endpoint in its own density
// units. Conversion between the two is an exact power of two. Freeze the
// budgets for the entire sweep so each cell writes only its own update.
template <bool transfer>
__global__ void sweep(EulerView view, double *work, int *flags) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= view.count) return;
    double const a = view.mass[i];
    auto *share = view.mass + view.count;
    double result = transfer ? work[i] : 0;
    bool const complete = neighbors(view, i, [&](int j, std::size_t, bool, int difference) {
        double const b = view.mass[j];
        if (!((a < 0 && b > 0) || (a > 0 && b < 0))) return;
        double const ratio = difference > 0 ? 0.125 : difference < 0 ? 8. : 1.;
        double const offer = fmin(fabs(a), fabs(b) * ratio);
        if constexpr (transfer) {
            double const amount = offer * fmin(share[i], share[j]);
            result += a > 0 ? -amount : amount;
        } else {
            result += offer;
        }
    });
    if constexpr (transfer) {
        int const bits = complete ?
            status(view.state[i], result) | (result != work[i] ? moved : 0) : incomplete;
        work[i] = result;
        if (bits) atomicOr(flags, bits);
    } else {
        share[i] = result > 0 ? (fabs(a) >= result ? 1. : fabs(a) / result) : 0.;
    }
}

__global__ void commit(State *state, double const *work, int count) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count) state[i].value[4][0] += work[i];
}

}    // namespace

struct EulerWork::Impl {
    Buffer<double> work;
    Buffer<int> flags{1};
};

EulerWork::EulerWork() : impl_(std::make_unique<Impl>()) {}
EulerWork::~EulerWork() = default;

void EulerWork::first(EulerView view, double const *acceleration, double half) {
    impl_->work.reserve(view.count);
    int const blocks = 1 + (view.count - 1) / kickCells;
    kick<true><<<blocks, dim3(Basis<3>::modes, kickCells)>>>(view, acceleration, half,
        impl_->work.data(), nullptr, nullptr);
    check(cudaGetLastError(), "Euler first gravity kick");
}

double *EulerWork::data() const {
    return impl_->work.data();
}

double *EulerWork::beginRemap(EulerView view) {
    impl_->work.reserve(std::size_t(view.count) + 1);
    return data();
}

void EulerWork::settleRemap(EulerView view) {
    auto *flags = impl_->flags.data();
    check(cudaMemset(flags, 0, sizeof(int)), "Euler remap status reset");
    int const cells = 1 + (view.count - 1) / threads;
    checkRemap<<<cells, threads>>>(view, data(), flags);
    check(cudaGetLastError(), "Euler binding remap check");
    settle(view);
}

void EulerWork::tag(EulerView view, double threshold, unsigned char *hostTags) {
    if (!(threshold > 0 && std::isfinite(threshold)))
        throw std::invalid_argument("AMR threshold must be finite and positive");
    auto *tags = reinterpret_cast<unsigned char *>(view.mass);
    int const cells = 1 + (view.count - 1) / threads;
    mark<<<cells, threads>>>(view, threshold, tags);
    check(cudaGetLastError(), "Euler refinement tags");
    check(cudaMemcpy(hostTags, tags, view.count, cudaMemcpyDeviceToHost), "Euler tag download");
    recordTransfer(cudaMemcpyDeviceToHost, view.count);
    if (std::memchr(hostTags, 255, view.count))
        throw std::logic_error("Incomplete Euler tag mortar table");
}

void EulerWork::finish(EulerView view, double const *acceleration, double half,
    double const *previous, double const *potential, double const *residualWork) {
    auto *work = impl_->work.data();
    auto *flags = impl_->flags.data();
    int const blocks = 1 + (view.count - 1) / kickCells;
    kick<false><<<blocks, dim3(Basis<3>::modes, kickCells)>>>(view, acceleration, half,
        work, residualWork, flags);
    check(cudaGetLastError(), "Euler second gravity kick");
    int const cells = 1 + (view.count - 1) / threads;
    gather<<<cells, threads>>>(view, previous, potential, work, flags);
    check(cudaGetLastError(), "Euler gravitational face work");
    settle(view);
    ++completed;
}

void EulerWork::settle(EulerView view) {
    auto *work = data();
    auto *flags = impl_->flags.data();
    int const cells = 1 + (view.count - 1) / threads;
    for (int pass = 0;; ++pass) {
        int bits;
        impl_->flags.download(&bits, 1);
        if (bits & incomplete) throw std::logic_error("Incomplete Euler work mortar table");
        if (bits & invalid) throw std::domain_error("Nonfinite gravitational work");
        if (!(bits & deficit)) break;
        if (pass == 24 || (pass && !(bits & moved)))
            throw std::domain_error("Insufficient neighboring heat for gravitational work");
        balances<<<cells, threads>>>(view, work, flags);
        check(cudaGetLastError(), "Euler thermal reserve");
        sweep<false><<<cells, threads>>>(view, work, flags);
        check(cudaGetLastError(), "Euler thermal offers");
        sweep<true><<<cells, threads>>>(view, work, flags);
        check(cudaGetLastError(), "Euler thermal transfers");
        ++heatSweeps;
    }
    commit<<<cells, threads>>>(view.state, work, view.count);
    check(cudaGetLastError(), "Euler work update");
}

std::size_t completedEulerWork() noexcept { return completed; }
std::size_t eulerHeatSweeps() noexcept { return heatSweeps; }

}    // namespace astro_cuda::hydro
