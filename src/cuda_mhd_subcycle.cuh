#pragma once

// Internal CUDA kernels for SSPRK local time stepping. A donor contributes
// to at most one parent band, even at a corner shared by multiple mortars.
__global__ void saveBand(SubcyclePlan::Donor const *donors, double const *rates,
    double *dense, int start, int count, int width, int order, int stage, double dt) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count * width)
        return;
    int const donor = start + i / width;
    dense[(size_t(donor) * order + stage) * width + i % width] =
        dt * rates[donors[donor].cell * width + i % width];
}

template <int D, int N>
__global__ void parentValues(SubcyclePlan::Donor const *donors, int start, int count,
    int width, double const *base, double *state, double const *rates, double *dense,
    double dt, double weight, int next, bool secondHalf) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count * width)
        return;
    int const row = start + i / width, slot = i % width;
    auto const donor = donors[row];
    int const j = donor.cell * width + slot;
    auto *data = dense + size_t(row) * N * width + slot;
    int const magnetic = slot - (8 - D) * B<D, N>::modes;
    int const line = magnetic / B<D, N>::depth;
    bool const shared = magnetic >= 0 && (donor.shared[line / 32] & (1u << (line % 32)));
    // The shared CT trace evolves on the child clock, not the parent's
    // dense polynomial. After the first half, reuse k0 as the new base.
    if (shared && weight != 0.) {
        double const initial = secondHalf ? data[0] : base[j];
        state[j] = initial + weight * ((state[j] - initial) + dt * rates[j]);
        if (next == N && !secondHalf)
            data[0] = state[j];
        return;
    }
    auto &endpoint = data[(N - 1) * width];
    if (weight == 0.)
        endpoint = state[j];
    if (next == N && secondHalf) {
        state[j] = endpoint;
        return;
    }
    // Same stage-matched interpolation as MHD::parentStage.
    if constexpr (N == 2) {
        state[j] = base[j] + (secondHalf ? 1. : .5) * data[0];
    } else {
        double const a = next == 1 ? (secondHalf ? 5. / 8 : .5) :
            next == 2 ? (secondHalf ? 7. / 16 : 3. / 16) : 3. / 8;
        double const b = next == 1 ? (secondHalf ? 3. / 8 : 0.) :
            next == 2 ? (secondHalf ? 5. / 16 : 1. / 16) : 1. / 8;
        state[j] = base[j] + a * data[0] + b * data[width];
    }
}

__global__ void fineValues(int const *donors, int count, int width, double const *base,
    double *state, double *temporary, bool extrapolate, bool restore) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count * width)
        return;
    int const j = donors[i / width] * width + i % width;
    if (restore) {
        state[j] = temporary[i];
    } else {
        temporary[i] = state[j];
        if (extrapolate)
            state[j] += state[j] - base[j];
    }
}

// At a joint start all descendants take their Euler stage from one
// derivative. The second half starts from the completed first half.
template <int D>
__global__ void startLevels(Geometry<D> const *geometry, double *base, double *state,
    double const *rates, int first, int count, int width, double fineDt, bool restart) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count * width)
        return;
    int const j = first * width + i;
    if (restart)
        base[j] = state[j];
    state[j] = base[j] + fineDt * geometry[first + i / width].period * rates[j];
}
