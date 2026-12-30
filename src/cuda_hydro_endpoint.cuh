// Included inside euler_step.
// A 2D cell has 16 points and 30 coefficients. Each half of a warp
// stages one cell in two loads per lane and reduces its own wave bounds.
__device__ void planarLoad(Modes<2, false> &u, Modes<2, false> const &v, int q) {
    constexpr int m = Basis<2>::modes;
    for (int j = q; j < Modes<2, false>::fields * m; j += Basis<2>::nodes)
        u.value[j / m][j % m] = v.value[j / m][j % m];
}

__device__ double planarMax(double x) {
    for (int d = 8; d; d >>= 1)
        x = fmax(x, __shfl_down_sync(0xffffffffu, x, d, 16));
    return x;
}

// One block per completed cell. Same-level neighbors are reached by
// Cartesian walks. The compact donor lists include every refined sibling
// and the edge and corner neighbors required by the dual-energy switch.
// Waiting parents are read at their RK or ADER midpoint via GhostTime.
template <int D>
__global__ void entropy(Basis<D> const *basis, Cell<D> const *cells, Modes<D, false> *state, Parameters params,
    GhostTime<D, false> time, int const *offsets, int const *donors, double updateSwitch,
    double const *analyze, int *error) {
    int const i = blockIdx.x, q = threadIdx.x;
    using Volume = Basis<D>;
    constexpr int controls = D == 2 ? 9 : 27;
    __shared__ Modes<D, false> u;
    __shared__ double maximum[2], tau[Volume::nodes], modes[Volume::modes], minimum[controls], theta;
    load(u, state[i]);
    int const first = offsets ? offsets[i] : 0;
    int const end = offsets ? offsets[i + 1] : 0;
    double peak = 0;
    if (first != end) {
        for (int k = first + q; k < end; k += Volume::nodes)
            peak = fmax(peak, time.sample(state, donors[k], D + 1, 0, false));
    } else if (q < controls) {
        int j = i;
        for (int d = 0, a = q; d < D; ++d, a /= 3) {
            if (a % 3 == 0) j = cells[j].low[d];
            else if (a % 3 == 2) j = cells[j].high[d];
        }
        peak = state[j].value[D + 1][0];
    }
    peak = warpMax(peak);
    if (!(q % 32)) maximum[q / 32] = peak;
    __syncthreads();
    auto const point = evaluate(*basis, u, q % Volume::nodes);
    double const inverse = 1 / point.u[D];
    double kinetic = 0;
    for (int d = 0; d < D; ++d)
        kinetic += .5 * inverse * point.u[d] * point.u[d];
    double const thermal = point.u[D + 1] - kinetic;
    double const energy = fmax(point.u[D + 1], fmax(maximum[0], maximum[D - 2]));
    if (q < Volume::nodes)
        tau[q] = thermal > updateSwitch * energy ? pow(thermal, 1 / params.gamma) : point.u[D + 2];
    if (!__syncthreads_or(q < Volume::nodes && tau[q] != point.u[D + 2])) return;
    if (q < Volume::modes) {
        double x = 0;
        for (int k = 0; k < Volume::nodes; ++k)
            x += analyze[q * Volume::nodes + k] * tau[k];
        modes[q] = x;
    }
    __syncthreads();
    if (q < controls) minimum[q] = bernstein<D>(modes, q);
    __syncthreads();
    if (!q) {
        double lower = minimum[0];
        for (int k = 1; k < controls; ++k) lower = fmin(lower, minimum[k]);
        if (!(modes[0] > 0 && isfinite(modes[0]))) atomicCAS(error, 0, 3);
        theta = limiter::positive(modes[0], lower);
    }
    __syncthreads();
    if (q < Volume::modes) state[i].value[D + 2][q] = q ? theta * modes[q] : modes[q];
}

// Unlike entropy(), both halves must reach every barrier even if
// just one needs projection. An inactive half can never publish an error.
__global__ void planarEntropy(Basis<2> const *basis, Cell<2> const *cells, Modes<2, false> *state,
    Parameters params, GhostTime<2, false> time, int const *offsets, int const *donors,
    double updateSwitch, double const *analyze, int *error, int count) {
    constexpr int D = 2, controls = 9;
    using Volume = Basis<D>;
    constexpr int width = Volume::nodes;
    static_assert(width == 16);
    int const slot = threadIdx.x / width, q = threadIdx.x % width;
    // All lanes participate in votes and barriers. Duplicate an odd last
    // cell for the inactive half, but do not store its result.
    int const index = blockIdx.x * 2 + slot;
    bool const valid = index < count;
    int const i = valid ? index : index - 1;
    struct Scratch {
        Modes<D, false> u;
        double maximum, tau[width], modes[Volume::modes], minimum[controls], theta;
    };
    __shared__ Scratch rows[2];
    auto &s = rows[slot];
    planarLoad(s.u, state[i], q);
    int const first = offsets ? offsets[i] : 0;
    int const end = offsets ? offsets[i + 1] : 0;
    double peak = 0;
    if (first != end) {
        for (int k = first + q; k < end; k += Volume::nodes)
            peak = fmax(peak, time.sample(state, donors[k], D + 1, 0, false));
    } else if (q < controls) {
        int j = i;
        for (int d = 0, a = q; d < D; ++d, a /= 3) {
            if (a % 3 == 0) j = cells[j].low[d];
            else if (a % 3 == 2) j = cells[j].high[d];
        }
        peak = state[j].value[D + 1][0];
    }
    peak = planarMax(peak);
    if (!q) s.maximum = peak;
    __syncthreads();
    auto const point = evaluate(*basis, s.u, q);
    double const inverse = 1 / point.u[D];
    double kinetic = 0;
    for (int d = 0; d < D; ++d)
        kinetic += .5 * inverse * point.u[d] * point.u[d];
    double const thermal = point.u[D + 1] - kinetic;
    double const energy = fmax(point.u[D + 1], s.maximum);
    s.tau[q] = thermal > updateSwitch * energy ? pow(thermal, 1 / params.gamma) : point.u[D + 2];
    // If only one half changed, preserve the other cell bit for bit.
    unsigned const mask = __ballot_sync(0xffffffffu, s.tau[q] != point.u[D + 2]);
    if (!mask) return;
    bool const changed = valid && ((mask >> (width * slot)) & 0xffffu);
    __syncthreads();
    if (q < Volume::modes) {
        double x = 0;
        for (int k = 0; k < Volume::nodes; ++k)
            x += analyze[q * Volume::nodes + k] * s.tau[k];
        s.modes[q] = x;
    }
    __syncthreads();
    if (q < controls) s.minimum[q] = bernstein<D>(s.modes, q);
    __syncthreads();
    if (!q && changed) {
        double lower = s.minimum[0];
        for (int k = 1; k < controls; ++k) lower = fmin(lower, s.minimum[k]);
        if (!(s.modes[0] > 0 && isfinite(s.modes[0]))) atomicCAS(error, 0, 3);
        s.theta = limiter::positive(s.modes[0], lower);
    }
    __syncthreads();
    if (q < Volume::modes && changed)
        state[i].value[D + 2][q] = q ? s.theta * s.modes[q] : s.modes[q];
}

template <bool paired = false>
__global__ void planarRates(Basis<2> const *basis, Cell<2> const *cells,
    Modes<2, false> const *state, Parameters params, int coarsest, Rate *partial, int count = 0) {
    constexpr int width = Basis<2>::nodes;
    int const slot = paired ? threadIdx.x / width : 0;
    int const q = paired ? threadIdx.x % width : threadIdx.x;
    int const i = blockIdx.x * (paired ? 2 : 1) + slot;
    __shared__ Modes<2, false> rows[paired ? 2 : 1];
    auto &u = rows[slot];
    if constexpr (paired)
        planarLoad(u, state[i < count ? i : i - 1], q);
    else
        load(u, state[i]);
    __syncthreads();
    Rate r{};
    if (q < Basis<2>::nodes) {
        auto const point = evaluate(*basis, u, q);
        auto const gas = recover(point, params, nullptr);
        double const sound = sqrt(params.gamma * gas.pressure * gas.inverse);
        for (int d = 0; d < 2; ++d) {
            double const v = fabs(point.u[d] * gas.inverse) + sound;
            r.axis[d] = isfinite(v) ? v : INFINITY;
        }
    }
    for (int d = 0; d < 2; ++d)
        r.axis[d] = paired ? planarMax(r.axis[d]) : warpMax(r.axis[d]);
    if (!q && (!paired || i < count)) {
        for (int f = 2; f < Modes<2, false>::fields; ++f) {
            double const mean = u.value[f][0];
            if (!(mean > 0 && isfinite(mean))) {
                partial[i] = {{INFINITY, INFINITY, INFINITY}};
                return;
            }
        }
        auto const &cell = cells[i];
        int const steps = coarsest < 0 ? 1 : 1 << (cell.rotationSlot - coarsest);
        for (int d = 0; d < 2; ++d)
            r.axis[d] /= steps * cell.metric->h;
        partial[i] = r;
    }
}

// Use the existing 3D projection with zero z and xz/yz defects in 2D.
// In a synchronized step SSPRK already balances the volume drift.
template <int D>
__global__ void endpointSums(Cell<D> const *cells, Modes<D, false> const *state,
    Modes<D, false> const *original, Predictor<D> const *prediction, int count,
    LimiterLoss<D> *loss, Sums *blocks) {
    int const i = blockIdx.x * threads + threadIdx.x;
    Sums s{};
    if (i < count) {
        auto const &cell = cells[i];
        double const h = cell.metric->h;
        double const weight = D == 2 ? h * (h * h) : h * (h * h * h);
        auto &row = loss[i];
        for (int d = 0; d < D; ++d) {
            s.value[d] = weight * row.removed[d];
            if (prediction)
                s.value[d] += (3 * cell.metric->scale * weight) *
                    (original[i].value[d][0] - prediction[i].value[d][0]);
        }
        for (int k = D; k < D * (D + 1) / 2; ++k)
            s.value[3 + k - D] = weight * row.removed[k];
        capacity(s, state[i], row, weight);
    }
    accumulate<16>(s, blocks, true);
}

// Balance the component means before the modal contraction. A negative
// mean requires the full donor and antidiffusive sweeps. Leave the
// accepted mixture untouched so that transport can replay with registers.
template <int D>
__global__ void balance(Mixture mix, Modes<D, false> const *state, int *error) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= mix.cells) return;
    constexpr int modes = Basis<D>::modes;
    constexpr int controls = D == 2 ? 9 : 27;
    auto const &rho = state[i].value[D];
    auto *row = mix.out + std::size_t(i) * mix.count * modes;
    double total = 0;
    auto *largest = row;
    for (int s = 0; s < mix.count; ++s) {
        auto *q = row + std::size_t(s) * modes;
        if (!(q[0] >= 0)) {
            atomicCAS(error, 0, 4);
            return;
        }
        total += q[0];
        if (q[0] > *largest) largest = q;
    }
    double const residual = rho[0] - total;
    double const tolerance = (256. + 8. * mix.count) * DBL_EPSILON * fmax(rho[0], total)
        + 8. * mix.count * 0x1p-1074;
    // An infinite total fails one of the ordered residual comparisons.
    if (
#ifndef NDEBUG
        !isfinite(total) ||
#endif
        !(fabs(residual) <= tolerance && *largest + residual >= 0)) {
        atomicCAS(error, 0, 4);
        return;
    }
    *largest += residual;
    for (int s = 0; s < mix.count; ++s) {
        auto *q = row + std::size_t(s) * modes;
        if (q[0] > 64 * DBL_EPSILON * rho[0]) continue;
        bool repair = q[0] == 0;
        for (int t = 0; t < controls && !repair; ++t)
            repair = bernstein<D>(q, t) < 0;
        if (repair)
            for (int m = 1; m < modes; ++m)
                q[m] = (q[0] / rho[0]) * rho[m];
    }
}
