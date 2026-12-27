// Included in euler_step. One warp per planar cell, one node per
// lane in the lower half. Leave the third axis zero for the common reduction.
__global__ void planarRates(Basis<2> const *basis, Cell<2> const *cells,
    Modes<2, false> const *state, Parameters params, int coarsest, Rate *partial) {
    int const i = blockIdx.x, q = threadIdx.x;
    __shared__ Modes<2, false> u;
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
        r.axis[d] = warpMax(r.axis[d]);
    if (!q) {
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
            r.axis[d] /= steps * cell.h;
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
        double const h = cell.h;
        double const weight = D == 2 ? h * (h * h) : h * (h * h * h);
        auto &row = loss[i];
        for (int d = 0; d < D; ++d) {
            s.value[d] = weight * row.removed[d];
            if (prediction)
                s.value[d] += (3 * cell.scale * weight) *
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
    if (!(fabs(residual) <= tolerance && *largest + residual >= 0 && isfinite(total))) {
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
