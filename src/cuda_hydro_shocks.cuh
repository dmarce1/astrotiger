// Included after the mortar and predictor kernels in cuda_hydro.cu.
// Precompute pressure once for an ADER slab or an unfused RK stage.
// A fused Euler stage already has it from the primitive limiter.
template <int D>
__global__ void shockPressure(Modes<D, false> const *state, Parameters params,
    double *pressure, int count) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    State<D, false> u;
    for (int f = 0; f < u.fields; ++f) u.u[f] = state[i].value[f][0];
    pressure[i] = recover(u, params, nullptr).pressure;
}

// The inactive coarse cell's trial mean already includes future fluxes.
// Sample the same SSPRK stage or ADER midpoint used by the ghost transfer.
template <int D>
__device__ bool waitingShock(Modes<D, false> const *state, double const *pressure,
    Mortar edge, Parameters params, GhostTime<D, false> time) {
    State<D, false> parent;
    for (int f = 0; f < parent.fields; ++f)
        parent.u[f] = time.sample(state, edge.coarse, f, 0, false);
    double const p = recover(parent, params, nullptr).pressure;
    double const q = pressure[edge.fine];
    if (!limiter::pressureJump(p, q)) return false;
    auto const &child = state[edge.fine].value;
    double const jump = parent.u[edge.axis] / parent.u[D] - child[edge.axis][0] / child[D][0];
    return limiter::compressed(p, q, parent.u[D], child[D][0],
        edge.coarseSide ? jump : -jump, params.gamma);
}

// One writer per active incident cell, including a parent with several
// different fine neighbors. No averaging across subfaces or atomic updates.
template <int D>
__global__ void mortarNormals(Modes<D, false> const *state, double const *pressure,
    unsigned char *flags, Mortar const *faces, MortarRow const *rows, Parameters params,
    GhostTime<D, false> time) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= time.step.rows) return;
    auto const row = rows[i];
    if (row.cell >= time.step.active) return;
    unsigned mask = flags[row.cell];
    for (int j = row.first; j >= 0 && j < time.step.faces;) {
        auto const edge = faces[j];
        j = row.cell == edge.coarse ? edge.nextCoarse : edge.nextFine;
        unsigned const bit = 1u << edge.axis;
        if (mask & bit) continue;
        bool const shock = edge.coarse < time.step.active ?
            limiter::shock(state, pressure, edge.coarseSide ? edge.coarse : edge.fine,
                edge.coarseSide ? edge.fine : edge.coarse, edge.axis, params.gamma) :
            waitingShock(state, pressure, edge, params, time);
        if (shock) mask |= bit;
    }
    flags[row.cell] = mask;
}

// Active and imported patches occupy two prefixes, separated by waiting
// parents. Same-level positive neighbors always activate together.
template <int D>
__global__ void patchTransverse(Cell<D> *cells, Window step, unsigned char const *flags) {
    int const j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j >= step.active + step.imports) return;
    int const i = j < step.active ? j : step.owned + (j - step.active);
    unsigned mask = 0;
    if (flags) {
        unsigned const normal = flags[j];
        mask = normal << D;
        for (int d = 0; d < D; ++d) {
            int const r = cells[i].high[d];
            if (r < 0) continue;
            int const slot = r < step.active ? r : step.active + (r - step.owned);
            if ((normal | flags[slot]) & ~(1u << d)) mask |= 1u << d;
        }
    }
    cells[i].transverse = mask;
}

template <int D>
void uploadNormals(Cell<D> *cells, Window step, Face<D, false> *scratch,
    unsigned char const *flags) {
    int const n = step.active + step.imports;
    if (!n) return;
    if (flags) {
        check(cudaMemcpy(scratch, flags, n, cudaMemcpyHostToDevice), "CUDA shock normals");
        recordTransfer(cudaMemcpyHostToDevice, n);
        flags = reinterpret_cast<unsigned char const *>(scratch);
    }
    patchTransverse<<<(n - 1) / 128 + 1, 128>>>(cells, step, flags);
    check(cudaGetLastError(), "CUDA distributed transverse faces");
}

template <int D>
void detectPatchShocks(Cell<D> *cells, Modes<D, false> const *state, Parameters params,
    Mortar const *faces, MortarRow const *rows, GhostTime<D, false> time,
    Face<D, false> *scratch, bool havePressure) {
    // Projections are dead until the next face solve. Even a single
    // direction has room for one double and one normal byte per cell.
    int const n = time.step.active;
    int const blocks = (n - 1) / 128 + 1;
    auto *pressure = reinterpret_cast<double *>(scratch);
    auto *flags = reinterpret_cast<unsigned char *>(pressure + n);
    if (!havePressure) {
        shockPressure<<<blocks, 128>>>(state, params, pressure, n);
        check(cudaGetLastError(), "CUDA patch shock pressure");
    }
    limiter::mark<D, true><<<blocks, 128>>>(cells, state, pressure, flags, params.gamma, n);
    check(cudaGetLastError(), "CUDA patch shock sensor");
    if (time.step.faces) {
        mortarNormals<<<(time.step.rows - 1) / 128 + 1, 128>>>(
            state, pressure, flags, faces, rows, params, time);
        check(cudaGetLastError(), "CUDA mortar shock sensor");
    }
    patchTransverse<<<blocks, 128>>>(cells, time.step, flags);
    check(cudaGetLastError(), "CUDA patch transverse faces");
}
