// Included inside cuda_hydro.cu, alongside the resident gas operators.
#pragma once

// C++17 equivalent of the host's std::lerp for weights in [0,1].
// Avoid cancellation across zero, especially at the positivity bound.
__device__ double stageLerp(double a, double b, double w) {
    if ((a <= 0 && b >= 0) || (a >= 0 && b <= 0))
        return w * b + (1 - w) * a;
    if (w == 1) return b;
    double const v = a + w * (b - a);
    return b > a ? fmin(b, v) : fmax(b, v);
}

// One warp per cell. Each modal lane accumulates its own residual in
// species order. Each control lane bounds the same contraction factor
// across every component, as in species::Field::limit.
template <int D, bool sr, bool endpoint = false>
__global__ void preparePartials(Mixture mix, Modes<D, sr> const *gas, int stage) {
    constexpr int M = Basis<D>::modes;
    constexpr int controls = D == 2 ? 9 : 27;
    int const i = blockIdx.x, t = threadIdx.x;
    auto const &rho = gas[i].value[D];
    auto const start = std::size_t(i) * mix.count * M;
    double high = 0, low = 0, weight = 1;
    double residual = 0;
    if (t < M) {
        residual = rho[t];
        for (int s = 0; s < mix.count; ++s) {
            auto const k = start + std::size_t(s) * M + t;
            if constexpr (endpoint) {
                if (t) residual -= mix.state[k];
                continue;
            }
            double const base = mix.initial[k];
            double v = base;
            if (stage == 1)
                v += mix.k0[k];
            if (stage == 2)
                v = (v + 0.25 * mix.k0[k]) + 0.25 * mix.k1[k];
            mix.state[k] = v;
            if (t) {
                residual -= v;
            } else {
                high += v;
                low += base;
                if (v < 0) weight = fmin(weight, base / (base - v));
            }
        }
    }
    double const sum = stageLerp(low, high, weight);
    double const reference = t < controls ? fmax(0., bernstein<D>(rho, t)) : 0;
    double theta = 1;
    __shared__ double q[M];
    for (int s = 0; s < mix.count; ++s) {
        auto const k = start + std::size_t(s) * M;
        double fraction = 0;
        if (t == 0) {
            if constexpr (!endpoint) {
                double const base = mix.initial[k];
                double const x = high > 0 && sum > 0 ?
                    fmax(0., stageLerp(base, mix.state[k], weight)) / sum : base / low;
                mix.state[k] = rho[0] * x;
            }
            q[0] = mix.state[k];
            fraction = q[0] / rho[0];
        }
        fraction = __shfl_sync(0xffffffffu, fraction, 0);
        if (t && t < M)
            q[t] = (mix.state[k + t] += fraction * residual);
        __syncwarp();
        if (t < controls) {
            double const net = bernstein<D>(q, t);
            if (net < 0) {
                double const base = fraction * reference;
                theta = fmin(theta, base / (base - net));
            }
        }
        __syncwarp();
    }
    for (int delta = 16; delta; delta /= 2)
        theta = fmin(theta, __shfl_xor_sync(0xffffffffu, theta, delta));
    if (theta < 1 && t && t < M) {
        for (int s = 0; s < mix.count; ++s) {
            auto *u = mix.state + start + std::size_t(s) * M;
            u[t] = stageLerp((u[0] / rho[0]) * rho[t], u[t], theta);
        }
    }
}

// As in the gas volume kernel, accumulate directional derivatives in
// order. Each modal lane writes one coefficient, including the zero mean.
template <int D, bool ST, int N>
__device__ double partialVolume(Basis<D> const &b, SpaceTime<D> const *a,
    double const (&samples)[D][N], int m, double scale, double value) {
    for (int d = 0; d < D; ++d) {
        for (int j = 0; j < Basis<D>::lower; ++j) {
            if (b.target[d][j] != m) continue;
            if constexpr (ST)
                value += scale * average(a->weight, b.derivative[d][j], samples[d]);
            else
                value += scale * dot(b.derivative[d][j], samples[d]);
        }
    }
    return value;
}

template <int D, bool sr>
__global__ void volumePartials(Mixture mix, Basis<D> const *basis, Cell<D> const *cells,
    Parameters params, Modes<D, sr> const *gas, StageRotation rotation) {
    using B = Basis<D>;
    int const i = blockIdx.x, t = threadIdx.x;
    auto const &b = *basis;
    auto const &cell = cells[i];
    auto const state = evaluate(b, gas[i], t);
    double velocity[D];
    double pressure = 0;
    if constexpr (sr)
        pressure = recover(state, params, mix.error).pressure;
    for (int d = 0; d < D; ++d) {
        double mass = state.u[d];
        if constexpr (sr) {
            double const v = mass / (state.u[D] + state.u[D + 1] + pressure);
            mass = state.u[D] * v;
        } else if (params.moving) {
            mass -= rotation.factor(cell) * speed(params, b, cell, d, t) * state.u[D];
        }
        velocity[d] = mass / state.u[D];
    }
    __shared__ double samples[D][B::nodes];
    for (int s = 0; s < mix.count; ++s) {
        auto const offset = (std::size_t(i) * mix.count + s) * B::modes;
        double partial = 0;
        for (int m = 0; m < B::modes; ++m)
            partial += b.evaluate[m][t] * mix.state[offset + m];
        for (int d = 0; d < D; ++d)
            samples[d][t] = partial * velocity[d];
        __syncthreads();
        if (t < B::modes)
            mix.out[offset + t] =
                partialVolume<D, false>(b, nullptr, samples, t, cell.metric->scale, 0.);
        __syncthreads();
    }
}

// Predict the departure from a cell's uniform mixture with the same two
// Picard sweeps and weak volume corrector as species::AderCell. Restore
// the uniform part from the already limited gas predictor and update.
template <int D>
__global__ void predictPartials(Mixture mix, Basis<D> const *basis, SpaceTime<D> const *table,
    Cell<D> const *cells, Parameters params, Modes<D, false> const *gas, Predictor<D> const *poly,
    amr::RotationProfile<3> const *rotation) {
    using A = SpaceTime<D>;
    using B = Basis<D>;
    int const i = blockIdx.x, t = threadIdx.x;
    int const node = t % B::nodes, time = t / B::nodes;
    auto const &b = *basis;
    auto const &a = *table;
    auto const &cell = cells[i];
    auto const *rho = mix.baseRho + std::size_t(i) * B::modes;
    auto const state = evaluate(b, a, poly[i], node, time);
    double const factor = D == 3 && rotation ? rotation[cell.rotationSlot].factor[time] : 1.;
    double const inverse = 1 / state.u[D];
    double velocity[D];
    for (int d = 0; d < D; ++d) {
        double const w = factor * speed(params, b, cell, d, node);
        velocity[d] = (state.u[d] - w * state.u[D]) * inverse;
    }
    __shared__ double samples[D][A::nodes], base[B::modes], q[A::modes], delta[D + 2];
    for (int s = 0; s < mix.count; ++s) {
        auto const index = std::size_t(i) * mix.count + s;
        auto const *input = mix.initial + index * B::modes;
        double const fraction = input[0] / rho[0];
        if (t < A::modes) {
            auto const map = a.map[t];
            int const m = map.spatial;
            q[t] = map.power ? 0. : (base[m] = input[m] - fraction * rho[m]);
        }
        __syncthreads();
        for (int sweep = 0; sweep < 3; ++sweep) {
            double partial = 0;
            for (int m = 0; m < A::modes; ++m) {
                auto const map = a.map[m];
                partial += b.evaluate[map.spatial][node] * a.time[map.power][time] * q[m];
            }
            for (int d = 0; d < D; ++d)
                samples[d][t] = partial * velocity[d];
            __syncthreads();
            if (sweep == 2) break;
            if (t < D + 2) {
                double rhs = 0;
                for (int d = 0; d < D; ++d)
                    rhs += dot(a.strong[d][t], samples[d]);
                delta[t] = rhs * (-0.5 * cell.metric->scale / (2 * a.map[t].power + 1));
            }
            __syncthreads();
            if (t < A::modes) {
                // At order three only the constant and linear modes have
                // a nonzero divergence. Their upper time modes all exist.
                auto const map = a.map[t];
                double value = map.power ? delta[map.below] : base[map.spatial];
                if (!map.power && t < D + 2) value += delta[t];
                if (map.above >= 0 && map.above < D + 2) value -= delta[map.above];
                q[t] = value;
            }
            __syncthreads();
        }
        if (t < B::modes) {
            double const update =
                partialVolume<D, true>(b, table, samples, t, cell.metric->scale, base[t]);
            mix.out[index * B::modes + t] = update + fraction * gas[i].value[D][t];
        }
        if (t < A::modes)
            mix.state[index * A::modes + t] = q[t] + fraction * poly[i].value[D][t];
        __syncthreads();
    }
}

// Share a cell's velocity, but give each warp its own species and workspace.
// In 3D the four workspaces and the velocity table fit in 32 KiB.
constexpr int predictorWarps = 4;

struct PartialSweep3D {
    using A = SpaceTime<3>;
    using B = Basis<3>;
    static constexpr int directions = 3, derivatives = directions + 2;
    static constexpr int times = A::nodes / B::nodes;
    // Stagger directions across shared banks when lanes read the same node.
    double samples[directions][A::nodes + 1];
    double base[B::modes], q[A::modes], rhs[directions][derivatives];

    // Graded order puts the constant and three spatial linear modes before
    // the first time mode. Share only this prefix across the four times so
    // each sum keeps its original rounding, including the mixed products.
    __device__ void reconstruct(B const &b, A const &a, int lane,
        double const (&velocity)[directions][A::nodes]) {
        static_assert(B::lower == 4 && B::modes == 10 && A::modes == 15 && times == 4);
#pragma unroll 1
        for (int node = lane; node < B::nodes; node += 32) {
            double prefix = 0;
#pragma unroll
            for (int m = 0; m < B::lower; ++m)
                prefix += b.evaluate[m][node] * q[m];

            // Six spatial quadratics follow the first time mode. The last
            // four modes are the three space-time terms and P2(time).
#pragma unroll
            for (int t = 0; t < times; ++t) {
                double const time = a.time[1][t];
                double partial = prefix + time * q[B::lower];
#pragma unroll
                for (int m = B::lower; m < B::modes; ++m)
                    partial += b.evaluate[m][node] * q[m + 1];
#pragma unroll
                for (int m = 1; m < B::lower; ++m)
                    partial += b.evaluate[m][node] * time * q[B::modes + m];
                partial += a.time[2][t] * q[A::modes - 1];
                int const n = t * B::nodes + node;
                for (int d = 0; d < directions; ++d)
                    samples[d][n] = partial * velocity[d][n];
            }
        }
        __syncwarp();
    }

    // Each lane reduces an independent (direction, mode) row. Keep node
    // order inside the dot product, then add the directions in x,y,z order.
    __device__ void correct(SpaceTime<3> const &a, int lane, double scale) {
        if (lane < directions * derivatives) {
            int const d = lane / derivatives, k = lane % derivatives;
            auto const &row = a.strong[d][k];
            double value = row[0] * samples[d][0];
#pragma unroll 4
            for (int n = 1; n < A::nodes; ++n)
                value += row[n] * samples[d][n];
            rhs[d][k] = value;
        }
        __syncwarp();
        // The directional sums are dead once their own lane has read them.
        auto &delta = rhs[0];
        if (lane < derivatives) {
            double sum = 0;
            for (int d = 0; d < directions; ++d)
                sum += rhs[d][lane];
            delta[lane] = sum * (-0.5 * scale / (2 * a.map[lane].power + 1));
        }
        __syncwarp();
        if (lane < A::modes) {
            auto const map = a.map[lane];
            double value = map.power ? delta[map.below] : base[map.spatial];
            if (!map.power && lane < derivatives) value += delta[lane];
            if (map.above >= 0 && map.above < derivatives) value -= delta[map.above];
            q[lane] = value;
        }
        __syncwarp();
    }

    // Interleave four independent time slices. Each spatial coefficient
    // feeds all four sums, with the same accumulation order as average().
    __device__ void project(B const &b, A const &a, int lane) {
        if (lane < directions * B::lower) {
            int const d = lane / B::lower, j = lane % B::lower;
            double moment[times]{};
#pragma unroll 2
            for (int n = 0; n < B::nodes; ++n) {
                double const weight = b.derivative[d][j][n];
#pragma unroll
                for (int t = 0; t < times; ++t)
                    moment[t] += weight * samples[d][t * B::nodes + n];
            }
            double value = 0;
#pragma unroll
            for (int t = 0; t < times; ++t)
                value += a.weight[t] * moment[t];
            rhs[d][j] = value;
        }
        __syncwarp();
    }
};

__global__ void predictPartials3D(Mixture mix, Basis<3> const *basis, SpaceTime<3> const *table,
    Cell<3> const *cells, Parameters params, Modes<3, false> const *gas, Predictor<3> const *poly,
    amr::RotationProfile<3> const *rotation) {
    using A = SpaceTime<3>;
    using B = Basis<3>;
    constexpr int D = PartialSweep3D::directions;
    int const i = blockIdx.x, lane = threadIdx.x % 32, warp = threadIdx.x / 32;
    auto const &b = *basis;
    auto const &a = *table;
    auto const &cell = cells[i];
    auto const *rho = mix.baseRho + std::size_t(i) * B::modes;
    __shared__ double velocity[D][A::nodes];
    __shared__ PartialSweep3D scratch[predictorWarps];
    static_assert(sizeof(velocity) + sizeof(scratch) <= 32 * 1024);
    for (int n = threadIdx.x; n < A::nodes; n += 32 * predictorWarps) {
        int const node = n % B::nodes, time = n / B::nodes;
        auto const state = evaluate(b, a, poly[i], node, time);
        double const factor = rotation ? rotation[cell.rotationSlot].factor[time] : 1.;
        double const inverse = 1 / state.u[D];
        for (int d = 0; d < D; ++d) {
            double const w = factor * speed(params, b, cell, d, node);
            velocity[d][n] = (state.u[d] - w * state.u[D]) * inverse;
        }
    }
    __syncthreads();

    // No more block barriers. Warps can finish different numbers of species.
    auto &work = scratch[warp];
    for (std::size_t s = warp; s < std::size_t(mix.count); s += predictorWarps) {
        auto const index = std::size_t(i) * mix.count + s;
        auto const *input = mix.initial + index * B::modes;
        double const fraction = __shfl_sync(0xffffffffu, lane == 0 ? input[0] / rho[0] : 0., 0);
        if (lane < A::modes) {
            auto const map = a.map[lane];
            int const m = map.spatial;
            work.q[lane] = map.power ? 0. : (work.base[m] = input[m] - fraction * rho[m]);
        }
        __syncwarp();
        for (int sweep = 0; sweep < 3; ++sweep) {
            work.reconstruct(b, a, lane, velocity);
            if (sweep != 2) work.correct(a, lane, cell.metric->scale);
        }
        work.project(b, a, lane);
        if (lane < B::modes) {
            double update = work.base[lane];
            for (int d = 0; d < D; ++d)
                for (int j = 0; j < B::lower; ++j)
                    if (b.target[d][j] == lane)
                        update += cell.metric->scale * work.rhs[d][j];
            mix.out[index * B::modes + lane] = update + fraction * gas[i].value[D][lane];
        }
        if (lane < A::modes)
            mix.state[index * A::modes + lane] = work.q[lane] + fraction * poly[i].value[D][lane];
        __syncwarp();
    }
}

template <int D>
__global__ void finishPartials(Mixture mix) {
    auto const size = std::size_t(mix.count) * Basis<D>::modes;
    auto const start = blockIdx.x * size;
    for (std::size_t t = threadIdx.x; t < size; t += blockDim.x) {
        auto const k = start + t;
        double const sum = (mix.initial[k] + (1. / 6) * mix.k0[k]) + (1. / 6) * mix.k1[k];
        mix.out[k] = sum + (2. / 3) * mix.out[k];
    }
}

template <int D, bool sr>
void mixturePrepare(Mixture mix, Modes<D, sr> const *gas, int count, int stage) {
    preparePartials<<<count, 32>>>(mix, gas, stage);
    check(cudaGetLastError(), "CUDA species RK stage limiter");
}

template <int D, bool sr>
void mixtureVolume(Mixture mix, Basis<D> const *b, Cell<D> const *cells, Parameters params,
    Modes<D, sr> const *gas, StageRotation rotation, int count) {
    volumePartials<<<count, Basis<D>::nodes>>>(mix, b, cells, params, gas, rotation);
    check(cudaGetLastError(), "CUDA species RK volume");
}

template <int D>
void mixturePredict(Mixture mix, Basis<D> const *b, SpaceTime<D> const *a, Cell<D> const *cells,
    Parameters params, Modes<D, false> const *gas, Predictor<D> const *q,
    amr::RotationProfile<3> const *rotation, int count) {
    if constexpr (D == 3)
        predictPartials3D<<<count, 32 * predictorWarps>>>(mix, b, a, cells, params, gas, q, rotation);
    else
        predictPartials<<<count, SpaceTime<D>::nodes>>>(mix, b, a, cells, params, gas, q, rotation);
    check(cudaGetLastError(), "CUDA species ADER predictor and volume");
}

template <int D>
void mixtureFinish(Mixture mix, int count) {
    finishPartials<D><<<count, 64>>>(mix);
    check(cudaGetLastError(), "CUDA species RK combine");
}
