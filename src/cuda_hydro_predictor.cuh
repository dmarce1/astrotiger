// ADER prediction and time-averaged fluxes in the private namespace of cuda_hydro.cu.

// Specialize only the 2D SM61 and SM80 images. Other targets keep
// the general evaluation and the original shared-memory layout.
template <int D>
constexpr bool specializedPlanar =
#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ == 610 || __CUDA_ARCH__ == 800)
    D == 2;
#else
    false;
#endif

template <int D>
__device__ State<D, false> evaluate(Basis<D> const& b, SpaceTime<D> const& a,
    Predictor<D> const& poly, int node, int time) {
    State<D, false> state{};
    if constexpr (specializedPlanar<D>) {
        // Degree two has just two space-time cross terms. Leave all ten
        // accumulations in graded order, including the constant mode.
        #pragma unroll
        for (int m = 0; m < 10; ++m) {
            constexpr int space[10] = {0, 1, 2, 0, 3, 4, 5, 1, 2, 0};
            constexpr int power[10] = {0, 0, 0, 1, 0, 0, 0, 1, 1, 2};
            double const phi = power[m] == 0 ? b.evaluate[space[m]][node] :
                space[m] == 0 ? a.time[power[m]][time] :
                b.evaluate[space[m]][node] * a.time[power[m]][time];
            for (int f = 0; f < state.fields; ++f)
                state.u[f] += phi * poly.value[f][m];
        }
    } else {
        for (int m = 0; m < SpaceTime<D>::modes; ++m) {
            auto const map = a.map[m];
            double const phi = b.evaluate[map.spatial][node] * a.time[map.power][time];
            for (int f = 0; f < state.fields; ++f) {
                state.u[f] += phi * poly.value[f][m];
            }
        }
    }
    return state;
}

template <int N>
__device__ double average(double const (&weight)[4], double const (&row)[N],
    double const (&values)[4 * N]) {
    double value = 0;
    for (int t = 0; t < 4; ++t) {
        double moment = 0;
        for (int j = 0; j < N; ++j) {
            moment += row[j] * values[t * N + j];
        }
        value += weight[t] * moment;
    }
    return value;
}

// Use the cheap Legendre bound first, just like ader::Predictor. The full
// Bernstein net also protects the subface points between quadrature nodes.
template <int D>
__device__ double positive(SpaceTime<D> const& a, double const (&q)[SpaceTime<D>::modes],
    double mean) {
    double const margin = 0x1p-26 * mean;
    double bound = q[0];
    for (int m = 1; m < SpaceTime<D>::modes; ++m) {
        bound -= fabs(q[m]);
    }
    if (bound >= margin) return 1;
    bound = dot(a.bernstein[0], q);
    for (int j = 1; j < SpaceTime<D>::controls; ++j) {
        bound = fmin(bound, dot(a.bernstein[j], q));
    }
    return bound < margin ? (mean - margin) / (mean - bound) : 1;
}

// Project the rate times momentum onto the temporal mode of k. The
// corrector requests power zero, which still couples to higher powers.
// Only modes present in the total-degree polynomial contribute.
__device__ double rotationSource(Parameters const& params, SpaceTime<3> const& basis,
    Predictor<3> const& q, int f, int k, amr::RotationProfile<3> const* profile) {
    int const l = (f + 1) % 3, r = (f + 2) % 3;
    if (!profile) {
        return params.omega[r] * q.value[l][k] - params.omega[l] * q.value[r][k];
    }
    auto const mode = basis.map[k];
    auto const& row = profile->product[mode.power];
    int const first = basis.average[mode.spatial];
    double left = row[0] * q.value[l][first];
    double right = row[0] * q.value[r][first];
    for (int j = basis.map[first].above; j >= 0; j = basis.map[j].above) {
        double const weight = row[basis.map[j].power];
        left += weight * q.value[l][j];
        right += weight * q.value[r][j];
    }
    return params.omega[r] * left - params.omega[l] * right;
}

// One cell per block. Keep both Picard sweeps and the subsequent weak
// volume corrector in shared memory. Only completed polynomials reach the
// face kernels. Only waiting parent halo polynomials need a host copy.
template <int D>
__global__ void predictVolume(Basis<D> const* basis, SpaceTime<D> const* spaceTime,
    Cell<D> const* cells, Parameters params, Modes<D, false>* states,
    Predictor<D>* polynomials, Predictor<D>* traces, amr::RotationProfile<3> const* rotation,
    double *momentum, double *baseRho = nullptr) {
    using A = SpaceTime<D>;
    using B = Basis<D>;
    using M = Modes<D, false>;
    int const i = blockIdx.x, t = threadIdx.x;
    int const node = t % B::nodes, time = t / B::nodes;
    auto const& a = *spaceTime;
    auto const& b = *basis;
    auto const& c = cells[i];
    auto const* profile = D == 3 && rotation ? rotation + c.rotationSlot : nullptr;
    double const factor = profile ? profile->factor[time] : 1;
    double const dt = 0.5 * c.metric->scale * c.metric->h;
    __shared__ M base, update;
    __shared__ Predictor<D> q, rhs;
    // A stride of 64 doubles sends all five fields to the same banks
    // during the projection. Shift consecutive rows by one double.
    struct Row { double value[A::nodes]; };
    struct PaddedRow { double value[A::nodes], pad; };
    __shared__ std::conditional_t<specializedPlanar<D>, PaddedRow, Row> samples[M::fields];
    __shared__ double limits[3];
    // No other block reads this cell's initial modes. Capture them before
    // overwriting the same slot with the corrected modes below.
    load(base, states[i]);
    __syncthreads();
    if (baseRho && t < B::modes)
        baseRho[std::size_t(i) * B::modes + t] = base.value[D][t];
    int const f = t / A::modes, k = t % A::modes;
    if constexpr (!specializedPlanar<D>) {
        if (f < M::fields) {
            auto const map = a.map[k];
            q.value[f][k] = map.power == 0 ? base.value[f][map.spatial] : 0;
        }
        __syncthreads();
    }
    for (int sweep = 0; sweep < 3; ++sweep) {
        bool const correcting = sweep == 2;
        if (!correcting && f < M::fields) {
            rhs.value[f][k] = 0;
        }
        if (correcting && t < M::fields * B::modes) {
            int const field = t / B::modes, m = t % B::modes;
            double value = base.value[field][m];
            if constexpr (D == 3) {
                if (params.moving && field < 3) {
                    value += dt * rotationSource(params, a, q, field, a.average[m], profile);
                }
            }
            update.value[field][m] = value;
        }
        // On the first sweep all temporal modes are zero. Without a
        // rotating frame each spatial point has four identical fluxes.
        // Repeat the samples, not the quadrature sum: its order matters.
        bool const repeated = specializedPlanar<D> && sweep == 0;
        bool const active = !repeated || time == 0;
        State<D, false> state;
        Gas gas;
        if (active) {
            state = repeated ? evaluate(b, base, node) : evaluate(b, a, q, node, time);
            gas = recover(state, params, nullptr);
        }
        for (int d = 0; d < D; ++d) {
            if (active) {
                double const v = state.u[d] * gas.inverse;
                double const w = factor * speed(params, b, c, d, node);
                auto const physical = flux(state, d, v, gas.pressure, w, params.moving);
                for (int j = 0; j < M::fields; ++j) {
                    samples[j].value[t] = physical.u[j];
                    if (repeated) {
                        for (int n = 1; n < 4; ++n)
                            samples[j].value[t + n * B::nodes] = physical.u[j];
                    }
                }
            }
            __syncthreads();
            if (!correcting && t < M::fields * (D + 2)) {
                int const field = t / (D + 2), j = t % (D + 2);
                rhs.value[field][j] += dot(a.strong[d][j], samples[field].value);
            }
            if (correcting && t < M::fields * B::lower) {
                int const field = t / B::lower, j = t % B::lower;
                update.value[field][b.target[d][j]] += c.metric->scale *
                    average(a.weight, b.derivative[d][j], samples[field].value);
            }
            __syncthreads();
        }
        if (correcting) break;
        if constexpr (D == 3) {
            if (params.moving && f < 3) {
                rhs.value[f][k] -= 0.5 * c.metric->h * rotationSource(params, a, q, f, k, profile);
            }
            __syncthreads();
        }
        // Scale each source once. In graded order the lower neighbour
        // contributes first, this mode next, then the higher neighbour.
        // Gather into one output per lane instead of serial scatters per field.
        if (f < M::fields)
            rhs.value[f][k] *= -0.5 * c.metric->scale / (2 * a.map[k].power + 1);
        __syncthreads();
        if (f < M::fields) {
            auto const map = a.map[k];
            auto const &delta = rhs.value[f];
            double value = map.power == 0 ? base.value[f][map.spatial] : 0;
            if (map.below >= 0) value += delta[map.below];
            // At the degree bound the weak final trace lands on k itself.
            // A highest-degree spatial mode with power zero gets both terms.
            if (map.above < 0) value += delta[k];
            if (map.power == 0) value += delta[k];
            if (map.above >= 0) value -= delta[map.above];
            q.value[f][k] = value;
        }
        __syncthreads();
        if (t >= D && t < M::fields)
            limits[t - D] = positive(a, q.value[t], base.value[t][0]);
        __syncthreads();
        double const theta = fmin(limits[0], fmin(limits[1], limits[2]));
        if (f < M::fields && theta < 1) {
            double const center = k == 0 ? base.value[f][0] : 0;
            q.value[f][k] = center + (theta * (1 - 0x1p-26)) * (q.value[f][k] - center);
        }
        __syncthreads();
    }
    if (f < M::fields) {
        polynomials[i].value[f][k] = q.value[f][k];
        if (momentum && f < D && k == 0)
            momentum[std::size_t(i) * D + f] = q.value[f][0];
        if (traces && c.mortar) {
            traces[c.mortar - 1].value[f][k] = q.value[f][k];
        }
    }
    load(states[i], update);
}

// ADER blends upwind fractions at every time node before averaging.
template <int D>
__device__ void projectMixtureMass(Basis<D> const &, SpaceTime<D> const &a,
    double const (&samples)[Basis<D>::nodes], double *mass, int i) {
    int const m = threadIdx.x;
    if (m < Basis<D>::modes)
        mass[std::size_t(i) * Basis<D>::modes + m] = dot(a.projectTime[m], samples);
}

template <int D>
__global__ void predictFaces(Basis<D> const* basis, SpaceTime<D> const* spaceTime,
    Cell<D> const* cells, Parameters params, int d, Predictor<D> const* polynomials,
    Face<D, false>* projected, amr::RotationProfile<3> const* rotation, Window step,
    double *mass, double *partialMass = nullptr) {
    using A = SpaceTime<D>;
    using B = Basis<D>;
    using M = Modes<D, false>;
    d += blockIdx.y;
    projected += blockIdx.y * gridDim.x;
    int const i = blockIdx.x < step.active ? blockIdx.x :
        step.owned + (blockIdx.x - step.active);
    int const t = threadIdx.x, r = cells[i].high[d];
    if (r < 0) return;
    auto const& b = *basis;
    auto const& a = *spaceTime;
    __shared__ Predictor<D> left, right;
    __shared__ double samples[M::fields][4 * B::faceNodes];
    if (t < M::fields * A::modes) {
        int const f = t / A::modes, k = t % A::modes;
        left.value[f][k] = polynomials[i].value[f][k];
        right.value[f][k] = polynomials[r].value[f][k];
    }
    __syncthreads();
    if (t < 4 * B::faceNodes) {
        int const j = t % B::faceNodes, time = t / B::faceNodes;
        int const q = b.endpoint[d][1][j];
        auto const lState = evaluate(b, a, left, q, time);
        auto const rState = evaluate(b, a, right, b.endpoint[d][0][j], time);
        double const factor = D == 3 && rotation ? rotation[cells[i].rotationSlot].factor[time] : 1;
        double const w = factor * speed(params, b, cells[i], d, q);
        bool const transverse = (cells[i].transverse & (1u << d)) != 0;
        auto const value = riemann(lState, rState, d, params, w, transverse, nullptr);
        for (int f = 0; f < M::fields; ++f) {
            samples[f][t] = value.u[f];
        }
    }
    __syncthreads();
    if (t < M::fields * B::surface) {
        int const f = t / B::surface, j = t % B::surface;
        double const value = average(a.weight, b.project[j], samples[f]);
        projected[i].value[f][j] = value;
        recordFace(mass, cells, step, i, r, 1., value);
    }
    if (partialMass)
        projectMixtureMass(b, a, samples[D], partialMass, i);
}

// SM61 and SM80 local faces only. Keep the general kernel above independent:
// extra per-slot predicates also cost instructions on a single-face block.
__global__ void predictPlanarFaces(Basis<2> const *basis, SpaceTime<2> const *spaceTime,
    Cell<2> const *cells, Parameters params, int d, Predictor<2> const *polynomials,
    Face<2, false> *projected, int active) {
    using A = SpaceTime<2>;
    using B = Basis<2>;
    using M = Modes<2, false>;
    constexpr int width = 4 * B::faceNodes;
    static_assert(width == 16 && M::fields * B::surface <= width);
    int const slot = threadIdx.x / width, t = threadIdx.x % width;
    int const i = 2 * blockIdx.x + slot;
    d += blockIdx.y;
    projected += blockIdx.y * active;
    int const r = i < active ? cells[i].high[d] : -1;
    // Even masked mortars and an odd trailing slot reach both barriers.
    if (!__any_sync(0xffffffffu, r >= 0)) return;
    auto const &b = *basis;
    auto const &a = *spaceTime;
    __shared__ Predictor<2> left[2], right[2];
    struct Row { double value[width], pad; };
    __shared__ Row rows[2][M::fields];
    auto &samples = rows[slot];
    if (r >= 0) {
        for (int j = t; j < M::fields * A::modes; j += width) {
            int const f = j / A::modes, k = j % A::modes;
            left[slot].value[f][k] = polynomials[i].value[f][k];
            right[slot].value[f][k] = polynomials[r].value[f][k];
        }
    }
    __syncthreads();
    if (r >= 0) {
        int const j = t % B::faceNodes, time = t / B::faceNodes;
        int const q = b.endpoint[d][1][j];
        auto const lState = evaluate(b, a, left[slot], q, time);
        auto const rState = evaluate(b, a, right[slot], b.endpoint[d][0][j], time);
        double const w = speed(params, b, cells[i], d, q);
        bool const transverse = (cells[i].transverse & (1u << d)) != 0;
        auto const value = riemann(lState, rState, d, params, w, transverse, nullptr);
        for (int f = 0; f < M::fields; ++f) samples[f].value[t] = value.u[f];
    }
    __syncthreads();
    if (r >= 0 && t < M::fields * B::surface) {
        int const f = t / B::surface, j = t % B::surface;
        projected[i].value[f][j] = average(a.weight, b.project[j], samples[f].value);
    }
}
