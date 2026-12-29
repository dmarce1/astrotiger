// Volume and face kernels in the private namespace of cuda_hydro.cu.

__global__ void retimeLevels(CellMetric *metrics, int count, double dt, int coarsest) {
    int const i = threadIdx.x;
    if (i < count) {
        auto &row = metrics[i];
        double const local = dt / (1 << (row.rotationSlot - coarsest));
        row.scale = 2 * local / row.h;
    }
}

struct StageRotation {
    amr::RkRotation const* rates;
    int stage;

    template <int D>
    __device__ double factor(Cell<D> const& cell) const {
        if constexpr (D == 3) {
            if (rates) return rates[cell.rotationSlot].factor[stage];
        }
        return 1;
    }
};

template <int D, bool sr>
struct State {
    static constexpr int fields = Modes<D, sr>::fields;
    double u[fields];
};

template <int D, bool sr>
__device__ State<D, sr> evaluate(Basis<D> const& b, Modes<D, sr> const& modes, int q) {
    State<D, sr> state{};
    for (int m = 0; m < Basis<D>::modes; ++m) {
        double const phi = b.evaluate[m][q];
        for (int f = 0; f < state.fields; ++f) {
            state.u[f] += phi * modes.value[f][m];
        }
    }
    return state;
}

template <int D>
__device__ double speed(
    Parameters const& p, Basis<D> const& b, Cell<D> const& cell, int d, int q) {
    if constexpr (D == 3) {
        if (p.moving) {
            int const j = (d + 1) % 3, k = (d + 2) % 3;
            double const center = p.omega[j] * cell.center(k) - p.omega[k] * cell.center(j);
            return center + (0.5 * cell.metric->h * p.omega[j] * b.point[k][q]
                - 0.5 * cell.metric->h * p.omega[k] * b.point[j][q]);
        }
    }
    return 0;
}

struct Gas {
    double pressure, density, inverse, scale;
};

// Mirror hydro_detail::withSafeScale before evaluating any squared
// conserved quantity, including the HLLC star admissibility check.
using Relativistic = State<2, true>;

__device__ double normalize(Relativistic& state) {
    return limiter::normalize(state);
}

__device__ double discriminant(Relativistic const& state) {
    return limiter::discriminant(state);
}

// Same rationalized NR-II iteration as SRHDState::recoverPrimitive.
__device__ Gas relativisticGas(Relativistic state, double gamma, int* error) {
    double const factor = normalize(state);
    double const density = state.u[2], energy = density + state.u[3];
    double const delta = discriminant(state);
    if (!(density > 0 && state.u[3] > 0 && delta > 0)) {
        atomicCAS(error, 0, 1);
        return {1, 1, 1, 1};
    }
    double const gm1 = gamma - 1;
    double const a = density * density + delta;
    double const root = sqrt(a);
    double const b = (1 - gm1) * energy;
    double const c = gm1 * delta * (root / (root + density));
    double p = density * energy < a ? 2 * c / (b + sqrt(b * b + 4 * c)) : 0;
    for (int iteration = 0; iteration < 64; ++iteration) {
        double const z = sqrt(a + p * (2 * energy + p));
        double const residual = p * (p + b + gm1 * density * ((2 * energy + p) / (z + root))) - c;
        if (fabs(residual) <= (16 * DBL_EPSILON) * c) {
            double const inv = 1 / (energy + p);
            // Multiply momentum by the exact power of two before applying
            // inv. The inverse of an unscaled subnormal can overflow.
            return {p / factor, (density * (z * inv)) / factor, inv, factor};
        }
        p -= residual / (2 * p + b + gm1 * density * ((energy + p) / z));
    }
    atomicCAS(error, 0, 2);
    return {1, 1, 1, 1};
}

template <int D, bool sr>
__device__ Gas recover(State<D, sr> const& state, Parameters const& params, int* error) {
    if constexpr (sr) {
        return relativisticGas(state, params.gamma, error);
    } else {
        auto const& u = state.u;
        double const inv = 1 / u[D];
        double kinetic = 0;
        for (int d = 0; d < D; ++d) {
            kinetic += 0.5 * inv * u[d] * u[d];
        }
        double const residual = u[D + 1] - kinetic;
        double const thermal = residual <= params.pressureSwitch * u[D + 1]
            ? pow(u[D + 2], params.gamma) : residual;
        return {(params.gamma - 1) * thermal, u[D], inv, 1};
    }
}

template <int D, bool sr>
__device__ State<D, sr> flux(State<D, sr> const& state, int d, double v, double p,
    double w = 0, bool moving = false) {
    State<D, sr> result;
    auto const& u = state.u;
    auto& f = result.u;
    double const transport = v - w;
    for (int j = 0; j < D; ++j) {
        f[j] = transport * u[j];
    }
    f[d] += p;
    if constexpr (sr) {
        f[D] = u[D] * v;
    } else {
        f[D] = moving ? u[d] - w * u[D] : u[d];
        f[D + 2] = transport * u[D + 2];
    }
    f[D + 1] = moving ? transport * u[D + 1] + v * p : v * (u[D + 1] + p);
    return result;
}

struct Waves {
    double low, high;
};

__device__ Waves waves(Relativistic const& state, Gas gas, double gamma, double v) {
    double const thermal = (gamma / (gamma - 1)) * gas.pressure;
    double const a = gamma * gas.pressure / (state.u[2] + state.u[3] + gas.pressure);
    double const b = (gas.density + (2 - gamma) * thermal) / (gas.density + thermal);
    double const inverse = 1 / (a + b);
    double const center = v * (b * inverse);
    double const sound = sqrt((a * inverse) * (1 - v * center));
    return {center - sound, center + sound};
}

__device__ Relativistic riemann(Relativistic const& left, Relativistic const& right,
    int d, Parameters const& params, double, bool, int* error) {
    Gas const l = recover(left, params, error), r = recover(right, params, error);
    double const vl = (left.u[d] * l.scale) * l.inverse;
    double const vr = (right.u[d] * r.scale) * r.inverse;
    auto const sl = waves(left, l, params.gamma, vl);
    auto const sr = waves(right, r, params.gamma, vr);
    double const lo = fmin(0.0, fmin(sl.low, sr.low)), hi = fmax(0.0, fmax(sl.high, sr.high));
    auto const fl = flux(left, d, vl, l.pressure);
    auto const fr = flux(right, d, vr, r.pressure);
    if (params.hllc) {
        if (lo == 0) return fl;
        if (hi == 0) return fr;
        double const ql = (left.u[2] + left.u[3] + l.pressure) * (lo - vl);
        double const qr = (right.u[2] + right.u[3] + r.pressure) * (hi - vr);
        double const dp = l.pressure - r.pressure;
        double const a = lo * qr - hi * ql + lo * hi * dp;
        double const b = qr * (1 + lo * vr) - ql * (1 + hi * vl) + (lo + hi) * dp;
        double const c = qr * vr - ql * vl + dp;
        if (b > 0) {
            double const inverse = 1 / b;
            double const cn = c * inverse;
            double const disc = 1 - 4 * (a * inverse) * cn;
            double const s = 2 * cn / (1 + sqrt(fmax(0.0, disc)));
            if (disc >= 0 && lo < s && s < hi && fabs(s) < 1) {
                double const wave = s < 0 ? hi : lo, v = s < 0 ? vr : vl;
                double const p = s < 0 ? r.pressure : l.pressure;
                double const change = (s < 0 ? qr : ql) * ((s - v) / (1 - wave * s));
                double const invWidth = 1 / (wave - s);
                double const weight = (wave - v) * invWidth;
                auto star = s < 0 ? right : left;
                for (double& x : star.u) {
                    x *= weight;
                }
                star.u[d] += change * invWidth;
                star.u[3] += (s * change + p * (s - v)) * invWidth;
                auto scaled = star;
                normalize(scaled);
                if (star.u[2] > 0 && star.u[3] > 0 && discriminant(scaled) > 0) {
                    return flux(star, d, s, p + change);
                }
            }
        }
    }
    Relativistic result;
    double const inverse = 1 / (hi - lo);
    for (int f = 0; f < result.fields; ++f) {
        result.u[f] = (hi * fl.u[f] - lo * fr.u[f] + lo * hi * (right.u[f] - left.u[f])) * inverse;
    }
    return result;
}

template <int D>
__device__ State<D, false> riemann(State<D, false> const& left, State<D, false> const& right,
    int d, Parameters const& params, double w, bool transverse, int* error) {
    auto const l = recover(left, params, error), r = recover(right, params, error);
    double const ul = l.inverse * left.u[d], ur = r.inverse * right.u[d];
    double const vl = ul - w, vr = ur - w;
    double const al2 = params.gamma * l.pressure * l.inverse;
    double const ar2 = params.gamma * r.pressure * r.inverse;
    double const al = sqrt(al2), ar = sqrt(ar2);
    auto const fl = flux(left, d, ul, l.pressure, w, params.moving);
    auto const fr = flux(right, d, ur, r.pressure, w, params.moving);
    double const rootL = sqrt(l.density), rootR = sqrt(r.density);
    double const invSum = 1 / (rootL + rootR);
    double const wl = rootL * invSum, wr = rootR * invSum;
    double const roe = wl * vl + wr * vr;
    double jump2 = 0;
    for (int j = 0; j < D; ++j) {
        double const jump = r.inverse * right.u[j] - l.inverse * left.u[j];
        jump2 += jump * jump;
    }
    double const sound = sqrt(wl * al2 + wr * ar2 + 0.5 * (params.gamma - 1) * wl * wr * jump2);
    // Match EulerState::solveRiemannProblem, including the normal shock
    // sensor's finite-width blend and HLLE fallback for inadmissible stars.
    auto const solve = [&](bool shock) {
        double lo = fmin(vl - al, roe - sound), hi = fmax(vr + ar, roe + sound);
        if (shock) {
            lo = fmin(lo, vr - ar);
            hi = fmax(hi, vl + al);
        }
        if (hi <= 0) return fr;
        if (lo >= 0) return fl;
        double const ql = l.density * (lo - vl), qr = r.density * (hi - vr);
        State<D, false> result;
        if (!shock && !transverse && ql < 0 && qr > 0) {
            double const s = (r.pressure - l.pressure + ql * vl - qr * vr) / (ql - qr);
            double const p = -ql > qr ? r.pressure + qr * (s - vr) : l.pressure + ql * (s - vl);
            if (lo < s && s < hi && p > 0 && isfinite(p)) {
                bool const useRight = signbit(s);
                auto const& state = useRight ? right : left;
                auto const& physical = useRight ? fr : fl;
                double const wave = useRight ? hi : lo;
                double const iden = 1 / (wave - s);
                double const waveWeight = wave * iden, pressureFlux = waveWeight * p;
                for (int f = 0; f < result.fields; ++f) {
                    result.u[f] = (s * waveWeight) * state.u[f] - (s * iden) * physical.u[f];
                }
                result.u[d] += pressureFlux;
                result.u[D + 1] += (s + w) * pressureFlux;
                return result;
            }
        }
        double const inv = 1 / (hi - lo);
        for (int f = 0; f < result.fields; ++f) {
            result.u[f] = (hi * inv) * fl.u[f] + (-lo * inv) * fr.u[f]
                + (lo * (hi * inv)) * (right.u[f] - left.u[f]);
        }
        return result;
    };
    double const low = fmin(l.pressure, r.pressure), high = fmax(l.pressure, r.pressure);
    bool const compression = vl - vr > double(0.06f) * fmax(al, ar);
    bool const shock = compression && low <= high * (1.0 / 2.02);
    auto result = solve(shock);
    if (compression && !shock && low < high * (1.0 / 1.98)) {
        double const weight = fmax(0.0, fmin(1.0, 0.5 + (high / low - 2) / 0.04));
        auto const controlled = solve(true);
        for (int f = 0; f < result.fields; ++f) {
            result.u[f] += weight * (controlled.u[f] - result.u[f]);
        }
    }
    return result;
}

template <int N>
__device__ double dot(double const (&a)[N], double const (&b)[N]) {
    double value = a[0] * b[0];
    for (int q = 1; q < N; ++q) {
        value += a[q] * b[q];
    }
    return value;
}

template <int D, bool sr>
__device__ void load(Modes<D, sr>& shared, Modes<D, sr> const& input) {
    constexpr int M = Basis<D>::modes;
    int const t = threadIdx.x;
    if (t < M * Modes<D, sr>::fields) {
        shared.value[t / M][t % M] = input.value[t / M][t % M];
    }
}

template <int D, bool sr>
__global__ void volume(Basis<D> const* basis, Cell<D> const* cells, Parameters params,
    Modes<D, sr> const* input, Modes<D, sr>* output, int* error, StageRotation rotation) {
    using B = Basis<D>;
    using M = Modes<D, sr>;
    int const i = blockIdx.x, t = threadIdx.x;
    auto const& b = *basis;
    auto const& cell = cells[i];
    double const factor = rotation.factor(cell);
    __shared__ M modes, increment;
    __shared__ double samples[M::fields][B::nodes];
    load(modes, input[i]);
    if (t < M::fields * B::modes) {
        increment.value[t / B::modes][t % B::modes] = 0;
    }
    __syncthreads();
    State<D, sr> state;
    Gas gas;
    if (t < B::nodes) {
        state = evaluate(b, modes, t);
        gas = recover(state, params, error);
    }
    for (int d = 0; d < D; ++d) {
        if (t < B::nodes) {
            double const v = sr ? state.u[d] / (state.u[D] + state.u[D + 1] + gas.pressure)
                                : state.u[d] * gas.inverse;
            double const w = factor * speed(params, b, cell, d, t);
            auto const physical = flux(state, d, v, gas.pressure, w, params.moving);
            for (int f = 0; f < M::fields; ++f) {
                samples[f][t] = physical.u[f];
            }
        }
        __syncthreads();
        if (t < M::fields * B::lower) {
            int const f = t / B::lower, j = t % B::lower;
            increment.value[f][b.target[d][j]] += cell.metric->scale * dot(b.derivative[d][j], samples[f]);
        }
        __syncthreads();
    }
    if (t < M::fields * B::modes) {
        int const f = t / B::modes, m = t % B::modes;
        double value = increment.value[f][m];
        if constexpr (D == 3) {
            if (params.moving && f < D) {
                int const a = (f + 1) % 3, k = (f + 2) % 3;
                value += (0.5 * cell.metric->scale * cell.metric->h * factor)
                    * (params.omega[k] * modes.value[a][m] - params.omega[a] * modes.value[k][m]);
            }
        }
        output[i].value[f][m] = value;
    }
}

template <int D, bool sr>
struct Face {
    double value[Modes<D, sr>::fields][Basis<D>::surface];
};

// Owned active cells and imported active strips are two disjoint
// prefixes. The intervening cells hold waiting parents.
__device__ bool advances(Window step, int i) {
    return i < step.active || (i >= step.owned && i - step.owned < step.imports);
}

template <int D, bool sr>
__global__ void exportModes(Modes<D, sr> const *input, int const *indices, Modes<D, sr> *out) {
    int const i = blockIdx.x;
    load(out[i], input[indices[i]]);
}

__device__ double rkWeight(int stage) {
    return stage == 2 ? 2./3 : 1./6;
}

// Only owned cells have a current scale. For an imported positive face
// its right neighbor supplies the same dt/h, including on a cached batch.
template <int D>
__device__ void recordFace(double *mass, Cell<D> const *cells, Window step, int i,
    int right, double weight, double value) {
    if (mass && threadIdx.x == D * Basis<D>::surface) {
        double const scale = cells[i < step.active ? i : right].metric->scale;
        mass[i] += (weight * 0.5 * scale) * value;
    }
}

template <int D, bool sr>
__global__ void faces(Basis<D> const* basis, Cell<D> const* cells, Parameters params, int d,
    Modes<D, sr> const* input, Face<D, sr>* projected, int* error, StageRotation rotation,
    Window step, double *mass, double *partialMass = nullptr) {
    using B = Basis<D>;
    using M = Modes<D, sr>;
    // Each y plane owns one direction. The directional scratch is shared
    // by all faces of that orientation, including negative-side readers.
    d += blockIdx.y;
    projected += blockIdx.y * gridDim.x;
    int const i = blockIdx.x < step.active ? blockIdx.x :
        step.owned + (blockIdx.x - step.active);
    int const t = threadIdx.x, r = cells[i].high[d];
    if (r < 0) {
        return;
    }
    auto const& b = *basis;
    __shared__ M left, right;
    __shared__ double samples[M::fields][B::faceNodes];
    load(left, input[i]);
    load(right, input[r]);
    __syncthreads();
    if (t < B::faceNodes) {
        int const q = b.endpoint[d][1][t];
        auto const lState = evaluate(b, left, q);
        auto const rState = evaluate(b, right, b.endpoint[d][0][t]);
        bool const transverse = (cells[i].transverse & (1u << d)) != 0;
        double const w = rotation.factor(cells[i]) * speed(params, b, cells[i], d, q);
        auto const value = riemann(lState, rState, d, params, w, transverse, error);
        for (int f = 0; f < M::fields; ++f) {
            samples[f][t] = value.u[f];
        }
    }
    __syncthreads();
    if (t < M::fields * B::surface) {
        int const f = t / B::surface, j = t % B::surface;
        double const value = dot(b.project[j], samples[f]);
        projected[i].value[f][j] = value;
        if (partialMass && f == D)
            partialMass[std::size_t(i) * B::surface + j] = value;
        recordFace(mass, cells, step, i, r, rkWeight(rotation.stage), value);
    }
}

template <int directions = 1, int D, bool sr>
__global__ void lift(Basis<D> const* basis, Cell<D> const* cells, int d,
    Face<D, sr> const* projected, Modes<D, sr>* output) {
    using B = Basis<D>;
    int const i = blockIdx.x, t = threadIdx.x;
    if (t >= Modes<D, sr>::fields * B::modes) {
        return;
    }
    int const f = t / B::modes, m = t % B::modes;
    // One writer per modal coefficient. Keep the serial subtraction
    // order, including the rounding after each directional update.
    double value = output[i].value[f][m];
#pragma unroll
    for (int a = 0; a < directions; ++a) {
        int const axis = d + a, j = basis->trace[axis][m], l = cells[i].low[axis];
        auto const *plane = projected + a * gridDim.x;
        double const minus = l < 0 ? 0 : basis->lift[axis][0][m] * plane[l].value[f][j];
        double const plus = cells[i].high[axis] < 0 ? 0 :
            basis->lift[axis][1][m] * plane[i].value[f][j];
        value -= cells[i].metric->scale * (plus - minus);
    }
    output[i].value[f][m] = value;
}
