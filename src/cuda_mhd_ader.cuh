#pragma once

// Included inside the MHD device implementation after sample(). The local
// space-time polynomial stores one order less in space for each time power.
template <int D, int N>
struct TimeModes {
    static constexpr int linear = B<D, N>::lower;
    double value[9][linear + (N == 3)];

    __device__ double increment(int f, int m, double s) const {
        if constexpr (N == 3)
            if (!m)
                return s * (value[f][0] + s * value[f][linear]);
        return s * value[f][m];
    }

    __device__ State at(State base, B<D, N> const &b, int q, double s,
        int axis = -1, int half = -1) const {
        for (int f = 0; f < 9; ++f) {
            base.u[f] += increment(f, 0, s);
            for (int m = 1; m < linear; ++m) {
                double x = b.synthesis[m][q];
                // Graded linear modes are ordered z, y, x. A mortar
                // samples the coarse polynomial at half-face coordinates.
                int const d = D - m;
                if (half >= 0 && d != axis) {
                    int const child = (half >> (d - int(d > axis))) & 1;
                    x = .5 * (x + (child ? 1. : -1.));
                }
                base.u[f] += x * increment(f, m, s);
            }
        }
        return base;
    }
};

template <int D, int N>
__global__ void predictTime(B<D, N> const *table, Packed<D, N> cells, Parameters p,
    double fineDt, bool local, int tick, TimeModes<D, N> *modes, int *failed) {
    using T = B<D, N>;
    int const c = blockIdx.x, q = threadIdx.x;
    int const period = local ? cells.geometry[c].period : 1;
    if (tick % period)
        return;
    auto const &b = *table;
    auto const x = cells[c];
    auto const base = sample<D, N>(b, x, p, q);
    auto &result = modes[c];
    double const scale = (period * fineDt) * x.inverseH;
    __shared__ double flux[9][T::nodes];
    // The first Picard derivative supplies every linear-in-time mode.
    // The second pass needs only the constant spatial mode, evaluated
    // on the completed first prediction.
    for (int pass = 0; pass < N - 1; ++pass) {
        auto const u = pass ? result.at(base, b, q, 1.) : base;
        if (!u.valid())
            atomicExch(failed, 1);
        double const pressure = u.pressure(p.gamma);
        int const count = pass ? 1 : T::lower;
        for (int d = 0; d < D; ++d) {
            auto const v = u.flux(d, p.ch, pressure);
            for (int f = 0; f < 9; ++f)
                flux[f][q] = v.u[f];
            __syncthreads();
            for (int k = q; k < 9 * count; k += T::nodes) {
                int const f = k / count, m = k % count;
                auto const *row = b.analysis[b.target[d][m]];
                double integral = 0;
                for (int t = 0; t < T::nodes; ++t)
                    integral += row[t] * flux[f][t];
                double &v = result.value[f][pass ? T::lower : m];
                v = (d ? v : 0.) - (2 * scale / b.inverse[d][m]) * integral;
            }
            __syncthreads();
        }
        if (!p.ct) {
            flux[8][q] = u.u[8];
            __syncthreads();
            if (q < count) {
                double psi = 0;
                for (int t = 0; t < T::nodes; ++t)
                    psi += b.analysis[q][t] * flux[8][t];
                result.value[8][pass ? T::lower : q] -= scale * p.damping * p.ch * psi;
            }
            __syncthreads();
        }
        if constexpr (N == 3) {
            if (q < 9) {
                auto &v = result.value[q][T::lower];
                v = pass ? .5 * (v - result.value[q][0]) : 0.;
            }
            __syncthreads();
        }
    }
}

template <int D, int N>
struct Slab {
    TimeModes<D, N> const *modes = nullptr;
    Geometry<D> const *geometry = nullptr;
    B<D, N> const *basis = nullptr;
    double const *history = nullptr;
    int tick = 0;
    bool local = false;

    __device__ int period(int c) const { return local ? geometry[c].period : 1; }
    __device__ double fraction(int c, int span, int point) const {
        constexpr double offset = .28867513459481288225;
        int const n = period(c);
        return (tick % n + span * (point ? .5 + offset : .5 - offset)) / n;
    }

    __device__ State faceFlux(State l, State r, int left, int right, int axis, int q,
        int lh, int rh, Parameters p, int *failed) const {
        int const span = p.ct ? 1 : min(period(left), period(right));
        if (tick % span)
            return {};
        int const stride = axis == 0 ? B<D, N>::plane : (axis == D - 1 ? 1 : N + 1);
        int const node = q / stride * (N + 1) * stride + q % stride;
        State result{};
        for (int point = 0; point < 2; ++point) {
            auto a = modes[left].at(l, *basis, node + N * stride, fraction(left, span, point), axis, lh);
            auto b = modes[right].at(r, *basis, node, fraction(right, span, point), axis, rh);
            if (!a.valid() || !b.valid()) {
                atomicExch(failed, 1);
                return {};
            }
            if (p.ct) {
                // Reconcile the two predictions of B_n at fixed gas pressure.
                double const x = a.u[5 + axis], y = b.u[5 + axis], bn = .5 * (x + y);
                a.u[4] += .5 * (bn - x) * (bn + x);
                b.u[4] += .5 * (bn - y) * (bn + y);
                a.u[5 + axis] = b.u[5 + axis] = bn;
            }
            auto const flux = solve(a, b, axis, p.ch, p.gamma, p.hlld);
            for (int f = 0; f < 9; ++f)
                result.u[f] += flux.u[f];
        }
        for (double &v : result.u)
            v *= .5 * span;
        return result;
    }
};

// Reuse the CFL input allocation for pending fluid rates and frozen A.
// A is advanced at every tick. Its predictor always uses the potential
// from the start of the cell's own (possibly longer) interval.
template <int D, int N>
__global__ void advanceTime(double *state, double *history, double const *rates,
    Slab<D, N> slab, bool ct, double dt) {
    int const c = blockIdx.x, period = slab.period(c);
    int const width = ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
    int const fluid = (ct ? 8 - D : 9) * B<D, N>::modes;
    for (int k = threadIdx.x; k < width; k += blockDim.x) {
        int const i = c * width + k;
        if (k >= fluid) {
            if (period > 1 && !(slab.tick % period))
                history[i] = state[i];
            state[i] += dt * rates[i];
        } else {
            double const rate = (slab.tick % period ? history[i] : 0.) + rates[i];
            if ((slab.tick + 1) % period)
                history[i] = rate;
            else
                state[i] += dt * rate;
        }
    }
}
