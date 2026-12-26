// The host supplies the exact order-three DG operators. A block handles a
// cell (volume) or a face (Riemann solve), with one thread per Lobatto node.
// Faces are projected just once and gathered by their two owners, avoiding
// atomics on conserved quantities, including at periodic patch boundaries.
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_hydro.hpp"
#include "cuda_hydro_resident.cuh"

namespace astro_cuda::hydro {
namespace {

thread_local std::size_t completed = 0;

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
            double const center = p.omega[j] * cell.center[k] - p.omega[k] * cell.center[j];
            return center + (0.5 * cell.h * p.omega[j] * b.point[k][q]
                - 0.5 * cell.h * p.omega[k] * b.point[j][q]);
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
    auto& u = state.u;
    double const magnitude = fmax(fabs(u[2]), fabs(u[3]));
    double factor = 1;
    if (magnitude > 0 && magnitude < 0x1p-504 && fabs(u[0]) < 0.0625 && fabs(u[1]) < 0.0625) {
        factor = 0x1p512;
    } else if (magnitude >= 0x1p508 && isfinite(magnitude)) {
        int const shift = 507 - ilogb(magnitude);
        factor = ldexp(1.0, shift - (shift & 1));
    }
    for (double& x : u) {
        x *= factor;
    }
    return factor;
}

__device__ double discriminant(Relativistic const& state) {
    auto const& u = state.u;
    return u[3] * (2 * u[2] + u[3]) - u[0] * u[0] - u[1] * u[1];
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
            increment.value[f][b.target[d][j]] += cell.scale * dot(b.derivative[d][j], samples[f]);
        }
        __syncthreads();
    }
    if (t < M::fields * B::modes) {
        int const f = t / B::modes, m = t % B::modes;
        double value = increment.value[f][m];
        if constexpr (D == 3) {
            if (params.moving && f < D) {
                int const a = (f + 1) % 3, k = (f + 2) % 3;
                value += (0.5 * cell.scale * cell.h * factor)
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

template <int D, bool sr>
__global__ void faces(Basis<D> const* basis, Cell<D> const* cells, Parameters params, int d,
    Modes<D, sr> const* input, Face<D, sr>* projected, int* error, StageRotation rotation) {
    using B = Basis<D>;
    using M = Modes<D, sr>;
    int const i = blockIdx.x, t = threadIdx.x;
    int const r = cells[i].high[d];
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
        projected[i].value[f][j] = dot(b.project[j], samples[f]);
    }
}

template <int D, bool sr>
__global__ void lift(Basis<D> const* basis, Cell<D> const* cells, int d,
    Face<D, sr> const* projected, Modes<D, sr>* output) {
    using B = Basis<D>;
    int const i = blockIdx.x, t = threadIdx.x;
    if (t >= Modes<D, sr>::fields * B::modes) {
        return;
    }
    int const f = t / B::modes, m = t % B::modes;
    int const j = basis->trace[d][m], l = cells[i].low[d];
    double const minus = l < 0 ? 0 : basis->lift[d][0][m] * projected[l].value[f][j];
    double const plus = cells[i].high[d] < 0 ? 0 : basis->lift[d][1][m] * projected[i].value[f][j];
    output[i].value[f][m] -= cells[i].scale * (plus - minus);
}

template <int D>
__device__ State<D, false> evaluate(Basis<D> const& b, SpaceTime<D> const& a,
    Predictor<D> const& poly, int node, int time) {
    State<D, false> state{};
    for (int m = 0; m < SpaceTime<D>::modes; ++m) {
        auto const map = a.map[m];
        double const phi = b.evaluate[map.spatial][node] * a.time[map.power][time];
        for (int f = 0; f < state.fields; ++f) {
            state.u[f] += phi * poly.value[f][m];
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
// face kernels. The host receives polynomials adjacent to mortars only.
template <int D>
__global__ void predictVolume(Basis<D> const* basis, SpaceTime<D> const* spaceTime,
    Cell<D> const* cells, Parameters params, Modes<D, false>* states,
    Predictor<D>* polynomials, Predictor<D>* traces, amr::RotationProfile<3> const* rotation,
    double *momentum) {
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
    double const dt = 0.5 * c.scale * c.h;
    __shared__ M base, update;
    __shared__ Predictor<D> q, rhs;
    __shared__ double samples[M::fields][A::nodes], limits[3];
    // No other block reads this cell's initial modes. Capture them before
    // overwriting the same slot with the corrected modes below.
    load(base, states[i]);
    __syncthreads();
    int const f = t / A::modes, k = t % A::modes;
    if (f < M::fields) {
        auto const map = a.map[k];
        q.value[f][k] = map.power == 0 ? base.value[f][map.spatial] : 0;
    }
    __syncthreads();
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
        auto const state = evaluate(b, a, q, node, time);
        auto const gas = recover(state, params, nullptr);
        for (int d = 0; d < D; ++d) {
            double const v = state.u[d] * gas.inverse;
            double const w = factor * speed(params, b, c, d, node);
            auto const physical = flux(state, d, v, gas.pressure, w, params.moving);
            for (int j = 0; j < M::fields; ++j) {
                samples[j][t] = physical.u[j];
            }
            __syncthreads();
            if (!correcting && t < M::fields * (D + 2)) {
                int const field = t / (D + 2), j = t % (D + 2);
                rhs.value[field][j] += dot(a.strong[d][j], samples[field]);
            }
            if (correcting && t < M::fields * B::lower) {
                int const field = t / B::lower, j = t % B::lower;
                update.value[field][b.target[d][j]] += c.scale *
                    average(a.weight, b.derivative[d][j], samples[field]);
            }
            __syncthreads();
        }
        if (correcting) break;
        if constexpr (D == 3) {
            if (params.moving && f < 3) {
                rhs.value[f][k] -= 0.5 * c.h * rotationSource(params, a, q, f, k, profile);
            }
            __syncthreads();
        }
        // Integrate in the solver's graded mode order, retaining the weak
        // final-time contribution where the next Legendre mode is absent.
        if (t < M::fields) {
            auto& modes = q.value[t];
            for (int j = 0; j < A::modes; ++j) {
                auto const map = a.map[j];
                modes[j] = map.power == 0 ? base.value[t][map.spatial] : 0;
            }
            for (int j = 0; j < A::modes; ++j) {
                auto const map = a.map[j];
                double const delta = rhs.value[t][j] * (-0.5 * c.scale / (2 * map.power + 1));
                modes[map.above < 0 ? j : map.above] += delta;
                if (map.power == 0) {
                    modes[j] += delta;
                } else {
                    modes[map.below] -= delta;
                }
            }
            if (t >= D) {
                limits[t - D] = positive(a, modes, base.value[t][0]);
            }
        }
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
        if (c.mortar) {
            traces[c.mortar - 1].value[f][k] = q.value[f][k];
        }
    }
    load(states[i], update);
}

template <int D>
__global__ void predictFaces(Basis<D> const* basis, SpaceTime<D> const* spaceTime,
    Cell<D> const* cells, Parameters params, int d, Predictor<D> const* polynomials,
    Face<D, false>* projected, amr::RotationProfile<3> const* rotation) {
    using A = SpaceTime<D>;
    using B = Basis<D>;
    using M = Modes<D, false>;
    int const i = blockIdx.x, t = threadIdx.x;
    int const r = cells[i].high[d];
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
        auto const value = riemann(lState, rState, d, params, w, false, nullptr);
        for (int f = 0; f < M::fields; ++f) {
            samples[f][t] = value.u[f];
        }
    }
    __syncthreads();
    if (t < M::fields * B::surface) {
        int const f = t / B::surface, j = t % B::surface;
        projected[i].value[f][j] = average(a.weight, b.project[j], samples[f]);
    }
}

template <int D, bool sr>
class BatchDevice final : public Device<D, sr> {
    using M = Modes<D, sr>;
    static constexpr int threads = D == 3 ? 64 : 32;
    static_assert(M::fields * Basis<D>::modes <= threads);
    int const count_;
    Parameters params_;
    Buffer<Basis<D>> basis_;
    Buffer<Cell<D>> cells_;
    Buffer<amr::RkRotation> stageRates_;
    Buffer<amr::RotationProfile<3>> profiles_;
    Buffer<M> input_, output_;
    Buffer<Face<D, sr>> projected_;
    Buffer<int> error_;
    Buffer<M> base_, partial_;
    Buffer<SpaceTime<D>> spaceTime_;
    Buffer<Predictor<D>> polynomials_, exported_;
    int stage_ = -1;

    // Topology updates and host corrections finish before the first
    // face projection. The same allocation can stage both transfers.
    template <typename T>
    T const *stageData(T const *data, int n) {
        auto const size = std::size_t(n) * sizeof(T);
        if (size > std::size_t(count_) * sizeof(Face<D, sr>))
            throw std::length_error("CUDA hydro staging capacity exceeded");
        check(cudaMemcpy(projected_.data(), data, size, cudaMemcpyHostToDevice),
            "CUDA hydro correction upload");
        recordTransfer(cudaMemcpyHostToDevice, size);
        return reinterpret_cast<T const *>(projected_.data());
    }

public:
    BatchDevice(Basis<D> const& basis, Cell<D> const* cells, int count, Parameters params)
      : count_(count)
      , params_(params)
      , input_(count)
      , projected_(count) {
        basis_.upload(&basis, 1);
        cells_.upload(cells, count);
    }

    void setRate(double x, double y, double z) override {
        params_.omega[0] = x;
        params_.omega[1] = y;
        params_.omega[2] = z;
        params_.moving = x != 0 || y != 0 || z != 0;
    }

    void refresh(double dt, unsigned char const *flags) override {
        auto const *bits = flags ? stageData(flags, count_) : nullptr;
        retime<<<(count_ - 1) / 128 + 1, 128>>>(cells_.data(), count_, dt, bits);
        check(cudaGetLastError(), "CUDA hydro step metadata");
    }

    void sync(M const *all, Change<D> const *changes, int n, std::size_t bytes, int stage) override {
        stage_ = stage;
        if (all) {
            input_.upload(all, count_);
        } else if (n) {
            // The RK increment or ADER polynomial is dead until the
            // volume launch. Stage the packet there, including large edits.
            void *storage = output_.data();
            if (!storage)
                storage = polynomials_.data();
            if (!storage || bytes > std::size_t(count_) * sizeof(M))
                throw std::length_error("CUDA hydro correction capacity exceeded");
            check(cudaMemcpy(storage, changes, bytes, cudaMemcpyHostToDevice),
                "CUDA hydro coefficient upload");
            recordTransfer(cudaMemcpyHostToDevice, bytes);
            auto const *patch = static_cast<Change<D> const *>(storage);
            scatterChanges<<<(n - 1) / 128 + 1, 128>>>(input_.data(), patch, n);
            check(cudaGetLastError(), "CUDA hydro correction scatter");
        }
    }

    void saveBase() override {
        output_.reserve(count_);
        base_.reserve(count_);
        partial_.reserve(count_);
        check(cudaMemcpyAsync(base_.data(), input_.data(), std::size_t(count_) * sizeof(M),
            cudaMemcpyDeviceToDevice), "CUDA hydro RK base");
    }

    void apply(M* packed, amr::RkRotation const* rotation, int levels, int stage) override {
        // All three SSPRK stages share this tick's compact level table.
        if (levels && stage == 0) {
            stageRates_.upload(rotation, levels);
        }
        StageRotation const rates{levels ? stageRates_.data() : nullptr, stage};
        // Only RK reads neighboring input modes after computing the volume.
        output_.reserve(count_);
        if constexpr (sr) {
            int const zero = 0;
            error_.upload(&zero, 1);
        }
        volume<<<count_, threads>>>(basis_.data(), cells_.data(), params_, input_.data(),
            output_.data(), error_.data(), rates);
        check(cudaGetLastError(), "AMR hydro volume");
        for (int d = 0; d < D; ++d) {
            faces<<<count_, threads>>>(basis_.data(), cells_.data(), params_, d, input_.data(),
                projected_.data(), error_.data(), rates);
            check(cudaGetLastError(), "AMR hydro faces");
            lift<<<count_, threads>>>(basis_.data(), cells_.data(), d, projected_.data(), output_.data());
            check(cudaGetLastError(), "AMR hydro lift");
        }
        if constexpr (sr) {
            int error;
            error_.download(&error, 1);
            if (error == 1) throw std::domain_error("Inadmissible SRHD conserved state");
            if (error == 2) throw std::runtime_error("SRHD pressure recovery failed to converge");
        }
        if (stage_ < 0) {
            output_.download(packed, count_);
        } else {
            auto const size = std::size_t(count_) * M::fields * Basis<D>::modes;
            nextStage<<<(size + 127) / 128, 128>>>(input_.data(), output_.data(),
                base_.data(), partial_.data(), stage_, size);
            check(cudaGetLastError(), "CUDA hydro SSPRK combination");
            input_.download(packed, count_);
        }
        ++completed;
    }

    void predict(M* packed, SpaceTime<D> const& a, Predictor<D>* traces, int mortars,
        amr::RotationProfile<3> const* rotation, int levels, double *momentum) override {
        if constexpr (!sr) {
            if (!spaceTime_.data())
                spaceTime_.upload(&a, 1);
            polynomials_.reserve(count_);
            exported_.reserve(mortars);
            if (levels) profiles_.upload(rotation, levels);
            auto const *active = levels ? profiles_.data() : nullptr;
            // This storage is idle until the face projection starts.
            auto *means = momentum ? reinterpret_cast<double *>(projected_.data()) : nullptr;
            predictVolume<<<count_, SpaceTime<D>::nodes>>>(basis_.data(), spaceTime_.data(), cells_.data(),
                params_, input_.data(), polynomials_.data(), exported_.data(), active, means);
            check(cudaGetLastError(), "AMR ADER predictor and volume");
            if (momentum) {
                auto const bytes = std::size_t(count_) * D * sizeof(double);
                check(cudaMemcpy(momentum, means, bytes, cudaMemcpyDeviceToHost), "ADER momentum");
                recordTransfer(cudaMemcpyDeviceToHost, bytes);
            }
            for (int d = 0; d < D; ++d) {
                predictFaces<<<count_, 2 * threads>>>(basis_.data(), spaceTime_.data(), cells_.data(),
                    params_, d, polynomials_.data(), projected_.data(), active);
                check(cudaGetLastError(), "AMR ADER face projection");
                lift<<<count_, threads>>>(basis_.data(), cells_.data(), d, projected_.data(),
                    input_.data());
                check(cudaGetLastError(), "AMR ADER lift");
            }
            exported_.download(traces, mortars);
            input_.download(packed, count_);
            ++completed;
        } else {
            throw std::logic_error("ADER requires Euler hydrodynamics");
        }
    }
};

}    // namespace

std::size_t completedBatches() noexcept {
    return completed;
}

template <int D, bool sr>
std::unique_ptr<Device<D, sr>> Device<D, sr>::create(
    Basis<D> const& basis, Cell<D> const* cells, int count, Parameters parameters) {
    return std::make_unique<BatchDevice<D, sr>>(basis, cells, count, parameters);
}

template struct Device<2, false>;
template struct Device<3, false>;
template struct Device<2, true>;

}    // namespace astro_cuda::hydro
