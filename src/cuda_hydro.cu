// The host supplies the exact order-three DG operators. A block handles a
// cell (volume) or a face (Riemann solve), with one thread per Lobatto node.
// Faces are projected just once and gathered by their two owners, avoiding
// atomics on conserved quantities, including at periodic patch boundaries.
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_hydro.hpp"
#include "cuda_hydro_limiter.cuh"
#include "cuda_hydro_moments.cuh"
#include "cuda_hydro_resident.cuh"

namespace astro_cuda::hydro {
namespace {

thread_local std::size_t completed = 0, completedFaces = 0;
thread_local std::size_t limitsCompleted = 0;

template <int D>
__global__ void retimeLevels(Cell<D> *cells, int count, double dt, int coarsest) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count) {
        auto &cell = cells[i];
        double const local = dt / (1 << (cell.rotationSlot - coarsest));
        cell.scale = 2 * local / cell.h;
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
        double const scale = cells[i < step.active ? i : right].scale;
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
        value -= cells[i].scale * (plus - minus);
    }
    output[i].value[f][m] = value;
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
    double const dt = 0.5 * c.scale * c.h;
    __shared__ M base, update;
    __shared__ Predictor<D> q, rhs;
    __shared__ double samples[M::fields][A::nodes], limits[3];
    // No other block reads this cell's initial modes. Capture them before
    // overwriting the same slot with the corrected modes below.
    load(base, states[i]);
    __syncthreads();
    if (baseRho && t < B::modes)
        baseRho[std::size_t(i) * B::modes + t] = base.value[D][t];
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
        auto const value = riemann(lState, rState, d, params, w, false, nullptr);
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

// Only the thread building a predicted mortar state runs this limiter,
// before tracing or splitting the face.
constexpr double predictionMargin = 0x1p-26;    // sqrt(DBL_EPSILON)

// Match dg_detail::visitValues: contract the first axis first, using
// fused operations even when ordinary CUDA contraction is disabled.
// The pure linear and quadratic columns give the 1D Bernstein weights.
template <int D>
__device__ double predictionMinimum(double const (&m)[Basis<D>::modes],
    double const (&bernstein)[3][3]) {
    double minimum = INFINITY;
    for (int i = 0; i < (D == 2 ? 1 : 3); ++i) {
        // The remaining plane is ordered 1, v, u, vv, uv, uu.
        double constant = m[0], v = m[1], u = m[2];
        if constexpr (D == 3) {
            auto const& x = bernstein[i];
            constant = fma(x[2], m[9], fma(x[1], m[3], constant));
            v = fma(x[1], m[7], v);
            u = fma(x[1], m[8], u);
        }
        for (int j = 0; j < 3; ++j) {
            double const a = fma(bernstein[j][2], m[D + 3], fma(bernstein[j][1], u, constant));
            double const b = fma(bernstein[j][1], m[D + 2], v);
            for (int k = 0; k < 3; ++k) {
                double const value = fma(bernstein[k][2], m[D + 1], fma(bernstein[k][1], b, a));
                minimum = fmin(minimum, value);
            }
        }
    }
    return minimum;
}

__device__ double predictionTheta(double mean, double minimum, double fraction) {
    double const margin = fraction * mean;
    return minimum < margin ? (mean - margin) / (mean - minimum) : 1;
}

// SRHDState::margin on an already normalized state. Rationalize E - norm
// only for positive E and undo the scale before comparing different states.
__device__ double predictionCone(Relativistic const& state, double delta, double scale) {
    auto const& u = state.u;
    double const s2 = u[0] * u[0] + u[1] * u[1];
    double const norm = sqrt(u[2] * u[2] + s2);
    double const energy = u[2] + u[3];
    return (energy <= 0 ? energy - norm : delta / (energy + norm)) / scale;
}

__device__ double predictionFraction(double mean, double control) {
    return control <= 0 ? (1 - predictionMargin) * mean / (mean - control) : 1;
}

template <int D, bool sr>
__device__ bool limitPrediction(Modes<D, sr>& modes,
    double const (&bernstein)[3][3], double *applied = nullptr) {
    static_assert(D == 2 || (D == 3 && !sr));
    auto& m = modes.value;
    double const density = m[D][0], energy = m[D + 1][0];
    if (!(density > 0 && energy > 0)) return false;
    double theta = 1;
    if constexpr (sr) {
        Relativistic mean{{m[0][0], m[1][0], density, energy}};
        double const meanScale = normalize(mean);
        double const meanDelta = discriminant(mean);
        if (!(meanDelta > 0)) return false;
        double const meanCone = predictionCone(mean, meanDelta, meanScale);
        // All four fields must refer to the same Bernstein control.
        for (int i = 0; i < 3; ++i) {
            Relativistic a, b;
            for (int f = 0; f < Relativistic::fields; ++f) {
                a.u[f] = fma(bernstein[i][2], m[f][5], fma(bernstein[i][1], m[f][2], m[f][0]));
                b.u[f] = fma(bernstein[i][1], m[f][4], m[f][1]);
            }
            for (int j = 0; j < 3; ++j) {
                Relativistic control;
                for (int f = 0; f < Relativistic::fields; ++f) {
                    control.u[f] = fma(bernstein[j][2], m[f][3], fma(bernstein[j][1], b.u[f], a.u[f]));
                }
                double const rho = control.u[2];
                bool const interior = rho > predictionMargin * density &&
                    control.u[3] > predictionMargin * energy;
                double const scale = normalize(control);
                double const delta = discriminant(control);
                if (interior && delta > predictionMargin * control.u[3] *
                        (2 * control.u[2] + control.u[3])) continue;
                double const cone = predictionCone(control, delta, scale);
                theta = fmin(theta, fmin(predictionFraction(density, rho),
                    predictionFraction(meanCone, cone)));
            }
        }
    } else {
        double const tau = m[D + 2][0];
        if (!(tau > 0)) return false;
        double const lower = predictionMinimum<D>(m[D], bernstein);
        // Unresolved density collapses the entire predictor to its mean.
        // All 3D patches also enforce the stronger 10% density floor.
        if (lower < predictionMargin * density) {
            theta = 0;
        } else {
            theta = predictionTheta(density, lower, D == 3 ? 0.1 : predictionMargin);
            for (int f = D + 1; f < D + 3; ++f) {
                theta = fmin(theta, predictionTheta(m[f][0],
                    predictionMinimum<D>(m[f], bernstein), predictionMargin));
            }
        }
    }
    if (applied) *applied = theta;
    if (theta != 1) {
        for (auto& field : m) {
            for (int k = 1; k < Basis<D>::modes; ++k)
                field[k] *= theta;
        }
    }
    return true;
}

// P_k(±1) is the sign of the lift coefficient. The tangential table
// already evaluates P_j on the requested child of the parent face.
template <int D>
__device__ double childValue(Basis<D> const &b, MortarBasis<D> const &a,
    Mortar edge, int m, int node) {
    int const j = b.trace[edge.axis][m];
    double const value = a.child[edge.half][j][node];
    return b.lift[edge.axis][edge.coarseSide][m] < 0 ? -value : value;
}

template <int D, bool sr>
struct History {
    Modes<D, sr> const *base;
    Modes<D, sr> *k0, *k1;
    Face<D, sr> *correction;
    // Local SSPRK retains the entire base for combination. Partitioned
    // solves have only the compact boundary and remote history slots.
    bool fullBase = false;

    __device__ Modes<D, sr> const &initial(int cell, int slot) const {
        return base[fullBase ? cell : slot];
    }
};

// Match the stage-scaled SSPRK(3,3) predictors used by Stage::coarse
// and Stage::fine. All threads see the same branch for this subface.
template <int D, bool sr>
__device__ void predictedModes(Modes<D, sr> &out, History<D, sr> h, int cell, int slot,
    int stage, bool first, bool provisional) {
    int const f = threadIdx.x / Basis<D>::modes, m = threadIdx.x % Basis<D>::modes;
    if (f >= Modes<D, sr>::fields) return;
    double const a = provisional ? 2 : first ? (stage == 1 ? 0.5 : 3./16)
        : stage == 0 ? 3./8 : stage == 1 ? 5./8 : 7./16;
    double const b = first ? (stage == 1 ? 0 : 1./16)
        : stage == 0 ? 1./8 : stage == 1 ? 3./8 : 5./16;
    double value = h.initial(cell, slot).value[f][m] + a * h.k0[slot].value[f][m];
    if (b != 0) value += b * h.k1[slot].value[f][m];
    out.value[f][m] = value;
}

// Mortars use dt F in the fine-face orientation. A waiting parent can
// be the only local cell, in which case use half its dt for each fine tick.
template <int D>
__device__ void recordMortar(double *mass, Cell<D> const *cells, Window step,
    Mortar edge, double weight, double value) {
    if (mass && threadIdx.x == D * Basis<D>::surface) {
        bool const remote = step.owned && edge.fine >= step.owned;
        auto const &cell = cells[remote ? edge.coarse : edge.fine];
        double const dt = (remote && step.start >= 0 ? 0.25 : 0.5) * cell.scale * cell.h;
        mass[blockIdx.x] += (weight * dt) * value;
    }
}

template <int D, bool sr>
__global__ void rkMortars(Basis<D> const *basis, MortarBasis<D> const *table,
    Cell<D> const *cells, Mortar const *faces, Parameters params, Window step,
    Modes<D, sr> const *input, Face<D, sr> *fluxes, History<D, sr> history,
    StageRotation rotation, int *error, double *mass,
    double *partialMass = nullptr, double *scales = nullptr) {
    using B = Basis<D>;
    using M = Modes<D, sr>;
    int const i = blockIdx.x, t = threadIdx.x, s = rotation.stage;
    auto const edge = faces[i];
    auto const &b = *basis;
    bool const local = step.start >= 0;
    bool const first = advances(step, edge.coarse);
    bool const two = local && first && s == 1;
    auto const &fine = cells[edge.fine];
    __shared__ M parent, child;
    __shared__ double samples[M::fields][B::faceNodes];
    __shared__ bool valid;
    for (int pass = 0; pass <= int(two); ++pass) {
        bool const provisional = pass != 0;
        bool const predict = local && (!first || s != 0);
        if (predict) {
            int const donor = provisional ? edge.fine : edge.coarse;
            predictedModes(provisional ? child : parent, history, donor, cells[donor].mortar - 1,
                s, first, provisional);
        }
        if (!predict || provisional) load(parent, input[edge.coarse]);
        if (!provisional) load(child, input[edge.fine]);
        __syncthreads();
        if (predict) {
            if (t == 0) {
                valid = limitPrediction(provisional ? child : parent, table->bernstein,
                    scales ? scales + i + std::size_t(pass) * step.faces : nullptr);
                if (!valid) atomicExch(error, 3);
            }
            __syncthreads();
            if (!valid) return;
        }
        if (t < B::faceNodes) {
            int const q = b.endpoint[edge.axis][1 - edge.coarseSide][t];
            auto const small = evaluate(b, child, q);
            State<D, sr> large{};
            for (int m = 0; m < B::modes; ++m) {
                double const phi = childValue(b, *table, edge, m, t);
                for (int f = 0; f < M::fields; ++f)
                    large.u[f] += phi * parent.value[f][m];
            }
            // Both solves use the fine coordinates. Only the provisional
            // coarse endpoint samples the parent's angular rate.
            double const w = rotation.factor(provisional ? cells[edge.coarse] : fine) *
                speed(params, b, fine, edge.axis, q);
            auto const flux = riemann(edge.coarseSide ? large : small,
                edge.coarseSide ? small : large, edge.axis, params, w, false, error);
            for (int f = 0; f < M::fields; ++f) samples[f][t] = flux.u[f];
        }
        __syncthreads();
        if (t < M::fields * B::surface) {
            int const f = t / B::surface, m = t % B::surface;
            double const value = dot(b.project[m], samples[f]);
            fluxes[i + std::size_t(pass) * step.faces].value[f][m] = value;
            double const weight = rkWeight(s);
            if (!provisional)
                recordMortar(mass, cells, step, edge, weight, value);
            if (partialMass && f == D)
                partialMass[(i + std::size_t(pass) * step.faces) * B::surface + m] = value;
            if (local && pass == int(two)) {
                auto &reg = history.correction[i].value[f][m];
                if (first && s == 0) {
                    reg = -0.5 * weight * value;
                } else {
                    if (provisional) reg -= weight * value;
                    reg += 0.5 * weight * fluxes[i].value[f][m];
                }
            }
        }
        __syncthreads();
    }
}

// Integrate the Riemann flux on the fine space-time rectangle. The
// parent can be in the inactive suffix of the previous predictor.
template <int D>
__global__ void aderMortars(Basis<D> const *basis, MortarBasis<D> const *table,
    SpaceTime<D> const *spaceTime, Cell<D> const *cells, Mortar const *faces,
    Parameters params, Window step, Predictor<D> const *polynomials,
    Face<D, false> *fluxes, amr::RotationProfile<3> const *rotation, double *mass,
    double *partialMass = nullptr) {
    using A = SpaceTime<D>;
    using B = Basis<D>;
    constexpr int fields = D + 3;
    int const i = blockIdx.x, t = threadIdx.x;
    auto const &b = *basis;
    auto const &a = *spaceTime;
    auto const edge = faces[i];
    __shared__ Predictor<D> parent, child;
    __shared__ double samples[fields][4 * B::faceNodes];
    if (t < fields * A::modes) {
        int const f = t / A::modes, k = t % A::modes;
        parent.value[f][k] = polynomials[edge.coarse].value[f][k];
        child.value[f][k] = polynomials[edge.fine].value[f][k];
    }
    __syncthreads();
    if (t < 4 * B::faceNodes) {
        int const j = t % B::faceNodes, time = t / B::faceNodes;
        int const q = b.endpoint[edge.axis][1 - edge.coarseSide][j];
        int const half = !advances(step, edge.coarse);
        auto const small = evaluate(b, a, child, q, time);
        State<D, false> large{};
        for (int k = 0; k < A::modes; ++k) {
            auto const map = a.map[k];
            double const temporal = step.start < 0 ? a.time[map.power][time] :
                table->time[half][map.power][time];
            double const phi = temporal * childValue(b, *table, edge, map.spatial, j);
            for (int f = 0; f < fields; ++f)
                large.u[f] += phi * parent.value[f][k];
        }
        auto const &fine = cells[edge.fine];
        double const factor = D == 3 && rotation ? rotation[fine.rotationSlot].factor[time] : 1;
        double const w = factor * speed(params, b, fine, edge.axis, q);
        auto const flux = riemann(edge.coarseSide ? large : small,
            edge.coarseSide ? small : large, edge.axis, params, w, false, nullptr);
        for (int f = 0; f < fields; ++f) samples[f][t] = flux.u[f];
    }
    __syncthreads();
    if (t < fields * B::surface) {
        int const f = t / B::surface, m = t % B::surface;
        double const value = average(a.weight, b.project[m], samples[f]);
        fluxes[i].value[f][m] = value;
        recordMortar(mass, cells, step, edge, 1., value);
    }
    if (partialMass)
        projectMixtureMass(b, a, samples[D], partialMass, i);
}

// One writer per cell and modal coefficient, even along periodic seams
// and at corners. A waiting parent accumulates directly into its pending
// ADER corrector or receives the RK reflux in K2 at the second endpoint.
template <bool ader, int D, bool sr>
__global__ void liftMortars(Basis<D> const *basis, MortarBasis<D> const *table,
    Cell<D> const *cells, Mortar const *faces, MortarRow const *rows, Window step,
    Face<D, sr> const *fluxes, Modes<D, sr> *out, History<D, sr> h, int stage,
    int const *error) {
    // A resident tick checks the status only at its end. On failure do
    // not read an incomplete flux, but still initialize the K0/K1 slots
    // before any later stage can reference them.
    bool const rejected = error && *error;
    if (rejected && !h.fullBase) return;
    using B = Basis<D>;
    int const f = threadIdx.x / B::modes, m = threadIdx.x % B::modes;
    if (f >= Modes<D, sr>::fields) return;
    auto const row = rows[blockIdx.x];
    int const i = row.cell;
    bool const local = step.start >= 0;
    if (i >= step.active && (!ader && stage != 2)) return;
    if (i >= step.active && (row.first < 0 || row.first >= step.faces)) return;
    double value = out[i].value[f][m];
    for (int j = rejected ? -1 : row.first; j >= 0 && j < step.faces;) {
        auto const face = faces[j];
        bool const parent = i == face.coarse;
        int const index = j;
        auto const *flux = fluxes + index;
        j = parent ? face.nextCoarse : face.nextFine;
        double scale = cells[i].scale;
        if (parent && local) {
            if constexpr (ader) {
                scale *= 0.5;
            } else if (i < step.active) {
                if (stage == 2) continue;
                if (stage == 1) flux += step.faces;
            } else {
                flux = h.correction + index;
                scale /= 2./3;
            }
        }
        int const d = face.axis, side = parent ? face.coarseSide : 1 - face.coarseSide;
        int const k = basis->trace[d][m];
        auto const &modes = flux->value[f];
        double const modal = parent ? dot(table->restrictToParent[face.half][k], modes) : modes[k];
        value += (side ? -scale : scale) * (basis->lift[d][side][m] * modal);
    }
    out[i].value[f][m] = value;
    if constexpr (!ader) {
        if (local && stage < 2) {
            int const index = cells[i].mortar - 1;
            (stage == 0 ? h.k0 : h.k1)[index].value[f][m] = value;
        }
    }
}

#include "cuda_species_stage.cuh"
#include "cuda_species_mortar.cuh"

// The same SSPRK predictor as Stage::fine and Stage::coarse, applied
// before dyadic projection. ADER reads a waiting parent's midpoint.
template <int D, bool sr>
struct GhostTime {
    Cell<D> const *cells;
    History<D, sr> h;
    SpaceTime<D> const *table;
    Predictor<D> const *polynomial;
    Window step;
    int stage;

    __device__ double sample(Modes<D, sr> const *input, int i, int f, int m, bool fine) const {
        if (!cells || (!stage && advances(step, i)))
            return input[i].value[f][m];
        if (polynomial) {
            int const zero = table->average[m];
            int const one = table->map[zero].above;
            int const two = one < 0 ? -1 : table->map[one].above;
            auto const &q = polynomial[i].value[f];
            return q[zero] - (two < 0 ? 0. : .5 * q[two]);
        }
        int const j = cells[i].mortar - 1;
        bool const first = advances(step, i);
        double const a = fine ? (stage == 1 ? 2. : 0.) : first ?
            (stage == 1 ? .5 : 3./16) : stage == 0 ? 3./8 : stage == 1 ? 5./8 : 7./16;
        double const b = fine ? (stage == 1 ? 0. : 1.) : first ?
            (stage == 1 ? 0. : 1./16) : stage == 0 ? 1./8 : stage == 1 ? 3./8 : 5./16;
        double value = h.initial(i, j).value[f][m] + a * h.k0[j].value[f][m];
        if (b) value += b * h.k1[j].value[f][m];
        return value;
    }
};

// Match the graded Legendre lines and axis order of amr::detail::transfer.
// Each lane transforms one field of one donor. Sum sibling contributions
// in child order, including when the siblings live on different patches.
template <int D, bool sr>
__global__ void transferGhosts(Basis<D> const *basis, Donors<D> const *sources,
    Modes<D, sr> const *input, Modes<D, sr> *ghosts, GhostTime<D, sr> time) {
    using M = Modes<D, sr>;
    constexpr int modes = Basis<D>::modes, children = 1 << D;
    __shared__ M rows[children];
    int const i = blockIdx.x, t = threadIdx.x;
    auto const &source = sources[i];
    bool const toParent = source.child < 0;
    int const c = t / M::fields, f = t % M::fields;
    if (c < (toParent ? children : 1)) {
        auto &v = rows[c].value[f];
        int const child = toParent ? c : source.child;
        for (int m = 0; m < modes; ++m) {
            double const a = time.sample(input, source.cell[c], f, m, toParent);
            v[m] = toParent ? a / children : a;
        }
        for (int d = 0; d < D; ++d) {
            double const sign = (child >> d) & 1 ? 1. : -1.;
            int const axis = basis->target[d][0];
            for (int j = 0; j < Basis<D>::lower; ++j) {
                if (j == axis) continue;
                int const k = basis->target[d][j];
                if (toParent) {
                    if (j == 0) {
                        int const q = basis->target[d][k];
                        v[q] = .25 * v[q] + 1.25 * sign * v[k];
                    }
                    v[k] = .5 * v[k] + 1.5 * sign * v[j];
                } else {
                    v[j] += .5 * sign * v[k];
                    v[k] *= .5;
                    if (j == 0) {
                        int const q = basis->target[d][k];
                        v[k] += .75 * sign * v[q];
                        v[q] *= .25;
                    }
                }
            }
        }
    }
    __syncthreads();
    if (t < M::fields * modes) {
        int const field = t / modes, mode = t % modes;
        double x = rows[0].value[field][mode];
        if (toParent)
            for (int j = 1; j < children; ++j)
                x += rows[j].value[field][mode];
        ghosts[i].value[field][mode] = x;
    }
}

// Only the means enter the host's drift integral. For the entropy
// stencil return K0,K1 or P0,P2 of newly waiting parent energy means.
// Previously waiting parents keep their values on both sides.
template <int D, bool sr>
__global__ void tickFields(Cell<D> const *cells, int count, int firstWaiting,
    Modes<D, sr> const *state, History<D, sr> history, SpaceTime<D> const *table,
    Predictor<D> const *polynomials, double *momentum, double *energy) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    if (momentum) {
        for (int d = 0; d < D; ++d)
            momentum[std::size_t(i) * D + d] = polynomials ?
                polynomials[i].value[d][0] : state[i].value[d][0];
    }
    if (!energy) return;
    int const j = cells[i].mortar - 1;
    if (j < firstWaiting) return;
    auto *out = energy + 2 * std::size_t(j - firstWaiting);
    if (polynomials) {
        int const zero = table->average[0];
        int const two = table->map[table->map[zero].above].above;
        out[0] = polynomials[i].value[D + 1][zero];
        out[1] = polynomials[i].value[D + 1][two];
    } else {
        out[0] = history.k0[j].value[D + 1][0];
        out[1] = history.k1[j].value[D + 1][0];
    }
}

namespace euler_step {

// Each block covers the same 64 Lobatto points as the volume flux.
__global__ void rates(B const *basis, C const *cells, M const *state,
    Parameters params, int coarsest, Rate *partial) {
    int const i = blockIdx.x, q = threadIdx.x;
    __shared__ M u;
    __shared__ Rate high;
    load(u, state[i]);
    __syncthreads();
    auto const point = evaluate(*basis, u, q);
    auto const gas = recover(point, params, nullptr);
    double const sound = sqrt(params.gamma * gas.pressure * gas.inverse);
    bool const valid = u.value[3][0] > 0 && u.value[4][0] > 0 && u.value[5][0] > 0;
    Rate r;
    for (int d = 0; d < 3; ++d) {
        double const speed = fabs(point.u[d] * gas.inverse) + sound;
        r.axis[d] = warpMax(valid && isfinite(speed) ? speed : INFINITY);
        if (q == 32) high.axis[d] = r.axis[d];
    }
    __syncthreads();
    if (!q) {
        auto const &cell = cells[i];
        int const substeps = coarsest < 0 ? 1 : 1 << (cell.rotationSlot - coarsest);
        for (int d = 0; d < 3; ++d)
            partial[i].axis[d] = fmax(r.axis[d], high.axis[d]) / (substeps * cell.h);
    }
}

// One block per completed cell. Same-level neighbors are reached by
// Cartesian walks. The compact donor lists include every refined sibling
// and the edge and corner neighbors required by the dual-energy switch.
// Waiting parents are read at their RK or ADER midpoint via GhostTime.
__global__ void entropy(B const *basis, C const *cells, M *state, Parameters params,
    GhostTime<3, false> time, int const *offsets, int const *donors, double updateSwitch,
    double const *analyze, int *error) {
    int const i = blockIdx.x, q = threadIdx.x;
    __shared__ M u;
    __shared__ double maximum[2], tau[B::nodes], modes[B::modes], minimum[27], theta;
    load(u, state[i]);
    int const first = offsets ? offsets[i] : 0;
    int const end = offsets ? offsets[i + 1] : 0;
    double peak = 0;
    if (first != end) {
        for (int k = first + q; k < end; k += B::nodes)
            peak = fmax(peak, time.sample(state, donors[k], 4, 0, false));
    } else if (q < 27) {
        int j = i;
        for (int d = 0, a = q; d < 3; ++d, a /= 3) {
            if (a % 3 == 0) j = cells[j].low[d];
            else if (a % 3 == 2) j = cells[j].high[d];
        }
        peak = state[j].value[4][0];
    }
    peak = warpMax(peak);
    if (!(q % 32)) maximum[q / 32] = peak;
    __syncthreads();
    auto const point = evaluate(*basis, u, q);
    double const inverse = 1 / point.u[3];
    double kinetic = 0;
    for (int d = 0; d < 3; ++d)
        kinetic += .5 * inverse * point.u[d] * point.u[d];
    double const thermal = point.u[4] - kinetic;
    double const energy = fmax(point.u[4], fmax(maximum[0], maximum[1]));
    tau[q] = thermal > updateSwitch * energy ? pow(thermal, 1 / params.gamma) : point.u[5];
    if (!__syncthreads_or(tau[q] != point.u[5])) return;
    if (q < B::modes) {
        double x = 0;
        for (int k = 0; k < B::nodes; ++k)
            x += analyze[q * B::nodes + k] * tau[k];
        modes[q] = x;
    }
    __syncthreads();
    if (q < 27) minimum[q] = bernstein<3>(modes, q);
    __syncthreads();
    if (!q) {
        double lower = minimum[0];
        for (int k = 1; k < 27; ++k) lower = fmin(lower, minimum[k]);
        if (!(modes[0] > 0 && isfinite(modes[0]))) atomicCAS(error, 0, 3);
        theta = limiter::positive(modes[0], lower);
    }
    __syncthreads();
    if (q < B::modes) state[i].value[5][q] = q ? theta * modes[q] : modes[q];
}

}    // namespace euler_step

template <int D, bool sr>
class BatchDevice final : public Device<D, sr> {
    using M = Modes<D, sr>;
    static constexpr int threads = D == 3 ? 64 : 32;
    static_assert(M::fields * Basis<D>::modes <= threads);
    int count_;
    Window step_;
    bool const grouped_;
    Buffer<MortarBasis<D>> mortarBasis_;
    Buffer<Mortar> mortars_;
    Buffer<MortarRow> rows_;
    Buffer<Face<D, sr>> corrections_;
    Buffer<M> second_;
    Parameters params_;
    Buffer<Basis<D>> basis_;
    Buffer<Cell<D>> cells_;
    Buffer<amr::RkRotation> stageRates_;
    Buffer<amr::RotationProfile<3>> profiles_;
    Buffer<M> input_, output_, ghosts_;
    Buffer<Donors<D>> sources_;
    Buffer<Face<D, sr>> projected_;
    Buffer<double> mass_;
    std::size_t massStride_ = 0, massBytes_ = 0;
    Buffer<int> error_, exportIndices_;
    Buffer<M> base_, partial_, cycleSum_;
    Buffer<SpaceTime<D>> spaceTime_;
    Buffer<Predictor<D>> polynomials_, exported_;
    std::unique_ptr<euler_step::Storage> euler_;
    int stage_ = -1;
    std::size_t pendingTicks_ = 0, pendingFaces_ = 0;

    // Group the measured 2D Euler batches up to 128 KiB of extra
    // face scratch. Preserve the original traversal for imports, mass
    // registers and SRHD recovery (first failure matters).
    Mixture mixture_;
    Buffer<double> mixtureData_;
    double *mixtureMass_ = nullptr, *lastStage_ = nullptr;

    double *partial(Partial field) const {
        switch (field) {
        case Partial::initial: return mixture_.initial;
        case Partial::state: return mixture_.state;
        case Partial::first: return mixture_.k0;
        case Partial::second: return mixture_.k1;
        case Partial::result: return lastStage_;
        case Partial::transfers: return mixture_.transfers;
        }
        throw std::logic_error("Invalid species batch field");
    }

public:
    void setMixture(int n, int cells, int edges, bool ader, bool local) override {
        auto &m = mixture_;
        m = {};
        mixtureMass_ = lastStage_ = nullptr;
        if (n < 2) {
            mixtureData_ = {};
            return;
        }
        using B = Basis<D>;
        using A = SpaceTime<D>;
        m.count = n;
        m.cells = cells;
        // Keep stage and flux storage disjoint from the hydro scratch regions.
        // In particular a waiting parent's third increment must survive until
        // the second fine tick has applied reflux.
        std::size_t const width = std::size_t(cells) * n;
        constexpr auto limit = std::numeric_limits<std::size_t>::max() / sizeof(double);
        if ((std::size_t(cells) + edges) * n > limit / 96)
            throw std::length_error("CUDA species batch size overflow");
        auto const modes = width * B::modes;
        auto const predictors = width * (ader ? A::modes : B::modes);
        auto const sides = std::max<std::size_t>(cells, std::size_t(edges) * (local && !ader ? 2 : 1));
        auto const registers = local && !ader ? std::size_t(edges) * n * B::surface : 0;
        auto const transfers = massStride_ ? (D * massStride_ + edges) * n : 0;
        auto const projected = sides * n * B::surface;
        auto const massModes = sides * (ader ? B::modes : B::surface);
        auto const rho = ader ? std::size_t(cells) * B::modes : 0;
        auto const slopes = local && !ader ? 2 * std::size_t(edges) : 0;
        mixtureData_.reserve(modes * (ader ? 2 : 4) + predictors + registers +
            transfers + projected + massModes + rho + slopes);
        auto *p = mixtureData_.data();
        auto const take = [&](std::size_t amount) {
            auto *start = p;
            p += amount;
            return amount ? start : nullptr;
        };
        m.initial = take(modes);
        m.state = take(predictors);
        if (!ader) {
            m.k0 = take(modes);
            m.k1 = take(modes);
        }
        lastStage_ = m.out = take(modes);
        m.correction = take(registers);
        m.flux = take(projected);
        mixtureMass_ = take(massModes);
        m.baseRho = take(rho);
        m.scale = take(slopes);
        m.transfers = take(transfers);
        if (transfers)
            check(cudaMemset(m.transfers, 0, sizeof(double) * transfers), "CUDA species transfers");
    }

    void uploadPartial(Partial field, std::size_t offset, double const *src, std::size_t n) override {
        if (!n) return;
        check(cudaMemcpy(partial(field) + offset, src, n * sizeof(double), cudaMemcpyHostToDevice),
            "CUDA species upload");
        recordTransfer(cudaMemcpyHostToDevice, n * sizeof(double));
    }

    void downloadPartial(Partial field, double *dst, std::size_t n) override {
        if (!n) return;
        check(cudaMemcpy(dst, partial(field), n * sizeof(double), cudaMemcpyDeviceToHost),
            "CUDA species download");
        recordTransfer(cudaMemcpyDeviceToHost, n * sizeof(double));
    }

    void prepareMixture(int stage) override {
        if (!mixture_.count) return;
        mixture_.out = stage == 0 ? mixture_.k0 : stage == 1 ? mixture_.k1 : lastStage_;
        if (count_)
            mixturePrepare(mixture_, input_.data(), count_, stage);
    }

private:

    int directions() const {
        return grouped_ && !step_.owned && !massStride_ ? D : 1;
    }

    void liftFaces(int d, int axes, M *out) {
        if (axes > 1)
            lift<D><<<count_, threads>>>(basis_.data(), cells_.data(), d, projected_.data(), out);
        else
            lift<<<count_, threads>>>(basis_.data(), cells_.data(), d, projected_.data(), out);
        check(cudaGetLastError(), "AMR hydro lift");
    }

    double *massPlane(int d) {
        return massStride_ ? mass_.data() + d * massStride_ : nullptr;
    }

    void clearMassFluxes() {
        if (massBytes_)
            check(cudaMemset(mass_.data(), 0, massBytes_), "CUDA hydro mass flux reset");
    }

    // Schedules are compact on the host, indexed by absolute level on
    // the device. A fine-only tick leaves all earlier slots untouched.
    template <class T>
    void uploadRates(Buffer<T> &buffer, T const *rates, int n) {
        int const first = step_.start > 0 ? step_.start : 0;
        buffer.reserve(first + n);
        auto const bytes = std::size_t(n) * sizeof(T);
        check(cudaMemcpy(buffer.data() + first, rates, bytes, cudaMemcpyHostToDevice),
            "CUDA hydro level schedule");
        recordTransfer(cudaMemcpyHostToDevice, bytes);
    }

    History<D, sr> history() {
        return {base_.data(), partial_.data(), second_.data(), corrections_.data(),
            cycleSum_.data() != nullptr};
    }

    template <bool ader>
    void gather(M *out, int stage, int const *error = nullptr) {
        if (!step_.rows) return;
        liftMortars<ader><<<step_.rows, threads>>>(basis_.data(), mortarBasis_.data(),
            cells_.data(), mortars_.data(), rows_.data(), step_, projected_.data(), out,
            history(), stage, error);
        check(cudaGetLastError(), "CUDA hydro mortar lift");
    }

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
      , step_{count, count, 0, -1, 0}
      , grouped_(D == 2 && !sr && count <= int((128 * 1024) / sizeof(Face<D, sr>)))
      , params_(params)
      , input_(count)
      , projected_(grouped_ ? D * count : count) {
        basis_.upload(&basis, 1);
        cells_.upload(cells, count);
    }

    EulerView eulerView(int count, int faces, int rows) override {
        if constexpr (D == 3 && !sr) {
            return {count, faces, rows, cells_.data(), input_.data(), mass_.data(),
                mortars_.data(), rows_.data(), basis_.data()};
        }
        throw std::logic_error("Resident gravity requires 3D Euler");
    }

    void eulerStencil(int const *offsets, int count, int const *donors, int entries,
        double updateSwitch, double const *project) override {
        euler_ = std::make_unique<euler_step::Storage>();
        euler_->count = count;
        if (entries) {
            euler_->offsets.upload(offsets, std::size_t(count) + 1);
            euler_->donors.upload(donors, entries);
        }
        euler_->updateSwitch = updateSwitch;
        euler_->analyze.upload(project, Basis<3>::nodes * Basis<3>::modes);
        euler_->blocks.reserve((count - 1) / euler_step::threads + 1);
    }

    double eulerRate(int count, int coarsest) override {
        if constexpr (D == 3 && !sr) {
            // Face projections are idle during the pre-kick CFL estimate.
            static_assert(sizeof(euler_step::Rate) <= sizeof(Face<D, sr>));
            projected_.reserve(count);    // A failed growth may have released the old scratch.
            auto *rates = reinterpret_cast<euler_step::Rate *>(projected_.data());
            euler_step::rates<<<count, threads>>>(basis_.data(), cells_.data(),
                input_.data(), params_, coarsest, rates);
            check(cudaGetLastError(), "CUDA Euler nodal speeds");
            euler_step::maxRate<<<1, euler_step::threads>>>(rates, count);
            check(cudaGetLastError(), "CUDA Euler CFL reduction");
            double rate;
            check(cudaMemcpy(&rate, rates, sizeof(rate), cudaMemcpyDeviceToHost),
                "CUDA Euler CFL result");
            recordTransfer(cudaMemcpyDeviceToHost, sizeof(rate));
            if (!(std::isfinite(rate) && rate > 0))
                throw std::domain_error("Invalid CUDA Euler wave speed or mean");
            return rate;
        }
        throw std::logic_error("Resident gravity requires 3D Euler");
    }

    void eulerSave(int count) override {
        if (!euler_ || euler_->count != count)
            throw std::logic_error("Missing CUDA Euler entropy stencil");
        euler_->rollback.reserve(count);
        check(cudaMemcpyAsync(euler_->rollback.data(), input_.data(), sizeof(M) * std::size_t(count),
            cudaMemcpyDeviceToDevice), "CUDA Euler pre-kick snapshot");
    }

    void eulerRestore(int count) override {
        check(cudaMemcpyAsync(input_.data(), euler_->rollback.data(), sizeof(M) * std::size_t(count),
            cudaMemcpyDeviceToDevice), "CUDA Euler rollback");
    }

    void eulerRead(M *dest, int count) override {
        input_.download(dest, count);
    }

    bool eulerTick(Tick tick, SpaceTime<D> const *table) override {
        if constexpr (D == 3 && !sr) {
            constexpr int block = euler_step::threads;
            auto *sums = euler_->blocks.data();
            int const n = std::max(step_.active, step_.finishing);
            int const blocks = (n - 1) / block + 1;
            bool const final = step_.finishing == euler_->count;
            if (tick.first) {
                if (tick.drift) {
                    euler_step::startDrift<<<blocks, block>>>(cells_.data(), input_.data(),
                        step_, sums);
                    check(cudaGetLastError(), "CUDA Euler initial moment drift");
                } else {
                    check(cudaMemset(sums, 0, blocks * sizeof(*sums)), "CUDA Euler moment reset");
                }
            }
            // Read parent energy and ADER momentum directly from the
            // waiting histories. Only RK needs the intermediate means.
            tick.firstWaiting = tick.boundary;
            bool const drift = tick.drift;
            if (table) tick.drift = false;
            subcycle(nullptr, tick, table, nullptr, nullptr, 0);
            auto *result = reinterpret_cast<M *>(projected_.data());
            auto *loss = reinterpret_cast<LimiterLoss<3> *>(result + step_.finishing);
            auto const *means = tick.drift ?
                reinterpret_cast<double const *>(loss + step_.finishing) : nullptr;
            auto const *predictor = table ? polynomials_.data() : nullptr;
            if (final) {
                euler_step::collect<true><<<blocks, block>>>(cells_.data(), input_.data(),
                    base_.data(), step_, predictor, drift, loss, means, sums);
                check(cudaGetLastError(), "CUDA Euler final moment sums");
                euler_step::project<<<1, block>>>(sums, blocks, error_.data());
                check(cudaGetLastError(), "CUDA Euler moment projection");
                euler_step::restore<<<blocks, block>>>(basis_.data(), input_.data(), loss,
                    step_.finishing, sums);
                check(cudaGetLastError(), "CUDA Euler moment restoration");
            } else {
                euler_step::collect<false><<<blocks, block>>>(cells_.data(), input_.data(),
                    base_.data(), step_, predictor, drift, loss, means, sums);
                check(cudaGetLastError(), "CUDA Euler partial moment sums");
            }
            auto endpoint = step_;
            endpoint.active = endpoint.finishing;
            GhostTime<3, false> const time{cells_.data(), history(), spaceTime_.data(),
                predictor, endpoint, 0};
            euler_step::entropy<<<endpoint.active, threads>>>(basis_.data(), cells_.data(),
                input_.data(), params_, time, euler_->offsets.data(), euler_->donors.data(),
                euler_->updateSwitch, euler_->analyze.data(), error_.data());
            check(cudaGetLastError(), "CUDA Euler entropy synchronization");
            if (!final) return true;
            int error;
            error_.download(&error, 1);
            if (error) return false;
            limitsCompleted += (table ? 1 : 4) * pendingTicks_;
            if (!table) {
                completed += 3 * pendingTicks_;
                completedFaces += 3 * pendingFaces_;
            }
            return true;
        }
        throw std::logic_error("Resident gravity requires 3D Euler");
    }

    void configureGhosts(Donors<D> const *sources, int n) override {
        sources_.upload(sources, n);
        ghosts_.reserve(n);
    }

    void configureMortars(MortarBasis<D> const &basis, Mortar const *faces, int n,
        MortarRow const *rows, int nr) override {
        mortarBasis_.upload(&basis, 1);
        mortars_.upload(faces, n);
        rows_.upload(rows, nr);
        step_.rows = nr;
        step_.faces = n;
        projected_.reserve(n);
    }

    void select(Window step) override {
        count_ = step.active;
        step_ = step;
    }

    void beginMassFluxes(std::size_t cells, int mortars) override {
        // The stride covers the full hierarchy, even when select() switches
        // to a smaller active prefix. Mortars follow the D positive planes.
        auto const size = D * cells + mortars;
        if (size)
            mass_.reserve(size);
        else
            mass_ = {};
        massStride_ = cells;
        massBytes_ = size * sizeof(double);
        clearMassFluxes();
    }

    void exportMassFluxes(void *dest) override {
        if (!massBytes_)
            throw std::logic_error("CUDA hydro mass flux recording is disabled");
        check(cudaMemcpy(dest, mass_.data(), massBytes_, cudaMemcpyDeviceToHost),
            "CUDA hydro mass flux download");
        recordTransfer(cudaMemcpyDeviceToHost, massBytes_);
    }

    void configureExports(int const *indices, int n) override {
        exportIndices_.upload(indices, n);
    }

    void exportStates(M *states, int n) override {
        // The active derivative prefix is unused until the second exchange.
        exportModes<<<n, threads>>>(input_.data(), exportIndices_.data(), output_.data());
        check(cudaGetLastError(), "CUDA hydro export gather");
        output_.download(states, n);
    }

    template <typename T>
    static void uploadStrip(T *dst, T const *src, int n) {
        auto const bytes = std::size_t(n) * sizeof(T);
        check(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice), "CUDA hydro import");
        recordTransfer(cudaMemcpyHostToDevice, bytes);
    }

    void importStates(M const *states) override {
        uploadStrip(input_.data() + step_.owned, states, step_.imports);
    }

    void importIncrement(M const *states, int offset, int n, int stage) override {
        auto &buffer = stage == 0 ? base_ : stage == 1 ? partial_ : second_;
        uploadStrip(buffer.data() + offset, states, n);
    }

    void saveBoundary(M const *base, int n, int capacity) override {
        base_.reserve(capacity);
        base_.upload(base, n);
        partial_.reserve(capacity);
        second_.reserve(capacity);
        corrections_.reserve(step_.faces);
        // At stage one a provisional flux accompanies each first-half
        // fine flux. The regular face scratch is idle during this solve.
        projected_.reserve(std::size_t(2) * step_.faces);
    }

    void setRate(double x, double y, double z) override {
        params_.omega[0] = x;
        params_.omega[1] = y;
        params_.omega[2] = z;
        params_.moving = x != 0 || y != 0 || z != 0;
    }

    void refresh(double dt, unsigned char const *flags) override {
        if (step_.start >= 0) {
            retimeLevels<<<(count_ - 1) / 128 + 1, 128>>>(cells_.data(), count_, dt, step_.start);
            check(cudaGetLastError(), "CUDA hydro dyadic step metadata");
            return;
        }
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

    void spatial(StageRotation rates) {
        mixture_.error = (sr || step_.start >= 0) ? error_.data() : nullptr;
        if (count_) {
            volume<<<count_, threads>>>(basis_.data(), cells_.data(), params_, input_.data(),
                output_.data(), error_.data(), rates);
            check(cudaGetLastError(), "AMR hydro volume");
            if (mixture_.count)
                mixtureVolume(mixture_, basis_.data(), cells_.data(), params_,
                    input_.data(), rates, count_);
        }
        int const axes = directions();
        for (int d = 0; count_ && d < D; d += axes) {
            faces<<<dim3(count_ + step_.imports, axes), threads>>>(basis_.data(), cells_.data(), params_, d,
                input_.data(), projected_.data(), error_.data(), rates, step_, massPlane(d), mixtureMass_);
            check(cudaGetLastError(), "AMR hydro faces");
            if (mixture_.count)
                mixtureFaces<D, sr, false>(mixture_, basis_.data(), spaceTime_.data(),
                    cells_.data(), step_, d, rates.stage, mixtureMass_);
            liftFaces(d, axes, output_.data());
        }
        if (step_.faces) {
            rkMortars<<<step_.faces, threads>>>(basis_.data(), mortarBasis_.data(),
                cells_.data(), mortars_.data(), params_, step_, input_.data(), projected_.data(),
                history(), rates, error_.data(), massPlane(D), mixtureMass_, mixture_.scale);
            check(cudaGetLastError(), "CUDA hydro mortar flux");
            if (mixture_.count)
                mixtureMortars<D, sr, false>(mixture_, basis_.data(), spaceTime_.data(),
                    cells_.data(), step_, rates.stage, mixtureMass_, mortarBasis_.data(),
                    mortars_.data(), rows_.data());
            gather<false>(output_.data(), rates.stage,
                (sr || step_.start >= 0) ? error_.data() : nullptr);
        }
    }

    void combine(int stage, bool residentTick = false) {
        auto const n = stage == 2 && step_.start >= 0 ? step_.finishing : count_;
        auto const size = std::size_t(n) * M::fields * Basis<D>::modes;
        // A gravity batch can switch between synchronized and subcycled
        // intervals. Reuse the same full accumulator on either schedule
        // and keep partial_ compact for the waiting boundary histories.
        auto *sum = residentTick || step_.start >= 0 ? cycleSum_.data() : partial_.data();
        nextStage<<<(size + 127) / 128, 128>>>(input_.data(), output_.data(),
            base_.data(), sum, stage, size);
        check(cudaGetLastError(), "CUDA hydro SSPRK combination");
    }

    void limitPrefix(Window window, int ghostCount, int stage, M *dest, Limiter kind,
        bool patch, LimiterLoss<D> *loss, double *pressure) {
        if (ghostCount) {
            GhostTime<D, sr> const time{window.start < 0 ? nullptr : cells_.data(), history(),
                spaceTime_.data(), polynomials_.data(), window, stage < 0 ? 0 : stage};
            transferGhosts<<<ghostCount, threads>>>(basis_.data(), sources_.data(),
                input_.data(), ghosts_.data(), time);
            check(cudaGetLastError(), "CUDA hydro limiter ghosts");
        }
        limiter::limitModes<<<window.active, threads>>>(basis_.data(), cells_.data(), params_,
            input_.data(), ghosts_.data(), dest, kind, patch, loss, pressure, error_.data());
        check(cudaGetLastError(), "CUDA hydro spatial limiter");
    }

    void summarize(Tick tick, double *tail, bool ader, int stage) {
        if constexpr (!sr) {
            double *means = tick.drift ? tail + std::size_t(stage) * count_ * D : nullptr;
            double *energy = tick.firstWaiting < tick.boundary && (ader || stage == 1) ?
                tail + tick.means(count_, D, ader) : nullptr;
            if (!means && !energy) return;
            tickFields<<<(count_ - 1) / 128 + 1, 128>>>(cells_.data(), count_, tick.firstWaiting,
                input_.data(), history(), spaceTime_.data(), polynomials_.data(), means, energy);
            check(cudaGetLastError(), "CUDA hydro drift and entropy means");
        }
    }

    bool subcycle(M *packed, Tick tick, SpaceTime<D> const *table,
        amr::RkRotation const *rk, amr::RotationProfile<3> const *ader, int levels) override {
        constexpr auto kind = sr ? Limiter::component : Limiter::moments;
        bool const predictStep = table != nullptr;
        auto const bytes = tick.bytes<D, sr>(step_, predictStep);
        auto const prefix = limitedBytes<D, sr>(step_.finishing, !sr) - sizeof(int);
        auto const extra = bytes - prefix - sizeof(int);

        // Stage means normally fit directly in the tail of the endpoint
        // packet, beyond the face scratch used by the next RK stage.
        // A small finishing level may require relocating that tail once.
        constexpr auto faceBytes = sizeof(Face<D, sr>);
        bool const reflux = !predictStep && step_.start >= 0;
        auto const scratch = std::max(std::size_t(count_) * directions(), std::size_t(step_.faces) *
            (reflux ? 2 : 1)) * faceBytes;
        auto const offset = !predictStep && scratch > prefix ?
            std::max(scratch, prefix + extra) : prefix;
        auto const capacity = std::max({scratch, bytes, offset + extra});
        projected_.reserve((capacity + faceBytes - 1) / faceBytes);
        auto *packet = reinterpret_cast<unsigned char *>(projected_.data());
        auto *tail = reinterpret_cast<double *>(packet + offset);
        error_.reserve(1);
        if ((!sr && packed) || tick.first) {
            // With no host consumer between resident ticks, latch failure
            // until the final packet and commit the counters together.
            pendingTicks_ = pendingFaces_ = 0;
            check(cudaMemset(error_.data(), 0, sizeof(int)), "CUDA hydro subcycle status");
        }
        if (predictStep) {
            // The corrector accumulates in input_, including contributions
            // to a parent still waiting in its inactive suffix.
            predict(nullptr, *table, nullptr, 0, ader, levels, nullptr);
            summarize(tick, tail, true, 0);
        } else {
            auto const activeBytes = std::size_t(count_) * sizeof(M);
            base_.reserve(count_);
            cycleSum_.reserve(count_);
            output_.reserve(count_);
            if (reflux) {
                partial_.reserve(tick.boundary);
                second_.reserve(tick.boundary);
                corrections_.reserve(step_.faces);
            }
            check(cudaMemcpyAsync(base_.data(), input_.data(), activeBytes,
                cudaMemcpyDeviceToDevice), "CUDA hydro subcycle base");
            if (levels) uploadRates(stageRates_, rk, levels);
            for (int s = 0; s < 3; ++s) {
                // Preserve the suffix of output_: its pending K2 is
                // corrected by the second fine half-step's mortar lift.
                limitPrefix(step_, tick.ghosts, s, output_.data(), kind, true, nullptr, nullptr);
                if (tick.first)
                    std::swap(input_, output_);
                else
                    check(cudaMemcpyAsync(input_.data(), output_.data(), activeBytes,
                        cudaMemcpyDeviceToDevice), "CUDA hydro limited stage");
                spatial({levels ? stageRates_.data() : nullptr, s});
                combine(s, true);
                if (s < 2) summarize(tick, tail, false, s);
            }
        }

        Window endpoint = step_;
        endpoint.active = step_.finishing;
        auto *result = reinterpret_cast<M *>(packet);
        auto *loss = sr ? nullptr : reinterpret_cast<LimiterLoss<D> *>(result + endpoint.active);
        limitPrefix(endpoint, tick.endpointGhosts, 0, result, kind, true, loss, nullptr);
        if (offset != prefix && extra)
            check(cudaMemcpyAsync(packet + prefix, tail, extra, cudaMemcpyDeviceToDevice),
                "CUDA hydro subcycle means");
        check(cudaMemcpyAsync(input_.data(), result, std::size_t(endpoint.active) * sizeof(M),
            cudaMemcpyDeviceToDevice), "CUDA hydro retained endpoint");
        if (!packed) {
            ++pendingTicks_;
            pendingFaces_ += step_.faces;
            return true;
        }
        check(cudaMemcpyAsync(packet + bytes - sizeof(int), error_.data(), sizeof(int),
            cudaMemcpyDeviceToDevice), "CUDA hydro subcycle result");
        check(cudaMemcpy(packed, packet, bytes, cudaMemcpyDeviceToHost), "CUDA hydro endpoint");
        recordTransfer(cudaMemcpyDeviceToHost, bytes);
        int error;
        std::memcpy(&error, reinterpret_cast<unsigned char const *>(packed) + bytes - sizeof(int),
            sizeof(error));
        if (error) return false;
        limitsCompleted += predictStep ? 1 : 4 * (1 + pendingTicks_);
        if (!predictStep) {
            completed += 3 * (1 + pendingTicks_);
            completedFaces += 3 * (step_.faces + pendingFaces_);
        }
        return true;
    }

    bool limited(M *packed, Limiter kind, bool patch, bool collect, int ghostCount,
        int stage, bool advance, amr::RkRotation const *rotation, int levels) override {
        // Even with no active volume the subsequent flux call must run:
        // a waiting parent can border a fine patch on another rank.
        if (!count_) return true;
        if (advance) {
            saveBase();
            if (levels)
                stageRates_.upload(rotation, levels);
        }
        error_.reserve(1);
        check(cudaMemset(error_.data(), 0, sizeof(int)), "CUDA hydro limiter status");
        auto const bytes = limitedBytes<D, sr>(count_, collect);
        constexpr int block = 128;
        int const blocks = (count_ - 1) / block + 1;
        for (int s = advance ? 0 : 3; s <= 3; ++s) {
            // Limit into the inactive state, preserving all stencil reads.
            // The final pass appends the compact projection data and status.
            bool const final = s == 3;
            // A waiting parent's RK increment and ADER update occupy the
            // suffixes of output_ and input_. Only write the active prefix.
            bool const localEndpoint = (step_.start >= 0 || step_.owned) && packed;
            auto const size = final && packed ? (bytes + sizeof(M) - 1) / sizeof(M) : count_;
            if (localEndpoint)
                projected_.reserve((bytes + sizeof(Face<D, sr>) - 1) / sizeof(Face<D, sr>));
            else
                output_.reserve(size);
            M *dest = localEndpoint ? reinterpret_cast<M *>(projected_.data()) : output_.data();
            auto *loss = final && collect ?
                reinterpret_cast<LimiterLoss<D> *>(dest + count_) : nullptr;
            auto *pressure = !final && kind == Limiter::characteristic ?
                reinterpret_cast<double *>(projected_.data()) : nullptr;
            limitPrefix(step_, ghostCount, stage, dest, kind, patch, loss, pressure);
            if (step_.start < 0 && !step_.owned) {
                std::swap(input_, output_);
            } else if (!packed) {
                // Only the derivative consumes this prefix. A local endpoint
                // is followed by a new selection and a fresh host upload.
                check(cudaMemcpyAsync(input_.data(), dest, sizeof(M) * std::size_t(count_),
                    cudaMemcpyDeviceToDevice), "CUDA limited prefix");
            }
            if (!packed) {
                int error;
                error_.download(&error, 1);
                if (!error) ++limitsCompleted;
                return !error;
            }
            if (final)
                break;
            if constexpr (!sr) {
                if (pressure) {
                    auto *flags = reinterpret_cast<unsigned char *>(pressure + count_);
                    limiter::mark<<<blocks, block>>>(cells_.data(), input_.data(),
                        pressure, flags, params_.gamma, count_);
                    check(cudaGetLastError(), "CUDA hydro shock sensor");
                    limiter::transverse<<<blocks, block>>>(cells_.data(), flags, count_);
                    check(cudaGetLastError(), "CUDA hydro transverse faces");
                }
            }
            if (mixture_.count) prepareMixture(s);
            spatial({levels ? stageRates_.data() : nullptr, s});
            if (mixture_.count && s == 2)
                mixtureFinish<D>(mixture_, count_);
            combine(s);
        }
        auto *result = step_.start >= 0 || step_.owned ?
            reinterpret_cast<M *>(projected_.data()) : input_.data();
        auto *status = reinterpret_cast<unsigned char *>(result) + bytes - sizeof(int);
        check(cudaMemcpyAsync(status, error_.data(), sizeof(int), cudaMemcpyDeviceToDevice),
            "CUDA hydro limiter result");
        check(cudaMemcpy(packed, result, bytes, cudaMemcpyDeviceToHost),
            "CUDA hydro limited modes");
        recordTransfer(cudaMemcpyDeviceToHost, bytes);
        int error;
        std::memcpy(&error, reinterpret_cast<unsigned char const *>(packed) + bytes - sizeof(int),
            sizeof(error));
        if (error) {
            // A failed fused advance is repeated stage by stage. Its
            // provisional integrals must not survive that retry.
            if (advance) clearMassFluxes();
            if (!advance && step_.start < 0 && !step_.owned) {
                // A closed ADER corrector stayed resident for this pass.
                // Restore it intact for host limiting and step rejection.
                std::swap(input_, output_);
                input_.download(packed, count_);
            }
            return false;
        }
        limitsCompleted += advance ? 4 : 1;
        completed += advance ? 3 : 0;
        if (advance) completedFaces += 3 * std::size_t(step_.faces);
        return true;
    }

    bool apply(M* packed, amr::RkRotation const* rotation, int levels, int stage) override {
        // All three SSPRK stages share this tick's compact level table.
        if (levels && stage == 0) {
            uploadRates(stageRates_, rotation, levels);
        }
        StageRotation const rates{levels ? stageRates_.data() : nullptr, stage};
        // Only RK reads neighboring input modes after computing the volume.
        output_.reserve(count_);
        bool const checkState = sr || (step_.start >= 0 && step_.faces);
        if (checkState) {
            error_.reserve(1);
            check(cudaMemset(error_.data(), 0, sizeof(int)), "CUDA hydro stage status");
        }
        spatial(rates);
        if (checkState) {
            int error;
            error_.download(&error, 1);
            if (error == 3) return false;    // retry the hierarchy at half dt
            if (error == 1) throw std::domain_error("Inadmissible SRHD conserved state");
            if (error == 2) throw std::runtime_error("SRHD pressure recovery failed to converge");
        }
        if (mixture_.count && stage == 2 && step_.finishing)
            mixtureFinish<D>(mixture_, step_.finishing);
        if (stage_ < 0) {
            output_.download(packed, stage == 2 ? step_.finishing : count_);
        } else {
            combine(stage_);
            input_.download(packed, count_);
        }
        ++completed;
        completedFaces += step_.faces;
        return true;
    }

    void predict(M* packed, SpaceTime<D> const& a, Predictor<D>* traces, int mortars,
        amr::RotationProfile<3> const* rotation, int levels, double *momentum) override {
        if constexpr (!sr) {
            if (!spaceTime_.data())
                spaceTime_.upload(&a, 1);
            polynomials_.reserve(step_.owned ? step_.owned + step_.imports : count_);
            exported_.reserve(mortars);
            if (levels) uploadRates(profiles_, rotation, levels);
            auto const *active = levels ? profiles_.data() : nullptr;
            // This storage is idle until the face projection starts.
            auto *means = momentum ? reinterpret_cast<double *>(projected_.data()) : nullptr;
            if (count_) {
                predictVolume<<<count_, SpaceTime<D>::nodes>>>(basis_.data(), spaceTime_.data(),
                    cells_.data(), params_, input_.data(), polynomials_.data(),
                    mortars ? exported_.data() : nullptr,
                    active, means, mixture_.baseRho);
                check(cudaGetLastError(), "AMR ADER predictor and volume");
                if (mixture_.count)
                    mixturePredict(mixture_, basis_.data(), spaceTime_.data(), cells_.data(), params_,
                        input_.data(), polynomials_.data(), active, count_);
            }
            if (momentum && count_) {
                auto const bytes = std::size_t(count_) * D * sizeof(double);
                check(cudaMemcpy(momentum, means, bytes, cudaMemcpyDeviceToHost), "ADER momentum");
                recordTransfer(cudaMemcpyDeviceToHost, bytes);
            }
            exported_.download(traces, mortars);
            if (!step_.owned) correct(packed, nullptr, levels != 0);
        } else {
            throw std::logic_error("ADER requires Euler hydrodynamics");
        }
    }

    void correct(M *packed, Predictor<D> const *imports, bool rotating) override {
        if constexpr (!sr) {
            if (step_.imports)
                uploadStrip(polynomials_.data() + step_.owned, imports, step_.imports);
            auto const *active = rotating ? profiles_.data() : nullptr;
            int const axes = directions();
            for (int d = 0; count_ && d < D; d += axes) {
                predictFaces<<<dim3(count_ + step_.imports, axes), 2 * threads>>>(basis_.data(), spaceTime_.data(),
                    cells_.data(), params_, d, polynomials_.data(), projected_.data(), active,
                    step_, massPlane(d), mixtureMass_);
                check(cudaGetLastError(), "AMR ADER face projection");
                if (mixture_.count)
                    mixtureFaces<D, sr, true>(mixture_, basis_.data(), spaceTime_.data(),
                        cells_.data(), step_, d, -1, mixtureMass_);
                liftFaces(d, axes, input_.data());
            }
            if (step_.faces) {
                aderMortars<<<step_.faces, 2 * threads>>>(basis_.data(), mortarBasis_.data(),
                    spaceTime_.data(), cells_.data(), mortars_.data(), params_, step_,
                    polynomials_.data(), projected_.data(), active, massPlane(D), mixtureMass_);
                check(cudaGetLastError(), "CUDA ADER space-time mortar flux");
                if (mixture_.count)
                    mixtureMortars<D, sr, true>(mixture_, basis_.data(), spaceTime_.data(),
                        cells_.data(), step_, -1, mixtureMass_, mortarBasis_.data(),
                        mortars_.data(), rows_.data());
                gather<true>(input_.data(), -1);
            }
            if (packed)
                input_.download(packed, step_.finishing);
            ++completed;
            completedFaces += step_.faces;
        } else {
            throw std::logic_error("ADER requires Euler hydrodynamics");
        }
    }
};

}    // namespace

std::size_t completedBatches() noexcept {
    return completed;
}

std::size_t completedLimits() noexcept {
    return limitsCompleted;
}

std::size_t completedMortars() noexcept {
    return completedFaces;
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
