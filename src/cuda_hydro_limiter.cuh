// Degree-two periodic and AMR limiters. Face ghosts, when required, are
// already at the recipient's space and time resolution.
#pragma once

#include <cfloat>
#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "cuda_bernstein.cuh"
#include "cuda_hydro.hpp"

namespace astro_cuda::hydro::limiter {

template <int D, bool sr = false>
struct Vector {
    double u[Modes<D, sr>::fields];
};

template <int D, bool sr>
__device__ Vector<D, sr> mode(Modes<D, sr> const &v, int m) {
    Vector<D, sr> x;
    for (int f = 0; f < v.fields; ++f)
        x.u[f] = v.value[f][m];
    return x;
}

__device__ inline double minmod(double a, double b) {
    return (copysign(.5, a) + copysign(.5, b)) * fmin(fabs(a), fabs(b));
}

// Both Euler stencils freeze their frame at the central mean. In the
// moment limiter, the thermal jump always uses the energy residual.
template <int D>
struct Frame {
    double v[D], kinetic, sound, enthalpy, tau, invAcoustic, pressure;
    bool fallback;

    __device__ void set(Vector<D> const &mean, Parameters p, bool characteristic) {
        double const inv = 1 / mean.u[D];
        kinetic = 0;
        double k = 0;
        for (int d = 0; d < D; ++d) {
            v[d] = mean.u[d] * inv;
            kinetic += .5 * (v[d] * v[d]);
            k += .5 * inv * mean.u[d] * mean.u[d];
        }
        if (characteristic) {
            double const residual = mean.u[D + 1] - k;
            fallback = residual <= p.pressureSwitch * mean.u[D + 1];
            pressure = (p.gamma - 1) * (fallback ? pow(mean.u[D + 2], p.gamma) : residual);
            sound = sqrt(p.gamma * pressure * inv);
            enthalpy = (residual + pressure) * inv;
            tau = mean.u[D + 2] * inv;
            invAcoustic = 1 / (fallback ? tau : enthalpy);
        }
    }

    __device__ Vector<D> primitive(Vector<D> x) const {
        x.u[D + 1] -= kinetic * x.u[D];
        for (int d = 0; d < D; ++d) {
            x.u[d] -= v[d] * x.u[D];
            x.u[D + 1] -= v[d] * x.u[d];
        }
        return x;
    }

    __device__ Vector<D> conserved(Vector<D> a) const {
        a.u[D + 1] += kinetic * a.u[D];
        for (int d = 0; d < D; ++d) {
            a.u[D + 1] += v[d] * a.u[d];
            a.u[d] += v[d] * a.u[D];
        }
        return a;
    }

    __device__ Vector<D> waves(Vector<D> jump, int axis) const {
        auto const a = primitive(jump);
        double const difference = a.u[axis] * (1 / sound);
        double const sum = (fallback ? a.u[D + 2] : a.u[D + 1]) * invAcoustic;
        Vector<D> w;
        for (int j = 0; j < D; ++j)
            w.u[j + 1] = a.u[j];
        w.u[axis + 1] = a.u[D - 1];
        w.u[0] = .5 * (sum - difference);
        w.u[D] = a.u[D] - sum;
        w.u[D + 1] = fallback ? a.u[D + 1] - enthalpy * sum : a.u[D + 2] - tau * sum;
        w.u[D + 2] = .5 * (sum + difference);
        return w;
    }

    __device__ Vector<D> reconstruct(Vector<D> const &w, int axis) const {
        double const sum = w.u[0] + w.u[D + 2];
        Vector<D> jump;
        jump.u[D] = w.u[D] + sum;
        jump.u[D + 1] = kinetic * jump.u[D] + enthalpy * sum;
        jump.u[D + 2] = tau * sum;
        jump.u[fallback ? D + 1 : D + 2] += w.u[D + 1];
        for (int d = 0; d < D; ++d) {
            double const residual = d == axis ? sound * (w.u[D + 2] - w.u[0]) :
                w.u[1 + (d == D - 1 ? axis : d)];
            jump.u[d] = v[d] * jump.u[D] + residual;
            jump.u[D + 1] += v[d] * residual;
        }
        return jump;
    }
};

template <int D, bool sr>
__device__ Modes<D, sr> const &neighbor(
    Modes<D, sr> const *input, Modes<D, sr> const *ghosts, int i) {
    return i < 0 ? ghosts[-1 - i] : input[i];
}

// For a total-degree-two basis every parent is a mean or a linear
// coefficient. Only the x_d^2 child has derivative factor 1/3. The
// mixed modes each collect two candidates, in increasing axis order.
template <int D, bool sr>
__device__ Vector<D, sr> directional(Basis<D> const &b, Cell<D> const &cell,
    Modes<D, sr> const *input, Modes<D, sr> const *ghosts, Modes<D, sr> const &u,
    Frame<D> const &frame, int high) {
    Vector<D, sr> sum{};
    auto const original = mode(u, high);
    for (int d = 0; d < D; ++d) {
        for (int j = 0; j <= D; ++j) {
            if (b.target[d][j] != high)
                continue;
            auto const &left = neighbor(input, ghosts, cell.low[d]);
            auto const &right = neighbor(input, ghosts, cell.high[d]);
            double const factor = j == b.target[d][0] ? 1. / 3 : 1.;
            double const weight = j && j != b.target[d][0] ? .5 : 1.;
            Vector<D, sr> slope;
            for (int f = 0; f < u.fields; ++f) {
                double const mid = u.value[f][j];
                slope.u[f] = minmod(right.value[f][j] - mid, mid - left.value[f][j]);
            }
            auto limited = original;
            if constexpr (!sr) {
                slope = frame.waves(slope, d);
                limited = frame.waves(original, d);
            }
            for (int f = 0; f < u.fields; ++f)
                limited.u[f] = minmod(limited.u[f], slope.u[f] * factor);
            if constexpr (!sr)
                limited = frame.reconstruct(limited, d);
            for (int f = 0; f < u.fields; ++f) {
                double const x = original.u[f], y = limited.u[f];
                if (sr || (x > 0 && y > 0) || (x < 0 && y < 0))
                    sum.u[f] += y * weight;
            }
        }
    }
    return sum;
}

template <int D>
__device__ Vector<D> moment(Basis<D> const &b, Cell<D> const &cell,
    Modes<D, false> const *input, Modes<D, false> const *ghosts, Modes<D, false> const &u,
    Frame<D> const &frame, int high, unsigned &changed) {
    auto const a = frame.primitive(mode(u, high));
    auto means = a;
    auto faces = a;
    for (int d = 0; d < D; ++d) {
        for (int j = 0; j <= D; ++j) {
            if (b.target[d][j] != high)
                continue;
            auto const &left = neighbor(input, ghosts, cell.low[d]);
            auto const &right = neighbor(input, ghosts, cell.high[d]);
            double const factor = j == b.target[d][0] ? 1. / 3 : 1.;
            Vector<D> dl, dr, fl, fr;
            for (int f = 0; f < u.fields; ++f) {
                double const mid = u.value[f][j];
                dl.u[f] = (mid - left.value[f][j]) * factor;
                dr.u[f] = (right.value[f][j] - mid) * factor;
                fl.u[f] = dl.u[f] - left.value[f][high];
                fr.u[f] = dr.u[f] - right.value[f][high];
            }
            dl = frame.primitive(dl);
            dr = frame.primitive(dr);
            fl = frame.primitive(fl);
            fr = frame.primitive(fr);
            for (int f = 0; f < u.fields; ++f) {
                means.u[f] = minmod(means.u[f], minmod(dl.u[f], dr.u[f]));
                faces.u[f] = minmod(faces.u[f], minmod(fl.u[f], fr.u[f]));
            }
        }
    }
    Vector<D> delta;
    unsigned mask = 0;
    for (int f = 0; f < u.fields; ++f) {
        double const kept = copysign(fmax(fabs(means.u[f]), fabs(faces.u[f])), a.u[f]);
        delta.u[f] = kept - a.u[f];
        double const scale = fmax(fabs(u.value[f][0]), fabs(a.u[f]));
        if (fabs(delta.u[f]) > DBL_EPSILON * scale)
            mask |= 1u << f;
    }
    if (high > D && mask)
        atomicOr(&changed, mask);
    return delta;
}

template <class State>
__device__ double normalize(State &state) {
    auto &u = state.u;
    double const magnitude = fmax(fabs(u[2]), fabs(u[3]));
    double factor = 1;
    if (magnitude > 0 && magnitude < 0x1p-504 && fabs(u[0]) < .0625 && fabs(u[1]) < .0625)
        factor = 0x1p512;
    else if (magnitude >= 0x1p508 && isfinite(magnitude)) {
        int const shift = 507 - ilogb(magnitude);
        factor = ldexp(1., shift - (shift & 1));
    }
    for (double &x : u)
        x *= factor;
    return factor;
}

template <class State>
__device__ double discriminant(State const &state) {
    auto const &u = state.u;
    return u[3] * (2 * u[2] + u[3]) - u[0] * u[0] - u[1] * u[1];
}

using Rel = Vector<2, true>;

__device__ inline double margin(Rel state) {
    double const scale = normalize(state);
    auto const &u = state.u;
    double const norm = sqrt(u[2] * u[2] + (u[0] * u[0] + u[1] * u[1]));
    double const energy = u[2] + u[3];
    return (energy > 0 ? discriminant(state) / (energy + norm) : energy - norm) / scale;
}

__device__ inline bool admissible(Rel state) {
    normalize(state);
    // Close to cancellation, let the host evaluate the cone using the
    // production DG transform and its cell-average fallback.
    auto const &u = state.u;
    return u[2] > 0 && u[3] > 0 &&
        discriminant(state) > (32 * DBL_EPSILON) * u[3] * (2 * u[2] + u[3]);
}

__device__ inline double srFactor(Rel const &mean, Rel const &control) {
    auto scaled = control;
    normalize(scaled);
    if (control.u[2] > 0x1p-26 * mean.u[2] && control.u[3] > 0x1p-26 * mean.u[3] &&
        discriminant(scaled) > 0x1p-26 * scaled.u[3] * (2 * scaled.u[2] + scaled.u[3]))
        return 1;
    auto const fraction = [](double a, double b) {
        return b <= 0 ? (1 - 0x1p-26) * a / (a - b) : 1.;
    };
    return fmin(fraction(mean.u[2], control.u[2]), fraction(margin(mean), margin(control)));
}

__device__ inline double positive(double mean, double minimum, double fraction = 0x1p-26) {
    double const floor = fraction * mean;
    return minimum < floor ? (mean - floor) / (mean - minimum) : 1.;
}

template <int D>
__device__ void losses(Basis<D> const &b, Modes<D, false> const &u,
    Modes<D, false> const &v, double theta, double const *minimum, LimiterLoss<D> &loss) {
    auto const delta = [&](int f, int d) {
        int const m = b.target[d][0];
        return u.value[f][m] - theta * v.value[f][m];
    };
    int k = D;
    for (int i = 0; i < D; ++i) {
        loss.removed[i] = delta(D, i);
        for (int j = i + 1; j < D; ++j)
            loss.removed[k++] = delta(j, i) - delta(i, j);
    }
    double const rho = u.value[D][0], e = u.value[D + 1][0];
    loss.density = rho + theta * (minimum[0] - rho);
    loss.energy = e + theta * (minimum[1] - e);
}

// Only the first 9 or 27 lanes enter. An unpaired lane reads itself so
// every source participates and an all-NaN minimum stays NaN. Only lane
// zero consumes the result. Fold adjacent runs in control order to keep
// the serial fmin operand order even for distinct NaN payloads.
template <int controls>
__device__ double controlMinimum(double x, int lane) {
    static_assert(controls == 9 || controls == 27);
    constexpr unsigned mask = (1u << controls) - 1;
#pragma unroll
    for (int step = 1; step < controls; step *= 2) {
        int const source = lane + step < controls ? lane + step : lane;
        x = fmin(x, __shfl_sync(mask, x, source));
    }
    return x;
}

// Each block reads one immutable stencil. A primitive component advances
// to degree one iff some degree-two correction exceeded the host tolerance.
template <int D, bool sr>
__global__ void limitModes(Basis<D> const *basis, Cell<D> const *cells, Parameters params,
    Modes<D, sr> const *input, Modes<D, sr> const *ghosts, Modes<D, sr> *output,
    Limiter kind, bool patch, LimiterLoss<D> *loss, double *pressure, int *error) {
    using M = Modes<D, sr>;
    constexpr int modes = Basis<D>::modes;
    constexpr int controls = D == 3 ? 27 : 9;
    int const i = blockIdx.x, t = threadIdx.x;
    int const f = t / modes, m = t % modes;
    __shared__ M u, v;
    __shared__ Frame<D> frame;
    __shared__ unsigned changed;
    __shared__ double theta;
    if (f < M::fields)
        u.value[f][m] = input[i].value[f][m];
    __syncthreads();
    if (t == 0) {
        changed = 0;
        auto const mean = mode(u, 0);
        if constexpr (sr) {
            if (!admissible(mean))
                atomicCAS(error, 0, 3);
        } else {
            if (!(mean.u[D] > 0 && mean.u[D + 1] > 0 && mean.u[D + 2] > 0))
                atomicCAS(error, 0, 3);
            frame.set(mean, params, kind == Limiter::characteristic);
            if (pressure)
                pressure[i] = frame.pressure;
        }
    }
    __syncthreads();
    Vector<D, sr> a;
    if (t < modes) {
        if (t == 0)
            a = mode(u, 0);
        else if constexpr (sr)
            a = directional(*basis, cells[i], input, ghosts, u, frame, t);
        else if (kind == Limiter::moments)
            a = moment(*basis, cells[i], input, ghosts, u, frame, t, changed);
        else
            a = directional(*basis, cells[i], input, ghosts, u, frame, t);
    }
    __syncthreads();
    if (t < modes) {
        if constexpr (!sr) {
            if (t && kind == Limiter::moments) {
                if (t <= D) {
                    for (int j = 0; j < M::fields; ++j)
                        if (!(changed & (1u << j)))
                            a.u[j] = 0;
                }
                a = frame.conserved(a);
                for (int j = 0; j < M::fields; ++j)
                    a.u[j] += u.value[j][t];
            }
        }
        for (int j = 0; j < M::fields; ++j)
            v.value[j][t] = a.u[j];
    }
    __syncthreads();
    double minimum[sr ? 1 : 3];
    if (t < controls) {
        if constexpr (sr) {
            Rel control;
            for (int j = 0; j < M::fields; ++j)
                control.u[j] = bernstein<D>(v.value[j], t);
            minimum[0] = controlMinimum<controls>(srFactor(mode(u, 0), control), t);
        } else {
            for (int j = 0; j < 3; ++j)
                minimum[j] = controlMinimum<controls>(bernstein<D>(v.value[D + j], t), t);
        }
    }
    if (t == 0) {
        if constexpr (sr) {
            theta = minimum[0];
        } else {
            double const rho = u.value[D][0];
            theta = fmin(positive(rho, minimum[0], patch && D == 3 ? .1 : 0x1p-26),
                fmin(positive(u.value[D + 1][0], minimum[1]),
                    positive(u.value[D + 2][0], minimum[2])));
            if (kind == Limiter::moments && minimum[0] < 0x1p-26 * rho)
                theta = 0;
            if (loss)
                losses(*basis, u, v, theta, minimum, loss[i]);
        }
    }
    __syncthreads();
    if constexpr (sr) {
        // If the dense nodal transform is ambiguous close to the cone,
        // replay on the host with the production transform and fallback.
        if (t < Basis<D>::nodes) {
            Rel node;
            for (int j = 0; j < M::fields; ++j) {
                double x = v.value[j][0];
                for (int k = 1; k < modes; ++k)
                    x += basis->evaluate[k][t] * (theta * v.value[j][k]);
                node.u[j] = x;
            }
            if (!admissible(node))
                atomicCAS(error, 0, 3);
        }
    }
    if (f < M::fields) {
        double const value = m ? theta * v.value[f][m] : u.value[f][0];
        if (!isfinite(value))
            atomicCAS(error, 0, 3);
        output[i].value[f][m] = value;
    }
}

// TransverseShocks marks both cells of every compressive pressure jump.
// A cell reads its two neighbors to avoid racing on a packed byte.
template <int D>
__global__ void mark(Cell<D> const *cells, Modes<D, false> const *state,
    double const *pressure, unsigned char *flags, double gamma, int count) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count)
        return;
    unsigned bits = 0;
    for (int d = 0; d < D; ++d) {
        for (int side = 0; side < 2; ++side) {
            int const l = side ? i : cells[i].low[d], r = side ? cells[i].high[d] : i;
            constexpr double ratio = 0x1.6a09e667f3bcdp-1;
            if (pressure[l] < ratio * pressure[r] || pressure[r] < ratio * pressure[l]) {
                auto const &a = state[l].value;
                auto const &b = state[r].value;
                double const jump = a[d][0] / a[D][0] - b[d][0] / b[D][0];
                double const sound = fmax(sqrt(gamma * pressure[l] / a[D][0]),
                    sqrt(gamma * pressure[r] / b[D][0]));
                if (jump > double(.06f) * sound)
                    bits |= 1u << d;
            }
        }
    }
    flags[i] = bits;
}

template <int D>
__global__ void transverse(Cell<D> *cells, unsigned char const *flags, int count) {
    int const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count)
        return;
    unsigned mask = 0;
    for (int d = 0; d < D; ++d)
        if ((flags[i] | flags[cells[i].high[d]]) & ~(1u << d))
            mask |= 1u << d;
    cells[i].transverse = mask;
}

}    // namespace astro_cuda::hydro::limiter
