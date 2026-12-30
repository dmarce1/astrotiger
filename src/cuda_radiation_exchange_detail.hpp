// Implicit exchange of energy and momentum between gas and radiation.
// Adapted from OctoTiger m1radiation, source_solve.hpp and cpu_kernel.hpp.
// Copyright (c) 2019, 2026 AUTHORS
// Distributed under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#ifndef __CUDACC__
#include "container_arithmetic.hpp"
#include "radiation_state.hpp"
#include "util.hpp"
#endif

namespace {
namespace m1_implicit {

using T = double;
constexpr T kEpsilon = std::numeric_limits<T>::epsilon();

#ifdef __CUDACC__
// In the reflection-symmetric slab, beta and H have only their x component.
// Keep the same nonlinear solve and operation order as the full host system.
#define OCTOII_EXCHANGE_FN __device__
#define OCTOII_EXCHANGE_FAIL(message) return -1
constexpr int kDimensions = 1;
using Vector = T[kDimensions];

__device__ T sqr(T a) { return a * a; }
__device__ T dot(Vector const &a, Vector const &b) { return a[0] * b[0]; }
__device__ T min(T a, T b) { return b < a ? b : a; }
__device__ T max(T a, T b) { return a < b ? b : a; }
__device__ T clamp(T a, T lo, T hi) { return min(max(a, lo), hi); }
__device__ T abs(T a) { return fabs(a); }

struct MomentNorm {
    T scale, energy2, flux2;

    __device__ MomentNorm(T e, Vector const &f) {
        // Same powers of two as RadiationState<double>::squareScale.
        T const m = max(e, abs(f[0]));
        scale = m < 0x1p-508 ? 0x1p768 : m > 0x1p508 ? ldexp(1., 2 - ilogb(m)) : 1.;
        energy2 = sqr(scale * e);
        flux2 = sqr(scale * f[0]);
    }

    __device__ T discriminantRoot() const {
        return sqrt(4 * energy2 - 3 * min(energy2, flux2)) / scale;
    }
};

__device__ bool causal(T e, Vector const &f) {
    if (!isfinite(e) || !isfinite(f[0])) return false;
    MomentNorm const norm(e, f);
    return norm.flux2 <= (1 + 2e-12) * norm.energy2;
}
#else
#define OCTOII_EXCHANGE_FN
#define OCTOII_EXCHANGE_FAIL(message) THROW(message)
constexpr int kDimensions = 3;
using Vector = std::array<T, kDimensions>;
using std::abs;
using std::clamp;
using std::copysign;
using std::isfinite;
using std::max;
using std::min;
using std::sqrt;

// Use the transport cone's power-of-two scaling for both the initial
// moments and the off-cone probes in the implicit energy solve.
struct MomentNorm {
    T scale, energy2, flux2;

    MomentNorm(T Er, Vector const &F)
      : scale(RadiationState<T>::squareScale(
            max({Er, abs(F[0]), abs(F[1]), abs(F[2])})))
      , energy2(sqr(scale * Er))
      , flux2(sqr(scale * F[0]) + sqr(scale * F[1]) + sqr(scale * F[2])) {}

    T discriminantRoot() const {
        return sqrt(4 * energy2 - 3 * min(energy2, flux2)) / scale;
    }
};

bool causal(T const Er, Vector const &F) {
    if (!isfinite(Er) || !isfinite(F[0]) || !isfinite(F[1]) || !isfinite(F[2])) {
        return false;
    }
    MomentNorm const norm(Er, F);
    return norm.flux2 <= (1 + 2e-12) * norm.energy2;
}
#endif

struct Residual {
    T value;
    bool converged;
};

struct Trial {
    Vector F;
    T Er, eps;
    T slope;
};

// Solve for R (E, F/c) / (rho c²), R = c/c_hat. With the blackbody energy
// scaled the same way and opacities multiplied by c_hat dt, the physical
// gas equations, momentum elimination and scalar Jacobian are unchanged.
struct ImplicitEqs {
    T er0, eps0;
    Vector f0, beta0;
    T kappa, chi;
    T tempFactor, emission;

    OCTOII_EXCHANGE_FN T equilibrium(T const eps) const {
        if (kappa == 0 || emission == 0) {
            return 0;
        }
        T const temp = tempFactor * eps;
        return emission * temp * temp * temp * temp;
    }

    // Bound the absorbing part of the flux mean in the gas frame. The
    // Rosseland extinction used for transport remains unchanged.
    OCTOII_EXCHANGE_FN void boundFluxMean(T const scattering, T const initialSpeed2) {
        if (kappa <= chi - scattering) {
            return;
        }
        T const W = (2 * er0 + MomentNorm(er0, f0).discriminantRoot()) / 3;
        T const p = W - er0;
        T const comoving = W - dot(beta0, f0);
        T const Jp = comoving * (comoving / W) / (1 - initialSpeed2);
        T const J = Jp - p;
        T const B = equilibrium(eps0);
        if (B < J) {
            T const f = sqrt(clamp((Jp / J) * ((J - 3 * p) / J), 0.0, 1.0));
            chi = max(chi, scattering + f * (1 - B / J) * kappa);
        }
    }

    // Differentiate the converged momentum equation with respect to Er.
    // Only the projections u = beta.F' and x = (F/W).F' are needed.
    OCTOII_EXCHANGE_FN T jacobian(T const dEr, T const f2, T const beta2, T const g, T const lorentz,
        T const W, T const s, T const t, T const B, T const eps, T const exchange) const {
        T const r = g / W;
        T const lambda = W / s;
        T const K = chi * lorentz * t;
        T const inv = 1 / (1 + K + (K * W + dEr));
        T const z = chi * inv, j = z * lorentz;
        T const d1 = lambda * K * inv, d0 = inv + 2 * d1;
        T const m0 = 2 * lambda * r * j, m1 = (W - lambda * r) * j;
        T const m2 = j + W * z * t;
        T const p = beta2 - r, q = r - f2;
        T const a11 = 1 + p * m2, a12 = beta2 * d1 - p * m1;
        T const a21 = q * m2, a22 = 1 + r * d1 - q * m1;
        T const rhs1 = beta2 * d0 + p * m0, rhs2 = r * d0 + q * m0;
        T const det = a11 * a22 - a12 * a21;
        if (abs(det) <= 32 * kEpsilon * (1 + abs(a11 * a22) + abs(a12 * a21))) {
            return 0;
        }
        T const u = (rhs1 * a22 - rhs2 * a12) / det;
        T const x = (rhs2 * a11 - rhs1 * a21) / det;
        T const dW = lambda * (2 - x), dg = u - W * x;
        T const dShift = (1 + beta2) * ((r * dW - dg) * (r - beta2) +
            t * (dg - beta2 * dW + 2 * W * u)) - 2 * u * t * (g - W * beta2);
        T const dB = eps > 0 ? 4 * B * (u - 1) / eps : 0;
        return 1 - u * exchange + lorentz * (kappa * (1 - dB - dg - dShift) + chi * dShift);
    }

    // Mixed-frame M1 four-force, He, Wibking & Krumholz (2024), equations 3–4.
    OCTOII_EXCHANGE_FN Residual residual(
        T const Er, Trial &y, bool const linearize, int iteration) const {
        y.Er = Er;
        y.slope = 0;
        T const dEr = Er - er0;
        T drag = chi, advect = (4.0 / 3) * drag * Er;
        T work, g, beta2, W, s, t, lorentz, shift;
        for (int n = 0; ; ++n) {
            // Eliminate beta using beta + F = beta0 + f0 in all three directions.
            T const inv = 1 / (1 + drag + advect);
            work = g = beta2 = 0;
            for (int d = 0; d < kDimensions; ++d) {
                y.F[d] = (f0[d] + advect * (beta0[d] + f0[d])) * inv;
                T const du = f0[d] - y.F[d];
                T const beta = beta0[d] + du;
                work += du * (beta0[d] + 0.5 * du);
                g += y.F[d] * beta;
                beta2 += sqr(beta);
            }
            // Extend only the closure to the streaming limit for off-cone
            // bracket probes. Test causality again on the accepted moments.
            MomentNorm const norm(Er, y.F);
            bool const onCone = norm.flux2 <= norm.energy2;
            if (!onCone) {
                g *= (norm.scale * Er) / sqrt(norm.flux2);
            }
            s = norm.discriminantRoot();
            W = (2 * Er + s) / 3;
            t = W > 0 ? 1 - g / W : 1;
            lorentz = 1 + 0.5 * beta2;
            shift = (1 + beta2) * t * (g - W * beta2);
            T const nextDrag = chi * lorentz * t;
            T const nextAdvect = nextDrag * W + dEr;
            T const correction = abs(nextDrag - drag) * Er +
                abs(nextAdvect - advect) * sqrt(beta2);
            // The energy residual multiplies the remaining flux error by
            // chi. Resolve the momentum balance even at moving equilibrium.
            // Leave room for cancellation in nearly light-speed states.
            if (correction <= 32 * kEpsilon * (1 + nextDrag) * (Er > 0 ? Er : er0)) {
                y.eps = eps0 - (dEr + work);
                T const B = equilibrium(max(y.eps, 0.0));
                T const exchange = kappa * (Er - B - g - shift) + chi * shift;
                T const f = dEr + lorentz * exchange;
                // Test convergence before differentiating the flux equation.
                // In a thin cell the first residual can be the whole exchange.
                // Near a beam an energy tolerance alone can stop off the cone.
                if (abs(f) <= 1e-9 * min(Er, eps0) &&
                    (abs(f) <= 8 * kEpsilon * Er || (iteration > 0 && causal(Er, y.F)))) {
                    return {f, true};
                }
                if (linearize && W > 0 && onCone) {
                    T const f2 = norm.flux2 / sqr(norm.scale * W);
                    y.slope = jacobian(dEr, f2, beta2, g, lorentz, W, s, t, B, y.eps, exchange);
                }
                return {f, false};
            }
            // Nearly light-speed states in testRadiation can need more than 64 iterations.
            if (n == 255) {
#ifdef __CUDACC__
                // A final bracket probe may ignore the residual. Invalidate that trial too.
                y.Er = -1;
                return {NAN, false};
#else
                THROW("Implicit radiation flux failed to converge");
#endif
            }
            drag = nextDrag;
            advect = nextAdvect;
        }
    }

    // Safeguarded Newton in radiation energy. Expand the local interval
    // towards the physical bounds when the first probe misses the root.
    OCTOII_EXCHANGE_FN int solve(Trial &y, T const initialSpeed2) const {
        T const gas = eps0 + 0.5 * initialSpeed2;
        T const top = er0 + gas;
        T lo = 0, hi = top, flo = 0, fhi = 0;
        T Er = er0;
        bool newton = true;
        for (int n = 0; n < 128; ++n) {
            newton = newton && n < 8;
            auto const [f, converged] = residual(Er, y, newton, n);
            if (!isfinite(f)) {
                OCTOII_EXCHANGE_FAIL("Nonfinite implicit radiation residual");
            }
            if (converged) {
                return n;
            }
            if (n == 0) {
                T const distance = max(2 * abs(f), 4 * kEpsilon * er0);
                if (f > 0) {
                    lo = max(0.0, er0 - distance);
                } else {
                    hi = min(top, er0 + distance);
                }
            }
            if (f < 0) {
                lo = Er;
                flo = f;
                if (hi == Er && hi < top) {
                    hi = min(top, hi + (hi - er0));
                }
            } else {
                hi = Er;
                fhi = f;
                if (lo == Er && lo > 0) {
                    lo = max(0.0, lo - (er0 - lo));
                }
            }
            if (!(lo < hi)) {
                OCTOII_EXCHANGE_FAIL("Could not bracket implicit radiation energy");
            }
            if (newton && y.slope > 0 && isfinite(y.slope)) {
                T const ulp = kEpsilon * Er;
                T const step = copysign(max(abs(f / y.slope), ulp), f);
                T next = Er - step;
                // Avoid cancellation when nearly all radiation is absorbed.
                if (lo == 0 && step < Er + 8 * ulp) {
                    next = max(next, sqrt(kEpsilon) * Er);
                }
                if (lo < next && next < hi) {
                    Er = next;
                    continue;
                }
            }
            newton = false;
            if (flo == 0 || fhi == 0) {
                Er = flo == 0 ? lo : hi;
                continue;
            }
            Er = lo + 0.5 * (hi - lo);
            if (Er == lo || Er == hi) {
                // No representable interior value. Retain the smaller residual.
                Er = -flo < fhi ? lo : hi;
                if (Er != y.Er) {
                    residual(Er, y, false, n);
                }
                return n + 1;
            }
        }
        OCTOII_EXCHANGE_FAIL("Implicit radiation solver failed to converge");
    }
};

#undef OCTOII_EXCHANGE_FN
#undef OCTOII_EXCHANGE_FAIL

}    // namespace m1_implicit
}    // namespace
