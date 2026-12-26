#pragma once

#include <cfloat>
#include <cmath>

#include <cuda_runtime.h>

namespace astro_cuda::mhd {

// Scalar device counterpart of MHDState<double, D>. All three momentum
// and magnetic components are retained even on a two-dimensional mesh.
struct State {
    double u[9];

    __device__ double magneticSquared() const {
        return u[5] * u[5] + u[6] * u[6] + u[7] * u[7];
    }

    // As in hydro_detail::withSafeScale, use an even binary exponent so
    // both the energy scale and its square root are exact.
    __device__ double scale() const {
        double const magnitude = fmax(fabs(u[3]), fabs(u[4]));
        if (magnitude > 0 && magnitude < 0x1p-504) {
            for (int d = 0; d < 3; ++d)
                if (!(fabs(u[d]) < 0.0625 && fabs(u[5 + d]) < 1))
                    return 1;
            return 0x1p512;
        }
        if (magnitude >= 0x1p508) {
            int const shift = 507 - ilogb(magnitude);
            return ldexp(1., shift - (shift & 1));
        }
        return 1;
    }

    __device__ double margin(double factor) const {
        if (factor == 1) {
            return u[3] * (2 * u[4] - magneticSquared()) -
                (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
        }
        double const magnetic = sqrt(factor);
        double m2 = 0, b2 = 0;
        for (int d = 0; d < 3; ++d) {
            double const m = factor * u[d], b = magnetic * u[5 + d];
            m2 += m * m;
            b2 += b * b;
        }
        return (factor * u[3]) * (2 * (factor * u[4]) - b2) - m2;
    }

    __device__ bool valid() const {
        return u[3] > 0 && margin(scale()) > 0;
    }

    __device__ double pressure(double gamma) const {
        double const factor = scale();
        return ((gamma - 1) * 0.5) * margin(factor) / (u[3] * factor) / factor;
    }

    struct Waves {
        double lower, upper;
    };

    __device__ Waves waves(int dim, double gamma, double p) const {
        double const a = gamma * p;
        double const b1 = u[5 + (dim + 1) % 3], b2 = u[5 + (dim + 2) % 3], bn = u[5 + dim];
        double const transverse = b1 * b1 + b2 * b2;
        double const total = transverse + bn * bn;
        auto const fastPressure = [](double x, double y, double t) {
            return 0.5 * (x + y + sqrt((x - y) * (x - y) + 4 * x * t));
        };
        double s = fmax(a, total);
        double const low = sqrt(DBL_MIN), high = sqrt(DBL_MAX) / 4;
        double fast, v;
        if (s >= low && s <= high && u[3] >= low && u[3] <= high) {
            double const inv = 1 / u[3];
            fast = sqrt(fastPressure(a, total, transverse) * inv);
            v = u[dim] * inv;
        } else {
            // Avoid squaring an extreme pressure or taking 1/rho when
            // the characteristic speed itself is still representable.
            if (s == 0)
                s = 1;
            fast = sqrt(fastPressure(a / s, total / s, transverse / s)) * (sqrt(s) / sqrt(u[3]));
            v = u[dim] / u[3];
        }
        return {v - fast, v + fast};
    }

    __device__ double speed(int dim, double gamma, double p) const {
        auto const w = waves(dim, gamma, p);
        return fmax(-w.lower, w.upper);
    }

    __device__ static double cleaningFlux(double ch, double bn) {
        return fabs(ch) > sqrt(DBL_MAX) ? ch * (ch * bn) : (ch * ch) * bn;
    }

    __device__ State flux(int dim, double ch, double p) const {
        State f;
        double const inv = 1 / u[3], vn = u[dim] * inv, bn = u[5 + dim];
        double const total = p + 0.5 * magneticSquared();
        double mb = 0;
        for (int d = 0; d < 3; ++d) {
            f.u[d] = u[d] * vn - u[5 + d] * bn;
            f.u[5 + d] = u[5 + d] * vn - u[d] * (bn * inv);
            mb += u[d] * u[5 + d];
        }
        f.u[dim] += total;
        f.u[3] = u[dim];
        f.u[4] = (u[4] + total) * vn - mb * (bn * inv);
        f.u[5 + dim] = u[8];
        f.u[8] = cleaningFlux(ch, bn);
        return f;
    }
};

// Miyoshi & Kusano (2005), eqs. 38-48 and 59-63. Returning false selects
// the two-wave HLL flux for this face node only.
__device__ inline bool hlldFlux(State &f, State const &left, State const &right, int dim,
    double sl, double sr, double pl, double pr) {
    double const bn = left.u[5 + dim], bn2 = bn * bn;
    double const ul = left.u[dim] / left.u[3], ur = right.u[dim] / right.u[3];
    double const ptl = pl + 0.5 * left.magneticSquared();
    double const ptr = pr + 0.5 * right.magneticSquared();
    double const al = left.u[3] * (sl - ul), ar = right.u[3] * (sr - ur);
    if (!(al < 0 && ar > 0))
        return false;
    double const sm = (ar * ur - al * ul + (ptl - ptr)) / (ar - al);
    double const pt = ptl + al * (sm - ul);
    if (!(sl < sm && sm < sr && pt > 0))
        return false;

    struct Star {
        double rho, energy, v[2], b[2];
    };
    auto const star = [&](Star &q, State const &state, double speed, double u, double a,
                          double total) {
        double const gap = speed - sm, invGap = 1 / gap;
        q.rho = a * invGap;
        double const product = a * gap;
        double const tol = (64 * DBL_EPSILON) * (fabs(product) + bn2);
        double const denom = product - bn2;
        if (!(q.rho > 0 && denom >= -tol))
            return false;

        // For coincident fast and rotational waves, retain the incident
        // tangential states only in the parallel-field limit.
        bool const regular = denom > tol;
        double const factor = regular ? (sm - u) / denom : 0;
        double dotChange = (u - sm) * bn, v2 = sm * sm, b2 = bn2;
        double const invRho = 1 / state.u[3];
        for (int j = 0; j < 2; ++j) {
            int const d = (dim + j + 1) % 3;
            double const v = state.u[d] * invRho, b = state.u[5 + d];
            if (!(regular || b * b <= tol))
                return false;
            q.v[j] = v - bn * b * factor;
            q.b[j] = b * (1 + a * factor);
            dotChange += v * b - q.v[j] * q.b[j];
            v2 += q.v[j] * q.v[j];
            b2 += q.b[j] * q.b[j];
        }
        double const high = sqrt(DBL_MAX) / 4, low = sqrt(DBL_MIN);
        double const energy = state.u[4];
        if (fabs(speed - u) > high || energy > high || fabs(speed - u) < low || energy < low) {
            q.energy = ((speed - u) * invGap) * energy - total * (u * invGap) +
                pt * (sm * invGap) + bn * (dotChange * invGap);
        } else {
            q.energy = ((speed - u) * energy - total * u + pt * sm + bn * dotChange) * invGap;
        }
        return 2 * q.energy > q.rho * v2 + b2;
    };
    Star l, r;
    if (!star(l, left, sl, ul, al, ptl) || !star(r, right, sr, ur, ar, ptr))
        return false;

    double const wl = sqrt(l.rho), wr = sqrt(r.rho);
    auto const &upwind = sm < 0 ? r : l;
    bool const inner = fabs(sm) * (sm < 0 ? wr : wl) < fabs(bn);
    double const mass = sm * upwind.rho, sign = bn < 0 ? -1. : 1.;
    double const inverse = 1 / (wl + wr);
    double energy = upwind.energy, dot = sm * bn;
    for (int j = 0; j < 2; ++j) {
        int const d = (dim + j + 1) % 3;
        double v = upwind.v[j], b = upwind.b[j];
        if (inner) {
            double const before = v * b;
            v = (wl * l.v[j] + wr * r.v[j] + sign * (r.b[j] - l.b[j])) * inverse;
            b = (wr * l.b[j] + wl * r.b[j] + sign * wl * wr * (r.v[j] - l.v[j])) * inverse;
            energy += sign * (sm < 0 ? wr : -wl) * (before - v * b);
        }
        dot += v * b;
        f.u[d] = mass * v - bn * b;
        f.u[5 + d] = sm * b - bn * v;
    }
    f.u[dim] = mass * sm + pt - bn2;
    f.u[3] = mass;
    f.u[4] = (energy + pt) * sm - bn * dot;
    return true;
}

__device__ inline State solve(State left, State right, int dim, double ch, double gamma, bool hlld) {
    double const pl = left.pressure(gamma), pr = right.pressure(gamma);
    double bn = left.u[5 + dim], psi = 0;
    if (ch != 0) {
        // Mignone & Tzeferacos (2010), eqs. 23-25. Replace the normal
        // traces at fixed gas pressure. CT supplies a common trace already.
        double const bl = bn, br = right.u[5 + dim];
        bn = 0.5 * (bl + br - (right.u[8] - left.u[8]) / ch);
        psi = 0.5 * (left.u[8] + right.u[8] - ch * (br - bl));
        left.u[4] += 0.5 * (bn - bl) * (bn + bl);
        right.u[4] += 0.5 * (bn - br) * (bn + br);
        left.u[5 + dim] = right.u[5 + dim] = bn;
    }
    auto const sl = left.waves(dim, gamma, pl), sr = right.waves(dim, gamma, pr);
    double const lower = fmin(sl.lower, sr.lower), upper = fmax(sl.upper, sr.upper);
    State f;
    if (!(hlld && lower < 0 && upper > 0 && hlldFlux(f, left, right, dim, lower, upper, pl, pr))) {
        double const lo = fmin(0., lower), hi = fmax(0., upper);
        auto const fl = left.flux(dim, ch, pl), fr = right.flux(dim, ch, pr);
        double const speed = fmax(hi, -lo);
        // Keep the standard rounding path unless the products of speeds,
        // fluxes and jumps risk leaving the normal exponent range.
        if (speed < 0x1p-339 || fmax(speed, fmax(left.u[4], right.u[4])) > 0x1p339) {
            double const a = hi / speed, b = -lo / speed;
            double const inverse = 1 / (a + b), l = a * inverse, r = b * inverse;
            double const jump = lo * l;
            for (int i = 0; i < 8; ++i)
                f.u[i] = l * fl.u[i] + r * fr.u[i] + jump * (right.u[i] - left.u[i]);
        } else {
            double const inverse = 1 / (hi - lo);
            for (int i = 0; i < 8; ++i)
                f.u[i] = (hi * fl.u[i] - lo * fr.u[i] + (lo * hi) * (right.u[i] - left.u[i])) * inverse;
        }
    }
    f.u[5 + dim] = psi;
    f.u[8] = State::cleaningFlux(ch, bn);
    return f;
}

}    // namespace astro_cuda::mhd
