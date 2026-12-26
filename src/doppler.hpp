// Mixed-frame coherent scattering between fixed lab-frame frequency bands.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

#include "moment_exchange.hpp"
#include "planck.hpp"

namespace radiation::doppler {

using moment_detail::Vector;

// Reconstruct the spectrum as E_g B_nu(T)/B_g(T) in each donor band.
// Return nu B_nu / B_g at both edges. The endpoints at zero and infinity
// carry no flux. Remove the common exponential in a cold Wien tail.
inline std::array<double, 2> traces(double lo, double hi) {
    if (lo == hi) {
        // Distinct physical edges may coincide after division by T.
        // Use the narrow-band limit with the same departure cap below.
        return {lo == 0 ? 0. : 1e300, std::isinf(hi) ? 0. : 1e300};
    }
    if (lo >= 600) {
        auto const tail = [](double x) { return 1 + (3 + (6 + 6 / x) / x) / x; };
        double const width = hi - lo;
        if (width > 750) {
            return {lo / tail(lo), 0};
        }
        if (width < 1e-6) {
            double const center = lo / width;
            return {center * (1 + 0.5 * width), center * (1 - 0.5 * width)};
        }
        double const r = hi / lo;
        double const factor = r * r * r * std::exp(-width);
        double const lower = lo / (tail(lo) - factor * tail(hi));
        return {lower, lower * r * factor};
    }
    if (hi < 1e-80) {
        double const x = lo / hi;
        double const upper = 3 / std::max(1e-300, (1 - x) * (1 + x + x * x));
        return {x * x * x * upper, upper};
    }
    auto const density = [](double x) {
        return x == 0 || x >= 710 ? 0 : x * x * x * (x / std::expm1(x));
    };
    double const norm = (15 / sqr(sqr(std::numbers::pi))) / planckBand(lo, hi).fraction;
    return {density(lo) * norm, density(hi) * norm};
}

// Let x and t be incident and scattered direction cosines along the velocity.
// At O(v/c), delta ln(nu) = |beta| (t-x) (Hubeny & Burrows 2007, eq. 19).
// The l-th outgoing moment moving up across an edge is
//   < integral_x^1 t^l (t-x) dt / 2 >
// = ((l+1) - (l+2)<x> + <x^(l+2)>)/(2(l+1)(l+2)).
// Reverse both cosines for downward transfers. The two directional rates
// are nonnegative measures even when the spectral traces are discontinuous.
template <int rank>
void outgoing(auto& transfer, auto const& u, Vector const& axis, double speed, double lower,
    double upper, double scattering, double pressure) {
    if (scattering == 0) {
        transfer.up = transfer.down = {};
        return;
    }
    auto const [left, right] = traces(lower, upper);
    double const f = u[0] > 0 ?
        std::clamp(moment_detail::dot(axis, Vector{u[1], u[2], u[3]}) / u[0], -1., 1.) :
        0;
    double const p = u[0] > 0 ? std::clamp(pressure / u[0], f * f, 1.) : 1. / 3;
    // The realizable range for q=<x^3> follows by testing (1 +/- x)(x-a)^2.
    // Interpolate missing moments only in this upwind split, leaving the
    // physical-space closures unchanged (Schneider, 2016, section 4).
    double const qLo = f > -1 ? -p + sqr(p + f) / (1 + f) : -1;
    double const qHi = f < 1 ? p - sqr(p - f) / (1 - f) : 1;
    double q = 0.5 * (qLo + qHi);
    if constexpr (rank == 3) {
        if (u[0] > 0) {
            auto const third = thirdMoment(u);
            double value = 0;
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    for (int k = 0; k < 3; ++k) {
                        value += axis[i] * axis[j] * axis[k] * third(i, j, k);
                    }
                }
            }
            q = std::clamp(value / u[0], qLo, std::max(qLo, qHi));
        }
    }
    // Cap the total departure at every outgoing angle. The sum of the
    // two positive parts is convex in t, so its maximum is at t = +/-1.
    // Use a lower bound on the moving scattering gain divided by sigma E.
    double const peak = std::max(left * (1 + f), right * (1 - f));
    double const bound = (1 - speed) * sqr((1 - speed) / (1 + speed));
    double const scale = scattering * (speed * peak > bound ? bound / peak : speed);
    double const up = scale * right, down = scale * left;
    transfer.up[0] = up * std::max(0., 1 - 2 * f + p) / 4;
    transfer.down[0] = down * std::max(0., 1 + 2 * f + p) / 4;
    transfer.up[1] = up * (2 - 3 * f + q) / 12;
    transfer.down[1] = -down * (2 + 3 * f - q) / 12;
    if constexpr (rank >= 2) {
        // Mix the two-node Gauss and three-node Lobatto representations
        // matching f,p,q. Weights 3/5,2/5 reproduce isotropic m4=1/5.
        double const var = p - f * f;
        double const a = var > 0 ? std::clamp((q - f * p) / var, -2., 2.) : 0;
        double const x = p < 1 ? std::clamp((f - q) / (1 - p), -1., 1.) : 0;
        double const gauss4 = p * p + a * (q - f * p);
        double const m4 = 0.6 * gauss4 + 0.4 * (p - x * (f - q));
        transfer.up[2] = up * (3 - 4 * f + m4) / 24;
        transfer.down[2] = down * (3 + 4 * f + m4) / 24;
        if constexpr (rank == 3) {
            double const gauss = p * q + a * (gauss4 - f * q);
            double const m5 = 0.6 * gauss + 0.4 * (q - x * x * (f - q));
            transfer.up[3] = up * (4 - 5 * f + m5) / 40;
            transfer.down[3] = -down * (4 + 5 * f - m5) / 40;
        }
    }
}

// Axisymmetric angular integrals in the Cartesian moment storage order.
template <int rank>
void addAngular(auto& u, auto const& net, Vector const& e, double factor) {
    for (int d = 0; d < 3; ++d) {
        u[1 + d] += factor * net[1] * e[d];
    }
    if constexpr (rank >= 2) {
        double const transverse = (net[0] - net[2]) * 0.5;
        int f = 4;
        for (int i = 0; i < 2; ++i) {
            for (int j = i; j < 3; ++j) {
                u[f++] +=
                    factor * ((i == j ? transverse : 0) + (net[2] - transverse) * e[i] * e[j]);
            }
        }
        if constexpr (rank == 3) {
            double const trace = (net[1] - net[3]) * 0.5;
            for (int i = 0; i < 2; ++i) {
                for (int j = i; j < 2; ++j) {
                    for (int k = j; k < 3; ++k) {
                        double const sym =
                            (i == j ? e[k] : 0) + (j == k ? e[i] : 0) + (i == k ? e[j] : 0);
                        u[f++] +=
                            factor * (trace * sym + (net[3] - 3 * trace) * e[i] * e[j] * e[k]);
                    }
                }
            }
        }
    }
}

// At a fixed angular iterate A E = D (offset + weight B(T)). A contains
// the donor losses on the diagonal and gains in the two adjacent rows.
// The contracted energy equation projects a transfer Y onto Y0 - a Y1.
// The positive angular split uses a=0, even for a transparent receiver.
inline void factor(auto& rows, double step) {
    double retained = 1, previous = 0;
    for (std::size_t g = 0; g < rows.size(); ++g) {
        auto& t = rows[g];
        double const a = t.projection;
        double const left = g ? rows[g - 1].projection : a;
        double const right = g + 1 < rows.size() ? rows[g + 1].projection : a;
        t.lower = step * (t.down[0] - left * t.down[1]);
        // Keep the small retained part directly, avoiding 1-carry when
        // many scatterings occur in a single backward Euler step.
        double const loss = t.diagonal + retained * t.lower + step * (left - a) * t.down[1];
        double const pivot = loss + step * (t.up[0] - a * t.up[1]);
        t.inverse = 1 / pivot;
        t.carry = step * (t.up[0] - right * t.up[1]) * t.inverse;
        retained = (loss + step * (right - a) * t.up[1]) * t.inverse;
        t.response = (1 + t.lower * previous) * t.inverse;
        previous = t.response;
    }
    // Solve A^T z = 1 once. z^T D gives the summed energy and its derivative
    // without a tridiagonal solve at each temperature trial.
    previous = 0;
    for (auto it = rows.rbegin(); it != rows.rend(); ++it) {
        previous = it->response + it->carry * previous;
        it->response = it->diagonal * previous;
    }
}

inline void solve(auto& rows, auto const& work) {
    double incoming = 0;
    for (std::size_t g = 0; g < rows.size(); ++g) {
        auto& t = rows[g];
        auto const& p = work[g];
        t.energy = t.diagonal * (p.offset + p.weight * p.blackbody) + incoming;
        incoming = t.carry * t.energy;
    }
    incoming = 0;
    for (auto it = rows.rbegin(); it != rows.rend(); ++it) {
        it->energy = (it->energy + incoming) * it->inverse;
        incoming = it->lower * it->energy;
    }
    // One signed lab-frame flux per face for every represented moment.
    // Accumulate the same value with opposite signs in the two bands.
    rows.front().net.fill(0);
    for (std::size_t g = 1; g < rows.size(); ++g) {
        auto& low = rows[g - 1];
        auto& high = rows[g];
        for (std::size_t i = 0; i < low.net.size(); ++i) {
            double const flow = low.energy * low.up[i] - high.energy * high.down[i];
            low.net[i] -= flow;
            high.net[i] = flow;
        }
    }
}

}    // namespace radiation::doppler
