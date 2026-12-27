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
        double const lower = lo / std::fma(-factor, tail(hi), tail(lo));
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
    // For variance V, write q = <x^3> = fp + aV. The bounds follow from
    // testing (1 +/- x)(x-b)^2. Interpolate missing moments only in the
    // upwind split (Schneider, 2016, section 4).
    double const var = std::max(0., p - f * f);
    double a = 0;
    if (var > 0 && u[0] > 0) {
        double const lo = -(1 - p) / (1 + f), hi = (1 - p) / (1 - f);
        if constexpr (rank == 3) {
            auto const third = thirdMoment(u);
            double value = 0;
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    for (int k = 0; k < 3; ++k) {
                        value += axis[i] * axis[j] * axis[k] * third(i, j, k);
                    }
                }
            }
            a = std::clamp((value / u[0] - f * p) / var, lo, hi);
        } else {
            a = 0.5 * (lo + hi);
        }
    }
    // Cap the total departure at every outgoing angle. The sum of the
    // two positive parts is convex in t, so its maximum is at t = +/-1.
    // Use a lower bound on the moving scattering gain divided by sigma E.
    double const peak = std::max(left * (1 + f), right * (1 - f));
    double const bound = (1 - speed) * sqr((1 - speed) / (1 + speed));
    double const scale = scattering * (speed * peak > bound ? bound / peak : speed);
    // Keep (1-x)^2 factored for a nearly aligned beam. Evaluating
    // 1-2f+p directly can give an empty receiver zero energy but nonzero H.
    auto const direction = [&](auto& out, double sign, double weight) {
        double const z = sign * f, b = sign * a;
        // w_i = <x^i (1-x)^2> after reflecting x for downward transfers.
        double const w0 = sqr(1 - z) + var;
        double const w1 = z * w0 + (b - 2) * var;
        out[0] = weight * w0 / 4;
        out[1] = sign * weight * (2 * w0 + w1) / 12;
        if constexpr (rank >= 2) {
            // Mix Gauss and Lobatto representations matching f,p,q. Weights
            // 3/5 and 2/5 reproduce isotropic <x^4>=1/5. Gauss nodes satisfy
            // x^2 = b x + p - b z. Lobatto has one interior node y.
            double const y = p < 1 ? std::clamp(z - b * var / (1 - p), -1., 1.) : z;
            double const interior = (1 - p) * sqr(1 - y);
            double const gauss2 = p * w0 + b * (b - 2) * var;
            double const w2 = 0.6 * gauss2 + 0.4 * (w0 - interior);
            out[2] = weight * (3 * w0 + 2 * w1 + w2) / 24;
            if constexpr (rank == 3) {
                double const gauss3 = b * gauss2 + (p - b * z) * w1;
                double const w3 = 0.6 * gauss3 + 0.4 * (w1 - y * interior);
                out[3] = sign * weight * (4 * w0 + 3 * w1 + 2 * w2 + w3) / 40;
            }
        }
    };
    direction(transfer.up, 1., scale * right);
    direction(transfer.down, -1., scale * left);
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

inline void differences(auto& rows) {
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
    differences(rows);
}

}    // namespace radiation::doppler
