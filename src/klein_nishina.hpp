// Isotropic relativistic Compton redistribution. See Sarkar, Chluba & Lee
// (2019), equations 2–7, and Acharya et al. (2021), section 4.2.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "dg/dg_matrices.hpp"
#include "kompaneets.hpp"

namespace radiation::kn {

template <int N>
void integrate(double lo, double hi, auto const& f) {
    using Rule = dg_detail::Rule<N, Quadrature::gaussLegendre>;
    double const scale = (hi - lo) / 2;
    for (int i = 0; i < N; ++i) {
        f(lo + scale * (1 + static_cast<double>(Rule::nodes[i])),
            scale * static_cast<double>(Rule::weights[i]));
    }
}

// With the polar cosines fixed, the scattered energy in the material frame
// is a + b cos(phi). Integrate the uniform azimuth exactly between bin edges.
inline void deposit(double* row, auto const& groups, double a, double b, double weight) {
    if (!(a > 0 && std::isfinite(a + b))) {
        throw std::domain_error("Unresolved Klein-Nishina photon energy");
    }
    auto const first = std::upper_bound(groups.begin(), groups.end(), a - b,
        [](double s, auto const& group) { return s < group.upper; });
    std::size_t i = first - groups.begin();
    double previous = 0;
    while (groups[i].upper < a + b) {
        double const c = std::clamp((a - groups[i].upper) / b, -1., 1.);
        double const cumulative = std::acos(c) / std::numbers::pi;
        row[i++] += weight * (cumulative - previous);
        previous = cumulative;
    }
    row[i] += weight * (1 - previous);
}

// Rows are incident groups. Include even events returning to the same bin
// so the row sum gives the total thermally averaged Klein–Nishina opacity.
// t = sqrt((gamma-1)/theta) removes the Maxwell–Jüttner endpoint singularity.
// The incident angular measure includes the relative photon/electron speed.
inline void tabulate(
    auto& table, auto const& groups, auto const& bands, double theta, double rest) {
    auto const n = bands.size();
    std::fill(table.begin(), table.end(), 0.);
    double normalization = 0;
    auto const electron = [&](double t, double wt) {
        double const kinetic = theta * t * t;
        double const gamma = 1 + kinetic, p = std::sqrt(kinetic * (2 + kinetic));
        double const w = wt * t * t * gamma * std::sqrt(2 + kinetic) * std::exp(-t * t);
        normalization += w;
        integrate<12>(-1., 1., [&](double mu, double wm) {
            double const d = std::fma(-p, mu, gamma);
            double const cosine = std::fma(gamma, mu, -p) / d;
            double const sine = std::sqrt(1 - mu * mu) / d;
            double const flux = w * wm * 0.5 * d / gamma;
            for (std::size_t i = 0; i < n; ++i) {
                double const x = d * bands[i].photon / rest;
                if (!(x > 0 && std::isfinite(x))) {
                    throw std::domain_error("Unresolved Klein-Nishina photon energy");
                }
                // In the electron rest frame r = nu_out/nu_in and
                // u = -log(r) resolves the forward peak at high energy.
                integrate<12>(0., std::log1p(2 * x), [&](double u, double wu) {
                    double const shift = std::expm1(u);
                    double const r = 1 / (1 + shift);
                    double const z = std::clamp(1 - shift / x, -1., 1.);
                    double const sin2 = (1 - z) * (1 + z);
                    double const cross = 0.375 * (wu / x) * (1 + r * (r - sin2));
                    double const s = rest * x * r;
                    deposit(table.data() + i * n, groups, s * (gamma + p * cosine * z),
                        s * p * sine * std::sqrt(sin2), flux * cross);
                });
            }
        });
    };
    integrate<12>(0, 2.5, electron);
    integrate<12>(2.5, 7, electron);
    for (double& value : table) {
        value *= groups.front().scattering / normalization;
    }
}

// Only the two bracketing tables are retained per worker. Interpolate the
// spontaneous probabilities before imposing balance at the actual trial T.
inline double interpolate(
    auto& kernel, auto const& groups, auto const& bands, double temperature, double rest) {
    double const theta = temperature / rest;
    if (!(theta > 0 && std::isfinite(theta))) {
        throw std::domain_error("Invalid relativistic electron temperature");
    }
    double const point = 64 * std::log2(theta);
    double const index = std::floor(point);
    double const old = kernel.index;
    if (index != old) {
        // A failed tabulation must leave both cached entries invalid.
        kernel.index = -std::numeric_limits<double>::infinity();
        if (std::abs(index - old) == 1) {
            kernel.low.swap(kernel.high);
        }
        if (index != old + 1) {
            tabulate(kernel.low, groups, bands, std::exp2(index / 64), rest);
        }
        if (index != old - 1) {
            tabulate(kernel.high, groups, bands, std::exp2((index + 1) / 64), rest);
        }
        kernel.index = index;
    }
    return point - index;
}

// log of the Planck energy fraction. In the far Wien tail factor out
// exp(-lo) so cold hard-photon bins can still scatter by recoil.
inline double logFraction(double lo, double hi, double fraction) {
    if (fraction >= std::numeric_limits<double>::min()) {
        return std::log(fraction);
    }
    if (!(lo >= 40 && hi > lo)) {
        throw std::domain_error("Unresolved Klein-Nishina frequency interval");
    }
    auto const tail = [](double x) { return ((x + 3) * x + 6) * x + 6; };
    double const width = hi - lo;
    double const integral = width < 1.e-6 ?
        width * lo * lo * lo :
        tail(lo) - (width > 750 ? 0 : std::exp(-width) * tail(hi));
    return std::log(15 / sqr(sqr(std::numbers::pi)) * integral) - lo;
}

inline void rates(auto& kernel, auto const& groups, auto const& bands, auto& work,
    double temperature, double blackbody, double rest) {
    auto& m = kernel.matrix;
    auto& bins = kernel.bins;
    auto const n = bins.size();
    if (!(blackbody > 0 && std::isfinite(blackbody))) {
        throw std::domain_error("Invalid relativistic Planck energy");
    }
    double const f = interpolate(kernel, groups, bands, temperature, rest);
    double lo = 0;
    for (std::size_t i = 0; i < n; ++i) {
        double const hi = groups[i].upper / temperature;
        double const x = bands[i].photon / temperature;
        auto const band = planckBand(lo, hi);
        auto& b = bins[i];
        work[i].blackbody = blackbody * band.fraction;
        work[i].edge = blackbody * (4 * band.fraction - band.derivative);
        double const logB = logFraction(lo, hi, band.fraction);
        double const logPhase = logB + std::log(-std::expm1(-x));
        b.logWeight = logPhase - std::log(bands[i].photon);
        b.occupation = 0;
        if (work[i].state[0] > 0) {
            double const logN = std::log(work[i].state[0]) + std::log(b.frame)
                - std::log(blackbody) - x - logPhase;
            if (!(logN < std::log(std::numeric_limits<double>::max()))) {
                throw std::domain_error("Unresolved relativistic photon occupation");
            }
            b.occupation = std::exp(logN);
        }
        b.scattering = b.loss = 0;
        for (std::size_t j = i * n; j < (i + 1) * n; ++j) {
            m[j] = std::lerp(kernel.low[j], kernel.high[j], f);
            b.scattering += m[j];
        }
        lo = hi;
    }
    // Project each pair of quadrature rates onto W_i P_ij = W_j P_ji
    // in the least-squares sense. W_i = B_i (1-exp(-x_i))/s_i.
    // The common limiter leaves the balance relation intact and reserves
    // nonnegative same-bin gain on a coarse or truncated representative grid.
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            auto& up = m[i * n + j];
            auto& down = m[j * n + i];
            double const delta = bins[j].logWeight - bins[i].logWeight;
            double const r = std::exp(-std::abs(delta));
            auto& larger = delta > 0 ? up : down;
            auto& smaller = delta > 0 ? down : up;
            larger = (larger + r * smaller) / (1 + r * r);
            smaller = r * larger;
            bins[i].loss += up;
            bins[j].loss += down;
        }
    }
    for (auto& b : bins) {
        b.scale = b.loss > b.scattering ? b.scattering / b.loss : 1;
        b.loss = 0;
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            double const limit = std::min(bins[i].scale, bins[j].scale);
            m[i * n + j] *= limit;
            auto& down = m[j * n + i];
            down *= limit;
            // Combine the two stimulated products using detailed balance.
            // Only n_i is lagged. A same-bin event has no induced term.
            double const dx = (bands[j].photon - bands[i].photon) / temperature;
            double const extra = down * bins[i].occupation * (-std::expm1(-dx));
            down += extra;
            bins[j].scattering += extra;
            bins[i].loss += m[i * n + j];
            bins[j].loss += down;
            // Loss and stimulated scattering use comoving rates. Apply J/E
            // only once, when the rate will multiply the lab donor energy.
            m[i * n + j] *= bins[i].frame;
            down *= bins[j].frame;
        }
    }
}

// Conservative dense elimination shared by the isotropic and angular
// operators. The diagonal stores the part of each donor column not scattered.
inline void eliminate(auto& m, auto& rows) {
    auto const n = rows.size();
    for (std::size_t k = 0; k < n; ++k) {
        double* out = m.data() + k * n;
        double pivot = out[k];
        for (std::size_t j = k + 1; j < n; ++j) {
            pivot += out[j];
        }
        if (!(pivot > 0 && std::isfinite(pivot))) {
            throw std::domain_error("Invalid Klein-Nishina scattering pivot");
        }
        rows[k].inverse = 1 / pivot;
        for (std::size_t i = k + 1; i < n; ++i) {
            rows[i].energy += out[i] * rows[k].inverse * rows[k].energy;
            double* donor = m.data() + i * n;
            double const ratio = donor[k] * rows[k].inverse;
            donor[i] += ratio * out[k];
            for (std::size_t j = k + 1; j < n; ++j) {
                if (j != i) {
                    donor[j] += ratio * out[j];
                }
            }
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        double rhs = rows[i].energy;
        for (std::size_t j = i + 1; j < n; ++j) {
            rhs += m[j * n + i] * rows[j].energy;
        }
        rows[i].energy = rhs * rows[i].inverse;
    }
}

// Backward Euler in photon variables E_i/s_i. Storage is indexed donor
// first. Store positive off-diagonal gains and the residual column sum
// separately so arbitrarily stiff conservative losses cannot erase the 1.
inline void solve(
    auto& kernel, auto const& bands, auto& rows, auto const& work, double step, double speed) {
    auto& m = kernel.matrix;
    auto const n = rows.size();
    for (std::size_t i = 0; i < n; ++i) {
        auto& row = rows[i];
        auto const& p = work[i];
        double const scale = 1 / (1 - speed * row.projection);
        row.energy = row.diagonal * scale * (p.offset + p.weight * p.blackbody) / bands[i].photon;
        double& residual = m[i * n + i];
        residual = row.diagonal * scale;
        for (std::size_t j = 0; j < n; ++j) {
            if (i != j) {
                m[i * n + j] *= step;
            }
        }
        auto const doppler = [&](std::size_t j, auto const& out) {
            double const a = rows[j].projection;
            double const gain = step * (out[0] - a * out[1]) * (bands[i].photon / bands[j].photon) /
                (1 - speed * a);
            m[i * n + j] += gain;
            residual += step * scale * (out[0] - row.projection * out[1]) - gain;
        };
        if (i) {
            doppler(i - 1, row.down);
        }
        if (i + 1 < n) {
            doppler(i + 1, row.up);
        }
    }
    eliminate(m, rows);
    for (std::size_t i = 0; i < n; ++i) {
        rows[i].energy *= bands[i].photon;
    }
}

inline void powers(auto const& kernel, auto& bands, auto const& work) {
    auto const n = bands.size();
    for (auto& band : bands) {
        band.power = 0;
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            double const flux = kernel.matrix[i * n + j] * (work[i].state[0] / bands[i].photon) -
                kernel.matrix[j * n + i] * (work[j].state[0] / bands[j].photon);
            bands[i].power -= bands[i].photon * flux;
            bands[j].power += bands[j].photon * flux;
        }
    }
}

}    // namespace radiation::kn
