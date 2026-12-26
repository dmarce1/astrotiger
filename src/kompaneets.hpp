// Thermal, nonrelativistic Compton scattering in the isotropic approximation.
// See Jiang (2022), sections 2.4 and 3.3. The photon grid is fixed in h nu/kB.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "constants.hpp"
#include "moment_exchange.hpp"
#include "planck.hpp"

namespace radiation::kompaneets {

// CODATA 2022 electron mass in grams. Keep the project's code-unit kB and c.
inline double electronTemperature(Constants const& c) {
    return 9.1093837139e-28 * getUnits().g2code() * sqr(c.c) / c.kB;
}

inline double occupation(double x) {
    return x < 40 ? 1 / std::expm1(x) : std::exp(-x);
}

// Fit an occupation at the representative photon energy to the *integrated*
// Planck energy in each bin. Remove the common Wien exponential when both
// the occupation and the integrated energy would otherwise underflow.
inline double weight(double lo, double hi, double x, double fraction) {
    constexpr double norm = 15 / sqr(sqr(std::numbers::pi));
    // A wide band can have a resolved integral even after its midpoint
    // enters the underflow range. Use the factored form there as well.
    if (x < 600 || lo < 40) {
        // Let rates report an unresolved bin before a trapped division.
        // In the low-frequency limit expm1(x) rounds to x.
        if (fraction == 0 || (x < 1 && x * fraction <= norm / std::numeric_limits<double>::max())) {
            return 0;
        }
        return norm * occupation(x) / fraction;
    }
    auto const tail = [](double y) { return ((y + 3) * y + 6) * y + 6; };
    double const width = hi - lo;
    if (width == 0) {
        return 0;
    }
    if (width < 1.e-6) {
        return 1 / (width * lo * lo * lo);
    }
    double const remainder = width > 750 ? 0 : std::exp(-width) * tail(hi);
    return std::exp(lo - x) / (tail(lo) - remainder);
}

// With x=s/T, C=15 aR/pi^4 and s=h nu/kB, the photon flux toward larger
// s per unit path is -C sigma s^4 (T dn/ds + n + n^2)/T_electron.
// Exponential fitting across a face gives
//   J = C sigma s_edge^4 / T_electron * [A nL - (A+1+nL) nR],
//   A = 1/expm1(xR-xL).
// It vanishes for n_i=1/(lambda exp(x_i)-1) at any constant fugacity.
// Freeze only the stimulated factor nL at the current outer iterate.
inline void rates(auto& thermal, auto const& groups, auto& work, double temperature,
    double blackbody, double opacityOverRestTemperature) {
    constexpr double norm = 15 / sqr(sqr(std::numbers::pi));
    double lower = 0, previous = 0;
    for (std::size_t g = 0; g < thermal.size(); ++g) {
        auto& bin = thermal[g];
        auto& p = work[g];
        double const upper = groups[g].upper / temperature;
        auto const band = planckBand(lower, upper);
        p.blackbody = blackbody * band.fraction;
        p.edge = blackbody * (4 * band.fraction - band.derivative);
        double const multiplier = weight(lower, upper, bin.photon / temperature, band.fraction);
        if (!(multiplier > 0 && std::isfinite(multiplier))) {
            throw std::domain_error("Unresolved thermal Compton band, refine the frequency grid");
        }
        if (g) {
            auto& left = thermal[g - 1];
            double const a = occupation((bin.photon - left.photon) / temperature);
            double const stimulated = previous * (work[g - 1].state[0] / blackbody) / norm;
            double const factor = opacityOverRestTemperature * sqr(sqr(lower));
            left.up = factor * previous * a;
            bin.down = factor * multiplier * (1 + a + stimulated);
        }
        lower = upper;
        previous = multiplier;
    }
    thermal.front().down = thermal.back().up = 0;
}

// The extra isotropic source has H source beta times its energy source.
// In a contracted row scale E by s (1 - projection |beta|) so the two
// Kompaneets coefficients at each face exchange exactly one photon count.
// Transform the Doppler coefficients to these same variables. Eliminate
// without subtracting two large optical depths when scattering is stiff.
inline void solve(auto& thermal, auto& rows, auto const& work, double step, double speed) {
    auto const unit = [&](std::size_t g) {
        return thermal[g].photon * (1 - speed * rows[g].projection);
    };
    double incoming = 0, retained = 1;
    for (std::size_t g = 0; g < rows.size(); ++g) {
        auto& t = rows[g];
        auto const& p = work[g];
        std::size_t const l = g ? g - 1 : g, r = g + 1 < rows.size() ? g + 1 : g;
        double const u = unit(g);
        double const down = (t.down[0] - rows[l].projection * t.down[1]) * (u / unit(l));
        double const up = (t.up[0] - rows[r].projection * t.up[1]) * (u / unit(r));
        double const diffDown = t.down[0] - t.projection * t.down[1] - down;
        double const diffUp = t.up[0] - t.projection * t.up[1] - up;
        t.lower = step * (down + u * thermal[g].down);
        double const gain = step * (up + u * thermal[g].up);
        double const loss = t.diagonal + retained * t.lower + step * (diffDown + diffUp);
        double const pivot = loss + gain;
        if (!(pivot > 0 && std::isfinite(pivot))) {
            throw std::domain_error("Invalid thermal Compton scattering pivot");
        }
        t.inverse = 1 / pivot;
        retained = loss * t.inverse;
        t.energy = t.diagonal * (p.offset + p.weight * p.blackbody) / u + incoming;
        incoming = gain * t.inverse * t.energy;
    }
    incoming = 0;
    for (std::size_t g = rows.size(); g-- > 0;) {
        auto& t = rows[g];
        double const result = (t.energy + incoming) * t.inverse;
        incoming = t.lower * result;
        t.energy = unit(g) * result;
    }
}

// Every photon lost by a donor is gained by its neighbor. Unlike the bulk
// Doppler correction the two energy transfers differ by the photon energies.
// Gas energy follows from the same total-energy constraint as absorption.
inline void powers(auto& thermal, auto const& rows) {
    double incoming = 0;
    for (std::size_t g = 0; g < rows.size(); ++g) {
        double const outgoing = g + 1 == rows.size() ?
            0 :
            thermal[g].up * rows[g].energy - thermal[g + 1].down * rows[g + 1].energy;
        thermal[g].power = thermal[g].photon * (incoming - outgoing);
        incoming = outgoing;
    }
}

// The scattering matrix itself depends on T. Bracket the scalar material heat
// equation and update its secant from each new tridiagonal solution, without
// forming a dense Jacobian. The angular iteration updates stimulated scattering.
inline double temperatureSolve(auto& thermal, auto& rows, auto const& groups, auto& work,
    double step, double speed, double available, double guess, double tempFactor,
    double radiationUnit, double opacityOverRestTemperature) {
    double lo = 0, hi = available;
    for (auto const& p : work) {
        hi += p.initial[0];
    }
    if (!(hi > 0 && std::isfinite(hi))) {
        throw std::domain_error("Nonpositive Compton heat budget");
    }
    double heat = std::min(guess, hi), previous = heat, lastResidual = 0;
    for (int it = 0; it < 96; ++it) {
        double const temperature = tempFactor * heat;
        double const blackbody = moment_detail::weightedFourth(radiationUnit, temperature);
        rates(thermal, groups, work, temperature, blackbody, opacityOverRestTemperature);
        if (step == 0) {
            for (std::size_t g = 0; g < rows.size(); ++g) {
                rows[g].energy = work[g].state[0];
            }
            return heat;
        }
        solve(thermal, rows, work, step, speed);
        double residual = heat - available;
        for (std::size_t g = 0; g < rows.size(); ++g) {
            residual += rows[g].energy - work[g].initial[0];
        }
        if (!std::isfinite(residual)) {
            throw std::domain_error("Invalid thermal Compton energy balance");
        }
        if (std::abs(residual) <= 8.e-15 * heat) {
            return heat;
        }
        (residual > 0 ? hi : lo) = heat;
        double const slope =
            it && heat != previous ? (residual - lastResidual) / (heat - previous) : 1;
        previous = heat;
        lastResidual = residual;
        double const trial = heat - residual / (slope > 0 ? slope : 1);
        heat = lo < trial && trial < hi ? trial : lo + 0.5 * (hi - lo);
        if (heat == previous) {
            return heat;
        }
    }
    throw std::runtime_error("Thermal Compton heat solve failed to converge");
}

}    // namespace radiation::kompaneets
