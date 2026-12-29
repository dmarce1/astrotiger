#pragma once

#include <cmath>
#include <numbers>

#include "fo_ccz4.hpp"
#include "fo_ccz4_constraints.hpp"
#include "valencia.hpp"

namespace valencia::detail {

using std::numbers::pi;

// S^i_j = v^i S_j + p* delta^i_j - B^i b_j/W. The optional magnetic
// terms vanish at compile time in the five-field GRHD model.
double pressure(auto const &gas) {
    if constexpr (requires { gas.totalPressure; }) {
        return gas.totalPressure;
    } else {
        return gas.primitive.pressure;
    }
}

// In 3+1 form the momentum source contracts the stress with d_k gamma_ij/2,
// while the energy source uses K_ij. Neither requires time derivatives of g.
template <class Fields, int unit = 1, class Gas>
Fields geometricSources(fo_ccz4::State const &g, Gas const &gas) {
    using namespace fo_ccz4;
    if constexpr (unit == 1) {
        // The lapse, off-diagonal multiplicity or magnetic tension can
        // overflow before contraction with a small (even zero) derivative.
        if (gas.energy >= 0x1p1016) [[unlikely]] {
            return geometricSources<Fields, 256>(g, gas);
        }
    }
    Fields result{};
    double const alpha = gas.lapse;
    double const scale = alpha * gas.volume;
    auto const &v = gas.primitive.velocity;
    double const isotropic = pressure(gas) / unit;
    for (int k = 0; k < 3; ++k) {
        result[k] = -scale * (gas.energy / unit) * g[A + k];
        result[tau] = std::fma(-scale * (gas.raised[k] / unit), g[A + k], result[tau]);
        for (int i = 0; i < 3; ++i) {
            result[k] = std::fma(gas.volume * (gas.momentum[i] / unit), g[B(k, i)], result[k]);
        }
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            // S^ij / phi^2 with the symmetric multiplicity and alpha sqrt(gamma).
            double anisotropic = (gas.raised[i] / unit) * v[j];
            if constexpr (requires { gas.tension; }) {
                anisotropic -= (gas.tension[i] / unit) * gas.primitive.magnetic[j];
            }
            double const stress = scale * (i == j ? 1 : 2) *
                (anisotropic / gas.phi2 + isotropic * gas.metric.inv[i][j]);
            double const gij = gas.metric.g[i][j];
            result[tau] = std::fma(stress, g[at(i, j)] + gij * g[K] / 3, result[tau]);
            for (int k = 0; k < 3; ++k) {
                result[k] = std::fma(stress, g[D(k, i, j)] - gij * g[P + k], result[k]);
            }
        }
    }
    if constexpr (unit != 1) {
        for (int i : {0, 1, 2, tau}) {
            result[i] *= unit;
        }
    }
    return result;
}

// Dumbser et al., arXiv:1909.03455, Eq. (34). The vacuum K equation
// retains R, so its matter term is 4 pi alpha (S - 3 E).
template <int unit = 1, class Gas>
void matterTerms(fo_ccz4::State &rate, Gas const &gas, fo_ccz4::Parameters const &p) {
    using namespace fo_ccz4;
    // Scale before forming 3E, 3p*, magnetic tension and the connection.
    // Include the incoming vacuum rate in the same units until cancellation.
    if constexpr (unit == 1) {
        if (gas.energy >= 0x1p1016) [[unlikely]] {
            return matterTerms<256>(rate, gas, p);
        }
    }
    double const factor = 8 * pi * gas.lapse;
    auto const &v = gas.primitive.velocity;
    double anisotropicTrace = 0;
    for (int i = 0; i < 3; ++i) {
        anisotropicTrace += (gas.momentum[i] / unit) * v[i];
        if constexpr (requires { gas.tension; }) {
            anisotropicTrace -= (gas.lowerTension[i] / unit) * gas.primitive.magnetic[i];
        }
    }
    double const trace = anisotropicTrace + 3 * (pressure(gas) / unit);
    rate[K] = unit * std::fma(0.5 * factor, trace - 3 * (gas.energy / unit), rate[K] / unit);
    rate[theta] = std::fma(-factor * p.e * p.e, gas.energy, rate[theta]);
    for (int i = 0; i < 3; ++i) {
        // Raise S_i with the conformal inverse in the GammaHat equation.
        double const connection = -2 * factor * (gas.raised[i] / unit) / gas.phi2;
        rate[gammaHat + i] = unit * (rate[gammaHat + i] / unit + connection);
        if (!p.frozenShift) {
            rate[driver + i] = unit * (rate[driver + i] / unit + connection);
        }
        // The isotropic pressure cancels in the trace-free projection.
        double lowered = 0;
        for (int j = 0; j < 3; ++j) {
            lowered += gas.metric.g[i][j] * v[j];
        }
        for (int j = i; j < 3; ++j) {
            double stress = lowered * (gas.momentum[j] / unit);
            if constexpr (requires { gas.tension; }) {
                stress -= gas.phi2 * (gas.lowerMagnetic[i] / unit) * gas.lowerTension[j];
            }
            auto &component = rate[at(i, j)];
            double const traceFree = stress - gas.metric.g[i][j] * anisotropicTrace / 3;
            component = unit * std::fma(-factor, traceFree, component / unit);
        }
    }
}

template <class Gas>
fo_ccz4::Constraints residuals(fo_ccz4::State const &g, fo_ccz4::Gradient const &dg,
    Gas const &gas) {
    return fo_ccz4::detail::matterConstraints(g, dg, gas.energy, gas.momentum);
}

} // namespace valencia::detail
