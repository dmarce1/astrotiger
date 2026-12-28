#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "grmhd_coupled.hpp"
#include "valencia_stress.hpp"

namespace grmhd {

void Parameters::validate() const {
    valencia::Parameters{gravity, gamma, fixedMetric, limiter, shockThreshold}.validate();
    atmosphere.validate();
    if (!(damping >= 0 && std::isfinite(damping))) {
        throw std::invalid_argument("GRMHD requires nonnegative finite cleaning damping");
    }
}

void addMatter(fo_ccz4::State &rate, Point const &gas, fo_ccz4::Parameters const &p) {
    valencia::detail::matterTerms(rate, gas, p);
}

fo_ccz4::Constraints constraints(fo_ccz4::State const &g, fo_ccz4::Gradient const &dg,
    Point const &gas) {
    return valencia::detail::residuals(g, dg, gas);
}

// Covariant hyperbolic cleaning in the ValenciaDivClean flux split.
// d_k(alpha sqrt(gamma) gamma^jk) uses the first-order fields directly,
// including tr(D_k) for off-constraint space-time predictor states.
Conserved sources(fo_ccz4::State const &g, Point const &gas, double damping) {
    using namespace fo_ccz4;
    auto rate = valencia::detail::geometricSources<Conserved>(g, gas);
    double const scale = gas.lapse * gas.volume;
    double const psi = gas.primitive.cleaning;
    rate[cleaning] = -scale * (g[K] + damping) * psi;
    auto const &inv = gas.metric.inv;
    for (int k = 0; k < 3; ++k) {
        double const bk = gas.primitive.magnetic[k];
        rate[cleaning] = std::fma(scale * bk, g[A + k], rate[cleaning]);
        for (int j = 0; j < 3; ++j) {
            auto &field = rate[magnetic + j];
            field = std::fma(-gas.volume * bk, g[B(k, j)], field);
        }
        if (psi == 0) {
            continue;
        }
        double const logDerivative = g[A + k] - g[P + k] + gas.metric.trace(g, D(k, 0, 0));
        Vector contracted{};
        for (int m = 0; m < 3; ++m) {
            for (int n = 0; n < 3; ++n) {
                contracted[m] += inv[k][n] * g[D(k, m, n)];
            }
        }
        for (int j = 0; j < 3; ++j) {
            double change = inv[j][k] * logDerivative;
            for (int m = 0; m < 3; ++m) {
                change -= 2 * inv[j][m] * contracted[m];
            }
            auto &field = rate[magnetic + j];
            field = std::fma(scale * psi * gas.phi2, change, field);
        }
    }
    return rate;
}

Coupled::Fluctuations Coupled::fluctuations(State const &l, State const &r, int axis,
    Parameters const &p) {
    Fluctuations result{};
    if (!p.fixedMetric) {
        auto const jump = fo_ccz4::fluctuations(l.geometry, r.geometry, axis, p.gravity);
        result.left.geometry = jump.left;
        result.right.geometry = jump.right;
    }
    Point const left(l.geometry, l.fluid, p.eos()), right(r.geometry, r.fluid, p.eos());
    auto const fl = left.flux(l.geometry, l.fluid, axis);
    auto const fr = right.flux(r.geometry, r.fluid, axis);
    auto const a = bounds(l.geometry, left, axis), b = bounds(r.geometry, right, axis);
    auto const shared = valencia::hll(l.fluid, r.fluid, fl, fr,
        std::min(a.lower, b.lower), std::max(a.upper, b.upper));
    for (std::size_t i = 0; i < shared.size(); ++i) {
        result.left.fluid[i] = shared[i] - fl[i];
        result.right.fluid[i] = fr[i] - shared[i];
    }
    return result;
}

} // namespace grmhd
