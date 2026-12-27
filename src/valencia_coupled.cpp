#include <algorithm>
#include <numbers>
#include <stdexcept>

#include "valencia_coupled.hpp"

namespace valencia {

using std::numbers::pi;

void Parameters::validate() const {
    gravity.validate();
    if (!(gamma > 1 && gamma <= 2)) {
        throw std::invalid_argument("Valencia requires 1 < gamma <= 2");
    }
}

// In 3+1 form the momentum source contracts the stress with d_k gamma_ij/2,
// while the energy source uses K_ij. Neither requires time derivatives of g.
Conserved sources(fo_ccz4::State const &g, Point const &gas) {
    using namespace fo_ccz4;
    Conserved result{};
    double const alpha = gas.lapse;
    double const scale = alpha * gas.volume;
    auto const &v = gas.primitive.velocity;
    for (int k = 0; k < 3; ++k) {
        result[k] = -scale * gas.energy * g[A + k];
        result[tau] -= scale * gas.raised[k] * g[A + k];
        for (int i = 0; i < 3; ++i) {
            result[k] += gas.volume * gas.momentum[i] * g[B(k, i)];
        }
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            // S^ij / phi^2 with the symmetric multiplicity and alpha sqrt(gamma).
            double const stress = scale * (i == j ? 1 : 2) *
                (gas.raised[i] * v[j] / gas.phi2 + gas.primitive.pressure * gas.metric.inv[i][j]);
            double const gij = gas.metric.g[i][j];
            result[tau] += stress * (g[at(i, j)] + gij * g[K] / 3);
            for (int k = 0; k < 3; ++k) {
                result[k] += stress * (g[D(k, i, j)] - gij * g[P + k]);
            }
        }
    }
    return result;
}

// Dumbser et al., arXiv:1909.03455, Eq. (34). The vacuum K equation
// retains R, so its matter term is 4 pi alpha (S - 3 E).
void addMatter(fo_ccz4::State &rate, Point const &gas, fo_ccz4::Parameters const &p) {
    using namespace fo_ccz4;
    double const factor = 8 * pi * gas.lapse;
    auto const &v = gas.primitive.velocity;
    double kinetic = 0;
    for (int i = 0; i < 3; ++i) {
        kinetic += gas.momentum[i] * v[i];
    }
    double const trace = kinetic + 3 * gas.primitive.pressure;
    rate[K] += 0.5 * factor * (trace - 3 * gas.energy);
    rate[theta] -= factor * p.e * p.e * gas.energy;
    for (int i = 0; i < 3; ++i) {
        // Raise S_i with the conformal inverse in the GammaHat equation.
        double const connection = -2 * factor * gas.raised[i] / gas.phi2;
        rate[gammaHat + i] += connection;
        if (!p.frozenShift) {
            rate[driver + i] += connection;
        }
        // The isotropic pressure cancels in the trace-free projection.
        double lowered = 0;
        for (int j = 0; j < 3; ++j) {
            lowered += gas.metric.g[i][j] * v[j];
        }
        for (int j = i; j < 3; ++j) {
            rate[at(i, j)] -= factor *
                (lowered * gas.momentum[j] - gas.metric.g[i][j] * kinetic / 3);
        }
    }
}

fo_ccz4::Constraints constraints(fo_ccz4::State const &g, fo_ccz4::Gradient const &dg,
    Point const &gas) {
    auto residual = fo_ccz4::constraints(g, dg);
    residual.hamiltonian -= 16 * pi * gas.energy;
    for (int i = 0; i < 3; ++i) {
        residual.momentum[i] -= 8 * pi * gas.momentum[i];
    }
    return residual;
}

Coupled::Fluctuations Coupled::fluctuations(State const &l, State const &r, int axis,
    Parameters const &p) {
    Fluctuations result{};
    if (!p.fixedMetric) {
        auto const jump = fo_ccz4::fluctuations(l.geometry, r.geometry, axis, p.gravity);
        result.left.geometry = jump.left;
        result.right.geometry = jump.right;
    }
    Point const left(l.geometry, l.fluid, p.gamma), right(r.geometry, r.fluid, p.gamma);
    auto const fl = left.flux(l.geometry, l.fluid, axis);
    auto const fr = right.flux(r.geometry, r.fluid, axis);
    auto const a = left.eigenvalues(l.geometry, axis), b = right.eigenvalues(r.geometry, axis);
    auto const shared = hll(l.fluid, r.fluid, fl, fr, std::min(a.lower(), b.lower()),
        std::max(a.upper(), b.upper()));
    for (std::size_t i = 0; i < shared.size(); ++i) {
        result.left.fluid[i] = shared[i] - fl[i];
        result.right.fluid[i] = fr[i] - shared[i];
    }
    return result;
}

} // namespace valencia
