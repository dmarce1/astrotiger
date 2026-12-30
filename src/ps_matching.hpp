// Match two descriptions of the same transition at the differential
// rate level. The inverse uses exactly the same angular mixture.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <mutex>
#include <stdexcept>

#include "ps_continuum.hpp"
#include "ps_projection.hpp"
#include "ps_radial.hpp"

namespace radiation::angular::pairs::ps::projection {

struct Correction {
    double total = 1.;
    std::array<double, 12> angular{};
};

// One orbit at a time. Different l at fixed n now have different poles.
// Evaluate both spin channels with the same propagators.
using Row = std::array<Correction, 2>;

inline Row calculate(double q, Level level) {
    Row row{};
    auto const& bound = radial::bound(level);
    int const l = bound.l;
    double const kappa2 = bound.k * bound.k, root = std::sqrt(1 + q*q);
    double const phase = (1 + kappa2 / (q*q)) * (2 / bound.mass);
    std::array<double, 2> leading{}, projected{};
    int node = 0;
    double const limit = std::asinh(q);
    kn::integrate<12>(0., 1., [&](double u, double weight) {
        double const mu = std::min(1., std::tanh(limit*u) * root/q);
        double const t = (1-mu)*(1+mu);
        Reaction const reaction(q, mu, kappa2);
        auto const sum = reaction.project(l);
        double const jac = reaction.a * reaction.b;
        for (int s = 0; s < 2; ++s) {
            double const old = l == 0 ? jac * detail::AngularDensity(q, root, s)(t) :
                detail::OrbitalDensity(q, root, s, l)(t);
            double const value = jac * sum[l][s] * phase;
            if (
#ifndef NDEBUG
                !std::isfinite(value) ||
#endif
                !(old > 0 && value > 0)) {
                throw std::domain_error("Nonpositive positronium projection");
            }
            row[s].angular[node] = value / old;
            leading[s] += weight * old;
            projected[s] += weight * value;
        }
        ++node;
    });
    for (int s = 0; s < 2; ++s) {
        row[s].total = projected[s] / leading[s];
    }
    return row;
}

// Only the small finite-mass correction is tabulated. Below q=1/32
// all supported levels use the radial continuum exclusively.
struct Interpolation {
    Correction const* left = nullptr;
    Correction const* right = nullptr;
    double fraction{};

    Interpolation() = default;
    Interpolation(double q, Channel state) {
        constexpr int resolution = 6;
        constexpr int last = 15 * resolution;
        double const position = std::clamp(resolution * std::log2(32*q), 0., double(last));
        int const i = std::min(last - 1, int(position));
        struct Entry {
            std::once_flag flag;
            Row row;
        };
        static Entry table[6][last + 1];
        auto const at = [&](int j) {
            auto& entry = table[static_cast<int>(state.level)][j];
            std::call_once(entry.flag, [&] {
                entry.row = calculate(std::exp2(double(j) / resolution) / 32, state.level);
            });
            return &entry.row[state.ortho];
        };
        left = at(i);
        right = at(i + 1);
        fraction = position - i;
    }

    double total() const {
        return std::lerp(left->total, right->total, fraction);
    }

    double angular(int node) const {
        return std::lerp(left->angular[node], right->angular[node], fraction);
    }
};

// Match the coefficient of r^(lambda+1) in u at the electron mass
// scale. Evaluating R(0) or a derivative there is singular. Divide by
// the ordinary hydrogenic coefficient already in the hard cross section.
inline double contact(Level level) {
    auto const& b = radial::bound(level);
    double const n = principal(level), k0 = alpha / (2*n);
    double const g = std::tgamma(n + b.l + 1) / std::tgamma(n - b.l);
    double const ref = std::sqrt(k0 * g / n) * std::pow(2*k0, b.l+1) / std::tgamma(2*b.l+2);
    double const ratio = b.norm * b.residue * b.laguerre[0] * std::pow(2*b.k, b.lambda+1) / ref;
    return ratio * ratio;
}

inline double contactFactor(Level level) {
    static std::array const contacts{contact(Level::ground), contact(Level::twoS),
        contact(Level::twoP), contact(Level::threeS), contact(Level::threeP), contact(Level::threeD)};
    return contacts[static_cast<int>(level)];
}

inline double hardRate(Channel state, double q, double root) {
    int const n = principal(state.level), l = multiplicity(state.level) / 2;
    double const v = alpha / (n*q);
    double const d = .25 * v*v;
    double const orbital = l == 0 ? 1. : l == 1 ? (n*n-1)*d : (80./9)*d*d;
    // Leading Coulomb correction in the shared region. Use the same
    // invariant Sommerfeld parameter as in the incoming radial wave.
    // Drukarev & Mikhailov, arXiv:1802.05422, Eqs. (13)-(14).
    double const y = 2*radial::pi*alpha * ((root - .5/root) / q);
    double const stobbe = y / std::expm1(y);
    return 4*alpha*v*v*v * orbital * contactFactor(state.level) * stobbe *
        detail::continuumRatio(q, root, state.ortho, l);
}

// E1 is valid for photon wavelengths long compared with the bound
// radius. In the common region k~kappa and q>>kappa both calculations
// contain the leading Born term. Partition it only once. C2 endpoints
// keep the threshold and its slopes independent of the hard table.
inline double hardFraction(double q, double root, double kappa) {
    double const x = (q*q + kappa*kappa) / (root*kappa);
    double const t = std::clamp((x-1)/3, 0., 1.);
    return std::clamp(t*t*t * std::fma(t, 6*t-15, 10.), 0., 1.);
}

struct Match {
    double soft{}, hard{}, beta{};
    Interpolation correction;

    Match(Channel state, double q, double root) {
        double const f = hardFraction(q, root, spectrum(state.level).kappa);
        if (f < 1) {
            auto const e1 = radial::dipole(state.level, q, root);
            soft = (1-f)*e1.rate;
            beta = e1.beta;
        }
        if (f > 0) {
            correction = Interpolation(q, state);
            hard = f * hardRate(state, q, root) * correction.total();
        }
    }

    double total() const {
        return soft + hard;
    }
};

// Thermal boosts and both directions of the same reaction repeatedly
// request the same q. Keep a single immutable-by-value sample per worker.
inline Match match(Channel state, double q, double root) {
    struct Sample {
        Channel state;
        double q, root;
        Match value;
    };
    thread_local Sample last{state, q, root, Match(state, q, root)};
    if (last.q != q || last.root != root ||
            last.state.level != state.level || last.state.ortho != state.ortho) {
        last = {state, q, root, Match(state, q, root)};
    }
    return last.value;
}

}    // namespace radiation::angular::pairs::ps::projection
