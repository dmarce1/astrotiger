// Match the finite-mass, spin-projected hard amplitude to the resolved
// Coulomb continuum without counting the Born overlap twice.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <mutex>
#include <stdexcept>

#include "ps_continuum.hpp"
#include "ps_projection.hpp"

namespace radiation::angular::pairs::ps::projection {

// Leading small-q projection of the SAME propagators with p/q held
// fixed. J_l = <P_l(cos theta)/(1-2u cos theta+u²)>/u^l, s=u²<0.
// Factor out the zero-binding result before forming the quotient.
struct Overlap {
    double scalar, p1, p2, d1, d2;

    explicit Overlap(double s) {
        std::array<double, 4> j{1., 2./3, 8./15, 16./35};
        for (int l = 0; l < 4; ++l) {
            double term = j[l];
            for (int k = 0; k < 10; ++k) {
                term *= s * (2*k + 1) * (k + l + 1) / ((k + 1) * (2*k + 2*l + 3));
                j[l] += term;
            }
        }
        double const h = 1 / (1 - s);
        scalar = (j[0] - s*j[1]) * h;
        p1 = 3 * (j[1] - s*j[2]) * h;
        p2 = (j[0] - s*j[2]) * h;
        d1 = 15 * (j[2] - s*j[3]) * h;
        d2 = 3 * (j[1] - s*j[3]) * h;
    }

    // Ratio of finite to zero-relative-momentum Born intensities.
    double operator()(int l, double t) const {
        if (l == 0) {
            return scalar * scalar;
        }
        if (l == 1) {
            return p2*p2 + .5 * p1 * (p1 - 2*p2) * t;
        }
        return (6*d2*d2 + (d1*d1 - 4*d1*d2 + d2*d2)*t) / (4*(6 + t));
    }
};

// Use the identical rapidity nodes for rates, capture and inverse angles.
// Tabulate only a small relative correction to the analytic hard result,
// preserving the latter's exact integral at zero binding.
struct Correction {
    double total = 1.;
    std::array<double, 12> angular{};
};

using Row = std::array<std::array<Correction, 2>, 3>;

inline Row calculate(double q, int n, double defect) {
    Row row{};
    double const kappa2 = defect * (1 - defect/4);
    double const root = std::sqrt(1 + q*q), e = 1 - defect/2;
    Overlap const overlap(-kappa2 / (q*q));
    Densities leading{}, projected{};
    int node = 0;
    kn::integrate<12>(0., 1., [&](double u, double weight) {
        double const mu = std::min(1., std::tanh(std::asinh(q)*u) * root/q);
        double const t = (1-mu)*(1+mu);
        Reaction const reaction(q, mu, kappa2);
        auto const sum = reaction.project(n - 1);
        for (int l = 0; l < n; ++l) {
            double const soft = overlap(l, t);
            for (int s = 0; s < 2; ++s) {
                double const jac = reaction.a * reaction.b;
                double const old = l == 0 ? jac * detail::AngularDensity(q, root, s)(t) :
                    detail::OrbitalDensity(q, root, s, l)(t);
                double const value = jac * sum[l][s] / (e * soft);
                if (!(old > 0 && value > 0 && std::isfinite(value))) {
                    throw std::domain_error("Nonpositive positronium projection");
                }
                row[l][s].angular[node] = value / old;
                leading[l][s] += weight * old;
                projected[l][s] += weight * value;
            }
        }
        ++node;
    });
    for (int l = 0; l < n; ++l) {
        for (int s = 0; s < 2; ++s) {
            row[l][s].total = projected[l][s] / leading[l][s];
        }
    }
    return row;
}

// The on-shell hard expansion ceases to be uniform for q ~ kappa.
// Blend the finite-mass correction on [1/(32n),1/(16n)], where the
// overlap series and the angular quadrature both converge. Keep the
// Coulomb result below this interval. At high energy hold only the
// correction fixed, leaving the analytic energy and collinear laws live.
struct Interpolation {
    Correction const* left = nullptr;
    Correction const* right = nullptr;
    double fraction{}, weight{};

    Interpolation(double q, int n, int l, bool triplet, double defect) {
        double const scaled = q * (32*n);
        if (scaled <= 1) {
            return;
        }
        constexpr int resolution = 6;
        constexpr int last = 15 * resolution;
        double const position = std::min(double(last), resolution * std::log2(scaled));
        int const i = std::min(last - 1, int(position));
        struct Entry {
            std::once_flag flag;
            Row row;
        };
        static Entry table[3][last + 1];
        auto const at = [&](int j) {
            auto& entry = table[n-1][j];
            std::call_once(entry.flag, [&] {
                entry.row = calculate(std::exp2(double(j) / resolution) / (32*n), n, defect);
            });
            return &entry.row[l][triplet];
        };
        left = at(i);
        right = at(i + 1);
        fraction = position - i;
        double const x = std::min(1., scaled - 1);
        weight = x*x*(3 - 2*x);
    }

    double total() const {
        return left ? std::lerp(1., std::lerp(left->total, right->total, fraction), weight) : 1.;
    }

    double angular(int node) const {
        return left ? std::lerp(1., std::lerp(left->angular[node], right->angular[node], fraction),
            weight) : 1.;
    }
};

}    // namespace radiation::angular::pairs::ps::projection
