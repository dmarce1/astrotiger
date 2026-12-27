// Leading tree-level e+ e- <-> nS positronium + gamma, relativistic
// continuum and leading order in the internal bound-state velocity.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "klein_nishina.hpp"

namespace radiation::angular::pairs::ps::detail {

inline double polynomial(double x, auto c0, auto... tail) {
    if constexpr (sizeof...(tail) == 0) {
        return c0;
    } else {
        return c0 + x * polynomial(x, tail...);
    }
}

// Colpani Serri et al., arXiv:2510.26773 (7.7)-(7.8), divided by the
// overlap limit q v_M sigma_i / sigma_T = (1 or 3) alpha^4 / (n q)^3.
// Factor out beta^3 analytically before evaluating the threshold limit.
inline double continuumRatio(double q, double root, bool ortho) {
    double const z = 1 / (root * root);
    double const x = q * q * z;
    double const h = x < 1e-3 ? polynomial(x, 1. / 3, 1. / 5, 1. / 7, 1. / 9, 1. / 11) :
        (std::asinh(q) * root / q - 1) / x;
    if (ortho) {
        double const f = polynomial(x, 14, -68, 108, -43) +
            2 * polynomial(z, 1, 17, -48, 54, -21) * h;
        return f / (16 * z);
    }
    double const f = polynomial(x, 7, -13, 10.5, 3, -5, .5) -
        6 * z * polynomial(z, 1, -2.75, 1, .75, -.5) * h;
    return f / (8 * z);
}

// Resolve the same spin-projected diagrams before polar integration
// (cross Martynenko & Saleev, hep-ph/9811511, Fig. 1). In the atom rest
// frame p_perp²=q² sin²(theta), with theta the COM angle between the
// lepton and the photon. Factor the spin traces in t=sin²(theta) and
// D=1-beta² cos²(theta) so both the soft and collinear limits are regular
// for finite q. The integral over -1..1 gives f_para or f_ortho.
struct AngularDensity {
    double x, z, a, b, c, e, f, g;

    AngularDensity(double q, double root, bool ortho)
      : x((q / root) * (q / root))
      , z(1 / (root * root)) {
        double const x2 = x * x;
        if (ortho) {
            a = .5 * x2 * (8 - 3 * x + x2);
            b = polynomial(x, 12, -16, 12, 20, -7, 2);
            c = polynomial(x, -24, 24, -2, 32, -12, 3);
            e = polynomial(x, 12, -8, -16, 20, -9, 2);
            f = -.5 * x2 * (2 - x) * (2 - x);
            g = 0;
        } else {
            a = .5 * x2 * x * (3 - x) * (3 - x);
            b = polynomial(x, 4, 4, -3, -10, 15.75, -8.25, 1.25, .25);
            c = polynomial(x, -8, 8, 10, -19, 16, -6, 0, 1);
            e = z * polynomial(x, 4, -8, 5, -3, -.5, 1, -1.5);
            f = z * x2 * x * (1 - .5 * x + x2);
            g = -.25 * z * x2 * x2;
        }
    }

    double operator()(double t) const {
        double const v = x * t;
        double const d2 = (z + v) * (z + v);
        return (z * z * z * a + t * (z * z * b + v * (z * c + v * (e + v * (f + v * g))))) /
            (d2 * d2);
    }
};

// Integrate the even distribution on the forward hemisphere. Transform
// y=atanh(beta mu) to follow the collinear cones, then normalize to unity.
// The callback receives cos(theta), sin(theta), and probability.
inline void continuumAngles(double q, double root, bool ortho, auto const& add) {
    struct Node {
        double mu, sine, weight;
    };
    std::array<Node, 12> nodes;
    AngularDensity const density(q, root, ortho);
    double const limit = std::asinh(q);
    double norm = 0;
    int i = 0;
    kn::integrate<12>(0., 1., [&](double u, double w) {
        double const y = limit * u;
        double const h = std::tanh(y);
        double const mu = q > 0 ? std::min(1., h * root / q) : u;
        double const t = (1 - mu) * (1 + mu);
        double const weight = w * (density.z + density.x * t) * density(t);
        nodes[i++] = {mu, std::sqrt(t), weight};
        norm += weight;
    });
    for (auto const& node : nodes) {
        add(node.mu, node.sine, node.weight / norm);
    }
}

}    // namespace radiation::angular::pairs::ps::detail
