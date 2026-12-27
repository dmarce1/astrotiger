// Leading tree-level e+ e- <-> nS, nP, nD positronium + gamma, relativistic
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
        // Alternating coefficients near z=1 lose digits if the product
        // rounds before the addition. Keep the Horner order explicit.
        return std::fma(x, polynomial(x, tail...), double(c0));
    }
}

// Colpani Serri et al., arXiv:2510.26773 (7.7)-(7.8), divided by the
// overlap limit q v_M sigma_i / sigma_T = (1 or 3) alpha^4 / (n q)^3.
// Factor out beta^3 analytically before evaluating the threshold limit.
inline double continuumRatio(double q, double root, bool ortho, int orbital = 0) {
    double const z = 1 / (root * root);
    double const x = q * q * z;
    double const h = x < 1e-3 ? polynomial(x, 1. / 3, 1. / 5, 1. / 7, 1. / 9, 1. / 11) :
        (std::asinh(q) * root / q - 1) / x;
    // Each orbital derivative contributes one extra 1/beta² in the
    // squared amplitude. Normalize by the small-q spin sums, then convert
    // beta to q. P sums agree with arXiv:2607.26739, Eqs. (6.3)-(6.6).
    if (orbital == 1) {
        double const g = ortho ?
            polynomial(z, 218, -463, 618, -379, 105, 20, 7) / 3 +
                h * polynomial(z, 0, -12, 73, -243, 263, -57, -6) :
            polynomial(z, 18, -21, 15, -5, 7) +
                h * polynomial(z, 0, 16, -5, -29, 31, -7);
        return g / ((ortho ? 48 : 16) * z * z);
    }
    if (orbital == 2) {
        double const g = ortho ?
            polynomial(z, 48325, -113853, 145128, -79450, -17865, 35235) / 15 +
                h * polynomial(z, 10, 70, 76, 2586, -6834, 6732, -2304) :
            polynomial(z, 12400, -27336, 46336, -51280, 25160, 1200, -600, -40) / 15 +
                h * polynomial(z, 0, -32, 600, -1928, 3080, -2056, 400, 48);
        return g / ((ortho ? 1280. : 1280. / 3) * z * z * z);
    }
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

// Differentiate the entire massive radiative Bhabha amplitude including
// its spin projector. Sum the gradient norm for P and the symmetric
// trace-free Hessian norm for D (hep-ph/9701249, Eqs. 10-11).
// See docs/positronium.md for conventions and independent checks.
struct OrbitalDensity {
    double x, z;
    int power;
    std::array<double, 10> coeff{};

    OrbitalDensity(double q, double root, bool ortho, int orbital)
      : x((q / root) * (q / root))
      , z(1 / (root * root))
      , power(3 + 2 * orbital) {
        double const x2 = x * x, x3 = x2 * x, x4 = x2 * x2;
        double const x5 = x4 * x, x6 = x3 * x3, x7 = x6 * x;
        double const x8 = x4 * x4, x9 = x8 * x, x10 = x5 * x5, x14 = x7 * x7;
        if (orbital == 1 && !ortho) {
            coeff[0] = polynomial(x, 8, 8, -6, 6, 2);
            coeff[1] = x * polynomial(x, 32, 48, -51, 29, 14);
            coeff[2] = x * polynomial(x, -32, -32, 220, -132, 44, 40);
            coeff[3] = x2 * polynomial(x, 64, -256, 336, -138, 6, 60);
            coeff[4] = x3 * polynomial(x, 96, -200, 160, -42, -46, 50);
            coeff[5] = z * x7 * polynomial(x, 21, -22);
            coeff[6] = z * z * x7 * -4;
        } else if (orbital == 1) {
            coeff[0] = polynomial(x, 24, -32, 108, -52, 93.5, -29, 5.5);
            coeff[1] = x * polynomial(x, 152, -100, 197, -167, 468.25, -154.75, 26.75, 1.75);
            coeff[2] = x * polynomial(x, -96, -96, 680, -550, -117, 954, -330.5, 45, 10.5);
            coeff[3] = x2 * polynomial(x, 192, -1104, 2048, -1746, 115, 998.75, -346.25, 16.25, 26.25);
            coeff[4] = x3 * polynomial(x, 288, -1048, 1816, -1588, 158, 547.5, -160, -42.5, 35);
            coeff[5] = z * x5 * polynomial(x, -168, 348, -127, -100, 29.75, 34.5, -26.25);
            coeff[6] = z * x8 * polynomial(x, 6, -1, -11, 10.5);
            coeff[7] = z * x10 * polynomial(x, 1, -1.75);
        } else if (!ortho) {
            coeff[0] = polynomial(x, 192, 576, 432, 64, 64, 164, 56, 4);
            coeff[1] = polynomial(x, 32, 352, 2472, 816, 2304, 392, 1070, 566, 26, 2);
            coeff[2] = x * polynomial(x, -704, -3072, 8848, -4040, 10016, 808, 2288, 2400, 64, 16);
            coeff[3] = x2 * polynomial(x, 2400, -10848, 15288, -15104, 17856, 1416, 440, 5656, 56, 56);
            coeff[4] = x3 * polynomial(x, 3968, -6208, 9120, -18648, 14432, 4200, -6152, 8176, -56, 112);
            coeff[5] = x4 * polynomial(x, -1824, 6304, -872, -8720, 2432, 8664, -11516, 7476, -196, 140);
            coeff[6] = x5 * polynomial(x, -2240, 3968, -1392, 328, -4384, 9272, -9680, 4256, -224, 112);
            coeff[7] = z * x6 * polynomial(x, 416, -512, -248, 1000, -2136, 2752, -1320, 80, -56);
            coeff[8] = z * x10 * polynomial(x, 168, -336, 176, -12, 16);
            coeff[9] = z * x14 * -2;
        } else {
            coeff[0] = polynomial(x, 576, 1728, 2272, 1328, 2312, 368.5, 22.5);
            coeff[1] = polynomial(x, 96, 1056, 6796, 2668, 10696, 14276, 2463, 180);
            coeff[2] = x * polynomial(x, -2112, -9216, 25768, -25848, 29334, 37472, 6923, 630);
            coeff[3] = x2 * polynomial(x, 7200, -32544, 51892, -79124, 32092, 54508, 10451, 1260);
            coeff[4] = x3 * polynomial(x, 11904, -18624, 42592, -83688, 1850, 48280, 8820, 1575);
            coeff[5] = x4 * polynomial(x, -5472, 18912, 8308, -26620, -26832, 27292, 3661, 1260);
            coeff[6] = x5 * polynomial(x, -6720, 11904, -3896, 11160, -23254, 10256, 133, 630);
            coeff[7] = x6 * polynomial(x, 1248, -2784, -948, 7460, -7316, 2612, -447, 180);
            coeff[8] = x9 * polynomial(x, -144, 344, -274, 94, -22.5);
        }
    }

    // D dG/dmu with D = 1 - beta² mu². Evaluate the homogeneous
    // polynomial in t/D and z/D (both <=1) to avoid a singular D^(-8).
    double operator()(double t) const {
        double const d = z + x * t;
        double const u = t / d, v = z / d;
        double value = std::fma(t, std::fma(t, coeff[power + 2], coeff[power + 1]), coeff[power]);
        double vp = v;
        for (int j = power - 1; j >= 0; --j) {
            value = std::fma(u, value, vp * coeff[j]);
            vp *= v;
        }
        return value;
    }
};

// Integrate the even distribution on the forward hemisphere. Transform
// y=atanh(beta mu) to follow the collinear cones, then normalize to unity.
// The callback receives cos(theta), sin(theta), and probability.
inline void normalizedAngles(double q, double root, auto const& density, auto const& add) {
    struct Node {
        double mu, sine, weight;
    };
    std::array<Node, 12> nodes;
    double const limit = std::asinh(q);
    double norm = 0;
    int i = 0;
    kn::integrate<12>(0., 1., [&](double u, double w) {
        double const y = limit * u;
        double const h = std::tanh(y);
        double const mu = q > 0 ? std::min(1., h * root / q) : u;
        double const t = q > 1.e4 ?
            (std::sinh(limit - y) / q) * (std::sinh(limit + y) / q) / std::pow(std::cosh(y), 2) :
            (1 - mu) * (1 + mu);
        double const weight = w * density(t, i);
        nodes[i++] = {mu, std::sqrt(t), weight};
        norm += weight;
    });
    for (auto const& node : nodes) {
        add(node.mu, node.sine, node.weight / norm);
    }
}

}    // namespace radiation::angular::pairs::ps::detail
