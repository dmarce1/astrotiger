// Shared gray and groupwise angular collision integrals.
#pragma once

#include <array>
#include <cmath>

#include "m3_closure.hpp"
#include "util.hpp"

namespace radiation::moment_detail {

using Vector = std::array<double, 3>;

inline double dot(Vector const& x, Vector const& y) {
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}

// In specific units the fourth power can vanish or overflow while
// the blackbody energy is representable. Apply its weight first.
inline double weightedFourth(double a, double x) {
    return a * x * x * x * x;
}

Vector contract(auto const& u, Vector const& b) {
    return {u[4] * b[0] + u[5] * b[1] + u[6] * b[2], u[5] * b[0] + u[7] * b[1] + u[8] * b[2],
        u[6] * b[0] + u[8] * b[1] + (u[0] - u[4] - u[7]) * b[2]};
}

inline auto closeForExchange(M2 const& u, bool const slab) {
    struct Closure {
        ThirdMoment q;
    };
    return Closure{slab ? closeM2Slab(u) : closeM2(u)};
}

inline auto closeForExchange(M3 const& u, bool const slab) {
    struct Closure {
        ThirdMoment q;
        FourthMoment r;
    };
    return Closure{thirdMoment(u), slab ? closeM3Slab(u) : closeM3(u)};
}

// Moments of 1/[gamma^4 (1 - n.beta)^3]. Polar integration gives
// <nn> = I/3 + a STF(beta beta) and <mu^3> = |beta| (2a - 1).
// With <n_i n_j n_j> = beta_i, the cubic coefficient is (5a - 4)/beta².
struct Anisotropy {
    double quadratic, cubic;
};

inline Anisotropy emissionAnisotropy(double const b2) {
    if (b2 < 0.01) {
        double const delta =
            4.0 / 35 + b2 * (4.0 / 105 + b2 * (4.0 / 231 + b2 * (4.0 / 429 + b2 * (4.0 / 715))));
        return {4.0 / 5 + b2 * delta, 5 * delta};
    }
    double const b = std::sqrt(b2);
    double const parallel = 2 + (sqr(1 - b2) * std::atanh(b) / b - 1) / b2;
    double const a = (3 * parallel - 1) / (2 * b2);
    return {a, (5 * a - 4) / b2};
}

// Both the stage solve and continuous rate need the emission tensor
// and the next higher angular moment contracted with beta.
void angularTerms(auto const& closure, Vector const& b, double const b2, auto const& apply) {
    auto const [a, cubic] = emissionAnisotropy(b2);
    auto const& q = closure.q;
    int f = 4;
    for (int i = 0; i < 2; ++i) {
        for (int j = i; j < 3; ++j, ++f) {
            double const diag = i == j ? 1.0 / 3 : 0;
            double const r = diag + a * (b[i] * b[j] - b2 * diag);
            double const qb = q(i, j, 0) * b[0] + q(i, j, 1) * b[1] + q(i, j, 2) * b[2];
            apply(f, r, qb);
        }
    }
    if constexpr (requires { closure.r; }) {
        auto const& r = closure.r;
        // Retain xxx, xxy, xxz, xyy, xyz, yyy, yyz. The three
        // components with two z indices follow from the H equations.
        for (int i = 0; i < 2; ++i) {
            for (int j = i; j < 2; ++j) {
                for (int k = j; k < 3; ++k, ++f) {
                    double const trace =
                        (i == j ? b[k] : 0) + (i == k ? b[j] : 0) + (j == k ? b[i] : 0);
                    double const t = (1 - a) * trace + cubic * b[i] * b[j] * b[k];
                    double const rb =
                        r(i, j, k, 0) * b[0] + r(i, j, k, 1) * b[1] + r(i, j, k, 2) * b[2];
                    apply(f, t, rb);
                }
            }
        }
    }
}

}    // namespace radiation::moment_detail
