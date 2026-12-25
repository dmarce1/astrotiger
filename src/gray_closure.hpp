// Positive quadrature weights and small Gram solves for gray entropy closure.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>

#include "dg/dg_matrices.hpp"
#include "m3_closure.hpp"

namespace radiation::gray {

// A smaller time step cannot move a weakly scattered beam farther
// into the discrete angular grid.
struct UnresolvedAngularPressure : std::domain_error {
    using std::domain_error::domain_error;
};

FourthMoment fitM3(M3 const& u, bool interior, double roundoff);

#ifndef ASTROTIGER_M3_LATITUDES
#define ASTROTIGER_M3_LATITUDES 64
#endif
inline constexpr int n = ASTROTIGER_M3_LATITUDES;
static_assert(n >= 4 && n % 2 == 0);
using Rule = dg_detail::Rule<n, Quadrature::gaussLegendre>;
inline constexpr double kRoundoff = kMomentRoundoff<double>;

struct Pair {
    double even, odd, hEven, hOdd;
};

// The two masses are w/(a +/- b)^4. Factor their difference
// to retain tiny fluxes, then form the derivative weights
// 4 w/(a +/- b)^5 using the same reciprocal.
inline Pair massPair(double const a, double const b, double const weight) {
    double const inverse = 1 / ((a + b) * (a - b));
    double const factor = 2 * weight * sqr(sqr(inverse));
    double const sum = a * a + b * b, cross = 2 * a * b;
    double const even = factor * (sum * sum + cross * cross);
    double const odd = -2 * factor * sum * cross;
    return Pair{even, odd, 4 * inverse * (a * even - b * odd), 4 * inverse * (a * odd - b * even)};
}

inline auto const ring = [] {
    std::array<std::array<double, 2>, 2 * n> result;
    for (int j = 0; j < 2 * n; ++j) {
        double const phi = (j + 0.5) * std::numbers::pi / n;
        result[j] = {std::cos(phi), std::sin(phi)};
    }
    return result;
}();

// In-place Cholesky and triangular solves. An unresolved pivot near
// the edge of the discrete cone is a failed closure.
template <std::size_t D>
bool solve(std::array<std::array<double, D>, D>& h, std::array<double, D>& step) {
    for (std::size_t i = 0; i < D; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            for (std::size_t k = 0; k < j; ++k) {
                h[i][j] -= h[i][k] * h[j][k];
            }
            h[i][j] /= h[j][j];
            h[i][i] -= h[i][j] * h[i][j];
            step[i] -= h[i][j] * step[j];
        }
        if (!(h[i][i] > 0)) {
            return false;
        }
        h[i][i] = std::sqrt(h[i][i]);
        step[i] /= h[i][i];
    }
    for (std::size_t i = D; i-- > 0;) {
        for (std::size_t j = i + 1; j < D; ++j) {
            step[i] -= h[j][i] * step[j];
        }
        step[i] /= h[i][i];
    }
    return true;
}

}    // namespace radiation::gray
