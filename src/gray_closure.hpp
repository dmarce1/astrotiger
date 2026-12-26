// Positive quadrature weights and small Gram solves for gray entropy closure.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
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
