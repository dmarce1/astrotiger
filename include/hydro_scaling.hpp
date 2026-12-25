#pragma once

#include <algorithm>
#include <cmath>
#include <experimental/simd>
#include <limits>

namespace hydro_detail {

// The admissibility tests and pressure recovery are homogeneous. Change
// energy units by an exact power of two only in lanes where squaring the
// conserved fields could leave the normal floating-point range.
template <typename State>
inline auto withSafeScale(State const& u, auto const& evaluate) {
    using T = typename State::value_type;
    using Scalar = typename State::Scalar;
    using std::abs;
    using std::max;
    using std::experimental::any_of;
    using std::experimental::where;
    constexpr int halfRange = std::numeric_limits<Scalar>::max_exponent / 2;
    T const magnitude = max(abs(u.getDensity()), abs(u.getEnergy()));
    auto const small = magnitude > 0 && magnitude < std::ldexp(Scalar(1), 8 - halfRange);
    auto const large = magnitude >= std::ldexp(Scalar(1), halfRange - 4);
    if (!any_of(small || large)) {
        return evaluate(u, T(1));
    }

    T factor(1);
    where(small, factor) = std::ldexp(Scalar(1), halfRange);
    where(large, factor) = std::ldexp(Scalar(1), -halfRange - 4);
    State scaled;
    if constexpr (requires { State::kMHD; }) {
        // Magnetic energy is quadratic in B. The cleaning field does not
        // contribute to the material energy.
        using std::sqrt;
        T const magnetic = sqrt(factor);
        for (int d = 0; d < 3; ++d) {
            scaled[d] = u[d] * factor;
            scaled[5 + d] = u[5 + d] * magnetic;
        }
        scaled[3] = u[3] * factor;
        scaled[4] = u[4] * factor;
        scaled[State::kPsi] = u[State::kPsi];
    } else {
        for (int f = 0; f < State::fieldCount(); ++f) {
            scaled[f] = u[f] * factor;
        }
    }
    return evaluate(scaled, factor);
}

}    // namespace hydro_detail
