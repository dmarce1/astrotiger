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
    T const energy = abs(u.getEnergy());
    T const magnitude = max(abs(u.getDensity()), energy);
    Scalar const threshold = std::ldexp(Scalar(1), 8 - halfRange);
    auto small = magnitude > 0 && magnitude < threshold;
    if constexpr (!requires { State::kMHD; }) {
        // SRHD stores energy without rest mass. In cold gas the product
        // tau * (2D + tau) can underflow even when D squared is normal.
        // Keep the same headroom for D as for the momentum components.
        small = energy < threshold && magnitude < Scalar(0.0625);
    }
    auto const large = magnitude >= std::ldexp(Scalar(1), halfRange - 4);
    if (!any_of(small || large)) {
        return evaluate(u, T(1));
    }

    T factor(1);
    if (any_of(small)) {
        // A limiter control can have tiny density and energy but O(1)
        // momentum. Don't overflow its norm while testing the cone.
        constexpr int momenta = requires { State::kMHD; } ? 3 : State::fieldCount() - 2;
        for (int d = 0; d < momenta; ++d) {
            small = small && abs(u.getMomentum(d)) < Scalar(0.0625);
            if constexpr (requires { State::kMHD; }) {
                small = small && abs(u.getMagnetic(d)) < Scalar(1);
            }
        }
        where(small, factor) = std::ldexp(Scalar(1), halfRange);
    }
    if (any_of(large)) {
        // Shift only as far as necessary to avoid erasing a much smaller
        // density. Even exponents keep the magnetic scale exact too.
        using std::ilogb;
        using std::ldexp;
        T high(1);
        where(large, high) = magnitude;
        auto const shift = halfRange - 5 - ilogb(high);
        where(large, factor) = ldexp(T(1), shift - (shift & 1));
    }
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
        scaled[State::kPsi] = T(0);    // Limiter trials omit the cleaning field.
    } else {
        for (int f = 0; f < State::fieldCount(); ++f) {
            scaled[f] = u[f] * factor;
        }
    }
    return evaluate(scaled, factor);
}

}    // namespace hydro_detail
