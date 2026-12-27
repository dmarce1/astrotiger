#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <span>

namespace gravity::detail {

// Bound the sixth-order numerator by 2*(45+9+1)*max|phi|. If the
// restoration factor is small, even DBL_MAX before scaling is safe.
// Include ghosts in the check, without a reduction between localities.
inline bool needsWideGradient(double h, long double units = 0,
    std::span<double const> phi = {}) {
    constexpr double limit = std::numeric_limits<double>::max();
    return h < std::numeric_limits<double>::min() || h > limit / 64 ||
        (std::abs(units) > 1.L / 128 && std::any_of(phi.begin(), phi.end(),
            [](double value) { return std::abs(value) > limit / 128; }));
}

// Widen before subtracting opposite samples and forming the denominator.
// A representable acceleration can require a difference larger than DBL_MAX.
inline std::array<double, 3> wideAcceleration(int dimensions, int layers, long double h,
    auto const &sample) {
    std::array<double, 3> result{};
    for (int axis = 0; axis < dimensions; ++axis) {
        auto const delta = [&](int radius) {
            return static_cast<long double>(sample(axis, -radius)) - sample(axis, radius);
        };
        long double const force = layers == 1 ? delta(1) / (2 * h) :
            layers == 2 ? (8 * delta(1) - delta(2)) / (12 * h) :
            (45 * delta(1) - 9 * delta(2) + delta(3)) / (60 * h);
        constexpr double infinity = std::numeric_limits<double>::infinity();
        result[axis] = std::abs(force) > std::numeric_limits<double>::max() ?
            (force < 0 ? -infinity : infinity) : static_cast<double>(force);
    }
    return result;
}

}    // namespace gravity::detail
