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
    std::span<double const> phi = {}, bool interpolate = false) {
    constexpr double limit = std::numeric_limits<double>::max();
    // In a gather the final force can fit even if dividing one corner by
    // h would overflow. Bound the divided stencil as well as its numerator.
    // The largest sum of absolute coefficients after division is 110/(60h).
    if (h < std::numeric_limits<double>::min() || h > limit / 64)
        return true;
    double const fraction = interpolate ? std::min(1. / 128, .5 * h) : 1. / 128;
    return std::abs(units) > fraction && std::any_of(phi.begin(), phi.end(),
        [fraction](double value) { return std::abs(value) > limit * fraction; });
}

// Widen before subtracting opposite samples and forming the denominator.
// A representable acceleration can require a difference larger than DBL_MAX.
inline std::array<long double, 3> wideForce(int dimensions, int layers, long double h,
    auto const &sample) {
    std::array<long double, 3> result{};
    for (int axis = 0; axis < dimensions; ++axis) {
        auto const delta = [&](int radius) {
            return static_cast<long double>(sample(axis, -radius)) - sample(axis, radius);
        };
        result[axis] = layers == 1 ? delta(1) / (2 * h) :
            layers == 2 ? (8 * delta(1) - delta(2)) / (12 * h) :
            (45 * delta(1) - 9 * delta(2) + delta(3)) / (60 * h);
    }
    return result;
}

inline std::array<double, 3> narrowAcceleration(std::array<long double, 3> const &g) {
    std::array<double, 3> result;
    for (int axis = 0; axis < 3; ++axis) {
        long double const force = g[axis];
        constexpr double infinity = std::numeric_limits<double>::infinity();
        result[axis] = std::abs(force) > std::numeric_limits<double>::max() ?
            (force < 0 ? -infinity : infinity) : static_cast<double>(force);
    }
    return result;
}

inline std::array<double, 3> wideAcceleration(int dimensions, int layers, long double h,
    auto const &sample) {
    return narrowAcceleration(wideForce(dimensions, layers, h, sample));
}

}    // namespace gravity::detail
