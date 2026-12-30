#pragma once

#include <algorithm>
#include <limits>
#include <stdexcept>

#include "mcfld/material.hpp"

namespace mcfld::opacity_transport {

using ExtinctionGradient = decltype(Extinction{} / Length{});

// Extinction along one straight ray segment: sigma(s) = start + gradient*s.
// The caller bounds the segment by its current cell and freezes material state.
struct RayExtinction {
    Extinction start{};
    ExtinctionGradient gradient{};

    double opticalDepth(Length distance) const {
        // The trapezoid integral is exact for the affine reconstruction.
        double const depth = (start + 0.5 * gradient * distance) * distance;
        return std::max(0.0, depth);
    }
};

inline RayExtinction alongRay(ExtinctionPolynomial const& polynomial, Vec3 const& normalizedOffset,
    Vec3 const& direction, Position const& width) {
    RayExtinction result{polynomial.at(normalizedOffset), {}};
    for (int axis = 0; axis < 3; ++axis) {
        result.gradient += polynomial.slope[axis] * direction[axis] / width[axis];
    }
    return result;
}

namespace detail {

// Return infinity when the requested optical depth lies beyond this segment.
// A collision exactly on a segment endpoint belongs to the face/census event.
inline Length distanceToOpticalDepth(
    RayExtinction const& ray, double opticalDepth, Length maximumDistance, bool sampled) {
#ifndef NDEBUG
    sampled = false;
#endif
    if ((!sampled && (!(opticalDepth >= 0.0) || !std::isfinite(opticalDepth))) ||
        !(maximumDistance >= Length{}) || !units::isfinite(maximumDistance)) {
        throw std::invalid_argument("invalid affine optical-depth flight request");
    }
    if (!(opticalDepth < ray.opticalDepth(maximumDistance))) {
        return make<Length>(std::numeric_limits<double>::infinity());
    }
    if (opticalDepth == 0.0) {
        return Length{};
    }
    // Normalize extinction before forming the discriminant, avoiding sigma^2
    // overflow for optically thick material while keeping dimensional lengths.
    Extinction const scale =
        std::max(abs(ray.start), abs(ray.start + ray.gradient * maximumDistance));
    if (!(scale > Extinction{}) || !units::isfinite(scale)) {
        throw std::runtime_error("invalid affine optical-depth inverse scale");
    }
    double const start = ray.start / scale;
    Length const scaledDepth = opticalDepth / scale;
    double const discriminant = start * start + 2.0 * (ray.gradient / scale) * scaledDepth;
    double const denominator = start + std::sqrt(std::max(0.0, discriminant));
    if (!(denominator > 0.0)) {
        throw std::runtime_error("nonpositive affine optical-depth inverse denominator");
    }
    // This root avoids subtracting two nearly equal extinction values and also
    // covers a constant coefficient without dividing by the gradient.
    return std::min(maximumDistance, 2.0 * scaledDepth / denominator);
}

}    // namespace detail

inline Length distanceToOpticalDepth(
    RayExtinction const& ray, double opticalDepth, Length maximumDistance) {
    return detail::distanceToOpticalDepth(ray, opticalDepth, maximumDistance, false);
}

}    // namespace mcfld::opacity_transport
