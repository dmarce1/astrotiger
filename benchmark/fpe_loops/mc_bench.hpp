#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>

#include "mcfld/moving_interface.hpp"
#include "mcfld/opacity_transport.hpp"

// One sampled CPU flight plus one Cartesian interface per iteration.
// Vary axis, side, material, velocity and segment length on both builds.
inline auto mcBench(int n) -> double {
    using namespace mcfld;
    auto const c = units::make<Velocity>(1.);
    std::uint64_t state = 0x4a861add1b23d171ULL;
    double sum = 0.;
    for (int i = 0; i < n; ++i) {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        double const sample = (static_cast<double>(state >> 12) + .5) * 0x1.0p-52;
        double const depth = -std::log(sample);
        double const x = static_cast<double>((state >> 4) & 255) * 0x1p-8;
        auto const width = units::make<Length>(.5 + x);
        auto const sigma = units::make<Extinction>(1. + x);
        opacity_transport::RayExtinction const ray{sigma, .125 * sigma / width};
#ifdef FPE_BEFORE
        auto const flight = opacity_transport::distanceToOpticalDepth(ray, depth, width);
#else
        auto const flight =
            opacity_transport::detail::distanceToOpticalDepth(ray, depth, width, true);
#endif
        int const axis = static_cast<int>((state >> 20) % 3);
        int const side = (state & 8) ? -1 : 1;
        VelocityVector const v{(.01 + .04 * x) * c, -.02 * c, .03 * c};
        auto const face = moving_interface::coefficients(v, c, sigma, width, axis, side);
        sum += std::min(width, flight).value() + face.acceptance + face.leakage.value();
    }
    return sum;
}
