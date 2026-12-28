// Shared unit-cube initial data for the serial and owner-resident source problem.
#pragma once

#include <bit>
#include <cmath>

#include "amr_radiation.hpp"

namespace amr::coupling {

// A density enhancement and a displaced radiation pulse. Their gradients
// tag different parts of the unit cube even with the same level limits.
inline double bump(double x, double y, double z) {
    return std::exp(-80 * (x * x + y * y + z * z));
}

inline RadiationState<double> pulse(PointD<3> x, int width) {
    // On a power-of-two grid both the spacing and half-cell offsets
    // are exact. Other widths retain the original division and rounding.
    bool const dyadic = std::has_single_bit(unsigned(width));
    double const h = 1. / width;
    auto const displacement = [=](int i, double center) {
        return dyadic ? std::fma(double(i), h, .5 * h - center) : (i + .5) / width - center;
    };
    double const e = 1.e-4 *
        (1 + bump(displacement(x[0], .75), displacement(x[1], .5), displacement(x[2], .5)));
    return RadiationState<double>({0.2 * e, 0., 0., e});
}

}    // namespace amr::coupling
