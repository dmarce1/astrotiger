#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace radiation {

// Monotone thermal equation x + a x^4 = total. Newton starts at an upper bound.
inline double thermalRoot(double const total, double const a) {
    if (!(total > 0)) {
        throw std::domain_error("Nonpositive thermal energy in radiation exchange");
    }
    if (a == 0) {
        return total;
    }
    double x = std::min(total, std::sqrt(std::sqrt(total / a)));
    for (int i = 0; i < 32; ++i) {
        double const slope = a * x * x * x;
        double const step = (x * (1 + slope) - total) / (1 + 4 * slope);
        x -= step;
        if (std::abs(step) <= 2e-14 * x) {
            return x;
        }
    }
    throw std::runtime_error("Radiation thermal solve failed to converge");
}

}    // namespace radiation
