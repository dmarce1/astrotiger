#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace radiation {

// Monotone thermal equation x + a x^4 = total. Newton starts at an upper bound.
inline double thermalRoot(auto const total, auto const a) {
    if (!(total > 0)) {
        throw std::domain_error("Nonpositive thermal energy in radiation exchange");
    }
    if (a == 0) {
        return total;
    }
    auto const solve = []<typename T>(T energy, T coefficient) {
        T x = std::min(energy, std::sqrt(std::sqrt(energy / coefficient)));
        for (int i = 0; i < 32; ++i) {
            T const slope = coefficient * x * x * x;
            T const step = (x * (1 + slope) - energy) / (1 + 4 * slope);
            x -= step;
            if (std::abs(step) <= 2e-14 * x) {
                return static_cast<double>(x);
            }
        }
        throw std::runtime_error("Radiation thermal solve failed to converge");
    };
    // A finite solution does not imply that the initial bound's ratio
    // fits in double. Keep ordinary material states on the double path.
    if (total < 0x1p-500 || total > 0x1p500 || a < 0x1p-500 || a > 0x1p500) {
        return solve(static_cast<long double>(total), static_cast<long double>(a));
    }
    return solve(static_cast<double>(total), static_cast<double>(a));
}

}    // namespace radiation
