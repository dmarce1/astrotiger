#pragma once

namespace valencia::bsk24 {

struct Segment {
    double rho, ratio, epsilon, slope; // P/rho and d log(P/rho)/d log(rho)

    constexpr double hMinusOne() const {
        return epsilon + ratio;
    }
};

extern Segment const table[414];

} // namespace valencia::bsk24
