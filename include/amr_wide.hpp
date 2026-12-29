// Ordered split gathers keep a scaled significand and exponent on the
// existing double-valued HPX packet, as in the distributed Poisson mean.
#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace amr::distributed {

inline constexpr std::size_t wideWords = 1 +
    (std::numeric_limits<long double>::digits + std::numeric_limits<double>::digits - 1) /
        std::numeric_limits<double>::digits;

inline void appendWide(std::vector<double> &out, long double value) {
    int exponent;
    long double fraction = std::frexp(value, &exponent);
    for (std::size_t i = 1; i < wideWords; ++i) {
        double const part = double(fraction);
        out.push_back(part);
        fraction -= part;
    }
    out.push_back(exponent);
}

inline long double takeWide(std::span<double const> &in) {
    if (in.size() < wideWords)
        throw std::runtime_error("Truncated wide gather contribution");
    long double fraction = in.front();
    for (std::size_t i = 1; i + 1 < wideWords; ++i)
        fraction += in[i];
    long double const value = std::ldexp(fraction, int(in[wideWords - 1]));
    in = in.subspan(wideWords);
    return value;
}

}    // namespace amr::distributed
