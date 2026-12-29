#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <span>

namespace gravity::detail {

// Rounding in the running sum can put a finite sample mean just outside
// the range of the samples. Do not convert a nonfinite sum into valid data.
inline double boundedMean(long double mean) {
    constexpr long double limit = std::numeric_limits<double>::max();
    return std::isfinite(mean) ? double(std::clamp(mean, -limit, limit)) :
                                 std::numeric_limits<double>::quiet_NaN();
}

struct Centering {
    double offset = 0.;
    double correction = 0.;
    double factor = 1.;

    double background() const {
        if (factor == 1.)
            return offset + correction;
        return boundedMean((static_cast<long double>(offset) + correction) / factor);
    }
};

// At DBL_MAX the half-ulp for round-to-nearest is 2^970. Check both
// globally agreed offsets before subtracting. Only on the extreme path
// reserve three exponent bits for the differences and peak normalization.
// The FFT callback stores the first difference in place. Other callbacks
// leave the samples intact for the fused centering and peak pass.
inline Centering centerOffsets(std::span<double const> &source, std::span<double> rhs,
    double mean, auto const &residualMean) {
    Centering result{mean};
    auto const reserveRange = [&] {
        result.factor = 0.125;
        for (std::size_t i = 0; i < source.size(); ++i)
            rhs[i] = source[i] * result.factor;
        source = rhs;
        result.offset *= result.factor;
        result.correction *= result.factor;
    };
    if (std::abs(mean) >= 0x1p969) [[unlikely]]
        reserveRange();
    result.correction = residualMean(source, result.offset);
    if (result.factor == 1. && std::abs(result.correction) >= 0x1p969) [[unlikely]]
        reserveRange();
    return result;
}

inline Centering scalarOffsets(std::span<double const> &source, std::span<double> rhs) {
    double const mean = boundedMean(std::accumulate(source.begin(), source.end(), 0.L) / source.size());
    return centerOffsets(source, rhs, mean, [](auto values, double offset) {
        long double sum = 0;
        for (double rho : values)
            sum += rho - offset;
        return boundedMean(sum / values.size());
    });
}

}    // namespace gravity::detail
