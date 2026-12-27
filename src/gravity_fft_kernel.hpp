// Shared dimensionless symbols for the local and distributed FFTs.
#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace gravity::detail {

constexpr double pi = std::numbers::pi;

// A requested ghost can be n - 1 + layers cells from a source. Both
// endpoints at +/- half the period have the same even Green coefficient.
inline int paddedWidth(int n, int layers) {
    for (int p = n - 1 + layers;; ++p) {
        int q = p;
        for (int factor : {2, 3, 5, 7})
            while (q % factor == 0)
                q /= factor;
        if (q == 1)
            return 2 * p;
    }
}

template <int D>
constexpr int planes(int width) {
    return D == 3 ? width : 1;
}

template <int D>
std::size_t volume(int width) {
    auto const rows = std::size_t(planes<D>(width)) * width;
    if (rows > std::vector<double>().max_size() / width)
        throw std::length_error("Gravity FFT mesh is too large");
    return rows * width;
}

template <int D>
auto truncatedGreen(int m) {
    double const radius = 0.9375 * m;
    double const step = pi / m;
    return [=](double norm2) {
        // Subtract the value at the cutoff so the truncated kernel is
        // continuous. Its zero-frequency integral is finite.
        if (norm2 == 0)
            return -(D == 3 ? 2. / 3 : 1.) * pi * radius * radius;
        double const s2 = step * step * norm2;
        double const z = radius * std::sqrt(s2);
        if constexpr (D == 2) {
            return 4 * pi * (std::cyl_bessel_j(0., z) - 1) / s2;
        } else {
            return 4 * pi * (std::sin(z) / z - 1) / s2;
        }
    };
}

template <int D>
double greenOffset(int n, int m) {
    double const radius = 0.9375 * m;
    return D == 2 ? 2 * std::log(radius / n) : -1 / radius;
}

}    // namespace gravity::detail
