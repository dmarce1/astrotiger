// P3M for cell-centered masses. Lengths are measured in grid spacings.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <vector>

namespace gravity::detail::grid_p3m {

// Springel (2005), equations 20–21. Split one Newtonian Green function
// between a Gaussian-filtered mesh and a compact real-space correction.
constexpr double split = 0.6;

inline std::vector<double> filter(int n) {
    std::vector<double> result(n / 2 + 1);
    for (int k = 0; k <= n / 2; ++k) {
        double const z = 2 * std::numbers::pi * split * k / n;
        result[k] = std::exp(-z * z);
    }
    return result;
}

// Real octant for the even, zero-padded isolated convolution. Include
// the FFT inverse normalization and the finite limit of erf(r/2s)/r.
inline void isolated(double *kernel, int m, int first = 0, int count = -1) {
    double const scale = -1. / (double(m) * m * m);
    int const end = count < 0 ? m / 2 + 1 : first + count;
    for (int i = first; i < end; ++i)
        for (int j = 0; j <= m / 2; ++j) {
            double const xy = double(i) * i + double(j) * j;
            for (int k = 0; k <= m / 2; ++k) {
                double const r = std::sqrt(xy + double(k) * k);
                double const smooth = r >= 8 ? 1. : std::erf(r / (2 * split));
                *kernel++ = r ? scale * smooth / r : scale / (std::sqrt(std::numbers::pi) * split);
            }
        }
}

inline auto shortKernel() {
    std::array<double, 9> weight{};
    // At k=0 the short-range symbol tends to -4 pi s^2. Match that
    // integral including the omitted tail when fixing the self term.
    weight[0] = -4 * std::numbers::pi * split * split;
    for (int k = 1; k < 9; ++k) {
        double const r = std::sqrt(double(k));
        weight[k] = -std::erfc(r / (2 * split)) / r;
    }
    for (int i = -2; i <= 2; ++i)
        for (int j = -2; j <= 2; ++j)
            for (int k = -2; k <= 2; ++k) {
                int const r2 = i * i + j * j + k * k;
                if (r2 && r2 < 9)
                    weight[0] -= weight[r2];
            }
    return weight;
}

// Scatter one source row to the 5x5 transverse neighborhood. Only six
// distinct z convolutions are needed. Borrow unused FFT or mesh storage
// for their results and for the padded source row.
template <bool periodic>
void addPairs(std::span<double const> density, int n, int ghosts, double *scratch, auto row,
    int first = 0) {
    static auto const weight = shortKernel();
    int const width = n + 2 * ghosts;
    auto *source = scratch + 2 + ghosts;
    auto *filtered = scratch + width + 4;
    if constexpr (!periodic)
        std::fill_n(scratch, width + 4, 0.);
    for (int i = first; !density.empty(); ++i)
        for (int j = 0; j < n; ++j) {
            std::copy_n(density.data(), n, source);
            density = density.subspan(n);
            if constexpr (periodic) {
                std::copy_n(source + n - 2, 2, source - 2);
                std::copy_n(source, 2, source + n);
            }
            for (int q : {0, 1, 2, 4, 5, 8}) {
                auto *dest = filtered + q * width;
                auto const *s = source - ghosts;
                for (int k = 0; k < width; ++k) {
                    double value = weight[q] * s[k];
                    if (q < 8)
                        value += weight[q + 1] * (s[k - 1] + s[k + 1]);
                    if (q < 5)
                        value += weight[q + 4] * (s[k - 2] + s[k + 2]);
                    dest[k] = value;
                }
            }
            for (int dx = -2; dx <= 2; ++dx)
                for (int dy = -2; dy <= 2; ++dy) {
                    int x = i + dx, y = j + dy;
                    if constexpr (periodic) {
                        x &= n - 1;
                        y &= n - 1;
                    } else if (x < -ghosts || x >= n + ghosts || y < -ghosts || y >= n + ghosts)
                        continue;
                    auto *dest = row(x, y);
                    if (!dest) continue;    // This target belongs to another output slab.
                    auto const *values = filtered + (dx * dx + dy * dy) * width;
                    for (int k = 0; k < width; ++k)
                        dest[k] += values[k];
                }
        }
}

}    // namespace gravity::detail::grid_p3m
