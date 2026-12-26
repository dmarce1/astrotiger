#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>

#include "dg/dg_matrices.hpp"
#include "gravity_simd.hpp"

namespace gravity {
namespace density_detail {

    // The columns of the sampling matrix are powers about the evaluation point.
    // Its inverse recovers Taylor coefficients. Keep three weights per row and
    // use differences from a common sample to differentiate constants exactly.
    using Rows = std::array<std::array<double, 3>, 4>;
    template <std::size_t Size>
    constexpr Rows weights(dg_detail::Matrix<Size> const &sampling) {
        auto const fit = dg_detail::inverse(sampling);
        Rows rows{};
        for (int d = 0; d < 4; ++d)
            for (int j = 0; j < 3; ++j)
                rows[d][j] = double(factorial<long double>(d) * fit[d][Size - 3 + j]);
        return rows;
    }

    // Fit the averages of powers 0..6 on the seven unit cells about the origin.
    // Only the positive offsets are needed by symmetry.
    inline constexpr auto averageRows = [] {
        dg_detail::Matrix<7> a{};
        for (int i = 0; i < 7; ++i) {
            long double const l = i - 3.5L, r = i - 2.5L;
            for (int p = 0; p <= 6; ++p)
                a[i][p] = (ipow(r, p + 1) - ipow(l, p + 1)) / (p + 1);
        }
        return weights(a);
    }();

    // Fit powers about the left gravity center. Reflect for the right center.
    inline constexpr auto nodalRows = [] {
        dg_detail::Matrix<4> a{};
        auto const &x = dg_detail::Rule<4, Quadrature::gaussLobatto>::nodes;
        for (int i = 0; i < 4; ++i)
            for (int p = 0; p < 4; ++p)
                a[i][p] = ipow(x[i] + .5L, p);
        return weights(a);
    }();

    template <int N>
    inline Rows physical(Rows rows, double h) {
        static_assert(N >= 1 && N <= 3);
        if (!(h > 0) || !std::isfinite(h))
            throw std::invalid_argument("Invalid gravity spacing");
        double scale = 1;
        for (int d = 1; d <= N; ++d) {
            scale /= h;
            for (auto &w : rows[d])
                w *= scale;
        }
        return rows;
    }

}    // namespace density_detail

// Reconstruct physical derivatives at gravity cell centers from volume averages.
// The exterior averages are vacuum (zero), including on grids narrower than
// seven cells. No limiting or clipping is applied to the reconstructed values.
// Input and output must be disjoint. For m = N+1, component (a*m+b)*m+c
// holds d_x^a d_y^b d_z^c rho in a width^3 cube with k contiguous.
template <int N>
void finiteVolumeDensity(
    int width, double h, std::span<double const> averages, std::span<double> derivatives) {
    constexpr int m = N + 1, components = m * m * m;
    std::size_t const n = width;
    if (width <= 0 || n > std::numeric_limits<std::size_t>::max() / n / n / components ||
        averages.size() != n * n * n || derivatives.size() != averages.size() * components ||
        !dg_detail::disjoint(averages, derivatives, derivatives.size()))
        throw std::invalid_argument("Invalid or overlapping density buffers");
    auto const rows = density_detail::physical<N>(density_detail::averageRows, h);
    std::size_t const cells = averages.size();
    // After each pass the zero-order output of the next pass reuses its
    // input. Retain the last three samples before overwriting their cells.
    auto const sweep = [&](double const *source, double *target, std::size_t step, int gap) {
        // Adjacent lines advance together on the first two passes. For
        // step == 1 the sliding window depends on earlier in-place writes.
        for (std::size_t base = 0; base < cells; base += n * step) {
            detail::forRow(base, base + step, [&]<typename V>(std::size_t j) {
                std::array<V, 7> x{};
                for (std::size_t t = 0; t < 3 && t < n; ++t)
                    x[4 + t] = detail::load<V>(source + j + t * step);
                for (std::size_t t = 0; t < n; ++t) {
                    for (int k = 0; k < 6; ++k)
                        x[k] = x[k + 1];
                    x[6] = t + 3 < n ? detail::load<V>(source + j + (t + 3) * step) : V(0.);
                    std::array<V, 3> even, odd;
                    for (int k = 0; k < 3; ++k) {
                        even[k] = (x[4 + k] - x[3]) + (x[2 - k] - x[3]);
                        odd[k] = x[4 + k] - x[2 - k];
                    }
                    for (int d = 0; d <= N; ++d) {
                        auto const &v = d % 2 ? odd : even;
                        auto const &w = rows[d];
                        V const sum = w[0] * v[0] + w[1] * v[1] + w[2] * v[2];
                        detail::store(target + d * gap * cells + j + t * step, d ? sum : x[3] + sum);
                    }
                }
            });
        }
    };
    sweep(averages.data(), derivatives.data(), n * n, m * m);
    for (int a = 0; a < m; ++a) {
        double * const plane = derivatives.data() + a * m * m * cells;
        sweep(plane, plane, n, m);
        for (int b = 0; b < m; ++b) {
            double * const line = plane + b * m * cells;
            sweep(line, line, 1, 1);
        }
    }
}

// Evaluate a single Q3 LGL element (last index contiguous) at the eight
// gravity centers, reference coordinates +/-1/2. The element width is 2h.
// write(i,j,k,component,value) receives the same physical derivatives as above.
template <int N>
void dgDensity(double h, std::array<double, 64> const &values, auto const &write) {
    constexpr int m = N + 1;
    auto const rows = density_detail::physical<N>(density_detail::nodalRows, h);
    auto const evaluate = [&](double const *p, int stride, int side, int d) {
        if (side) {
            p += 3 * stride;
            stride = -stride;
        }
        auto const &w = rows[d];
        double const sum = w[0] * (p[stride] - p[0]) + w[1] * (p[2 * stride] - p[0]) +
            w[2] * (p[3 * stride] - p[0]);
        return d == 0 ? p[0] + sum : side && d % 2 ? -sum : sum;
    };
    for (int i = 0; i < 2; ++i)
        for (int a = 0; a < m; ++a) {
            std::array<double, 16> plane;
            for (int t = 0; t < 16; ++t)
                plane[t] = evaluate(values.data() + t, 16, i, a);
            for (int j = 0; j < 2; ++j)
                for (int b = 0; b < m; ++b) {
                    std::array<double, 4> line;
                    for (int t = 0; t < 4; ++t)
                        line[t] = evaluate(plane.data() + t, 4, j, b);
                    for (int k = 0; k < 2; ++k)
                        for (int c = 0; c < m; ++c)
                            write(i, j, k, (a * m + b) * m + c, evaluate(line.data(), 1, k, c));
                }
        }
}

}    // namespace gravity
