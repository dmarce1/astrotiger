// Orthogonal split of the five-point Gauss norm, using the same error samples.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

#include "norms.hpp"

namespace convergence {

inline void spectrum(Grid const &g, double time) {
    using Transform = dg_detail::QuadratureMatrices<q, q, Quadrature::gaussLegendre>;
    std::array<double, 3> axes{};
    std::array<double, 5> degrees{}, parallel{}, near{};
    std::array<double, q*q*q> shape{};
    double const n = g.baseWidth();
    double const copies = g.cells() == std::size_t(n) ? n * n : 1;
    for (std::size_t p = 0; p < g.size(); ++p) {
        auto const &[level, box] = g.region(p);
        double const h = 1. / (g.baseWidth() << level);
        forEach(box, [&](auto const &x) {
            auto const field = Basis::curl(g.potential(p)[box.flatten(x)], g.background(), h);
            bool const atFace = interfaceCell(x, g.baseWidth(), level, g.maxLevel());
            std::array<Samples, 3> e;
            for (int d = 0; d < 3; ++d)
                synthesize(field[d], e[d]);
            for (int i = 0; i < q * q * q; ++i) {
                std::array<double, 3> position;
                for (int d = 2, k = i; d >= 0; --d, k /= q)
                    position[d] = h * (x[d] + 0.5 + 0.5 * double(Mat::Points::nodes[k % q]));
                auto const exact = mhd::alfvenTransverse(position, time);
                for (int d = 0; d < 3; ++d)
                    e[d][i] -= mhd::alfvenBackground<3>[d] + exact[d];
            }
            for (auto &v : e)
                dg_detail::tensorMap<3, Transform::analysis>(v.data(), v.data());
            for (int i = 0; i < q * q * q; ++i) {
                int const a = i / (q * q), b = (i / q) % q, c = i % q;
                int const degree = std::min(4, a + b + c);
                std::array<int, 3> const powers{a, b, c};
                double const weight = copies * h * h * h / ((2*a + 1)*(2*b + 1)*(2*c + 1));
                double sum = 0;
                for (int d = 0; d < 3; ++d) {
                    double const value = e[d][i];
                    double const term = value * value * weight;
                    axes[d] += term;
                    // Own component direction first, tangential pair sorted.
                    int const u = powers[(d+1)%3], v = powers[(d+2)%3];
                    shape[(powers[d]*q + std::max(u,v))*q + std::min(u,v)] += term;
                    degrees[degree] += term;
                    if (atFace)
                        near[degree] += term;
                    sum += value;
                }
                parallel[degree] += weight * sum * sum / 3;
            }
        });
    }
    for (int d = 0; d < 3; ++d)
        std::printf("b%d=%.13g ", d, std::sqrt(axes[d]));
    for (int a = 0; a <= 3; ++a)
        for (int b = 0; b <= 2; ++b)
            for (int c = 0; c <= b; ++c)
                std::printf("mode%d%d%d=%.13g ", a, b, c, std::sqrt(shape[(a*q+b)*q+c]));
    for (int l = 0; l < 5; ++l)
        std::printf("deg%d=%.13g par%d=%.13g near%d=%.13g ", l, std::sqrt(degrees[l]),
            l, std::sqrt(parallel[l]), l, std::sqrt(near[l]));
}

}    // namespace convergence
