#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

#include "gravity_boundary.hpp"

namespace gravity::detail {
namespace {

    using Point = std::array<double, 3>;

    double radius2(Point const& x) {
        return x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    }

    // Real and imaginary parts of r^l P_l^m(cos theta) exp(i m phi).
    // Omit the Condon-Shortley phase on both sides of the addition theorem.
    void harmonics(Point const& x, int degree, auto&& visit) {
        double const r2 = radius2(x);
        double re = 1, im = 0;
        int index = 0;
        for (int m = 0; m <= degree; ++m) {
            double prev = 0, p = 1;
            for (int l = m; l <= degree; ++l) {
                visit(index++, p * re, p * im);
                double const next = ((2 * l + 1) * x[2] * p - (l + m) * r2 * prev) / (l + 1 - m);
                prev = p;
                p = next;
            }
            double const newRe = (2 * m + 1) * (x[0] * re - x[1] * im);
            im = (2 * m + 1) * (x[1] * re + x[0] * im);
            re = newRe;
        }
    }

}    // namespace

bool multipole(Mesh& mesh, std::span<double const> source, int degree) {
    int const n = mesh.n;
    // Distances in box lengths about the center. The inverse of the scaled
    // stencil has leading term 1/(4 pi r) for distance r in cell widths.
    auto const coord = [n](int i) { return (i + 0.5) / n - 0.5; };
    double const minRadius2 = coord(n) * coord(n) + 2 * coord(n / 2) * coord(n / 2);
    std::vector<std::array<double, 2>> moments((degree + 1) * (degree + 2) / 2);
    bool outside = false;
    std::size_t cell = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                double const b = source[cell++];
                if (b == 0) {
                    continue;
                }
                Point const x{coord(i), coord(j), coord(k)};
                outside |= radius2(x) >= minRadius2;
                harmonics(x, degree, [&](int a, double re, double im) {
                    moments[a][0] += b * re;
                    moments[a][1] += b * im;
                });
            }
        }
    }

    // Fold (2-delta_m0) (l-m)!/(l+m)! into each moment only once.
    int a = 0;
    for (int m = 0; m <= degree; ++m) {
        double factor = (m ? 2.0 : 1.0) / (4 * std::numbers::pi * n);
        for (int k = 2; k <= 2 * m; ++k) {
            factor /= k;
        }
        for (int l = m; l <= degree; ++l) {
            moments[a][0] *= factor;
            moments[a++][1] *= factor;
            factor *= double(l + 1 - m) / (l + 1 + m);
        }
    }

    for (int layer = 0; layer < mesh.layers; ++layer) {
        for (int f = 0; f < 6; ++f) {
            int const d = f / 2;
            Point x;
            x[d] = coord(f % 2 ? n + layer : -1 - layer);
            for (int i = 0; i < n; ++i) {
                x[(d + 1) % 3] = coord(i);
                for (int j = 0; j < n; ++j) {
                    x[(d + 2) % 3] = coord(j);
                    // Evaluating the regular polynomials at x/r^2 gives r^-l.
                    double const inv = 1 / radius2(x);
                    Point const y{x[0] * inv, x[1] * inv, x[2] * inv};
                    double phi = 0;
                    harmonics(y, degree, [&](int index, double re, double im) {
                        phi += moments[index][0] * re + moments[index][1] * im;
                    });
                    mesh.phi[mesh.face(f, i, j, -layer)] = phi * std::sqrt(inv);
                }
            }
        }
    }
    return outside;
}

}    // namespace gravity::detail
