// Independent checks of the static chart and physical-component paths.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "coord/geometry_quadrature.hpp"
#include "coord/relativistic.hpp"
#include "dg/dg_matrices.hpp"

namespace {

using coord::Bounds;
using coord::Matrix;
using coord::Point;
using coord::Root;
using coord::relativity::Slice;
using coord::relativity::chartVector;
using Rule = dg_detail::Rule<5, Quadrature::gaussLegendre>;
constexpr double pi = std::numbers::pi;
constexpr double eps = std::numeric_limits<double>::epsilon();

void near(double value, double exact, char const *label, double tolerance = 128 * eps) {
    if (!(std::abs(value - exact) <= tolerance * std::max(1., std::abs(exact)))) {
        std::cerr << label << " computed " << value << ", expected " << exact << '\n';
        throw std::runtime_error(label);
    }
}

// A non-unit conformal determinant and an oblique physical metric. In Euclidean
// coordinates the slice has line element |T dx|^2, T(x,y,z)=(x+y/4,3y/4,z).
fo_ccz4::State oblique() {
    auto u = fo_ccz4::minkowski();
    u[fo_ccz4::metric(0, 0)] = 4;
    u[fo_ccz4::metric(0, 1)] = 1;
    u[fo_ccz4::metric(1, 1)] = 2.5;
    u[fo_ccz4::metric(2, 2)] = 4;
    u[fo_ccz4::logPhi] = std::log(2.);
    u[fo_ccz4::logAlpha] = std::log(1.25);
    u[fo_ccz4::beta] = -0.375;
    u[fo_ccz4::beta + 1] = 0.25;
    u[fo_ccz4::beta + 2] = 0.125;
    return u;
}

double interval(Matrix<4> const &g, Point<4> const &v) {
    double ds2 = 0;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) ds2 += g[i][j] * v[i] * v[j];
    }
    return ds2;
}

void derivativesAndIntervals() {
    // An off-center leaf in a cubed-sphere shell exercises all cross derivatives.
    auto const root = Root<3>::shell(1, 1., 4., 5);
    Bounds<3> const bounds({-1., 0., -0.5}, {0.25, 1., 0.25});
    Point<3> const q{0.25, -0.375, 0.5};
    auto const map = evaluate(root, bounds, q);
    fo_ccz4::Gradient du;
    auto const gradient = [](std::size_t f) -> Point<3> {
        double const x = (f + 1) / 64.;
        return {x, 1. - x, -x * x};
    };
    // Differentiate each independent linear field using only mapped positions.
    constexpr double h = 0x1p-10;
    for (int i = 0; i < 3; ++i) {
        auto const at = [&](double delta) {
            auto p = q;
            p[i] += delta;
            return position(root, bounds, p);
        };
        auto const mm = at(-2 * h), m = at(-h), p = at(h), pp = at(2 * h);
        for (std::size_t f = 0; f < du[i].size(); ++f) {
            auto const coefficients = gradient(f);
            du[i][f] = 0;
            for (int a = 0; a < 3; ++a) {
                du[i][f] += coefficients[a] * (8 * (p[a] - m[a]) - (pp[a] - mm[a])) / (12 * h);
            }
        }
    }
    coord::relativity::physicalGradient(map, du);
    for (int a = 0; a < 3; ++a) {
        for (std::size_t f = 0; f < du[a].size(); ++f) {
            near(du[a][f], gradient(f)[a], "FO-CCZ4 physical derivative", 32 * eps / h);
        }
    }

    auto const flat = Slice(fo_ccz4::minkowski()).spacetime(map);
    for (auto const &v : std::array<Point<3>, 3>{{{0, 0, 0}, {0.6, 0.8, 0}, {1, 2, -3}}}) {
        auto const w = chartVector(map, v);
        near(interval(flat, {1., w[0], w[1], w[2]}),
            -1 + v[0] * v[0] + v[1] * v[1] + v[2] * v[2], "Minkowski interval");
    }
    // Independent B^T g B via physical orthonormal projections, including time-space terms.
    auto const g = Slice(oblique()).spacetime(map);
    Matrix<4> frame{};
    frame[0] = {1.25, -0.375 + 0.25 / 4, 0.75 * 0.25, 0.125};
    for (int i = 0; i < 3; ++i) {
        frame[i + 1] = {0, map.A[0][i] + 0.25 * map.A[1][i], 0.75 * map.A[1][i], map.A[2][i]};
    }
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            double expected = -frame[i][0] * frame[j][0];
            for (int k = 1; k < 4; ++k) expected += frame[i][k] * frame[j][k];
            near(g[i][j], expected, "ADM pullback");
        }
    }
}

void measures() {
    auto const root = Root<3>::annulus(3, 1, 3, -2, 2);
    Slice const slice(oblique());
    // rho W = 2 and sqrt(det gamma) = det(T) = 3/4. The physical z length is four.
    double mass = 0, volume = 0, spacetime = 0;
    for (int half : {0, 1}) {
        Bounds<3> const leaf({half - 1., -1, -1}, {double(half), 1, 1});
        coord::quadrature<3, Rule>([&](Point<3> const &t, double w) {
            auto const map = evaluate(root, leaf, t);
            mass += 1.5 * coord::relativity::densitizedWeight(map, w);
            volume += slice.properWeight(map, w);
            spacetime += slice.lapse * slice.properWeight(map, w);
        });
    }
    near(mass, 48 * pi, "conserved baryon mass");
    near(volume, 24 * pi, "proper volume");
    near(spacetime, 30 * pi, "spacetime volume per dt");

    // Both radial traces at angle pi. The transformed azimuthal tangent
    // has length pi*r*sqrt(10)/4, and the z tangent has length two.
    for (int side : {0, 1}) {
        auto const face = facePoint(root, {}, side, {0, 0});
        auto const [n, area] = slice.surface(face);
        near(area, pi * (1 + 2 * side) * std::sqrt(10.) / 2, "proper face area");
        near(n[0], (1 - 2 * side) * 3 / std::sqrt(10.), "unit covector orientation");
        near(n[1], 0, "azimuthal tangent");
        near(n[2], 0, "axial tangent");
        // Physical flux density sqrt(gamma) F^a dotted with the Euclidean cofactor.
        near(area * n[0], 0.75 * face.area[0], "normal flux integral");
    }
}

// Test-only differential geometry from metric samples. All examples are static.
using Connection = std::array<Matrix<4>, 4>;
constexpr double delta = 0x1p-8;

auto stencil(auto const &sample, Point<3> q, int direction) {
    auto const offset = [&](int n) {
        auto p = q;
        p[direction - 1] += n * delta;
        return sample(p);
    };
    return std::array{offset(-2), offset(-1), offset(1), offset(2)};
}

double derivative(auto const &s, auto const &f) {
    return (8 * (f(s[2]) - f(s[1])) - (f(s[3]) - f(s[0]))) / (12 * delta);
}

void indices(auto const &visit) {
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            for (int c = 0; c < 4; ++c) visit(a, b, c);
        }
    }
}

Connection christoffel(auto const &metric, Point<3> const &q) {
    auto const g = metric(q);
    dg_detail::Matrix<4> matrix;
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) matrix[a][b] = g[a][b];
    }
    auto const inverse = dg_detail::inverse(matrix);
    Connection d{}, gamma{};
    for (int a = 1; a < 4; ++a) {
        auto const samples = stencil(metric, q, a);
        for (int b = 0; b < 4; ++b) {
            for (int c = 0; c < 4; ++c) {
                d[a][b][c] = derivative(samples, [&](auto const &m) { return m[b][c]; });
            }
        }
    }
    indices([&](int a, int b, int c) {
        for (int l = 0; l < 4; ++l) {
            gamma[a][b][c] += 0.5 * double(inverse[a][l])
                * (d[b][c][l] + d[c][b][l] - d[l][b][c]);
        }
    });
    return gamma;
}

void curvature(auto const &metric, Point<3> const &q, auto const &check) {
    auto const connection = [&](Point<3> const &p) { return christoffel(metric, p); };
    auto const gamma = connection(q);
    std::array<Connection, 4> d{};
    for (int c = 1; c < 4; ++c) {
        auto const samples = stencil(connection, q, c);
        indices([&](int a, int b, int l) {
            d[c][a][b][l] = derivative(samples, [&](auto const &g) { return g[a][b][l]; });
        });
    }
    indices([&](int a, int b, int c) {
        for (int e = 0; e < 4; ++e) {
            double value = d[c][a][b][e] - d[e][a][b][c];
            for (int l = 0; l < 4; ++l) {
                value += gamma[a][c][l] * gamma[l][b][e] - gamma[a][e][l] * gamma[l][b][c];
            }
            check(a, b, c, e, value);
        }
    });
}

void flatConnection() {
    auto const root = Root<3>::annulus(0, 1, 3, -2, 2);
    Slice const flat(fo_ccz4::minkowski());
    auto const metric = [&](Point<3> const &p) { return flat.spacetime(evaluate(root, {}, p)); };
    Point<3> const q{0.25, -0.375, 0.125};
    double const r = 2 + q[0];
    auto const gamma = christoffel(metric, q);
    // r=2+q0, theta=pi*(1+q1), z=2*q2. Check the complete connection.
    indices([&](int a, int b, int c) {
        double expected = 0;
        if (a == 1 && b == 2 && c == 2) expected = -pi * pi * r;
        if (a == 2 && ((b == 1 && c == 2) || (b == 2 && c == 1))) expected = 1 / r;
        near(gamma[a][b][c], expected, "cylindrical connection", 256 * eps / delta);
    });
    // A constant physical vector has zero derivatives in the original basis.
    // In chart components, partial derivatives and the connection cancel.
    auto const vector = [&](Point<3> const &p) {
        return chartVector(evaluate(root, {}, p), {0.75, -0.5, 0.25});
    };
    auto const v = vector(q);
    for (int i = 1; i < 4; ++i) {
        auto const samples = stencil(vector, q, i);
        for (int j = 1; j < 4; ++j) {
            double covariant = derivative(samples, [&](Point<3> const &w) { return w[j - 1]; });
            for (int k = 1; k < 4; ++k) covariant += gamma[j][i][k] * v[k - 1];
            near(covariant, 0, "covariant derivative of constant vector", 3e-9);
        }
    }
    double maxR = 0;
    curvature(metric, q, [&](int, int, int, int, double value) {
        near(value, 0, "Minkowski Riemann", 2e-9);
        maxR = std::max(maxR, std::abs(value));
    });
    std::cout << "Annulus Gamma^1_22 = " << gamma[1][2][2] << ", max |R| = " << maxR << '\n';
}

void invalidSlices() {
    auto reject = [](auto check, char const *message) {
        try {
            check();
        } catch (std::domain_error const &) {
            return;
        }
        throw std::runtime_error(message);
    };
    auto badState = [&](int index, double value) {
        auto u = fo_ccz4::minkowski();
        u[index] = value;
        reject([&] { (void)Slice(u); }, "Invalid physical state accepted");
    };
    badState(fo_ccz4::metric(1, 1), -1.);
    badState(fo_ccz4::logAlpha, -1000.);
    badState(fo_ccz4::logPhi, 1000.);
    badState(fo_ccz4::beta + 1, std::numeric_limits<double>::quiet_NaN());
    Slice const slice(fo_ccz4::minkowski());
    reject([&] { slice.surface({}); }, "Singular face accepted");
    reject([&] { slice.surface({{}, {0., 1., std::numeric_limits<double>::infinity()}}); },
        "Nonfinite face accepted");
}

void curvedControl() {
    auto const root = Root<3>::affine(1, {-2, -1, -1}, {2, 1, 1});
    auto const metric = [&](Point<3> const &q) {
        auto const map = evaluate(root, {}, q);
        auto u = fo_ccz4::minkowski();
        u[fo_ccz4::logAlpha] = std::log(1 + 0.5 * map.x[0] * map.x[0]);
        return Slice(u).spacetime(map);
    };
    // x=2*q0, q0=1/4, alpha=9/8. R^x_txt=alpha*d^2_x(alpha).
    curvature(metric, {0.25, 0., 0.}, [](int a, int b, int c, int d, double value) {
        if (a == 1 && b == 0 && c == 1 && d == 0) near(value, 1.125, "curved R^x_txt", 2e-9);
        if (a == 0 && b == 1 && c == 0 && d == 1) near(value, -4 / 1.125, "curved R^t_xtx", 2e-9);
    });
}

}    // namespace

int main() {
    derivativesAndIntervals();
    measures();
    flatConnection();
    curvedControl();
    invalidSlices();
}
