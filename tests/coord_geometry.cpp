#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <type_traits>

#include <gtest/gtest.h>

#include "coord/geometry_quadrature.hpp"
#include "dg/dg_matrices.hpp"

namespace {

using namespace coord;
using Rule = dg_detail::Rule<20, Quadrature::gaussLegendre>;
constexpr double pi = std::numbers::pi;
constexpr double eps = std::numeric_limits<double>::epsilon();

void near(double value, double reference, double units = 128) {
    EXPECT_NEAR(value, reference, units * eps * std::max(1., std::abs(reference)));
}

template <int D>
double determinant(Matrix<D> const& m) {
    if constexpr (D == 1) {
        return m[0][0];
    } else if constexpr (D == 2) {
        return m[0][0] * m[1][1] - m[0][1] * m[1][0];
    } else {
        return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) +
            m[0][1] * (m[1][2] * m[2][0] - m[1][0] * m[2][2]) +
            m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    }
}

template <int D>
void roundTrip(Root<D> const& root, Bounds<D> const& leaf, Point<D> const& t) {
    auto const p = evaluate(root, leaf, t);
    ASSERT_GT(p.J, 0);
    auto const recovered = inverse(root, leaf, p.x);
    ASSERT_TRUE(recovered);
    for (int i = 0; i < D; ++i) {
        bool const seam = root.kind() == Chart::annulus && i == 1 && leaf.lower[i] == -1 &&
            leaf.upper[i] == 1 && t[i] == 1;
        near((*recovered)[i], seam ? -1. : t[i]);
    }
}

template <int D>
void differentialChecks(Root<D> const& root, Bounds<D> const& leaf, Point<D> const& t) {
    auto const p = evaluate(root, leaf, t);
    roundTrip(root, leaf, t);
    near(p.J, determinant<D>(p.A));
    auto const positionAt = [&](int axis, double step) {
        auto shifted = t;
        shifted[axis] += step;
        return position(root, leaf, shifted);
    };

    Matrix<D> gamma;
    Point<D> physical, logical{};
    for (int a = 0; a < D; ++a) {
        physical[a] = 0.25 - a;
        for (int i = 0; i < D; ++i) {
            logical[i] += physical[a] * p.A[a][i];
            gamma[a][i] = a == i ? 2 + a : 0.125 * (1 + i + a);
        }
    }
    auto const gradient = p.gradient(logical);
    auto const pulled = p.pullback(gamma);
    near(std::sqrt(determinant<D>(pulled)), p.properVolumeDensity(std::sqrt(determinant<D>(gamma))),
        512);
    for (int i = 0; i < D; ++i) {
        constexpr double h = 0x1p-11;
        auto const plus = positionAt(i, h);
        auto const minus = positionAt(i, -h);
        auto const doublePlus = positionAt(i, 2 * h);
        auto const doubleMinus = positionAt(i, -2 * h);
        near(gradient[i], physical[i]);
        double norm2 = 0;
        for (int j = 0; j < D; ++j) {
            double const diff =
                (8 * (plus[j] - minus[j]) - doublePlus[j] + doubleMinus[j]) / (12 * h);
            EXPECT_NEAR(diff, p.A[j][i], 2.e-11 * std::max(1., std::abs(p.A[j][i])));
            double ga = 0, ag = 0, metric = 0;
            for (int a = 0; a < D; ++a) {
                ga += p.G[i][a] * p.A[a][j];
                ag += p.A[i][a] * p.G[a][j];
                for (int b = 0; b < D; ++b) {
                    metric += p.A[a][i] * gamma[a][b] * p.A[b][j];
                }
            }
            near(ga, i == j ? p.J : 0.);
            near(ag, i == j ? p.J : 0.);
            near(pulled[i][j], metric);
            norm2 += p.G[i][j] * p.G[i][j];
        }
        near(p.inverseNormalScale(i), std::sqrt(norm2) / p.J);
    }
}

template <int D>
void checkRoot(Root<D> const& root) {
    SCOPED_TRACE(root.id());
    Point<D> lo, hi, t;
    for (int i = 0; i < D; ++i) {
        lo[i] = -1 + i * 0.25;
        hi[i] = 0.75 - i * 0.125;
        t[i] = 0.43 - i * 0.54;
    }
    Bounds<D> const full;
    Bounds<D> const leaf{lo, hi};
    differentialChecks(root, full, t);
    differentialChecks(root, leaf, t);
    for (int bits = 0; bits < (1 << D); ++bits) {
        Point<D> corner;
        for (int i = 0; i < D; ++i) {
            corner[i] = bits & (1 << i) ? 1 : -1;
        }
        roundTrip(root, full, corner);
        roundTrip(root, leaf, corner);
    }
    for (int face = 0; face < 2 * D; ++face) {
        int const axis = face / 2;
        auto local = t;
        local[axis] = face & 1 ? 1 : -1;
        Point<D - 1> u;
        for (int j = 0; j < D - 1; ++j) {
            u[j] = t[j + (j >= axis)];
        }
        auto const f = facePoint(root, leaf, face, u);
        auto const p = evaluate(root, leaf, local);
        auto const n = f.unitNormal();
        double norm2 = 0;
        for (int i = 0; i < D; ++i) {
            near(f.x[i], p.x[i]);
            norm2 += n[i] * n[i];
            double projected = 0;
            for (int a = 0; a < D; ++a) {
                projected += p.A[a][i] * f.area[a];
            }
            near(projected, i == axis ? local[axis] * p.J : 0.);
        }
        near(norm2, 1.);
        near(f.measure(), p.inverseNormalScale(axis) * p.J);
    }
}

TEST(CoordGeometry, JacobiansInversesAndFrames) {
    checkRoot(Root<1>::affine(7, {-2}, {5}));
    for (double bend : {-0.3, 0., 0.25}) {
        checkRoot(Root<1>::stretch(0, -2, 3, bend));
    }
    checkRoot(Root<2>::warp(0));
    checkRoot(Root<2>::annulus(0, 0.5, 2));
    checkRoot(Root<3>::annulus(0, 0.5, 2, -0.75, 1.5));
    for (int id = 0; id <= 6; ++id) {
        checkRoot(Root<3>::ball(id, 0.5, 2));
        if (id <= 4) {
            checkRoot(Root<2>::disk(id, 0.5, 2));
            checkRoot(Root<3>::cylinder(id, 0.5, 2, -0.75, 1.5));
        }
        if (id > 0) {
            checkRoot(Root<3>::shell(6 + id, 2, 3, id));
        }
    }
}

TEST(CoordGeometry, AffineAndEndpointMeasures) {
    auto const box = Root<3>::affine(5, {-1, -2, -3}, {3, 6, 13});
    Bounds<3> const leaf{{-1, -0.5, 0}, {1, 0.5, 0.5}};
    EXPECT_EQ(cellMeasure<Rule>(box, leaf), 64.);
    for (int f = 0; f < 6; ++f) {
        EXPECT_EQ(faceMeasure<Rule>(box, leaf, f), 16.);
        Point<3> expected{};
        expected[f / 2] = f & 1 ? 1 : -1;
        EXPECT_EQ(facePoint(box, leaf, f, {}).unitNormal(), expected);
    }
    auto const line = Root<1>::stretch(2, -2, 3, 0.25);
    near(cellMeasure<Rule>(line, {}), 5.);
    for (int f : {0, 1}) {
        auto const p = facePoint(line, {}, f, {});
        EXPECT_EQ(p.x[0], f ? 3. : -2.);
        EXPECT_EQ(p.area[0], f ? 1. : -1.);
        EXPECT_EQ(faceMeasure<Rule>(line, {}, f), 1.);
    }
}

TEST(CoordGeometry, ManufacturedWarpAndCylindricalPullback) {
    auto const warp = Root<2>::warp(1);
    auto const p = position(warp, {}, {-0.5, 0.5});
    near(p[0], 0.20);
    near(p[1], 0.75);
    auto const ring = Root<3>::annulus(0, 0.5, 2, -0.75, 1.5);
    auto const m = evaluate(ring, {}, {0, -0.7, 0});
    Matrix<3> const identity{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    auto const pulled = m.pullback(identity);
    near(pulled[0][0], 0.75 * 0.75);
    near(pulled[1][1], 1.25 * 1.25 * pi * pi);
    near(pulled[2][2], 1.125 * 1.125);
    near(pulled[0][1], 0);
    near(m.J, 0.75 * pi * 1.25 * 1.125);
    auto const low = facePoint(ring, {}, 2, {-0.75, 0.125});
    auto const high = facePoint(ring, {}, 3, {-0.75, 0.125});
    EXPECT_EQ(low.x, high.x);
    for (int a = 0; a < 3; ++a) {
        EXPECT_EQ(low.area[a], -high.area[a]);
    }
    Bounds<3> const last{{-1, 0, -1}, {1, 1, 1}};
    roundTrip(ring, last, {-0.75, 1, 0.125});
}

template <int D>
void checkIntegrals(Root<D> const& root, double expected) {
    SCOPED_TRACE(root.id());
    double const parent = cellMeasure<Rule>(root, {});
    double volume = 0;
    std::array<double, 2 * D> area{};
    for (int bits = 0; bits < (1 << D); ++bits) {
        Point<D> lo, hi;
        for (int i = 0; i < D; ++i) {
            lo[i] = (bits >> i & 1) - 1;
            hi[i] = lo[i] + 1;
        }
        Bounds<D> const child{lo, hi};
        volume += cellMeasure<Rule>(root, child);
        for (int i = 0; i < D; ++i) {
            int const f = 2 * i + (bits >> i & 1);
            area[f] += faceMeasure<Rule>(root, child, f);
        }
    }
    near(parent, expected, 2048);
    near(volume, parent, 2048);
    for (int f = 0; f < 2 * D; ++f) {
        near(area[f], faceMeasure<Rule>(root, {}, f), 2048);
    }
}

TEST(CoordGeometry, PhysicalVolumeAndParentChildCompatibility) {
    checkIntegrals(Root<1>::stretch(0, -2, 3, -0.3), 5.);
    checkIntegrals(Root<2>::warp(0), 1.);
    checkIntegrals(Root<2>::annulus(0, 0.5, 2), 3.75 * pi);
    checkIntegrals(Root<3>::annulus(0, 0.5, 2, -0.75, 1.5), 2.25 * 3.75 * pi);
    checkIntegrals(Root<2>::disk(1, 0.5, 2), (4 * pi - 1) / 4);
    checkIntegrals(Root<3>::cylinder(4, 0.5, 2, -0.75, 1.5), 2.25 * (4 * pi - 1) / 4);
    checkIntegrals(Root<3>::ball(5, 0.5, 2), (32 * pi / 3 - 1) / 6);
    checkIntegrals(Root<3>::shell(11, 2, 3, 5), 4 * pi * (27 - 8) / 18);
}

template <int D>
void coincident(FacePoint<D> const& a, FacePoint<D> const& b) {
    for (int i = 0; i < D; ++i) {
        near(a.x[i], b.x[i]);
        near(a.area[i], -b.area[i]);
    }
}

TEST(CoordGeometry, SharedChartsAndOuterAreas) {
    auto const core = Root<2>::disk(0, 0.5, 2);
    auto const east = Root<2>::disk(1, 0.5, 2);
    auto const north = Root<2>::disk(3, 0.5, 2);
    auto const cube = Root<3>::ball(0, 0.5, 2);
    auto const wedge = Root<3>::ball(5, 0.5, 2);
    auto const shell = Root<3>::shell(42, 2, 3, 5);
    for (double u : {-1., -0.33, 0.45, 1.}) {
        coincident(facePoint(core, {}, 3, {u}), facePoint(north, {}, 0, {-u}));
        coincident(facePoint(east, {}, 3, {u}), facePoint(north, {}, 2, {u}));
        for (double v : {-1., 0.36, 1.}) {
            coincident(facePoint(cube, {}, 5, {u, v}), facePoint(wedge, {}, 0, {u, v}));
            coincident(facePoint(wedge, {}, 1, {u, v}), facePoint(shell, {}, 0, {u, v}));
        }
    }
    near(faceMeasure<Rule>(east, {}, 1), pi, 512);
    near(faceMeasure<Rule>(wedge, {}, 1), 4 * pi * 4 / 6, 512);
    near(faceMeasure<Rule>(shell, {}, 1), 4 * pi * 9 / 6, 512);
}

TEST(CoordGeometry, RejectUnsupportedGeometryAndExteriorPoints) {
    double const inf = std::numeric_limits<double>::infinity();
    double const nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW((Bounds<2>{{-2, 0}, {1, 1}}), std::invalid_argument);
    EXPECT_THROW((Bounds<2>{{0, 1}, {1, 1}}), std::invalid_argument);
    EXPECT_THROW((Bounds<1>{{nan}, {1}}), std::invalid_argument);
    EXPECT_THROW(Root<1>::affine(0, {0}, {inf}), std::invalid_argument);
    EXPECT_THROW(Root<1>::stretch(0, 0, 1, 0.5), std::invalid_argument);
    EXPECT_THROW(Root<2>::warp(0, nan), std::invalid_argument);
    EXPECT_THROW(Root<2>::warp(0, -1 / (2 * pi)), std::invalid_argument);
    EXPECT_THROW(Root<2>::annulus(0, 0, 2), std::invalid_argument);
    EXPECT_THROW(Root<3>::annulus(0, 1, 1, 0, 2), std::invalid_argument);
    EXPECT_THROW(Root<2>::disk(0, 1, std::sqrt(2.)), std::invalid_argument);
    EXPECT_THROW(Root<2>::disk(5, 0.5, 2), std::invalid_argument);
    EXPECT_THROW(Root<3>::ball(1, 1, std::sqrt(3.)), std::invalid_argument);
    EXPECT_THROW(Root<3>::cylinder(0, 0.5, 2, 3, -3), std::invalid_argument);
    EXPECT_THROW(Root<3>::shell(0, 0, 2, 1), std::invalid_argument);
    EXPECT_THROW(Root<3>::shell(0, 2, 3, 7), std::invalid_argument);
    EXPECT_THROW(Root<3>::shell(0, 2, inf, 1), std::invalid_argument);
    requireRegular(Boundary::regular);
    for (auto b : {Boundary::axis, Boundary::pole, Boundary::infinity}) {
        EXPECT_THROW(requireRegular(b), std::invalid_argument);
    }
    auto const wedge = Root<3>::ball(1, 0.5, 2);
    EXPECT_FALSE(inverse(wedge, {}, {0, 0, 0}));
    EXPECT_FALSE(inverse(wedge, {}, {1, 2, 0}));
    EXPECT_FALSE(inverse(wedge, {}, {1, nan, 0}));
    EXPECT_FALSE(inverse(Root<2>::warp(0), {}, {1.5, 0}));
    EXPECT_FALSE(inverse(Root<2>::annulus(0, 0.5, 2), {}, {0, 0}));
    EXPECT_FALSE(inverse(Root<1>::stretch(0, 0, 1, 0.25), {{0}, {1}}, {0.125}));
}

TEST(CoordGeometry, AnnularHoleSmallerThanLogicalTolerance) {
    constexpr double inner = 0x1p-50;
    auto const ring = Root<2>::annulus(0, inner, 1);
    EXPECT_FALSE(inverse(ring, {}, {0, 0}));
    EXPECT_FALSE(inverse(ring, {}, {0, inner / 2}));
    roundTrip(ring, {}, {-1., -0.25});
    auto const tube = Root<3>::annulus(0, inner, 1, 0, 1);
    EXPECT_FALSE(inverse(tube, {}, {0, 0, 0.75}));
    roundTrip(tube, {}, {-1., 0.75, 0.5});
}

TEST(CoordGeometry, SuppliedInnerRadiusSurvivesLargeRadiusRatio) {
    constexpr double inner = 1.e-10;
    auto const ring = Root<2>::annulus(0, inner, 1);
    EXPECT_EQ(position(ring, {}, {-1., -1.})[0], inner);
    auto const q = inverse(ring, {}, {inner, 0.});
    ASSERT_TRUE(q);
    EXPECT_EQ((*q)[0], -1.);
    EXPECT_FALSE(inverse(ring, {}, {inner * (1 - 256 * eps), 0.}));
    auto const tube = Root<3>::annulus(0, inner, 1, -1, 1);
    EXPECT_EQ(position(tube, {}, {-1., -1., 0.})[0], inner);
    EXPECT_TRUE(inverse(tube, {}, {inner, 0., 0.}));
    EXPECT_FALSE(inverse(tube, {}, {inner / 2, 0., 0.}));
}

TEST(CoordGeometry, TinyWedgeInnerBoundaries) {
    constexpr double inner = 0x1p-50;
    auto const disk = Root<2>::disk(1, inner, 1);
    auto const square = Root<2>::disk(0, inner, 1);
    EXPECT_FALSE(inverse(disk, {}, {inner / 2, 0.}));
    EXPECT_TRUE(inverse(square, {}, {inner / 2, 0.}));
    EXPECT_TRUE(inverse(square, {}, {inner, 0.}));
    EXPECT_TRUE(inverse(disk, {}, {inner, 0.}));
    auto const cube = Root<3>::ball(0, inner, 1);
    EXPECT_TRUE(inverse(cube, {}, {inner / 2, 0., 0.}));
    EXPECT_TRUE(inverse(cube, {}, {inner, 0., 0.}));
    for (auto const& wedge : {Root<3>::ball(1, inner, 1),
             Root<3>::cylinder(1, inner, 1, -1, 1), Root<3>::shell(1, inner, 1, 1)}) {
        EXPECT_FALSE(inverse(wedge, {}, {inner / 2, 0., 0.}));
        EXPECT_TRUE(inverse(wedge, {}, {inner, 0., 0.}));
        roundTrip(wedge, {}, {-1., 0.5, -0.75});
    }
}

#ifndef NDEBUG
TEST(CoordGeometry, DebugRejectsBadKernelArguments) {
    auto const disk = Root<2>::disk(1, 0.5, 2);
    EXPECT_DEATH((void) facePoint(disk, {}, 4, {}), "face");
    EXPECT_DEATH((void) evaluate(disk, {}, {1.125, 0}), "abs");
}
#endif

}    // namespace
