#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "coord/forest_geometry.hpp"
#include "coord/gravity_reference.hpp"
#include "dg/dg_matrices.hpp"

namespace {

namespace ref = coord::gravity_reference;
using ref::Field;
using ref::Source;
using Vec = coord::Point<3>;
using Root = coord::Root<3>;
template <int N>
using GL = dg_detail::Rule<N, Quadrature::gaussLegendre>;

constexpr double pi = std::numbers::pi;
constexpr double eps = std::numeric_limits<double>::epsilon();

double dot(Vec const &a, Vec const &b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

void check(Field const &got, double phi, Vec const &g, double tolerance) {
    EXPECT_NEAR(got.potential, phi, tolerance);
    for (int i = 0; i < 3; ++i)
        EXPECT_NEAR(got.acceleration[i], g[i], tolerance) << "component " << i;
}

TEST(CoordGravity, PhysicalLeafAndPointMass) {
    // The subbox has dimensions 2 x 2 x 1, centered at (2, -1, 4).
    auto const root = Root::affine(8, {1, -4, 3.5}, {5, 0, 7.5});
    coord::Bounds<3> const leaf({-1, 0, -1}, {0, 1, -0.5});
    std::vector<Source> points;
    ref::sources<GL<1>>(root, leaf, [](Vec x) { return x[0] - x[1]; },
        [&](Source s) { points.push_back(s); });
    ASSERT_EQ(points.size(), 1u);
    EXPECT_EQ(points[0].x, (Vec{2, -1, 4}));
    EXPECT_EQ(points[0].mass, 12);
    // Source minus target is (1,-2,2), distance 3. G=3/4.
    check(ref::direct(points, {1, 1, 2}, 0.75), -3, {1. / 3, -2. / 3, 2. / 3}, 8 * eps);
    double const h = 0x1p-24;
    check(ref::direct(points, {2, -1 + h, 4}, 0.75), -9 / h, {0, -9 / (h * h), 0}, 0);
    EXPECT_THROW(ref::direct(points, points[0].x, 1), std::domain_error);
    EXPECT_THROW(ref::direct(points, {}, 0), std::invalid_argument);
    EXPECT_THROW(ref::direct({}, {NAN, 0, 0}, 1), std::invalid_argument);
    points[0].mass = 0;
    check(ref::direct(points, points[0].x, 1), 0, {}, 0);
    check(ref::direct({}, {}, 1), 0, {}, 0);
#ifndef NDEBUG
    points[0].mass = NAN;
    EXPECT_DEATH_IF_SUPPORTED(ref::direct(points, {}, 1), "isfinite");
#endif
}

TEST(CoordGravity, CubicLatticeDiagonal) {
    // Independent real + reciprocal Ewald sums with alpha=sqrt(pi).
    long double regular = 3;
    for (int i = -4; i <= 4; ++i)
        for (int j = -4; j <= 4; ++j)
            for (int k = -4; k <= 4; ++k) {
                int const r2 = i * i + j * j + k * k;
                if (r2 == 0)
                    continue;
                long double const z = std::numbers::pi_v<long double> * r2;
                regular -= std::erfc(std::sqrt(z)) / std::sqrt(r2) + std::exp(-z) / z;
            }
    constexpr double h = 0.25;
    std::array const points{Source{{h, 0, 0}, 2}, Source{{}, 3}, Source{{0, -h, 0}, 1}};
    check(ref::cubicNode(points, 1, h, 0.5), -6 * (1 + regular), {16, -8, 0}, 128 * eps);
    EXPECT_THROW(ref::cubicNode(points, 3, h, 1), std::invalid_argument);
    EXPECT_THROW(ref::cubicNode(points, 0, 0, 1), std::invalid_argument);
    auto duplicate = points;
    duplicate[2] = points[1];
    EXPECT_THROW(ref::cubicNode(duplicate, 1, h, 1), std::domain_error);
}

TEST(CoordGravity, ContinuousCubeSelfAndNeighbor) {
    auto const cube = Root::affine(0, {-1, -1, -1}, {1, 1, 1});
    // Integral of 1/r over the cube. Reflection cancels the odd potential term.
    // Symmetry gives integral x^2/r^3 = integral (1/r)/3.
    double const integral = 24 * std::asinh(1 / std::sqrt(2.)) - 2 * pi;
    auto const linear = [](Vec x) { return 1 + x[0] / 2; };
    check(ref::integrate<GL<19>>(cube, {}, {}, linear, 1), -integral, {integral / 6, 0, 0},
        2.e-11);

    // Independent surface integrals via div(r/radius) = 2/radius.
    // Integral of 1/r over [-a,a] x [-1,1] at normal distance d.
    auto const face = [](double d, double a) {
        return 4 * (a * std::asinh(1 / std::hypot(a, d)) + std::asinh(a / std::hypot(1., d)) -
                       d * std::atan(a / (d * std::sqrt(1 + d * d + a * a))));
    };
    double const near = face(1, 1), far = face(3, 1);
    double const phi = -0.5 * (3 * far - near + 2 * (face(1, 3) - near));
    auto const uniform = [](Vec) { return 1.; };
    check(ref::integrate<GL<19>>(cube, {}, {2, 0, 0}, uniform, 1), phi, {far - near, 0, 0},
        2.e-12);
    auto const ring = Root::annulus(0, 1, 2, -1, 1);
    EXPECT_THROW(ref::integrate<GL<4>>(ring, {}, {1.5, 0, 0}, uniform, 1), std::invalid_argument);
}

// Each ball has unit mass, radius 2 and a Cartesian core of half-width 1/2.
constexpr double uniformDensity(Vec const &) {
    return 3 / (32 * pi);
}

template <int N>
Field ball(Vec const &target, auto const &density) {
    Field result;
    for (auto const &leaf : coord::forest::uniform<3>(std::array{1, 1, 1, 1, 1, 1, 1}))
        result += ref::integrate<GL<N>>(Root::ball(leaf.root, 0.5, 2),
            coord::forest::bounds(leaf), target, density, 1);
    return result;
}

TEST(CoordGravity, UniformSphereInteriorSeamsExteriorAndBinding) {
    double maxPhi = 0, maxG = 0;
    for (Vec x : {Vec{}, Vec{0.5, 0, 0}, Vec{0.5, 0.5, 0.5}, Vec{1.25, 0, 0},
             Vec{0.75, 0.75, 0}, Vec{2, 0, 0}}) {
        SCOPED_TRACE(::testing::PrintToString(x));
        auto const field = ball<16>(x, uniformDensity);
        double const phi = -0.75 + dot(x, x) / 16;
        maxPhi = std::max(maxPhi, std::abs(field.potential - phi));
        for (int k = 0; k < 3; ++k)
            maxG = std::max(maxG, std::abs(field.acceleration[k] + x[k] / 8));
        check(field, phi, {-x[0] / 8, -x[1] / 8, -x[2] / 8}, 2.e-12);
    }
    check(ball<16>({1, -2, 2}, uniformDensity), -1. / 3, {-1. / 27, 2. / 27, -2. / 27},
        1.e-12);

    // Spherical symmetry reduces (1/2) integral rho Phi dV to one radial integral.
    // Three points integrate r^2 Phi(r) exactly for the continuum sphere.
    double energy = 0;
    coord::quadrature<1, GL<3>>([&](coord::Point<1> t, double weight) {
        double const r = 1 + t[0];
        energy += weight * r * r * ball<16>({r, 0, 0}, uniformDensity).potential;
    });
    energy *= 2 * pi * uniformDensity({});
    std::cout << "Uniform sphere errors max Phi " << maxPhi << " max g " << maxG
              << " binding energy error " << energy + 0.3 << '\n';
    EXPECT_NEAR(energy, -0.3, 2.e-10);
}

TEST(CoordGravity, PureQuadrupolePerturbation) {
    // rho0 (r/R)^2 P2(x/r) adds only l=2, with moment 3 R^2/35.
    auto const density = [](Vec x) {
        return uniformDensity(x) * (1 + (3 * x[0] * x[0] - dot(x, x)) / 8);
    };
    for (double r : {4., 8.}) {
        Vec const n{0.8, 0, -0.6};
        Vec const x{r * n[0], 0, r * n[2]};
        double const q = 12. / (35 * r * r * r);
        double const p2 = (3 * n[0] * n[0] - 1) / 2;
        Vec g;
        for (int i = 0; i < 3; ++i)
            g[i] = -n[i] * (1 / r + q * (1 + 5 * p2)) / r;
        g[0] += 3 * q * n[0] / r;
        check(ball<12>(x, density), -1 / r - q * p2, g, 1.e-12);
    }
}

constexpr Vec center{0.5, 0, 0};

double compact(Vec x) {
    x[0] -= center[0];
    double const p = std::max(0., 1 - dot(x, x));
    return (3465 / (512 * pi)) * (p * p) * (p * p);
}

void visitBall(int level, auto const &visit) {
    // A fixed 2:1 transition across the +x face of the core and four wedge seams.
    std::array levels{level, level + 1, level, level, level, level, level};
    for (auto const &leaf : coord::forest::uniform<3>(levels))
        visit(Root::ball(leaf.root, 0.5, 2), coord::forest::bounds(leaf));
}

TEST(CoordGravity, CompactSourceAcrossHangingSeams) {
    using Angle = GL<12>;
    std::array<Vec, Angle::nodes.size()> normals;
    for (std::size_t i = 0; i < normals.size(); ++i) {
        double const mu = Angle::nodes[i];
        double const transverse = std::sqrt(1 - mu * mu);
        normals[i] = {mu, 0.6 * transverse, -0.8 * transverse};
    }
    double previousError = 1;
    for (int level : {0, 1, 2}) {
        long double mass = 0;
        Field axial, interior;
        std::array<Field, Angle::nodes.size()> surface{};
        visitBall(level, [&](Root const &root, coord::Bounds<3> const &leaf) {
            std::array<Source, 6 * 6 * 6> points;
            std::size_t count = 0;
            ref::sources<GL<6>>(root, leaf, compact, [&](Source s) {
                if (s.mass != 0) {
                    mass += s.mass;
                    points[count++] = s;
                }
            });
            interior += ref::integrate<GL<6>>(root, leaf, center, compact, 1);
            auto const sources = std::span(points).first(count);
            axial += ref::direct(sources, {4, 0, 0}, 1);
            for (std::size_t i = 0; i < normals.size(); ++i) {
                auto const &n = normals[i];
                surface[i] += ref::direct(sources, {2 * n[0], 2 * n[1], 2 * n[2]}, 1);
            }
        });
        // Integrate the full exterior field, including the tail above l=2.
        double phi2 = 0, radial2 = 0, maxPhi = 0, maxG = 0;
        for (std::size_t i = 0; i < normals.size(); ++i) {
            auto const &n = normals[i];
            auto const &field = surface[i];
            double const weight = 1.25 * (3 * n[0] * n[0] - 1) * Angle::weights[i];
            phi2 += weight * field.potential;
            radial2 -= weight * dot(n, field.acceleration);
            Vec const d{2 * n[0] - 0.5, 2 * n[1], 2 * n[2]};
            double const r = std::sqrt(dot(d, d));
            ASSERT_TRUE(std::isfinite(field.potential));
            maxPhi = std::max(maxPhi, std::abs(field.potential + 1 / r));
            for (int k = 0; k < 3; ++k) {
                ASSERT_TRUE(std::isfinite(field.acceleration[k]));
                maxG = std::max(maxG, std::abs(field.acceleration[k] + d[k] / (r * r * r)));
            }
        }
        std::cout << "Compact level " << level << " errors M " << mass - 1 << " max Phi "
                  << maxPhi << " max g " << maxG << " Phi2 " << phi2 + 1. / 32 << " dPhi2 "
                  << radial2 - 3. / 64 << " center Phi " << interior.potential + 3465. / 1280
                  << " center gx " << interior.acceleration[0] << '\n';
        double const error = std::max(maxPhi, maxG);
        EXPECT_LT(error, previousError / 10);
        previousError = error;
        if (level == 2) {
            EXPECT_LT(error, 5.e-8);
            EXPECT_NEAR(mass, 1, 5.e-8);
            EXPECT_NEAR(phi2, -1. / 32, 2.e-9);
            EXPECT_NEAR(radial2, 3. / 64, 2.e-9);
            check(axial, -2. / 7, {-4. / 49, 0, 0}, 5.e-8);
            check(interior, -3465. / 1280, {}, 2.e-6);
        }
    }
}

TEST(CoordGravity, DiscreteForceTorqueAndVirial) {
    std::vector<Source> points;
    visitBall(1, [&](Root const &root, coord::Bounds<3> const &leaf) {
        ref::sources<GL<2>>(root, leaf, compact, [&](Source s) {
            if (s.mass != 0)
                points.push_back(s);
        });
    });
    Vec force{}, torque{};
    double energy = 0, virial = 0, scale = 0;
    std::span<Source const> const all(points);
    for (std::size_t i = 0; i < all.size(); ++i) {
        // Distinct point pairs only. No diagonal cell energy in this identity.
        auto const &[x, m] = all[i];
        auto field = ref::direct(all.first(i), x, 1);
        field += ref::direct(all.subspan(i + 1), x, 1);
        auto const &g = field.acceleration;
        for (int j = 0; j < 3; ++j) {
            int const a = (j + 1) % 3, b = (j + 2) % 3;
            force[j] += m * g[j];
            torque[j] += m * (x[a] * g[b] - x[b] * g[a]);
        }
        scale += m * std::sqrt(dot(g, g));
        energy += 0.5 * m * field.potential;
        virial += m * dot(x, g);
    }
    ASSERT_LT(energy, 0);
    std::cout << "Discrete sources " << all.size() << " |F| " << std::sqrt(dot(force, force))
              << " |torque| " << std::sqrt(dot(torque, torque)) << " U " << energy
              << " virial - U " << virial - energy << '\n';
    EXPECT_LT(std::sqrt(dot(force, force)), 128 * eps * scale);
    EXPECT_LT(std::sqrt(dot(torque, torque)), 128 * eps * scale * 2);
    EXPECT_NEAR(virial, energy, 128 * eps * std::abs(energy));
}

}    // namespace
