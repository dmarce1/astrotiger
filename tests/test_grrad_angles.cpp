#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "grrad_angles.hpp"
#include "pn_cartesian.hpp"

namespace {
using grrad::Angles;
using grrad::Vec;

// Integrate each direction separately, independent of the paired solver.
std::vector<double> project(Angles const& grid, std::span<double const> intensity, int axis = -1) {
    std::vector<double> u(grid.fields()), m(grid.fields());
    for (std::size_t q = 0; q < grid.size(); ++q) {
        Vec const n = grid.direction(q);
        grid.basis(n, m);
        double const w = grid.weight(q) * intensity[q] * (axis < 0 ? 1 : n[axis]);
        for (std::size_t j = 0; j < m.size(); ++j) {
            u[j] += w * m[j];
        }
    }
    return u;
}

TEST(GrRadAngles, FullSphereProductQuadrature) {
    for (int l = 0; l <= 7; ++l) {
        Angles const grid(l, true, l + 2);
        EXPECT_EQ(grid.fields(), std::size_t((l + 1) * (l + 1)));
        double mass = 0;
        Vec high{};
        for (std::size_t q = 0; q < grid.size() / 2; ++q) {
            auto const opposite = q + grid.size() / 2;
            Vec const n = grid.direction(q);
            double const w = grid.weight(q);
            EXPECT_GT(w, 0.);
            EXPECT_EQ(w, grid.weight(opposite));
            EXPECT_NEAR(std::hypot(n[0], n[1], n[2]), 1., 1e-15);
            mass += 2 * w;
            for (int d = 0; d < 3; ++d) {
                EXPECT_EQ(n[d], -grid.direction(opposite)[d]);
                high[d] += 2 * w * std::pow(n[d], 2 * l + 2);
            }
        }
        EXPECT_NEAR(mass, 1., 5e-15);
        for (double x : high) {
            EXPECT_NEAR(x, 1. / (2 * l + 3), 3e-15);
        }
    }
}

TEST(GrRadAngles, IndependentCartesianComponentsMatchGrayState) {
    double const x = 2. / 7, y = -3. / 7, z = 6. / 7;
    std::array<double, 25> const expected{1, x, y, z, x * x, x * y, x * z, y * y, y * z, x * x * x,
        x * x * y, x * x * z, x * y * y, x * y * z, y * y * y, y * y * z, x * x * x * x,
        x * x * x * y, x * x * x * z, x * x * y * y, x * x * y * z, x * y * y * y, x * y * y * z,
        y * y * y * y, y * y * y * z};
    Angles const grid(4, false);
    std::array<double, 25> actual;
    grid.basis({x, y, z}, actual);
    for (std::size_t j = 0; j < expected.size(); ++j) {
        EXPECT_NEAR(actual[j], expected[j], 1e-16);
    }
}

TEST(GrRadAngles, BasisGradientsRegularAtPoles) {
    for (auto const& grid : {Angles(4, false), Angles(7, true)}) {
        std::vector<Vec> gradient(grid.fields());
        std::vector<double> m(grid.fields()), low(grid.fields()), high(grid.fields());
        for (Vec const n : {Vec{0, 0, 1}, Vec{0, 0, -1}, Vec{2. / 7, -3. / 7, 6. / 7}}) {
            grid.basis(n, m, gradient);
            for (int d = 0; d < 3; ++d) {
                double constexpr delta = 1e-6;
                auto a = n, b = n;
                a[d] -= delta;
                b[d] += delta;
                grid.basis(a, low);
                grid.basis(b, high);
                for (std::size_t i = 0; i < m.size(); ++i) {
                    double const expected = (high[i] - low[i]) / (2 * delta);
                    EXPECT_NEAR(gradient[i][d], expected, 3e-8 * (1 + std::abs(expected)));
                }
            }
        }
    }
}

TEST(GrRadAngles, PnProjectionAndFlatCartesianFlux) {
    for (int l : {0, 1, 2, 3, 4, 5, 7}) {
        SCOPED_TRACE(l);
        Angles const grid(l, true, l + 2);
        std::vector<double> u(grid.fields()), flux(grid.fields()), intensity(grid.size());
        u[0] = 1.;
        for (std::size_t i = 1; i < u.size(); ++i) {
            u[i] = .3 * std::sin(.7 * i);
        }
        grid.reconstruct(u, intensity);
        auto const moments = project(grid, intensity);
        for (std::size_t i = 0; i < u.size(); ++i) {
            EXPECT_NEAR(moments[i], u[i], 3e-14);
        }
        for (int d = 0; d < 3; ++d) {
            if (l > 0) {
                radiation::PnCartesian(l).flux(u, flux, d);
            }
            auto const projected = project(grid, intensity, d);
            for (std::size_t i = 0; i < u.size(); ++i) {
                EXPECT_NEAR(projected[i], flux[i], 3e-14);
            }
        }
    }
}

TEST(GrRadAngles, LevermoreBoostedRadiation) {
    Angles const grid(1, false, 24);
    std::array<double, 4> const u{2, .6, -.8, .3};
    double const f = std::hypot(u[1], u[2], u[3]) / u[0];
    double const chi = (3 + 4 * f * f) / (5 + 2 * std::sqrt(4 - 3 * f * f));
    std::vector<double> intensity(grid.size());
    grid.reconstruct(u, intensity);
    for (int d = 0; d < 3; ++d) {
        auto const flux = project(grid, intensity, d);
        EXPECT_NEAR(flux[0], u[1 + d], 4e-14);
        for (int j = 0; j < 3; ++j) {
            double const pressure = .5 *
                ((j == d ? 1 - chi : 0.) * u[0] +
                    (3 * chi - 1) * u[1 + d] * u[1 + j] / (u[0] * f * f));
            EXPECT_NEAR(flux[1 + j], pressure, 4e-14);
        }
    }
}

TEST(GrRadAngles, GrayPhotonEntropyRecoversAnisotropicDistributions) {
    for (int l = 1; l <= 4; ++l) {
        SCOPED_TRACE(l);
        Angles const grid(l, false, 11);
        std::vector<double> intensity(grid.size()), recovered(grid.size());
        for (std::size_t q = 0; q < grid.size(); ++q) {
            auto const [x, y, z] = grid.direction(q);
            double a = 1 - .2 * x + .11 * y - .14 * z;
            if (l >= 2)
                a += .07 * x * z + .09 * y * y;
            if (l >= 3)
                a += .11 * x * y * z - .06 * y * y * y;
            if (l >= 4)
                a += -.12 * x * x * y * y + .09 * y * y * y * z;
            intensity[q] = 2.75 / std::pow(a, 4);
        }
        auto const u = project(grid, intensity);
        for (double const scale : {1e-20, 1., 1e20}) {
            auto target = u;
            for (double& entry : target) {
                entry *= scale;
            }
            grid.reconstruct(target, recovered);
            for (std::size_t q = 0; q < grid.size(); ++q) {
                ASSERT_GT(recovered[q], 0.);
                ASSERT_NEAR(recovered[q] / scale, intensity[q], 2e-10);
            }
            auto const moments = project(grid, recovered);
            for (std::size_t i = 0; i < u.size(); ++i) {
                EXPECT_NEAR(moments[i] / scale, u[i], 2e-12);
            }
        }
    }
}

TEST(GrRadAngles, VacuumIsotropyAndStreaming) {
    for (int l = 1; l <= 4; ++l) {
        SCOPED_TRACE(l);
        Angles const grid(l, false);
        std::vector<double> u(grid.fields()), intensity(grid.size(), -1);
        grid.reconstruct(u, intensity);
        for (double v : intensity)
            EXPECT_EQ(v, 0.);
        u[0] = 1;
        if (l >= 2)
            u[4] = u[7] = 1. / 3;
        if (l >= 4) {
            u[16] = u[23] = 1. / 5;
            u[19] = 1. / 15;
        }
        grid.reconstruct(u, intensity);
        for (double v : intensity)
            EXPECT_NEAR(v, 1., 1e-14);
        std::size_t const q = grid.size() - 3;
        grid.basis(grid.direction(q), u);
        ASSERT_TRUE(grid.beam(u).has_value());
        grid.reconstruct(u, intensity);
        for (std::size_t k = 0; k < grid.size(); ++k) {
            EXPECT_NEAR(grid.weight(k) * intensity[k], k == q ? 1. : 0., 1e-15);
        }
        Vec const offGrid{1, 0, 0};
        grid.basis(offGrid, u);
        EXPECT_EQ(grid.beam(u), offGrid);
        EXPECT_THROW(grid.reconstruct(u, intensity), std::domain_error);
        if (l > 1) {
            u[4] -= .01;
            EXPECT_THROW(grid.beam(u), std::domain_error);
        }
    }
}

TEST(GrRadAngles, RejectsInvalidOrUnresolvableStates) {
    EXPECT_THROW(Angles(0, false), std::invalid_argument);
    EXPECT_THROW(Angles(5, false), std::invalid_argument);
    EXPECT_THROW(Angles(-1, true), std::invalid_argument);
    EXPECT_THROW(Angles(5, true, 6), std::invalid_argument);
    Angles const grid(2, false, 6);
    std::vector<double> u(grid.fields()), intensity(grid.size());
    EXPECT_THROW(grid.basis({1, 0, 0}, intensity), std::invalid_argument);
    EXPECT_THROW(grid.reconstruct(std::span(intensity).first(grid.fields()), intensity),
        std::invalid_argument);
    u[1] = .2;
    EXPECT_THROW(grid.reconstruct(u, intensity), std::domain_error);
    u[0] = .1;
    EXPECT_THROW(grid.reconstruct(u, intensity), std::domain_error);
    u[1] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(grid.reconstruct(u, intensity), std::domain_error);
    // An equatorial ring has Pzz=0. An even Gauss rule has no z=0 node.
    u[0] = 1;
    u[1] = 0;
    u[4] = u[7] = .5;
    EXPECT_THROW(grid.reconstruct(u, intensity), std::domain_error);
}
}    // namespace
