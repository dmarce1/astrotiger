#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "tov.hpp"

namespace {

using Position = std::array<double, 3>;

TEST(Tov, CanonicalPolytrope) {
    tov::Profile const star;
    // Einstein Toolkit TOVSolver N=1 model, G=c=M_sun=1.
    EXPECT_NEAR(star.mass(), 1.400, 0.001);
    EXPECT_NEAR(star.arealRadius(), 9.586, 0.003);
    EXPECT_NEAR(star.radius(), 8.126, 0.004);
    auto const center = star.sample({});
    EXPECT_NEAR(center.rho, tov::centralDensity, 1e-17);
    EXPECT_NEAR(center.pressure, 1.6384e-4, 1e-17);
    EXPECT_EQ(center.pressure, star.pressureAt(0));
    EXPECT_THROW(star.pressureAt(-1), std::invalid_argument);
    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(center.geometry[fo_ccz4::A + i], 0);
        EXPECT_EQ(center.geometry[fo_ccz4::P + i], 0);
    }
    double const alpha = std::sqrt(1 - 2 * star.mass() / star.arealRadius());
    double previous = center.rho;
    for (int i = 1; i <= 100; ++i) {
        double const r = star.radius() * (i / 100.);
        auto const sample = star.sample({r, 0, 0});
        EXPECT_LT(sample.rho, previous);
        previous = sample.rho;
        EXPECT_NEAR(sample.pressure, star.pressureAt(r), 2e-18);
        EXPECT_NEAR(std::exp(sample.geometry[fo_ccz4::logAlpha])
                * (1 + 2 * tov::kappa * sample.rho), alpha, 5e-15);
    }
}

TEST(Tov, SmoothSchwarzschildMatch) {
    tov::Profile const star;
    double const r = star.radius();
    auto const inner = star.sample({std::nextafter(r, 0.), 0, 0});
    auto const surface = star.sample({r, 0, 0});
    EXPECT_EQ(surface.rho, 0);
    EXPECT_EQ(star.pressureAt(r), 0);
    EXPECT_EQ(star.pressureAt(2 * r), 0);
    for (std::size_t i = 0; i < inner.geometry.size(); ++i) {
        EXPECT_NEAR(inner.geometry[i], surface.geometry[i], 3e-13) << i;
    }
    EXPECT_NEAR(r * std::exp(-surface.geometry[fo_ccz4::logPhi]), star.arealRadius(), 1e-13);
    auto const outer = star.sample({2 * r, 0, 0});
    double const z = star.mass() / (4 * r);
    EXPECT_NEAR(std::exp(outer.geometry[fo_ccz4::logAlpha]), (1 - z) / (1 + z), 2e-15);
    EXPECT_NEAR(std::exp(outer.geometry[fo_ccz4::logPhi]), 1 / ((1 + z) * (1 + z)), 2e-15);
}

TEST(Tov, HydrostaticBalanceAndEinsteinConstraints) {
    tov::Profile const star;
    for (auto const &x : {Position{}, Position{1.2, -2.8, 0.7}, Position{5, 4, 1},
             Position{-10, 3, 4}}) {
        auto const u = star.sample(x);
        double const energy = u.rho + u.pressure;
        fo_ccz4::Gradient gradient{};
        constexpr double h = 1.e-3;
        for (int k = 0; k < 3; ++k) {
            auto shifted = x;
            shifted[k] += h;
            auto const plus = star.sample(shifted);
            shifted[k] -= 2 * h;
            auto const minus = star.sample(shifted);
            for (std::size_t i = 0; i < u.geometry.size(); ++i) {
                gradient[k][i] = (plus.geometry[i] - minus.geometry[i]) / (2 * h);
            }
            EXPECT_NEAR(gradient[k][fo_ccz4::logAlpha], u.geometry[fo_ccz4::A + k], 1e-8);
            EXPECT_NEAR(gradient[k][fo_ccz4::logPhi], u.geometry[fo_ccz4::P + k], 1e-8);
            EXPECT_NEAR((plus.pressure - minus.pressure) / (2 * h),
                -(energy + u.pressure) * u.geometry[fo_ccz4::A + k], 1e-10);
        }
        auto const residual = fo_ccz4::constraints(u.geometry, gradient);
        EXPECT_NEAR(residual.hamiltonian, 16 * std::numbers::pi * energy, 3e-7);
        for (double m : residual.momentum) {
            EXPECT_NEAR(m, 0, 1e-14);
        }
    }
}

} // namespace

