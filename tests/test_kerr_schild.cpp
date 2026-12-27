#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "kerr_schild.hpp"

namespace fo_ccz4::kerr_schild {
namespace {

TEST(KerrSchild, SchwarzschildHorizonOnPositiveXAxis) {
    auto const data = sample({2., 0., 0.}, 0.);
    auto const &u = data.state;
    double const alpha = 1 / std::sqrt(2.);
    double const phi2 = std::cbrt(0.5);
    double const trace = 5 * alpha / 8;
    EXPECT_NEAR(std::exp(u[logAlpha]), alpha, 2e-14);
    EXPECT_NEAR(std::exp(2 * u[logPhi]), phi2, 2e-14);
    EXPECT_NEAR(u[beta], 0.5, 2e-14);
    EXPECT_NEAR(u[metric(0, 0)], 2 * phi2, 2e-14);
    EXPECT_NEAR(u[metric(1, 1)], phi2, 2e-14);
    EXPECT_NEAR(u[K], trace, 2e-14);
    EXPECT_NEAR(u[at(0, 0)], phi2 * (-0.75 * alpha - 2 * trace / 3), 2e-14);
    EXPECT_NEAR(u[at(1, 1)], phi2 * (0.5 * alpha - trace / 3), 2e-14);
    EXPECT_NEAR(u[A], 1. / 8, 2e-14);
    EXPECT_NEAR(u[P], 1. / 24, 2e-14);
    EXPECT_NEAR(u[B(0, 0)], -1. / 8, 2e-14);
    EXPECT_NEAR(u[B(1, 1)], 1. / 4, 2e-14);
    EXPECT_NEAR(u[D(0, 0, 0)], -phi2 / 6, 2e-14);
    EXPECT_NEAR(u[D(1, 0, 1)], phi2 / 4, 2e-14);
    EXPECT_NEAR(data.slicing.k0, trace - 1. / 32, 2e-14);
}

TEST(KerrSchild, EquatorialFrameDraggingHasIngoingSign) {
    for (double const spin : std::array{-0.8, 0.8}) {
        auto const u = sample({2., 0., 0.}, spin).state;
        double const r = std::sqrt(4 - spin * spin);
        double const phi2 = std::exp(2 * u[logPhi]);
        EXPECT_NEAR(u[beta], r / (r + 2), 2e-14);
        EXPECT_NEAR(u[beta + 1], -spin / (r + 2), 2e-14);
        EXPECT_NEAR(u[beta + 2], 0., 2e-14);
        EXPECT_NEAR(u[metric(0, 1)] / phi2, -spin / 2, 2e-14);
        EXPECT_NEAR(std::exp(2 * u[logAlpha]), r / (r + 2), 2e-14);
    }
}

void checkStationary(Vector const &x, double spin) {
    SCOPED_TRACE(::testing::Message() << "spin=" << spin << " x=" << x[0]
        << "," << x[1] << "," << x[2]);
    auto const data = sample(x, spin);
    auto const &u = data.state;
    Gradient gradient{};
    constexpr double h = 0.002;
    constexpr std::array coefficients{45., -9., 1.};
    double shiftLapse = 0;
    for (int k = 0; k < 3; ++k) {
        // Sixth-order centered differentiation of independently sampled data.
        double dk0 = 0;
        for (int j = 0; j < 3; ++j) {
            auto plus = x, minus = x;
            plus[k] += (j + 1) * h;
            minus[k] -= (j + 1) * h;
            auto const hi = sample(plus, spin), lo = sample(minus, spin);
            double const scale = coefficients[j] / (60 * h);
            dk0 += scale * (hi.slicing.k0 - lo.slicing.k0);
            for (std::size_t f = 0; f < u.size(); ++f) {
                gradient[k][f] += scale * (hi.state[f] - lo.state[f]);
            }
        }
        EXPECT_NEAR(data.slicing.dK0[k], dk0, 2e-10);
        EXPECT_NEAR(u[A + k], gradient[k][logAlpha], 2e-10);
        EXPECT_NEAR(u[P + k], gradient[k][logPhi], 2e-10);
        shiftLapse += u[beta + k] * gradient[k][logAlpha];
        for (int i = 0; i < 3; ++i) {
            EXPECT_NEAR(u[B(k, i)], gradient[k][beta + i], 2e-10);
            for (int j = i; j < 3; ++j) {
                EXPECT_NEAR(2 * u[D(k, i, j)], gradient[k][metric(i, j)], 2e-10);
            }
        }
    }
    EXPECT_NEAR(data.slicing.k0, u[K] - 0.5 * shiftLapse, 2e-10);
    auto const residual = constraints(u, gradient);
    EXPECT_NEAR(residual.hamiltonian, 0., 2e-9);
    for (double const value : residual.momentum) {
        EXPECT_NEAR(value, 0., 2e-9);
    }
    auto const rate = stationaryRhs(u, gradient, data.slicing);
    for (std::size_t f = 0; f < u.size(); ++f) {
        EXPECT_NEAR(rate[f], 0., 2e-9) << "field " << f;
    }
}

TEST(KerrSchild, StationaryVacuumEquationsAcrossHorizon) {
    EXPECT_FALSE(gauge().harmonic);
    checkStationary({1.2, -0.7, 0.5}, 0.);
    checkStationary({2., 0., 0.}, 0.);
    checkStationary({1.1, 0.6, -0.8}, 0.65);
    checkStationary({1., 1., 1.}, 0.9);
    checkStationary({-2.4, 1.1, 0.7}, -0.85);
    checkStationary({0., 0., 3.}, 0.8);
}

TEST(KerrSchild, InvalidAndSingularData) {
    EXPECT_THROW(sample({}, 0.), std::domain_error);
    EXPECT_THROW(sample({0.9, 0., 0.}, 0.9), std::domain_error);
    EXPECT_THROW(sample({0., 0., std::numeric_limits<double>::infinity()}, 0.), std::domain_error);
    EXPECT_THROW(sample({1., 1., 1.}, 1.1), std::invalid_argument);
}

} // namespace
} // namespace fo_ccz4::kerr_schild
