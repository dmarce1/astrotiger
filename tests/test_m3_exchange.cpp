#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "dg/dg_matrices.hpp"
#include "m3_transport.hpp"

namespace {

using radiation::M3;
using Gas = std::array<double, 4>;
constexpr double gammaGas = 5.0 / 3, heat = 0.01, blackbody = 0.001;

// Set the temperature scale so B(heat) = blackbody at rho = 1.
double molecularWeight() {
    auto const c = getCodeConstants();
    return std::pow(blackbody / c.aR, 0.25) * c.kB / ((gammaGas - 1) * c.amu * heat);
}

// Integrate the directional equation directly, independently of the analytic
// emission coefficients, moment contractions and the closure in the solver.
M3 integrate(auto const& intensity) {
    constexpr int n = 16;
    using Rule = dg_detail::Rule<n, Quadrature::gaussLegendre>;
    M3 result{};
    for (int i = 0; i < n; ++i) {
        double const z = Rule::nodes[i], r = std::sqrt(1 - z * z);
        for (int j = 0; j < 2 * n; ++j) {
            double const phi = std::numbers::pi * j / n;
            double const x = r * std::cos(phi), y = r * std::sin(phi);
            M3 const m{1, x, y, z, x * x, x * y, x * z, y * y, y * z, x * x * x, x * x * y,
                x * x * z, x * y * y, x * y * z, y * y * y, y * y * z};
            double const mass = Rule::weights[i] * intensity(x, y, z) / (4 * n);
            for (int f = 0; f < 16; ++f) {
                result[f] += mass * m[f];
            }
        }
    }
    return result;
}

TEST(M3Exchange, AllSixteenRatesMatchTheGrayDirectionalCollisionOperator) {
    // A positive gray angular distribution with all three dipole components.
    auto const intensity = [](double x, double y, double z) {
        return 0.002 / std::pow(1 - 0.07 * x + 0.03 * y - 0.055 * z, 4);
    };
    auto const u = integrate(intensity);
    constexpr Opacities op{3, 7, 4};
    for (double const v : {0.02, 0.12}) {
        // Exercise the small-velocity series and the analytic polar integral.
        double const b2 = 1.3125 * v * v;
        Gas const gas{v, -v / 2, v / 4, heat + b2 / 2};
        auto const doppler = [&](double x, double y, double z) {
            return (1 - v * (x - y / 2 + z / 4)) / std::sqrt(1 - b2);
        };
        // I0 = D^4 I, dOmega0 = dOmega / D^2. Jiang (2021), eqs. 2-8.
        double const J = integrate([&](double x, double y, double z) {
            return sqr(doppler(x, y, z)) * intensity(x, y, z);
        })[0];
        auto const expected = integrate([&](double x, double y, double z) {
            double const d = doppler(x, y, z);
            return (op.kappa * blackbody + (op.chi - op.kappa) * J) / (d * d * d) -
                op.chi * d * intensity(x, y, z);
        });
        for (double const ratio : {1., 4.}) {
            auto const rate =
                radiation::m3StageRate(u, gas, 1, molecularWeight(), op, gammaGas, 0, ratio, false);
            for (int f = 0; f < 16; ++f) {
                EXPECT_NEAR(rate[f] * ratio, expected[f], 2e-14) << f;
            }
        }
    }
}

TEST(M3Exchange, ImplicitStageDampsSmallOffDiagonalMoments) {
    constexpr double p = 1. / 1024, skew = 0x1p-62;
    M3 const u{3 * p, 0, 0, 0, p, 0, 0, p, 0, 0, 0, 0, 0, skew};
    Gas const gas{0, 0, 0, heat};
    for (double const chi : {1., 0x1p27}) {
        auto const rate = radiation::m3StageRate(
            u, gas, 1, 1, {0, chi, chi}, gammaGas, 1, 1, false);
        EXPECT_NEAR(rate[13] / skew, -chi / (1 + chi), 1e-14);
    }
}

TEST(M3Exchange, BackwardEulerMatchesStageRatesAndConservesWeightedTotals) {
    constexpr Opacities op{2, 5, 3};
    constexpr double dt = 0.25;
    for (bool const slab : {true, false}) {
        Gas const gas0{0.025, slab ? 0. : -0.014, slab ? 0. : 0.01, 0.012};
        M3 const u0{0.002, 0.0002, 0, 0, 0.0008, 0, 0, 0.0006, 0, 0.00012, 0, 0, 0.00004};
        double const ratio = slab ? 4 : 1;
        auto u = u0;
        auto gas = gas0;
        double tau = 0;
        radiation::solveImplicitM3(
            u, gas, 1, molecularWeight(), op, gammaGas, dt, &tau, ratio, slab);
        auto const rate =
            radiation::m3StageRate(u0, gas0, 1, molecularWeight(), op, gammaGas, dt, ratio, slab);
        auto const direct =
            radiation::m3StageRate(u, gas, 1, molecularWeight(), op, gammaGas, 0, ratio, slab);
        for (int f = 0; f < 16; ++f) {
            EXPECT_NEAR(u0[f] + dt * direct[f], u[f], 2e-14) << f;
            EXPECT_NEAR(rate[f], direct[f], 2e-14) << f;
        }
        for (int f = 0; f < 4; ++f) {
            int const rad = (f + 1) % 4;
            EXPECT_NEAR(gas[f] + ratio * u[rad], gas0[f] + ratio * u0[rad], 1e-16);
        }
        double const kinetic = (sqr(gas[0]) + sqr(gas[1]) + sqr(gas[2])) / 2;
        EXPECT_NEAR(std::pow(tau, gammaGas), gas[3] - kinetic, 1e-15);
    }
}

TEST(M3Exchange, OpticallyThickMovingBlackbodyIsStationary) {
    constexpr double x = 0.02, y = -0.015, z = 0.01;
    constexpr double b2 = x * x + y * y + z * z;
    M3 const initial = integrate([](double nx, double ny, double nz) {
        return blackbody * sqr(1 - b2) / std::pow(1 - x * nx - y * ny - z * nz, 4);
    });
    Gas const material{x, y, z, heat + b2 / 2};
    auto u = initial;
    auto gas = material;
    radiation::solveImplicitM3(u, gas, 1, molecularWeight(), {2e5, 9e5, 7e5}, gammaGas, 1);
    for (int f = 0; f < 16; ++f) {
        EXPECT_NEAR(u[f], initial[f], 1e-14) << f;
    }
    for (int f = 0; f < 4; ++f) {
        EXPECT_NEAR(gas[f], material[f], 1e-14) << f;
    }
}

TEST(M3Exchange, InvalidCubicMomentLeavesInputsUnchanged) {
    M3 u{3, 0, 0, 0, 1, 0, 0, 1, 0, 4};
    Gas gas{0, 0, 0, heat};
    auto const before = u;
    auto const material = gas;
    double tau = 0.1;
    EXPECT_THROW(radiation::solveImplicitM3(u, gas, 1, 1, {1, 1, 0}, gammaGas, 1, &tau),
        std::domain_error);
    EXPECT_EQ(u, before);
    EXPECT_EQ(gas, material);
    EXPECT_EQ(tau, 0.1);
}

}    // namespace
