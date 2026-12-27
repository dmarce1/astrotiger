#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "dg/dg_matrices.hpp"
#include "m4_transport.hpp"

namespace {

using radiation::M4;
using Gas = std::array<double, 4>;
constexpr double gammaGas = 5.0 / 3, heat = 0.01, blackbody = 0.001;

// At density one and internal energy heat, aR T^4 = blackbody.
double molecularWeight() {
    auto const c = getCodeConstants();
    return std::pow(blackbody / c.aR, 0.25) * c.kB / ((gammaGas - 1) * c.amu * heat);
}

M4 ray(double x, double y, double z) {
    double const xx = x * x, yy = y * y;
    return {1, x, y, z, xx, x * y, x * z, yy, y * z, xx * x, xx * y, xx * z, x * yy, x * y * z,
        yy * y, yy * z, xx * xx, xx * x * y, xx * x * z, xx * yy, xx * y * z, x * yy * y,
        x * yy * z, yy * yy, yy * y * z};
}

// Independent angular rule for the lab-frame intensity and collision rate.
M4 integrate(auto const& intensity) {
    constexpr int n = 24;
    using Rule = dg_detail::Rule<n, Quadrature::gaussLegendre>;
    M4 result{};
    for (int i = 0; i < n; ++i) {
        double const z = Rule::nodes[i], r = std::sqrt(1 - z * z);
        for (int j = 0; j < 2 * n; ++j) {
            double const phi = std::numbers::pi * j / n;
            double const x = r * std::cos(phi), y = r * std::sin(phi);
            auto const m = ray(x, y, z);
            double const mass = Rule::weights[i] * intensity(x, y, z) / (4 * n);
            for (int f = 0; f < 25; ++f) {
                result[f] += mass * m[f];
            }
        }
    }
    return result;
}

TEST(M4Exchange, AllRatesMatchDirectionalCollisionIntegral) {
    auto const intensity = [](double x, double y, double z) {
        return 0.002 / std::pow(1 - 0.07 * x + 0.03 * y - 0.055 * z + 0.04 * x * x * y * z, 4);
    };
    auto const u = integrate(intensity);
    constexpr Opacities op{3, 7, 4};
    for (double const v : {0., 0.02, 0.12, 0.38}) {
        SCOPED_TRACE(v);
        double const b2 = 1.3125 * v * v;
        Gas const gas{v, -v / 2, v / 4, heat + b2 / 2};
        auto const doppler = [&](double x, double y, double z) {
            return (1 - v * (x - y / 2 + z / 4)) / std::sqrt(1 - b2);
        };
        // Jiang (2021), eqs. 2-8. I0 = D^4 I and dOmega0 = dOmega / D^2.
        double const J = integrate([&](double x, double y, double z) {
            return sqr(doppler(x, y, z)) * intensity(x, y, z);
        })[0];
        auto const expected = integrate([&](double x, double y, double z) {
            double const d = doppler(x, y, z);
            return (op.kappa * blackbody + (op.chi - op.kappa) * J) / (d * d * d) -
                op.chi * d * intensity(x, y, z);
        });
        auto const rate =
            radiation::m4StageRate(u, gas, 1, molecularWeight(), op, gammaGas, 0, 4, false);
        for (int f = 0; f < 25; ++f) {
            EXPECT_NEAR(4 * rate[f], expected[f], 2e-14) << f;
        }
    }
}

TEST(M4Exchange, ImplicitStageMatchesBackwardEulerAndConservesWeightedTotals) {
    constexpr Opacities op{2, 5, 3};
    constexpr double dt = 0.25;
    constexpr double e = 0.003;
    constexpr M4 u0{e, 0, 0, 0, e / 3, 0, 0, e / 3, 0, 0, 0, 0, 0, 0, 0, 0, e / 5, 0, 0, e / 15, 0,
        0, 0, e / 5};
    for (bool const slab : {true, false}) {
        Gas const gas0{0.025, slab ? 0. : -0.014, slab ? 0. : 0.01, 0.012};
        double const ratio = slab ? 4 : 1;
        auto u = u0;
        auto gas = gas0;
        double tau = 0;
        radiation::solveImplicitM4(
            u, gas, 1, molecularWeight(), op, gammaGas, dt, &tau, ratio, slab);
        auto const rate =
            radiation::m4StageRate(u0, gas0, 1, molecularWeight(), op, gammaGas, dt, ratio, slab);
        auto const direct =
            radiation::m4StageRate(u, gas, 1, molecularWeight(), op, gammaGas, 0, ratio, slab);
        for (int f = 0; f < 25; ++f) {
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

TEST(M4Exchange, MovingBlackbodyIsStationary) {
    constexpr double x = 0.02, y = -0.015, z = 0.01;
    constexpr double b2 = x * x + y * y + z * z;
    auto const initial = integrate([](double nx, double ny, double nz) {
        return blackbody * sqr(1 - b2) / std::pow(1 - x * nx - y * ny - z * nz, 4);
    });
    Gas const material{x, y, z, heat + b2 / 2};
    auto u = initial;
    auto gas = material;
    radiation::solveImplicitM4(u, gas, 1, molecularWeight(), {2e5, 9e5, 7e5}, gammaGas, 1);
    for (int f = 0; f < 25; ++f) {
        EXPECT_NEAR(u[f], initial[f], 1e-14) << f;
    }
    for (int f = 0; f < 4; ++f) {
        EXPECT_NEAR(gas[f], material[f], 1e-14) << f;
    }
}

TEST(M4Exchange, InvalidFourthMomentLeavesInputsUnchanged) {
    M4 u{3, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 4};
    Gas gas{0, 0, 0, heat};
    auto const before = u;
    auto const material = gas;
    double tau = 0.1;
    EXPECT_THROW(
        radiation::solveImplicitM4(u, gas, 1, 1, {1, 1, 0}, gammaGas, 1, &tau), std::domain_error);
    EXPECT_EQ(u, before);
    EXPECT_EQ(gas, material);
    EXPECT_EQ(tau, 0.1);
}

TEST(M4Transport, ObliqueStreamingAndScatteringAcrossPeriodicSeams) {
    std::array<M4, 27> initial{}, next;
    constexpr std::array n{2. / 7, -3. / 7, 6. / 7};
    initial[0] = ray(n[0], n[1], n[2]);
    constexpr M4 isotropic{1, 0, 0, 0, 1. / 3, 0, 0, 1. / 3, 0, 0, 0, 0, 0, 0, 0, 0, 1. / 5, 0, 0,
        1. / 15, 0, 0, 0, 1. / 5};
    // Courant number 1/4 in each axis, scattering optical depth one.
    radiation::transportM4(initial, next, {3, 3, 3}, 1, .5, 4, 2);
    std::array<double, 27> weight{.25};
    for (int d = 0, stride = 1; d < 3; ++d, stride *= 3) {
        weight[stride] = (1 + n[d]) / 8;
        weight[2 * stride] = (1 - n[d]) / 8;
    }
    for (int i = 0; i < 27; ++i) {
        for (int f = 0; f < 25; ++f) {
            EXPECT_NEAR(next[i][f], weight[i] * (initial[0][f] + isotropic[f]) / 2, 1e-15)
                << i << " " << f;
        }
    }
}

}    // namespace
