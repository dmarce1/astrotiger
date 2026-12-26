#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <tuple>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "multigroup.hpp"
#include "radiation.hpp"

namespace {

using Gas = std::array<double, 4>;
using radiation::FrequencyGroup;
using radiation::MultigroupExchange;
constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr double rho = 1.25, gammaGas = 5. / 3, heat = .01, blackbody = .001;
// 15/pi^4 times the Planck integral on [0,3] and its log-frequency derivative
// at the upper edge, evaluated independently by summing exp(-n x) in the tail.
constexpr double fraction = .39301544027341906, edge = .653540347837288;

template <typename Solver>
struct Multigroup : testing::Test {
    using Moments = typename Solver::Moments;
    Constants const c = getCodeConstants();
    double const temperature = std::pow(blackbody / c.aR, .25);
    double const mu = temperature * rho * c.kB / ((gammaGas - 1) * c.amu * heat);

    static Moments isotropic(double energy) {
        Moments u{energy};
        if constexpr (u.size() >= 9) {
            u[4] = u[7] = energy / 3;
        }
        return u;
    }
};

using Solvers = testing::Types<MultigroupExchange<1>, MultigroupExchange<2>, MultigroupExchange<3>>;
TYPED_TEST_SUITE(Multigroup, Solvers);

TYPED_TEST(Multigroup, AllBandsSeeTheSameImplicitTemperature) {
    std::array<FrequencyGroup, 2> const bands{{{3 * this->temperature, 1, 3}, {infinity, 16, 0}}};
    TypeParam solver(bands);
    constexpr double ratio = 2, dt = .5;
    // Prescribe the final heat. Construct the required initial gas energy
    // from the exact backward Euler balance for each absorption coefficient.
    for (bool const equilibrium : {false, true}) {
        std::array u{this->isotropic(.002), this->isotropic(.00015)};
        Gas gas{0, 0, 0, heat};
        auto expected = u;
        for (int g = 0; g < 2; ++g) {
            double const b = blackbody * (g == 0 ? fraction : 1 - fraction);
            if (equilibrium) {
                u[g] = this->isotropic(b);
            }
            double const k = this->c.c * dt * bands[g].absorption / ratio;
            expected[g] = this->isotropic((u[g][0] + k * b) / (1 + k));
            gas[3] += ratio * (expected[g][0] - u[g][0]);
        }
        solver.solve(u, gas, rho, this->mu, gammaGas, dt, ratio, true);
        EXPECT_NEAR(gas[3], heat, 2e-15);
        for (int g = 0; g < 2; ++g) {
            for (std::size_t f = 0; f < u[g].size(); ++f) {
                EXPECT_NEAR(u[g][f], expected[g][f], 2e-15) << g << ' ' << f;
            }
        }
    }
}

TYPED_TEST(Multigroup, OpposingFluxesScatterWithoutAcceleratingGas) {
    std::array<FrequencyGroup, 3> const bands{{{1, 0, 8}, {2, 0, 8}, {infinity, 0, 0}}};
    TypeParam solver(bands);
    auto const iso = this->isotropic(.003);
    std::array u{iso, iso, iso};
    for (int g = 0; g < 3; ++g) {
        u[g][1] = g == 1 ? -.0003 : .0003;
        if constexpr (iso.size() >= 9) {
            u[g][4] = .0012;
            u[g][7] = .0009;
        }
        if constexpr (iso.size() == 16) {
            u[g][9] = .6 * u[g][1];
            u[g][12] = .2 * u[g][1];
        }
    }
    auto const initial = u;
    Gas gas{0, 0, 0, heat};
    solver.solve(u, gas, rho, this->mu, gammaGas, 1, 4, true);
    EXPECT_EQ(u[2], initial[2]);
    EXPECT_NEAR(gas[0], 0, 2e-15);
    EXPECT_NEAR(gas[3], heat, 2e-15);
    for (int g = 0; g < 2; ++g) {
        for (std::size_t f = 0; f < iso.size(); ++f) {
            EXPECT_NEAR(u[g][f] - iso[f], (initial[g][f] - iso[f]) / 3, 2e-15);
        }
    }
}

TYPED_TEST(Multigroup, MovingThermalEmissionIncludesFiniteBandEdges) {
    std::array<FrequencyGroup, 2> const bands{{{3 * this->temperature, 1, 0}, {infinity, 1, 0}}};
    TypeParam solver(bands);
    constexpr double v = 1e-5;
    Gas const gas{rho * v, 0, 0, heat + rho * v * v / 2};
    std::array rate{
        this->isotropic(blackbody * fraction), this->isotropic(blackbody * (1 - fraction))};
    solver.stageRate(rate, gas, rho, this->mu, gammaGas, 0, 1, true);
    // He et al. (2024), eq. 26. At H=0 the source restores the moving
    // equilibrium flux. The two edge contributions have opposite signs.
    for (int g = 0; g < 2; ++g) {
        double const slope = blackbody * (g == 0 ? 4 * fraction - edge : 4 * (1 - fraction) + edge);
        EXPECT_NEAR(rate[g][1] / v, slope / 3, 2e-12);
        if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
            EXPECT_NEAR(rate[g][9] / v, slope / 5, 2e-12);
            EXPECT_NEAR(rate[g][12] / v, slope / 15, 2e-12);
        }
    }
}

TYPED_TEST(Multigroup, MovingStageSatisfiesAllMomentsAndConservesWeightedTotals) {
    std::array<FrequencyGroup, 2> const bands{{{3 * this->temperature, 2, 3}, {infinity, 7, 0}}};
    TypeParam solver(bands);
    constexpr double dt = .25, ratio = 3;
    Gas const gas0{.025, -.014, .01, .012};
    std::array const initial{this->isotropic(.0012), this->isotropic(.0004)};
    auto gas = gas0;
    auto u = initial, rate = initial;
    solver.solve(u, gas, rho, this->mu, gammaGas, dt, ratio);
    solver.stageRate(rate, gas0, rho, this->mu, gammaGas, dt, ratio);
    auto direct = u;
    solver.stageRate(direct, gas, rho, this->mu, gammaGas, 0, ratio);
    for (int g = 0; g < 2; ++g) {
        for (std::size_t f = 0; f < u[g].size(); ++f) {
            EXPECT_NEAR(u[g][f], initial[g][f] + dt * direct[g][f], 2e-14) << g << ' ' << f;
            EXPECT_NEAR(rate[g][f], direct[g][f], 5e-14) << g << ' ' << f;
        }
    }
    for (int d = 0; d < 4; ++d) {
        int const f = (d + 1) % 4;
        double const delta = (u[0][f] - initial[0][f]) + (u[1][f] - initial[1][f]);
        EXPECT_NEAR(gas[d] - gas0[d], -ratio * delta / (d == 3 ? 1 : this->c.c), 1e-16);
    }
}

TYPED_TEST(Multigroup, SingleBandMatchesGrayExchange) {
    constexpr std::array<FrequencyGroup, 1> bands{{{infinity, 2, 3}}};
    TypeParam solver(bands);
    constexpr Opacities op{2, 5, 3};
    constexpr double dt = .25, ratio = 3;
    Gas gas{0, 0, 0, heat};
    std::array<typename TypeParam::Moments, 1> u{this->isotropic(.0017)};
    auto gray = u[0];
    auto material = gas;
    solver.solve(u, gas, rho, this->mu, gammaGas, dt, ratio, true);
    if constexpr (gray.size() == 4) {
        std::array<double, 4> m1{gray[1], gray[2], gray[3], gray[0]};
        solveImplicitRadiation(m1, material, rho, this->mu, op, gammaGas, dt, nullptr, ratio);
        gray = {m1[3], m1[0], m1[1], m1[2]};
    } else if constexpr (gray.size() == 9) {
        radiation::solveImplicitM2(
            gray, material, rho, this->mu, op, gammaGas, dt, nullptr, ratio, true);
    } else {
        radiation::solveImplicitM3(
            gray, material, rho, this->mu, op, gammaGas, dt, nullptr, ratio, true);
    }
    for (std::size_t f = 0; f < gray.size(); ++f) {
        EXPECT_NEAR(u[0][f], gray[f], 2e-14);
    }
    EXPECT_NEAR(gas[3], material[3], 2e-14);
}

TYPED_TEST(Multigroup, StiffAbsorptionAgainstMaterialMotion) {
    for (double scattering : {0., 1., 300.}) {
        SCOPED_TRACE(scattering);
        auto const c = getCodeConstants();
        double const beta = -0.05;
        Gas gas{beta, 0, 0, heat + 0.5 * beta * beta};
        std::array<FrequencyGroup, 2> const bands{{{1, 0, 0}, {infinity, 100, scattering}}};
        TypeParam exchange(bands);
        std::array u{this->isotropic(1e-6), this->isotropic(1e-5)};
        // A mixture of an isotropic field (20%) and a forward beam (80%).
        u[1][1] = 8e-6;
        if constexpr (std::tuple_size_v<typename TypeParam::Moments> >= 9) {
            u[1][4] = 8e-6 + 2e-6 / 3;
            u[1][7] = 2e-6 / 3;
        }
        if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
            u[1][9] = 8e-6;
        }
        auto const old = u;
        auto const gas0 = gas;
        double const mu = std::pow(1e-15 / c.aR, .25) * c.kB / ((gammaGas - 1) * c.amu * heat);
        exchange.solve(u, gas, 1, mu, gammaGas, 1, 1, true);
        EXPECT_EQ(u[0], old[0]);
        EXPECT_GT(u[1][0], std::abs(u[1][1]));
        EXPECT_LT(u[1][0], old[1][0] / 90);
        EXPECT_NEAR(gas[3] + u[1][0], gas0[3] + old[1][0], 1e-16);
        auto rate = u;
        exchange.stageRate(rate, gas, 1, mu, gammaGas, 0, 1, true);
        EXPECT_NEAR(u[1][0], old[1][0] + rate[1][0], 1e-18);
        EXPECT_NEAR(u[1][1], old[1][1] + rate[1][1], 1e-18);
    }
}

TYPED_TEST(Multigroup, FailureLeavesEveryBandAndMaterialUnchanged) {
    std::array<FrequencyGroup, 2> const bands{{{3 * this->temperature, 1, 0}, {infinity, 2, 0}}};
    TypeParam solver(bands);
    std::array u{this->isotropic(.001), this->isotropic(.002)};
    u.back()[1] = 0.004;
    Gas gas{0, 0, 0, heat};
    auto const old = u;
    auto const oldGas = gas;
    EXPECT_THROW(solver.solve(u, gas, rho, this->mu, gammaGas, .05, 1, true), std::domain_error);
    EXPECT_EQ(u, old);
    EXPECT_EQ(gas, oldGas);
}

TYPED_TEST(Multigroup, UnresolvedEquilibriumTransferCannotEraseColdGas) {
    double constexpr cold = 1e-18;
    auto const c = getCodeConstants();
    double const temperature =
        std::pow((1 + 4 * std::numeric_limits<double>::epsilon()) / c.aR, .25);
    double const mu = temperature * c.kB / ((gammaGas - 1) * c.amu * cold);
    std::array<FrequencyGroup, 1> const bands{{{infinity, 1, 0}}};
    TypeParam exchange(bands);
    std::array<typename TypeParam::Moments, 1> u{this->isotropic(1)};
    Gas gas{0, 0, 0, cold};
    exchange.solve(u, gas, 1, mu, gammaGas, 1, 1, true);
    EXPECT_DOUBLE_EQ(gas[3], cold);
    EXPECT_DOUBLE_EQ(u[0][0], 1);
}

TEST(FrequencyGroup, RejectInvalidPartitions) {
    for (auto const& groups : {std::array<FrequencyGroup, 2>{{{1, 1, 1}, {2, 1, 1}}},
             std::array<FrequencyGroup, 2>{{{0, 1, 1}, {infinity, 1, 1}}},
             std::array<FrequencyGroup, 2>{{{1, 1, 1}, {infinity, -1, 2}}},
             std::array<FrequencyGroup, 2>{{{1, 1, infinity}, {infinity, 1, 1}}}}) {
        EXPECT_THROW((void) MultigroupExchange<1>(groups), std::invalid_argument);
    }
}

}    // namespace
