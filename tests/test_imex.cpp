#include <array>
#include <cfenv>
#include <cmath>
#include <experimental/simd>
#include <limits>

#include <gtest/gtest.h>

#include "imex_runge_kutta.hpp"
#include "mms_problem.hpp"

namespace {

TEST(ImexExchange, ExchangeKeepsUnresolvedHeatSeparateFromTotalEnergy) {
    mms::Fields const initial{0.25, 0, 0, 1, 0.03125, 0, 0, 0, 1e-4};
    auto u = initial;
    double const thermal = 1e-5;
    double tau = std::pow(thermal, 1 / mms::kGamma);
    mms::ImplicitExchange const solve;
    solve(u, 0.01, &tau);
    EXPECT_DOUBLE_EQ(u[4] + u[8], initial[4] + initial[8]);
    EXPECT_DOUBLE_EQ(u[0] + u[5], initial[0] + initial[5]);
    double const work = 0.5 * (u[0] - initial[0]) * (u[0] + initial[0]);
    double const heated = thermal + (initial[8] - u[8]) - work;
    EXPECT_GT(heated, thermal);
    EXPECT_NEAR(std::pow(tau, mms::kGamma), heated, 1e-16);
}

TEST(ImexExchange, RadiationUsesUpdateSwitchOnInputAndPressureSwitchOnOutput) {
    // The raw thermal fraction lies between the two switches throughout this step.
    mms::Fields u{0.25, 0, 0, 1, 0.03225, 0, 0, 0, 0.5};
    double tau = 1;
    auto reference = u;
    reference[4] = 1.03125;
    double tauRate;
    auto const source = mms::exchange(u, &tau, &tauRate);
    EXPECT_EQ(source, mms::exchange(reference));
    EXPECT_NEAR(tauRate, (source[4] - 0.25 * source[0]) / mms::kGamma, 1e-15);
    mms::ImplicitExchange const solve;
    double stageTauRate;
    auto const stageRate = solve.stageRate(u, 1e-4, tau, stageTauRate);
    solve(reference, 1e-4);
    double exactTauRate;
    auto const exactRate = mms::exchange<double>(reference, nullptr, &exactTauRate);
    EXPECT_NEAR(stageRate[4], exactRate[4], 1e-14);
    EXPECT_NEAR(stageTauRate, exactTauRate, 1e-14);
    solve(u, 1e-4, &tau);
    EXPECT_NEAR(u[8], reference[8], 1e-14);
    EXPECT_NEAR(u[0], reference[0], 1e-14);
    EXPECT_NEAR(std::pow(tau, mms::kGamma), u[4] - 0.5 * sqr(u[0]), 1e-16);
}

TEST(ImexExchange, ExchangeSelectsThermalEnergyIndependentlyInEachLane) {
    using V = std::experimental::native_simd<double>;
    std::array<V, 9> u{};
    u[0] = 0.25;
    u[3] = 1;
    u[4] = V([](auto lane) { return lane % 2 ? 1.03125 : 0.03125; });
    u[8] = 0.5;
    V const tau([](auto lane) { return lane % 2 ? std::numeric_limits<double>::max() : 1.0; });
    V tauRate;
    std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
    auto const source = mms::exchange(u, &tau, &tauRate);
    EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
    auto const exact = mms::exchange(mms::Fields{0.25, 0, 0, 1, 1.03125, 0, 0, 0, 0.5});
    for (size_t lane = 0; lane < V::size(); ++lane) {
        EXPECT_NEAR(source[4][lane], exact[4], 1e-15);
        EXPECT_NEAR(tauRate[lane], (exact[4] - 0.25 * exact[0]) / mms::kGamma, 1e-15);
    }
}

TEST(ImexRungeKutta, Ars111AdvancesTransportBeforeImplicitDrag) {
    using RK = ImexRungeKutta<1>;
    ASSERT_EQ(RK::stageCount(), 2);
    ASSERT_EQ(ImexTransport<1>::stageCount(), 1);
    EXPECT_EQ(ImexTransport<1>::b(0), 1);
    for (int j = 0; j < 2; ++j) {
        SCOPED_TRACE(j);
        EXPECT_EQ(RK::c(j), j);
        EXPECT_EQ(RK::a(0, j), 0);
        EXPECT_EQ(RK::implicitA(0, j), 0);
        EXPECT_EQ(RK::b(j), 1 - j);
        EXPECT_EQ(RK::implicitB(j), j);
        // Global stiff accuracy makes the second stage the completed step.
        EXPECT_EQ(RK::a(1, j), RK::b(j));
        EXPECT_EQ(RK::implicitA(1, j), RK::implicitB(j));
    }
}

template <int order>
void checkOrderConditions() {
    SCOPED_TRACE(order);
    using RK = ImexRungeKutta<order>;
    constexpr int stages = RK::stageCount();
    ASSERT_EQ(ImexTransport<order>::stageCount(), stages);
    constexpr double tolerance = 2e-13;
    std::array<double, order> moments{};
    bool implicitStage = false;
    for (int i = 0; i < stages; ++i) {
        SCOPED_TRACE(i);
        implicitStage |= RK::implicitA(i, i) != 0;
        EXPECT_EQ(RK::implicitB(i), RK::b(i));
        double weight = RK::b(i);
        for (double& moment : moments) {
            moment += weight;
            weight *= RK::c(i);
        }
        for (int j = i; j < stages; ++j) {
            EXPECT_EQ(RK::a(i, j), 0);
            if (j > i) {
                EXPECT_EQ(RK::implicitA(i, j), 0);
            }
        }
    }
    EXPECT_TRUE(implicitStage);
    for (int k = 0; k < order; ++k) {
        EXPECT_NEAR(moments[k], 1.0 / (k + 1), tolerance);
    }

    // With shared b and c, all fourth-order mixed chains reduce to b A B c
    // with A and B independently taken from the two tableaux.
    for (auto const A : {RK::a, RK::implicitA}) {
        SCOPED_TRACE(A == RK::a ? "explicit" : "implicit");
        double bAc = 0, bcAc = 0, bAc2 = 0, bAExplicitC = 0, bAImplicitC = 0;
        for (int i = 0; i < stages; ++i) {
            double row = 0;
            for (int j = 0; j <= i; ++j) {
                row += A(i, j);
                double const weight = RK::b(i) * A(i, j);
                bAc += weight * RK::c(j);
                bcAc += weight * RK::c(i) * RK::c(j);
                bAc2 += weight * RK::c(j) * RK::c(j);
                for (int k = 0; k <= j; ++k) {
                    bAExplicitC += weight * RK::a(j, k) * RK::c(k);
                    bAImplicitC += weight * RK::implicitA(j, k) * RK::c(k);
                }
            }
            EXPECT_NEAR(row, RK::c(i), tolerance);
        }
        if constexpr (order >= 3) {
            EXPECT_NEAR(bAc, 1.0 / 6, tolerance);
        }
        if constexpr (order >= 4) {
            EXPECT_NEAR(bcAc, 1.0 / 8, tolerance);
            EXPECT_NEAR(bAc2, 1.0 / 12, tolerance);
            EXPECT_NEAR(bAExplicitC, 1.0 / 24, tolerance);
            EXPECT_NEAR(bAImplicitC, 1.0 / 24, tolerance);
        }
    }
}

TEST(ImexRungeKutta, ExplicitImplicitAndMixedOrderConditions) {
    checkOrderConditions<2>();
    checkOrderConditions<3>();
    checkOrderConditions<4>();
}

}    // namespace
