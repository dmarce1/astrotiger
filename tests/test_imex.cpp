#include <array>

#include <gtest/gtest.h>

#include "imex_runge_kutta.hpp"

namespace {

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
