#include <array>
#include <cstddef>
#include <numbers>

#include <gtest/gtest.h>

#include "linear_gr.hpp"

namespace linear_gr {
namespace {

    TEST(LinearGr, SymmetricPackingAndMinkowskiTraceReversal) {
        Tensor h{};
        for (int mu = 0; mu < 4; ++mu) {
            for (int nu = mu; nu < 4; ++nu) {
                auto const slot = index(mu, nu);
                ASSERT_LT(static_cast<std::size_t>(slot), h.size());
                EXPECT_EQ(slot, index(nu, mu));
                ASSERT_EQ(h[slot], 0);
                h[slot] = 1 + 4 * mu + nu;
            }
        }
        // The diagonal is (1, 6, 11, 16), so the spacetime trace is 32.
        auto expected = h;
        expected[index(0, 0)] = 17;
        for (int i = 1; i < 4; ++i) {
            expected[index(i, i)] -= 16;
        }
        EXPECT_EQ(reverseTrace(h), expected);
        EXPECT_EQ(reverseTrace(expected), h);
    }

    TEST(LinearGr, ObliqueVacuumWave) {
        // F = cos(s) + 2 sin(s), s = x + 2y + 2z - 3t, evaluated at s = 0.
        // Mix a transverse cross polarization and a residual harmonic gauge wave.
        constexpr std::array<int, 4> k{-3, 1, 2, 2}, e{0, 2, -1, 0}, f{0, 2, 4, -5};
        State u{}, exact{};
        Gradient du{};
        for (int m = 0; m < 4; ++m) {
            for (int n = m; n < 4; ++n) {
                auto const a = index(m, n);
                double const amplitude = e[m] * f[n] + f[m] * e[n] + k[m] * k[n];
                u.h[a] = amplitude;
                exact.h[a] = u.pi[a] = -6 * amplitude;
                exact.pi[a] = -9 * amplitude;
                for (int i = 0; i < 3; ++i) {
                    double const ki = k[i + 1];
                    du[i].h[a] = u.phi[i][a] = 2 * ki * amplitude;
                    exact.phi[i][a] = du[i].pi[a] = 3 * ki * amplitude;
                    for (int j = 0; j < 3; ++j) {
                        du[i].phi[j][a] = -ki * k[j + 1] * amplitude;
                    }
                }
            }
        }
        auto const rate = rhs(u, du);
        EXPECT_EQ(rate.h, exact.h);
        EXPECT_EQ(rate.pi, exact.pi);
        EXPECT_EQ(rate.phi, exact.phi);
        auto const c = constraints(u, du);
        EXPECT_EQ(c.harmonic, Constraints{}.harmonic);
        EXPECT_EQ(c.harmonicRate, Constraints{}.harmonicRate);
        EXPECT_EQ(c.reduction, Constraints{}.reduction);
    }

    TEST(LinearGr, ExtremeStaticSourceBalance) {
        // Each derivative is finite. Their sum cancels the oversized 16 pi T_tt.
        Tensor t{0x1p1019};
        Gradient du{};
        du[0].phi[0][0] = du[1].phi[1][0] = -(coupling / 2) * t[0];
        EXPECT_EQ(rhs({}, du, t).pi, Tensor{});
        EXPECT_EQ(constraints({}, du, t).harmonicRate, Constraints{}.harmonicRate);
    }

    TEST(LinearGr, StaticDustPoissonLimit) {
        // hbar_00 = 4U, laplacian U = -4 pi rho. Both h_00 and h_ii equal 2U.
        State u{};
        Gradient du{};
        Tensor stress{};
        auto const tt = index(0, 0);
        u.h[tt] = 0.125;
        stress[tt] = 0.25;
        du[0].phi[0][tt] = -4 * std::numbers::pi;
        auto const metric = reverseTrace(u.h);
        for (int i = 0; i < 4; ++i) {
            EXPECT_EQ(metric[index(i, i)], 0.0625);
        }
        EXPECT_EQ(rhs(u, du, stress).pi, Tensor{});
        EXPECT_EQ(constraints(u, du, stress).harmonicRate, Constraints{}.harmonicRate);
    }

    TEST(LinearGr, CovariantStressAndConstraintDefects) {
        // Moving dust with T_00 = 1, T_0i = -v_i. Zero metric data violate the constraints.
        constexpr std::array<double, 4> v{-1, 0.5, -0.25, 0.125};
        Tensor stress{};
        for (int m = 0; m < 4; ++m) {
            for (int n = m; n < 4; ++n) {
                stress[index(m, n)] = v[m] * v[n];
            }
        }
        EXPECT_EQ(stressEnergy(
                      1, {0.5, -0.25, 0.125}, {0.25, -0.125, 0.0625, 0.0625, -0.03125, 0.015625}),
            stress);
        auto const rate = rhs({}, {}, stress);
        auto const c = constraints({}, {}, stress);
        for (std::size_t a = 0; a < stress.size(); ++a) {
            EXPECT_DOUBLE_EQ(rate.pi[a], 16 * std::numbers::pi * stress[a]);
        }
        for (int n = 0; n < 4; ++n) {
            EXPECT_DOUBLE_EQ(c.harmonicRate[n], 16 * std::numbers::pi * v[n]);
        }
        State u{};
        Gradient du{};
        u.pi[index(0, 2)] = 5;
        u.phi[2][index(3, 2)] = 2;
        du[2].h[index(3, 2)] = 1;
        du[0].pi[index(1, 2)] = 7;
        auto const defect = constraints(u, du);
        EXPECT_EQ(defect.harmonic[2], -3);
        EXPECT_EQ(defect.harmonicRate[2], 7);
        EXPECT_EQ(defect.reduction[2][index(3, 2)], 1);
    }

    TEST(LinearGr, UpwindLightConesAndStationaryJumps) {
        for (int axis = 0; axis < 3; ++axis) {
            for (int speed : {-1, 1}) {
                State left{}, right{}, expected{};
                for (std::size_t a = 0; a < left.h.size(); ++a) {
                    double const jump = 1 + static_cast<double>(a);
                    left.pi[a] = 3;
                    right.pi[a] = 3 + jump;
                    right.phi[axis][a] = -speed * jump;
                    right.h[a] = 2 * jump;
                    right.phi[(axis + 1) % 3][a] = 4 * jump;
                    expected.pi[a] = speed * jump;
                    expected.phi[axis][a] = -jump;
                }
                auto const split = fluctuations(left, right, axis);
                auto const &incoming = speed < 0 ? split.left : split.right;
                auto const &other = speed < 0 ? split.right : split.left;
                EXPECT_EQ(incoming.h, Tensor{});
                EXPECT_EQ(incoming.pi, expected.pi);
                EXPECT_EQ(incoming.phi, expected.phi);
                EXPECT_EQ(other.h, Tensor{});
                EXPECT_EQ(other.pi, Tensor{});
                EXPECT_EQ(other.phi, State{}.phi);
            }
        }
    }

}    // namespace
}    // namespace linear_gr
