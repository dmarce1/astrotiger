#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "linear_gr_valencia.hpp"

namespace linear_gr::hydro {
namespace {

    TEST(LinearGrValencia, CovariantStressFromFourVelocity) {
        Tensor const h{0.04, 0.05, -0.03, 0.01, 0.02, 0.01, 0, -0.01, 0.01, -0.03};
        linear_gr::State g;
        g.h = reverseTrace(h);
        double const gamma = 1.5;
        valencia::Primitive const v{0.5, {0.2, -0.3, 0.1}, 0.125};
        auto const u = fromPrimitive(g, v, gamma);
        auto const adm = slice(u.geometry);
        valencia::Point const gas(adm, u.fluid, gamma);
        auto const actual = stress(adm, gas);

        // Construct the spacetime metric and lower u^mu independently of the
        // Eulerian energy and momentum used to source the wave equations.
        Tensor metric{};
        double v2 = 0;
        metric[0] = -gas.lapse * gas.lapse;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                int const f = index(i + 1, j + 1);
                double const gij = (i == j ? 1.0 : 0.0) + h[f];
                EXPECT_NEAR(gas.metric.g[i][j] / gas.phi2, gij, 1.e-14);
                metric[f] = gij;
                metric[i + 1] += gij * adm[fo_ccz4::beta + j];
                v2 += gij * v.velocity[i] * v.velocity[j];
            }
            metric[0] += metric[i + 1] * adm[fo_ccz4::beta + i];
        }
        double const w = 1 / std::sqrt(1 - v2);
        std::array<double, 4> upper{}, lower{};
        upper[0] = w / gas.lapse;
        for (int i = 0; i < 3; ++i) {
            upper[i + 1] = w * v.velocity[i] - upper[0] * adm[fo_ccz4::beta + i];
        }
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                lower[i] += metric[index(i, j)] * upper[j];
            }
        }
        double const rhoH = v.rho + gamma * v.pressure / (gamma - 1);
        for (int i = 0; i < 4; ++i) {
            for (int j = i; j < 4; ++j) {
                int const f = index(i, j);
                EXPECT_NEAR(actual[f], rhoH * lower[i] * lower[j] + v.pressure * metric[f], 1.e-13);
            }
        }
    }

    TEST(LinearGrValencia, ExtremeCovariantStress) {
        // All three Gamma=2 states have E = 3/2 in units of 2^1023.
        // Independently contract T_ab = (rho + 2p) u_a u_b + p g_ab.
        constexpr double unit = 0x1p1023;
        auto check = [](double rho, double p, double v, double lapse, double shift,
                         double tt, double tx, double xx) {
            auto g = fo_ccz4::minkowski();
            g[fo_ccz4::logAlpha] = std::log(lapse);
            g[fo_ccz4::beta] = shift;
            auto const u = valencia::fromPrimitive(g, {rho * unit, {v, 0, 0}, p * unit}, 2.);
            valencia::Point const gas(g, u, 2.);
            auto const t = stress(g, gas);
            Tensor const expected{tt, tx, 0, 0, xx, 0, 0, p, 0, p};
            for (int f = 0; f < 10; ++f) {
                EXPECT_NEAR(t[f] / unit, expected[f], 2.e-13) << f;
            }
            Parameters params;
            params.background = t;
            EXPECT_EQ(source(g, gas, params), Tensor{});
        };
        // Respectively overflow E+p, alpha^2 E, and -alpha S_x + T_tx.
        check(11./32, 1., 0.25, 1., 0., 1.5, -0.625, 37./32);
        check(13./16, 0.25, 0.5, 1.25, 0.5, 91./64, -0.75, 11./16);
        check(17./64, 0.25, 0.75, 1., 0.25, 943./1024, -257./256, 79./64);
    }

    TEST(LinearGrValencia, ExtremePeriodicPerturbation) {
        // alpha=9/8, E=51/32. T_tt=4131/2048 exceeds the range, while
        // T_tt minus the reference 4080/2048 fits even after applying 16 pi.
        constexpr double unit = 0x1p1023;
        linear_gr::State g;
        g.h = reverseTrace({1 - 81./64});
        auto const u = fromPrimitive(g, {35./32 * unit, {}, 0.5 * unit}, 2.);
        Parameters p{.gamma = 2.};
        p.background = stressEnergy(255./128 * unit, {},
            {0.5 * unit, 0, 0, 0.5 * unit, 0, 0.5 * unit});
        std::array<valencia::Conserved, 1> flux;
        auto const rate = Coupled::rhs<1>(u, {}, p, flux);
        EXPECT_NEAR(rate.geometry.pi[0] / unit, coupling * (51./2048), 2.e-13);
        EXPECT_EQ(rate.fluid, valencia::Conserved{});
    }

    TEST(LinearGrValencia, ExtremeLapseGradient) {
        constexpr double unit = 0x1p1023;
        auto g = fo_ccz4::minkowski();
        g[fo_ccz4::logAlpha] = std::log(1.125);
        g[fo_ccz4::A] = 0.125;
        auto const u = valencia::fromPrimitive(g, {unit, {}, 0.875 * unit}, 2.);
        auto const rate = valencia::sources(g, valencia::Point(g, u, 2.));
        EXPECT_NEAR(rate[0] / unit, -1.125 * 1.875 * 0.125, 1.e-14);
        EXPECT_EQ(rate[1], 0.);
        EXPECT_EQ(rate[2], 0.);
    }

    TEST(LinearGrValencia, LapseShiftExtrinsicCurvatureAndFeedback) {
        // Minkowski metric at this point, with nonzero first derivatives.
        linear_gr::State g;
        Tensor dx{}, dz{}, dt{};
        dx[index(0, 0)] = -0.0625;
        dx[index(0, 2)] = 0.125;
        dx[index(1, 1)] = 0.25;
        dx[index(2, 2)] = -0.25;
        dz[index(0, 3)] = 0.0625;
        dt[index(1, 2)] = 0.25;
        dt[index(3, 3)] = 0.375;
        g.phi[0] = reverseTrace(dx);
        g.phi[2] = reverseTrace(dz);
        g.pi = reverseTrace(dt);

        auto const adm = slice(g);
        EXPECT_NEAR(adm[fo_ccz4::A], 0.03125, 1.e-15);
        EXPECT_NEAR(adm[fo_ccz4::B(0, 1)], 0.125, 1.e-15);
        EXPECT_NEAR(adm[fo_ccz4::D(0, 0, 0)] - adm[fo_ccz4::P], 0.125, 1.e-15);
        EXPECT_NEAR(adm[fo_ccz4::at(0, 1)], -0.0625, 1.e-15);
        EXPECT_NEAR(adm[fo_ccz4::K], -0.125, 1.e-15);

        Parameters p;
        p.gamma = 1.5;
        p.background[index(0, 0)] = 0.125;
        p.background[index(1, 1)] = 0.0625;
        auto const u = fromPrimitive(g, {0.5, {}, 0.125}, p.gamma);
        std::array<valencia::Conserved, 3> flux{};
        auto const rate = Coupled::rhs<3>(u, {}, p, flux);
        // Rest gas has E = rho + p/(gamma-1) = 0.75. The spatial metric
        // gradient is trace-free, so only the lapse drives the momentum.
        EXPECT_NEAR(rate.fluid[0], -0.75 * 0.03125, 1.e-14);
        EXPECT_NEAR(rate.fluid[valencia::tau], -0.125 * 0.125, 1.e-14);
        EXPECT_EQ(rate.fluid[valencia::mass], 0);
        EXPECT_EQ(rate.geometry.h, g.pi);
        for (int i = 0; i < 4; ++i) {
            int const f = index(i, i);
            double const value = i == 0 ? 0.75 : 0.125;
            EXPECT_NEAR(rate.geometry.pi[f], coupling * (value - p.background[f]), 1.e-12);
            if (i > 0) {
                EXPECT_NEAR(flux[i - 1][i - 1], 0.125, 1.e-14);
            }
        }
    }

    TEST(LinearGrValencia, VacuumAndInvalidSlices) {
        Parameters p;
        auto const u = fromPrimitive({}, {}, p.gamma);
        std::array<valencia::Conserved, 3> flux{};
        auto const rate = Coupled::rhs<3>(u, {}, p, flux);
        EXPECT_THROW(Coupled::maxSpeed(u, 3, p), std::invalid_argument);
        EXPECT_EQ(rate.geometry.pi, Tensor{});
        EXPECT_EQ(rate.fluid, valencia::Conserved{});
        for (auto const &f : flux) {
            EXPECT_EQ(f, valencia::Conserved{});
        }
        for (int i : {0, 1}) {
            Tensor h{};
            h[index(i, i)] = i == 0 ? 4 : -2;
            linear_gr::State g;
            g.h = reverseTrace(h);
            EXPECT_THROW(fromPrimitive(g, {1, {}, 0.125}, p.gamma), std::exception);
        }
    }

    template <int N>
    void checkFeedback() {
        Parameters p;
        p.background = periodicBackground(p.gamma);
        Dg<1, N> grid(12, p);
        grid.initialize([&](auto const &x) { return periodicGas(x[0], p.gamma); });
        double initialMass = 0;
        grid.forEachNode([&](auto const &, State const &u, double w) {
            initialMass += w * u.fluid[valencia::mass];
            EXPECT_EQ(u.geometry.pi, Tensor{});
            EXPECT_EQ(u.geometry.h[1], 0);
            EXPECT_EQ(u.fluid[0], 0);
        });
        double const dt = grid.stableStep(0.3);
        for (int step = 0; step < 5; ++step) {
            grid.step(dt);
        }
        // The pressure is initially constant. Attraction toward x=0 creates
        // negative S_x for x in (0,1/2), sourcing positive hbar_tx there.
        double mass = 0, momentum = 0, htx = 0;
        grid.forEachNode([&](auto const &x, State const &u, double w) {
            double const weight = w * std::sin(2 * std::numbers::pi * x[0]);
            mass += w * u.fluid[valencia::mass];
            momentum += weight * u.fluid[0];
            htx += weight * u.geometry.h[1];
        });
        EXPECT_NEAR(mass, initialMass, 2.e-17);
        EXPECT_LT(momentum, -1.e-11);
        EXPECT_GT(htx, 1.e-14);
        EXPECT_EQ(grid.statistics().limitedCells, 0u);
        EXPECT_EQ(grid.statistics().atmosphereResets, 0u);
    }

    TEST(LinearGrValencia, InfallSourcesShiftAndConservesBaryons) {
        checkFeedback<1>();
        checkFeedback<2>();
        checkFeedback<3>();
        checkFeedback<4>();
    }

    TEST(LinearGrValencia, CompensatedGasIsStationaryInThreeDimensions) {
        Parameters p;
        auto const u = fromPrimitive({}, {1.e-3, {0.125, -0.03, 0.06}, 1.e-4}, p.gamma);
        auto const adm = slice(u.geometry);
        p.background = stress(adm, valencia::Point(adm, u.fluid, p.gamma));
        Dg<3, 2> grid(2, p);
        grid.initialize([&](auto const &) { return u; });
        grid.step(grid.stableStep(0.3));
        grid.forEachNode([&](auto const &, State const &v, double) {
            for (std::size_t i = 0; i < u.size(); ++i) {
                EXPECT_EQ(v[i], u[i]);
            }
        });
    }

    TEST(LinearGrValencia, LimitedSubcellsRetainBackreaction) {
        Parameters p;
        Dg<2, 3> grid(4, p);
        grid.initialize([&](auto const &x) {
            double const rho = x[1] < 0.5 ? 1.e-3 : 2.e-4;
            return fromPrimitive({}, {rho, {}, 0.1 * rho}, p.gamma);
        });
        double mass = 0;
        grid.forEachNode([&](auto const &, State const &u, double w) {
            mass += w * u.fluid[valencia::mass];
        });
        grid.step(0.001);
        EXPECT_GT(grid.statistics().limitedCells, 0u);
        grid.forEachNode([&](auto const &, State const &u, double w) {
            mass -= w * u.fluid[valencia::mass];
            EXPECT_GT(u.geometry.pi[0], 0);
        });
        EXPECT_NEAR(mass, 0, 1.e-17);
    }

    TEST(LinearGrValencia, FrozenSliceOmitsTimeDerivative) {
        Parameters p;
        p.fixedMetric = true;
        linear_gr::State g;
        g.pi[0] = 0.01;
        auto const u = fromPrimitive(g, {1.e-3, {}, 1.e-4}, p.gamma);
        std::array<valencia::Conserved, 1> flux{};
        auto const rate = Coupled::rhs<1>(u, {}, p, flux);
        EXPECT_EQ(rate.fluid, valencia::Conserved{});
        EXPECT_EQ(rate.geometry.h, Tensor{});
        EXPECT_EQ(rate.geometry.pi, Tensor{});
    }

    TEST(LinearGrValencia, CowlingAndAtmosphereUsePhysicalMetric) {
        Parameters p;
        p.fixedMetric = true;
        p.atmosphere = {1.e-7, 1.e-8, 10, 0};
        Dg<1, 3> grid(4, p);
        grid.initialize([&](auto const &x) {
            auto u = periodicGas(x[0], p.gamma);
            u.fluid = {};
            return u;
        });
        EXPECT_GT(grid.statistics().massChange, 0);
        grid.step(0.001);
        grid.forEachNode([&](auto const &x, State const &v, double) {
            auto const initial = periodicGas(x[0], p.gamma);
            EXPECT_EQ(v.geometry.h, initial.geometry.h);
            EXPECT_EQ(v.geometry.pi, initial.geometry.pi);
            EXPECT_EQ(v.geometry.phi, initial.geometry.phi);
            auto const adm = slice(v.geometry);
            valencia::Point const gas(adm, v.fluid, p.gamma);
            EXPECT_NEAR(gas.primitive.rho, 1.e-7, 1.e-19);
        });
    }

    // With T and h both O(epsilon), the difference between covariant
    // and flat stress conservation drives the gauge at O(epsilon^2).
    double harmonicNorm(double rho) {
        Parameters p;
        p.background = periodicBackground(p.gamma, rho);
        Dg<1, 4> grid(24, p);
        grid.initialize([&](auto const &x) { return periodicGas(x[0], p.gamma, rho); });
        for (int step = 0; step < 96; ++step) {
            grid.step(0.25 / 96);
        }
        double norm = 0;
        grid.forEachNodeWithGradient([&](auto const &, State const &u, double w,
                                        Gradient const &du) {
            auto const residual = constraints(u.geometry, du);
            for (double c : residual.harmonic) {
                norm += w * c * c;
            }
        });
        return std::sqrt(norm);
    }

    TEST(LinearGrValencia, HarmonicResidualIsSecondOrderInFieldStrength) {
        double const residual = harmonicNorm(1.e-3);
        EXPECT_GT(residual, 0);
        EXPECT_LT(residual, 3.e-7);
        EXPECT_NEAR(harmonicNorm(5.e-4) / residual, 0.25, 0.01);
    }

}    // namespace
}    // namespace linear_gr::hydro
