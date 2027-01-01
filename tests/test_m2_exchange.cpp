#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "m2_exchange.hpp"
#include "m2_state.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "m4_transport.hpp"

namespace {

constexpr int width = 4;
constexpr double gammaGas = 5.0 / 3;

template <int order>
using Grid = HyperSubgrid<double, 1, width, order, ImexTransport<order>, M2State>;

TEST(M2Exchange, RejectNonfiniteMaterialBeforeRateOrNoOp) {
    constexpr double inf = std::numeric_limits<double>::infinity();
    radiation::M2 const initial{3., 0., 0., 0., 1., 0., 0., 1.};
    std::array<double, 4> const gas{0., 0., 0., 1.};
    auto const check = [&](double rho, double mu, double gamma, Opacities op, double dt) {
        auto u = initial;
        auto material = gas;
        EXPECT_THROW(radiation::m2StageRate(u, material, rho, mu, op, gamma, dt, 1., true),
            std::invalid_argument);
        EXPECT_THROW(radiation::solveImplicitM2(
                         u, material, rho, mu, op, gamma, dt, nullptr, 1., true),
            std::invalid_argument);
        EXPECT_EQ(u, initial);
        EXPECT_EQ(material, gas);
    };
    check(inf, 1, 2, {}, 0);
    check(1, inf, 2, {}, 0);
    check(1, 1, inf, {}, 0);
    check(1, 1, 2, {}, inf);
    check(1, 1, 2, {inf, 1., 0.}, 0);
    check(1, 1, 2, {0., inf, 0.}, 0);
}

// At rest the temperature depends on mu times the specific internal
// energy. Reciprocal powers of two preserve it exactly, including where
// the individual fourth powers are outside the range of a double.
TEST(M2Exchange, FiniteEmissionAtExtremeTemperatureScales) {
    struct RestoreUnits {
        double const previous = getUnits().code2cm();
        ~RestoreUnits() {
            setLengthScale(previous);
        }
    } restore;
    setLengthScale(1);
    auto const check = [](auto const& u, auto stage) {
        auto const rate = [&](double mu, double dt) {
            return stage(u, {0., 0., 0., 1. / mu}, 1., mu, {1., 1., 0.}, 2., dt, 1., true);
        };
        auto const reference = rate(1., 0.);
        for (double const mu : {0x1p230, 0x1p300, 0x1p-320}) {
            SCOPED_TRACE(mu);
            std::feclearexcept(FE_ALL_EXCEPT);
            auto const actual = rate(mu, 0.);
            EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
            for (std::size_t i = 0; i < u.size(); ++i) {
                EXPECT_NEAR(actual[i], reference[i], 2.e-14 * std::abs(reference[0])) << i;
            }
            // A small positive diagonal also exercises the thermal solve.
            // Both the relative heat change and optical depth are < 1e-20.
            auto const implicit = rate(mu, 0x1p-400);
            EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
            EXPECT_NEAR(implicit[0], reference[0], 2.e-14 * std::abs(reference[0]));
        }
    };
    for (double const e : {1., 1.e-12}) {
        check(radiation::M2{e, 0., 0., 0., e / 3, 0., 0., e / 3}, radiation::m2StageRate);
        check(radiation::M3{e, 0., 0., 0., e / 3, 0., 0., e / 3}, radiation::m3StageRate);
        radiation::M4 u{e, 0., 0., 0., e / 3, 0., 0., e / 3};
        radiation::setIsotropicFourth(u);
        check(u, radiation::m4StageRate);
    }
}

TEST(M2Exchange, StiffMovingGasAtRadiationRoundoff) {
    // The radiation energy has seven orders of magnitude more weight
    // than the gas heat. Test both opacity splits against the contracted
    // source equation and conservation, including the kinetic work.
    auto const c = getCodeConstants();
    constexpr double e = .1, flux = .15 * e, heat = e / 1.e7, speed = 1.e-4;
    constexpr double total = heat + .5 * speed * speed;
    for (auto const [factor, k] : {std::array{.73, 17.}, std::array{1.3, 3.}}) {
        double const mu = std::pow(factor * e / c.aR, .25) * c.kB / c.amu / heat;
        for (double scatter : {0., 1.}) {
            SCOPED_TRACE(k);
            SCOPED_TRACE(scatter);
            auto const check = [&](auto u, auto solve) {
                SCOPED_TRACE(u.size());
                // These are the moments of the positive dipole 1 + .45 mu.
                if constexpr (u.size() >= 16) {
                    u[9] = .6 * flux;
                    u[12] = .2 * flux;
                }
                std::array<double, 4> gas{speed, 0., 0., total};
                solve(u, gas, 1., mu, {k, k + scatter, scatter}, 2., 1. / c.c, nullptr, 1., true);
                EXPECT_NEAR(gas[3] + u[0], total + e, 3.e-15 * e);
                EXPECT_NEAR(gas[0] + u[1] / c.c, speed + flux / c.c, 3.e-15 * e / c.c);
                double const beta = gas[0] / c.c, inv = 1 - beta * beta;
                double const thermal = gas[3] - .5 * gas[0] * gas[0];
                ASSERT_GT(thermal, 0.);
                double const j = (u[0] - 2 * beta * u[1] + beta * beta * u[4]) / inv;
                double const transfer = (u[0] - e - beta * (u[1] - flux)) / (k * std::sqrt(inv));
                // Invert the emission law to check heat at the same
                // absolute roundoff used by the conserved energy update.
                double const implied = heat * std::pow((j + transfer) / (factor * e), .25);
                EXPECT_NEAR(thermal, implied, 8 * std::numeric_limits<double>::epsilon() * e);
            };
            check(radiation::M2{e, flux, 0., 0., e / 3, 0., 0., e / 3}, radiation::solveImplicitM2);
            check(radiation::M3{e, flux, 0., 0., e / 3, 0., 0., e / 3}, radiation::solveImplicitM3);
            radiation::M4 u{e, flux, 0., 0., e / 3, 0., 0., e / 3};
            radiation::setIsotropicFourth(u);
            check(u, radiation::solveImplicitM4);
        }
    }
}

TEST(M2Exchange, StationaryGasWithTinyDensityKeepsPositiveHeat) {
    constexpr double rho = 0x1p-600, e = rho / 1024;
    Grid<2> grid;
    grid.initialize([](auto const&) {
        return M2State<double, 1>({e, 0, 0, 0, e / 3, 0, 0, e / 3, 0});
    });
    problems::M2Exchange<2, 1> exchange;
    for (double const energy : {rho / 8, 0x1p300}) {
        SCOPED_TRACE(energy);
        exchange.initialize(width, {0, 0, 0, energy});
        EXPECT_THROW(exchange.advance(grid, .01, rho, 1, {0, 1, 1}, gammaGas, 0),
            std::invalid_argument);
        EXPECT_THROW(exchange.advance(grid, .01, 0, 1, {0, 1, 1}, gammaGas, 1),
            std::invalid_argument);
        std::feclearexcept(FE_ALL_EXCEPT);
        EXPECT_NO_THROW(exchange.advance(grid, .01, rho, 1, {0, 1, 1}, gammaGas, 1));
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_DIVBYZERO | FE_INVALID), 0);
        EXPECT_NEAR(grid.state()[0][0].sum() / (width * e), 1., 1e-14);
        EXPECT_NEAR(exchange.gas[3][0].sum() / (width * energy), 1., 1e-14);
    }
}

TEST(M2Exchange, PositivePredictorMarginSurvivesWithoutExchange) {
    Grid<2> grid;
    grid.initialize([](auto const&) {
        return M2State<double, 1>({3, 0, 0, 0, 1, 0, 0, 1, 0});
    });
    problems::M2Exchange<2, 1> exchange;
    // 20 E is strictly greater than mx^2, but E - (0.5/rho) mx^2 rounds to zero.
    constexpr double energy = .05 * 30.25;
    exchange.initialize(width, {5.5, 0, 0, energy});
    EXPECT_NO_THROW(exchange.advance(grid, .01, 10, 1, {}, gammaGas, 1));
    EXPECT_EQ(exchange.gas[3][0].sum(), width * energy);
}

// For uniform gas at rest and H = 0, only the traceless pressure evolves.
// Follow one scattering time so that the exact decay factor is exp(-1).
template <int order>
double decayError(int const steps, double const ratio) {
    constexpr double chi = 32, energy = 0.003, excess = 0.00025;
    Grid<order> grid;
    grid.initialize([](auto const&) {
        return M2State<double, 1>(
            {energy, 0, 0, 0, energy / 3 + excess, 0, 0, energy / 3 - excess / 2, 0});
    });
    problems::M2Exchange<order, 1> exchange;
    exchange.initialize(width, {0, 0, 0, 0.01});
    for (int step = 0; step < steps; ++step) {
        exchange.advance(grid, ratio / (chi * steps), 1, 1, {0, chi, chi}, gammaGas, ratio);
    }
    auto const& u = grid.state();
    EXPECT_NEAR(u[0][0].sum() / width, energy, 1e-15);
    EXPECT_NEAR(exchange.gas[3][0].sum() / width, 0.01, 1e-15);
    double const measured = (u[4][0].sum() / width - energy / 3) / excess;
    EXPECT_NEAR(u[7][0].sum() / width, energy / 3 - excess * measured / 2, 1e-15);
    return std::abs(measured - std::exp(-1.0));
}

template <int order>
void checkDecay() {
    SCOPED_TRACE(order);
    for (double const ratio : {1., 4.}) {
        SCOPED_TRACE(ratio);
        double const coarse = decayError<order>(8, ratio);
        double const fine = decayError<order>(16, ratio);
        ASSERT_GT(fine, 0);
        EXPECT_GT(std::log2(coarse / fine), order - 0.35) << coarse << " -> " << fine;
    }
}

TEST(DgM2Exchange, ImplicitStagesConvergeAtDesignOrder) {
    checkDecay<2>();
    checkDecay<3>();
    checkDecay<4>();
}

TEST(DgM2Exchange, PeriodicMovingMaterialConservesWeightedEnergyAndMomentum) {
    constexpr double ratio = 3;
    Grid<2> grid;
    grid.initialize([](auto const& x) {
        double const e = 0.002 + 0.0002 * std::sin(2 * std::numbers::pi * x[0]);
        return M2State<double, 1>({e, 0.1 * e, 0, 0, e / 3, 0, 0, e / 3, 0});
    });
    problems::M2Exchange<2, 1> exchange;
    exchange.initialize(width, {0.01, -0.02, 0.008, 0.01});
    auto const totals = [&] {
        std::array<double, 4> sum;
        for (int f = 0; f < 4; ++f) {
            int const rad = f == 3 ? 0 : f + 1;
            sum[f] = exchange.gas[f][0].sum() + ratio * grid.state()[rad][0].sum();
        }
        return sum;
    };
    auto const initial = totals();
    exchange.advance(grid, 0.01, 1, 1, {0.6, 1.6, 1}, gammaGas, ratio);
    auto const final = totals();
    for (int f = 0; f < 4; ++f) {
        EXPECT_NEAR(final[f], initial[f], 1e-15) << f;
    }
    EXPECT_GT(exchange.gas[3][0].sum(), width * 0.01);
    EXPECT_GT(std::abs(exchange.gas[3][1][0]), 1e-9);
    EXPECT_GT(std::abs(grid.state()[2][0].sum()), 1e-8);
}

}    // namespace
