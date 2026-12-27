#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "check_axial_transport.hpp"
#include "dg/dg_matrices.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "m3_exchange.hpp"
#include "m3_state.hpp"
#include "m3_transport.hpp"
#include "scattering.hpp"

namespace {

using radiation::M3;

constexpr M3 anisotropic{3, 0.1, -0.07, 0.08, 1.1, -0.03, 0.02, 0.95, 0.04, 0.06, -0.01, 0.03, 0.02,
    -0.005, -0.05, 0.01};

TEST(DgM3, AxialFieldsMatchFullTransportAndScattering) {
    radiation_test::checkAxialOrders<M3State, AxialM3State>();
}

TEST(DgM3, AxialLimiterRepairsSkewnessWithAdmissibleLowerMoments) {
    HyperSubgrid<double, 1, 16, 3, ImexTransport<3>, AxialM3State> grid;
    grid.initialize([](auto const&) { return AxialM3State<double, 1>({1, 0, .5, 0}); });
    grid.beginStep();
    auto& u = grid.prepareStage(0);
    // Same Bernstein control as the Cartesian skewness test below.
    u[3][2][0] = .2;
    grid.enforceRealizability();
    EXPECT_EQ(u[2][0][0], .5);
    EXPECT_EQ(u[3][0][0], 0);
    EXPECT_GT(u[3][2][0], .1);
    EXPECT_TRUE(radiation::axialM3Realizable({1, 0, .5, -2 * u[3][2][0]}));
}

TEST(DgM3, AxialClosureSeparatesBoundaryAndUnresolvedSkew) {
    using State = AxialM3State<double, 1>;
    State const vacuum{};
    EXPECT_TRUE(vacuum.realizable());
    EXPECT_FALSE(vacuum.interior(vacuum));
    EXPECT_EQ(vacuum.close()[0], 0);
    for (int sign : {-1, 1}) {
        // At fixed f=0, p=1/2 the two endpoints of q are +/-1/4.
        State const boundary({1, 0, .5, sign * .25});
        EXPECT_TRUE(boundary.sanityCheck());
        EXPECT_FALSE(boundary.interior(boundary));
        EXPECT_EQ(boundary.close()[0], .375);
        State const unresolved({1, 0, .5, sign * (.25 - 1.e-10)});
        EXPECT_FALSE(unresolved.realizable());
        EXPECT_THROW(unresolved.sanityCheck(), std::domain_error);
        EXPECT_THROW(unresolved.close(), std::domain_error);
        State const invalid({1, 0, .5, sign * .251});
        EXPECT_FALSE(invalid.sanityCheck());
    }
    State const huge({std::numeric_limits<double>::min(), 0, 0,
        std::numeric_limits<double>::max()});
    std::feclearexcept(FE_ALL_EXCEPT);
    EXPECT_FALSE(huge.realizable());
    EXPECT_THROW(huge.close(), std::domain_error);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
}

TEST(DgM3, PackedAdmissibilityMatchesIndependentScalarDecisions) {
    using V = std::experimental::native_simd<double>;
    M3 const vacuum{}, beam{1, 1, 0, 0, 1, 0, 0, 0, 0, 1};
    M3 invalid = anisotropic;
    invalid[7] = 12;
    M3 const isotropic{3, 0, 0, 0, 1, 0, 0, 1};
    std::array const states{isotropic, beam, anisotropic, vacuum, invalid};
    for (auto check : {radiation::M3Check::admissible, radiation::M3Check::interior}) {
        for (std::size_t n = 0; n <= states.size(); ++n) {
            auto const at = [&](std::size_t lane) -> M3 const& {
                return n == 0 ? isotropic : states[(lane + n - 1) % states.size()];
            };
            M3State<V, 3> u;
            for (int f = 0; f < 16; ++f)
                u[f] = V([&](auto lane) { return at(lane)[f]; });
            auto const valid = u.realizable(check);
            for (std::size_t lane = 0; lane < V::size(); ++lane)
                EXPECT_EQ(bool(valid[lane]), radiation::m3Realizable(at(lane), false, check));
        }
    }
}

TEST(DgM3, PackedRejectedEnergyAvoidsOverflow) {
    using V = std::experimental::native_simd<double>;
    M3State<V, 3> u;
    u.fill(V(0));
    u[0] = 3;
    u[4] = u[7] = 1;
    u[0][0] = -std::numeric_limits<double>::max();
    u[1][0] = std::numeric_limits<double>::max();
    std::feclearexcept(FE_ALL_EXCEPT);
    auto const valid = u.realizable();
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_DIVBYZERO | FE_INVALID), 0);
    for (std::size_t lane = 0; lane < V::size(); ++lane)
        EXPECT_EQ(bool(valid[lane]), lane != 0);
}

TEST(DgM3, SinglePrecisionBeamAndSlabRingCloseAtInputPrecision) {
    M3State<float, 2> const beam({1, .6f, .8f, 0, .36f, .48f, 0, .64f, 0,
        .216f, .288f, 0, .384f, 0, .512f, 0});
    ASSERT_TRUE(beam.sanityCheck());
    EXPECT_NEAR(beam.close()[0], .1296f, 1e-6f);
    M3State<float, 1> const ring({1, .6f, 0, 0, .36f, 0, 0, .32f, 0,
        .216f, 0, 0, .192f, 0, 0, 0});
    ASSERT_TRUE(ring.sanityCheck());
    EXPECT_NEAR(ring.close()[0], .1296f, 1e-6f);
    auto invalid = ring;
    invalid[9] += .001f;
    EXPECT_FALSE(invalid.sanityCheck());
    EXPECT_THROW(invalid.close(), std::domain_error);
}

TEST(DgM3, LargeUniformBeamRemainsStationary) {
    HyperSubgrid<double, 1, 4, 1, ImexTransport<1>, M3State> grid;
    grid.initialize([](auto const&) {
        return M3State<double, 1>({1e308, -1e308, 0, 0, 1e308, 0, 0, 0, 0, -1e308});
    });
    problems::Scattering<1, 1, 3>{}.advance(grid, .125, 0, 0, 1);
    for (int i = 0; i < 4; ++i)
        for (int f : {0, 1, 4, 9})
            EXPECT_DOUBLE_EQ(grid.state()[f][0][i], f % 2 ? -1e308 : 1e308);
}

TEST(DgM3, ScatteringDampsTensorModesThroughThirdOrder) {
    HyperSubgrid<double, 2, 2, 2, ImexTransport<2>, M3State, Degree::tensor> grid;
    grid.initialize([](auto const& x) {
        double const a = .04 * (4 * std::abs(x[0] - .5) - 1) * (4 * std::abs(x[1] - .5) - 1);
        return M3State<double, 2>({3 + a, a, 0, 0, 1 + a, 0, 0, 1, 0,
            a / 2, 0, 0, a / 4, 0, 0, 0});
    });
    auto const& u = grid.state();
    double const initial = u[0][3][0];
    ASSERT_GT(std::abs(initial), .01);
    // At chi dt = 1 the diagonal pressures relax toward the mixed
    // energy coefficient divided by three, while H and Q decay to zero.
    constexpr double gamma = 1 - std::numbers::sqrt2 / 2;
    constexpr double decay = 2 * gamma / ((1 + gamma) * (1 + gamma));
    problems::Scattering<2, 2, 3>{}.advance(grid, 1e-10, 1e10, 5e9, 1);
    EXPECT_NEAR(u[0][3][0], initial, 1e-8);
    EXPECT_NEAR(u[1][3][0], decay * initial, 1e-8);
    EXPECT_NEAR(u[4][3][0], (1 + 2 * decay) * initial / 3, 1e-8);
    EXPECT_NEAR(u[7][3][0], (1 - decay) * initial / 3, 1e-8);
    EXPECT_NEAR(u[9][3][0], decay * initial / 2, 1e-8);
    EXPECT_NEAR(u[12][3][0], decay * initial / 4, 1e-8);
}

TEST(DgM3, LimitedScatteringPreservesTransversePressureAxes) {
    HyperSubgrid<double, 1, 4, 3, ImexTransport<3>, M3State> grid;
    grid.initialize([](auto const& x) {
        int const i = int(4 * x[0]);
        double const xi = 2 * (4 * x[0] - i) - 1;
        double const d = i % 2 ? .5 : .16 * (3 * xi * xi - 1);
        return M3State<double, 1>({3, 0, 0, 0, 1, 0, 0, 1 + d, d});
    });
    // The transverse pressure has fixed principal axes at pi/8, so
    // (Pyy - Pzz)/2 = Pyz even as the interior control is limited.
    problems::Scattering<3, 1, 3>{}.advance(grid, .025, 1, .25, 1);
    auto const& u = grid.state();
    double const pzz = u[0][2][0] - u[4][2][0] - u[7][2][0];
    EXPECT_NEAR((u[7][2][0] - pzz) / 2, u[8][2][0], 1e-11);
}

TEST(DgM3, CompactFluxUsesAllThreeAxes) {
    M3State<double, 3> const u(anisotropic);
    auto const full = radiation::closeM3(u);
    auto const compact = u.close();
    for (int d = 0; d < 3; ++d) {
        auto const expected = radiation::m3Flux(u, full, d);
        auto const actual = u.flux(d, compact);
        for (int f = 0; f < 16; ++f) {
            EXPECT_NEAR(actual[f], expected[f], 1e-14) << d << ' ' << f;
        }
    }
}

TEST(DgM3, ReducedSpeedScatteringDampsFluxShearAndSkewness) {
    HyperSubgrid<double, 1, 2, 2, ImexTransport<2>, M3State> grid;
    grid.initialize([](auto const&) { return M3State<double, 1>(anisotropic); });
    constexpr double ratio = 4, dt = 0.25, chi = 4;
    problems::Scattering<2, 1, 3> transport;
    transport.advance(grid, dt, chi, chi / 2, ratio);

    // Uniform data reduce ARK2 to its implicit stability function.
    constexpr double z = chi * dt / ratio, gamma = 1 - std::numbers::sqrt2 / 2;
    constexpr double decay = (1 + (2 * gamma - 1) * z) / ((1 + gamma * z) * (1 + gamma * z));
    constexpr M3 equilibrium{3, 0, 0, 0, 1, 0, 0, 1};
    for (int f = 0; f < 16; ++f) {
        double const value = equilibrium[f] + decay * (anisotropic[f] - equilibrium[f]);
        EXPECT_NEAR(grid.state()[f][0][0], value, 2e-14) << f;
        EXPECT_NEAR(grid.state()[f][1][0], 0, 2e-14) << f;
    }
}

TEST(DgM3, LimiterRepairsSkewnessWithAdmissibleLowerMoments) {
    HyperSubgrid<double, 1, 16, 3, ImexTransport<3>, M3State> grid;
    grid.initialize([](auto const&) { return M3State<double, 1>({1, 0, 0, 0, 0.5, 0, 0, 0.25}); });
    grid.beginStep();
    auto& u = grid.prepareStage(0);
    // The central Bernstein control of P2 is -2, giving Qxxx=-0.4
    // where the maximum absolute skewness is 0.25.
    u[9][2][0] = 0.2;
    u[12][2][0] = -0.1;
    grid.enforceRealizability();
    M3 repaired{};
    for (int f = 0; f < 16; ++f) {
        repaired[f] = u[f][0][0] - 2 * u[f][2][0];
    }
    EXPECT_LE(std::abs(repaired[9]), 0.25);
    EXPECT_GT(u[9][2][0], 0.1);
    EXPECT_TRUE(radiation::m3Realizable(repaired, true));
    EXPECT_EQ(u[12][2][0], -0.5 * u[9][2][0]);
    EXPECT_EQ(u[9][0][0], 0);
    EXPECT_EQ(u[4][0][0], 0.5);
}

M3 beams(double x, double t) {
    constexpr double k = 2 * std::numbers::pi;
    double const a = 1 + 0.1 * std::sin(k * (x - t));
    double const b = 0.4 + 0.07 * std::cos(k * (x + t));
    return {a + b, a - b, 0, 0, a + b, 0, 0, 0, 0, a - b};
}

template <int width, int order>
double beamError() {
    HyperSubgrid<double, 1, width, order, ImexTransport<order>, M3State> grid;
    grid.initialize([](auto const& x) { return M3State<double, 1>(beams(x[0], 0)); });
    problems::Scattering<order, 1, 3> transport;
    constexpr int steps = order * width / 2;
    constexpr double time = 0.25, ratio = 2;
    for (int s = 0; s < steps; ++s) {
        transport.advance(grid, time / steps, 0, 0, ratio);
    }

    using Rule = dg_detail::Rule<5, Quadrature::gaussLegendre>;
    auto const& u = grid.state();
    double error2 = 0;
    for (int i = 0; i < width; ++i) {
        for (int q = 0; q < 5; ++q) {
            double const x = Rule::nodes[q];
            std::array const basis{1.0, x, (3 * x * x - 1) / 2, x * (5 * x * x - 3) / 2};
            auto const exact = beams((i + (1 + x) / 2) / width, time / ratio);
            for (int f = 0; f < 16; ++f) {
                double value = 0;
                for (int m = 0; m < order; ++m) {
                    value += u[f][m][i] * basis[m];
                }
                error2 += Rule::weights[q] * (value - exact[f]) * (value - exact[f]);
            }
        }
    }
    return std::sqrt(error2 / (2 * width));
}

template <int order>
void checkRefinement() {
    double const coarse = beamError<16, order>();
    double const fine = beamError<32, order>();
    ASSERT_GT(fine, 0);
    double const rate = std::log2(coarse / fine);
    testing::Test::RecordProperty("beam_l2_order_" + std::to_string(order), std::to_string(rate));
    EXPECT_GT(rate, order - 0.35) << order << ' ' << coarse << ' ' << fine;
}

TEST(DgM3, CounterstreamingBeamsConvergeAtDesignOrder) {
    checkRefinement<2>();
    checkRefinement<3>();
    checkRefinement<4>();
}

TEST(DgM3, PiecewiseConstantScatteringAgreesWithPeriodicReference) {
    constexpr int width = 8;
    constexpr double dx = 1.0 / width, ratio = 2, dt = dx, chi = 1;
    std::array<M3, width> initial{}, expected{};
    for (int i = 0; i < width; ++i) {
        initial[i] = beams((i + 0.5) * dx, 0);
    }
    radiation::transportM3(initial, expected, {width, 1, 1}, dx, dt, chi, ratio);
    HyperSubgrid<double, 1, width, 1, ImexTransport<1>, M3State> grid;
    grid.initialize([&](auto const& x) { return M3State<double, 1>(initial[int(x[0] * width)]); });
    problems::Scattering<1, 1, 3> transport;
    transport.advance(grid, dt, chi, chi * dx, ratio);
    for (int i = 0; i < width; ++i) {
        for (int f = 0; f < 16; ++f) {
            EXPECT_NEAR(grid.state()[f][0][i], expected[i][f], 2e-14);
        }
    }
}

TEST(DgM3, SlabReferencePreservesAnEquatorialRing) {
    constexpr M3 ring{1, 0, 0, 0, 0, 0, 0, 0.5};
    std::array<M3, 3> initial{ring, ring, ring}, expected;
    radiation::transportM3(initial, expected, {3, 1, 1}, 1, 0.5, 0, 1);
    EXPECT_EQ(initial, expected);
}

TEST(DgM3, WeaklyScatteredBeamReportsInsufficientAngularResolution) {
    HyperSubgrid<double, 1, 4, 1, ImexTransport<1>, M3State> grid;
    grid.initialize([](auto const&) { return M3State<double, 1>({1, 1, 0, 0, 1, 0, 0, 0, 0, 1}); });
    problems::Scattering<1, 1, 3> transport;
    auto const initial = grid.state();
    EXPECT_THROW(transport.advance(grid, 0.01, 1.e-6, 0, 1), std::domain_error);
    for (int f = 0; f < 16; ++f) {
        EXPECT_TRUE((grid.state()[f][0] == initial[f][0]).min()) << f;
    }
}

TEST(DgM3, UnresolvedObliqueGridMeanStopsRetries) {
    // Weak isotropic scattering of an x beam leaves too little Pzz for
    // the multidimensional angular grid. Halving dt only reduces Pzz.
    constexpr double s = 1 / (1 + 1.e-8);
    M3 const u{1, s, 0, 0, s + (1 - s) / 3, 0, 0, (1 - s) / 3, 0, s};
    EXPECT_FALSE(radiation::m3Realizable(u, false));
    EXPECT_THROW(radiation::m3Realizable(u, false, radiation::M3Check::mean), std::domain_error);
    // The oblique ray passes the global Pzz bounds but its variance
    // is below the minimum between neighboring angular nodes.
    constexpr double a = (1 - s) / 3;
    M3 const oblique{1, 0, .8 * s, .6 * s, a, 0, 0, .64 * s + a, .48 * s,
        0, 0, 0, 0, 0, .512 * s, .384 * s};
    M3 const narrow{1, 0, 0, 0, a, 0, 0, .5};
    for (auto const& mean : {oblique, narrow}) {
        EXPECT_FALSE(radiation::m3Realizable(mean, false));
        EXPECT_THROW(
            radiation::m3Realizable(mean, false, radiation::M3Check::mean), std::domain_error);
    }
    M3 badSkew = oblique;
    badSkew[14] += .001;
    EXPECT_FALSE(radiation::m3Realizable(badSkew, false, radiation::M3Check::mean));
    M3 invalid = u;
    invalid[4] = 0;
    EXPECT_FALSE(radiation::m3Realizable(invalid, false, radiation::M3Check::mean));
}

TEST(DgM3, ExchangeRetriesAColdGasPredictor) {
    constexpr double gamma = 5.0 / 3, heat = 0.01, e = 0.001;
    auto const c = getCodeConstants();
    double const mu = std::pow(0.1 / c.aR, 0.25) * c.kB / ((gamma - 1) * c.amu * heat);
    HyperSubgrid<double, 1, 4, 2, ImexTransport<2>, M3State> grid;
    grid.initialize(
        [](auto const&) { return M3State<double, 1>({e, 0, 0, 0, e / 3, 0, 0, e / 3}); });
    problems::M3Exchange<2, 1> exchange;
    exchange.initialize(4, {0, 0, 0, heat});
    exchange.advance(grid, 0.01, 1, mu, {100, 100, 0}, gamma, 1);
    EXPECT_GT(exchange.gas[3][0][0], 0);
    EXPECT_GT(grid.state()[0][0][0], e);
    EXPECT_NEAR(exchange.gas[3][0][0] + grid.state()[0][0][0], e + heat, 1.e-15);
}

TEST(DgM3, ExchangeRelaxesAnIndependentCubicMomentAtZeroFlux) {
    constexpr double e = 0.003, q = 3.e-5, ratio = 4, chi = 32;
    HyperSubgrid<double, 1, 4, 3, ImexTransport<3>, M3State> grid;
    grid.initialize([](auto const&) {
        return M3State<double, 1>({e, 0, 0, 0, e / 3, 0, 0, e / 3, 0, q, 0, 0, -q / 2});
    });
    problems::M3Exchange<3, 1> exchange;
    exchange.initialize(4, {0, 0, 0, 0.01});
    for (int i = 0; i < 16; ++i) {
        exchange.advance(grid, ratio / (16 * chi), 1, 1, {0, chi, chi}, 5.0 / 3, ratio);
    }
    EXPECT_NEAR(grid.state()[9][0][0] / q, std::exp(-1.), 5.e-6);
    EXPECT_NEAR(grid.state()[12][0][0], -grid.state()[9][0][0] / 2, 1.e-16);
    EXPECT_NEAR(exchange.gas[3][0][0], 0.01, 1.e-16);
}

TEST(DgM3, ThickScatteringRetainsDiffusionAndCubicFlux) {
    constexpr int width = 16, order = 3;
    constexpr double tau = 1.e4, chi = width * tau;
    constexpr double k = 2 * std::numbers::pi, dt = 0.1 / width;
    HyperSubgrid<double, 1, width, order, ImexTransport<order>, M3State> grid;
    grid.initialize([](auto const& x) {
        double const e = 1 + 0.1 * std::cos(k * x[0]);
        double const h = 0.1 * k * std::sin(k * x[0]) / (3 * chi);
        return M3State<double, 1>({e, h, 0, 0, e / 3, 0, 0, e / 3, 0, 0.6 * h, 0, 0, 0.2 * h});
    });
    auto const measure = [&] {
        std::array<double, 3> amplitudes{};
        for (int i = 0; i < width; ++i) {
            double const phase = k * (i + 0.5) / width;
            amplitudes[0] += (grid.state()[0][0][i] - 1) * std::cos(phase);
            amplitudes[1] += grid.state()[1][0][i] * std::sin(phase);
            amplitudes[2] += grid.state()[9][0][i] * std::sin(phase);
        }
        return amplitudes;
    };
    problems::Scattering<order, 1, 3> transport;
    auto previous = measure();
    for (int step = 0; step < 8; ++step) {
        transport.advance(grid, dt, chi, tau, 1);
        auto const current = measure();
        double const decay = -std::log(current[0] / previous[0]) / dt;
        EXPECT_NEAR(decay * 3 * chi / (k * k), 1, 0.001);
        EXPECT_NEAR(3 * chi * current[1] / (k * current[0]), 1, 0.001);
        EXPECT_NEAR(5 * chi * current[2] / (k * current[0]), 1, 0.001);
        previous = current;
    }
}

}    // namespace
