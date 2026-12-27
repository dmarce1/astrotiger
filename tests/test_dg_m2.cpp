// Separate transport convergence from active limiting, as in Alldredge &
// Schneider (2015), section 4.1. The exact beam also tests the cone boundary.
#include <array>
#include <cfenv>
#include <cmath>
#include <experimental/simd>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "check_axial_transport.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "m2_state.hpp"
#include "m2_transport.hpp"
#include "scattering.hpp"

namespace {

using radiation::M2;

template <int width, int order, int dimensions = 1>
using Grid = HyperSubgrid<double, dimensions, width, order, ImexTransport<order>, M2State>;

TEST(DgM2, AxialFieldsMatchFullTransportAndScattering) {
    radiation_test::checkAxialOrders<M2State, AxialM2State>();
}

TEST(DgM2, AxialLimiterRepairsNegativePressureControl) {
    HyperSubgrid<double, 1, 16, 3, ImexTransport<3>, AxialM2State> grid;
    grid.initialize([](auto const&) { return AxialM2State<double, 1>({1, 0, .5}); });
    grid.beginStep();
    auto& u = grid.prepareStage(0);
    // The middle Bernstein control has pressure .5 - 2 * .375 < 0.
    u[2][2][0] = .375;
    grid.enforceRealizability();
    EXPECT_EQ(u[2][0][0], .5);
    EXPECT_GT(u[2][2][0], .2);
    EXPECT_LE(u[2][2][0], .25);
}

TEST(DgM2, AxialCovarianceAndBoundaryFlux) {
    using State = AxialM2State<double, 1>;
    State const vacuum{};
    EXPECT_TRUE(vacuum.realizable());
    EXPECT_EQ(vacuum.close()[0], 0);
    State const beam({1, .5, .25}), poles({100, -29, 100});
    EXPECT_TRUE(beam.realizable());
    EXPECT_FALSE(beam.interior(beam));
    EXPECT_FALSE(poles.interior(poles));
    EXPECT_EQ(beam.close()[0], .125);
    EXPECT_EQ(poles.close()[0], -29);
    EXPECT_FALSE(State({1, .55, .25}).realizable());
    EXPECT_FALSE(State({1, 0, 1.01}).realizable());
    using V = std::experimental::fixed_size_simd<double, 4>;
    AxialM2State<V, 1> u;
    u[0] = V(1);
    u[1] = V(.5);
    u[2] = V(.25);
    u[0][1] = -std::numeric_limits<double>::max();
    u[1][1] = std::numeric_limits<double>::max();
    u[2][2] = .2;
    u[2][3] = .5;
    std::feclearexcept(FE_ALL_EXCEPT);
    auto const valid = u.realizable();
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    EXPECT_TRUE(valid[0]);
    EXPECT_FALSE(valid[1]);
    EXPECT_FALSE(valid[2]);
    EXPECT_TRUE(valid[3]);
}

TEST(DgM2, PackedRejectedEnergyAvoidsOverflow) {
    using V = std::experimental::fixed_size_simd<double, 2>;
    M2State<V, 2> u;
    u.fill(V(0));
    u[0] = 3;
    u[4] = u[7] = 1;
    u[0][1] = -std::numeric_limits<double>::max();
    u[1][1] = std::numeric_limits<double>::max();
    std::feclearexcept(FE_ALL_EXCEPT);
    auto const valid = u.realizable();
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    EXPECT_TRUE(valid[0]);
    EXPECT_FALSE(valid[1]);
}

template <int order>
void checkThinDamping(double depth = 0x1p-55) {
    // A uniform ring with zero axial pressure. The scattered component is
    // representable even when 1/(1+depth) rounds to one at every stage.
    Grid<4, order> full;
    HyperSubgrid<double, 1, 4, order, ImexTransport<order>, AxialM2State> axial;
    full.initialize([](auto const&) { return M2State<double, 1>({3, 0, 0, 0, 0, 0, 0, 1.5}); });
    axial.initialize([](auto const&) { return AxialM2State<double, 1>({3, 0, 0}); });
    constexpr double dt = 0x1p-10;
    problems::Scattering<order, 1, 2>{}.advance(full, dt, depth / dt, 0., 1.);
    problems::Scattering<order, 1, 2, true>{}.advance(axial, dt, depth / dt, 0., 1.);
    for (int i = 0; i < 4; ++i) {
        EXPECT_NEAR(full.state()[4][0][i], depth, 5.e-13 * depth);
        EXPECT_NEAR(axial.state()[2][0][i], depth, 5.e-13 * depth);
    }
}

TEST(DgM2, ThinScatteringGeneratesPressureInFullAndAxialStages) {
    checkThinDamping<1>();
    checkThinDamping<1>(std::numeric_limits<double>::denorm_min());
    checkThinDamping<3>();
}

TEST(DgM2, LargeCellsKeepFiniteImplicitStageDepths) {
    Grid<4, 2> grid(32.);
    grid.initialize([](auto const&) { return M2State<double, 1>({3, 0, 0, 0, 1, 0, 0, 1}); });
    // The transport CFL permits dt = 2, but chi * dt would overflow.
    std::feclearexcept(FE_OVERFLOW | FE_INVALID);
    problems::Scattering<2, 1, 2>{}.advance(
        grid, 2., std::numeric_limits<double>::max(), 0., 1.);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID), 0);
    for (int i = 0; i < 4; ++i) {
        EXPECT_NEAR(grid.state()[0][0][i], 3., 1.e-13);
        EXPECT_NEAR(grid.state()[4][0][i], 1., 1.e-13);
    }
}

TEST(DgM2, LargeUniformBeamRemainsStationary) {
    Grid<4, 1> grid;
    grid.initialize([](auto const&) { return M2State<double, 1>({1e308, 1e308, 0, 0, 1e308}); });
    problems::Scattering<1, 1, 2>{}.advance(grid, .125, 0, 0, 1);
    for (int i = 0; i < 4; ++i)
        for (int f : {0, 1, 4})
            EXPECT_DOUBLE_EQ(grid.state()[f][0][i], 1e308);
}

TEST(DgM2, ThreeDimensionalFluxMatchesFullTensorOnEveryAxis) {
    M2State<double, 3> const u({3, 0.16, -0.21, 0.08, 1.1, 0.03, 0.02, 0.95, -0.04});
    auto const q = radiation::closeM2(u);
    auto const compact = u.close();
    double const p[3][3] = {
        {u[4], u[5], u[6]}, {u[5], u[7], u[8]}, {u[6], u[8], u[0] - u[4] - u[7]}};
    for (int d = 0; d < 3; ++d) {
        SCOPED_TRACE(d);
        auto const flux = u.flux(d, compact);
        EXPECT_EQ(flux[0], u[1 + d]);
        for (int i = 0; i < 3; ++i) {
            EXPECT_EQ(flux[1 + i], p[d][i]);
        }
        int f = 4;
        for (int i = 0; i < 2; ++i) {
            for (int j = i; j < 3; ++j, ++f) {
                EXPECT_NEAR(flux[f], q(d, i, j), 1e-14) << f;
            }
        }
    }
}

TEST(DgM2, ScatteringRejectsInvalidSubcyclingInputsBeforeUpdating) {
    Grid<4, 1> grid;
    grid.initialize([](auto const&) { return M2State<double, 1>({3, 0, 0, 0, 1, 0, 0, 1}); });
    problems::Scattering<1, 1, 2> transport;
    double const nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(transport.advance(grid, .1, 0, 0, 0), std::invalid_argument);
    EXPECT_THROW(transport.advance(grid, .1, 0, 0, .5), std::invalid_argument);
    EXPECT_THROW(transport.advance(grid, .1, 0, 0, -1), std::invalid_argument);
    EXPECT_THROW(transport.advance(grid, .1, 0, 0, nan), std::invalid_argument);
    EXPECT_THROW(transport.advance(grid, nan, 0, 0, 1), std::invalid_argument);
    EXPECT_THROW(transport.advance(grid, .1, -1, 0, 1), std::invalid_argument);
    EXPECT_EQ(grid.state()[0][0].sum(), 12.);
}

TEST(DgM2, LongTransportStepRespectsTheReducedTimeCflLimit) {
    Grid<4, 1> grid;
    grid.initialize([](auto const& x) {
        double const e = int(4 * x[0]) % 2 ? .875 : 1.125;
        return M2State<double, 1>({e, e, 0, 0, e});
    });
    auto const initial = grid.state()[0][0];
    // At c_hat = 1/4, two units of time translate this beam by two cells.
    // A single Courant-2 update amplifies the alternating profile.
    problems::Scattering<1, 1, true>{}.advance(grid, 2, 0, 0, 4);
    for (int i = 0; i < 4; ++i) {
        EXPECT_DOUBLE_EQ(grid.state()[0][0][i], initial[i]);
        EXPECT_DOUBLE_EQ(grid.state()[1][0][i], initial[i]);
    }
}

TEST(DgM2, PiecewiseConstantsAgreeWithFiniteVolumeForOpposingBeams) {
    constexpr int width = 8;
    constexpr double dx = 1.0 / width, ratio = 2, dt = dx, chi = 1;
    std::array<M2, width> initial{}, expected{};
    for (int i = 0; i < width; ++i) {
        double const right = 1 + i / 8.0;
        double const left = 0.5 - (i % 3) / 16.0;
        initial[i] = {right + left, right - left, 0, 0, right + left};
    }
    radiation::transportM2(initial, expected, {width, 1, 1}, dx, dt, chi, ratio);
    Grid<width, 1> grid;
    grid.initialize([&](auto const& x) { return M2State<double, 1>(initial[int(x[0] * width)]); });
    problems::Scattering<1, 1, true> transport;
    transport.advance(grid, dt, chi, chi * dx, ratio);
    for (int i = 0; i < width; ++i) {
        for (int f = 0; f < 9; ++f) {
            EXPECT_NEAR(grid.state()[f][0][i], expected[i][f], 2e-14);
        }
    }
}

M2 rightBeam(double const x) {
    double const e = 1 + 0.1 * std::sin(2 * std::numbers::pi * x);
    return {e, e, 0, 0, e};
}

template <int width, int order>
double beamError() {
    Grid<width, order> grid;
    grid.initialize([](auto const& x) { return M2State<double, 1>(rightBeam(x[0])); });
    constexpr double time = 0.25, ratio = 2;
    constexpr int steps = order * width / 2;
    problems::Scattering<order, 1, true> transport;
    for (int s = 0; s < steps; ++s) {
        transport.advance(grid, time / steps, 0, 0, ratio);
    }

    // Reconstruct every field on an independent five-point Gauss rule.
    constexpr std::array node{
        -0.90617984593866399, -0.53846931010568309, 0.0, 0.53846931010568309, 0.90617984593866399};
    constexpr std::array weight{0.23692688505618909, 0.47862867049936647, 128.0 / 225.0,
        0.47862867049936647, 0.23692688505618909};
    double error2 = 0;
    auto const& u = grid.state();
    for (int i = 0; i < width; ++i) {
        for (int q = 0; q < 5; ++q) {
            double const x = node[q];
            std::array const basis{1.0, x, (3 * x * x - 1) / 2, x * (5 * x * x - 3) / 2};
            auto const exact = rightBeam((i + (1 + x) / 2) / width - time / ratio);
            for (int f = 0; f < 9; ++f) {
                double value = 0;
                for (int m = 0; m < order; ++m) {
                    value += u[f][m][i] * basis[m];
                }
                error2 += weight[q] * (value - exact[f]) * (value - exact[f]);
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
    EXPECT_GT(rate, order - 0.35) << "order " << order << ", errors " << coarse << " and " << fine;
}

TEST(DgM2, ReconstructedBeamConvergesAtDesignOrderWithReducedLightSpeed) {
    checkRefinement<2>();
    checkRefinement<3>();
    checkRefinement<4>();
}

TEST(DgM2, ShearOnTheNullSpaceOfOpposingBeamsIsInadmissible) {
    using State = M2State<double, 1>;
    State u({1, 0, 0, 0, 1, 0, 0, 0, 0});
    EXPECT_TRUE(u.sanityCheck());
    u[8] = 1.e-8;
    EXPECT_FALSE(u.sanityCheck());
}

TEST(DgM2, ThickScatteringRetainsDiffusiveDecayAndFlux) {
    constexpr int width = 16, order = 3;
    constexpr double tau = 1.e4, chi = width * tau;
    constexpr double k = 2 * std::numbers::pi, dt = 0.1 / width;
    Grid<width, order> grid;
    grid.initialize([](auto const& x) {
        double const e = 1 + 0.1 * std::cos(k * x[0]);
        double const h = 0.1 * k * std::sin(k * x[0]) / (3 * chi);
        return M2State<double, 1>({e, h, 0, 0, e / 3, 0, 0, e / 3, 0});
    });
    auto const measure = [&] {
        std::array<double, 2> amplitudes{};
        for (int i = 0; i < width; ++i) {
            double const phase = k * (i + 0.5) / width;
            amplitudes[0] += (grid.state()[0][0][i] - 1) * std::cos(phase);
            amplitudes[1] += grid.state()[1][0][i] * std::sin(phase);
        }
        return amplitudes;
    };
    problems::Scattering<order, 1, true> transport;
    auto previous = measure();
    for (int step = 0; step < 8; ++step) {
        transport.advance(grid, dt, chi, tau, 1);
        auto const current = measure();
        double const decay = -std::log(current[0] / previous[0]) / dt;
        EXPECT_NEAR(decay * 3 * chi / (k * k), 1, 0.001);
        EXPECT_NEAR(3 * chi * current[1] / (k * current[0]), 1, 0.001);
        previous = current;
    }
}

TEST(DgM2, JointLimiterPreservesMeansAndRepairsAnInteriorPressureControl) {
    using State = M2State<double, 1>;
    M2 const mean{3, 0, 0, 0, 1, 0, 0, 1, 0};
    Grid<16, 3> grid;
    grid.initialize([&](auto const&) { return State(mean); });
    grid.beginStep();
    auto& u = grid.prepareStage(0);
    // P2 has Bernstein coefficients (1, -2, 1). The interior control
    // violates Pxy^2 <= Pxx Pyy even though every point is admissible.
    u[5][2][0] = 0.75;
    u[3][2][0] = 0.125;
    u[0][2][0] = 0.0625;
    M2 const control{2.875, 0, 0, -0.25, 1, -1.5, 0, 1, 0};
    ASSERT_FALSE(State(control).sanityCheck());
    double const theta = findPositivityPreservingTheta(State(mean), State(control));
    EXPECT_GT(theta, 0);
    EXPECT_LE(theta, 2.0 / 3 + 1e-13);
    grid.enforceRealizability();
    EXPECT_NEAR(u[5][2][0], theta * 0.75, 1e-13);
    EXPECT_NEAR(u[3][2][0], theta * 0.125, 1e-13);
    EXPECT_NEAR(u[0][2][0], theta * 0.0625, 1e-13);
    M2 repaired{};
    for (int f = 0; f < 9; ++f) {
        EXPECT_NEAR(u[f][0][0], mean[f], 1e-14);
        repaired[f] = u[f][0][0] - 2 * u[f][2][0];
    }
    EXPECT_TRUE(State(repaired).sanityCheck());
    u[5][0][0] = 1.5;
    EXPECT_THROW(grid.enforceRealizability(), std::runtime_error);
}

TEST(DgM2, ScatteringDampsMixedTensorModes) {
    using RK = ImexTransport<2>;
    HyperSubgrid<double, 2, 2, 2, RK, RadiationState, Degree::tensor> m1;
    HyperSubgrid<double, 2, 2, 2, RK, M2State, Degree::tensor> m2;
    // A pure xy term on each cell, absent from the total-degree basis.
    auto const mixed = [](auto const& x) {
        return .1 * (4 * std::abs(x[0] - .5) - 1) * (4 * std::abs(x[1] - .5) - 1);
    };
    m1.initialize([&](auto const& x) { return RadiationState<double, 2>({mixed(x), 0, 1}); });
    m2.initialize([&](auto const& x) {
        double const a = mixed(x);
        return M2State<double, 2>({3, a, 0, 0, 1 + a, 0, 0, 1, 0});
    });
    double const initial = m1.state()[0][3][0];
    ASSERT_GT(std::abs(initial), .01);
    // Negligible transport, with chi dt = 1 for the ARK2 source.
    constexpr double gamma = 1 - std::numbers::sqrt2 / 2;
    constexpr double decay = 2 * gamma / ((1 + gamma) * (1 + gamma));
    problems::Scattering<2, 2>{}.advance(m1, 1e-10, 1e10, 5e9, 1);
    problems::Scattering<2, 2, true>{}.advance(m2, 1e-10, 1e10, 5e9, 1);
    EXPECT_NEAR(m1.state()[0][3][0], decay * initial, 1e-8);
    EXPECT_NEAR(m2.state()[1][3][0], decay * initial, 1e-8);
    EXPECT_NEAR(m2.state()[4][3][0], decay * initial, 1e-8);
}

TEST(DgM2, LimitedScatteringPreservesEqualAnisotropies) {
    Grid<4, 3> grid;
    grid.initialize([](auto const& x) {
        int const i = int(4 * x[0]);
        double const xi = 2 * (4 * x[0] - i) - 1;
        double const d = i % 2 ? .5 : .16 * (3 * xi * xi - 1);
        return M2State<double, 1>({3, 0, 0, 0, 1, 0, 0, 1 + d, d});
    });
    // The interior Bernstein control activates joint limiting during a stage.
    // Pyy - E/3 and Pyz have identical transport and scattering here.
    problems::Scattering<3, 1, true>{}.advance(grid, .025, 1, .25, 1);
    auto const& u = grid.state();
    EXPECT_NEAR(u[7][2][0] - u[0][2][0] / 3, u[8][2][0], 1e-12);
}

TEST(DgM2, RejectsNegativeVarianceBeforeTheClosure) {
    using State = M2State<float, 1>;
    State const control({1, .5f, 0, 0, .25f - 1.e-6f, 0, 0, .375f + .5e-6f, 0});
    EXPECT_THROW(control.close(), std::domain_error);
    EXPECT_FALSE(control.sanityCheck());
    State const mean({3, 0, 0, 0, 1, 0, 0, 1, 0});
    EXPECT_LT(findPositivityPreservingTheta(mean, control), 1.f);
    State invalid{};
    invalid[0] = std::numeric_limits<float>::infinity();
    EXPECT_FALSE(invalid.sanityCheck());
}

TEST(DgM2, SinglePrecisionBeamAndSlabRingCloseAtInputPrecision) {
    static_assert(radiation::kMomentRoundoff<long double> == radiation::kMomentRoundoff<double>);
    M2State<float, 2> const beam({1, .6f, .8f, 0, .36f, .48f, 0, .64f, 0});
    ASSERT_TRUE(beam.sanityCheck());
    EXPECT_NEAR(beam.close()[0], .216f, 1e-6f);
    M2State<float, 1> const ring({1, .6f, 0, 0, .36f, 0, 0, .32f, 0});
    ASSERT_TRUE(ring.sanityCheck());
    EXPECT_NEAR(ring.close()[0], .216f, 1e-6f);
    auto invalid = beam;
    invalid[4] -= .001f;
    EXPECT_FALSE(invalid.sanityCheck());
    EXPECT_THROW(invalid.close(), std::domain_error);
}

TEST(DgM2, PeriodicPlaneConservesEnergyAndDampsAllAnisotropicMoments) {
    constexpr int width = 3;
    constexpr double dx = 1.0 / width, ratio = 4, dt = ratio * dx / 16;
    Grid<width, 2, 2> grid;
    grid.initialize([](auto const& x) {
        double const a = 0.05 * std::sin(2 * std::numbers::pi * x[0]);
        double const b = 0.04 * std::cos(2 * std::numbers::pi * x[1]);
        return M2State<double, 2>(
            {3 + a + b, 0.1 + a, -0.15 + b, 0.08, 1.1, 0.03, 0.02, 0.95, -0.04});
    });
    auto const& u = grid.state();
    M2 initial{};
    for (int f = 0; f < 9; ++f) {
        initial[f] = u[f][0].sum();
    }
    double const first = u[0][0][0];
    constexpr double chi = 2;
    problems::Scattering<2, 2, true> transport;
    transport.advance(grid, dt, chi, chi * dx, ratio);
    EXPECT_GT(std::abs(u[0][0][0] - first), 1e-6);
    EXPECT_NEAR(u[0][0].sum(), initial[0], 1e-13);
    // Periodicity cancels spatial fluxes. ARK2's implicit stability
    // function acts on the global H and P - E I/3 independently.
    constexpr double z = chi * dt / ratio;
    constexpr double gamma = 1 - std::numbers::sqrt2 / 2;
    constexpr double decay = (1 + (2 * gamma - 1) * z) / ((1 + gamma * z) * (1 + gamma * z));
    for (int f = 1; f < 9; ++f) {
        double const isotropic = f == 4 || f == 7 ? initial[0] / 3 : 0;
        EXPECT_NEAR(u[f][0].sum(), isotropic + decay * (initial[f] - isotropic), 2e-13) << f;
    }
}

}    // namespace
