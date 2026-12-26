// Analytic checks on a rotating mesh, including both sides of a periodic seam.
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <valarray>

#include <gtest/gtest.h>

#include "amr_frame.hpp"
#include "amr_hydro.hpp"
#include "euler_state.hpp"
#include "options.hpp"

namespace {

using State = EulerStateHLLC<double, 3>;
using amr::LayoutMode;
using amr::TimeStepping;
constexpr Options::Grid::Omega kOmega{1, -2, 2};

State gas(double rho, AmrFrame::Vector const& velocity = {}) {
    State state;
    state.setDensity(rho);
    double energy = 1.5;
    for (int d = 0; d < 3; ++d) {
        state[d] = rho * velocity[d];
        energy += 0.5 * state[d] * velocity[d];
    }
    state.setEnergy(energy);
    state.setTau(state.entropyTracer(1.5));
    return state;
}

template <typename Mesh>
void checkMixedFaces(TimeStepping stepping) {
    SCOPED_TRACE(stepping == TimeStepping::subcycle ? "subcycled" : "synchronized");
    Mesh mesh(4, 1, LayoutMode::patch, 4, kOmega);
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});

    // Inertially uniform momentum changes components only through the rotation of the axes.
    AmrFrame::Vector const velocity{0.375, -0.125, 0.25};
    mesh.initialize([&](auto const&) { return gas(1, velocity); });
    constexpr double end = 0.0005;
    ASSERT_EQ(mesh.advance(0, end, stepping), end);
    EXPECT_EQ(mesh.lastFineSteps(), stepping == TimeStepping::subcycle ? 2 : 1);
    auto const expected = mesh.frame(end).toGridVector(velocity);
    auto const totals = mesh.totals();
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(totals[d], expected[d], 1.e-11);
    }
    EXPECT_NEAR(totals[0] - 2 * totals[1] + 2 * totals[2], 1.125, 2.e-13);
    EXPECT_NEAR(totals[3], 1., 2.e-13);
    EXPECT_NEAR(totals[4], gas(1, velocity).getEnergy(), 2.e-13);

    if (stepping == TimeStepping::synchronized) {
        // The volume and surface terms must cancel locally for every spatial test function.
        auto const uniform = gas(1, expected);
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            for (std::size_t f = 0; f < uniform.size(); ++f) {
                auto const& modes = mesh.state(p)[f];
                for (std::size_t m = 0; m < modes.size(); ++m) {
                    EXPECT_LT(std::abs(modes[m] - (m == 0 ? uniform[f] : 0.)).max(), 1.e-11);
                }
            }
        }
    }

    // For a stationary contact at x=1/2 the relative x speed is 2(y+z-1).
    // It has one sign on each sampled face, so the center speed integrates it exactly.
    mesh.initialize([](auto const& x) { return gas(x[0] < 0.5 ? 1. : 2.); });
    constexpr double dt = 1.e-7;
    ASSERT_EQ(mesh.advance(0, dt, stepping), dt);
    auto const rate = [&](std::size_t patch, amr::PointD<3> cell) {
        auto const i = mesh.region(patch).box.flatten(cell);
        return (mesh.state(patch).getDensity()[0][i] - (patch == 0 ? 1. : 2.)) / dt;
    };
    // A unit density jump gives |speed|/h in the receiving cell.
    EXPECT_NEAR(rate(0, {1, 0, 0}), 6., 2.e-4);
    EXPECT_NEAR(rate(1, {4, 6, 6}), -10., 2.e-4);
    EXPECT_NEAR(rate(0, {0, 3, 3}), 6., 2.e-4);
    EXPECT_NEAR(rate(1, {7, 1, 0}), -12., 2.e-4);
    EXPECT_NEAR(mesh.totals()[3], 1.5, 2.e-13);
}

TEST(RotatingHydro, RungeKuttaOnMixedFaces) {
    checkMixedFaces<amr::Hydro3D>(TimeStepping::synchronized);
    checkMixedFaces<amr::Hydro3D>(TimeStepping::subcycle);
}

TEST(RotatingHydro, AderOnMixedFaces) {
    checkMixedFaces<amr::AderHydro3D>(TimeStepping::synchronized);
    checkMixedFaces<amr::AderHydro3D>(TimeStepping::subcycle);
}

template <typename Mesh>
void checkExpandingRotation(RotationClock clock, TimeStepping stepping) {
    SCOPED_TRACE(clock == RotationClock::physical ? "physical" : "supercomoving");
    SCOPED_TRACE(stepping == TimeStepping::subcycle ? "subcycled" : "synchronized");
    constexpr double a0 = 0.75, rate = 60, omega = 3;
    Mesh mesh(4, 1, LayoutMode::patch, 4, {0, 0, omega, clock}, {.initial = a0, .rate = rate});
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
    AmrFrame::Vector const v{0.375, -0.125, 0.25};
    mesh.initialize([&](auto const&) { return gas(1, v); });

    // Advance twice to check that the second step uses the correct epoch.
    // For linear expansion the exact drift from the initial epoch is t/(a0 a(t)).
    constexpr double dt = 0.0005;
    for (int i = 1; i <= 2; ++i) {
        double const t = i * dt;
        ASSERT_EQ(mesh.advance((i - 1) * dt, t, stepping), dt);
        EXPECT_EQ(mesh.lastFineSteps(), stepping == TimeStepping::subcycle ? 2 : 1);
        double const drift = t / (a0 * (a0 + rate * t));
        double const angle = omega * (clock == RotationClock::physical ? t : drift);
        double const c = std::cos(angle), s = std::sin(angle);
        double const a3 = a0 * a0 * a0, a4 = a3 * a0;
        // Inertial peculiar momentum redshifts as 1/a. The stored total only rotates.
        auto const totals = mesh.totals();
        EXPECT_NEAR(totals[0], a4 * (c * v[0] + s * v[1]), 2e-9);
        EXPECT_NEAR(totals[1], a4 * (c * v[1] - s * v[0]), 2e-9);
        EXPECT_NEAR(totals[2], a4 * v[2], 2e-13);
        EXPECT_NEAR(totals[3], a3, 2e-13);
        EXPECT_NEAR(totals[4], a4 * a0 * gas(1, v).getEnergy(), 2e-13);
        // A common flux conserves the total even if a stage uses the wrong
        // level's time. Check individual cells on both sides of the interface.
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const& density = mesh.state(p).getDensity()[0];
            EXPECT_LT(std::abs(density - a3).max(), 1.e-7);
        }
    }
}

TEST(RotatingHydro, ExpandingMixedFacesUseSelectedClock) {
    for (auto clock : {RotationClock::physical, RotationClock::supercomoving}) {
        for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
            checkExpandingRotation<amr::Hydro3D>(clock, stepping);
            checkExpandingRotation<amr::AderHydro3D>(clock, stepping);
        }
    }
}

TEST(RotatingHydro, SubcycledAngularFluxPreservesStationaryGas) {
    // Simpson or Lobatto quadrature on one large interval and on two small
    // intervals must transport the same volume across the periodic seam.
    auto const check = []<class Mesh>(double rate) {
        SCOPED_TRACE(rate);
        Mesh mesh(4, 1, LayoutMode::patch, 4, {0, 0, 1}, {.rate = rate});
        mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
        auto const uniform = gas(1);
        mesh.initialize([&](auto const&) { return uniform; });
        ASSERT_EQ(mesh.advance(0, 0.001, TimeStepping::subcycle), 0.001);
        ASSERT_EQ(mesh.lastFineSteps(), 2);
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            for (std::size_t f = 0; f < uniform.size(); ++f) {
                auto const& modes = mesh.state(p)[f];
                for (std::size_t m = 0; m < modes.size(); ++m) {
                    EXPECT_LT(std::abs(modes[m] - (m == 0 ? uniform[f] : 0.)).max(), 1.e-13);
                }
            }
        }
    };
    for (double rate : {-100., 100.}) {
        check.operator()<amr::Hydro3D>(rate);
        check.operator()<amr::AderHydro3D>(rate);
    }
}

TEST(RotatingHydro, ScaledCflMatchesEquivalentFixedMesh) {
    // At constant a=2, ds=dt/4. Match the density, pressure and spin in s units.
    for (auto clock : {RotationClock::physical, RotationClock::supercomoving}) {
        double const factor = clock == RotationClock::physical ? 4. : 1.;
        amr::Hydro3D fixed(4, 0, LayoutMode::patch, 4, {factor, -2 * factor, 2 * factor});
        amr::Hydro3D scaled(4, 0, LayoutMode::patch, 4, {1, -2, 2, clock}, {.initial = 2});
        fixed.initialize([](auto const&) {
            auto state = gas(8);
            state.setEnergy(48);
            state.setTau(State::entropyTracer(48.));
            return state;
        });
        scaled.initialize([](auto const&) { return gas(1); });
        double const ds = fixed.advance(0, 1);
        EXPECT_NEAR(scaled.advance(0, 1), 4 * ds, 2e-14);
        amr::Hydro3D slow(4, 0, LayoutMode::patch, 4, {1, -2, 2, clock},
            {.initial = 2, .rate = 1e-12});
        slow.initialize([](auto const&) { return gas(1); });
        EXPECT_NEAR(slow.advance(0, 1), 4 * ds, 2e-14);
    }
}

TEST(RotatingHydro, RejectsZeroDriftBeforeAveragingTheAngularRate) {
    amr::Hydro3D mesh(4, 0, LayoutMode::patch, 4, {0, 0, 1}, {.initial = 1e13, .rate = 1});
    mesh.initialize([](auto const&) { return gas(1); });
    EXPECT_THROW(mesh.advance(0, 1e-300), std::runtime_error);
}

TEST(RotatingHydro, CoarseningPreservesMeansWithoutCollapsingCfl) {
    for (auto const omega : {Options::Grid::Omega{}, kOmega}) {
        SCOPED_TRACE(omega.rotating());
        amr::Hydro3D mesh(4, 1, LayoutMode::patch, 4, omega);
        mesh.reset({{1, amr::Region<3>(8)}});

        // Projecting a step of height 2a onto the parent gives a linear
        // coefficient 3a/2. The low face would have rho = 5e-7 at fixed
        // momentum, despite both children having well resolved densities.
        mesh.initialize([](auto const& x) {
            auto u = gas(0.5, {0.25, 0., 0.});
            double const change = (x[2] < 0.125 ? -1. : 1.) * (1. - 1.e-6) / 3.;
            u.setDensity(u.getDensity() + change);
            u.setEnergy(u.getEnergy() + 0.5 * change);
            return u;
        });
        auto const before = mesh.totals();
        mesh.regrid({{0, amr::Region<3>(4)}});
        auto const after = mesh.totals();
        for (std::size_t f = 0; f < before.size(); ++f) {
            EXPECT_NEAR(after[f], before[f], 2.e-14);
        }
        auto const& coarse = mesh.state(0);
        EXPECT_NEAR(coarse.getDensity()[0][0], 0.5, 2.e-14);
        EXPECT_NEAR(coarse.getDensity()[1][0], 0.45, 2.e-14);
        EXPECT_NEAR(coarse.getEnergy()[1][0], 0.225, 2.e-14);
        EXPECT_EQ(mesh.advance(0, 1.e-4), 1.e-4);
    }
}

TEST(RotatingHydro, CflIncludesMotionAtCellCorners) {
    amr::Hydro3D mesh(4, 0, LayoutMode::octree, 2, kOmega);
    mesh.initialize([](auto const&) { return gas(1); });
    // Maxima of |omega cross r| by component are 2, 1.5 and 1.5.
    double const rate = 4 * (3 * std::sqrt(State::kGamma) + 5);
    double const dt = mesh.advance(0, 1);
    EXPECT_GT(dt, 0.);
    EXPECT_LE(dt, (1 + 1.e-13) / ((2 * mesh.order - 1) * rate));
}

}    // namespace
