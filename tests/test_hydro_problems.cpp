#include <array>
#include <cmath>
#include <stdexcept>
#include <valarray>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "hydro_boundary.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"
#include "runge_kutta.hpp"

namespace {

double pressure(EulerState<double, 2> const& state) {
    auto const [mx, my] = state.getMomentum();
    return (state.getEnergy() - 0.5 * (mx * mx + my * my) / state.getDensity()) * (2.0 / 3.0);
}

TEST(HydroProblems, UnlimitedStepStillRetriesAnInvalidEulerMean) {
    HyperSubgrid<double, 2, 2, 1, Rk1Stage1<double>, EulerStateHLLC, Degree::total,
        void, TransverseShocks<2>, HydroBoundary> grid;
    grid.domain.gravity = -.5;
    grid.initialize([](auto const&) { return problems::hydroState(1, 0, .1, .001); });
    // A full step subtracts .01 from .0065, even though the transport CFL allows it.
    EXPECT_DOUBLE_EQ(grid.advanceHydro<false>(0, .2), .1);
    EXPECT_NEAR(grid.state().getEnergy()[0][0], .0015, 1e-17);
    EXPECT_NEAR(grid.domain.work, -.02, 1e-16);
}

TEST(HydroProblems, BoundaryFailureRestoresThePreStepState) {
    HyperSubgrid<double, 2, 2, 1, Rk2Stage2<double>, EulerStateHLLC, Degree::total,
        void, TransverseShocks<2>, HydroBoundary> grid;
    grid.domain.gravity = -.5;
    grid.domain.inflow = [](std::array<double, 2> const&, double t) {
        if (t > 0) {
            throw std::runtime_error("inflow unavailable");
        }
        return problems::hydroState(1, 0, 0, 1);
    };
    grid.initialize([](auto const&) { return problems::hydroState(1, 0, 0, 1); });
    auto const initial = grid.state();
    EXPECT_THROW(grid.advanceHydro(0, .001), std::runtime_error);
    EXPECT_EQ(grid.domain.time, 0);
    EXPECT_EQ(grid.domain.work, 0);
    for (int f = 0; f < initial.fieldCount(); ++f) {
        EXPECT_TRUE((grid.state()[f][0] == initial[f][0]).min());
    }
}

TEST(HydroProblems, MixingColdMovingContactPreservesPressure) {
    // The kinetic energy is large enough that the thermal contribution rounds away.
    auto const left = problems::hydroState(1.0, 0x1p28, 0.0, 1.0);
    auto const right = problems::hydroState(8.0, 0x1p28, 0.0, 1.0);
    auto mixed = left;
    for (int f = 0; f < mixed.fieldCount(); ++f) {
        mixed[f] = 0.5 * (left[f] + right[f]);
    }
    EXPECT_EQ(mixed.getDensity(), 4.5);
    EXPECT_TRUE(mixed.useTau(mixed.energyResidual(1.0 / mixed.getDensity())));
    EXPECT_DOUBLE_EQ(mixed.getPressure(), 1.0);
}

TEST(HydroProblems, SedovInjectsUnitEnergyIntoFourCentralCells) {
    for (int const width : {8, 64}) {
        double excess = 0.0;
        for (int j = 0; j < width; ++j) {
            for (int i = 0; i < width; ++i) {
                auto const state = problems::sedov({(i + 0.5) / width, (j + 0.5) / width}, width);
                EXPECT_EQ(state.getDensity(), 1.0);
                EXPECT_EQ(state.getMomentum(), (std::array<double, 2>{0.0, 0.0}));
                EXPECT_NEAR(std::pow(state.getTau(), state.kGamma), state.getEnergy(),
                    2e-15 * state.getEnergy());
                double const energy = (state.getEnergy() - 1.5e-4) / (width * width);
                bool const central = (i == width / 2 - 1 || i == width / 2) &&
                    (j == width / 2 - 1 || j == width / 2);
                EXPECT_NEAR(energy, central ? 0.25 : 0.0, 1e-16);
                excess += energy;
            }
        }
        EXPECT_NEAR(excess, 1.0, 1e-14);
    }
}

TEST(HydroProblems, NohHasUnitRadialSpeedAndTimeDependentInflow) {
    auto const center = problems::noh({0.5, 0.5});
    EXPECT_EQ(center.getMomentum(), (std::array<double, 2>{0, 0}));
    EXPECT_EQ(center.getDensity(), 1);
    auto const initial = problems::noh({0.8, 0.9});
    EXPECT_EQ(initial.getDensity(), 1);
    EXPECT_NEAR(initial[0], -0.6, 1e-15);
    EXPECT_NEAR(initial[1], -0.8, 1e-15);
    EXPECT_NEAR(initial.getPressure(), 1e-6, 1e-18);
    auto const inflow = problems::noh({0.5, 0}, 0.25);
    EXPECT_EQ(inflow.getDensity(), 1.5);
    EXPECT_EQ(inflow[1], 1.5);
    EXPECT_NEAR(pressure(inflow), 1e-6, 1e-15);
}

TEST(HydroProblems, NohMomentRoomIsIndependentOfDensityUnits) {
    for (double scale : {0x1p-600, 1., 0x1p600}) {
        auto mean = problems::hydroState(scale, 0., 0., scale);
        std::array<std::array<double, 6>, 5> modes{};
        for (int f = 0; f < mean.fieldCount(); ++f)
            modes[f][0] = mean[f];
        double room = 1.;
        EXPECT_EQ(problems::NohLimiter<3>::limit(mean, modes, 1., &room), 1.);
        EXPECT_DOUBLE_EQ(room, 1. / 12);
    }
}

TEST(HydroProblems, NohLimitsColdMomentumOvershootsWithoutChangingTheMean) {
    auto mean = problems::noh({0.0, 0.5});
    std::array<std::array<double, 6>, 5> modes{};
    for (int f = 0; f < mean.fieldCount(); ++f) {
        modes[f][0] = mean[f];
    }
    EXPECT_EQ(problems::NohLimiter<3>::limit(mean, modes, 1.0), 1);
    modes[0][1] = 0.5;
    double const theta = problems::NohLimiter<3>::limit(mean, modes, 1.0);
    EXPECT_GT(theta, 0);
    EXPECT_LT(theta, 1);
    EXPECT_GT(mean.getEnergy() - 0.5 * std::pow(1 + theta * 0.5, 2), 0);
    mean.setEnergy(0.5);
    modes[3][0] = 0.5;
    EXPECT_EQ(problems::NohLimiter<3>::limit(mean, modes, 1.0), 0);
}

TEST(HydroProblems, SlipWallsReflectNormalMomentumAndTransportNoMassOrEnergy) {
    HydroBoundary const walls{.reflectY = true};
    auto const gas = problems::hydroState(1, 0.25, 0.1, 1);
    for (int side : {-1, 1}) {
        auto const flux = walls.flux(gas, {}, 1, side);
        EXPECT_NEAR(flux.getDensity(), 0, 1e-15);
        EXPECT_NEAR(flux.getEnergy(), 0, 1e-15);
        EXPECT_NEAR(flux.getTau(), 0, 1e-15);
        EXPECT_NEAR(flux[0], 0, 1e-15);
        EXPECT_GT(side * (flux[1] - 1), 0);
    }
}

TEST(HydroProblems, RayleighTaylorHasHeavyGasAboveAndAConfinedPerturbation) {
    auto const lower = problems::rayleighTaylor({0.5, 0.25});
    auto const upper = problems::rayleighTaylor({0.5, 0.75});
    EXPECT_EQ(lower.getDensity(), 1);
    EXPECT_EQ(upper.getDensity(), 2);
    EXPECT_DOUBLE_EQ(pressure(lower), 2.625);
    EXPECT_DOUBLE_EQ(pressure(upper), 2.25);
    EXPECT_DOUBLE_EQ(problems::rayleighTaylor({0.5, 0.5})[1], 0.02);
    for (double const y : {0.0, 1.0}) {
        EXPECT_EQ(problems::rayleighTaylor({0.5, y})[1], 0);
    }
}

TEST(HydroProblems, PhysicalFacesAndGravityInRungeKuttaStages) {
    char name[] = "hydro_boundary_test";
    char binding[] = "--hpx:use-process-mask";
    char* argv[] = {name, binding, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char**) {
        constexpr int width = 24;
        using NohGrid = HyperSubgrid<double, 2, width, 3, Rk3Stage3<double>, EulerStateHLLC,
            Degree::total, problems::NohLimiter<3>, TransverseShocks<2>, HydroBoundary>;
        using Grid = HyperSubgrid<double, 2, width, 3, Rk3Stage3<double>, EulerStateHLLC,
            Degree::total, void, TransverseShocks<2>, HydroBoundary>;
        auto const advance = [](auto& grid, double end) {
            grid.applyLimiter();
            for (double time = 0; time < end;) {
                time += grid.advanceHydro(time, end);
            }
        };
        {
            NohGrid grid;
            grid.domain.inflow = problems::noh;
            grid.initialize([](auto const& x) { return problems::noh(x); });
            advance(grid, 0.3);
            auto const& state = grid.state();
            auto const& rho = state.getDensity()[0];
            auto const& energy = state.getEnergy()[0];
            auto const [massIn, energyIn] = problems::nohInflow(0, 0.3);
            EXPECT_NEAR(rho.sum() / (width * width), 1 + massIn, 1e-10);
            EXPECT_NEAR(energy.sum() / (width * width), 0.5000015 + energyIn, 1e-10);
            EXPECT_GT(rho[(width + 1) * (width / 2)], 8);
            EXPECT_NEAR(rho[0], 1 + 0.3 * std::sqrt(2.0), 0.1);
        }

        {
            Grid mirror;
            mirror.domain.reflectY = true;
            mirror.initialize([](auto const& x) {
                auto state = problems::hydroState(1 + x[1], 0, 0, 1);
                state[0] = x[0] * x[1];
                state[1] = x[1];
                return state;
            });
            for (int side : {-1, 1}) {
                auto const padded = mirror.createSinglePaddedSubgrid(Face<2>(1, side));
                int const ghost = side < 0 ? 0 : width;
                int const inner = ghost - side;
                // Graded modes 1 and 4 are y and xy, respectively.
                EXPECT_NEAR(padded.getDensity()[1][ghost], -0.5 / width, 1e-14);
                EXPECT_NEAR(padded[1][1][ghost], 0.5 / width, 1e-14);
                EXPECT_EQ(padded[1][0][ghost], -padded[1][0][inner]);
                EXPECT_NEAR(padded[0][4][ghost], -0.25 / (width * width), 1e-14);
                EXPECT_EQ(padded[0][2][ghost], padded[0][2][inner]);
            }
        }

        // A stationary density jump and linear pressure profile are exactly
        // representable, including in both cells adjacent to a reflecting wall.
        Grid grid;
        auto const& state = grid.state();
        auto const& rho = state.getDensity()[0];
        auto const& energy = state.getEnergy()[0];
        grid.domain = {.reflectY = true, .gravity = problems::kRayleighTaylorGravity};
        grid.initialize([](auto const& x) { return problems::rayleighTaylor(x, 0); });
        advance(grid, 0.05);
        EXPECT_LT(std::abs(state[1][0]).max(), 1e-12);
        EXPECT_NEAR(rho.min(), 1, 1e-12);
        EXPECT_NEAR(rho.max(), 2, 1e-12);
        grid.initialize([](auto const& x) { return problems::rayleighTaylor(x); });
        double const initial = energy.sum();
        grid.domain.work = 0;
        advance(grid, 0.05);
        EXPECT_LT(grid.domain.work, 0);
        EXPECT_NEAR(energy.sum() - initial, grid.domain.work, 1e-10);
        EXPECT_NEAR(rho.sum() / (width * width), 1.5, 1e-12);
        EXPECT_LT(rho[(width + 1) * (width / 2)], 2);
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

TEST(HydroProblems, KelvinHelmholtzHasTwoSmoothShearsAndASinglePerturbationMode) {
    for (double const y : {0.25, 0.75}) {
        auto const state = problems::kelvinHelmholtz({0.125, y});
        EXPECT_EQ(state.getDensity(), 1.5);
        EXPECT_EQ(state.getMomentum(0), 0.0);
        EXPECT_DOUBLE_EQ(state.getMomentum(1), 0.015);
        EXPECT_DOUBLE_EQ(pressure(state), 2.5);
    }
    double const tail = 0.5 * std::exp(-1.0);
    for (double const y : {0.225, 0.775, 0.275, 0.725}) {
        auto const state = problems::kelvinHelmholtz({0.375, y});
        bool const dense = y > 0.25 && y < 0.75;
        EXPECT_NEAR(state.getDensity(), dense ? 2.0 - tail : 1.0 + tail, 1e-15);
        EXPECT_NEAR(
            state.getMomentum(0) / state.getDensity(), dense ? tail - 0.5 : 0.5 - tail, 1e-15);
        EXPECT_DOUBLE_EQ(state.getMomentum(1) / state.getDensity(), -0.01);
        EXPECT_DOUBLE_EQ(pressure(state), 2.5);
    }
}

TEST(HydroProblems, GreshoBalancesCentrifugalAccelerationWithPressure) {
    auto const center = problems::gresho({0.5, 0.5});
    EXPECT_DOUBLE_EQ(pressure(center), 5.0);
    EXPECT_EQ(center.getMomentum(), (std::array<double, 2>{0.0, 0.0}));
    auto const peak = problems::gresho({0.5, 0.7});
    EXPECT_NEAR(peak.getMomentum(0), -1.0, 1e-15);
    EXPECT_EQ(peak.getMomentum(1), 0.0);
    EXPECT_DOUBLE_EQ(pressure(peak), 5.5);

    for (double const r : {0.1, 0.3, 0.45}) {
        auto const state = problems::gresho({0.5 + r, 0.5});
        double const v = state.getMomentum(1);
        EXPECT_EQ(state.getDensity(), 1.0);
        EXPECT_EQ(state.getMomentum(0), 0.0);
        EXPECT_NEAR(v, r < 0.4 ? 0.5 : 0.0, 1e-15);
        constexpr double h = 1e-6;
        double const left = pressure(problems::gresho({0.5 + r - h, 0.5}));
        double const right = pressure(problems::gresho({0.5 + r + h, 0.5}));
        EXPECT_NEAR((right - left) / (2 * h), v * v / r, 5e-9);
    }
}

}    // namespace
