#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <numbers>
#include <string>
#include <type_traits>
#include <valarray>

#include <gtest/gtest.h>
#include <unistd.h>

#include "ader.hpp"
#include "hydro_boundary.hpp"
#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"
#include "weno.hpp"

namespace {

struct WenoUniform : testing::Test {
    std::string const saved = globalOptions.hydro.reconstruction;

    void SetUp() override {
        globalOptions.hydro.reconstruction = "weno";
    }
    void TearDown() override {
        globalOptions.hydro.reconstruction = saved;
    }
};

using Gas = EulerStateHLLC<double, 1>;

Gas uniformContact(double rho) {
    return Gas({0.5 * rho, rho, 1.5 + 0.125 * rho, Gas::entropyTracer(1.5)});
}

template <typename Method, int width, int order = 3, Degree degree = Degree::total>
using UniformLine = HyperSubgrid<double, 1, width, order, Method, EulerStateHLLC, degree>;

template <typename Method, int width>
double translate() {
    UniformLine<Method, width> grid;
    constexpr double k = 2 * std::numbers::pi;
    grid.initialize([](auto const& x) { return uniformContact(1 + 0.2 * std::sin(k * x[0])); });
    auto const& u = grid.state();
    double const mass = u.getDensity()[0].sum();
    double const momentum = u[0][0].sum();
    double const energy = u.getEnergy()[0].sum();
    constexpr double dt = 0.08 / width;
    for (int step = 0; step < width / 4; ++step) {
        grid.beginStep();
        if constexpr (std::is_same_v<Method, Ader>) {
            grid.template aderStep<false>(dt);
        } else {
            for (int s = 0; s < Method::stageCount(); ++s)
                grid.template subStep<false>(dt, s);
            grid.template endStep<false>();
        }
    }
    EXPECT_NEAR(u.getDensity()[0].sum(), mass, 2.e-12);
    EXPECT_NEAR(u[0][0].sum(), momentum, 2.e-12);
    EXPECT_NEAR(u.getEnergy()[0].sum(), energy, 2.e-12);
    double error = 0;
    auto const& rho = u.getDensity();
    for (int i = 0; i < width; ++i) {
        double const phase = k * ((i + 0.5) / width - 0.01);
        double const exact = 1 + 0.2 * std::sin(phase) * std::sin(k / (2 * width)) / (k / (2 * width));
        error += std::abs(exact - rho[0][i]);
        auto const modes = weno::reconstruct<double, 1, 3>(
            [&](auto const& offset) { return rho[0][(i + width + offset[0]) % width]; }, 1. / width);
        for (int m = 1; m < 3; ++m)
            EXPECT_NEAR(rho[m][i], modes[m], 1.e-14);
    }
    return error / width;
}

TEST_F(WenoUniform, TranslatePeriodicContact) {
    auto const check = []<typename Method>() {
        double const coarse = translate<Method, 32>();
        double const fine = translate<Method, 64>();
        EXPECT_GT(coarse, 6. * fine) << coarse << " vs " << fine;
        EXPECT_LT(fine, 2.e-6);
    };
    check.template operator()<Rk3Stage3<double>>();
    check.template operator()<Ader>();
}

TEST_F(WenoUniform, EveryRkStageUsesOnlyCurrentMeans) {
    using RK = Rk3Stage3<double>;
    constexpr int width = 11;
    UniformLine<RK, width, 3, Degree::tensor> grid;
    grid.initialize([](auto const& x) { return uniformContact(1 + 0.1 * x[0]); });
    double const dt = grid.beginStep();
    for (int s = 0; s < RK::stageCount(); ++s) {
        auto& delta = grid.subStep(dt, s);
        auto const& rho = grid.state().getDensity();
        for (int i = 0; i < width; ++i) {
            auto const modes = weno::reconstruct<double, 1, 3>(
                [&](auto const& p) { return rho[0][(width + i + p[0]) % width]; }, 1. / width);
            for (int m = 1; m < 3; ++m)
                EXPECT_NEAR(rho[m][i], modes[m], 1.e-14);
        }
        delta[1][1] = 1.e6;
    }
    grid.endStep();
    EXPECT_NEAR(grid.state().getDensity()[0].sum(), 1.05 * width, 1.e-13);
}

TEST_F(WenoUniform, CurvedContactPreservesMeansAndAvoidsVanishingSteps) {
    // A 20:1 stationary contact. In some cut cells the quadratic reconstructed
    // from positive averages has a negative Bernstein density control.
    constexpr int n = 24, cells = n * n;
    using Grid = HyperSubgrid<double, 2, n, 3, Rk3Stage3<double>, EulerStateHLLC>;
    Grid grid;
    grid.initialize([](auto const& x) {
        double const a = x[0] - .5, b = x[1] - .5;
        double const rho = a * a + b * b < .2 * .2 ? 20. : 1.;
        return EulerStateHLLC<double, 2>({0., 0., rho, 1.5, Gas::entropyTracer(1.5)});
    });
    auto const& rho = grid.state().getDensity();
    auto const initial = rho[0];
    int unresolved = 0;
    for (int i = 0; i < cells; ++i) {
        auto const raw = weno::reconstruct<double, 2, 3>([&](auto const& p) {
            return initial[((i / n + p[0] + n) % n) * n + (i % n + p[1] + n) % n];
        }, 1. / n);
        if (dgBernsteinMinimum<double, 2, 3, Degree::total>(raw) < 0.) {
            ++unresolved;
            for (int m = 1; m < 6; ++m)
                EXPECT_EQ(rho[m][i], 0.);
        }
    }
    ASSERT_GT(unresolved, 0);
    grid.initializeSpecies(2);
    double t = 0;
    for (int step = 0; step < 32 && t < .02; ++step)
        t += grid.advanceHydro(t, .02);
    EXPECT_DOUBLE_EQ(t, .02);
    for (int i = 0; i < cells; ++i) {
        EXPECT_NEAR(rho[0][i], initial[i], 1.e-12);
        EXPECT_NEAR(grid.state().getEnergy()[0][i], 1.5, 1.e-12);
        EXPECT_GT(grid.state().getTau()[0][i], 0.);
        std::array<double, 6> total{};
        for (int s = 0; s < 2; ++s) {
            std::array<double, 6> q{grid.species()[s * cells + i]};
            for (int m = 1; m < 6; ++m)
                q[m] = grid.speciesModes()[(5 * s + m - 1) * cells + i];
            EXPECT_GE((dgBernsteinMinimum<double, 2, 3, Degree::total>(q)), -1.e-13);
            for (int m = 0; m < 6; ++m)
                total[m] += q[m];
        }
        for (int m = 0; m < 6; ++m)
            EXPECT_NEAR(total[m], rho[m][i], 1.e-13);
        EXPECT_GT((dgBernsteinMinimum<double, 2, 3, Degree::total>(total)), 0.);
    }
}

TEST_F(WenoUniform, ModalRestartRebuildsFromAveragesBeforeCfl) {
    using Grid = UniformLine<Rk3Stage3<double>, 12>;
    Grid original, replay, reference;
    auto const init = [](auto const& x) { return uniformContact(1. + .1 * x[0]); };
    globalOptions.hydro.reconstruction = "modal";
    original.initialize(init);
    std::filesystem::path const file = std::filesystem::path(testing::TempDir()) /
        ("octoII_weno_" + std::to_string(getpid()) + ".h5");
    original.writeCheckpoint(file, 7, .125);
    globalOptions.hydro.reconstruction = "weno";
    reference.initialize(init);
    auto const step = replay.readCheckpoint(file, .25);
    std::filesystem::remove(file);
    EXPECT_EQ(step.cycle, 7);
    EXPECT_EQ(step.time, .125);
    auto const& ref = reference.state().getDensity();
    auto const& rho = replay.state().getDensity();
    EXPECT_NE(original.state().getDensity()[1][0], ref[1][0]);
    for (int m = 0; m < 3; ++m)
        EXPECT_EQ(std::abs(ref[m] - rho[m]).max(), 0.);
    EXPECT_EQ(reference.beginStep(), replay.beginStep());
}

template <typename T>
using WallState = EulerStateHLLC<T, 2>;

TEST_F(WenoUniform, FourthOrderWallsMirrorEachLayerAndContinueHydrostaticPressure) {
    constexpr int n = 5;
    using State = std::array<std::array<std::array<double, n * n>,
        kModeSize<2, 4, Degree::total>>, WallState<double>::fieldCount()>;
    Box<2, int> const box(n);
    HydroBoundary const wall{.reflectY = true, .gravity = .25};
    for (int const end : {0, n - 1}) {
        State u{};
        forEach(box, [&](auto const& x) {
            auto const i = box.flatten(x);
            double const y = (x[1] + .5) / n;
            u[1][0][i] = .1 * (y - (end ? 1. : 0.));
            u[2][0][i] = 1.;
            u[3][0][i] = 1.5 + y * wall.gravity * HydroBoundary::State::kInverseGammaMinusOne;
        });
        weno::block<double, 2, 4, Degree::total, n, true, WallState>(
            box, 1. / n, wall, u, u, [](int) { return false; });
        EXPECT_NEAR(u[1][1][end], .01, 1.e-14);
        EXPECT_NEAR(u[3][1][end], .1 * wall.gravity * HydroBoundary::State::kInverseGammaMinusOne,
            1.e-14);
    }
}

TEST_F(WenoUniform, ReflectingWallUsesNormalMomentumParity) {
    HyperSubgrid<double, 2, 5, 3, Rk3Stage3<double>, EulerStateHLLC, Degree::total, void,
        TransverseShocks<2>, HydroBoundary> grid;
    grid.domain.reflectY = true;
    grid.initialize([](auto const& x) {
        double const v = 0.1 * x[1];
        return EulerStateHLLC<double, 2>({0., v, 1., 1.5 + 0.5 * v * v, Gas::entropyTracer(1.5)});
    });
    EXPECT_NEAR(grid.state()[1][1][0], 0.01, 1.e-14);
    EXPECT_NEAR(grid.state()[1][2][0], 0., 1.e-14);
    grid.advanceHydro(0., 1.e-4);
    EXPECT_NEAR(grid.state().getDensity()[0].sum(), 25., 1.e-13);
}

}    // namespace
