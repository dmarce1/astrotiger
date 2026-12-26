#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <numbers>
#include <stdexcept>
#include <string>
#include <valarray>
#include <vector>

#include <gtest/gtest.h>
#include <unistd.h>

#include "amr_gravity.hpp"
#include "amr_io.hpp"
#include "dark_matter.hpp"

namespace {

using std::numbers::pi;
using amr::TimeStepping;

TEST(AmrGravity, PeriodicFourierModeMatchesDiscretePoissonAndGradient) {
    constexpr int n = 8;
    amr::Hydro3D mesh(n, 0);
    auto const &box = mesh.region(0).box;
    auto &rho = mesh.state(0)[3][0];
    forEach(box, [&](auto x) {
        rho[box.flatten(x)] = 1 + 0.25 * std::sin(2 * pi * (x[0] + 0.5) / n);
    });
    double const length = 3;
    double const G = 0.5;
    amr::PeriodicGravity gravity(mesh, length, G);
    ASSERT_EQ(gravity.width(), n);
    EXPECT_LE(gravity.residual(), 1.e-11);
    EXPECT_LT(gravity.potentialEnergy(), 0);
    double const amplitude = 2 * pi * G * 0.25 * length / (n * std::tan(pi / n));
    forEach(box, [&](auto x) {
        auto const &g = gravity.acceleration(0, box.flatten(x));
        EXPECT_NEAR(g[0], amplitude * std::cos(2 * pi * (x[0] + 0.5) / n), 3.e-10);
        EXPECT_NEAR(g[1], 0., 3.e-10);
        EXPECT_NEAR(g[2], 0., 3.e-10);
    });
}

TEST(AmrGravity, NonDyadicPatchWidthPreservesUniformBackground) {
    amr::Hydro3D mesh(12, 0);
    mesh.state(0)[3][0] = 1.;
    amr::PeriodicGravity gravity(mesh, 1., 1.);
    ASSERT_EQ(gravity.width(), 16);
    for (size_t i = 0; i < mesh.cells(); ++i) {
        for (double value : gravity.acceleration(0, i)) {
            EXPECT_NEAR(value, 0., 2.e-14);
        }
    }
}

using Gas = EulerStateHLLC<double, 3>;

Gas stationary(double rho) {
    return Gas({0, 0, 0, rho, 1.5, Gas::entropyTracer(1.5)});
}

void split(auto &mesh) {
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
}

TEST(AmrGravity, ForceLookupCannotCrossPatchBoundaries) {
    amr::Hydro3D mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto x) { return stationary(x[0] < .5 ? 2. : 1.); });
    amr::PeriodicGravity gravity(mesh, 1., 1.);
    size_t const n = mesh.region(0).box.volume();
    EXPECT_NO_THROW(gravity.acceleration(0, n - 1));
    EXPECT_THROW(gravity.acceleration(0, n), std::out_of_range);
    EXPECT_THROW(gravity.acceleration(mesh.size(), 0), std::out_of_range);
}

template <typename Mesh>
void checkGravity(TimeStepping stepping) {
    Mesh mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto x) { return stationary(x[0] < 0.5 ? 2. : 1.); });
    amr::PeriodicGravity gravity(mesh, 3., 1.);
    ASSERT_EQ(gravity.width(), 8);
    double const dt = 1.e-6;
    std::array<double, 2> expected{};
    for (size_t p = 0; p < mesh.size(); ++p) {
        expected[p] = mesh.state(p)[3][0][0] * gravity.acceleration(p, 0)[0] * dt;
        ASSERT_GT(std::abs(expected[p]), 1.e-7);
    }
    // A stationary contact has no momentum source except self-gravity.
    // The first-order impulse uses the physical dt on both leaf levels.
    ASSERT_EQ(gravity.advance(0., dt, stepping), dt);
    EXPECT_EQ(mesh.lastFineSteps(), stepping == TimeStepping::subcycle ? 2 : 1);
    for (size_t p = 0; p < mesh.size(); ++p) {
        EXPECT_NEAR(mesh.state(p)[0][0][0], expected[p], 1.e-10);
    }
    auto const totals = mesh.totals();
    EXPECT_NEAR(totals[3], 1.5, 1.e-12);
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(totals[d], 0., 1.e-12);
    }
    ASSERT_TRUE(gravity.adapt(10.));
    EXPECT_EQ(gravity.width(), 4);
    EXPECT_LT(gravity.potentialEnergy(), 0.);
    EXPECT_EQ(gravity.advance(dt, 2 * dt, stepping), dt);
    EXPECT_NEAR(mesh.totals()[3], 1.5, 1.e-12);
}

TEST(AmrGravity, SynchronizedAndSubcycledPatchKicksUseThePhysicalStep) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkGravity<amr::Hydro3D>(mode);
        checkGravity<amr::AderHydro3D>(mode);
    }
}

template <typename Mesh>
void checkWorker(TimeStepping stepping) {
    Mesh reference(4, 1);
    split(reference);
    reference.initialize([](auto x) { return stationary(1 + 0.125 * std::sin(2 * pi * x[0])); });
    typename Mesh::Layout const layout{reference.region(0), reference.region(1)};
    // Exercise the ownership, halo and gravity collective paths on the
    // standalone test runtime. A new batch must reconstruct the same force.
    Mesh worker(4, 1, layout, {0, 0});
    for (size_t p = 0; p < worker.size(); ++p) {
        worker.state(p) = reference.state(p);
    }
    constexpr double length = 3, constant = 0.25;
    amr::PeriodicGravity gravity(reference, length, constant);
    double time = 0;
    for (double end : {1.e-5, 2.e-5}) {
        double const initial = gravity.potentialEnergy();
        double const dt = gravity.advance(time, end, stepping);
        auto const result = amr::distributed::evolveGravity(
            worker, time, end, 1, stepping, length, constant);
        EXPECT_EQ(result.time, Mesh::Grid::stepEndTime(time, dt, end));
        EXPECT_EQ(result.cycles, 1);
        EXPECT_EQ(result.fineSteps, size_t(reference.lastFineSteps()));
        EXPECT_EQ(result.updates, reference.lastCellUpdates());
        EXPECT_EQ(result.poissonWidth, gravity.width());
        EXPECT_NEAR(result.initialPotential, initial, 1.e-12);
        EXPECT_NEAR(result.finalPotential, gravity.potentialEnergy(), 1.e-12);
        EXPECT_LE(result.residual, 1.e-11);
        EXPECT_EQ(result.gravityBytes, 0u);
        EXPECT_EQ(result.gravityPackets, 0u);
        for (size_t p = 0; p < worker.size(); ++p) {
            auto const &a = worker.state(p);
            auto const &b = reference.state(p);
            for (size_t f = 0; f < a.size(); ++f) {
                for (size_t m = 0; m < a[f].size(); ++m) {
                    EXPECT_LE(std::abs(a[f][m] - b[f][m]).max(), 3.e-12);
                }
            }
        }
        time = result.time;
    }
}

TEST(AmrGravity, OwnerBatchesPreserveEveryModeAndGravityDiagnostics) {
    for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkWorker<amr::Hydro3D>(stepping);
        checkWorker<amr::AderHydro3D>(stepping);
    }
}

template <typename Mesh>
void checkRetry(TimeStepping stepping) {
    Mesh mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto) { return stationary(1.); });
    constexpr double dt = 1.e-4;
    typename Mesh::Kick const source{[](size_t p, auto &u, double half) {
        u[0][0] += half;
        if (p == 1 && half > 0.375 * dt) {
            throw typename Mesh::Grid::InvalidMean{};
        }
    }, 1.};
    ASSERT_EQ(mesh.advance(0., dt, stepping, source), dt / 2);
    EXPECT_NEAR(mesh.totals()[0], dt / 4, 1.e-14);
}

TEST(AmrGravity, RetryDiscardsEveryRejectedImpulse) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkRetry<amr::Hydro3D>(mode);
        checkRetry<amr::AderHydro3D>(mode);
    }
}

template <typename Mesh>
void checkMixedGravity(TimeStepping stepping) {
    Mesh mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto x) { return stationary(x[0] < 0.5 ? 2. : 1.); });
    constexpr double length = 3, volume = length * length * length;
    std::vector<dark_matter::Particle> bodies{
        {{0.73, 1.9, 0.12}, {}, 0.25}, {{1.8, 0.3, 1.5}, {}, 0.125}};
    amr::PeriodicGravity gravity(mesh, length, 1., bodies);
    ASSERT_EQ(gravity.width(), 8);
    double const dt = 1.e-5;
    auto const check = [&] {
        auto const gas = mesh.totals();
        EXPECT_NEAR(gas[3], 1.5, 1.e-12);
        EXPECT_GT(std::abs(gas[0]), 1.e-9);
        for (int d = 0; d < 3; ++d) {
            double total = volume * gas[d];
            for (auto const &body : bodies) {
                total += body.mass * body.momentum[d];
            }
            EXPECT_NEAR(total, 0., 1.e-11);
        }
    };
    ASSERT_EQ(gravity.advance(0., dt, stepping), dt);
    EXPECT_NE(bodies[0].position[0], 0.73);
    EXPECT_NE(bodies[1].position[0], 1.8);
    check();
    auto const before = bodies;
    ASSERT_TRUE(gravity.adapt(10.));
    ASSERT_EQ(gravity.width(), 4);
    EXPECT_EQ(before, bodies);
    ASSERT_EQ(gravity.advance(dt, 2 * dt, stepping), dt);
    check();
}

TEST(AmrGravity, DarkMatterExchangesMomentumWithGasAcrossLevelsAndRemeshing) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkMixedGravity<amr::Hydro3D>(mode);
        checkMixedGravity<amr::AderHydro3D>(mode);
    }
}

TEST(AmrGravity, RejectsParticlesInDistributedGravityBeforeExchange) {
    amr::Hydro3D mesh(4, 1);
    amr::distributed::Result traffic{};
    std::array bodies{dark_matter::Particle{{0.5, 0.5, 0.5}, {}, 1.}};
    EXPECT_THROW(amr::PeriodicGravity(mesh, 1., 1., &traffic, bodies), std::invalid_argument);
}

TEST(AmrGravity, FastDarkMatterLimitsTheAcceptedGasStep) {
    amr::Hydro3D mesh(2, 0, amr::LayoutMode::patch, 2);
    mesh.initialize([](auto) { return stationary(1.); });
    std::array bodies{dark_matter::Particle{{0.99, 0.5, 0.5}, {100., 0, 0}, 1.e-5}};
    amr::PeriodicGravity gravity(mesh, 1., 1., bodies);
    ASSERT_EQ(gravity.width(), 4);
    double const dt = gravity.advance(0., 0.1, TimeStepping::synchronized);
    EXPECT_NEAR(dt, 0.001, 1.e-15);
    EXPECT_NEAR(bodies[0].position[0], 0.09, 1.e-12);
}

TEST(AmrGravity, RejectsAnExpandingBackground) {
    amr::Hydro3D mesh(4, 0, amr::LayoutMode::patch, 4, {}, {.rate = 1});
    EXPECT_THROW(amr::PeriodicGravity(mesh, 1., 1.), std::invalid_argument);
}

TEST(AmrGravity, CheckpointRestoresFieldAndRejectsDifferentGravity) {
    auto const path = std::filesystem::path(testing::TempDir()) /
        ("astrotiger_amr_gravity_" + std::to_string(getpid()) + ".chk.h5");
    amr::GravityCheckpoint const config{3., 0.25};
    amr::AderHydro3D mesh(4, 1), restored(4, 1);
    split(mesh);
    mesh.initialize([](auto x) { return stationary(x[0] < 0.5 ? 2. : 1.); });
    amr::PeriodicGravity first(mesh, config.length, config.constant);
    auto const mode = TimeStepping::subcycle;
    double const time = first.advance(0., 1.e-4, mode);
    amr::writeCheckpoint(mesh, path.string(), 1, time, config);
    EXPECT_THROW(amr::readCheckpoint(restored, path.string()), std::runtime_error);
    for (auto const other : {amr::GravityCheckpoint{1., 0.25}, amr::GravityCheckpoint{3., 1.}}) {
        EXPECT_THROW(amr::readCheckpoint(restored, path.string(), 1., other), std::runtime_error);
    }
    auto const step = amr::readCheckpoint(restored, path.string(), 1., config);
    ASSERT_EQ(step.time, time);
    amr::PeriodicGravity resumed(restored, config.length, config.constant);
    EXPECT_EQ(first.advance(time, 2.e-4, mode), resumed.advance(time, 2.e-4, mode));
    ASSERT_EQ(restored.size(), mesh.size());
    for (size_t p = 0; p < mesh.size(); ++p) {
        for (size_t f = 0; f < mesh.state(p).size(); ++f) {
            for (size_t m = 0; m < mesh.state(p)[f].size(); ++m) {
                EXPECT_TRUE((mesh.state(p)[f][m] == restored.state(p)[f][m]).min());
            }
        }
    }
    amr::writeCheckpoint(mesh, path.string(), 2, 2.e-4);
    EXPECT_THROW(amr::readCheckpoint(restored, path.string(), 1., config), std::runtime_error);
    std::filesystem::remove(path);
}

}    // namespace
