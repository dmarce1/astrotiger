#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <numbers>
#include <stdexcept>
#include <string>
#include <system_error>
#include <valarray>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <unistd.h>

#include "amr_hydro.hpp"
#include "amr_io.hpp"
#include "amr_io_fixtures.hpp"
#include "amr_patch_time.hpp"
#include "hydro_problems.hpp"

namespace {

using amr::AderHydro;
using amr::TimeStepping;

TEST(AmrPatchTime, ClippingAndPeriodicCornerBalance) {
    AderHydro::Layout layout;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            layout.push_back({0, {{4 * i, 4 * j}, {4 * i + 4, 4 * j + 4}}});
    amr::ExchangePlanD<2> plan(layout, 16);
    std::array<std::uint8_t, 16> bins;
    auto const schedule = [&](double stop) {
        return amr::hydro_detail::patchInterval(plan, bins, stop,
            [](std::size_t p) { return p ? 64. : 1.; });
    };
    // The eight immediate neighbors include the diagonals across periodic seams.
    auto const full = schedule(100.);
    EXPECT_EQ(full.dt, 4.);
    EXPECT_EQ(full.depth, 2);
    for (int p = 0; p < 16; ++p)
        EXPECT_EQ(bins[p], !p ? 2 : (p % 4 == 2 || p / 4 == 2) ? 0 : 1);
    auto const tail = schedule(1.5);
    EXPECT_EQ(tail.dt, 1.5);
    EXPECT_EQ(tail.depth, 1);
    EXPECT_EQ(bins.front(), 1);
    EXPECT_EQ(bins.back(), 0);
    EXPECT_EQ(schedule(.25).depth, 0);
    for (auto level : bins) EXPECT_EQ(level, 0);
}

TEST(AmrPatchTime, FasterCoarsePatchAgainstSlowerFinePatch) {
    AderHydro mesh(16, 1);
    mesh.reset({{0, {{0, 0}, {8, 16}}}, {1, {{16, 0}, {32, 32}}}});
    mesh.initialize([](auto const &x) {
        return problems::hydroState(x[0] < .5 ? 1. / 64 : 1., 0., 0., 1.);
    });
    auto const initial = mesh.totals();
    double t = 0;
    for (int i = 0; i < 3; ++i) {
        t += mesh.advance(t, 1., TimeStepping::patch);
        EXPECT_EQ(mesh.lastFineSteps(), 2);
        EXPECT_EQ(mesh.lastCellUpdates(), 2u * 128 + 512);
    }
    for (int p = 0; p < 2; ++p)
        EXPECT_LT(std::abs(mesh.state(p).getDensity()[0] - (p ? 1. : 1. / 64)).max(), 1.e-12);
    auto const final = mesh.totals();
    for (int f = 0; f < 4; ++f) EXPECT_NEAR(initial[f], final[f], 3.e-13);
}

TEST(AmrPatchTime, SameLevelSubcyclingThenRegridAndClip) {
    AderHydro mesh(16, 1);
    mesh.reset({{0, {{0, 0}, {8, 16}}}, {0, {{8, 0}, {16, 16}}}});
    mesh.initialize([](auto const &x) {
        return problems::hydroState(x[0] < .5 ? 1. / 16 : 1., .25, 0., 1.);
    });
    auto const initial = mesh.totals();
    double t = mesh.advance(0, 1, TimeStepping::patch);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
    EXPECT_EQ(mesh.lastCellUpdates(), 3u * 128);
    mesh.regrid({{0, {{0, 0}, {4, 16}}}, {1, {{8, 0}, {24, 32}}}, {0, {{12, 0}, {16, 16}}}});
    t += mesh.advance(t, 1., TimeStepping::patch);
    double const end = t + 1.e-6;
    EXPECT_EQ(mesh.advance(t, end, TimeStepping::patch), end - t);
    EXPECT_EQ(mesh.lastFineSteps(), 1);
    EXPECT_EQ(mesh.lastCellUpdates(), mesh.cells());
    auto const final = mesh.totals();
    for (int f = 0; f < 4; ++f) EXPECT_NEAR(initial[f], final[f], 3.e-13);
}

TEST(AmrPatchTime, MovingContactConvergesWithUnequalSteps) {
    auto const error = [](int n) {
        AderHydro mesh(n, 1);
        AderHydro::Layout layout;
        for (int i = 0; i < 8; ++i) {
            int const level = i >= 4;
            int const m = n << level;
            layout.push_back({level, {{i * m / 8, 0}, {(i + 1) * m / 8, m}}});
        }
        mesh.reset(layout);
        constexpr double k = 2 * std::numbers::pi;
        auto const wave = [](double x, double y) {
            return -.94 * std::cos(k * (x - .125)) + .01 * std::sin(k * y);
        };
        mesh.initialize([&](auto const &x) {
            return problems::hydroState(1 + wave(x[0], x[1]), .5, .25, 1.);
        });
        constexpr double end = .012;
        double t = 0;
        bool unequal = false;
        while (t < end) {
            double const dt = mesh.advance(t, end, TimeStepping::patch);
            t = AderHydro::Grid::stepEndTime(t, dt, end);
            unequal |= mesh.lastCellUpdates() < mesh.lastFineSteps() * mesh.cells();
        }
        EXPECT_TRUE(unequal);
        double sum = 0;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &[level, box] = mesh.region(p);
            double const h = 1. / (n << level);
            double const sinc = std::sin(k * h / 2) / (k * h / 2);
            auto const &rho = mesh.state(p).getDensity()[0];
            forEach(box, [&](amr::Point x) {
                double const exact = 1 + sinc * wave((x[0] + .5) * h - .5 * t, (x[1] + .5) * h - .25 * t);
                sum += h * h * std::abs(rho[box.flatten(x)] - exact);
            });
        }
        return sum;
    };
    EXPECT_LT(error(32), .5 * error(16));
}

TEST(AmrPatchTime, SodTransfersMassAcrossBothCoarseFineOrientations) {
    AderHydro mesh(16, 1);
    mesh.reset({{0, {{0, 0}, {4, 16}}}, {1, {{8, 0}, {24, 32}}}, {0, {{12, 0}, {16, 16}}}});
    mesh.initialize(initSodShockTube<double, 2>);
    auto const initial = mesh.totals();
    double t = 0;
    for (int i = 0; i < 8; ++i) {
        t += mesh.advance(t, 1., TimeStepping::patch);
        auto const total = mesh.totals();
        for (int f = 0; f < 4; ++f) EXPECT_NEAR(total[f], initial[f], 3.e-13);
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            EXPECT_GT(mesh.state(p).getDensity()[0].min(), 0.);
            EXPECT_GT(mesh.state(p).getTau()[0].min(), 0.);
        }
    }
    for (amr::Point x : {amr::Point{8, 0}, amr::Point{23, 0}})
        EXPECT_GT(mesh.state(1).getDensity()[0][mesh.region(1).box.flatten(x)], .126);
}

TEST(AmrPatchTime, RestartPolicyAndContinuation) {
    struct Restore {
        Options::Amr old = globalOptions.amr;
        ~Restore() { globalOptions.amr = old; }
    } restore;
    globalOptions.amr.subcycle = true;
    globalOptions.amr.regridInterval = 1;
    amr::AderHydro source(16, 1), restored(16, 1);
    auto const filename = (std::filesystem::path(testing::TempDir()) /
        ("octoII_time_" + std::to_string(getpid()) + ".h5")).string();
    struct Cleanup {
        std::string const &path;
        ~Cleanup() {
            std::error_code ec;
            std::filesystem::remove(path, ec);
        }
    } cleanup{filename};
    source.reset({{0, {{0, 0}, {8, 16}}}, {1, {{16, 0}, {32, 32}}}});
    source.initialize([](auto const &x) { return problems::hydroState(1 + x[0], .25, 0., 1); });
    globalOptions.amr.patchTime = false;
    amr::writeCheckpoint(source, filename, 7, .125);
    EXPECT_FALSE(H5::H5File(filename, H5F_ACC_RDONLY).attrExists("amr_patch_time"));
    globalOptions.amr.patchTime = true;
    EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
    constexpr auto method = amr::TimeStepping::patch;
    double const time = source.advance(0, 1, method);
    amr::writeCheckpoint(source, filename, 1, time);
    ASSERT_EQ(amr::readCheckpoint(restored, filename, 1.).time, time);
    checkFields(source, restored);
    EXPECT_EQ(source.advance(time, 1, method), restored.advance(time, 1, method));
    EXPECT_EQ(source.lastCellUpdates(), restored.lastCellUpdates());
    EXPECT_EQ(source.lastFineSteps(), restored.lastFineSteps());
    checkFields(source, restored);
    globalOptions.amr.patchTime = false;
    EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
    checkFields(source, restored);
}

}    // namespace
