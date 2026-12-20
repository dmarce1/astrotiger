#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "hydro_problems.hpp"

namespace {

using amr::Hydro;
using amr::Point;
using amr::Region;

// Both directions see unequal lengths, partial faces, SIMD tails and periodic seams.
Hydro::Layout split() {
    return {{0, {{0, 0}, {7, 16}}}, {0, {{7, 0}, {16, 5}}}, {0, {{7, 5}, {16, 16}}}};
}

auto wave(std::array<double, 2> const& x) {
    double const a = 2 * std::numbers::pi * x[0];
    double const b = 2 * std::numbers::pi * x[1];
    return problems::hydroState(1 + 0.1 * std::sin(a + b), 0.15 + 0.2 * std::cos(b),
        -0.3 + 0.1 * std::sin(a), 1 + 0.15 * std::cos(a - b));
}

void checkConservation(Hydro const& mesh, std::array<double, 4> const& initial) {
    auto const final = mesh.totals();
    for (int f = 0; f < 4; ++f) {
        EXPECT_NEAR(final[f], initial[f], 3e-13) << "field " << f;
    }
}

TEST(AmrHydro, RectanglesMatchUniformDgWithLimiterAndDualEnergy) {
    char name[] = "amr_test";
    char* argv[] = {name, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char**) {
        HyperSubgrid<double, 2, 16, Hydro::order, Hydro::RK, EulerStateHLLC> reference;
        reference.initialize(wave);
        reference.applyLimiter();
        Hydro mesh(16, 0);
        mesh.reset(split());
        mesh.initialize(wave);
        double time = 0;
        for (int step = 0; step < 3; ++step) {
            double const dt = reference.advanceHydro(time, 1);
            EXPECT_NEAR(mesh.advance(time, 1), dt, 5e-15);
            time += dt;
        }
        double error = 0;
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& box = mesh.region(p).box;
            forEach(box, [&](Point x) {
                auto const i = box.flatten(x);
                auto const j = Region<2>(16).flatten(x);
                for (int f = 0; f < 5; ++f) {
                    for (int m = 0; m < kModeSize<2, Hydro::order>; ++m) {
                        double const delta = mesh.state(p)[f][m][i] - reference.state()[f][m][j];
                        EXPECT_TRUE(std::isfinite(delta));
                        error = std::max(error, std::abs(delta));
                    }
                }
            });
        }
        EXPECT_LT(error, 3e-12);
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 1, argv, params), 0);
}

TEST(AmrHydro, ConstantStateSurvivesPeriodicMortarsAndDerefinement) {
    Hydro mesh(32, 2);
    auto const value = problems::hydroState(1.5, 0.25, -0.125, 1);
    mesh.initialize([&](auto const&) { return value; });
    mesh.regrid(amr::makeLayout(32, {{}, {{0, 0}, {26, 24}}}));
    ASSERT_GT(mesh.size(), 1u);
    ASSERT_GT(mesh.cells(), 32u * 32u);
    for (int n = 0; n < 3; ++n) {
        EXPECT_GT(mesh.advance(0, 1), 0);
    }
    for (size_t p = 0; p < mesh.size(); ++p) {
        for (int f = 0; f < 5; ++f) {
            for (int m = 0; m < kModeSize<2, Hydro::order>; ++m) {
                for (double x : mesh.state(p)[f][m]) {
                    EXPECT_NEAR(x, m == 0 ? value[f] : 0.0, 4e-14);
                }
            }
        }
    }
    EXPECT_TRUE(mesh.adapt(0.1));
    EXPECT_EQ(mesh.cells(), 32u * 32u);
    EXPECT_FALSE(mesh.adapt(0.1));
}

TEST(AmrHydro, EvolvingSmoothFlowConservesAcrossRelocatedPatches) {
    Hydro mesh(32, 2);
    mesh.initialize(wave);
    auto const totals = mesh.totals();
    double t = 0;
    for (Point tag : {Point{0, 0}, Point{32, 36}, Point{48, 7}}) {
        mesh.regrid(amr::makeLayout(32, {{}, {tag}}));
        checkConservation(mesh, totals);
        for (int i = 0; i < 4; ++i) {
            t += mesh.advance(t, 1);
        }
        checkConservation(mesh, totals);
    }
    mesh.regrid({{0, Region<2>(32)}});
    checkConservation(mesh, totals);
}

TEST(AmrHydro, ShockTagsRefineAndCoarsenWhilePreservingMeanStates) {
    Hydro mesh(64, 2);
    mesh.initialize(initSodShockTube<double, 2>);
    auto const totals = mesh.totals();
    ASSERT_TRUE(mesh.adapt(0.08));
    size_t const once = mesh.cells();
    ASSERT_GT(once, 64u * 64u);
    ASSERT_LT(once, 128u * 128u);
    ASSERT_TRUE(mesh.adapt(0.08));
    EXPECT_GT(mesh.cells(), once);
    double t = 0;
    for (int step = 0; step < 6; ++step) {
        t += mesh.advance(t, 1);
        mesh.adapt(0.08);
    }
    checkConservation(mesh, totals);
    ASSERT_TRUE(mesh.adapt(3.0));
    EXPECT_EQ(mesh.cells(), 64u * 64u);
    checkConservation(mesh, totals);
    for (size_t i = 0; i < mesh.cells(); ++i) {
        EXPECT_GT(mesh.state(0).getDensity()[0][i], 0);
        EXPECT_GT(mesh.state(0).getTau()[0][i], 0);
        EXPECT_GT(mesh.state(0).getEnergy()[0][i], 0);
    }
}

TEST(AmrHydro, RepartitionAndProjectionPreserveAllRepresentableModes) {
    Hydro mesh(16, 1);
    mesh.initialize(wave);
    // Even a small, non-monotone high mode must survive pure repartition.
    mesh.state(0)[0][5][9] = 0.002;
    auto const original = mesh.state(0);
    mesh.regrid(split());
    mesh.regrid({{0, Region<2>(16)}});
    for (int f = 0; f < 5; ++f) {
        for (int m = 0; m < kModeSize<2, Hydro::order>; ++m) {
            EXPECT_TRUE((original[f][m] == mesh.state(0)[f][m]).min());
        }
    }
    mesh.regrid({{1, Region<2>(32)}});
    mesh.regrid({{0, Region<2>(16)}});
    for (int f = 0; f < 5; ++f) {
        for (int m = 0; m < kModeSize<2, Hydro::order>; ++m) {
            EXPECT_LT(std::abs(original[f][m] - mesh.state(0)[f][m]).max(), 1e-14);
        }
    }
}

// A constant-pressure contact is advected obliquely across two mixed faces,
// one of them periodic. Integrate the exact density over each active cell.
double advectionError(int n) {
    Hydro mesh(n, 1);
    mesh.reset({{0, {{0, 0}, {n / 2, n}}}, {1, {{n, 0}, {2 * n, 2 * n}}}});
    constexpr double k = 2 * std::numbers::pi;
    constexpr double end = 0.02;
    mesh.initialize([](auto const& x) {
        return problems::hydroState(1 + 0.1 * std::sin(k * (x[0] + x[1])), 0.5, 0.25, 1);
    });
    double time = 0;
    while (time < end) {
        time += mesh.advance(time, end);
    }
    double error = 0;
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const& [level, box] = mesh.region(p);
        double const h = 1.0 / (n << level);
        double const sinc = std::sin(k * h / 2) / (k * h / 2);
        forEach(box, [&](Point x) {
            double const phase = k * ((x[0] + x[1] + 1) * h - 0.75 * end);
            double const exact = 1 + 0.1 * sinc * sinc * std::sin(phase);
            error += h * h * std::abs(mesh.state(p).getDensity()[0][box.flatten(x)] - exact);
        });
    }
    return error;
}

TEST(AmrHydro, ObliqueContactConvergesAtMixedResolution) {
    double const coarse = advectionError(16);
    double const fine = advectionError(32);
    EXPECT_LT(fine, 0.5 * coarse);
}

TEST(AmrHydro, InvalidConfigurationAndLayoutDoNotCorruptState) {
    EXPECT_THROW(Hydro(6, 1), std::invalid_argument);
    EXPECT_THROW(Hydro(64, 20), std::invalid_argument);
    Hydro mesh(16, 1);
    mesh.initialize(wave);
    auto const totals = mesh.totals();
    EXPECT_THROW(mesh.regrid({{0, Region<2>(8)}}), std::invalid_argument);
    EXPECT_THROW(mesh.adapt(0), std::invalid_argument);
    EXPECT_EQ(mesh.totals(), totals);
    mesh.state(0)[2][0][1] = 0.0;
    EXPECT_THROW(mesh.advance(0, 1), std::runtime_error);
}

}    // namespace
