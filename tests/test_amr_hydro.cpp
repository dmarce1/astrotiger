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

using amr::AderHydro;
using amr::Hydro;
using amr::Point;
using amr::Region;
using amr::TimeStepping;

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

void checkConservation(auto const& mesh, std::array<double, 4> const& initial) {
    auto const final = mesh.totals();
    for (int f = 0; f < 4; ++f) {
        EXPECT_NEAR(final[f], initial[f], 3e-13) << "field " << f;
    }
}

template <typename Mesh>
void checkUniformParity() {
    char name[] = "amr_test";
    char mask[] = "--hpx:use-process-mask";
    char* argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char**) {
        using Integrator = typename Mesh::Grid::RungeKutta;
        HyperSubgrid<double, 2, 16, Mesh::order, Integrator, EulerStateHLLC, Degree::total,
            void, TransverseShocks<2>, PeriodicDomain, true> reference;
        reference.initialize(wave);
        reference.applyLimiter();
        Mesh mesh(16, 0);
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
                    for (int m = 0; m < kModeSize<2, Mesh::order>; ++m) {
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
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

TEST(AmrHydro, RectanglesMatchUniformDgWithLimiterAndDualEnergy) {
    checkUniformParity<Hydro>();
}

TEST(AmrHydro, AderRectanglesMatchUniformDgWithLimiterAndDualEnergy) {
    checkUniformParity<AderHydro>();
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

TEST(AmrHydro, SingleOccupiedLevelSubcyclingMatchesSynchronizedStages) {
    for (int level : {0, 1, 2}) {
        auto layout = split();
        for (auto& patch : layout) {
            patch.level = level;
        }
        Hydro sync(16 >> level, 3);
        Hydro local(16 >> level, 3);
        sync.reset(layout);
        local.reset(layout);
        sync.initialize(wave);
        local.initialize(wave);
        double const dt = sync.advance(0, 1, TimeStepping::synchronized);
        EXPECT_EQ(local.advance(0, 1, TimeStepping::subcycle), dt);
        EXPECT_EQ(local.lastFineSteps(), 1);
        EXPECT_EQ(local.lastCellUpdates(), local.cells());
        for (size_t p = 0; p < local.size(); ++p) {
            for (int f = 0; f < 5; ++f) {
                for (int m = 0; m < kModeSize<2, Hydro::order>; ++m) {
                    EXPECT_TRUE((sync.state(p)[f][m] == local.state(p)[f][m]).min());
                }
            }
        }
    }
}

template <typename Mesh>
void checkSubcycleClocks() {
    // Levels 1, 2, 3 have 32, 64, 256 cells. Levels 0 and 4 are empty.
    Mesh mesh(4, 4);
    mesh.reset({{1, {{0, 0}, {4, 8}}}, {2, {{8, 0}, {10, 16}}}, {3, {{20, 0}, {28, 32}}},
        {2, {{14, 0}, {16, 16}}}});
    auto const value = problems::hydroState(1.5, 0.25, -0.125, 1);
    mesh.initialize([&](auto const&) { return value; });
    double const fine = mesh.advance(0, 1, TimeStepping::synchronized);
    ASSERT_GT(fine, 0);
    EXPECT_EQ(mesh.lastFineSteps(), 1);
    EXPECT_EQ(mesh.lastCellUpdates(), mesh.cells());
    double const coarse = mesh.advance(fine, 1, TimeStepping::subcycle);
    EXPECT_NEAR(coarse, 4 * fine, 5e-15);
    EXPECT_EQ(mesh.lastFineSteps(), 4);
    EXPECT_EQ(mesh.lastCellUpdates(), 32u + 2 * 64u + 4 * 256u);
    double const t = fine + coarse;
    double const end = t + 0.5 * fine;
    EXPECT_EQ(mesh.advance(t, end, TimeStepping::subcycle), end - t);
    for (size_t p = 0; p < mesh.size(); ++p) {
        for (int f = 0; f < 5; ++f) {
            for (int m = 0; m < kModeSize<2, Mesh::order>; ++m) {
                double const exact = m == 0 ? value[f] : 0.0;
                EXPECT_LT(std::abs(mesh.state(p)[f][m] - exact).max(), 5e-14);
            }
        }
    }
}

TEST(AmrHydro, SubcycledStepUsesOccupiedLevelsAndClipsAtEndTime) {
    checkSubcycleClocks<Hydro>();
}

TEST(AmrHydro, AderSubcycledStepUsesOccupiedLevelsAndClipsAtEndTime) {
    checkSubcycleClocks<AderHydro>();
}

template <typename Mesh>
void evolveRelocatedPatches(TimeStepping stepping) {
    Mesh mesh(32, 2);
    mesh.initialize(wave);
    auto const totals = mesh.totals();
    double t = 0;
    for (Point tag : {Point{0, 0}, Point{32, 36}, Point{48, 7}}) {
        mesh.regrid(amr::makeLayout(32, {{}, {tag}}));
        checkConservation(mesh, totals);
        for (int i = 0; i < 4; ++i) {
            t += mesh.advance(t, 1, stepping);
        }
        checkConservation(mesh, totals);
    }
    mesh.regrid({{0, Region<2>(32)}});
    checkConservation(mesh, totals);
}

TEST(AmrHydro, EvolvingSmoothFlowConservesAcrossRelocatedPatches) {
    evolveRelocatedPatches<Hydro>(TimeStepping::synchronized);
}

TEST(AmrHydro, SubcyclingConservesAcrossRelocatedPeriodicPatches) {
    evolveRelocatedPatches<Hydro>(TimeStepping::subcycle);
}

TEST(AmrHydro, AderConservesAcrossRelocatedPeriodicPatches) {
    evolveRelocatedPatches<AderHydro>(TimeStepping::synchronized);
}

TEST(AmrHydro, AderSubcyclingConservesAcrossRelocatedPeriodicPatches) {
    evolveRelocatedPatches<AderHydro>(TimeStepping::subcycle);
}

template <typename Mesh>
void checkSodInterfaces(TimeStepping stepping) {
    // Place both discontinuities directly on the coarse-fine interfaces.
    Mesh mesh(16, 1);
    mesh.reset({{0, {{0, 0}, {4, 16}}}, {1, {{8, 0}, {24, 32}}}, {0, {{12, 0}, {16, 16}}}});
    mesh.initialize(initSodShockTube<double, 2>);
    auto const totals = mesh.totals();
    double t = 0;
    for (int step = 0; step < 4; ++step) {
        t += mesh.advance(t, 1, stepping);
        EXPECT_EQ(mesh.lastFineSteps(), stepping == TimeStepping::subcycle ? 2 : 1);
        checkConservation(mesh, totals);
    }
    for (size_t p = 0; p < mesh.size(); ++p) {
        EXPECT_GT(mesh.state(p).getDensity()[0].min(), 0);
        EXPECT_GT(mesh.state(p).getEnergy()[0].min(), 0);
        EXPECT_GT(mesh.state(p).getTau()[0].min(), 0);
    }
    for (Point x : {Point{8, 0}, Point{23, 0}}) {
        EXPECT_GT(mesh.state(1).getDensity()[0][mesh.region(1).box.flatten(x)], 0.126);
    }
    EXPECT_LT(mesh.state(0).getDensity()[0].min(), 0.999);
    EXPECT_LT(mesh.state(2).getDensity()[0].min(), 0.999);
}

TEST(AmrHydro, SubcycledSodTransfersMassAcrossBothCoarseFineOrientations) {
    checkSodInterfaces<Hydro>(TimeStepping::subcycle);
}

TEST(AmrHydro, AderSodTransfersMassAcrossBothCoarseFineOrientations) {
    checkSodInterfaces<AderHydro>(TimeStepping::synchronized);
}

TEST(AmrHydro, AderSubcycledSodTransfersMassAcrossBothCoarseFineOrientations) {
    checkSodInterfaces<AderHydro>(TimeStepping::subcycle);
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
template <typename Mesh>
double advectionError(int n, TimeStepping stepping) {
    Mesh mesh(n, 1);
    mesh.reset({{0, {{0, 0}, {n / 2, n}}}, {1, {{n, 0}, {2 * n, 2 * n}}}});
    constexpr double k = 2 * std::numbers::pi;
    constexpr double end = 0.02;
    mesh.initialize([](auto const& x) {
        return problems::hydroState(1 + 0.1 * std::sin(k * (x[0] + x[1])), 0.5, 0.25, 1);
    });
    double time = 0;
    while (time < end) {
        time += mesh.advance(time, end, stepping);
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

template <typename Mesh>
void checkObliqueContact(TimeStepping stepping) {
    double const coarse = advectionError<Mesh>(16, stepping);
    double const fine = advectionError<Mesh>(32, stepping);
    EXPECT_LT(fine, 0.5 * coarse);
}

TEST(AmrHydro, ObliqueContactConvergesAtMixedResolution) {
    checkObliqueContact<Hydro>(TimeStepping::synchronized);
}

TEST(AmrHydro, SubcycledObliqueContactConvergesAtMixedResolution) {
    checkObliqueContact<Hydro>(TimeStepping::subcycle);
}

TEST(AmrHydro, AderObliqueContactConvergesAtMixedResolution) {
    checkObliqueContact<AderHydro>(TimeStepping::synchronized);
}

TEST(AmrHydro, AderSubcycledObliqueContactConvergesAtMixedResolution) {
    checkObliqueContact<AderHydro>(TimeStepping::subcycle);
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
