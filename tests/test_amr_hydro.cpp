#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <valarray>
#include <vector>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#ifdef OCTOII_HELMHOLTZ
#include "helmholtz_state.hpp"
#endif
#include "hydro_problems.hpp"
#include "options.hpp"
#include "srhd_problems.hpp"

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

template <typename Mesh, template <typename, int> class Model = EulerStateHLLC, bool shock = false>
void checkUniformParity() {
    char name[] = "amr_test";
    char mask[] = "--hpx:use-process-mask";
    char* argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char**) {
        using Integrator = typename Mesh::Grid::RungeKutta;
        HyperSubgrid<double, 2, 16, Mesh::order, Integrator, Model, Degree::total,
            void, TransverseShocks<2>, PeriodicDomain, Mesh::hasTracer> reference;
        auto const initial = [](auto const& x) {
            if constexpr (Mesh::isSrhd) {
                return problems::srhdSod(x);
            } else if constexpr (Mesh::isHelmholtz) {
                double const phase = 2 * std::numbers::pi * (x[0] + x[1]);
                return Mesh::State::fromPrimitive(1 + .1 * std::sin(phase),
                    {.125, -.25}, 1 + .05 * std::cos(phase));
            } else if constexpr (shock) {
                bool const high = x[0] >= 7. / 16;
                return problems::hydroState(x[1] >= 5. / 16 ? 2 : 1, high ? -.25 : .25, 0.,
                    high ? 4 : 1);
            } else {
                return wave(x);
            }
        };
        reference.initialize(initial);
        reference.applyLimiter();
        Mesh mesh(16, 0);
        mesh.reset(split());
        mesh.initialize(initial);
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
                for (int f = 0; f < Mesh::State::fieldCount(); ++f) {
                    for (int m = 0; m < (shock ? 1 : kModeSize<2, Mesh::order>); ++m) {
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

// The pressure jump is normal to x and the stationary contact normal to
// y (or vice versa). Subtract the same row's normal contribution to isolate
// the first-order mass transfer through just the transverse Riemann solve.
template <typename Mesh>
void checkShockMortar(int normal, int splitAxis, bool refined, TimeStepping stepping) {
    int const tangent = 1 - normal;
    int const ratio = refined ? 2 : 1;
    Point upper{16, 16}, lower{};
    upper[splitAxis] = 8;
    lower[splitAxis] = 8 * ratio;
    Mesh mesh(16, refined);
    mesh.reset({{0, {{0, 0}, upper}}, {int(refined), {lower, {16 * ratio, 16 * ratio}}}});
    for (bool compress : {true, false}) {
        auto const mean = [&](bool high, bool dense) -> typename Mesh::State {
            double const v = !compress ? 0 : high ? -.25 : .25;
            return problems::hydroState(dense ? 2 : 1, normal ? 0 : v,
                normal ? v : 0, high ? 4 : 1);
        };
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto &u = mesh.state(p);
            auto const &box = mesh.region(p).box;
            int const mid = p ? 8 * ratio : 8;
            forEach(box, [&](Point x) {
                auto const value = mean(x[normal] >= mid, x[tangent] >= mid);
                for (int f = 0; f < Mesh::State::fieldCount(); ++f)
                    for (int m = 0; m < kModeSize<2, Mesh::order>; ++m)
                        u[f][m][box.flatten(x)] = m ? 0 : value[f];
            });
        }
        auto const totals = mesh.totals();
        double const dt = mesh.advance(0., 1.e-8, stepping);
        ASSERT_GT(dt, 0);
        checkConservation(mesh, totals);
        auto const value = [&](int i, int j) {
            Point x;
            x[normal] = i;
            x[tangent] = j;
            return mesh.state(0).getDensity()[0][mesh.region(0).box.flatten(x)];
        };
        double const expected =
            solveRiemannProblem(mean(false, false), mean(false, true), tangent, compress).getDensity();
        double const near = (value(7, 4) - value(7, 7)) / (16 * dt);
        double const far = (value(4, 4) - value(4, 7)) / (16 * dt);
        if (compress && getOptions().hydro.weno()) {
            // Nonlinear reconstruction of the individual conserved fields
            // changes the face states. Test separation from the contact flux
            // here and compare against the full uniform WENO update below.
            EXPECT_LT(std::abs(near - expected), .01 * std::abs(expected));
            EXPECT_LT(std::abs(far), .01 * std::abs(expected));
        } else {
            EXPECT_NEAR(near, expected, 3.e-5);
            EXPECT_NEAR(far, 0, 3.e-5);
        }
    }
}

TEST(AmrHydro, TransverseDampingOnInternalMatchingAndRefinedFaces) {
    auto const saved = globalOptions.hydro.reconstruction;
    for (auto mode : {"modal", "weno"}) {
        globalOptions.hydro.reconstruction = mode;
        for (int normal : {0, 1}) {
            for (int split : {0, 1}) {
                for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
                    bool const refined = stepping == TimeStepping::subcycle;
                    SCOPED_TRACE(::testing::Message() << mode << normal << split << refined);
                    checkShockMortar<Hydro>(normal, split, refined, stepping);
                    checkShockMortar<AderHydro>(normal, split, refined, stepping);
                }
            }
        }
    }
    globalOptions.hydro.reconstruction = saved;
}

TEST(AmrHydro, WenoShockMeansMatchUnsplitGridAtPatchCorners) {
    auto const saved = globalOptions.hydro.reconstruction;
    globalOptions.hydro.reconstruction = "weno";
    checkUniformParity<Hydro, EulerStateHLLC, true>();
    checkUniformParity<AderHydro, EulerStateHLLC, true>();
    globalOptions.hydro.reconstruction = saved;
}

TEST(AmrHydro, RectanglesMatchUniformDgWithLimiterAndDualEnergy) {
    checkUniformParity<Hydro>();
}

TEST(AmrHydro, AderRectanglesMatchUniformDgWithLimiterAndDualEnergy) {
    checkUniformParity<AderHydro>();
}

TEST(AmrHydro, FuShuMatchesUniformAcrossPartialFaces) {
    double const previous = globalOptions.hydro.fuShuThreshold;
    globalOptions.hydro.fuShuThreshold = 0.003;
    checkUniformParity<Hydro>();
    checkUniformParity<AderHydro>();
    globalOptions.hydro.fuShuThreshold = previous;
}

#ifdef OCTOII_HELMHOLTZ
TEST(AmrHydro, HelmholtzPrimitiveLimiterMatchesUniformAcrossPartialFaces) {
    using Mesh = amr::HydroImpl<Hydro::RK, 2, HelmholtzState>;
    auto const previous = globalOptions.hydro;
    globalOptions.hydro.eos = "helmholtz";
    for (double cutoff : {0., .003}) {
        globalOptions.hydro.fuShuThreshold = cutoff;
        checkUniformParity<Mesh, HelmholtzState>();
    }
    globalOptions.hydro = previous;
}
#endif

TEST(AmrHydro, RelativisticPatchesMatchUniformSod) {
    checkUniformParity<amr::HydroImpl<Hydro::RK, 2, SRHDStateHLLC>, SRHDStateHLLC>();
}

template <template <typename, int> class Model>
void checkRelativisticSod(TimeStepping stepping) {
    amr::HydroImpl<Hydro::RK, 2, Model> mesh(32, 1, amr::LayoutMode::patch, 2);
    mesh.initialize(problems::srhdSod);
    auto const initial = mesh.totals();
    ASSERT_TRUE(mesh.adapt(0.08));
    EXPECT_GT(mesh.cells(), 32u * 32);
    EXPECT_LT(mesh.cells(), 64u * 64);
    double time = 0;
    for (int step = 0; step < 4; ++step) {
        time += mesh.advance(time, 1, stepping);
    }
    checkConservation(mesh, initial);
    mesh.regrid({{0, Region<2>(32)}});
    checkConservation(mesh, initial);
}

TEST(AmrHydro, RelativisticSodTransfersConserveMomentumMassAndEnergy) {
    checkRelativisticSod<SRHDStateHLLC>(TimeStepping::synchronized);
    checkRelativisticSod<SRHDStateHLL>(TimeStepping::subcycle);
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


// A nested cube touches periodic boundaries on three sides. Its interior
// refinement keeps a full two-cell buffer to the coarsest leaves.
using Cube = Region<3>;
using Point3 = Cube::Point;

amr::Hydro3D::Layout nestedCubes(Point3 origin) {
    amr::Hydro3D::Layout layout;
    auto const middle = Cube(4).shift(origin);
    auto const inner = amr::refine(middle).shrink(2);
    for (auto const& box : amr::subtract(Cube(8), middle)) {
        layout.push_back({0, box});
    }
    for (auto const& box : amr::subtract(amr::refine(middle), inner)) {
        layout.push_back({1, box});
    }
    layout.push_back({2, amr::refine(inner)});
    return layout;
}

auto contact3D(std::array<double, 3> const& x) {
    double const phase = 2 * std::numbers::pi * (x[0] - x[1] + x[2]);
    double const rho = 1.0 + 0.15 * std::sin(phase);
    EulerStateHLLC<double, 3> state;
    state.setDensity(rho);
    state.setMomentum({rho * 0.5, rho * -0.25, rho * 0.125});
    state.setEnergy(1.5 + 0.5 * rho * (0.25 + 0.0625 + 0.015625));
    state.setTau(state.entropyTracer(1.5));
    return state;
}

template <typename Mesh>
void checkNestedCubes(TimeStepping stepping) {
    Mesh mesh(8, 2);
    mesh.initialize(contact3D);
    auto const totals = mesh.totals();
    auto const check = [&] {
        auto const result = mesh.totals();
        for (size_t f = 0; f < result.size(); ++f) {
            EXPECT_NEAR(result[f], totals[f], 1.e-12) << "field " << f;
        }
    };
    double time = 0;
    for (Point3 start : {Point3{0, 0, 0}, Point3{2, 1, 4}, Point3{4, 4, 4}}) {
        mesh.regrid(nestedCubes(start));
        check();
        EXPECT_EQ(mesh.cells(), 448u + 448u + 512u);
        auto const previous = mesh.state(mesh.size() - 1).getDensity()[0];
        time += mesh.advance(time, 1, stepping);
        bool const local = stepping == TimeStepping::subcycle;
        EXPECT_EQ(mesh.lastFineSteps(), local ? 4 : 1);
        EXPECT_EQ(mesh.lastCellUpdates(), local ? 448u + 896u + 2048u : mesh.cells());
        EXPECT_GT(std::abs(mesh.state(mesh.size() - 1).getDensity()[0] - previous).max(), 1.e-5);
        check();
    }
    mesh.regrid({{0, Cube(8)}});
    check();
}

TEST(AmrHydro3D, CflUsesEachDirectionalMaximumWithMixedDualEnergy) {
    // Three different cells set the wave bounds. A nine-cell row mixes
    // both pressure branches in the first pack and ends in a cold tail.
    using Gas = EulerStateHLLC<double, 3>;
    using Grid = HyperSubgrid<double, 3, 0, 1, Rk1Stage1<double>, EulerStateHLLC>;
    Grid grid(Region<3>({1, 1, 9}), 1.);
    grid.initialize([](auto const &x) {
        switch (int(x[2])) {
        case 0: return Gas({8., 0., 0., 1., 32., 2.});
        case 1: return Gas({0., -6., 0., 1., 19.5, 1.});
        case 8: return Gas({0., 0., 4., 1., 8., 1.});
        default: return Gas({0., 0., 0., 1., 1.5, 1.});
        }
    });
    double const a = std::sqrt(Gas::kGamma * Gas::kGammaMinusOne);
    double const x = 8. + a * std::pow(2., Gas::kGamma / 2);
    double const y = 6. + a * std::sqrt(1.5);
    double const z = 4. + a;
    EXPECT_NEAR(grid.beginStep(), 1. / (x + y + z), 1.e-15);
}

TEST(AmrHydro3D, MovingRefinementConservesAllEulerIntegrals) {
    for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkNestedCubes<amr::Hydro3D>(stepping);
        checkNestedCubes<amr::AderHydro3D>(stepping);
    }
}

template <typename Mesh>
void checkOctreeMode() {
    constexpr int width = 12;
    Mesh tree(width, 1, amr::LayoutMode::octree);
    auto const blast = [](auto const& x) { return problems::sedov3D(x, width); };
    tree.initialize(blast);
    auto const totals = tree.totals();
    EXPECT_NEAR(totals[3], 1., 1.e-13);
    EXPECT_NEAR(totals[4], 1.00015, 1.e-13);
    ASSERT_EQ(tree.size(), 27u);
    ASSERT_TRUE(tree.adapt(0.08));
    EXPECT_EQ(tree.size(), 34u);
    EXPECT_FALSE(tree.adapt(0.08));

    // Hand the exact same leaves to unrestricted patch mode. Both modes
    // must give the same evolution, including every nonconstant mode.
    typename Mesh::Layout leaves;
    for (size_t p = 0; p < tree.size(); ++p) {
        leaves.push_back(tree.region(p));
    }
    Mesh patches(width, 1);
    patches.initialize(blast);
    patches.regrid(leaves);
    double const dt = tree.advance(0, 1.e-5, TimeStepping::subcycle);
    EXPECT_EQ(dt, patches.advance(0, 1.e-5, TimeStepping::subcycle));
    EXPECT_EQ(tree.lastFineSteps(), 2);
    for (size_t p = 0; p < tree.size(); ++p) {
        for (size_t f = 0; f < tree.state(p).size(); ++f) {
            for (size_t m = 0; m < tree.state(p)[f].size(); ++m) {
                EXPECT_TRUE((tree.state(p)[f][m] == patches.state(p)[f][m]).min());
            }
        }
    }
    EXPECT_TRUE(tree.adapt(3.0));
    EXPECT_EQ(tree.size(), 27u);
    auto const final = tree.totals();
    for (size_t f = 0; f < final.size(); ++f) {
        EXPECT_NEAR(totals[f], final[f], 1.e-12);
    }
    EXPECT_THROW(tree.reset({{0, Cube(width)}}), std::invalid_argument);
    EXPECT_EQ(tree.size(), 27u);
}

TEST(AmrHydro3D, OctreeAndPatchUseIdenticalFluxesAndStages) {
    checkOctreeMode<amr::Hydro3D>();
    checkOctreeMode<amr::AderHydro3D>();
}

// The exact cell mean of a translated sine is a product of three sinc
// factors. Both the periodic seam and the interior z face cross a level.
template <typename Mesh>
double translatedContactError(int width) {
    Mesh mesh(width, 1);
    mesh.reset({{0, {{0, 0, 0}, {width, width, width / 2}}},
        {1, {{0, 0, width}, {2 * width, 2 * width, 2 * width}}}});
    mesh.initialize(contact3D);
    constexpr double end = 0.01;
    double time = 0;
    while (time < end) {
        time += mesh.advance(time, end, TimeStepping::subcycle);
    }
    double error = 0;
    constexpr double k = 2 * std::numbers::pi;
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const& [level, box] = mesh.region(p);
        double const h = 1. / (width << level);
        double const sinc = std::sin(k * h / 2) / (k * h / 2);
        forEach(box, [&](auto const& x) {
            double const phase = k * ((x[0] - x[1] + x[2] + 0.5) * h - 0.875 * end);
            double const exact = 1 + 0.15 * sinc * sinc * sinc * std::sin(phase);
            error += h * h * h * std::abs(mesh.state(p).getDensity()[0][box.flatten(x)] - exact);
        });
    }
    return error;
}

TEST(AmrHydro3D, ObliqueContactConvergesAcrossCoarseFineZFaces) {
    EXPECT_LT(translatedContactError<amr::Hydro3D>(8),
        0.5 * translatedContactError<amr::Hydro3D>(4));
    EXPECT_LT(translatedContactError<amr::AderHydro3D>(8),
        0.5 * translatedContactError<amr::AderHydro3D>(4));
}

TEST(AmrHydro3D, DensityAndEnergyTagsBuildAndCoarsenRectangularPatches) {
    // A centered deposition in a 5x5x5 array of tiles tags only the central
    // tile. After buffering, three tiles per direction should be refined.
    amr::Hydro3D mesh(20, 1);
    mesh.initialize([](auto const& x) { return problems::sedov3D(x, 20); });
    auto const initial = mesh.totals();
    ASSERT_TRUE(mesh.adapt(0.08));
    EXPECT_EQ(mesh.cells(), 20u * 20 * 20 + 7u * 12 * 12 * 12);
    EXPECT_FALSE(mesh.adapt(0.08));
    EXPECT_GT(mesh.advance(0, 1.e-6, TimeStepping::subcycle), 0);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
    ASSERT_TRUE(mesh.adapt(3.));
    EXPECT_EQ(mesh.size(), 1u);
    auto const final = mesh.totals();
    for (size_t f = 0; f < final.size(); ++f) {
        EXPECT_NEAR(initial[f], final[f], 1.e-12);
    }
}

}    // namespace
