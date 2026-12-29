#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <valarray>
#include <vector>

#include <gtest/gtest.h>

#include "amr_shadow.hpp"
#include "hydro_problems.hpp"

namespace {

using amr::Hydro;
using amr::LayoutMode;
using amr::TimeStepping;

auto uniform() {
    return problems::hydroState(1., 0., 0., 1.);
}

template <class Mesh>
auto candidate(Mesh const &mesh, std::vector<double> const &tiles) {
    constexpr int D = Mesh::dimensions;
    std::vector<std::vector<amr::PointD<D>>> marks(mesh.maxLevel());
    amr::appendTiles<D>(marks, mesh.blockSize(), tiles);
    return amr::layoutFromTiles(mesh, std::move(marks));
}

TEST(AmrShadow, FreshMeshUsesDefaultJumpsBeforeShadowSampling) {
    struct Restore {
        Options::Amr old = globalOptions.amr;
        ~Restore() { globalOptions.amr = old; }
    } restore;
    auto &options = globalOptions.amr;
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        options.ratio = r;
        int const block = r % 2 ? 2 * r : r;
        int const width = 2 * block;
        Hydro reference(width, 2, LayoutMode::patch, block);
        reference.initialize(initSodShockTube<double, 2>);
        options.shadow = false;
        options.threshold = 2.1;
        ASSERT_EQ(amr::refineInitialMesh(reference, options), 0);
        ASSERT_TRUE(reference.adapt(Options::Amr{}.threshold));
        ASSERT_TRUE(reference.adapt(Options::Amr{}.threshold));

        Hydro mesh(width, 2, LayoutMode::patch, block);
        mesh.initialize(initSodShockTube<double, 2>);
        options.shadow = true;
        ASSERT_EQ(amr::refineInitialMesh(mesh, options), 2);
        EXPECT_EQ(mesh.totals(), reference.totals());
        ASSERT_EQ(mesh.size(), reference.size());
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            EXPECT_EQ(mesh.region(p).level, reference.region(p).level);
            EXPECT_EQ(mesh.region(p).box, reference.region(p).box);
        }
        // With both retention and refinement disabled, the first shadow
        // comparison must still use the configured discrepancy threshold.
        auto const sample = amr::shadow::advance(
            mesh, 0., 1.e-7, TimeStepping::synchronized, block, options.threshold);
        EXPECT_TRUE(sample.tiles.empty());
        EXPECT_TRUE(mesh.applyTaggedLayout(candidate(mesh, sample.tiles)));
        EXPECT_EQ(mesh.cells(), std::size_t(width * width));
    }
}

TEST(AmrShadow, WeakInitialJumpIgnoresSmallShadowTolerance) {
    Options::Amr options;
    options.shadow = true;
    options.threshold = 0.0005;
    Hydro mesh(16, 1);
    mesh.initialize([](auto const &x) { return problems::hydroState(x[0] < .5 ? 1. : 1.02, 0., 0., 1.); });
    EXPECT_EQ(amr::refineInitialMesh(mesh, options), 0);
    options.shadow = false;
    EXPECT_EQ(amr::refineInitialMesh(mesh, options), 1);
}

TEST(AmrShadow, RestrictsEveryLevelAndRetainsRepresentableModes) {
    Hydro fine(16, 2);
    fine.reset({{0, {{0, 0}, {8, 16}}}, {1, {{16, 0}, {32, 32}}}});
    fine.initialize([](auto const &) { return uniform(); });
    for (std::size_t p = 0; p < fine.size(); ++p) {
        auto &rho = fine.state(p)[2];
        auto const &box = fine.region(p).box;
        forEach(box, [&](amr::Point x) {
            std::array<double, kModeSize<2, Hydro::order>> parent{};
            parent[0] = 1 + 0.01 * (x[0] / 2);
            parent[1] = 0.02;
            parent[2] = -0.01;
            parent.back() = 0.005;
            auto const child = amr::prolong<2, Hydro::order>(parent, amr::childIndex(x));
            for (std::size_t m = 0; m < child.size(); ++m) rho[m][box.flatten(x)] = child[m];
        });
    }
    Hydro coarse(fine, Hydro::ShadowSeed{});
    EXPECT_EQ(coarse.baseWidth(), 8);
    EXPECT_EQ(coarse.cells() * 4, fine.cells());
    ASSERT_EQ(coarse.size(), fine.size());
    for (std::size_t p = 0; p < coarse.size(); ++p) {
        EXPECT_EQ(coarse.region(p).level, fine.region(p).level);
        auto const &box = coarse.region(p).box;
        EXPECT_EQ(amr::refine(box), fine.region(p).box);
        auto const &rho = coarse.state(p).getDensity();
        forEach(box, [&](amr::Point x) {
            auto const i = box.flatten(x);
            EXPECT_NEAR(rho[0][i], 1 + 0.01 * x[0], 2.e-15);
            EXPECT_NEAR(rho[1][i], 0.02, 2.e-15);
            EXPECT_NEAR(rho[2][i], -0.01, 2.e-15);
            EXPECT_NEAR(rho.back()[i], 0.005, 2.e-15);
        });
    }
    EXPECT_TRUE(amr::shadow::compare(fine, coarse, 4, 1.e-13).empty());
}

TEST(AmrShadow, ThresholdHysteresisAndTileCoordinates) {
    Hydro fine(16, 2, LayoutMode::octree, 4);
    fine.reset(amr::makeLayout<2>(16, {{{8, 4}}, {}}, LayoutMode::octree, 4));
    fine.initialize([](auto const &) { return uniform(); });
    Hydro coarse(fine, Hydro::ShadowSeed{});
    auto const cell = fine.locateCell(1, {22, 14});
    fine.state(cell.patch)[2][0] = 1.;
    ASSERT_EQ(fine.region(cell.patch).level, 1);
    auto const i = coarse.region(cell.patch).box.flatten({11, 7});
    auto &state = coarse.state(cell.patch);
    auto const tags = [&] { return amr::shadow::compare(fine, coarse, 4, 0.25); };
    EXPECT_TRUE(tags().empty());
    state[2][0][i] = 0.875;
    auto const keep = amr::shadow::tile(0, amr::Point{8, 4}, 4);
    EXPECT_EQ(tags(), std::vector<double>{keep});
    EXPECT_TRUE(candidate(fine, tags()).empty());
    state[2][0][i] = 1;
    state[3][0][i] *= 0.5;
    auto const refine = amr::shadow::tile(1, amr::Point{22, 14}, 4);
    EXPECT_EQ(tags(), (std::vector<double>{keep, refine}));
    EXPECT_FALSE(candidate(fine, tags()).empty());
    state[2][0][i] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(tags(), std::domain_error);
}

TEST(AmrShadow, UniformMixedHierarchyCoarsensWithSubcycling) {
    Hydro mesh(16, 1, LayoutMode::octree, 2);
    mesh.reset(amr::makeLayout<2>(16, {{{0, 0}}}, LayoutMode::octree, 2));
    mesh.initialize([](auto const &) { return uniform(); });
    auto const initial = mesh.totals();
    auto const sample = amr::shadow::advance(mesh, 0., 1.e-5, TimeStepping::subcycle, 2, 1.e-10);
    EXPECT_EQ(sample.dt, 1.e-5);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
    EXPECT_TRUE(sample.tiles.empty());
    ASSERT_TRUE(mesh.applyTaggedLayout(candidate(mesh, sample.tiles)));
    EXPECT_EQ(mesh.cells(), 16u * 16u);
    auto const final = mesh.totals();
    for (std::size_t f = 0; f < final.size(); ++f) EXPECT_NEAR(initial[f], final[f], 3.e-13);
}

template <class Mesh>
void shock(LayoutMode mode) {
    Mesh mesh(64, 2, mode, 4), reference(64, 2, mode, 4);
    mesh.initialize(initSodShockTube<double, 2>);
    reference.initialize(initSodShockTube<double, 2>);
    auto const initial = mesh.totals();
    // For aligned constant data ADER can give exactly the same initial
    // face integral at both resolutions. Sample after the waves move.
    double const start = reference.advance(0., 1.);
    ASSERT_EQ(mesh.advance(0., 1.), start);
    double const dt = reference.advance(start, 1.);
    auto const sample = amr::shadow::advance(mesh, start, 1., TimeStepping::synchronized, 4, 1.e-5);
    EXPECT_EQ(dt, sample.dt);
    EXPECT_EQ(sample.bytes, 0u);
    EXPECT_EQ(sample.packets, 0u);
    ASSERT_FALSE(sample.tiles.empty());
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &src = reference.state(p);
        auto const &dst = mesh.state(p);
        for (std::size_t f = 0; f < src.size(); ++f)
            for (std::size_t m = 0; m < src[f].size(); ++m)
                EXPECT_EQ(std::abs(src[f][m] - dst[f][m]).max(), 0.);
    }
    ASSERT_TRUE(mesh.applyTaggedLayout(candidate(mesh, sample.tiles)));
    EXPECT_GT(mesh.cells(), 64u * 64u);
    EXPECT_LT(mesh.cells(), 128u * 128u);
    auto const next = amr::shadow::advance(mesh, start + dt, 1., TimeStepping::subcycle, 4, 1.e-5);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
    EXPECT_FALSE(next.tiles.empty());
    auto const final = mesh.totals();
    for (std::size_t f = 0; f < final.size(); ++f) EXPECT_NEAR(initial[f], final[f], 3.e-13);
}

TEST(AmrShadow, IndependentEvolutionLeavesProductionStepIntact) {
    shock<Hydro>(LayoutMode::octree);
    shock<amr::AderHydro>(LayoutMode::patch);
}

TEST(AmrShadow, ThreeDimensionalRestrictionAndClippedStep) {
    amr::Hydro3D mesh(8, 1);
    mesh.initialize([](auto const &x) { return problems::sedov3D(x, 8); });
    auto const initial = mesh.totals();
    {
        amr::Hydro3D coarse(mesh, amr::Hydro3D::ShadowSeed{});
        EXPECT_EQ(coarse.cells(), 64u);
        auto const projected = coarse.totals();
        for (std::size_t f = 0; f < projected.size(); ++f)
            EXPECT_NEAR(projected[f], initial[f], 3.e-13);
    }
    auto const sample = amr::shadow::advance(mesh, 0., 1.e-6, TimeStepping::subcycle, 4, 1.e-7);
    EXPECT_EQ(sample.dt, 1.e-6);
    EXPECT_FALSE(sample.tiles.empty());
    EXPECT_TRUE(mesh.applyTaggedLayout(candidate(mesh, sample.tiles)));
    EXPECT_GT(mesh.cells(), 512u);
}

TEST(AmrShadow, UsesEvolvedCoarseStateAtTheAcceptedTime) {
    Hydro mesh(16, 1, LayoutMode::octree, 2);
    mesh.initialize(initSodShockTube<double, 2>);
    Hydro evolved(mesh, Hydro::ShadowSeed{}), frozen(mesh, Hydro::ShadowSeed{});
    double const dt = mesh.advance(0., 1.);
    ASSERT_EQ(evolved.advance(0., dt), dt);
    // Find a discriminating threshold without depending on the CFL constant.
    for (double tolerance = 0.5; tolerance > 1.e-10; tolerance *= 0.5) {
        auto const expected = amr::shadow::compare(mesh, evolved, 2, tolerance);
        if (expected == amr::shadow::compare(mesh, frozen, 2, tolerance)) continue;
        Hydro actual(16, 1, LayoutMode::octree, 2);
        actual.initialize(initSodShockTube<double, 2>);
        auto const sample = amr::shadow::advance(actual, 0., 1., TimeStepping::synchronized, 2, tolerance);
        EXPECT_EQ(sample.dt, dt);
        EXPECT_EQ(sample.tiles, expected);
        return;
    }
    FAIL() << "The test cannot distinguish a frozen shadow";
}

TEST(AmrShadow, UsesConfiguredRatioForProjectionTilesAndSubcycling) {
    struct Restore {
        Options::Amr old = globalOptions.amr;
        ~Restore() { globalOptions.amr = old; }
    } restore;
    for (int r : {2, 3, 4, 5}) {
        SCOPED_TRACE(r);
        globalOptions.amr.ratio = r;
        int const block = r % 2 ? 2 * r : r;
        int const w = 4 * block;
        Hydro mesh(w, 1, LayoutMode::octree, block);
        mesh.initialize([](auto const &) { return uniform(); });
        {
            Hydro coarse(mesh, Hydro::ShadowSeed{});
            EXPECT_EQ(coarse.baseWidth(), w / r);
            EXPECT_EQ(coarse.cells() * r * r, mesh.cells());
            EXPECT_TRUE(amr::shadow::compare(mesh, coarse, block, 1.e-12).empty());
            amr::Point const origin{w - block, block};
            auto const cell = mesh.locateCell(0, origin);
            auto const i = coarse.region(cell.patch).box.flatten(amr::parent(origin));
            coarse.state(cell.patch)[2][0][i] = 0.5;
            auto const tags = amr::shadow::compare(mesh, coarse, block, .25);
            EXPECT_EQ(tags, std::vector<double>{amr::shadow::tile(0, origin, block)});
            ASSERT_TRUE(mesh.applyTaggedLayout(candidate(mesh, tags)));
        }
        auto const n = mesh.cells();
        auto const sample = amr::shadow::advance(mesh, 0., 1.e-5, TimeStepping::subcycle, block, .01);
        EXPECT_EQ(mesh.lastFineSteps(), r);
        EXPECT_EQ(sample.shadowUpdates * r * r, mesh.lastCellUpdates());
        EXPECT_TRUE(sample.tiles.empty());
        EXPECT_TRUE(mesh.applyTaggedLayout(candidate(mesh, sample.tiles)));
        EXPECT_LT(mesh.cells(), n);
        EXPECT_EQ(mesh.cells(), std::size_t(w * w));
        EXPECT_NEAR(mesh.totals()[2], 1., 1.e-12);
    }
}

TEST(AmrShadow, ThreeDimensionalTernaryProjectionAndInvalidAlignment) {
    struct Restore {
        Options::Amr old = globalOptions.amr;
        ~Restore() { globalOptions.amr = old; }
    } restore;
    globalOptions.amr.ratio = 3;
    amr::Hydro3D mesh(12, 1, LayoutMode::patch, 6);
    mesh.initialize([](auto const &x) { return problems::sedov3D(x, 12); });
    amr::Hydro3D coarse(mesh, amr::Hydro3D::ShadowSeed{});
    EXPECT_EQ(coarse.cells() * 27, mesh.cells());
    auto const initial = mesh.totals(), projected = coarse.totals();
    for (std::size_t f = 0; f < projected.size(); ++f)
        EXPECT_NEAR(projected[f], initial[f], 3.e-13);
    EXPECT_TRUE(amr::shadow::compare(mesh, coarse, 6, 1.e-12).empty());
    EXPECT_THROW(amr::shadow::advance(mesh, 0., 1., TimeStepping::subcycle, 4, 0.1),
        std::invalid_argument);
    EXPECT_EQ(mesh.lastFineSteps(), 0);
    Hydro unaligned(8, 1);
    EXPECT_THROW(Hydro(unaligned, Hydro::ShadowSeed{}), std::invalid_argument);
}

TEST(AmrShadow, InvalidOptionsFailBeforeAdvancing) {
    Hydro mesh(8, 1);
    mesh.initialize(initSodShockTube<double, 2>);
    auto const before = mesh.state(0).getDensity()[0];
    EXPECT_THROW(amr::shadow::advance(mesh, 0., 1., TimeStepping::subcycle, 4, 0.),
        std::invalid_argument);
    EXPECT_THROW(amr::shadow::advance(mesh, 0., 1., TimeStepping::subcycle, 3, 0.1),
        std::invalid_argument);
    auto const previous = std::exchange(globalOptions.hydro.reconstruction, "nodal");
    EXPECT_THROW(amr::shadow::advance(mesh, 0., 1., TimeStepping::subcycle, 4, 0.1),
        std::invalid_argument);
    globalOptions.hydro.reconstruction = previous;
    EXPECT_EQ(mesh.lastFineSteps(), 0);
    EXPECT_EQ(std::abs(mesh.state(0).getDensity()[0] - before).max(), 0.);
}

TEST(AmrShadow, RejectsUnalignedPatchBeforeAdvancing) {
    Hydro mesh(8, 1);
    mesh.reset({{0, {{0, 0}, {3, 8}}}, {0, {{3, 0}, {8, 8}}}});
    mesh.initialize([](auto const &) { return uniform(); });
    EXPECT_THROW(amr::shadow::advance(mesh, 0., 1., TimeStepping::subcycle, 4, 0.01),
        std::invalid_argument);
    EXPECT_EQ(mesh.lastFineSteps(), 0);
}

}    // namespace
