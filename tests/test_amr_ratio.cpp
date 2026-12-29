// Integer refinement ratios on mixed-level patches and fixed-size leaf blocks.
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "amr_binding_remap.hpp"
#include "amr_hydro.hpp"
#include "amr_regrid.hpp"
#include "hydro_problems.hpp"
#include "options.hpp"

namespace {

struct Ratio {
    Options::Amr old = globalOptions.amr;
    explicit Ratio(int r) {
        globalOptions.amr.ratio = r;
        globalOptions.amr.parallel = false;
    }
    ~Ratio() { globalOptions.amr = old; }
};

TEST(AmrRatio, ParentAndSubfaceDigitsAcrossPeriodicSeams) {
    for (int r : {2, 3, 4, 5}) {
        SCOPED_TRACE(r);
        Ratio const scope(r);
        for (int x = -2 * r; x <= 2 * r; ++x) {
            std::array const p{x, -1, 2};
            EXPECT_EQ(amr::childPoint(amr::parent(p), amr::childIndex(p)), p);
        }
        // One fine root at the origin touches ordinary and periodic interfaces.
        auto const layout = amr::makeLayout<3>(4, {{{0, 0, 0}}}, amr::LayoutMode::octree, 2);
        EXPECT_EQ(layout.size(), 7u + r * r * r);
        amr::ExchangePlanD<3> plan(layout, 4);
        auto const point = [&](amr::Cell c) {
            auto const &box = layout[c.patch].box;
            amr::PointD<3> x;
            for (int d = 0; d < 3; ++d)
                x[d] = box.lowerBound(d) + c.index / box.strides()[d] % box.span(d);
            return x;
        };
        std::vector<int> subfaces(3 * r * r);
        for (auto const &f : plan.interfaces) {
            if (f.half < 0) continue;
            ASSERT_LT(f.half, r * r);
            ++subfaces[f.axis * r * r + f.half];
            auto const x = point(layout[f.left.patch].level ? f.left : f.right);
            int digit = 0;
            for (int d = 2; d >= 0; --d)
                if (d != f.axis) digit = digit * r + x[d] % r;
            EXPECT_EQ(f.half, digit);
        }
        for (int count : subfaces) EXPECT_EQ(count, 8);
        int restricted = 0;
        for (auto const &halo : plan.halos)
            for (auto const &side : halo.faces)
                for (auto const &ghost : side) {
                    if (ghost.count == 1) continue;
                    ++restricted;
                    ASSERT_EQ(ghost.count, r * r * r);
                    for (int c = 0; c < ghost.count; ++c)
                        EXPECT_EQ(amr::childIndex(point(halo.donor(ghost, c))), c);
                }
        EXPECT_EQ(restricted, 24);
    }
}

TEST(AmrRatio, ParticleWorkAndPatchOwnershipAgreeAtRoundedFaces) {
    Ratio const scope(3);
    amr::Hydro3D mesh(12, 1, amr::LayoutMode::octree, 2);
    // Just below the face, x * 36 rounds below 30 but x * 12 rounds
    // to 10. The patch containing fine cell 29 ends at coarse face 10.
    double const face = 10. / 12;
    for (int d = 0; d < 3; ++d) {
        for (bool left : {true, false}) {
            dark_matter::Vector x{};
            x[d] = left ? std::nextafter(face, 0.) : face;
            auto const [p, i] = amr::gravity_work::particleCell(mesh, 1., x);
            ASSERT_EQ(p, amr::distributed::particlePatch(mesh, 1., x));
            auto const &box = mesh.region(p).box;
            ASSERT_EQ(box.lowerBound(d), left ? 8 : 10);
            amr::PointD<3> cell{};
            cell[d] = left ? 9 : 10;
            EXPECT_LT(i, box.volume());
            EXPECT_EQ(i, box.flatten(cell));
        }
    }
}

TEST(AmrRatio, ResolutionBoundsAndRegridCadence) {
    for (int r : {2, 3, 4, 5}) {
        Ratio const scope(r);
        auto &options = globalOptions.amr;
        options.regridByFineStep = true;
        EXPECT_EQ(amr::RegridSchedule(options, 0).until(0), 4);
        EXPECT_EQ(amr::RegridSchedule(options, 1).until(0), r == 2 ? 2 : 1);
        EXPECT_EQ(amr::RegridSchedule(options, 2).until(0), 1);
        options.regridByFineStep = false;
        EXPECT_EQ(amr::RegridSchedule(options, 2).until(0), 4);
        EXPECT_TRUE(amr::fitsRefinement(32768 / (r * r), 2));
        EXPECT_FALSE(amr::fitsRefinement(32768 / (r * r) + 1, 2));
    }
    {
        Ratio const scope(1291);
        // The level width fits, but a 3D parent has more than INT_MAX children.
        EXPECT_TRUE(amr::fitsHierarchy<2>(4, 1));
        EXPECT_THROW(amr::Hydro3D(4, 1), std::invalid_argument);
        EXPECT_THROW(amr::makeLayout<3>(4, {{{0, 0, 0}}}), std::invalid_argument);
    }
    Ratio const huge(std::numeric_limits<int>::max());
    EXPECT_THROW(amr::Hydro(8, 1), std::invalid_argument);
    EXPECT_THROW(amr::refine(amr::Region<2>(4)), std::overflow_error);
}

template <typename Mesh>
void checkHydro(int r, amr::LayoutMode mode) {
    Ratio const scope(r);
    Mesh mesh(12, 2, mode, 2);
    mesh.initialize([](auto const &x) {
        double const a = 2 * std::numbers::pi * (x[0] + x[1]);
        return problems::hydroState(1 + .1 * std::sin(a), .2, -.3, 1);
    });
    mesh.initializeSpecies(2, [](auto const &x, auto f) {
        f[0] = .4 + .1 * x[1];
        f[1] = 1 - f[0];
    });
    auto const total = [&] {
        auto const u = mesh.totals();
        std::array<double, 6> result{u[0], u[1], u[2], u[3]};
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &patch = mesh.region(p);
            auto const n = patch.box.volume();
            double const w = 12 * amr::refinementPower(patch.level);
            for (int s = 0; s < 2; ++s)
                for (int i = 0; i < n; ++i)
                    result[4 + s] += mesh.species(p)[s * n + i] / (w * w);
        }
        return result;
    };
    auto const initial = total();
    auto const check = [&] {
        auto const now = total();
        for (int f = 0; f < 6; ++f) EXPECT_NEAR(now[f], initial[f], 2.e-12) << f;
    };
    mesh.regrid(amr::makeLayout(12, {{}, {{0, 0}}}, mode, 2));
    check();
    std::array<std::size_t, 3> cells{};
    for (auto const &patch : mesh.layout()) cells[patch.level] += patch.box.volume();
    for (auto n : cells) ASSERT_GT(n, 0u);
    double const dt = mesh.advance(0., 1.e-5, amr::TimeStepping::subcycle);
    ASSERT_GT(dt, 0.);
    EXPECT_EQ(mesh.lastFineSteps(), r * r);
    EXPECT_EQ(mesh.lastCellUpdates(), cells[0] + r * cells[1] + r * r * cells[2]);
    check();
    EXPECT_GT(mesh.advance(dt, 2.e-5, amr::TimeStepping::synchronized), 0.);
    EXPECT_EQ(mesh.lastFineSteps(), 1);
    EXPECT_EQ(mesh.lastCellUpdates(), mesh.cells());
    check();
    mesh.regrid(amr::makeLayout(12, {}, mode, 2));
    check();
}

TEST(AmrRatio, NestedConservativeHydroAndSpecies) {
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        for (auto mode : {amr::LayoutMode::patch, amr::LayoutMode::octree}) {
            SCOPED_TRACE(int(mode));
            checkHydro<amr::Hydro>(r, mode);
            checkHydro<amr::AderHydro>(r, mode);
        }
    }
}

TEST(AmrRatio, WenoChildMeansAndSpecies) {
    struct Restore {
        std::string old = globalOptions.hydro.reconstruction;
        ~Restore() { globalOptions.hydro.reconstruction = old; }
    } restore;
    globalOptions.hydro.reconstruction = "weno";
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        checkHydro<amr::Hydro>(r, amr::LayoutMode::octree);
        checkHydro<amr::AderHydro>(r, amr::LayoutMode::octree);
    }
}

}    // namespace
