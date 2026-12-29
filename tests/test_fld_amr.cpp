#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "../src/fld_graph.hpp"
#include "../src/fld_owner_geometry.hpp"
#include "amr_exchange.hpp"
#include "fld_amr.hpp"
#include "options.hpp"

namespace {

using Point = amr::PointD<3>;
constexpr int n = 8;

TEST(FldGeometry, ExactVolumesAndRestrictionWeights) {
    using namespace fld::detail;
    static_assert(sizeof(Width) == 2 && sizeof(OwnerPatch) == 8 && sizeof(DonorRow) == 16);
    // Include non-dyadic volumes beyond the contiguous integer range of
    // binary32 as well as the maximum permitted finest-domain width.
    for (int i = 1; i <= 32768; ++i) {
        auto const width = Width(i);
        auto const cube = std::uint64_t(i) * i * i;
        ASSERT_EQ(std::bit_cast<std::uint64_t>(cellVolume(width)),
            std::bit_cast<std::uint64_t>(double(cube))) << i;
        OwnerPatch const patch{1, width};
        double const length = 1.1;
        long double const h = static_cast<long double>(length) / i;
        ASSERT_EQ(patch.volume(length), h * h * h) << i;
    }
    for (int ratio : {2, 3, 5}) {
        int const children = ratio * ratio * ratio;
        auto const weights = restrictionWeights(children, maxDepth);
        long double expected = 1.L;
        for (int depth = 0; depth <= maxDepth; ++depth) {
            DonorRow const row{0, 0, 0, true, std::uint8_t(depth)};
            ASSERT_EQ(weights[row.depth], expected) << ratio << ' ' << depth;
            expected /= children;
        }
    }
}

class FldAmr : public ::testing::Test {
    Options::Amr saved = globalOptions.amr;

protected:
    void SetUp() override {
        globalOptions.amr = {};
        globalOptions.amr.blockSize = 2;
        globalOptions.amr.parallel = false;
    }
    void TearDown() override {
        globalOptions.amr = std::move(saved);
    }
};

void visitCells(fld::Layout const &layout, auto visit) {
    std::size_t start = 0;
    for (auto const &[level, box] : layout) {
        forEach(box, [&](Point x) { visit(start + box.flatten(x), level, x); });
        start += box.volume();
    }
}

TEST_F(FldAmr, UniformOctreeMatchesPeriodicGraySolver) {
    globalOptions.amr.layout = "octree";
    auto const layout = fld::initialLayout(n);
    ASSERT_GT(layout.size(), 1u);
    amr::Region<3> const cube(n);
    std::vector<double> gray(cube.volume()), values(2 * cube.volume());
    visitCells(layout, [&](std::size_t i, int, Point x) {
        double const e = 1. + .25 * std::sin(2 * std::numbers::pi * (x[1] + .5) / n);
        gray[cube.flatten(x)] = values[2 * i] = e;
        values[2 * i + 1] = 3. + i;
    });
    fld::Solver uniform(n, n);
    fld::Composite composite(layout, n, n, false);
    std::array const chi{2.2};
    uniform.advance(gray, chi, .2);
    auto const result = composite.advance(values, chi, .2);
    EXPECT_LE(result.relativeResidual, 1.e-11);
    EXPECT_EQ(composite.bytes(), 0u);
    EXPECT_EQ(composite.packets(), 0u);
    visitCells(layout, [&](std::size_t i, int, Point x) {
        EXPECT_NEAR(values[2 * i], gray[cube.flatten(x)], 2.e-10);
        EXPECT_DOUBLE_EQ(values[2 * i + 1], 3. + i);
    });
}

TEST_F(FldAmr, MixedLevelsTransferEnergyAcrossSubfaces) {
    auto &opts = globalOptions.amr;
    opts.levels = 1;
    for (int ratio : {2, 3}) {
        SCOPED_TRACE(ratio);
        opts.ratio = ratio;
        for (auto mode : {amr::LayoutMode::patch, amr::LayoutMode::octree}) {
            SCOPED_TRACE(int(mode));
            opts.layout = mode == amr::LayoutMode::patch ? "patch" : "octree";
            auto const layout = amr::makeLayout<3>(n, {{Point{4, 4, 4}}}, mode, 2);
            // Only coarse/fine interfaces have an initial jump. The
            // two nonconstant bands differ solely in transport opacity.
            std::array const chi{.05, 100., 0., 1.};
            constexpr int fields = 5;
            std::vector<double> values;
            std::array<int, 2> counts{};
            visitCells(layout, [&](std::size_t i, int level, Point) {
                ++counts[level];
                double const e = level ? 1.5 : 1.;
                values.insert(values.end(), {e, e, 1.25, 0., 2. + .01 * i});
            });
            ASSERT_GT(counts[0], 0);
            ASSERT_GT(counts[1], 0);
            fld::Composite solver(layout, n, n, false);
            auto const result = solver.advance(values, chi, .1 / ratio);
            EXPECT_GT(result.cycles, 0u);
            EXPECT_LE(result.relativeResidual, 1.e-11);
            std::array<long double, 2> gain{}, loss{};
            visitCells(layout, [&](std::size_t i, int level, Point) {
                auto const *u = values.data() + i * fields;
                for (int g : {0, 1}) {
                    EXPECT_GE(u[g], 1. - 1.e-9);
                    EXPECT_LE(u[g], 1.5 + 1.e-9);
                    if (level)
                        loss[g] += (1.5 - u[g]) / (ratio * ratio * ratio);
                    else
                        gain[g] += u[g] - 1.;
                }
                EXPECT_NEAR(u[2], 1.25, 1.e-11);
                EXPECT_EQ(u[3], 0.);
                EXPECT_DOUBLE_EQ(u[4], 2. + .01 * i);
            });
            EXPECT_GT(gain[0], gain[1]);
            EXPECT_GT(gain[1], 0.);
            for (int g : {0, 1}) EXPECT_NEAR(gain[g], loss[g], 1.e-8);
        }
    }
}

TEST_F(FldAmr, SpectralRefinementAndRecursiveVolumeRestriction) {
    auto &opts = globalOptions.amr;
    opts.layout = "octree";
    opts.levels = 2;
    constexpr int fields = 4;
    for (int ratio : {2, 3, 4}) {
        SCOPED_TRACE(ratio);
        opts.ratio = ratio;
        opts.threshold = .2;
        auto layout = fld::initialLayout(n);
        std::vector<double> values;
        visitCells(layout, [&](std::size_t, int, Point x) {
            values.insert(values.end(), {1., 1., 2., x[0] ? 1. : 10.});
        });
        EXPECT_FALSE(fld::adapt(layout, values, n, fields));
        // Neither the first group nor the total radiation energy jumps.
        visitCells(layout, [&](std::size_t p, int, Point x) {
            if (x == Point{0, 3, 4})
                std::swap(values[fields * p + 1], values[fields * p + 2]);
        });
        auto expected = values;
        ASSERT_TRUE(fld::adapt(layout, values, n, fields));
        ASSERT_TRUE(fld::adapt(layout, values, n, fields));
        bool perturbed = false;
        Point target{};
        visitCells(layout, [&](std::size_t p, int level, Point x) {
            if (level == 2 && !perturbed) {
                perturbed = true;
                target = amr::parent(amr::parent(x));
                values[p * fields + 3] += 4.;
            }
        });
        ASSERT_TRUE(perturbed);
        opts.threshold = 4.;
        ASSERT_TRUE(fld::adapt(layout, values, n, fields));
        ASSERT_EQ(values.size(), expected.size());
        // A single fine-cell change must be diluted by both volume ratios.
        visitCells(layout, [&](std::size_t p, int level, Point x) {
            EXPECT_EQ(level, 0);
            if (x == target) expected[p * fields + 3] += 4. / amr::refinementPower(6);
        });
        for (std::size_t i = 0; i < values.size(); ++i)
            ASSERT_NEAR(values[i], expected[i], 1.e-13);
    }
}

TEST_F(FldAmr, ReflectingSlabSatisfiesEachIntegratedRow) {
    // Independently reconstruct the 1D flux per unit area from plane means.
    // The coarse/fine plane has r^2 subfaces per coarse face, all identical.
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        globalOptions.amr.ratio = r;
        fld::Layout const layout{
            {0, amr::Region<3>({0, 0, 0}, {2, 4, 4})},
            {1, amr::Region<3>({2 * r, 0, 0}, {4 * r, 4 * r, 4 * r})}};
        std::vector<double> values;
        visitCells(layout, [&](std::size_t, int level, Point) {
            values.insert(values.end(), {level ? 1.5 : 1., 2.});
        });
        std::array const chi{4.};
        double const travel = .4 / r;
        fld::Options opts;
        opts.boundary = fld::Boundary::reflecting;
        fld::Composite solver(layout, 4, 4, false, opts);
        auto const result = solver.advance(values, chi, travel);
        ASSERT_LE(result.relativeResidual, opts.tolerance);
        int const layers = 2 + 2 * r;
        std::vector<double> energy(layers);
        visitCells(layout, [&](std::size_t i, int level, Point x) {
            int const k = level ? 2 + x[0] - 2 * r : x[0];
            if (!x[1] && !x[2]) energy[k] = values[2 * i];
            EXPECT_NEAR(values[2 * i], energy[k], 2.e-10);
        });
        auto const width = [r](int i) { return i < 2 ? 1. : 1. / r; };
        auto const flux = [&](int face) {
            if (!face || face == layers) return 0.;
            double const d = .5 * (width(face - 1) + width(face));
            double const R = face == 2 ? .5 / (1.25 * chi[0] * d) : 0.;
            double const lambda = (2 + R) / (6 + 3 * R + R * R);
            return lambda * (energy[face - 1] - energy[face]) / (chi[0] * d);
        };
        for (int k = 0; k < layers; ++k) {
            double const change = width(k) * (energy[k] - (k < 2 ? 1. : 1.5));
            EXPECT_NEAR(change, travel * (flux(k) - flux(k + 1)), 1.e-10);
        }
    }
}

TEST_F(FldAmr, FailedSolveLeavesBandAndMaterialUntouched) {
    auto const layout = fld::initialLayout(n);
    std::vector<double> values;
    visitCells(layout, [&](std::size_t, int, Point x) {
        values.insert(values.end(), {1. + .1 * x[0], 2.});
    });
    auto const before = values;
    fld::Options opts;
    opts.maxCycles = 1;
    fld::Composite solver(layout, n, n, false, opts);
    std::array const chi{.5};
    EXPECT_THROW(solver.advance(values, chi, .5), std::runtime_error);
    EXPECT_EQ(values, before);
    EXPECT_THROW(solver.advance(values, chi, -1.), std::invalid_argument);
    EXPECT_EQ(values, before);
}

TEST_F(FldAmr, ChecksShapeBeforeRemapping) {
    globalOptions.amr.levels = 1;
    EXPECT_THROW(fld::initialLayout(5), std::invalid_argument);
    auto layout = fld::initialLayout(n);
    std::vector<double> truncated(n * n * n * 2 - 1);
    EXPECT_THROW(fld::adapt(layout, truncated, n, 2), std::invalid_argument);
}

}    // namespace
