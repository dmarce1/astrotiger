#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "amr_exchange.hpp"
#include "amr_transfer.hpp"
#include "literature_hydro_fv.hpp"
#include "options.hpp"

namespace {

using amr::Cell;
using amr::ExchangePlanD;
using amr::LayoutMode;
using amr::PatchBox;
using amr::PointD;
using amr::Region;
using amr::Topology;

struct ScopedRatio {
    int const old;
    explicit ScopedRatio(int r)
      : old(std::exchange(globalOptions.amr.ratio, r)) {}
    ~ScopedRatio() {
        globalOptions.amr.ratio = old;
    }
};

TEST(AmrBoundaries, BalanceSkipsOnlyPhysicalSeams) {
    Topology<1> const closed{{true}};
    for (bool reverse : {false, true}) {
        std::vector<PatchBox<1>> const layout = reverse ?
            std::vector<PatchBox<1>>{{2, {0, 8}}, {1, {4, 8}}, {0, {4, 8}}} :
            std::vector<PatchBox<1>>{{0, {0, 4}}, {1, {8, 12}}, {2, {24, 32}}};
        EXPECT_THROW(amr::validateLayout(layout, 8), std::invalid_argument);
        auto index = amr::validateLayout(layout, 8, 2, closed);
        ExchangePlanD<1> const plan(layout, 8, std::move(index), false);
        ASSERT_TRUE(plan.halos.empty());
        ASSERT_EQ(plan.interfaces.size(), 2u);
        for (auto const& face : plan.interfaces) {
            EXPECT_EQ(face.right.patch, face.left.patch + 1);
            EXPECT_EQ(face.half, 0);
        }
    }
    std::vector<PatchBox<1>> const jump{{0, {0, 2}}, {2, {8, 16}}};
    EXPECT_THROW(amr::validateLayout(jump, 4, closed), std::invalid_argument);
    // Only the doubly periodic corner connects levels 0 and 2.
    std::vector<PatchBox<2>> const corner{{0, Region<2>(1)}, {1, {{0, 2}, {2, 8}}},
        {1, {{2, 0}, {6, 8}}}, {1, {{6, 0}, {8, 6}}}, {2, Region<2>(12, 16)}};
    EXPECT_THROW(amr::validateLayout(corner, 4), std::invalid_argument);
    for (int axis : {0, 1}) {
        Topology<2> topology;
        topology.physical[axis] = true;
        EXPECT_NO_THROW(amr::validateLayout(corner, 4, topology));
    }
}

TEST(AmrBoundaries, BufferAndParentNestingClipAtBothEnds) {
    for (int r : {2, 3, 5}) {
        ScopedRatio const ratio(r);
        for (auto mode : {LayoutMode::patch, LayoutMode::octree}) {
            for (int d : {0, 1}) {
                Topology<2> topology;
                topology.physical[d] = true;
                for (int side : {-1, 1}) {
                    SCOPED_TRACE(testing::Message() << r << " " << int(mode) << " " << d << " " << side);
                    int const n = 32 * r;
                    PointD<2> tag{};
                    tag[d] = side < 0 ? 0 : n - 1;
                    auto const layout = amr::makeLayout<2>(32, {{}, {tag}}, mode, 2, topology);
                    auto const index = amr::validateLayout(layout, 32, topology);
                    auto const level = [&](PointD<2> x) { return layout[index.locate(layout, 1, x)].level; };
                    EXPECT_EQ(level(tag), 2);
                    tag[1 - d] = n - 1;
                    EXPECT_GE(level(tag), 1);    // periodic parent buffer
                    tag[d] = n - 1 - tag[d];
                    EXPECT_EQ(level(tag), 0);
                    tag[1 - d] = 0;
                    EXPECT_EQ(level(tag), 0);
                    EXPECT_THROW(amr::validateLayout(layout, 32), std::invalid_argument);
                    // Only interior tags are legal, including on a periodic axis.
                    tag[d] = side < 0 ? -1 : n;
                    EXPECT_THROW(amr::makeLayout<2>(32, {{}, {tag}}, mode, 2, topology),
                        std::invalid_argument);
                }
            }
        }
    }
}

TEST(AmrBoundaries, NohWallUsesOnePhysicalFaceAtEachEnd) {
    using namespace problems::literature_hydro;
    Domain const domain("noh_wall", 32);
    ASSERT_EQ(domain.ny, 1);
    Topology<1> const topology{{!domain.periodic(0)}};
    auto const post = nohWallPost<Monatomic>();
    for (auto mode : {LayoutMode::patch, LayoutMode::octree}) {
        auto const layout = amr::makeLayout<1>(32, {{{0}}}, mode, 4, topology);
        for (bool keep : {true, false}) {
            ExchangePlanD<1> plan(layout, 32, amr::validateLayout(layout, 32, topology), keep);
            ASSERT_EQ(plan.interfaces.size(), layout.size() - 1);
            EXPECT_EQ(std::ranges::count_if(plan.interfaces, [](auto f) { return f.half == 0; }), 1);
            plan.index = {};    // Workers need no search tree after installation.
            std::array<int, 2> calls{};
            double inflow = 0;
            for (int p = 0; p < int(layout.size()); ++p) {
                auto const& [level, box] = layout[p];
                plan.forEachPhysicalFace(layout, p, [&](Cell inside, int axis, int sign) {
                    EXPECT_EQ(axis, 0);
                    EXPECT_EQ(inside.patch, p);
                    EXPECT_EQ(level, sign < 0 ? 1 : 0);
                    EXPECT_EQ(box.lowerBound(0) + inside.index, sign < 0 ? 0 : 31);
                    ++calls[sign > 0];
                    // Use the uniform model's actual wall and imposed inflow flux.
                    auto const flux = boundaryFlux(domain, post, axis, sign, 0, 0.1);
                    if (sign < 0) {
                        EXPECT_EQ(flux.getDensity(), 0);
                        EXPECT_EQ(flux.getEnergy(), 0);
                        EXPECT_NEAR(flux[0], post.getPressure(), 1.e-13);
                    } else {
                        EXPECT_EQ(flux.getDensity(), -1);
                    }
                    inflow -= sign * flux.getDensity();
                });
                if (!keep) continue;
                ASSERT_EQ(plan.halos[p].faces[0].size(), 2u);
                for (auto const& g : plan.halos[p].faces[0]) {
                    auto const point = g.point(box.pad(1));
                    auto const mask = plan.physicalFaces(level, point);
                    if (!mask) continue;
                    EXPECT_EQ(mask, point[0] < 0 ? 1u : 2u);
                    EXPECT_EQ(g.count, 1);
                    EXPECT_EQ(g.child, -1);
                    EXPECT_EQ(g.first.patch, p);
                    EXPECT_EQ(g.first.index, mask == 1 ? 0 : box.volume() - 1);
                }
            }
            EXPECT_EQ(calls, (std::array{1, 1}));
            EXPECT_EQ(inflow, 1.);
        }
    }
}

TEST(AmrBoundaries, SingleCellHasTwoEndsAndNoSelfInterface) {
    std::vector<PatchBox<1>> const layout{{0, Region<1>(1)}};
    ExchangePlanD<1> const plan(layout, 1, Topology<1>{{true}});
    EXPECT_TRUE(plan.interfaces.empty());
    std::vector<int> signs;
    plan.forEachPhysicalFace(layout, 0, [&](Cell c, int d, int sign) {
        EXPECT_EQ(c.index, 0);
        EXPECT_EQ(d, 0);
        signs.push_back(sign);
    });
    EXPECT_EQ(signs, (std::vector{-1, 1}));
    EXPECT_EQ(ExchangePlanD<1>(layout, 1).interfaces.size(), 1u);
}

TEST(AmrBoundaries, MixedCornersUseMappedChildAndAllFineDonors) {
    for (int r : {2, 3}) {
        ScopedRatio const ratio(r);
        // The two strips meet at y=2 and across periodic y=0. The x
        // boundaries are physical. Both x ends touch a coarse/fine corner.
        std::vector<PatchBox<2>> const layout{{0, {{0, 0}, {4, 2}}},
            {1, {{0, 2 * r}, {4 * r, 4 * r}}}};
        ExchangePlanD<2> const plan(layout, 4, Topology<2>{{true, false}});
        ASSERT_EQ(plan.interfaces.size(), 8u * r);
        for (auto const& f : plan.interfaces) EXPECT_EQ(f.axis, 1);
        for (int p : {0, 1}) {
            auto const& corners = plan.halos[p].corners;
            ASSERT_EQ(corners.size(), 4u);
            for (auto const& g : corners) {
                auto const point = g.point(layout[p].box.pad(1));
                bool const lo = point[0] < 0;
                EXPECT_EQ(plan.physicalFaces(p, point), lo ? 1u : 2u);
                if (p == 0) {
                    ASSERT_EQ(g.count, r * r);
                    EXPECT_EQ(g.child, -1);
                    PointD<2> const parent{lo ? 0 : 3, point[1] < 0 ? 3 : 2};
                    std::array<double, 3> sum{};
                    for (int i = 0; i < g.count; ++i) {
                        PointD<2> const x{parent[0] * r + i % r, parent[1] * r + i / r};
                        EXPECT_EQ(plan.halos[p].donor(g, i).patch, 1);
                        EXPECT_EQ(plan.halos[p].donor(g, i).index, layout[1].box.flatten(x));
                        auto const part = amr::restrictChild<2, 2>(std::array{2., 0., 0.}, i);
                        for (int j = 0; j < 3; ++j) sum[j] += part[j];
                    }
                    for (int j = 0; j < 3; ++j) EXPECT_NEAR(sum[j], j ? 0. : 2., 1.e-14);
                } else {
                    bool const seam = point[1] == 4 * r;
                    ASSERT_EQ(g.count, 1);
                    EXPECT_EQ(g.first.patch, 0);
                    EXPECT_EQ(g.first.index, layout[0].box.flatten({lo ? 0 : 3, seam ? 0 : 1}));
                    EXPECT_EQ(g.child, (lo ? 0 : r - 1) + (seam ? 0 : r * (r - 1)));
                }
            }
        }
    }
}

TEST(AmrBoundaries, EveryPhysicalOrientationAndPeriodicDefault) {
    std::vector<PatchBox<3>> const layout{{0, Region<3>(3)}};
    for (int bits = 0; bits < 8; ++bits) {
        Topology<3> const topology{{bool(bits & 1), bool(bits & 2), bool(bits & 4)}};
        ExchangePlanD<3> const plan(layout, 3, topology);
        std::array<int, 6> visits{};
        plan.forEachPhysicalFace(layout, 0, [&](Cell c, int d, int sign) {
            EXPECT_TRUE(topology.physical[d]);
            EXPECT_EQ(c.index / layout[0].box.strides()[d] % 3, sign < 0 ? 0 : 2);
            ++visits[2 * d + (sign > 0)];
        });
        for (int face = 0; face < 6; ++face) {
            EXPECT_EQ(visits[face], topology.physical[face / 2] ? 9 : 0);
        }
        for (auto const& face : plan.interfaces) EXPECT_FALSE(topology.physical[face.axis]);
        auto const check = [&](auto const& g) {
            auto const point = g.point(layout[0].box.pad(1));
            auto x = point;
            unsigned mask = 0;
            for (int d = 0; d < 3; ++d) {
                if (x[d] == -1 || x[d] == 3) {
                    if (bits & (1 << d)) {
                        mask |= 1u << (2 * d + (x[d] == 3));
                        x[d] = std::clamp(x[d], 0, 2);
                    } else {
                        x[d] = (x[d] + 3) % 3;
                    }
                }
            }
            EXPECT_EQ(plan.physicalFaces(0, point), mask);
            EXPECT_EQ(g.first.index, layout[0].box.flatten(x));
        };
        auto const& halo = plan.halos[0];
        for (auto const& faces : halo.faces) {
            ASSERT_EQ(faces.size(), 18u);
            for (auto const& g : faces) check(g);
        }
        ASSERT_EQ(halo.corners.size(), 44u);
        for (auto const& g : halo.corners) check(g);
    }
}

}    // namespace
