#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "mcfld/cuda_transport.hpp"
#include "mcfld/mesh.hpp"

namespace {

using namespace mcfld;

TEST(McfldMesh, CompactDeviceLeafRetainsPhysicalWidth) {
    cuda_detail::DeviceLeaf leaf{};
    for (int level = 0; level <= 6; ++level) {
        leaf.units = std::uint8_t(64u >> level);
        int const last = (128 << level) - 1;
        leaf.index[2] = std::uint16_t(last);
        ASSERT_EQ(leaf.index[2], last);
        for (double root : {1., 1. / 3, 0x1.fffffffffffffp+300, 0x1.42p-900}) {
            ASSERT_EQ(std::bit_cast<std::uint64_t>(leaf.width(root)),
                std::bit_cast<std::uint64_t>(root / (1 << level))) << root << ' ' << level;
        }
    }
}

// Refine a single path all the way to the deepest level. Keep the chosen
// octant in slot zero for the next split, in arbitrary sibling order.
std::vector<Leaf> nested(int depth, int octant = 0) {
    auto cells = uniformlyRooted(2);
    for (int level = 1; level <= depth; ++level) {
        auto const p = cells.front().index;
        for (int c = 7; c >= 0; --c) {
            Leaf leaf{p, level};
            for (int d = 0; d < 3; ++d) {
                leaf.index[d] = 2 * p[d] + ((c >> d) & 1);
            }
            if (c == octant) {
                cells.front() = leaf;
            } else {
                cells.push_back(leaf);
            }
        }
    }
    return cells;
}

TEST(McfldMesh, RootOrderBoundariesAndWrap) {
    for (bool periodic : {false, true}) {
        auto const mesh = LeafMesh::build(3, periodic, uniformlyRooted(3), 27);
        ASSERT_EQ(mesh->leaves.size(), 27u);
        EXPECT_EQ(mesh->locate({2, 1, 0}, 0), 5u);
        for (int axis = 0, stride = 1; axis < 3; ++axis, stride *= 3) {
            EXPECT_EQ(mesh->adjacent(0, axis, 1).front(), stride);
            EXPECT_EQ(mesh->adjacent(0, axis, -1).front(), periodic ? 2 * stride : -1);
            EXPECT_EQ(mesh->adjacent(26, axis, 1).front(), periodic ? 26 - 2 * stride : -1);
        }
    }
    auto const one = LeafMesh::build(1, true, uniformlyRooted(1), 1);
    EXPECT_EQ(one->adjacent(0, 2, -1).front(), 0);
}

TEST(McfldMesh, FaceQuadrantsAndCenterTie) {
    auto const mesh = LeafMesh::build(2, true, nested(1), 15);
    for (int axis = 0; axis < 3; ++axis) {
        for (int side : {-1, 1}) {
            auto const coarse = 1 << axis;
            auto const face = mesh->adjacent(coarse, axis, side);
            ASSERT_EQ(face.size(), 4u);
            for (int q = 0; q < 4; ++q) {
                std::array<int, 3> p{};
                p[axis] = side < 0;
                p[(axis + 1) % 3] = q % 2;
                p[(axis + 2) % 3] = q / 2;
                ASSERT_EQ(face[q], static_cast<int>(mesh->locate(p, 1)));
                auto const back = mesh->adjacent(face[q], axis, -side);
                ASSERT_EQ(back.size(), 1u);
                EXPECT_EQ(back.front(), coarse);
            }
        }
    }
    auto const deeper = LeafMesh::build(2, false, nested(3, 7), 1000);
    auto const center = deeper->locate({0, 0, 0}, 0);
    EXPECT_EQ(deeper->leaves[center], (Leaf{{2, 2, 2}, 2}));
    EXPECT_EQ(deeper->locate({128, 128, 128}, 8), center);
    EXPECT_EQ(deeper->locate({511, 511, 511}, 8), deeper->locate({1, 1, 1}, 0));
}

TEST(McfldMesh, LocalRefinementBalancesFacesIncludingSeams) {
    auto const input = nested(6);
    auto const bounded = LeafMesh::build(2, false, input, input.size());
    EXPECT_EQ(bounded->leaves, input);
    EXPECT_THROW(LeafMesh::build(2, true, input, input.size()), std::length_error);
    for (bool periodic : {false, true}) {
        auto const mesh = LeafMesh::build(2, periodic, nested(6, periodic ? 0 : 1), 4096);
        ASSERT_GT(mesh->leaves.size(), input.size());
        std::size_t volume = 0;
        for (std::size_t i = 0; i < mesh->leaves.size(); ++i) {
            auto const& cell = mesh->leaves[i];
            EXPECT_EQ(mesh->locate(cell.index, cell.level), i);
            volume += 1u << (3 * (6 - cell.level));
            for (int axis = 0; axis < 3; ++axis) {
                for (int side : {-1, 1}) {
                    auto const face = mesh->adjacent(i, axis, side);
                    int const normal = cell.index[axis] + side;
                    if (!periodic && (normal < 0 || normal >= (2 << cell.level))) {
                        ASSERT_EQ(face.size(), 1u);
                        EXPECT_EQ(face.front(), -1);
                        continue;
                    }
                    ASSERT_TRUE(face.size() == 1 || face.size() == 4);
                    for (int neighbor : face) {
                        ASSERT_GE(neighbor, 0);
                        ASSERT_LT(static_cast<std::size_t>(neighbor), mesh->leaves.size());
                        int const jump = mesh->leaves[neighbor].level - cell.level;
                        EXPECT_GE(jump, -1);
                        EXPECT_LE(jump, 1);
                        EXPECT_EQ(face.size(), jump == 1 ? 4u : 1u);
                        auto const back = mesh->adjacent(neighbor, axis, -side);
                        EXPECT_EQ(std::count(back.begin(), back.end(), static_cast<int>(i)), 1);
                    }
                }
            }
        }
        EXPECT_EQ(volume, 8u << 18);
    }
}

TEST(McfldMesh, RejectsHolesDuplicatesAndInvalidCoordinates) {
    auto cells = uniformlyRooted(2);
    EXPECT_THROW(LeafMesh::build(2, false, cells, 7), std::length_error);
    cells[0] = cells[1];
    EXPECT_THROW(LeafMesh::build(2, false, cells, 8), std::invalid_argument);
    cells[0] = {{2, 0, 0}, 0};
    EXPECT_THROW(LeafMesh::build(2, false, cells, 8), std::invalid_argument);
    cells[0] = {{0, 0, 0}, 1};
    EXPECT_THROW(LeafMesh::build(2, false, cells, 8), std::invalid_argument);
    EXPECT_THROW(LeafMesh::build(2, false, nested(7), 100), std::invalid_argument);
    cells.pop_back();
    EXPECT_THROW(LeafMesh::build(2, false, cells, 8), std::invalid_argument);
    EXPECT_THROW(uniformlyRooted(129), std::invalid_argument);
}

}    // namespace
