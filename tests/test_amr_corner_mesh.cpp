#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <H5Cpp.h>
#include <gtest/gtest.h>

#include "amr_corner_mesh.hpp"
#include "literature_hydro_fv.hpp"

namespace {

using namespace amr::corner;
namespace ref = problems::literature_hydro;

class CornerMesh : public testing::Test {
    Options::Amr saved = globalOptions.amr;

protected:
    void SetUp() override {
        globalOptions.amr = {};
        globalOptions.amr.levels = 2;
    }

    void TearDown() override { globalOptions.amr = saved; }
};

TEST_F(CornerMesh, TwoIndependentWallsAndNoOppositeDonor) {
    auto const mesh = initial(16);
    auto const u = ref::gas<State>(1.2, -0.9, -0.7, 0.41);
    auto const lowX = mesh.plan.physicalFaces(0, {-1, 0});
    auto const lowY = mesh.plan.physicalFaces(0, {0, -1});
    auto const both = mesh.plan.physicalFaces(0, {-1, -1});
    EXPECT_EQ(lowX, 1u);
    EXPECT_EQ(lowY, 4u);
    EXPECT_EQ(both, 5u);
    EXPECT_EQ(mesh.plan.physicalFaces(0, {16, 16}), 10u);
    for (int k = 0; k < State::fieldCount(); ++k) {
        EXPECT_EQ(reflect(u, lowX)[k], k == 0 ? -u[k] : u[k]);
        EXPECT_EQ(reflect(u, lowY)[k], k == 1 ? -u[k] : u[k]);
        EXPECT_EQ(reflect(u, both)[k], k < 2 ? -u[k] : u[k]);
    }
    EXPECT_EQ(reflect(reflect(u, lowX), lowY), reflect(reflect(u, lowY), lowX));
    amr::ExchangePlanD<2> full(mesh.layout, mesh.width, topology);
    std::array<double, 4> length{};
    int origin = 0;
    double inflow = 0;
    constexpr double t = 0.45;
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        auto const& [l, b] = mesh.layout[p];
        auto const& d = mesh.domains[l];
        full.forEachPhysicalFace(mesh.layout, p, [&](amr::Cell c, int axis, int sign) {
            auto const x = mesh.point(c);
            if (x == amr::Point{0, 0}) ++origin;
            length[2 * axis + (sign > 0)] += d.dx;
            auto const flux = boundary(mesh, c, u, axis, sign, t);
            if (sign < 0) {
                State const expected = solveRiemannProblem(reflect(u, 1u << (2 * axis)), u, axis);
                for (int k = 0; k < State::fieldCount(); ++k)
                    EXPECT_EQ(flux[k], k == axis ? expected[k] : 0.);
            } else {
                inflow -= d.dx * flux[2];
                EXPECT_NE(flux[2], boundary(mesh, c, u, axis, sign, 0)[2]);
                EXPECT_EQ(flux, ref::boundaryFlux(d, u, axis, sign, x[1 - axis], t));
            }
        });
        auto const check = [&](auto const& ghost) {
            auto const point = ghost.point(b.pad(1));
            auto x = point;
            for (auto& value : x) value = std::clamp(value, 0, d.nx - 1);
            auto const mask = full.physicalFaces(l, point);
            if (!mask) return;
            auto const c = full.locate(mesh.layout, l, x);
            EXPECT_EQ(ghost.first.patch, c.patch);
            EXPECT_EQ(ghost.first.index, c.index);
        };
        for (auto const& face : full.halos[p].faces)
            for (auto const& ghost : face) check(ghost);
        for (auto const& ghost : full.halos[p].corners) check(ghost);
    }
    EXPECT_EQ(origin, 2);
    for (double x : length) EXPECT_DOUBLE_EQ(x, 1.);
    EXPECT_NEAR(inflow, 2 * std::asinh(1.) + std::numbers::pi * t / 2, 1.e-12);
    for (auto const& f : mesh.plan.interfaces) {
        auto const l = mesh.point(f.left), r = mesh.point(f.right);
        auto const a = mesh.domains[mesh.layout[f.left.patch].level].nx;
        auto const b = mesh.domains[mesh.layout[f.right.patch].level].nx;
        EXPECT_EQ((l[f.axis] + 1) * b, r[f.axis] * a);
    }
}

TEST_F(CornerMesh, InitialQuadratureMatchesUniformGrid) {
    globalOptions.amr.levels = 0;
    globalOptions.amr.layout = "octree";
    auto const mesh = initial(12);
    ref::Grid<State> const uniform(mesh.domains.front());
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        auto const& box = mesh.layout[p].box;
        forEach(box, [&](amr::Point const& x) {
            EXPECT_EQ(mesh.cells[p][box.flatten(x)], uniform.cells[mesh.domains.front().index(x[0], x[1])]);
        });
    }
}

TEST_F(CornerMesh, BadGeometryAndLateStateLeaveHistoryIntact) {
    namespace fs = std::filesystem;
    auto mesh = initial(32);
    auto const directory = fs::temp_directory_path() /
        ("octoII_corner_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    ASSERT_TRUE(fs::create_directory(directory));
    auto const path = (directory / "corner.h5").string();
    History h;
    h.initial = totals(mesh);
    h.cycle = 5;
    h.time = 0.1;
    h.updates = 2511;
    h.samples = 5022;
    writeCheckpoint(mesh, h, 2, path);
    History check;
    check.cycle = 721;
    EXPECT_THROW(readCheckpoint(32, 1, path, 0.6, check), std::runtime_error);
    EXPECT_THROW(readCheckpoint(32, 2, path, 0.01, check), std::runtime_error);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        std::array const wrong{1, 2};
        file.openDataSet("wall_inlet_masks").write(wrong.data(), H5::PredType::NATIVE_INT);
    }
    EXPECT_THROW(readCheckpoint(32, 2, path, 0.6, check), std::runtime_error);
    writeCheckpoint(mesh, h, 2, path);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto ds = file.openDataSet("patches");
        std::vector<int> rows(mesh.layout.size() * 5);
        ds.read(rows.data(), H5::PredType::NATIVE_INT);
        std::copy_n(rows.begin(), 5, rows.begin() + 5);
        ds.write(rows.data(), H5::PredType::NATIVE_INT);
    }
    EXPECT_THROW(readCheckpoint(32, 2, path, 0.6, check), std::invalid_argument);
    writeCheckpoint(mesh, h, 2, path);
    mesh.cells.back().back()[2] = -1;
    EXPECT_THROW(writeCheckpoint(mesh, h, 2, path), std::runtime_error);
    EXPECT_FALSE(fs::exists(path + ".tmp"));
    History restored;
    EXPECT_GT(readCheckpoint(32, 2, path, 0.6, restored).cells.back().back()[2], 0.);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto ds = file.openDataSet("cells");
        auto slab = ds.getSpace();
        hsize_t shape[2];
        slab.getSimpleExtentDims(shape);
        ASSERT_GT(shape[0], 1024u);
        hsize_t const first[]{shape[0] - 1, 3}, one[]{1, 1};
        slab.selectHyperslab(H5S_SELECT_SET, one, first);
        double const invalid = std::numeric_limits<double>::infinity();
        ds.write(&invalid, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, one), slab);
    }
    EXPECT_THROW(readCheckpoint(32, 2, path, 0.6, check), std::runtime_error);
    EXPECT_EQ(check.cycle, 721);
    fs::remove(path);
    fs::remove(directory);
}

}    // namespace
