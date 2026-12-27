#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <H5Cpp.h>
#include <gtest/gtest.h>

#include "amr_noh_mesh.hpp"

namespace {

using namespace amr::noh;
namespace fs = std::filesystem;

class NohMesh : public testing::Test {
    Options::Amr const saved = globalOptions.amr;
    fs::path directory;

protected:
    std::string path;

    void SetUp() override {
        globalOptions.amr = {};
        globalOptions.amr.levels = 2;
        auto const ticks = std::chrono::steady_clock::now().time_since_epoch().count();
        directory = fs::temp_directory_path() / ("octoII_noh_" + std::to_string(ticks));
        ASSERT_TRUE(fs::create_directory(directory));
        path = (directory / "state.h5").string();
    }

    void TearDown() override {
        globalOptions.amr = saved;
        if (!path.empty()) {
            fs::remove(path);
            fs::remove(directory);
        }
    }
};

State integral(Mesh const& mesh) {
    State sum;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        double const dx = 1. / (mesh.width * amr::refinementPower(mesh.layout[p].level));
        for (auto const& u : mesh.cells[p])
            for (int k = 0; k < State::fieldCount(); ++k) sum[k] += dx * u[k];
    }
    return sum;
}

TEST_F(NohMesh, RestrictsAndProlongsAllMeans) {
    auto& a = globalOptions.amr;
    for (auto const* mode : {"patch", "octree"}) {
        a.layout = mode;
        for (int r : {2, 3}) {
            a.ratio = r;
            auto mesh = initial(64);
            // Smooth nonconstant wall data should coarsen while a jump far
            // from the wall moves first to level one and then to level two.
            for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
                auto const& [level, box] = mesh.layout[p];
                for (int i = 0; i < box.volume(); ++i) {
                    double const x = (box.lowerBound(0) + i + 0.5) /
                        (mesh.width * amr::refinementPower(level));
                    mesh.cells[p][i] = problems::literature_hydro::gas<State>(
                        1 + 0.1 * x + (x >= 0.5), -0.5 + x, 0, 1 + x);
                }
            }
            auto const sum = integral(mesh);
            History h;
            for (int j = 0; j < 2; ++j) {
                adapt(mesh, h);
                auto const next = integral(mesh);
                for (int k = 0; k < State::fieldCount(); ++k)
                    EXPECT_NEAR(sum[k], next[k], 1.e-13) << mode << " ratio=" << r << " field=" << k;
            }
            EXPECT_EQ(h.regrids, 2u);
            EXPECT_GT(h.refined, 0u);
            EXPECT_GT(h.coarsened, 0u);
            EXPECT_EQ(h.migrated, 0u);
        }
    }
}

TEST_F(NohMesh, RebuildsPhysicalFacesAndRejectsWrongConfiguration) {
    auto mesh = initial(512);
    History h;
    h.time = 0.125;
    h.cycle = 41;
    h.samples = 1234;
    h.updates = 617;
    h.wall[0] = 0.1;
    h.inlet[2] = -h.time;
    h.regrids = 3;
    h.migrated = 57;
    writeCheckpoint(mesh, h, 2, path);
    History history;
    auto const restored = readCheckpoint(512, 2, path, 0.6, history);
    EXPECT_EQ(restored.cells, mesh.cells);
    EXPECT_EQ(history.time, h.time);
    EXPECT_EQ(history.cycle, h.cycle);
    EXPECT_EQ(history.samples, h.samples);
    EXPECT_EQ(history.wall, h.wall);
    EXPECT_EQ(history.inlet, h.inlet);
    EXPECT_EQ(history.migrated, h.migrated);
    int walls = 0, inlets = 0;
    for (std::size_t p = 0; p < restored.layout.size(); ++p)
        restored.plan.forEachPhysicalFace(restored.layout, p, [&](amr::Cell, int axis, int sign) {
            EXPECT_EQ(axis, 0);
            (sign < 0 ? walls : inlets)++;
        });
    EXPECT_EQ(walls, 1);
    EXPECT_EQ(inlets, 1);
    EXPECT_THROW(readCheckpoint(512, 1, path, 0.6, history), std::runtime_error);
    EXPECT_THROW(readCheckpoint(256, 2, path, 0.6, history), std::runtime_error);
    EXPECT_THROW(readCheckpoint(512, 2, path, 0.1, history), std::runtime_error);
    globalOptions.amr.regridInterval++;
    EXPECT_THROW(readCheckpoint(512, 2, path, 0.6, history), std::runtime_error);
    globalOptions.amr.regridInterval--;
    globalOptions.amr.threshold *= 2;
    EXPECT_THROW(readCheckpoint(512, 2, path, 0.6, history), std::runtime_error);
}

TEST_F(NohMesh, RejectsMissingCoverageAndInvalidFinalBlock) {
    auto mesh = initial(512);
    History h;
    writeCheckpoint(mesh, h, 1, path);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto data = file.openDataSet("patches");
        std::vector<int> rows(mesh.layout.size() * 3);
        data.read(rows.data(), H5::PredType::NATIVE_INT);
        rows[2] -= globalOptions.amr.blockSize;
        data.write(rows.data(), H5::PredType::NATIVE_INT);
    }
    EXPECT_THROW(readCheckpoint(512, 1, path, 0.6, h), std::invalid_argument);
    writeCheckpoint(mesh, h, 1, path);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto data = file.openDataSet("cells");
        auto space = data.getSpace();
        hsize_t dims[2];
        space.getSimpleExtentDims(dims);
        ASSERT_GT(dims[0], 256u);
        hsize_t const last[] = {dims[0] - 1, 2}, one[] = {1, 1};
        space.selectHyperslab(H5S_SELECT_SET, one, last);
        double const bad = std::numeric_limits<double>::quiet_NaN();
        data.write(&bad, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, one), space);
    }
    h.cycle = 99;
    EXPECT_THROW(readCheckpoint(512, 1, path, 0.6, h), std::runtime_error);
    EXPECT_EQ(h.cycle, 99);
}

TEST_F(NohMesh, FailedWritePreservesPreviousFile) {
    auto mesh = initial(512);
    History h;
    writeCheckpoint(mesh, h, 2, path);
    mesh.cells.back().back()[2] = -1;
    EXPECT_THROW(writeCheckpoint(mesh, h, 2, path), std::runtime_error);
    EXPECT_FALSE(fs::exists(path + ".tmp"));
    EXPECT_EQ(readCheckpoint(512, 2, path, 0.6, h).cells.back().back()[2], 1.);
}

}    // namespace
