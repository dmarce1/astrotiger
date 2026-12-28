#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <optional>
#include <stdexcept>

#include <H5Cpp.h>
#include <gtest/gtest.h>

#include "amr_noh_fv.hpp"

namespace amr::noh {
namespace {

class LeBlancFV : public testing::Test {
    Options::Amr const saved = globalOptions.amr;

protected:
    void SetUp() override {
        globalOptions.amr = {};
        globalOptions.amr.layout = "octree";
    }
    void TearDown() override { globalOptions.amr = saved; }
};

TEST_F(LeBlancFV, ExactStatesAndCutCell) {
    // Guermond, Nazarov, Popov and Tomas, SISC 40 (2018), p. A3234,
    // Table 4, rescaled to x0=3 and t=6. Match the two star states
    // independently of the approximate Riemann solver.
    reference::Tube<State> const tube(false);
    EXPECT_NEAR(tube.sample(tube.uStar)[2], 0.0540793353493162, 1.e-14);
    EXPECT_NEAR(tube.rhoShock, 0.00399999806043, 1.e-14);
    EXPECT_NEAR(tube.pStar, 0.00051557792765097, 1.e-16);
    EXPECT_NEAR(tube.x0 + 6 * tube.uStar, 6.73103202835041, 1.e-13);
    EXPECT_NEAR(tube.x0 + 6 * tube.shock, 7.97471017520082, 1.e-13);
    auto& a = globalOptions.amr;
    a.levels = 2;
    for (int ratio : {2, 3}) {
        a.ratio = ratio;
        auto const mesh = initial(32, Problem::leblanc);
        auto const u = totals(mesh);
        EXPECT_NEAR(u[2], 3.006, 1.e-13);
        EXPECT_NEAR(u[3], 0.3000000006, 1.e-13);
        EXPECT_EQ(u[0], 0.);
        int fine = 0;
        for (auto const& patch : mesh.layout) {
            if (patch.level == a.levels) {
                double const dx = mesh.dx(patch.level);
                if (patch.box.lowerBound(0) * dx <= 3 && patch.box.upperBound(0) * dx >= 3)
                    ++fine;
            }
        }
        EXPECT_GT(fine, 0);
    }
}

TEST_F(LeBlancFV, BothEndsUseOutflowFlux) {
    Mesh mesh(8, {{0, {{0}, {4}}}, {0, {{4}, {8}}}}, Problem::leblanc);
    auto const left = reference::gas<State>(1., -0.2, 0., 0.1);
    auto const right = reference::gas<State>(0.3, 0.4, 0., 0.02);
    std::ranges::fill(mesh.cells[0], left);
    std::ranges::fill(mesh.cells[1], right);
    auto const before = totals(mesh);
    History h;
    Stepper step(mesh, 2);
    double const dt = step.advance(h, 0.05);
    auto const after = totals(mesh);
    for (int k = 0; k < 4; ++k) {
        EXPECT_NEAR(h.wall[k], dt * left.flux(0)[k], 1.e-16);
        EXPECT_NEAR(h.inlet[k], dt * right.flux(0)[k], 1.e-16);
        EXPECT_NEAR(after[k] - before[k], h.wall[k] - h.inlet[k], 2.e-15);
    }
    EXPECT_LT(h.wall[2], 0.);
    EXPECT_GT(h.inlet[2], 0.);
}

TEST_F(LeBlancFV, SplitUniformMatchesEveryStep) {
    // Include an aligned jump and a cell cut at x=3.
    for (int width : {60, 64}) {
        for (int order : {1, 2}) {
            auto mesh = initial(width, Problem::leblanc);
            ASSERT_GT(mesh.cells.size(), 1u);
            Uniform grid(reference::Domain("leblanc", width));
            History h;
            Stepper step(mesh, order);
            while (h.time < 6.) {
                double const remaining = 6. - h.time;
                double const dt = grid.advance(h.time, remaining, order);
                ASSERT_EQ(step.advance(h, remaining), dt);
                for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
                    auto const& box = mesh.layout[p].box;
                    for (int i = 0; i < box.volume(); ++i) {
                        auto const& actual = mesh.cells[p][i];
                        auto const& expected = grid.cells[box.lowerBound(0) + i];
                        for (int k = 0; k < State::fieldCount(); ++k) {
                            ASSERT_EQ(std::bit_cast<std::uint64_t>(actual[k]),
                                std::bit_cast<std::uint64_t>(expected[k]))
                                << "cycle=" << h.cycle << " cell=" << box.lowerBound(0) + i << " field=" << k;
                        }
                    }
                }
                ASSERT_EQ(h.samples, grid.balance.samples);
                ASSERT_EQ(h.tauUses, grid.balance.tauUses);
                ASSERT_EQ(h.retries, grid.retries);
            }
            EXPECT_NEAR(h.wall[2] - h.inlet[2], grid.balance.mass, 5.e-14);
            EXPECT_NEAR(h.wall[3] - h.inlet[3], grid.balance.energy, 5.e-14);
        }
    }
}

TEST_F(LeBlancFV, AdaptiveErrorsDecreaseAgainstExactCellMeans) {
    auto& a = globalOptions.amr;
    a.levels = 2;
    reference::Tube<State> const tube(false);
    for (int order : {1, 2}) {
        a.layout = order == 1 ? "patch" : "octree";
        double lastDensity = 1., lastVelocity = 1.;
        for (int width : {60, 120, 240}) {
            auto mesh = initial(width, Problem::leblanc);
            History h;
            auto const start = totals(mesh);
            std::optional<Stepper> step;
            while (h.time < 6.) {
                if (!step) step.emplace(mesh, order);
                step->advance(h, 6. - h.time);
                if (h.cycle % a.regridInterval == 0) {
                    auto const n = h.regrids;
                    adapt(mesh, h);
                    if (n != h.regrids) step.reset();
                }
            }
            EXPECT_GT(h.refined, 0u);
            EXPECT_GT(h.coarsened, 0u);
            auto const finish = totals(mesh);
            for (int k = 0; k < 4; ++k)
                EXPECT_NEAR(finish[k] - start[k], h.wall[k] - h.inlet[k], 5.e-12);
            double density = 0, velocity = 0;
            for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
                auto const& [l, box] = mesh.layout[p];
                reference::Domain const d("leblanc", width * refinementPower(l));
                for (int i = 0; i < box.volume(); ++i) {
                    auto const& u = mesh.cells[p][i];
                    auto const exact = tube.cell(d, box.lowerBound(0) + i, h.time);
                    ASSERT_GT(u.getDensity(), 0.);
                    ASSERT_GT(u.getPressure(), 0.);
                    ASSERT_GT(u.getTau(), 0.);
                    density += d.dx / 9 * std::abs(u[2] - exact[2]);
                    velocity += d.dx / 9 * std::abs(u[0] / u[2] - exact[0] / exact[2]);
                }
            }
            EXPECT_LT(density, lastDensity);
            EXPECT_LT(velocity, lastVelocity);
            lastDensity = density;
            lastVelocity = velocity;
        }
    }
}

TEST_F(LeBlancFV, RejectsWrongProblemAndBadLastBlockBeforeInstallingHistory) {
    namespace fs = std::filesystem;
    auto const stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    auto const path = (fs::temp_directory_path() / ("leblanc_" + std::to_string(stamp) + ".h5")).string();
    globalOptions.amr.levels = 2;
    auto mesh = initial(360, Problem::leblanc);
    History h;
    Stepper(mesh, 2).advance(h, 0.01);
    writeCheckpoint(mesh, h, 2, path);
    History saved;
    saved.cycle = 101;
    EXPECT_THROW(readCheckpoint(360, 2, path, 6., saved), std::runtime_error);
    EXPECT_EQ(saved.cycle, 101);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto data = file.openDataSet("cells");
        auto space = data.getSpace();
        hsize_t dims[2];
        space.getSimpleExtentDims(dims);
        ASSERT_GT(dims[0], 256u);
        hsize_t const last[] = {dims[0] - 1, 4}, one[] = {1, 1};
        space.selectHyperslab(H5S_SELECT_SET, one, last);
        double const bad = std::numeric_limits<double>::quiet_NaN();
        data.write(&bad, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, one), space);
    }
    EXPECT_THROW(readCheckpoint(360, 2, path, 6., saved, Problem::leblanc), std::runtime_error);
    EXPECT_EQ(saved.cycle, 101);
    writeCheckpoint(initial(360), History{}, 2, path);
    EXPECT_THROW(readCheckpoint(360, 2, path, 6., saved, Problem::leblanc), std::runtime_error);
    EXPECT_EQ(saved.cycle, 101);
    fs::remove(path);
}

}    // namespace
}    // namespace amr::noh
