// Exercise the production DG step with HPX periodic boundary exchanges.
#include <array>
#include <cmath>
#include <valarray>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "runge_kutta.hpp"

namespace {

constexpr int kWidth = 4;

template <int dimensions, int order>
using Grid = HyperSubgrid<double, dimensions, kWidth, order,
    typename RungeKutta<double, order>::type, EulerStateHLLC>;

TEST(Subgrid, CellCentersSpanTheDomain) {
    Grid<2, 1> grid;
    int count = 0;
    grid.initialize([&](auto const& x) {
        EXPECT_DOUBLE_EQ(x[0], (count / kWidth + 0.5) / kWidth);
        EXPECT_DOUBLE_EQ(x[1], (count % kWidth + 0.5) / kWidth);
        ++count;
        return EulerStateHLLC<double, 2>(1.0);
    });
    EXPECT_EQ(count, kWidth * kWidth);
}

template <int dimensions, int order>
void checkUniformStep() {
    using Mesh = Grid<dimensions, order>;
    Mesh grid;
    EulerStateHLLC<double, dimensions> state(0.0);
    state.setDensity(1.0);
    state.setMomentum(0, 0.3);
    state.setEnergy(2.0);
    grid.initialize([&](auto const&) { return state; });
    auto const dt = grid.beginStep();
    ASSERT_GT(dt, 0);
    ASSERT_TRUE(std::isfinite(dt));
    for (int stage = 0; stage < Mesh::RungeKutta::stageCount(); ++stage) {
        grid.subStep(dt, stage);
    }
    grid.endStep();
    auto const padded = grid.createSinglePaddedSubgrid(Face<dimensions>(0, +1));
    for (int field = 0; field < state.fieldCount(); ++field) {
        for (size_t m = 0; m < padded[field].size(); ++m) {
            for (double value : padded[field][m]) {
                EXPECT_NEAR(value, m ? 0.0 : state[field], 2e-13)
                    << "field " << field << " mode " << m;
            }
        }
    }
}

void checkConservation() {
    using Mesh = Grid<2, 3>;
    Mesh grid;
    grid.initialize(initSodShockTube<double, 2>);
    grid.applyLimiter();
    auto const totals = [&grid]() {
        auto const cells = grid.createSinglePaddedSubgrid(Face<2>(0, +1));
        std::array<double, EulerStateHLLC<double, 2>::fieldCount()> sum{};
        for (size_t field = 0; field < sum.size(); ++field) {
            for (int i = 0; i < kWidth * kWidth; ++i) {
                sum[field] += cells[field][0][i];
            }
        }
        return sum;
    };
    auto const before = totals();
    EXPECT_NEAR(before[2], 9.0, 1e-13);
    auto const dt = grid.beginStep();
    for (int stage = 0; stage < Mesh::RungeKutta::stageCount(); ++stage) {
        grid.subStep(dt, stage);
    }
    grid.endStep();
    auto const after = totals();
    for (size_t field = 0; field < before.size(); ++field) {
        EXPECT_NEAR(after[field], before[field], 2e-13) << "field " << field;
    }
}

TEST(Subgrid, PeriodicRungeKuttaStepsPreserveUniformFlowAndConserveSodTotals) {
    char name[] = "subgrid_test";
    char* argv[] = {name, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=2", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char**) {
        checkUniformStep<1, 2>();
        checkUniformStep<2, 3>();
        checkConservation();
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 1, argv, params), 0);
}

}    // namespace
