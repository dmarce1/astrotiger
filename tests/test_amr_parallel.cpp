#include <array>
#include <atomic>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "amr_launch.hpp"
#include "amr_parallel.hpp"
#include "amr_partition.hpp"
#include "hydro_problems.hpp"
#include "options.hpp"

namespace {

TEST(AmrDistributed, MortonCutUsesActiveWorkAndLeavesSpareSitesIdle) {
    // In physical order the four patches have volumes 5, 3, 2 and 2.
    // Subcycling doubles the work of the two fine patches at the right.
    using Box = amr::Region<1>;
    std::vector<amr::PatchBox<1>> const layout{
        {1, Box(18, 20)}, {0, Box(5, 8)}, {0, Box(0, 5)}, {1, Box(16, 18)}};
    using amr::distributed::partition;
    EXPECT_EQ(partition<1>(layout, 1, 2, false), (std::vector<size_t>{1, 1, 0, 1}));
    EXPECT_EQ(partition<1>(layout, 1, 2, true), (std::vector<size_t>{1, 0, 0, 1}));
    EXPECT_EQ(partition<1>(layout, 1, 6, true), (std::vector<size_t>{3, 1, 0, 2}));
}

TEST(AmrDistributed, RejectsInvalidMortonKeysAndMissingOwners) {
    using amr::distributed::partition;
    std::vector<amr::PatchBox<1>> layout{{0, amr::Region<1>(4)}};
    EXPECT_THROW(partition<1>(layout, 0, 0, false), std::invalid_argument);
    EXPECT_THROW(partition<1>(layout, -1, 2, false), std::invalid_argument);
    EXPECT_THROW(partition<1>(layout, 14, 2, true), std::invalid_argument);
    layout.front().level = 1;
    EXPECT_THROW(partition<1>(layout, 0, 2, true), std::invalid_argument);
    layout.front() = {1, amr::Region<1>(32767, 32768)};
    EXPECT_EQ(partition<1>(layout, 1, 1, true), (std::vector<size_t>{0}));
}

TEST(AmrDistributed, GatherAtFirstSynchronizedEvent) {
    Options options;
    struct Output {
        bool output;
        int outputEvery, checkpointInterval;
    } run{true, 5, 3};
    using amr::distributed::batchLimit;
    options.amr.regridInterval = 4;
    EXPECT_EQ(batchLimit(4, options.amr, run), 1);
    EXPECT_EQ(batchLimit(5, options.amr, run), 1);
    run.output = false;
    EXPECT_EQ(batchLimit(5, options.amr, run), 3);
    options.amr.batchCycles = 2;
    EXPECT_EQ(batchLimit(5, options.amr, run), 2);
    EXPECT_THROW(batchLimit(std::numeric_limits<int>::max(), options.amr, run), std::overflow_error);
}

TEST(AmrParallel, JoinOnFailureAndReuse) {
    char name[] = "amr_parallel_test";
    char mask[] = "--hpx:use-process-mask";
    char *argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=2", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char **) {
        EXPECT_EQ(amr::patchWorkers(), 2u);
        auto const saved = getOptions().amr.parallel;
        std::array<std::atomic<int>, 67> counts{};
        globalOptions.amr.parallel = false;
        size_t next = 0;
        amr::forPatches(counts.size(), [&](size_t p) { EXPECT_EQ(next++, p); });
        EXPECT_EQ(next, counts.size());
        globalOptions.amr.parallel = true;
        struct Retry {};
        auto const attempt = [&] {
            amr::forPatches(counts.size(), [&](size_t p) {
                if (p == 1) {
                    throw Retry{};
                }
                ++counts[p];
            });
        };
        EXPECT_THROW(attempt(), Retry);
        // The survivor must have drained the queue before we can reuse it.
        for (size_t p = 0; p < counts.size(); ++p) {
            EXPECT_EQ(counts[p].load(), int(p != 1));
        }
        amr::forPatches(counts.size(), [&](size_t p) { ++counts[p]; });
        for (size_t p = 0; p < counts.size(); ++p) {
            EXPECT_EQ(counts[p].load(), 1 + int(p != 1));
        }
        globalOptions.amr.parallel = saved;
        return hpx::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

template <typename Mesh>
void checkWorker() {
    Mesh reference(32, 1, amr::LayoutMode::octree);
    reference.initialize(initSodShockTube<double, 2>);
    ASSERT_TRUE(reference.adapt(0.08));
    typename Mesh::Layout layout;
    for (size_t p = 0; p < reference.size(); ++p) {
        layout.push_back(reference.region(p));
    }
    std::vector<size_t> owners(layout.size());
    Mesh worker(32, 1, layout, owners);
    for (size_t p = 0; p < reference.size(); ++p) {
        ASSERT_TRUE(worker.owns(p));
        worker.state(p) = reference.state(p);
    }
    double time = 0;
    for (auto step : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        double const dt = reference.advance(time, 1, step);
        EXPECT_EQ(worker.advance(time, 1, step), dt);
        time += dt;
        EXPECT_EQ(reference.lastCellUpdates(), worker.lastCellUpdates());
        EXPECT_EQ(reference.totals(), worker.totals());
    }
    EXPECT_EQ(worker.payloadBytes(), 0u);
    EXPECT_EQ(worker.packets(), 0u);
    EXPECT_THROW(worker.adapt(0.08), std::logic_error);
    EXPECT_THROW(worker.regrid(layout), std::logic_error);
    owners.back() = 1;
    EXPECT_THROW(Mesh(32, 1, layout, owners), std::invalid_argument);
    owners.pop_back();
    EXPECT_THROW(Mesh(32, 1, layout, owners), std::invalid_argument);
}

TEST(AmrDistributed, RkWorker) {
    checkWorker<amr::Hydro>();
}

TEST(AmrDistributed, AderWorker) {
    checkWorker<amr::AderHydro>();
}

}    // namespace
