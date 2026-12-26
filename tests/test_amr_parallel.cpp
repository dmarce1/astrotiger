#include <array>
#include <atomic>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "amr_parallel.hpp"
#include "hydro_problems.hpp"
#include "options.hpp"

namespace {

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
