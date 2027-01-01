#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "amr_faces.hpp"
#include "amr_gravity_work.hpp"
#include "amr_hydro.hpp"
#include "amr_hydro_vote.hpp"
#include "amr_launch.hpp"
#include "amr_parallel.hpp"
#include "amr_partition.hpp"
#include "amr_regrid.hpp"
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

TEST(AmrDistributed, MortonCutRetainsTheFractionalWorkTarget) {
    using Box = amr::Region<1>;
    using amr::distributed::partition;
    std::vector<amr::PatchBox<1>> layout{
        {0, Box(0, 1)}, {0, Box(1, 2)}, {0, Box(2, 4)}, {0, Box(4, 5)}};
    // The first cut is closer to 2 than 1 at a target of 5/3.
    EXPECT_EQ(partition<1>(layout, 0, 3, false, AmrPartition::morton),
        (std::vector<size_t>{0, 0, 1, 2}));
    // On an exact tie the boundary patch stays on the first site.
    layout.pop_back();
    layout.back().box = Box(2, 3);
    EXPECT_EQ(partition<1>(layout, 0, 2, false, AmrPartition::morton),
        (std::vector<size_t>{0, 0, 1}));
}

TEST(AmrDistributed, SubcycledVolumeBalancesBothTicksOnSixRootBlocksPerAxis) {
    using amr::distributed::partition;
    // Eight central parents, as in the initial 24^3 Sedov octree.
    std::vector<amr::PointD<3>> tags;
    forEach(amr::Region<3>(11, 13), [&](auto x) { tags.push_back(x); });
    auto const layout = amr::makeLayout<3>(24, {tags}, amr::LayoutMode::octree, 4);
    ASSERT_EQ(layout.size(), 272u);
    auto const original = partition<3>(layout, 1, 2, true, AmrPartition::morton);
    auto const owners = partition<3>(layout, 1, 2, true, AmrPartition::level);
    EXPECT_EQ(owners, partition<3>(layout, 1, 2, true, AmrPartition::domain));
    std::array<int, 2> oldFirst{}, newFirst{};
    for (size_t p = 0; p < layout.size(); ++p) {
        auto const &[level, box] = layout[p];
        oldFirst[level] += original[p] == 0;
        newFirst[level] += owners[p] == 0;
        // Keep each half of the domain contiguous through the refinement.
        EXPECT_EQ(owners[p], size_t(box.lowerBound(2) >= (12 << level)));
    }
    EXPECT_EQ(oldFirst, (std::array{56, 56}));
    EXPECT_EQ(newFirst, (std::array{104, 32}));
    EXPECT_EQ(partition<3>(layout, 1, 2, false, AmrPartition::level),
        partition<3>(layout, 1, 2, false, AmrPartition::morton));
}

TEST(AmrDistributed, OffCenterLevelCutsAndSpareSites) {
    using amr::distributed::partition;
    auto const layout = amr::makeLayout<3>(24, {{{0, 0, 0}}}, amr::LayoutMode::octree, 4);
    auto const owners = partition<3>(layout, 1, 3, true, AmrPartition::level);
    std::array<int, 3> coarse{}, fine{};
    for (size_t p = 0; p < layout.size(); ++p) {
        ++(layout[p].level ? fine : coarse).at(owners[p]);
    }
    EXPECT_EQ(coarse, (std::array{72, 72, 71}));
    EXPECT_EQ(fine, (std::array{3, 3, 2}));
    // Eight fine patches cannot fill nine sites. A contiguous cut keeps
    // all nine busy and does not put every sparse level on site zero.
    auto const nine = partition<3>(layout, 1, 9, true, AmrPartition::level);
    EXPECT_EQ(nine, partition<3>(layout, 1, 9, true, AmrPartition::domain));
    std::array<bool, 9> used{};
    for (auto owner : nine) {
        used.at(owner) = true;
    }
    for (bool active : used) {
        EXPECT_TRUE(active);
    }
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

TEST(AmrDistributed, AutomaticRegridsFollowOccupiedLevels) {
    struct Mesh {
        struct Patch { int level; };
        std::array<Patch, 2> patches;
        std::size_t size() const { return patches.size(); }
        Patch region(std::size_t p) const { return patches[p]; }
    };
    Options::Amr options;
    options.subcycle = true;
    options.regridByFineStep = true;
    Mesh mesh{{Mesh::Patch{3}, Mesh::Patch{3}}};
    amr::RegridSchedule schedule(options, mesh);
    EXPECT_EQ(schedule.until(0), 4);
    EXPECT_FALSE(schedule.due(2));
    EXPECT_TRUE(schedule.due(4));

    Mesh light = mesh;
    light.patches[0].level = 0;
    EXPECT_EQ(amr::RegridSchedule::coupled(options, mesh, light).until(0), 1);
    EXPECT_EQ(amr::RegridSchedule::coupled(options, light, mesh).until(0), 1);
    mesh.patches[1].level = 2;
    schedule = {options, mesh, 4};
    EXPECT_EQ(schedule.until(4), 2);
    EXPECT_EQ(amr::RegridSchedule(options, 1, 4).until(4), 2);
    EXPECT_EQ(amr::RegridSchedule(options, 7, 4).until(4), 1);
    EXPECT_TRUE(schedule.due(6));
    mesh.patches[1].level = 1;
    schedule = {options, mesh, 6};
    EXPECT_EQ(schedule.until(6), 1);
    mesh.patches[1].level = 0;
    schedule = {options, mesh, 7};
    EXPECT_EQ(schedule.until(7), 1);

    // Coarsening after an odd cycle starts a fresh interval. Its phase
    // is also sufficient to recover the schedule at the next restart.
    mesh.patches[1].level = 3;
    schedule = {options, mesh, 9};
    EXPECT_FALSE(schedule.due(12));
    EXPECT_TRUE(schedule.due(13));
    amr::RegridSchedule const restored(options, mesh, schedule.offset());
    EXPECT_EQ(restored.until(10), 3);
    EXPECT_TRUE(restored.due(13));

    mesh.patches[1].level = 0;
    options.regridByFineStep = false;
    options.regridInterval = 7;
    schedule = {options, mesh};
    EXPECT_EQ(schedule.until(5), 2);
    options.regridInterval = 0;
    schedule = {options, mesh};
    EXPECT_FALSE(schedule.due(7));
    EXPECT_EQ(schedule.until(7), std::numeric_limits<int>::max());
}

TEST(AmrDistributed, GatherAtFirstSynchronizedEvent) {
    Options options;
    struct Output {
        bool output;
        int outputEvery, checkpointInterval;
    } run{true, 5, 3};
    using amr::distributed::batchLimit;
    options.amr.regridInterval = 4;
    amr::Hydro const grid(8, 0);
    amr::RegridSchedule const regrid(options.amr, grid);
    EXPECT_EQ(batchLimit(4, options.amr, run, regrid), 1);
    EXPECT_EQ(batchLimit(5, options.amr, run, regrid), 1);
    run.output = false;
    EXPECT_EQ(batchLimit(5, options.amr, run, regrid), 3);
    options.amr.batchCycles = 2;
    EXPECT_EQ(batchLimit(5, options.amr, run, regrid), 2);
    EXPECT_THROW(batchLimit(std::numeric_limits<int>::max(), options.amr, run, regrid), std::overflow_error);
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
            counts[p] = 0;
        }
        auto const bounds = [&](bool fail) {
            return amr::gravity_work::ForceLoop(counts.size()).maximum([&](size_t p, auto &peak) {
                if (fail && p == 3) throw Retry{};
                ++counts[p];
                peak[0] = std::max(peak[0], double(p));
                peak[1] = std::max(peak[1], double(counts.size() - p));
                peak[2] = std::max(peak[2], fail ? 100. : double(p == 3));
            });
        };
        EXPECT_THROW(bounds(true), Retry);
        for (size_t p = 0; p < counts.size(); ++p) {
            EXPECT_EQ(counts[p].load(), int(p != 3));
        }
        EXPECT_EQ(bounds(false), (std::array<double, 4>{66, 67, 1, 0}));
        for (size_t p = 0; p < counts.size(); ++p) {
            EXPECT_EQ(counts[p].load(), 1 + int(p != 3));
        }
        // With two workers 67 independent faces give two-face claims
        // and a short tail. Failing at the start of a claim must not drop
        // its other face or let the dependent wave start before retry.
        std::vector<amr::PatchBox<1>> const layout{
            {0, amr::Region<1>(0, 67)}, {0, amr::Region<1>(67, 134)}};
        std::vector<amr::Interface> faces;
        for (int i = 0; i < 67; ++i) {
            faces.push_back({{0, i}, {1, i}, 0, i % 2 ? -1 : 0});
            counts[i] = 0;
        }
        faces.push_back({{0, 3}, {1, 3}, 0, -1});
        amr::FaceSchedule schedule;
        auto const visit = [&](bool fail) {
            schedule.forFaces(layout, faces, [&](amr::Interface const &face, size_t mixed) {
                size_t const i = &face - faces.data();
                EXPECT_EQ(mixed, (i + 1) / 2);
                if (fail && i == 2) {
                    throw Retry{};
                }
                if (i == counts.size()) {
                    EXPECT_FALSE(fail);
                    EXPECT_EQ(counts[3].load(), 2);
                } else {
                    ++counts[i];
                }
            });
        };
        EXPECT_THROW(visit(true), Retry);
        for (size_t i = 0; i < counts.size(); ++i) {
            EXPECT_EQ(counts[i].load(), int(i != 2));
        }
        visit(false);
        for (size_t i = 0; i < counts.size(); ++i) {
            EXPECT_EQ(counts[i].load(), 1 + int(i != 2));
        }
        globalOptions.amr.parallel = saved;
        return hpx::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

TEST(AmrParallel, FailedKickRestoresAndRethrowsAcrossWorkers) {
    char name[] = "amr_failed_kick_test";
    char mask[] = "--hpx:use-process-mask";
    char *argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=4", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char **) {
        EXPECT_EQ(amr::patchWorkers(), 4u);
        auto const saved = getOptions().amr.parallel;
        globalOptions.amr.parallel = true;
        amr::Hydro mesh(32, 1, amr::LayoutMode::octree, 4);
        mesh.initialize(initSodShockTube<double, 2>);
        EXPECT_GT(mesh.size(), 1u);
        auto const before = mesh.totals();
        amr::Hydro::Kick const kick{[](size_t p, auto &u, double half) {
            u[0][0] += half;
            if (p == 1)
                throw std::runtime_error("Failed half kick");
        }, 1.};
        // Restoration joins fresh HPX tasks and may migrate between workers.
        constexpr double dt = 1.e-5;
        for (int i = 0; i < 50; ++i) {
            try {
                mesh.advance(0., dt, amr::TimeStepping::synchronized, kick);
                ADD_FAILURE() << "The failed kick was accepted";
            } catch (std::runtime_error const &error) {
                EXPECT_STREQ(error.what(), "Failed half kick");
            }
            EXPECT_EQ(mesh.totals(), before);
            EXPECT_EQ(mesh.lastCellUpdates(), 0u);
            EXPECT_EQ(mesh.lastFineSteps(), 0);
        }
        EXPECT_EQ(mesh.advance(0., dt), dt);
        globalOptions.amr.parallel = saved;
        return hpx::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

TEST(AmrDistributed, OneHydroVoteIncludesRatesAndDeviceFallback) {
    using namespace amr::hydro_detail;
    using Retry = amr::Hydro::Grid::InvalidMean;
    auto const gpu = [] { return Vote{2, 3, 1, deviceVote(true, true)}; };
    auto const combine = [&](Vote peer) {
        int calls = 0;
        auto const result = checkedMaximum<Retry>(gpu, [&](Vote local) {
            ++calls;
            for (size_t i = 0; i < local.size(); ++i) {
                local[i] = std::max(local[i], peer[i]);
            }
            return local;
        });
        EXPECT_EQ(calls, 1);
        return result;
    };
    EXPECT_EQ(combine({0, 0, 0, deviceVote(false, false)}), (Vote{2, 3, 1, ready}));
    EXPECT_EQ(combine({4, 1, 5, deviceVote(true, false)}), (Vote{4, 3, 5, cpuOnly}));
}

TEST(AmrDistributed, FatalHydroVoteOverridesRetryAndDeviceFallback) {
    using namespace amr::hydro_detail;
    using Retry = amr::Hydro::Grid::InvalidMean;
    int calls = 0;
    auto const check = [&](auto const &sample, double expected, double remote) {
        return checkedMaximum<Retry>(sample, [&](Vote local) {
            ++calls;
            EXPECT_EQ(local, (Vote{0, 0, 0, expected}));
            local.back() = std::max(local.back(), remote);
            return local;
        });
    };
    auto const failed = []() -> Vote { throw std::domain_error("Local CFL failure"); };
    auto const invalid = []() -> Vote { throw Retry(); };
    auto const decline = [] { return Vote{0, 0, 0, cpuOnly}; };
    EXPECT_THROW(check(failed, fatal, retry), std::domain_error);
    EXPECT_THROW(check(invalid, retry, cpuOnly), Retry);
    EXPECT_THROW(check(decline, cpuOnly, retry), Retry);
    try {
        check(invalid, retry, fatal);
        FAIL() << "Remote fatal failure ignored";
    } catch (std::runtime_error const &error) {
        EXPECT_STREQ(error.what(), "Another AMR locality failed");
    }
    EXPECT_EQ(calls, 4);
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
    // An invalid initial mean must escape the CFL vote before any step
    // attempt. A fresh snapshot after repair must still match the reference.
    auto &density = worker.state(worker.size() - 1)[Mesh::dimensions][0][0];
    double const saved = density;
    density = -1;
    EXPECT_THROW(worker.advance(0, 1), typename Mesh::Grid::InvalidMean);
    EXPECT_EQ(worker.lastCellUpdates(), 0u);
    EXPECT_EQ(worker.lastFineSteps(), 0);
    density = saved;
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
