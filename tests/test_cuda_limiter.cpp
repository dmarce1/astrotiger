#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <valarray>
#include <vector>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "hydro_problems.hpp"
#include "limiter_range.hpp"
#include "options.hpp"
#include "srhd_problems.hpp"

namespace {

using astro_cuda::Mode;
using astro_cuda::ScopedMode;
namespace gpu = astro_cuda::hydro;

auto const smooth = [](auto const &x) {
    return problems::hydroState(1. + .08 * std::sin(7. * x[0] + x[1]), .1 + .02 * x[1],
        .13 * std::cos(5. * x[0]), 1. + .07 * std::sin(x[0] - 3. * x[1]));
};

void compare(auto const &reference, auto const &result) {
    double worst = 0;
    for (std::size_t f = 0; f < reference.size(); ++f)
        for (std::size_t m = 0; m < reference[f].size(); ++m)
            for (std::size_t i = 0; i < reference[f][m].size(); ++i) {
                double const x = reference[f][m][i], y = result[f][m][i];
                ASSERT_TRUE(std::isfinite(x) && std::isfinite(y)) << f << " " << m << " " << i;
                worst = std::max(worst, std::abs(x - y) / std::max({1., std::abs(x), std::abs(y)}));
            }
    EXPECT_LT(worst, 2.e-11);
}

template <int D, bool sr>
void checkClosedStep(std::size_t cells, auto const &step, bool resident = false) {
    ScopedMode const device(Mode::gpu);
    auto const limits = gpu::completedLimits(), derivatives = gpu::completedBatches();
    auto const before = astro_cuda::transfers();
    EXPECT_EQ(step(), .001);
    auto const after = astro_cuda::transfers();
    EXPECT_EQ(gpu::completedLimits() - limits, 4u);
    EXPECT_EQ(gpu::completedBatches() - derivatives, 3u);
    EXPECT_EQ(after.downloads - before.downloads, resident ? 2u : 1u);
    EXPECT_EQ(after.bytesToHost - before.bytesToHost,
        (resident ? sizeof(double) + sizeof(int) : gpu::limitedBytes<D, sr>(cells, !sr)));
}

template <template <typename, int> class Model, bool sr>
void uniform(auto const &initial) {
    char name[] = "cuda_limiter";
    char mask[] = "--hpx:use-process-mask";
    char *argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=2097152"};
    auto const run = [&](int, char **) {
        HyperSubgrid<double, 2, 8, 3, amr::Hydro::RK, Model> grid;
        grid.initialize(initial);
        auto reference = grid;
        ScopedMode const cpu(Mode::cpu);
        EXPECT_EQ(reference.advanceHydro(0., .001), .001);
        checkClosedStep<2, sr>(64, [&] { return grid.advanceHydro(0., .001); });
        compare(reference.state(), grid.state());
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

TEST(CudaLimiter, UniformMomentsAndTransverseShockStayOnDevice) {
    if (!astro_cuda::available()) GTEST_SKIP();
    uniform<EulerStateHLLC, false>(smooth);
    uniform<EulerStateHLLC, false>([](auto const &x) {
        bool const left = x[0] < .5;
        return problems::hydroState(x[1] < .5 ? 1. : .65, left ? .5 : -.5,
            .1, left ? 1. : 2.5);
    });
}

struct ScopedFuShu {
    double saved = globalOptions.hydro.fuShuThreshold;
    explicit ScopedFuShu(double threshold) {
        globalOptions.hydro.fuShuThreshold = threshold;
    }
    ~ScopedFuShu() {
        globalOptions.hydro.fuShuThreshold = saved;
    }
};

TEST(CudaLimiter, KineticHalfSquareKeepsConstantStatesAndSubnormalCorrections) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const device(Mode::gpu);
    ScopedFuShu const sensor(0.);
    limiter_range::check([](auto &grid, auto &fields) {
        std::span grids(&grid, 1);
        gpu::Cache<2, false> cache;
        auto &batch = gpu::uniformBatch<2, EulerStateHLLC<double, 2>>(cache, 8, .001, .125);
        auto const state = [&](auto &) -> auto & { return fields; };
        return batch.limited(grids, state, gpu::Limiter::moments, false, false, false);
    });
}

TEST(CudaLimiter, FuShuSkipsOnlyTheMomentLimiterAndReplaysBorderlineDecisions) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const device(Mode::gpu);
    ScopedFuShu const sensor(.25);
    HyperSubgrid<double, 2, 8, 3, amr::Hydro::RK, EulerStateHLLC> grid;
    grid.initialize(smooth);
    grid.beginStep();
    auto &fields = grid.prepareStage(0);
    for (auto &field : fields)
        for (auto &row : field)
            row = 0.;
    for (int f = 2; f < 5; ++f)
        fields[f][0] = 1.;
    auto const &basis = gpu::basis<2>();
    int const linear = basis.target[0][0];
    int const quadratic = basis.target[0][linear];
    // All means agree. An isolated pure quadratic mode contributes 12 |a2|.
    fields[2][quadratic][0] = 1. / 64;
    fields[2][quadratic][2] = 1. / 32;
    fields[3][quadratic][4] = 1. / 32;
    fields[4][linear][6] = 2.;   // Only the unconditional positivity bound sees this.
    std::span grids(&grid, 1);
    gpu::Cache<2, false> cache;
    auto const apply = [&] {
        auto &batch = gpu::uniformBatch<2, EulerStateHLLC<double, 2>>(cache, 8, .001, .125);
        auto const state = [&](auto &) -> auto & { return fields; };
        return batch.limited(grids, state, gpu::Limiter::moments, false, false, false);
    };
    ASSERT_TRUE(apply());
    EXPECT_EQ(fields[2][quadratic][0], 1. / 64);
    EXPECT_EQ(fields[2][quadratic][2], 0.);
    EXPECT_EQ(fields[3][quadratic][4], 0.);
    EXPECT_EQ(fields[4][linear][6], 1. - 0x1p-26);
    // Reuse the cache with an exact tie. The kernel must leave the host
    // state untouched so the CPU can resolve the strict comparison.
    globalOptions.hydro.fuShuThreshold = 12. / 64;
    ASSERT_FALSE(cache.batch->compatible());
    EXPECT_FALSE(apply());
    EXPECT_EQ(fields[2][quadratic][0], 1. / 64);
    globalOptions.hydro.fuShuThreshold = 0;
    ASSERT_TRUE(apply());
    EXPECT_EQ(fields[2][quadratic][0], 0.);
}

TEST(CudaLimiter, RelativisticStagesStayOnDevice) {
    if (!astro_cuda::available()) GTEST_SKIP();
    uniform<SRHDStateHLL, true>(problems::srhdSod);
    uniform<SRHDStateHLLC, true>(problems::srhdKelvinHelmholtz);
}

TEST(CudaLimiter, PeriodicPatchesShareOneLimiterBatch) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::Hydro mesh(8, 0);
    mesh.reset({{0, {{0, 0}, {4, 8}}}, {0, {{4, 0}, {8, 8}}}});
    mesh.initialize(smooth);
    auto reference = mesh;
    ScopedMode const cpu(Mode::cpu);
    ASSERT_EQ(reference.advance(0., .001, amr::TimeStepping::synchronized), .001);
    checkClosedStep<2, false>(64, [&] {
        return mesh.advance(0., .001, amr::TimeStepping::synchronized);
    }, true);
    for (std::size_t p = 0; p < mesh.size(); ++p)
        compare(reference.state(p), mesh.state(p));
}

TEST(CudaLimiter, MixedSynchronizedStagesUseResidentGhosts) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::Hydro mesh(8, 1);
    // Split a sibling group across two patches.
    mesh.reset({{0, {{0, 0}, {4, 8}}}, {1, {{8, 0}, {16, 7}}}, {1, {{8, 7}, {16, 16}}}});
    mesh.initialize(smooth);
    auto reference = mesh;
    ScopedMode const cpu(Mode::cpu);
    for (int i = 0; i < 2; ++i) {
        ASSERT_EQ(reference.advance(0., .001, amr::TimeStepping::synchronized), .001);
        checkClosedStep<2, false>(mesh.cells(), [&] {
            return mesh.advance(0., .001, amr::TimeStepping::synchronized);
        });
        for (std::size_t p = 0; p < mesh.size(); ++p)
            compare(reference.state(p), mesh.state(p));
    }
}

TEST(CudaLimiter, ThreeDimensionalPatchReturnsAllSixLostMoments) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::Hydro3D mesh(4, 0, amr::LayoutMode::octree, 2, {.1, -.2, .3});
    mesh.initialize([](auto const &x) {
        amr::Hydro3D::State gas;
        double const rho = 1. + .1 * std::sin(3. * x[0] - 2. * x[1] + 5. * x[2]);
        gas.setDensity(rho);
        gas.setMomentum({.1 * x[1], -.2 * x[2], .3 * x[0]});
        gas.setEnergy(1.5 + .05 * std::cos(8. * x[1] + x[2]));
        gas.setTau(gas.entropyTracer(gas.energyResidual(1. / rho)));
        return gas;
    });
    auto reference = mesh;
    ScopedMode const cpu(Mode::cpu);
    ASSERT_EQ(reference.advance(0., .001, amr::TimeStepping::synchronized), .001);
    checkClosedStep<3, false>(64, [&] {
        return mesh.advance(0., .001, amr::TimeStepping::synchronized);
    });
    for (std::size_t p = 0; p < mesh.size(); ++p)
        compare(reference.state(p), mesh.state(p));
}

void checkClosedAder(auto const &step, bool resident = false) {
    ScopedMode const device(Mode::gpu);
    auto const limits = gpu::completedLimits(), predictors = gpu::completedBatches();
    auto const before = astro_cuda::transfers();
    EXPECT_EQ(step(), .001);
    auto const after = astro_cuda::transfers();
    EXPECT_EQ(gpu::completedLimits() - limits, 1u);
    EXPECT_EQ(gpu::completedBatches() - predictors, 1u);
    EXPECT_EQ(after.downloads - before.downloads, 2u);
    // Resident AMR reads only the rate and status. The standalone grid
    // still reads the predictor means, limited endpoint and loss metadata.
    EXPECT_EQ(after.bytesToHost - before.bytesToHost, resident ? sizeof(double) + sizeof(int) :
        (gpu::limitedBytes<2, false>(64, true) + 64 * 2 * sizeof(double)));
}

TEST(CudaLimiter, UniformAndPatchAderSkipIntermediateCorrectorTransfer) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const cpu(Mode::cpu);
    HyperSubgrid<double, 2, 8, 3, Ader, EulerStateHLLC> grid;
    grid.initialize(smooth);
    grid.applyLimiter();
    auto reference = grid;
    ASSERT_EQ(reference.advanceHydro(0., .001), .001);
    checkClosedAder([&] { return grid.advanceHydro(0., .001); });
    compare(reference.state(), grid.state());

    amr::AderHydro mesh(8, 0);
    mesh.reset({{0, {{0, 0}, {4, 8}}}, {0, {{4, 0}, {8, 8}}}});
    mesh.initialize(smooth);
    auto original = mesh;
    ASSERT_EQ(original.advance(0., .001, amr::TimeStepping::synchronized), .001);
    checkClosedAder([&] { return mesh.advance(0., .001, amr::TimeStepping::synchronized); }, true);
    for (std::size_t p = 0; p < mesh.size(); ++p)
        compare(original.state(p), mesh.state(p));
}

TEST(CudaLimiter, RejectedAderEndpointReturnsUnlimitedCorrector) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const device(Mode::gpu);
    HyperSubgrid<double, 2, 8, 3, Ader, EulerStateHLLC> initial;
    initial.initialize(smooth);
    auto fields = initial.state();
    // Pressure is well resolved by E. The zero tracer leaves the predictor
    // finite but fails the strict positivity check at the endpoint.
    for (auto &row : fields[4])
        row = 0.;
    fields[2][5][0] = .02;
    amr::AderHydro::Grid grid(amr::Region<2>(8), .125, &fields);
    std::span grids(&grid, 1);
    gpu::Cache<2, false> cache;
    auto &batch = gpu::uniformBatch<2, EulerStateHLLC<double, 2>>(cache, 8, .001, .125);
    auto reference = grid.state(), actual = reference;
    std::array<std::array<std::valarray<double>, gpu::SpaceTime<2>::modes>, 5> q;
    auto const predict = [&](auto &out, gpu::AderEndpoint endpoint) {
        return batch.predict(grids, [&](auto &) -> auto & { return out; },
            [&](auto &) -> auto & { return q; }, {}, false, endpoint);
    };
    ASSERT_FALSE(predict(reference, gpu::AderEndpoint::host));
    auto const before = gpu::completedLimits();
    ASSERT_FALSE(predict(actual, gpu::AderEndpoint::uniform));
    EXPECT_EQ(gpu::completedLimits(), before);
    compare(reference, actual);
}

template <typename Mesh>
void checkMixed(amr::TimeStepping stepping, std::size_t limitsPerTick) {
    Mesh mesh(8, 1);
    mesh.reset({{0, {{0, 0}, {4, 8}}}, {1, {{8, 0}, {16, 7}}}, {1, {{8, 7}, {16, 16}}}});
    mesh.initialize(smooth);
    auto reference = mesh;
    ScopedMode const cpu(Mode::cpu);
    ASSERT_EQ(reference.advance(0., .001, stepping), .001);
    ScopedMode const device(Mode::gpu);
    auto const limits = gpu::completedLimits();
    ASSERT_EQ(mesh.advance(0., .001, stepping), .001);
    EXPECT_EQ(gpu::completedLimits() - limits, limitsPerTick * mesh.lastFineSteps());
    for (std::size_t p = 0; p < mesh.size(); ++p)
        compare(reference.state(p), mesh.state(p));
}

TEST(CudaLimiter, MixedLevelsUseBothGhostOrientations) {
    if (!astro_cuda::available()) GTEST_SKIP();
    for (auto stepping : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        checkMixed<amr::Hydro>(stepping, 4);
        checkMixed<amr::AderHydro>(stepping, 1);
    }
}

TEST(CudaLimiter, FuShuMatchesUniformAndMixedLevelHostStencils) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedFuShu const sensor(.05);
    uniform<EulerStateHLLC, false>(smooth);
    checkMixed<amr::Hydro>(amr::TimeStepping::synchronized, 4);
    checkMixed<amr::AderHydro>(amr::TimeStepping::subcycle, 1);
}

template <typename Mesh>
void checkLocalTicks() {
    // A small fine corner forces the first RK tick to retain more
    // projection scratch than the finishing modes occupy. Its entropy
    // stencil reaches waiting parent cells across both periodic seams.
    Mesh mesh(8, 1);
    mesh.reset({{0, {{0, 0}, {6, 8}}}, {0, {{6, 0}, {8, 6}}},
        {1, {{12, 12}, {16, 16}}}});
    mesh.initialize(smooth);
    auto reference = mesh;
    constexpr bool rk = Mesh::Grid::RungeKutta::stageCount() != 0;
    constexpr auto subcycle = amr::TimeStepping::subcycle;
    // Split sources still require the per-tick host path. Keep its packet
    // and warm-edit checks independent of the resident ADER path below.
    typename Mesh::Kick kick;
    if constexpr (!rk)
        kick.apply = [](std::size_t, auto &, double) {};
    double time = 0;
    int step = 0;
    for (auto stepping : {subcycle, subcycle, amr::TimeStepping::synchronized, subcycle}) {
        SCOPED_TRACE(step);
        if (step == 1) {
            // A host edit outside the entropy tracer must be observed by
            // the warm mirror, alongside the changed dyadic time step.
            mesh.state(0)[2][0][0] *= 1.001;
            reference.state(0)[2][0][0] *= 1.001;
        }
        double const stop = time + (step == 1 ? .0007 : .001);
        ScopedMode const cpu(Mode::cpu);
        double const dt = reference.advance(time, stop, stepping, kick);
        ScopedMode const device(Mode::gpu);
        auto const before = astro_cuda::transfers();
        auto const limits = gpu::completedLimits(), batches = gpu::completedBatches();
        ASSERT_EQ(mesh.advance(time, stop, stepping, kick), dt);
        auto const after = astro_cuda::transfers();
        auto const ticks = stepping == subcycle ? 2u : 1u;
        EXPECT_EQ(gpu::completedLimits() - limits, ticks * (rk ? 4u : 1u));
        EXPECT_EQ(gpu::completedBatches() - batches, ticks * (rk ? 3u : 1u));
        if (stepping == subcycle) {
            EXPECT_EQ(after.downloads - before.downloads, ticks);
            auto const n = mesh.lastCellUpdates();
            auto const bytes = gpu::limitedBytes<2, false>(n, true) + sizeof(int) +
                n * (rk ? 4 : 2) * sizeof(double);
            EXPECT_GE(after.bytesToHost - before.bytesToHost, bytes);
            EXPECT_LE(after.bytesToHost - before.bytesToHost, bytes + 60 * 2 * sizeof(double));
            if (step == 1) {
                EXPECT_LE(after.uploads - before.uploads, ticks);
                EXPECT_LT(after.bytesToDevice - before.bytesToDevice,
                    (n * sizeof(gpu::Modes<2, false>)));
            }
        }
        for (std::size_t p = 0; p < mesh.size(); ++p)
            compare(reference.state(p), mesh.state(p));
        time += dt;
        ++step;
    }
}

TEST(CudaLimiter, SubcycledRkAndAderReturnOnlyEndpointsAndMeans) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkLocalTicks<amr::Hydro>();
    checkLocalTicks<amr::AderHydro>();
}

TEST(CudaLimiter, ResidentAderPreservesPendingCopyAndWritableFields) {
    if (!astro_cuda::available()) GTEST_SKIP();
    using Mesh = amr::AderHydro;
    Mesh host(8, 1);
    host.reset({{0, {{0, 0}, {4, 8}}}, {1, {{8, 0}, {16, 7}}}, {1, {{8, 7}, {16, 16}}}});
    host.initialize(smooth);
    auto device = host;
    auto const advance = [](Mesh &mesh, Mode mode, double time, double stop) {
        ScopedMode const dispatch(mode);
        ASSERT_EQ(mesh.advance(time, stop, amr::TimeStepping::subcycle), stop - time);
    };
    auto const check = [](Mesh const &expected, Mesh const &actual) {
        for (std::size_t p = 0; p < expected.size(); ++p)
            compare(expected.state(p), actual.state(p));
    };
    advance(host, Mode::cpu, 0., .0005);
    advance(device, Mode::gpu, 0., .0005);
    // Neither copy has requested its endpoint. Advance the original first,
    // then switch the copy to CPU at a different rate.
    auto snapshot = device;
    auto saved = host;
    advance(device, Mode::gpu, .0005, .001);
    advance(host, Mode::cpu, .0005, .001);
    advance(snapshot, Mode::cpu, .0005, .0008);
    advance(saved, Mode::cpu, .0005, .0008);
    check(saved, snapshot);

    // Keep this reference across two advances. A second state() call would
    // mask a failure to publish updates to an already exposed mesh.
    auto &visible = device.state(0);
    compare(host.state(0), visible);
    double time = .001;
    for (double stop : {.0015, .0018}) {
        visible[0][0][0] += .0001;
        host.state(0)[0][0][0] += .0001;
        advance(host, Mode::cpu, time, stop);
        auto const limits = gpu::completedLimits();
        auto const before = astro_cuda::transfers();
        advance(device, Mode::gpu, time, stop);
        auto const after = astro_cuda::transfers();
        EXPECT_EQ(gpu::completedLimits() - limits, 2u);
        EXPECT_GT(after.bytesToDevice, before.bytesToDevice);
        EXPECT_EQ(after.downloads - before.downloads, 3u);
        EXPECT_EQ(after.bytesToHost - before.bytesToHost,
            (sizeof(double) + sizeof(int) + device.cells() * sizeof(gpu::Modes<2, false>)));
        compare(host.state(0), visible);
        time = stop;
    }
    check(host, device);
}

TEST(CudaLimiter, ResidentAderEntropyUsesWaitingCornersAndFineSiblingMaximum) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::AderHydro host(8, 1);
    host.reset({{0, {{0, 0}, {6, 8}}}, {0, {{6, 0}, {8, 6}}},
        {1, {{12, 12}, {16, 16}}}});
    host.initialize(smooth);
    // Leave a visible gap between transported and resynchronized tau.
    for (std::size_t p = 0; p < host.size(); ++p)
        for (auto &mode : host.state(p)[4]) mode *= .4;
    auto const coarse = [&](int x, int y) { return host.region(0).box.flatten({x, y}); };
    auto const fine = [&](int x, int y) { return host.region(2).box.flatten({x, y}); };
    // The fine corner sees the waiting coarse donor only across both
    // periodic seams. The opposite coarse corner must see the hottest
    // fine sibling, which is absent from its immediate face stencil.
    host.state(0)[3][0][coarse(0, 0)] *= 24.;
    host.state(2)[3][0][fine(13, 13)] *= 24.;
    auto device = host;
    ScopedMode const cpu(Mode::cpu);
    constexpr auto local = amr::TimeStepping::subcycle;
    ASSERT_EQ(host.advance(0., 1.e-6, local), 1.e-6);
    EXPECT_LT(host.state(2)[4][0][fine(15, 15)], .9);
    EXPECT_LT(host.state(0)[4][0][coarse(5, 5)], .9);
    EXPECT_GT(host.state(0)[4][0][coarse(3, 3)], 1.);
    ScopedMode const gpuMode(Mode::gpu);
    auto const before = astro_cuda::transfers();
    auto const limits = gpu::completedLimits();
    ASSERT_EQ(device.advance(0., 1.e-6, local), 1.e-6);
    EXPECT_EQ(gpu::completedLimits() - limits, 2u);
    EXPECT_EQ(astro_cuda::transfers().bytesToHost - before.bytesToHost, sizeof(double) + sizeof(int));
    for (std::size_t p = 0; p < host.size(); ++p)
        compare(host.state(p), device.state(p));
}

template <class Mesh>
void checkSubcycleMass() {
    Mesh mesh(8, 1);
    mesh.reset({{0, {{0, 0}, {4, 8}}}, {1, {{8, 0}, {16, 16}}}});
    mesh.initialize(smooth);
    auto reference = mesh;
    auto const mass = [](Mesh &grid) {
        std::vector<std::vector<double>> change(grid.size());
        for (std::size_t p = 0; p < grid.size(); ++p)
            change[p].resize(grid.state(p)[0][0].size());
        grid.visitMassFluxes([&](auto left, auto right, double dl, double dr) {
            change[left.patch][left.index] -= dl;
            change[right.patch][right.index] += dr;
        });
        return change;
    };
    typename Mesh::Kick kick;
    kick.recordMass = true;
    double t = 0.;
    for (double stop : {.001, .0015}) {
        ScopedMode const cpu(Mode::cpu);
        auto const dt = reference.advance(t, stop, amr::TimeStepping::subcycle, kick);
        ScopedMode const device(Mode::gpu);
        auto const limits = gpu::completedLimits();
        ASSERT_EQ(mesh.advance(t, stop, amr::TimeStepping::subcycle, kick), dt);
        EXPECT_GT(gpu::completedLimits(), limits);
        auto const expected = mass(reference);
        auto const observed = mass(mesh);
        double peak = 0.;
        for (std::size_t p = 0; p < mesh.size(); ++p)
            for (std::size_t i = 0; i < expected[p].size(); ++i) {
                peak = std::max(peak, std::abs(expected[p][i]));
                EXPECT_NEAR(observed[p][i], expected[p][i], 1.e-12);
            }
        EXPECT_GT(peak, 1.e-10);
        t += dt;
    }
}

TEST(CudaLimiter, SubcycleMassFluxesIncludeBothFineTicks) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkSubcycleMass<amr::Hydro>();
    checkSubcycleMass<amr::AderHydro>();
}

TEST(CudaLimiter, RelativisticTicksPublishOnlyAtSynchronization) {
    if (!astro_cuda::available()) GTEST_SKIP();
    using Mesh = amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC>;
    Mesh mesh(8, 1);
    mesh.reset({{0, {{0, 0}, {4, 8}}}, {1, {{8, 0}, {16, 7}}}, {1, {{8, 7}, {16, 16}}}});
    mesh.initialize([](auto const &x) {
        return Mesh::State::fromPrimitive(1. + .07 * std::sin(5. * x[0] - x[1]),
            {.18 + .06 * x[1], -.13 + .04 * std::cos(4. * x[0])}, .7 + .09 * x[0]);
    });
    auto reference = mesh;
    double time = 0;
    for (double stop : {.001, .0017}) {
        constexpr auto stepping = amr::TimeStepping::subcycle;
        ScopedMode const cpu(Mode::cpu);
        double const dt = reference.advance(time, stop, stepping);
        ScopedMode const device(Mode::gpu);
        auto const before = astro_cuda::transfers();
        auto const limits = gpu::completedLimits(), batches = gpu::completedBatches();
        ASSERT_EQ(mesh.advance(time, stop, stepping), dt);
        auto const after = astro_cuda::transfers();
        EXPECT_EQ(gpu::completedLimits() - limits, 8u);
        EXPECT_EQ(gpu::completedBatches() - batches, 6u);
        EXPECT_EQ(after.downloads - before.downloads, 1u);
        EXPECT_EQ(after.bytesToHost - before.bytesToHost,
            (gpu::limitedBytes<2, true>(mesh.cells(), false)));
        if (time > 0) EXPECT_EQ(after.uploads - before.uploads, 0u);
        for (std::size_t p = 0; p < mesh.size(); ++p)
            compare(reference.state(p), mesh.state(p));
        time += dt;
    }
}

TEST(CudaLimiter, RelativisticTickFailureSurvivesUntilSynchronization) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const device(Mode::gpu);
    using Mesh = amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC>;
    Mesh::Layout const layout{{0, {{0, 0}, {4, 8}}}, {1, {{8, 0}, {16, 16}}}};
    amr::ExchangePlanD<2> const plan(layout, 8);
    std::vector<Mesh::Grid> grids;
    std::vector<Mesh::Fields> initial;
    for (auto const &[level, box] : layout) {
        auto &grid = grids.emplace_back(box, 1. / (8 << level));
        grid.initialize([](auto const &) {
            return Mesh::State::fromPrimitive(1., {.05, .04}, .7);
        });
        grid.beginStep();
        initial.push_back(grid.prepareStage(0));
    }
    gpu::Batch<2, true> batch(layout, plan.interfaces, 0, 8, {}, true,
        [](int level) { return .001 / (1 << level); }, 0, nullptr, plan.halos, true);
    ASSERT_TRUE(bool(batch));
    int published = 0;
    auto const target = [&](auto &grid) -> auto & {
        ++published;
        return grid.prepareStage(0);
    };
    auto const unused = [](auto const &...) { FAIL() << "SRHD has no tracer exchanges"; };
    auto const tick = [&](int start, int finish) {
        batch.select(start, finish);
        return batch.subcycle<false>(grids, target, finish, false, {}, unused, unused);
    };
    // One interior parent starts just inside the physical cone, but
    // within the device's ambiguity margin. It waits on the second tick.
    auto &u = grids[0].prepareStage(0);
    int const i = 2 * 8 + 4;
    u[0][0][i] = std::sqrt(3.) * (1. - 0x1p-50);
    u[1][0][i] = 0;
    u[2][0][i] = u[3][0][i] = 1;
    auto const before = astro_cuda::transfers();
    auto const limits = gpu::completedLimits(), batches = gpu::completedBatches();
    ASSERT_TRUE(tick(0, 1));
    EXPECT_EQ(astro_cuda::transfers().downloads, before.downloads);
    EXPECT_FALSE(tick(1, 0));
    EXPECT_EQ(published, 0);
    EXPECT_EQ(gpu::completedLimits(), limits);
    EXPECT_EQ(gpu::completedBatches(), batches);
    // Retry from the untouched snapshot with no stale status or registers.
    grids[0].prepareStage(0);
    auto const retry = astro_cuda::transfers();
    ASSERT_TRUE(tick(0, 1));
    ASSERT_TRUE(tick(1, 0));
    EXPECT_EQ(astro_cuda::transfers().bytesToDevice - retry.bytesToDevice,
        (batch.ownedCells() * sizeof(gpu::Modes<2, true>)));
    EXPECT_EQ(published, 2);
    EXPECT_EQ(gpu::completedLimits() - limits, 8u);
    EXPECT_EQ(gpu::completedBatches() - batches, 6u);
    for (std::size_t p = 0; p < grids.size(); ++p)
        compare(initial[p], grids[p].state());
}

TEST(CudaLimiter, RejectionPreservesOriginalStateAndForcesFreshUpload) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const device(Mode::gpu);
    HyperSubgrid<double, 2, 8, 3, amr::Hydro::RK, EulerStateHLLC> grid;
    grid.initialize(smooth);
    grid.beginStep();
    auto &fields = grid.prepareStage(0);
    std::span grids(&grid, 1);
    gpu::Cache<2, false> cache;
    auto &batch = gpu::uniformBatch<2, EulerStateHLLC<double, 2>>(cache, 8, .001, .125);
    auto const tryStep = [&] {
        auto const state = [&](auto &) -> auto & { return fields; };
        return batch.limited(grids, state, gpu::Limiter::moments, false, true, true);
    };
    double const density = fields[2][0][0];
    fields[2][0][0] = -1.;
    auto const saved = fields;
    auto const limits = gpu::completedLimits();
    EXPECT_FALSE(tryStep());
    EXPECT_EQ(gpu::completedLimits(), limits);
    for (std::size_t f = 0; f < fields.size(); ++f)
        for (std::size_t m = 0; m < fields[f].size(); ++m)
            for (std::size_t i = 0; i < fields[f][m].size(); ++i)
                EXPECT_EQ(saved[f][m][i], fields[f][m][i]);
    fields[2][0][0] = density;
    auto const before = astro_cuda::transfers();
    ASSERT_TRUE(tryStep());
    EXPECT_GE(astro_cuda::transfers().bytesToDevice - before.bytesToDevice,
        64 * sizeof(gpu::Modes<2, false>));
}

}    // namespace
