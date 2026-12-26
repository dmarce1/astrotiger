#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <valarray>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "hydro_problems.hpp"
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
void checkClosedStep(std::size_t cells, auto const &step) {
    ScopedMode const device(Mode::gpu);
    auto const limits = gpu::completedLimits(), derivatives = gpu::completedBatches();
    auto const before = astro_cuda::transfers();
    EXPECT_EQ(step(), .001);
    auto const after = astro_cuda::transfers();
    EXPECT_EQ(gpu::completedLimits() - limits, 4u);
    EXPECT_EQ(gpu::completedBatches() - derivatives, 3u);
    EXPECT_EQ(after.downloads - before.downloads, 1u);
    EXPECT_EQ(after.bytesToHost - before.bytesToHost, (gpu::limitedBytes<D, sr>(cells, !sr)));
}

template <template <typename, int> class Model, bool sr>
void uniform(auto const &initial) {
    // The CPU reference fills periodic face padding with HPX tasks.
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

TEST(CudaLimiter, CharacteristicAndTransverseShockStayOnDevice) {
    if (!astro_cuda::available()) GTEST_SKIP();
    uniform<EulerStateHLLC, false>(smooth);
    uniform<EulerStateHLLC, false>([](auto const &x) {
        bool const left = x[0] < .5;
        return problems::hydroState(x[1] < .5 ? 1. : .65, left ? .5 : -.5,
            .1, left ? 1. : 2.5);
    });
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
    });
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

void checkClosedAder(auto const &step) {
    ScopedMode const device(Mode::gpu);
    auto const limits = gpu::completedLimits(), predictors = gpu::completedBatches();
    auto const before = astro_cuda::transfers();
    EXPECT_EQ(step(), .001);
    auto const after = astro_cuda::transfers();
    EXPECT_EQ(gpu::completedLimits() - limits, 1u);
    EXPECT_EQ(gpu::completedBatches() - predictors, 1u);
    // Predictor means for drift, then the limited endpoint and loss metadata.
    EXPECT_EQ(after.downloads - before.downloads, 2u);
    EXPECT_EQ(after.bytesToHost - before.bytesToHost,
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
    checkClosedAder([&] { return mesh.advance(0., .001, amr::TimeStepping::synchronized); });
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
        return batch.limited(grids, state, gpu::Limiter::characteristic, false, true, true);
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
