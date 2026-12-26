#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include <gtest/gtest.h>

#include "amr_hydro.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "hydro_problems.hpp"

namespace {

using astro_cuda::Mode;
using astro_cuda::ScopedMode;

auto const smooth = [](auto const &x) {
    return problems::hydroState(1. + .03 * std::sin(6. * (x[0] + x[1])), .1, -.075, 1.);
};

void equalFields(auto const &a, auto const &b) {
    double worst = 0;
    for (std::size_t f = 0; f < a.size(); ++f)
        for (std::size_t m = 0; m < a[f].size(); ++m)
            for (std::size_t i = 0; i < a[f][m].size(); ++i) {
                double const x = a[f][m][i], y = b[f][m][i];
                ASSERT_TRUE(std::isfinite(x) && std::isfinite(y));
                worst = std::max(worst, std::abs(x - y) / std::max(1., std::abs(x)));
            }
    EXPECT_LT(worst, 2.e-11);
}

TEST(CudaResidency, HostCorrectionsKeepTheirExactBits) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const gpu(Mode::gpu);
    using Grid = HyperSubgrid<double, 2, 8, 3, amr::Hydro::RK, EulerStateHLLC>;
    Grid grid;
    grid.initialize(smooth);
    auto &fields = grid.prepareStage(0);
    fields[0][2][0] = 0.;
    std::span grids(&grid, 1);
    astro_cuda::hydro::Cache<2, false> cache;
    auto &batch = astro_cuda::hydro::uniformBatch<2, EulerStateHLLC<double, 2>>(cache, 8, .001, .125);
    auto const state = [&](auto &) -> auto & { return fields; };
    EXPECT_THROW(batch.advanceStage(grids, state, 1), std::logic_error);
    batch.begin(grids);
    auto const cold = astro_cuda::transfers();
    batch.begin(grids);
    EXPECT_EQ(astro_cuda::transfers().uploads, cold.uploads);
    fields[0][2][0] = -0.;
    fields[1][0][5] += .001;
    batch.begin(grids);
    auto const patched = astro_cuda::transfers();
    EXPECT_EQ(patched.uploads - cold.uploads, 1u);
    EXPECT_EQ(patched.bytesToDevice - cold.bytesToDevice,
        2 * (sizeof(astro_cuda::hydro::Change<2>) + sizeof(double)));
    batch.advanceStage(grids, state, 0);
    EXPECT_EQ(astro_cuda::transfers().uploads, patched.uploads);
    EXPECT_EQ(astro_cuda::transfers().downloads - patched.downloads, 1u);
}

template <typename Mesh>
void checkReuse(int evaluations) {
    Mesh cpu(8, 0);
    cpu.initialize(smooth);
    auto gpu = cpu;
    auto const step = [&](double dt) {
        ScopedMode const host(Mode::cpu);
        EXPECT_EQ(cpu.advance(0., dt, amr::TimeStepping::synchronized), dt);
        ScopedMode const device(Mode::gpu);
        auto const before = astro_cuda::hydro::completedBatches();
        EXPECT_EQ(gpu.advance(0., dt, amr::TimeStepping::synchronized), dt);
        EXPECT_EQ(astro_cuda::hydro::completedBatches() - before, std::size_t(evaluations));
        for (std::size_t p = 0; p < cpu.size(); ++p)
            equalFields(cpu.state(p), gpu.state(p));
    };
    auto const start = astro_cuda::transfers();
    step(.001);
    auto const cold = astro_cuda::transfers();
    // A source or a checkpoint may edit the state on the host.
    gpu.state(0)[0][0][3] += .0001;
    cpu.state(0)[0][0][3] += .0001;
    step(.0008);
    auto const warm = astro_cuda::transfers();
    EXPECT_LT(warm.bytesToDevice - cold.bytesToDevice, cold.bytesToDevice - start.bytesToDevice);
    // A solver copy cannot share the device allocation or its host mirror.
    auto copy = gpu;
    {
        ScopedMode const device(Mode::gpu);
        copy.advance(0., .0003, amr::TimeStepping::synchronized);
    }
    EXPECT_GE(astro_cuda::transfers().bytesToDevice - warm.bytesToDevice,
        64 * sizeof(astro_cuda::hydro::Modes<2, false>));
    step(.0005);
    // Same cell count, different neighbors and packing order.
    typename Mesh::Layout const split{{0, {{0, 0}, {8, 4}}}, {0, {{0, 4}, {8, 8}}}};
    cpu.regrid(split);
    gpu.regrid(split);
    step(.0007);
}

TEST(CudaResidency, SynchronizedRkReusesStateAcrossSteps) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkReuse<amr::Hydro>(3);
}

TEST(CudaResidency, SynchronizedAderReusesStateAcrossSteps) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkReuse<amr::AderHydro>(1);
}

}    // namespace
