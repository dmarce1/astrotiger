#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <utility>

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

TEST(CudaResidency, SynchronizedEntropySeparatesHalfWarpsAndHandlesOddTail) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const gpu(Mode::gpu);
    namespace h = astro_cuda::hydro;
    // Three independent periodic cells keep transport uniform. The cold cell
    // keeps its tracer while its partner and the unpaired last cell update.
    h::CellMetrics metrics;
    std::array<h::Cell<2>, 3> cells{};
    for (int i = 0; i < 3; ++i) {
        cells[i].metric = metrics.get(1., 0., 0);
        for (int d = 0; d < 2; ++d) cells[i].low[d] = cells[i].high[d] = i;
    }
    auto device = h::Device<2, false>::create(h::basis<2>(), cells.data(), 3, metrics,
        {2., .001, {}, false, true, 0.});
    auto const &time = h::spaceTime<2>();
    for (bool ader : {false, true}) {
        SCOPED_TRACE(ader);
        for (int cold : {0, 1}) {
            SCOPED_TRACE(cold);
            std::array<h::Modes<2, false>, 3> state{};
            for (int i = 0; i < 3; ++i) {
                auto &u = state[i].value;
                u[0][0] = i == cold ? 4. : 0.;
                u[2][0] = 1.;
                u[3][0] = i == cold ? 8.25 : 1.;
                u[4][0] = .75;
            }
            device->sync(state.data(), nullptr, 0, 0, -1);
            device->refresh(.0001, nullptr);
            ASSERT_TRUE(device->synchronizedStep(ader ? &time : nullptr, .1, time.projectTime[0]));
            device->eulerRead(state.data(), 3);
            for (int i = 0; i < 3; ++i)
                EXPECT_NEAR(state[i].value[4][0], i == cold ? .75 : 1., 2.e-13);
        }
    }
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

template <class Mesh>
void checkMixture(int count, int width = 8) {
    Mesh device(width, 0);
    if constexpr (Mesh::dimensions == 2)
        device.reset({{0, {{0, 0}, {width, width / 2}}}, {0, {{0, width / 2}, {width, width}}}});
    device.initialize([](auto const &x) {
        typename Mesh::State u(0.);
        double const rho = 1 + .01 * std::cos(6. * (x[0] - x[1]));
        u.setDensity(rho);
        u[0] = .25 * rho;
        u.setEnergy(1.5 + .03125 * rho);
        u.setTau(u.entropyTracer(1.5));
        return u;
    });
    device.initializeSpecies(count, [](auto const &x, std::span<double> fractions) {
        double const delta = .2 * std::cos(6. * (x[0] + x[1]));
        double const mean = 1. / fractions.size();
        std::fill(fractions.begin(), fractions.end(), mean);
        fractions.front() += delta * mean;
        fractions.back() -= delta * mean;
    });
    auto host = device;
    auto const check = [](Mesh const &expected, Mesh const &actual) {
        for (size_t p = 0; p < expected.size(); ++p) {
            auto const compare = [](auto a, auto b) {
                ASSERT_EQ(a.size(), b.size());
                for (size_t i = 0; i < a.size(); ++i)
                    ASSERT_NEAR(a[i], b[i], 3.e-11);
            };
            compare(expected.species(p), actual.species(p));
            compare(expected.speciesModes(p), actual.speciesModes(p));
            equalFields(expected.state(p), actual.state(p));
        }
    };
    auto const step = [](Mesh &mesh, Mode mode) {
        ScopedMode const dispatch(mode);
        ASSERT_EQ(mesh.advance(0., .0002), .0002);
    };
    step(device, Mode::gpu);
    auto const warm = astro_cuda::transfers();
    step(device, Mode::gpu);
    step(device, Mode::gpu);
    auto const end = astro_cuda::transfers();
    EXPECT_EQ(end.uploads, warm.uploads);
    EXPECT_LE(end.bytesToHost - warm.bytesToHost, 2 * (sizeof(double) + sizeof(int)));
    EXPECT_GT(end.downloads, warm.downloads);
    for (int i = 0; i < 3; ++i) step(host, Mode::cpu);

    // Copy without touching the host solution. Stepping the original
    // must preserve the accepted snapshot owned by the copy.
    auto snapshot = device;
    step(device, Mode::gpu);
    check(host, snapshot);
    step(host, Mode::cpu);
    check(host, device);
    step(snapshot, Mode::cpu);
    check(host, snapshot);

    // Retained host references and a switch to CPU must see committed
    // fields. Preserve modal closure when changing the two fractions.
    auto &gas = device.state(0);
    auto &mix = device.speciesField(0);
    for (auto *mesh : {&host, &device}) {
        mesh->state(0)[0][0][0] += 1.e-4;
        if (count > 1) {
            auto &partial = mesh->speciesField(0);
            partial.density[0] += .001;
            partial.density[partial.cells] -= .001;
        }
    }
    step(host, Mode::cpu);
    step(device, Mode::gpu);
    equalFields(host.state(0), gas);
    EXPECT_NEAR(host.species(0)[0], mix.density[0], 3.e-11);
    check(host, device);
}

TEST(CudaResidency, GasAndMixtureStayOnDevice) {
    if (!astro_cuda::available()) GTEST_SKIP();
    for (int count : {1, 2, 13, 90}) {
        SCOPED_TRACE(count);
        checkMixture<amr::Hydro>(count);
        checkMixture<amr::AderHydro>(count);
    }
    checkMixture<amr::Hydro3D>(2);
    checkMixture<amr::AderHydro3D>(2);
    // A full group of four followed by one, two or three active warps.
    for (int count : {5, 6, 7}) {
        SCOPED_TRACE(count);
        checkMixture<amr::AderHydro3D>(count, 4);
    }
    // At 64 nodes per 3D ADER face, 96 species fill the 48 KiB
    // cache exactly. One more species must use the streaming path.
    checkMixture<amr::AderHydro3D>(96, 4);
    checkMixture<amr::AderHydro3D>(97, 4);
}

template <class Mesh>
void checkBands() {
    Mesh host(8, 0);
    host.reset({{0, {{0, 0}, {4, 8}}}, {0, {{4, 0}, {8, 8}}}});
    host.initialize([](auto const &) { return problems::hydroState(1., .5, -.25, 1.); });
    host.initializeSpecies(4);
    auto device = host;
    auto const advance = [](Mesh &mesh, Mode mode) {
        ScopedMode const dispatch(mode);
        for (int k = 0; k < 3; ++k)
            ASSERT_EQ(mesh.advance(0., .001), .001);
    };
    advance(host, Mode::cpu);
    advance(device, Mode::gpu);
    // Change the patch seams before inspecting the solution. Remapping
    // must read the last accepted partial densities, including pure cells.
    typename Mesh::Layout const layout{{0, {{0, 0}, {8, 4}}}, {0, {{0, 4}, {8, 8}}}};
    host.regrid(layout);
    device.regrid(layout);
    advance(host, Mode::cpu);
    advance(device, Mode::gpu);
    std::array<double, 4> total{};
    for (size_t p = 0; p < host.size(); ++p) {
        equalFields(host.state(p), device.state(p));
        auto const reference = host.species(p);
        auto const result = device.species(p);
        ASSERT_EQ(result.size(), reference.size());
        auto const cells = result.size() / total.size();
        for (size_t i = 0; i < result.size(); ++i) {
            ASSERT_GE(result[i], 0.);
            ASSERT_NEAR(result[i], reference[i], 3.e-11);
            total[i / cells] += result[i];
        }
    }
    for (double mass : total)
        EXPECT_NEAR(mass, 16., 3.e-11);
}

TEST(CudaResidency, PureBandsSurviveRegridding) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkBands<amr::Hydro>();
    checkBands<amr::AderHydro>();
}

}    // namespace
