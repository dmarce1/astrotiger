#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include <gtest/gtest.h>

#include "amr_hydro.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "hydro_problems.hpp"
#include "options.hpp"
#include "srhd_problems.hpp"

namespace {

using astro_cuda::Mode;
using astro_cuda::ScopedMode;

template <int D>
void checkBasis() {
    using B = astro_cuda::hydro::Basis<D>;
    auto const& b = astro_cuda::hydro::basis<D>();
    std::array<double, B::modes> polynomial;
    for (int m = 0; m < B::modes; ++m) {
        polynomial[m] = std::sin(3.7 * m + 1);
    }
    auto const nodes = dgSynthesize<double, D, 3, kSolverQuadrature>(polynomial);
    for (int q = 0; q < B::nodes; ++q) {
        double value = 0;
        for (int m = 0; m < B::modes; ++m) {
            value += polynomial[m] * b.evaluate[m][q];
        }
        EXPECT_NEAR(value, nodes[q], 4e-15);
    }
    for (int d = 0; d < D; ++d) {
        auto const derivative = dgAnalyzeDerivative<double, D, 3, kSolverQuadrature>(d, nodes);
        for (int j = 0; j < B::lower; ++j) {
            double value = 0;
            for (int q = 0; q < B::nodes; ++q) {
                value += b.derivative[d][j][q] * nodes[q];
            }
            EXPECT_NEAR(value, derivative[j], 2e-14);
        }
    }
}

TEST(CudaHydro, HostTablesMatchDgTransforms) {
    checkBasis<2>();
    checkBasis<3>();
}

void compare(auto const& expected, auto const& actual) {
    double worst = 0;
    for (std::size_t f = 0; f < expected.size(); ++f) {
        for (std::size_t m = 0; m < expected[f].size(); ++m) {
            for (std::size_t i = 0; i < expected[f][m].size(); ++i) {
                double const a = expected[f][m][i], b = actual[f][m][i];
                ASSERT_TRUE(std::isfinite(b)) << f << " " << m << " " << i;
                worst = std::max(worst, std::abs(a - b) / std::max(1., std::abs(a)));
            }
        }
    }
    EXPECT_LT(worst, 3e-12);
}

// Compare the derivative before limiting can erase an error in a high mode.
// The middle interface activates the pressure-ratio blend at a compression,
// while the cold region recovers pressure from tau.
TEST(CudaHydro, DerivativeWithColdGasAndShockControl) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const device(Mode::gpu);
    using Mesh = amr::Hydro;
    Mesh::Layout layout{{0, {{0, 0}, {6, 5}}}};
    std::vector<amr::Interface> exterior;
    auto const& box = layout[0].box;
    Mesh::Fields fields;
    for (auto& field : fields) {
        for (auto& row : field) {
            row.resize(box.volume());
        }
    }
    forEach(box, [&](auto const& x) {
        auto const i = box.flatten(x);
        double const v = x[0] < 3 ? 0.5 : -0.6;
        double const p = x[0] < 3 ? 1.0 : 2.0;
        auto const gas = problems::hydroState(1 + 0.01 * x[1], v, 0.12, x[0] == 0 ? 1e-5 : p);
        for (int f = 0; f < gas.fieldCount(); ++f) {
            fields[f][0][i] = gas[f];
            for (int m = 1; m < kModeSize<2, 3>; ++m) {
                fields[f][m][i] = gas[f] * 1.e-5 * std::cos(i + 2 * f + 3 * m);
            }
        }
    });
    std::vector<Mesh::Grid> grids;
    grids.emplace_back(box, 0.125, &fields);
    auto expected = grids[0].state(), actual = expected;
    grids[0].computeTimeDerivative(0.003, expected, false);
    astro_cuda::hydro::Batch<2, false> batch(layout, exterior, 0, 8, {}, true, [](int) { return 0.003; });
    ASSERT_TRUE(bool(batch));
    batch.derivative(grids, [&](auto&) -> auto& { return actual; });
    compare(expected, actual);
}

template <typename Mesh>
double checkStep(Mesh& mesh, amr::TimeStepping stepping, double time = 0) {
    auto reference = mesh;
    auto const initial = mesh.totals();
    auto const advance = [&](auto& grid, Mode mode) {
        ScopedMode const dispatch(mode);
        return grid.advance(time, time + 0.001, stepping);
    };
    auto const before = astro_cuda::hydro::completedBatches();
    double const dt = advance(reference, Mode::cpu);
    EXPECT_EQ(astro_cuda::hydro::completedBatches(), before);
    EXPECT_EQ(advance(mesh, Mode::gpu), dt);
    if (mesh.omega().rotating()) {
        // One predictor or one batch per RK stage, including fine-only ticks.
        constexpr int batches = std::max(1, Mesh::Grid::RungeKutta::stageCount());
        EXPECT_EQ(astro_cuda::hydro::completedBatches(), before + batches * mesh.lastFineSteps());
    }
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        SCOPED_TRACE(p);
        compare(reference.state(p), mesh.state(p));
    }
    auto const final = mesh.totals();
    for (std::size_t f = 0; f < initial.size(); ++f) {
        if (f >= Mesh::dimensions || !mesh.omega().rotating()) {
            EXPECT_NEAR(initial[f], final[f], 3.e-13);
        }
    }
    return dt;
}

TEST(CudaHydro, SubcyclingRetainsBothCoarseFineOrientations) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::Hydro mesh(8, 1);
    mesh.reset({{0, {{0, 0}, {4, 8}}}, {1, {{8, 0}, {16, 6}}}, {1, {{8, 6}, {16, 16}}}});
    mesh.initialize([](auto const& x) {
        return problems::hydroState(1 + 0.08 * std::sin(7 * x[0] + x[1]),
            0.1 + 0.02 * x[1], 0.13 * std::cos(5 * x[0]), 1 + 0.07 * std::sin(x[0] - 3 * x[1]));
    });
    checkStep(mesh, amr::TimeStepping::subcycle);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
}

amr::Hydro3D::State rotatingGas(std::array<double, 3> const& x) {
    amr::Hydro3D::State state;
    double const rho = 1 + 0.1 * std::sin(3 * x[0] - 2 * x[1] + 5 * x[2]);
    state.setDensity(rho);
    state.setMomentum({0.1 * x[1], -0.2 * x[2], 0.3 * x[0]});
    state.setEnergy(1.5 + 0.05 * std::cos(8 * x[1] + x[2]));
    state.setTau(state.entropyTracer(state.energyResidual(1 / rho)));
    return state;
}

TEST(CudaHydro, RotatingCubeAcrossOctreePatches) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::Hydro3D mesh(8, 0, amr::LayoutMode::octree, 4, {0.1, -0.2, 0.3});
    mesh.initialize(rotatingGas);
    checkStep(mesh, amr::TimeStepping::synchronized);
}

template <typename Mesh>
void checkExpandingRotation() {
    for (auto clock : {RotationClock::physical, RotationClock::supercomoving}) {
        SCOPED_TRACE(clock == RotationClock::physical ? "physical" : "supercomoving");
        for (auto stepping : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
            SCOPED_TRACE(stepping == amr::TimeStepping::subcycle ? "subcycled" : "synchronized");
            // In de Sitter expansion a^2 grows by nearly 14% per step. Physical
            // spin samples differ across stages, levels and synchronization times.
            Mesh mesh(4, 1, amr::LayoutMode::patch, 4, {1.25, -0.5, 0.75, clock},
                {.initial = 0.75, .hubbleConstant = 64, .omegaMatter = 0, .omegaLambda = 1});
            mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 4, 8}}},
                {1, {{4, 4, 0}, {8, 8, 8}}}});
            mesh.initialize(rotatingGas);
            double const time = checkStep(mesh, stepping);
            ASSERT_EQ(time, 0.001);
            EXPECT_EQ(checkStep(mesh, stepping, time), 0.001);
            EXPECT_EQ(mesh.lastFineSteps(), stepping == amr::TimeStepping::subcycle ? 2 : 1);
        }
    }
}

TEST(CudaHydro, SspRk3ExpandingRotationOnMixedLevels) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkExpandingRotation<amr::Hydro3D>();
}

TEST(CudaHydro, AderExpandingRotationOnMixedLevels) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkExpandingRotation<amr::AderHydro3D>();
}

TEST(CudaHydro, RelativisticSodBothSolvers) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLL> hll(8, 0);
    amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC> hllc(8, 0);
    hll.initialize(problems::srhdSod);
    hllc.initialize(problems::srhdSod);
    checkStep(hll, amr::TimeStepping::synchronized);
    checkStep(hllc, amr::TimeStepping::synchronized);
}

TEST(CudaHydro, UniformPeriodicTransverseShockAndRelativisticFluxes) {
    if (!astro_cuda::available()) GTEST_SKIP();
    auto const check = []<template <typename, int> class Model>(auto initial) {
        HyperSubgrid<double, 2, 8, 3, amr::Hydro::RK, Model> grid(1.5);
        grid.initialize(initial);
        ScopedMode const cpu(Mode::cpu);
        auto const reference = grid.stageDerivative(0.001, 0);
        ScopedMode const gpu(Mode::gpu);
        compare(reference, grid.stageDerivative(0.001, 0));
    };
    check.operator()<EulerStateHLLC>([](auto const& x) {
        bool const left = x[0] < 0.75;
        return problems::hydroState(x[1] < 0.75 ? 1.0 : 0.65, left ? 0.5 : -0.5,
            0.1, left ? 1.0 : 2.5);
    });
    check.operator()<SRHDStateHLLC>(problems::srhdKelvinHelmholtz);
}

TEST(CudaHydro, AderSubcycledMixedFacesEdgesAndCorners) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::AderHydro mesh(8, 1);
    using Region = amr::Region<2>;
    Region const middle({2, 2}, {6, 6});
    amr::AderHydro::Layout layout{{1, amr::refine(middle)}};
    for (auto const& box : amr::subtract(Region(8), middle)) {
        layout.push_back({0, box});
    }
    mesh.reset(layout);
    mesh.initialize([](auto const& x) {
        return problems::hydroState(1.0 + 0.1 * std::sin(x[0] + 4 * x[1]),
            0.2 * x[0], 0.1 - x[1] * 0.3, 1.3 + 0.1 * std::cos(4 * x[0] - x[1]));
    });
    checkStep(mesh, amr::TimeStepping::subcycle);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
}

TEST(CudaHydro, AderRotatingOctree) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::AderHydro3D mesh(4, 0, amr::LayoutMode::octree, 2, {0.25, 0.5, -0.25});
    mesh.initialize([](auto const& x) {
        amr::AderHydro3D::State state;
        state.setDensity(1.1 + 0.2 * x[0]);
        state.setMomentum({0.1, x[2] * 0.2, -0.05 * x[1]});
        state.setEnergy(1.4 + 0.1 * std::cos(x[0] + 7 * x[2]));
        state.setTau(state.entropyTracer(state.energyResidual(1 / state.getDensity())));
        return state;
    });
    checkStep(mesh, amr::TimeStepping::synchronized);
}

TEST(CudaHydro, AderUniformPredictorAndFaceCorrector) {
    if (!astro_cuda::available()) GTEST_SKIP();
    HyperSubgrid<double, 2, 8, 3, Ader, EulerStateHLLC> cpu;
    cpu.initialize(problems::kelvinHelmholtz);
    cpu.applyLimiter();
    auto gpu = cpu;
    ScopedMode const host(Mode::cpu);
    cpu.aderPredict(0.002);
    ScopedMode const device(Mode::gpu);
    gpu.aderPredict(0.002);
    compare(cpu.state(), gpu.state());
}

}    // namespace
