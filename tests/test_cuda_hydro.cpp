#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "amr_hydro.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "hydro_problems.hpp"
#include "options.hpp"
#include "species.hpp"
#include "srhd_problems.hpp"

namespace {

using astro_cuda::Mode;
using astro_cuda::ScopedMode;

TEST(CudaHydro, ExactLatticeCentersAndImportedScale) {
    namespace h = astro_cuda::hydro;
    h::CellMetrics metrics;
    for (int width : {3, 98, 8191, 32768}) {
        double const spacing = 1. / width;
        auto const *row = metrics.get(spacing, .123 / spacing, 0);
        ASSERT_EQ(metrics.get(spacing, .123 / spacing, 0), row);
        auto const *remote = metrics.get(spacing, 0., 0, true);
        ASSERT_NE(remote, row);
        EXPECT_EQ(remote->scale, 0.);
        h::Cell<3> cell{};
        cell.metric = row;
        for (int x = 0; x < width; ++x) {
            cell.lattice.set(0, x);
            ASSERT_EQ(std::bit_cast<std::uint64_t>(cell.center(0)),
                std::bit_cast<std::uint64_t>((x + .5) * spacing - .5));
        }
        cell.metric = remote;
        cell.lattice.absent = true;
        EXPECT_EQ(std::bit_cast<std::uint64_t>(cell.center(0)), 0u);
        EXPECT_THROW(cell.lattice.set(0, -1), std::out_of_range);
        EXPECT_THROW(cell.lattice.set(0, 65536), std::out_of_range);
    }
}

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

TEST(CudaHydro, AderPlanarBasisHasUnitConstantAndGradedTimeModes) {
    namespace h = astro_cuda::hydro;
    auto const &b = h::basis<2>();
    auto const &a = h::spaceTime<2>();
    for (double v : b.evaluate[0]) EXPECT_EQ(v, 1.);
    for (double v : a.time[0]) EXPECT_EQ(v, 1.);
    // The planar predictor takes its first samples directly from the
    // spatial polynomial, then visits these ten modes in the same order.
    constexpr int spatial[] = {0, 1, 2, 0, 3, 4, 5, 1, 2, 0};
    constexpr int power[] = {0, 0, 0, 1, 0, 0, 0, 1, 1, 2};
    for (int m = 0; m < h::SpaceTime<2>::modes; ++m) {
        EXPECT_EQ(a.map[m].spatial, spatial[m]);
        EXPECT_EQ(a.map[m].power, power[m]);
    }
}

TEST(CudaHydro, PlanarCflIncludesOnlyActiveHalfWarps) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const gpu(Mode::gpu);
    namespace h = astro_cuda::hydro;
    h::CellMetrics metrics;
    std::array<h::Cell<2>, 3> cells{};
    std::array<h::Modes<2, false>, 3> state{};
    for (int i = 0; i < 3; ++i) {
        cells[i].metric = metrics.get(.5, 0., 0);
        auto &u = state[i].value;
        u[0][0] = i;
        u[2][0] = u[4][0] = 1.;
        u[3][0] = .5 * (1 + i * i);
    }
    auto device = h::Device<2, false>::create(h::basis<2>(), cells.data(), 3, metrics,
        {2., .001, {}, false, true});
    // Unit sound speed and increasing x velocity. The fastest cell is
    // alternately in the second half of a pair and in a lone first half.
    device->sync(state.data(), nullptr, 0, 0, -1);
    EXPECT_EQ(device->eulerRate(1, 0), 4.);
    EXPECT_EQ(device->eulerRate(2, 0), 6.);
    EXPECT_EQ(device->eulerRate(3, 0), 8.);
    state[2].value[4][0] = std::numeric_limits<double>::infinity();
    device->sync(state.data(), nullptr, 0, 0, -1);
    EXPECT_EQ(device->eulerRate(2, 0), 6.);
    EXPECT_THROW(device->eulerRate(3, 0), std::domain_error);
}

TEST(CudaHydro, ResidentEulerCflRejectsInvalidMeans) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const gpu(Mode::gpu);
    namespace h = astro_cuda::hydro;
    std::array<h::Cell<3>, 2> cells{};
    h::CellMetrics metrics;
    cells[0].metric = metrics.get(.5, 0., 0);
    cells[1].metric = metrics.get(.25, 0., 0);
    cells[1].rotationSlot = 1;
    // Unit sound speed in both cells, with unit x velocity on the fine level.
    std::array<h::Modes<3, false>, 2> state{};
    for (auto& u : state) {
        u.value[3][0] = u.value[5][0] = 1;
        u.value[4][0] = 0.5;
    }
    state[1].value[0][0] = state[1].value[4][0] = 1;
    auto device = h::Device<3, false>::create(h::basis<3>(), cells.data(), 2, metrics, {2., .001, {}, false, true});
    auto const upload = [&] { device->sync(state.data(), nullptr, 0, 0, -1); };
    double const inf = std::numeric_limits<double>::infinity();
    for (int f : {3, 4, 5}) {
        SCOPED_TRACE(f);
        auto& mean = state[1].value[f][0];
        double const saved = mean;
        for (double x : {inf, -inf, std::numeric_limits<double>::quiet_NaN(), 0., -1.}) {
            SCOPED_TRACE(x);
            mean = x;
            upload();
            for (int coarsest : {-1, 0}) {
                SCOPED_TRACE(coarsest);
                EXPECT_EQ(device->eulerRate(1, coarsest), 6.);
                EXPECT_THROW(device->eulerRate(2, coarsest), std::domain_error);
            }
        }
        mean = saved;
        upload();
        EXPECT_EQ(device->eulerRate(2, -1), 16.);
        EXPECT_EQ(device->eulerRate(2, 0), 8.);
    }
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
double checkStep(Mesh& mesh, amr::TimeStepping stepping, std::size_t subfaces = 0,
    double time = 0, typename Mesh::Kick const &kick = {}) {
    auto reference = mesh;
    auto const initial = mesh.totals();
    auto const advance = [&](auto& grid, Mode mode) {
        ScopedMode const dispatch(mode);
        return grid.advance(time, time + 0.001, stepping, kick);
    };
    auto const before = astro_cuda::hydro::completedBatches();
    auto const mortars = astro_cuda::hydro::completedMortars();
    double const dt = advance(reference, Mode::cpu);
    EXPECT_EQ(astro_cuda::hydro::completedBatches(), before);
    EXPECT_EQ(astro_cuda::hydro::completedMortars(), mortars);
    EXPECT_EQ(advance(mesh, Mode::gpu), dt);
    // Count each active fine subface once per stage, excluding the provisional solve.
    constexpr int batches = std::max(1, Mesh::Grid::RungeKutta::stageCount());
    EXPECT_EQ(astro_cuda::hydro::completedMortars(), mortars + batches * subfaces);
    if (mesh.omega().rotating()) {
        // One predictor or one batch per RK stage, including fine-only ticks.
        EXPECT_EQ(astro_cuda::hydro::completedBatches(), before + batches * mesh.lastFineSteps());
    }
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        SCOPED_TRACE(p);
        compare(reference.state(p), mesh.state(p));
        if (mesh.speciesCount() > 1) {
            auto const partials = [](auto expected, auto actual) {
                ASSERT_EQ(actual.size(), expected.size());
                for (std::size_t i = 0; i < expected.size(); ++i)
                    ASSERT_NEAR(actual[i], expected[i], 3.e-12) << "partial coefficient " << i;
            };
            partials(reference.species(p), mesh.species(p));
            partials(reference.speciesModes(p), mesh.speciesModes(p));
        }
    }
    auto const final = mesh.totals();
    for (std::size_t f = 0; f < initial.size(); ++f) {
        if (f >= Mesh::dimensions || !mesh.omega().rotating()) {
            EXPECT_NEAR(initial[f], final[f], 3.e-13);
        }
    }
    return dt;
}

auto planarGas(std::array<double, 2> const& x) {
    return problems::hydroState(1 + 0.08 * std::sin(7 * x[0] + x[1]),
        0.1 + 0.02 * x[1], 0.13 * std::cos(5 * x[0]), 1 + 0.07 * std::sin(x[0] - 3 * x[1]));
}

TEST(CudaHydro, ResidentAderOddPrefixWithPeriodicCornerMortars) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::AderHydro mesh(4, 1);
    // Refine just the top right cell. The first tick has an unpaired
    // nineteenth cell, the fine-only tick has four, and both see mortars.
    mesh.reset({{0, {{0, 0}, {3, 4}}}, {0, {{3, 0}, {4, 3}}}, {1, {{6, 6}, {8, 8}}}});
    mesh.initialize(planarGas);
    ASSERT_EQ(mesh.cells(), 19u);
    checkStep(mesh, amr::TimeStepping::subcycle, 4 * 2 * 2);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
}

TEST(CudaHydro, SubcyclingRetainsBothCoarseFineOrientations) {
    if (!astro_cuda::available()) GTEST_SKIP();
    amr::Hydro mesh(8, 1);
    mesh.reset({{0, {{0, 0}, {4, 8}}}, {1, {{8, 0}, {16, 6}}}, {1, {{8, 6}, {16, 16}}}});
    mesh.initialize(planarGas);
    checkStep(mesh, amr::TimeStepping::subcycle, 2 * 16 * 2);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
}

template <typename Mesh>
void checkMortarShock() {
    typename Mesh::Layout const layout{{0, {{0, 0}, {4, 8}}},
        {1, {{8, 0}, {16, 8}}}, {1, {{8, 8}, {16, 16}}}};
    for (int axis : {0, 1}) {
        // Rotate the compression and pressure-balanced density jump.
        // The x mortars must both trigger and receive transverse control.
        auto const initial = [axis](auto const &x) {
            bool const high = x[axis] >= .5;
            double const v = high ? -.25 : .25;
            return problems::hydroState(x[1 - axis] < .5 ? 1. : .7,
                axis == 0 ? v : 0., axis == 1 ? v : 0., high ? 1.6 : 1.);
        };
        for (auto mode : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
            int const ticks = mode == amr::TimeStepping::subcycle ? 2 : 1;
            SCOPED_TRACE(testing::Message() << "axis " << axis << ", ticks " << ticks);
            Mesh mesh(8, 1);
            mesh.reset(layout);
            mesh.initialize(initial);
            checkStep(mesh, mode, 2 * 16 * ticks);
            // A single-owner partition exercises host flag upload as well
            // as the resident detector above, without requiring a launcher.
            Mesh partition(8, 1, layout, std::vector<std::size_t>(layout.size(), 0));
            partition.initialize(initial);
            checkStep(partition, mode, 2 * 16 * ticks);
        }
    }
}

TEST(CudaHydro, TransverseShockAcrossMortarsAndPatchSeams) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkMortarShock<amr::Hydro>();
    checkMortarShock<amr::AderHydro>();
}

TEST(CudaHydro, InadmissibleMortarPredictionRequestsHierarchyRetry) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const device(Mode::gpu);
    using Mesh = amr::Hydro;
    Mesh::Layout const layout{{0, {{0, 0}, {2, 4}}}, {1, {{4, 0}, {8, 8}}}};
    amr::ExchangePlanD<2> const plan(layout, 4);
    std::vector<Mesh::Grid> grids;
    std::vector<Mesh::Fields> residual;
    for (auto const &[level, box] : layout) {
        auto &grid = grids.emplace_back(box, 1.0 / (4 << level));
        grid.initialize([](auto const &) { return problems::hydroState(1, 0, 0, 1); });
        residual.push_back(grid.state());
    }
    astro_cuda::hydro::Batch<2, false> batch(layout, plan.interfaces, 0, 4, {}, true,
        [](int level) { return 0.001 / (1 << level); }, 0, nullptr, {}, true);
    ASSERT_TRUE(bool(batch));
    batch.select(0, 1);
    // Isolate the interpolation failure from the ordinary volume solve.
    // Only the saved coarse donor is invalid. Stage zero uses current data.
    grids[0].beginStep();
    auto &state = grids[0].prepareStage(0);
    state[Mesh::dimensions][0][0] = -1;
    batch.saveBoundary(grids);
    state[Mesh::dimensions][0][0] = 1;
    auto const output = [&](auto &grid) -> auto & { return residual[&grid - grids.data()]; };
    batch.derivative(grids, output, true, {}, 0);
    EXPECT_THROW(batch.derivative(grids, output, true, {}, 1), Mesh::Grid::InvalidMean);
    batch.saveBoundary(grids);
    batch.derivative(grids, output, true, {}, 0);
    EXPECT_NO_THROW(batch.derivative(grids, output, true, {}, 1));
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
            int const fineSteps = stepping == amr::TimeStepping::subcycle ? 2 : 1;
            std::size_t const subfaces = 2 * 8 * 8 * fineSteps;
            double const time = checkStep(mesh, stepping, subfaces);
            ASSERT_EQ(time, 0.001);
            EXPECT_EQ(checkStep(mesh, stepping, subfaces, time), 0.001);
            EXPECT_EQ(mesh.lastFineSteps(), fineSteps);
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

template <typename Mesh>
auto nestedLayout() {
    constexpr int D = Mesh::dimensions;
    using Region = amr::Region<D>;
    // The outer interfaces cross every periodic seam. The middle level
    // serves as both fine and coarse neighbor during the same drift.
    Region const corner(3);
    auto const middle = amr::refine(corner);
    auto const core = middle.shrink(2);
    typename Mesh::Layout layout{{2, amr::refine(core)}};
    for (auto const& box : amr::subtract(Region(4), corner)) {
        layout.push_back({0, box});
    }
    for (auto const& box : amr::subtract(middle, core)) {
        layout.push_back({1, box});
    }
    return layout;
}

template <typename Mesh>
void checkNestedMortars(int species = 0) {
    constexpr int D = Mesh::dimensions;
    SCOPED_TRACE(D);
    auto const layout = nestedLayout<Mesh>();
    Options::Grid grid;
    if constexpr (D == 3) {
        // A contracting box has different angular rates on the two fine
        // half-steps and on the provisional coarse trace.
        grid.omega = {-0.75, 1.25, 0.5, RotationClock::physical};
        grid.scale = {.initial = 1.125, .hubbleConstant = 48, .omegaMatter = 0,
            .omegaLambda = 1, .contracting = true};
    }
    for (auto stepping : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        SCOPED_TRACE(stepping == amr::TimeStepping::subcycle ? "subcycled" : "synchronized");
        Mesh mesh(4, 2, amr::LayoutMode::patch, 4, grid.omega, grid.scale);
        mesh.reset(layout);
        if constexpr (Mesh::isSrhd) {
            mesh.initialize([](auto const& x) {
                double const a = 2 * std::numbers::pi * x[0], b = 2 * std::numbers::pi * x[1];
                return Mesh::State::fromPrimitive(1 + 0.1 * std::sin(a + b),
                    {0.32 + 0.07 * std::cos(b), -0.21 + 0.05 * std::sin(a)},
                    0.6 + 0.12 * std::cos(a - b));
            });
        } else if constexpr (D == 2) {
            mesh.initialize(planarGas);
        } else {
            mesh.initialize(rotatingGas);
        }
        if (species)
            mesh.initializeSpecies(species);
        // The two boundaries have 6 and 4 fine cells per tangential axis.
        bool const local = stepping == amr::TimeStepping::subcycle;
        std::size_t const outer = 2 * D * (D == 2 ? 6 : 36);
        std::size_t const inner = 2 * D * (D == 2 ? 4 : 16);
        auto const subfaces = local ? 2 * outer + 4 * inner : outer + inner;
        // Repeat to expose stale predictor or reflux data in a reused batch.
        double time = 0;
        for (int step = 0; step < 2; ++step) {
            SCOPED_TRACE(step);
            double const dt = checkStep(mesh, stepping, subfaces, time);
            ASSERT_GT(dt, 0);
            time += dt;
            EXPECT_EQ(mesh.lastFineSteps(), local ? 4 : 1);
        }
    }
}

TEST(CudaHydro, SspRk3ThreeLevelMortars) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkNestedMortars<amr::Hydro>();
    checkNestedMortars<amr::Hydro3D>();
}

TEST(CudaHydro, AderThreeLevelMortars) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkNestedMortars<amr::AderHydro>();
    checkNestedMortars<amr::AderHydro3D>();
}

template <typename Mesh>
void checkResidentAder(auto const &initial, int constituents = 0) {
    constexpr int D = Mesh::dimensions;
    SCOPED_TRACE(D);
    // No rotation here. Every tick contributes to the same drift budget.
    Mesh reference(4, 2);
    reference.reset(nestedLayout<Mesh>());
    reference.initialize(initial);
    if (constituents) reference.initializeSpecies(constituents);
    auto const conserved = reference.totals();
    auto device = reference;
    // The outer mortar is visited twice, the inner one four times.
    constexpr std::size_t faces = 2 * D * (2 * (D == 2 ? 6 : 36) + 4 * (D == 2 ? 4 : 16));
    constexpr auto local = amr::TimeStepping::subcycle;
    double time = 0;
    for (double stop : {.00025, .000625}) {
        SCOPED_TRACE(stop);
        ScopedMode const cpu(Mode::cpu);
        ASSERT_EQ(reference.advance(time, stop, local), stop - time);
        ScopedMode const gpu(Mode::gpu);
        auto const before = astro_cuda::transfers();
        auto const predictors = astro_cuda::hydro::completedBatches();
        auto const limits = astro_cuda::hydro::completedLimits();
        auto const mortars = astro_cuda::hydro::completedMortars();
        ASSERT_EQ(device.advance(time, stop, local), stop - time);
        auto const after = astro_cuda::transfers();
        EXPECT_EQ(device.lastFineSteps(), 4);
        EXPECT_EQ(device.lastCellUpdates(), reference.lastCellUpdates());
        EXPECT_EQ(astro_cuda::hydro::completedBatches() - predictors, 4u);
        EXPECT_EQ(astro_cuda::hydro::completedLimits() - limits, 4u);
        EXPECT_EQ(astro_cuda::hydro::completedMortars() - mortars, faces);
        if (time > 0) {
            EXPECT_EQ(after.uploads, before.uploads);
            EXPECT_EQ(after.bytesToDevice, before.bytesToDevice);
            EXPECT_EQ(after.downloads - before.downloads, 2u);
            EXPECT_EQ(after.bytesToHost - before.bytesToHost, sizeof(double) + sizeof(int));
        }
        time = stop;
    }
    // One read publishes the entire accepted hierarchy, including the
    // coarse suffix that was inactive at the start of the last tick.
    auto const before = astro_cuda::transfers();
    auto const &result = device;
    for (std::size_t p = 0; p < result.size(); ++p) {
        SCOPED_TRACE(p);
        compare(reference.state(p), result.state(p));
        if (constituents) {
            auto const &expected = std::as_const(reference);
            auto const compareDensity = [](auto a, auto b) {
                ASSERT_EQ(a.size(), b.size());
                for (std::size_t j = 0; j < a.size(); ++j)
                    EXPECT_NEAR(a[j], b[j], 3.e-12);
            };
            compareDensity(expected.species(p), result.species(p));
            compareDensity(expected.speciesModes(p), result.speciesModes(p));
        }
    }
    auto const totals = result.totals();
    for (std::size_t f = 0; f < totals.size(); ++f)
        EXPECT_NEAR(conserved[f], totals[f], 3.e-13);
    auto const after = astro_cuda::transfers();
    EXPECT_EQ(after.downloads - before.downloads, 1u);
    EXPECT_EQ(after.bytesToHost - before.bytesToHost,
        (result.cells() * sizeof(astro_cuda::hydro::Modes<D, false>)));
}

TEST(CudaHydro, ResidentAderPublishesThreeLevelsOnDemand) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkResidentAder<amr::AderHydro>(planarGas);
    checkResidentAder<amr::AderHydro>(planarGas, 1);
    checkResidentAder<amr::AderHydro3D>(rotatingGas);
}

TEST(CudaHydro, ResidentAderRejectionRestoresTheEntireHierarchy) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const gpu(Mode::gpu);
    using Mesh = amr::AderHydro;
    namespace h = astro_cuda::hydro;
    Mesh::Layout const layout{{0, {{0, 0}, {2, 4}}}, {1, {{4, 0}, {8, 8}}}};
    amr::ExchangePlanD<2> const plan(layout, 4);
    std::vector<Mesh::Grid> grids;
    std::vector<Mesh::Fields> observed;
    for (auto const &[level, box] : layout) {
        auto &grid = grids.emplace_back(box, 1. / (4 << level));
        grid.initialize(planarGas);
        observed.push_back(grid.state());
    }
    h::Batch<2, false> batch(layout, plan.interfaces, 0, 4, {}, true,
        [](int) { return 0.; }, 0, nullptr, plan.halos, true, true);
    ASSERT_TRUE(bool(batch));
    batch.select(0, 0);
    batch.pack(grids, true);
    ASSERT_GT(batch.cycleRate(layout, plan.halos), 0.);
    auto const predictors = h::completedBatches(), faces = h::completedMortars();
    auto const limits = h::completedLimits();
    // Overshoot the CFL bound to invalidate a provisional endpoint.
    ASSERT_FALSE(batch.advanceCycle(100., 1));
    EXPECT_EQ(h::completedBatches(), predictors);
    EXPECT_EQ(h::completedMortars(), faces);
    EXPECT_EQ(h::completedLimits(), limits);
    species::Field empty;
    batch.readEndpoint(grids, [&](auto &g) -> auto & { return observed[&g - grids.data()]; },
        [&](auto &) -> auto & { return empty; });
    for (std::size_t p = 0; p < grids.size(); ++p)
        for (std::size_t f = 0; f < observed[p].size(); ++f)
            for (std::size_t m = 0; m < observed[p][f].size(); ++m)
                EXPECT_EQ(std::abs(observed[p][f][m] - grids[p].state()[f][m]).max(), 0.);
    ASSERT_TRUE(batch.advanceCycle(.0001, 1));
    EXPECT_EQ(h::completedBatches() - predictors, 2u);
    EXPECT_EQ(h::completedLimits() - limits, 2u);
}

TEST(CudaHydro, RelativisticThreeLevelMortars) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkNestedMortars<amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLL>>();
    checkNestedMortars<amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC>>();
}

// The same intermediate patch supplies and consumes fine fluxes. Include
// mixtures larger than a warp and repeat with the cached batch.
TEST(CudaSpecies, NestedMortarsAndRotation) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkNestedMortars<amr::Hydro>(90);
    checkNestedMortars<amr::AderHydro>(13);
    checkNestedMortars<amr::Hydro3D>(3);
    checkNestedMortars<amr::AderHydro3D>(3);
}

TEST(CudaSpecies, RelativisticNestedMortars) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkNestedMortars<amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLL>>(2);
    checkNestedMortars<amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC>>(13);
}

// Even a single rank goes through both exchange boundaries. Check this
// open-stencil path against the CPU without requiring a distributed launcher.
template <typename Mesh>
void checkPartition() {
    typename Mesh::Layout const layout{{0, {{0, 0}, {2, 4}}}, {1, {{4, 0}, {8, 8}}}};
    Mesh mesh(4, 1, layout, std::vector<std::size_t>(layout.size(), 0));
    mesh.initialize(planarGas);
    double time = 0;
    for (auto mode : {amr::TimeStepping::synchronized, amr::TimeStepping::synchronized,
             amr::TimeStepping::subcycle, amr::TimeStepping::synchronized}) {
        int const ticks = mode == amr::TimeStepping::subcycle ? 2 : 1;
        int const stages = Mesh::Grid::RungeKutta::stageCount();
        auto const before = astro_cuda::hydro::completedLimits();
        double const dt = checkStep(mesh, mode, 16 * ticks, time);
        ASSERT_GT(dt, 0);
        EXPECT_EQ(astro_cuda::hydro::completedLimits(), before + (stages + 1) * ticks);
        time += dt;
    }
}

TEST(CudaHydro, PartitionedMixedRkAndAder) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkPartition<amr::Hydro>();
    checkPartition<amr::AderHydro>();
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

// A coarse interval starts above the parallel packing threshold and the
// fine-only tick falls below it. A host edit between intervals must be
// detected even if it leaves the entropy tracer unchanged.
TEST(CudaHydro, AderSubcycleRechecksEditsAcrossPackingThreshold) {
    if (!astro_cuda::available()) GTEST_SKIP();
    constexpr int n = 44;
    amr::AderHydro mesh(n, 1);
    mesh.reset({{0, {{0, 0}, {n / 2, n}}}, {1, {{n, 0}, {2 * n, n}}},
        {1, {{n, n}, {2 * n, 2 * n}}}});
    mesh.initialize(planarGas);
    static_assert(2 * n * n < 4096 && 5 * n * n / 2 >= 4096);
    // Force the split-source path so both packet encoders still run.
    amr::AderHydro::Kick const split{[](std::size_t, auto &, double) {}};
    auto const advance = [&](double time) {
        auto const before = astro_cuda::hydro::completedLimits();
        auto const dt = checkStep(mesh, amr::TimeStepping::subcycle, 8 * n, time, split);
        EXPECT_EQ(mesh.lastFineSteps(), 2);
        EXPECT_EQ(astro_cuda::hydro::completedLimits() - before, 2u);
        return dt;
    };
    double time = advance(0.);
    mesh.state(0)[0][0][3] += 1.e-5;
    mesh.state(1)[1][0][0] -= 1.e-5;
    mesh.state(2)[0][1][5] = -0.;
    time += advance(time);
    // A wider patch of edits exceeds the spare limiter storage. The
    // fine-only tick can then reuse the packet in the serial packer.
    for (std::size_t p = 0; p < mesh.size(); ++p)
        for (int d = 0; d < 2; ++d)
            for (auto &mode : mesh.state(p)[d])
                for (double &x : mode) x += 1.e-7;
    advance(time);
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
    checkStep(mesh, amr::TimeStepping::subcycle, 4 * 8 * 2);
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
