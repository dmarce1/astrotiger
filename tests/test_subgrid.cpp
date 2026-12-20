// Exercise the production DG step with HPX periodic boundary exchanges.
#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "runge_kutta.hpp"

namespace {

constexpr int kWidth = 4;

template <int dimensions, int order, typename T = double, Degree degree = Degree::total>
using Grid = HyperSubgrid<T, dimensions, kWidth, order, typename RungeKutta<T, order>::type,
    EulerStateHLLC, degree>;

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

template <int dimensions, int order, typename T = double, Degree degree = Degree::total>
void checkUniformStep() {
    using Mesh = Grid<dimensions, order, T, degree>;
    Mesh grid;
    EulerStateHLLC<T, dimensions> state(0.0);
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
                EXPECT_NEAR(
                    value, m ? 0.0 : state[field], (std::is_same_v<T, float> ? 2e-6 : 2e-13))
                    << "field " << field << " mode " << m;
            }
        }
    }
}

template <int order, typename Method>
void checkSmoothExtremum() {
    constexpr int width = 16;
    constexpr double h = 1.0 / width;
    // The first cell straddles the maximum. Its mean exceeds both neighbors,
    // but the two facing linear traces both support the exact nonzero slope.
    HyperSubgrid<double, 1, width, order, Method, EulerStateHLLC> grid;
    for (double const sign : {-1., 1.}) {
        grid.initialize([=](auto const& x) {
            double const r = std::remainder(x[0] - 0.75 * h, 1.);
            EulerStateHLLC<double, 1> state(0.0);
            state.setDensity(1.0 + sign * r * r);
            state.setEnergy(2.0);
            return state;
        });
        auto const& rho = grid.state().getDensity();
        double const mean = rho[0][0];
        ASSERT_LT((mean - rho[0][width - 1]) * (rho[0][1] - mean), 0.);
        grid.applyLimiter();
        EXPECT_EQ(rho[0][0], mean);
        EXPECT_NEAR(rho[1][0], -sign * h * h / 4, 2e-14);
        if constexpr (order >= 3) {
            EXPECT_NEAR(rho[2][0], sign * h * h / 6, 2e-14);
        }
    }
}

void checkMomentHierarchy() {
    // Equal means and positive slopes preclude a nonzero slope under both
    // minmods. A supported quadratic must stop the sweep before that test.
    constexpr int width = 16;
    HyperSubgrid<double, 1, width, 3, Ader, EulerStateHLLC> grid;
    grid.initialize([](auto const& x) {
        int const i = int(width * x[0]);
        double const xi = 2 * (width * x[0] - i) - 1;
        double const slope = i == 1 ? .04 : i == 3 ? .16 : .1;
        double const quadratic = i == 2 || i == 1 ? .01 : 0;
        EulerStateHLLC<double, 1> state(0.0);
        state.setDensity(1 + slope * xi + quadratic * (1.5 * xi * xi - .5));
        state.setEnergy(2.);
        return state;
    });
    auto const& rho = grid.state().getDensity();
    auto const means = rho[0];
    double const untouched = rho[1][2];
    grid.applyLimiter();
    for (int i = 0; i < width; ++i) {
        EXPECT_EQ(rho[0][i], means[i]);
    }
    EXPECT_NEAR(rho[2][2], .01, 2e-14);
    EXPECT_EQ(rho[1][2], untouched);
    // The unsupported quadratic in the same SIMD pack must trigger descent.
    EXPECT_NEAR(rho[2][1], 0., 2e-14);
    EXPECT_NEAR(rho[1][1], 0., 2e-14);
}

void checkTotalDegreeGroups() {
    // The x and y slopes have no support from the means. Both pure quadratics
    // do have support, so only a change in xy can trigger either slope test.
    constexpr int width = 16;
    constexpr int center = 4 * width + 4;
    constexpr int y = 1, x = 2, yy = 3, xy = 4, xx = 5;
    constexpr double h = 1. / 64;
    HyperSubgrid<double, 2, width, 3, Rk3Stage3<double>, EulerStateHLLC> grid;
    auto& u = grid.prepareStage(0);
    auto& rho = u[2];
    u[3][0] = 3.;
    rho[0] = 2.;
    auto const set = [&](int i, double cross, bool horizontal, bool vertical) {
        rho[x][i] = rho[y][i] = 8 * h;
        rho[xx][i] = rho[yy][i] = h;
        rho[xy][i] = cross;
        for (int s : {-1, 1}) {
            rho[x][i + s * width] = rho[y][i + s] = (8 + 4 * s) * h;
            rho[y][i + s * width] = (8 + (horizontal ? 2 * s : 0)) * h;
            rho[x][i + s] = (8 + (vertical ? 2 * s : 0)) * h;
            rho[xy][i + s * width] = (horizontal ? 2 : -2) * h;
            rho[xy][i + s] = (vertical ? 2 : -2) * h;
        }
    };
    // Ordinary differences support xy only along x, faces only along y.
    // Taking maxmod separately on each axis would incorrectly keep xy.
    set(center, 2 * h, true, false);
    set(center + 3, 2 * h, true, true);
    set(center + 6, 2 * h, false, false);
    set(center + 9, 0., false, false);
    // An unchanged quadratic group stops descent even when entirely zero.
    // Give an adjacent cell a tiny supported quadratic and the same slope.
    constexpr int zero = center + 4 * width;
    constexpr int tiny = zero + 1;
    rho[x][zero] = rho[x][tiny] = 8 * h;
    rho[xx][tiny] = 1.e-300;
    rho[x][tiny - width] = 4 * h;
    rho[x][tiny + width] = 12 * h;
    // A second primitive field in the troubled cell has supported curvature.
    u[3][x][center] = 8 * h;
    u[3][xx][center] = h;
    u[3][x][center - width] = 4 * h;
    u[3][x][center + width] = 12 * h;
    grid.applyLimiter();
    for (int i : {center, center + 3, center + 6, center + 9}) {
        EXPECT_EQ(rho[0][i], 2.);
        EXPECT_EQ(rho[xx][i], h);
        EXPECT_EQ(rho[yy][i], h);
        EXPECT_EQ(rho[xy][i], i == center || i == center + 9 ? 0. : 2 * h);
        EXPECT_EQ(rho[x][i], i == center ? 0. : 8 * h);
        EXPECT_EQ(rho[y][i], i == center ? 0. : 8 * h);
    }
    EXPECT_EQ(u[3][x][center], 8 * h);
    EXPECT_EQ(rho[xx][zero], 0.);
    EXPECT_EQ(rho[xx][tiny], 1.e-300);
    EXPECT_EQ(rho[x][zero], 8 * h);
    EXPECT_EQ(rho[x][tiny], 8 * h);
}

void checkThreeAxisMinmod() {
    constexpr int center = kWidth * kWidth + kWidth + 1;
    constexpr int x = 3, xx = 9, xyz = 15, xxx = 19;
    constexpr int lower[] = {5, 7, 8};    // yz, xz, xy
    constexpr int stride[] = {kWidth * kWidth, kWidth, 1};
    constexpr double h = 1. / 64;
    // Each of the six one-sided differences must be able to set the bound.
    // The last case supports xyz on every side.
    for (int side = 0; side <= 6; ++side) {
        Grid<3, 4> grid;
        auto& u = grid.prepareStage(0);
        auto& rho = u[3];
        rho[0] = 2.;
        u[4][0] = 3.;
        // xxx is supported. A reduction of xyz should still cause the
        // unsupported xx and then x to be tested in the next two groups.
        rho[x][center] = 4 * h;
        rho[xx][center] = h;
        rho[xx][center - stride[0]] = -9 * h;
        rho[xx][center + stride[0]] = 11 * h;
        rho[xxx][center] = h;
        rho[xyz][center] = 6 * h;
        for (int j = 0; j < 6; ++j) {
            int const d = j / 2;
            int const s = j % 2 == 0 ? -1 : 1;
            rho[lower[d]][center + s * stride[d]] = s * (side == j ? 2 : 6) * h;
        }
        grid.applyLimiter();
        EXPECT_EQ(rho[xyz][center], side < 6 ? 2 * h : 6 * h) << "side " << side;
        EXPECT_EQ(rho[xxx][center], h);
        EXPECT_EQ(rho[xx][center], side < 6 ? 0. : h);
        EXPECT_EQ(rho[x][center], side < 6 ? 0. : 4 * h);
    }
}

void checkMixedPrimitiveJumps() {
    // Constant means, velocity (1/2, -1/4). Supply the x and y stencils
    // independently in the scaled variables (rho, rho*du, rho*dv, dp/(gamma-1)).
    Grid<2, 2, double, Degree::tensor> grid;
    grid.initialize([](auto const& x) {
        int const i = int(x[0] * kWidth);
        int const j = int(x[1] * kWidth);
        double const a = 2 * (x[0] * kWidth - i) - 1;
        double const b = 2 * (x[1] * kWidth - j) - 1;
        double const xy = 0.01 * a * b;
        double const dx = 0.02 * (i - 1) * b;
        double const dy = 0.02 * (j - 1) * a;
        double const rho = 2 + xy + dx;
        double const vx = xy + dx + dy;
        double const vy = xy + dy;
        double const thermal = 3 + xy + dx + dy;
        EulerStateHLLC<double, 2> state;
        state.setDensity(rho);
        state.setMomentum({0.5 * rho + vx, -0.25 * rho + vy});
        state.setEnergy(thermal + 0.15625 * rho + 0.5 * vx - 0.25 * vy);
        return state;
    });
    grid.applyLimiter();
    auto const& u = grid.state();
    constexpr int cell = kWidth + 1;
    // Only the x velocity and pressure have support on both axes.
    EXPECT_NEAR(u.getDensity()[3][cell], 0., 2e-14);
    EXPECT_NEAR(u[0][3][cell], 0.01, 2e-14);
    EXPECT_NEAR(u[1][3][cell], 0., 2e-14);
    EXPECT_NEAR(u.getEnergy()[3][cell], 0.015, 2e-14);
}

void checkTensorLimiter() {
    Grid<2, 2, double, Degree::tensor> grid;
    grid.initialize([](auto const& x) {
        EulerStateHLLC<double, 2> state(0.0);
        state.setDensity(1 + x[0] * (1 + x[1]));
        state.setEnergy(2.0);
        return state;
    });

    // Public prefix requests return the y mode in slot 1 even though the
    // y limiter uses the x mode (slot 2) to bound the mixed coefficient.
    constexpr double kHalfWidth = 0.5 / kWidth;
    auto const edge = grid.getBoundaryHandle(Face<2>(1, -1))(2).get();
    ASSERT_EQ(edge.getDensity().size(), 4u);
    for (int i = 0; i < kWidth; ++i) {
        EXPECT_NEAR(edge.getDensity()[1][i], (i + 0.5) / kWidth * kHalfWidth, 2e-13);
    }

    grid.applyLimiter();
    auto const cells = grid.createSinglePaddedSubgrid(Face<2>(0, +1));
    for (int i = 0; i < kWidth; ++i) {
        for (int j = 0; j < kWidth; ++j) {
            // Either axis can rule out the whole mixed mode at a periodic jump.
            bool const smooth = i > 0 && i + 1 < kWidth && j > 0 && j + 1 < kWidth;
            EXPECT_NEAR(cells.getDensity()[3][i * kWidth + j],
                smooth ? kHalfWidth * kHalfWidth : 0., 2e-13)
                << "cell " << i << ',' << j;
        }
    }
}

void checkPeriodicPadding() {
    Grid<3, 2> grid;
    grid.initialize([](auto const& x) {
        EulerStateHLLC<double, 3> state(0.0);
        state.setDensity(
            1 + 100 * int(x[0] * kWidth) + 10 * int(x[1] * kWidth) + int(x[2] * kWidth));
        state.setEnergy(2.0);
        return state;
    });
    for (int axis = 0; axis < 3; ++axis) {
        // Check the storage order independently of Box::flatten and the slice descriptors.
        auto const check = [axis](auto const& padded, int low, int high) {
            std::array<int, 3> begin{}, end{kWidth, kWidth, kWidth};
            begin[axis] -= low;
            end[axis] += high;
            auto const& density = padded[3][0];
            ASSERT_EQ(density.size(), (kWidth + low + high) * kWidth * kWidth);
            auto const wrap = [](int i) { return (i + kWidth) % kWidth; };
            size_t cell = 0;
            for (int i = begin[0]; i < end[0]; ++i) {
                for (int j = begin[1]; j < end[1]; ++j) {
                    for (int k = begin[2]; k < end[2]; ++k) {
                        double const expected = 1 + 100 * wrap(i) + 10 * wrap(j) + wrap(k);
                        EXPECT_NEAR(density[cell++], expected, 1e-12);
                    }
                }
            }
        };
        check(grid.createSinglePaddedSubgrid(Face<3>(axis, -1)), 1, 0);
        check(grid.createSinglePaddedSubgrid(Face<3>(axis, +1)), 0, 1);
        check(grid.createDoublePaddedSubgrid(axis), 1, 1);
    }
}

void checkObliqueShock() {
    // An offset shock cuts the cells and can put a Lobatto corner on p = 0.
    // Check reconstructed states, since testing the mean alone misses this.
    constexpr int width = 16;
    HyperSubgrid<double, 2, width, 3, Ader, EulerStateHLLC> grid;
    grid.initialize([](auto const& x) {
        double const phase = x[0] + x[1] - 0.27 / width;
        return initSodShockTube<double, 2>({phase - std::floor(phase), 0.});
    });
    grid.applyLimiter();
    for (int step = 0; step < 3; ++step) {
        if (step) {
            grid.aderStep(0.8 * grid.beginStep());
        }
        for (int i = 0; i < width * width; ++i) {
            std::array<std::array<double, 16>, 4> nodes;
            for (int f = 0; f < 4; ++f) {
                nodes[f] = dgSynthesize<double, 2, 3, kSolverQuadrature>(
                    cell_simd::load<double>(grid.state()[f], i));
            }
            for (int j = 0; j < 16; ++j) {
                EulerStateHLLC<double, 2> const u(
                    {nodes[0][j], nodes[1][j], nodes[2][j], nodes[3][j]});
                ASSERT_TRUE(u.sanityCheck()) << "step " << step << " cell " << i << " node " << j;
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

// Translating a periodic problem moves the same data between full packs, row
// tails and ghost layers. Check all modes after limiting and flux updates.
void checkShiftedStep() {
    constexpr int kSide = 11;
    using Mesh = HyperSubgrid<double, 2, kSide, 3, RungeKutta<double, 3>::type, EulerStateHLLC>;
    auto const step = [](int offset) {
        Mesh grid;
        grid.initialize([offset](auto const& x) {
            int const i = (int(x[0] * kSide) + offset) % kSide;
            int const j = (int(x[1] * kSide) + offset) % kSide;
            EulerStateHLLC<double, 2> state;
            state.setDensity(1.0 + 0.02 * ((3 * i + j) % 7));
            state.setMomentum({0.03 * (j - 4), 0.02 * (i - 3)});
            state.setEnergy(2.0 + 0.01 * ((i + 2 * j) % 5));
            return state;
        });
        grid.applyLimiter();
        auto const dt = grid.beginStep();
        for (int stage = 0; stage < Mesh::RungeKutta::stageCount(); ++stage) {
            grid.subStep(dt, stage);
        }
        grid.endStep();
        return grid.createSinglePaddedSubgrid(Face<2>(0, +1));
    };
    auto const reference = step(0);
    auto const shifted = step(1);
    for (size_t field = 0; field < reference.size(); ++field) {
        for (size_t mode = 0; mode < reference[field].size(); ++mode) {
            for (int i = 0; i < kSide; ++i) {
                for (int j = 0; j < kSide; ++j) {
                    int const source = (i + 1) % kSide * kSide + (j + 1) % kSide;
                    EXPECT_NEAR(
                        shifted[field][mode][i * kSide + j], reference[field][mode][source], 2e-13)
                        << "field " << field << " mode " << mode << " cell " << i << ',' << j;
                }
            }
        }
    }
}

TEST(Subgrid, PeriodicRungeKuttaStepsPreserveUniformFlowAndConserveSodTotals) {
    char name[] = "subgrid_test";
    char* argv[] = {name, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=2", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char**) {
        checkUniformStep<1, 1>();
        checkUniformStep<1, 2>();
        checkUniformStep<2, 3>();
        checkUniformStep<2, 2, float>();
        checkUniformStep<3, 2>();
        checkUniformStep<2, 2, double>();
        checkUniformStep<2, 2, double, Degree::tensor>();
        checkSmoothExtremum<2, Rk2Stage2<double>>();
        checkSmoothExtremum<3, Ader>();
        checkSmoothExtremum<4, Rk10Stage4<double>>();
        checkMomentHierarchy();
        checkTotalDegreeGroups();
        checkThreeAxisMinmod();
        checkMixedPrimitiveJumps();
        checkTensorLimiter();
        checkPeriodicPadding();
        checkObliqueShock();
        checkConservation();
        checkShiftedStep();
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 1, argv, params), 0);
}

}    // namespace
