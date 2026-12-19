// Exercise the production DG step with HPX periodic boundary exchanges.
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "runge_kutta.hpp"

namespace {

constexpr int kWidth = 4;

template <int dimensions, int order, typename T = double,
    Quadrature rule = Quadrature::gaussLegendre, Degree degree = Degree::total>
using Grid = HyperSubgrid<T, dimensions, kWidth, order, typename RungeKutta<T, order>::type,
    EulerStateHLLC, rule, degree>;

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

template <int dimensions, int order, typename T = double,
    Quadrature rule = Quadrature::gaussLegendre, Degree degree = Degree::total>
void checkUniformStep() {
    using Mesh = Grid<dimensions, order, T, rule, degree>;
    Mesh grid;
    EulerStateHLLC<T, dimensions> state(0.0);
    state.setDensity(1.0);
    state.setMomentum(0, 0.3);
    state.setEnergy(2.0);
    state.setTau(state.entropyTracer(state.energyResidual(T(1))));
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

template <Quadrature rule>
void checkTensorLimiter() {
    Grid<2, 2, double, rule, Degree::tensor> grid;
    grid.initialize([](auto const& x) {
        EulerStateHLLC<double, 2> state(0.0);
        state.setDensity(1 + x[0] * (1 + x[1]));
        state.setTau(1);
        state.setEnergy(2.0);
        return state;
    });

    // Public prefix requests return the y mode in slot 1. The y limiter
    // needs the x mode (slot 2) there instead, including in the ghost layer.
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
            // The mixed coefficient is h^2 for cell half-width h. Each
            // direction crossing the periodic jump drops its half of it.
            int const directions = int(i > 0 && i + 1 < kWidth) + int(j > 0 && j + 1 < kWidth);
            EXPECT_NEAR(cells.getDensity()[3][i * kWidth + j],
                0.5 * directions * kHalfWidth * kHalfWidth, 2e-13)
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

void checkColdAdvection() {
    Grid<1, 1> grid;
    grid.initialize([](auto const& x) {
        // E == K throughout. All characteristics point to the right.
        return EulerStateHLLC<double, 1>({64.0, 1.0, 2048.0, x[0] < 0.5 ? 1.0 : 2.0});
    });
    double const speed = 64 + std::sqrt(10.0 / 9 * std::pow(2.0, 5.0 / 3));
    EXPECT_NEAR(grid.beginStep(), 0.25 / speed, 1e-16);
    grid.subStep(0.125 / 64, 0);
    auto const& result = grid.endStep();
    std::array<double, kWidth> const expected{1.5, 1.0, 1.5, 2.0};
    double energy = 0;
    for (int i = 0; i < kWidth; ++i) {
        EXPECT_NEAR(result.getTau()[0][i], expected[i], 1e-14);
        energy += result.getEnergy()[0][i];
    }
    EXPECT_NEAR(energy, 8192, 2e-12);
}

void checkFastContact() {
    // At this velocity the unit thermal energy rounds out of the total.
    constexpr double speed = 0x1p28;
    Grid<2, 3> grid;
    grid.initialize([](auto const& x) {
        double const rho = x[0] < 0.5 ? 1.0 : 0.5;
        double const energy = 0.5 * rho * speed * speed + 1.0;
        return EulerStateHLLC<double, 2>({rho * speed, 0, rho, energy, 1.0});
    });
    grid.applyLimiter();
    for (int step = 0; step < 4; ++step) {
        double const dt = 0.5 * grid.beginStep();
        ASSERT_GT(dt, 0);
        for (int stage = 0; stage < 3; ++stage) {
            grid.subStep(dt, stage);
        }
        grid.endStep();
    }
    auto const& result = grid.state();
    EXPECT_GT(result.getDensity()[0][2 * kWidth], 0.5);
    for (size_t i = 0; i < kWidth * kWidth; ++i) {
        EXPECT_NEAR(result.getTau()[0][i], 1.0, 2e-13);
        EXPECT_NEAR(result.getEnergy()[0][i] / (0.5 * speed * speed),
            result.getDensity()[0][i], 2e-13);
    }
}

void checkEntropyNeighborhood() {
    Grid<3, 1> grid;
    grid.initialize([](auto const& x) {
        bool const hot = x[0] < 0.25 && x[1] < 0.25 && x[2] < 0.25;
        return EulerStateHLLC<double, 3>({0, 0, 0, 1, hot ? 10.0 : 1.0, 2.0});
    });
    grid.beginStep();
    grid.subStep(0.0, 0);
    EXPECT_EQ(grid.state().getTau()[0][0], 2.0);
    auto const& result = grid.endStep();
    for (int i = 0; i < 64; ++i) {
        // The periodic corner at (3,3,3) must also see the hot origin.
        bool const neighbor = i / 16 != 2 && i / 4 % 4 != 2 && i % 4 != 2;
        double const expected = i == 0 ? std::pow(10.0, 0.6) : neighbor ? 2.0 : 1.0;
        EXPECT_NEAR(result.getTau()[0][i], expected, 2e-15) << i;
        EXPECT_EQ(result.getEnergy()[0][i], i == 0 ? 10.0 : 1.0);
    }
}

void checkEntropyModes() {
    Grid<1, 2> grid;
    grid.initialize([](auto const& x) {
        return EulerStateHLLC<double, 1>({0, 1, 1 + x[0], 3});
    });
    grid.beginStep();
    for (int stage = 0; stage < 2; ++stage) {
        grid.subStep<false>(0.0, stage);
    }
    auto const& result = grid.endStep<false>();
    for (int i = 0; i < kWidth; ++i) {
        auto const tau = dgSynthesize<double, 1, 2>(cell_simd::load<double>(result.getTau(), i));
        for (int q = 0; q < 2; ++q) {
            double const x = (i + 0.5 + 0.5 * getQuadraturePoint<double, 1, 2>(q)[0]) / kWidth;
            EXPECT_NEAR(tau[q], std::pow(1 + x, 0.6), 2e-15);
        }
    }
}

template <Quadrature rule, Degree degree>
void checkBernsteinLimiter() {
    Grid<1, 3, double, rule, degree> grid;
    grid.initialize([](auto const &) { return EulerStateHLLC<double, 1>({0, 1, 1, 1}); });
    grid.beginStep();
    auto &u = grid.prepareStage(0);
    // q = 1 + 0.6 P1 + 1.96 P2 is positive at both sets of nodes and both
    // endpoints, but q(-0.1) < 0. Its Bernstein coefficients are 2.36, -2.92, 3.56.
    // Neighboring differences let characteristic minmod retain both modes.
    auto &tau = u.getTau();
    tau[0][0] = 0.25;
    tau[0][2] = 2;
    tau[1][0] = -6;
    tau[1][1] = 0.6;
    tau[1][2] = 7;
    tau[2][1] = 1.96;
    u[0][0][0] = -0.25;
    u[0][0][2] = 0.25;
    u[0][1][1] = 0.125;
    double const mean = tau[0][1];
    grid.applyLimiter();
    double const margin = std::sqrt(std::numeric_limits<double>::epsilon());
    double const theta = (mean - margin * mean) / 3.92;
    EXPECT_EQ(tau[0][1], mean);
    EXPECT_NEAR(tau[1][1], theta * 0.6, 1e-14);
    EXPECT_NEAR(tau[2][1], theta * 1.96, 1e-14);
    EXPECT_NEAR(u[0][1][1], theta * 0.125, 1e-14);
    EXPECT_NEAR(mean - 2 * tau[2][1], margin * mean, 1e-14);
    for (int cell = 0; cell < kWidth; ++cell) {
        auto const controls = dgLegendre2Bernstein<double, 1, 3, degree>(
            cell_simd::load<double>(tau, cell));
        for (double value : controls) {
            EXPECT_GT(value, 0);
        }
    }
}

void checkMixedBernsteinControl() {
    using Mesh = Grid<2, 3, double, Quadrature::gaussLobatto, Degree::tensor>;
    Mesh grid;
    grid.initialize([](auto const &) { return EulerStateHLLC<double, 2>({0, 0, 1, 1, 1}); });
    grid.beginStep();
    for (int field : {2, 3}) {
        auto &u = grid.prepareStage(0);
        // 1 + P2(x) P2(y) is at least 1/2 but the control net reaches -1.
        constexpr int center = kWidth + 1;
        u[field][8][center] = 1;
        for (int side : {-1, 1}) {
            u[field][5][center + side * kWidth] = 4 * side;
            u[field][7][center + side] = 4 * side;
        }
        double const mean = u[field][0][center];
        grid.applyLimiter();
        EXPECT_EQ(u[field][0][center], mean);
        double const margin = std::sqrt(std::numeric_limits<double>::epsilon()) * mean;
        EXPECT_NEAR(u[field][8][center], (mean - margin) / 2, 1e-14);
        auto const controls = dgLegendre2Bernstein<double, 2, 3, Degree::tensor>(
            cell_simd::load<double>(u[field], center));
        for (double value : controls) {
            EXPECT_GT(value, 0);
        }
    }
}

void checkProjectedTracer() {
    Grid<1, 3> grid;
    grid.initialize([](auto const &) { return EulerStateHLLC<double, 1>({0, 1, 1, 0.01}); });
    grid.beginStep();
    grid.subStep(0.0, 0);
    grid.subStep(0.0, 1);
    // Only the center node refreshes tau. Projecting (0.01, 1, 0.01)
    // gives 1 - 1.65 x^2 with negative endpoints before rescaling.
    auto &k = grid.subStep(0.0, 2);
    k[0][0][0] = -3;
    k[0][0][2] = 3;
    k[0][1][1] = 1.5 * 1.78;
    auto const &u = grid.endStep();
    EXPECT_NEAR(u[0][1][1], 1.78, 1e-13);
    EXPECT_NEAR(u.getEnergy()[0][1], 1, 1e-14);
    EXPECT_NEAR(u.getTau()[0][1], 0.45, 1e-13);
    auto const net = dgLegendre2Bernstein<double, 1, 3>(
        cell_simd::load<double>(u.getTau(), 1));
    for (double value : net) {
        EXPECT_GT(value, 0);
    }
}

struct LargeStep : Rk1Stage1<double> {
    static constexpr double cfl() {
        return 4;
    }
};

void checkMeanRejection() {
    Grid<1, 2> grid;
    grid.initialize([](auto const &) { return EulerStateHLLC<double, 1>({0, 1, 1, 1}); });
    grid.beginStep();
    auto &increment = grid.subStep(0, 0);
    increment[1][0][0] = -2;    // Density increment in 1D.
    EXPECT_THROW(grid.subStep(0, 1), std::runtime_error);

    HyperSubgrid<double, 1, kWidth, 1, LargeStep, EulerStateHLLC> fast;
    fast.initialize([](auto const &x) {
        return EulerStateHLLC<double, 1>({64, 1, 2048, x[0] < 0.5 ? 1.0 : 2.0});
    });
    double const dt = fast.advanceHydro(0, 1);
    // The first attempt advects nearly four cells and makes one tracer mean
    // negative. A single halving succeeds when starting from the saved means.
    EXPECT_NEAR(dt, 0.5 / (64 + std::sqrt(10.0 / 9 * std::pow(2.0, 5.0 / 3))), 1e-16);
    EXPECT_NEAR(fast.state().getTau()[0][2], 2 - 64 * kWidth * dt, 1e-14);
    EXPECT_GT(fast.state().getTau()[0][2], 0);
    fast.initialize([](auto const &) { return EulerStateHLLC<double, 1>({0, 1, 1, 0}); });
    EXPECT_THROW(fast.applyLimiter(), std::runtime_error);
}

void checkConservation() {
    using Mesh = Grid<2, 3>;
    Mesh grid;
    grid.initialize(initSodShockTube<double, 2>);
    grid.applyLimiter();
    auto const totals = [&grid]() {
        auto const cells = grid.createSinglePaddedSubgrid(Face<2>(0, +1));
        // Shock heating resets the tracer. Mass, momentum and energy remain conservative.
        std::array<double, EulerStateHLLC<double, 2>::fieldCount() - 1> sum{};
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
            state.setTau(state.entropyTracer(state.energyResidual(1.0 / state.getDensity())));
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
        checkUniformStep<2, 2, double, Quadrature::gaussLobatto>();
        checkUniformStep<2, 2, double, Quadrature::gaussLobatto, Degree::tensor>();
        checkTensorLimiter<Quadrature::gaussLegendre>();
        checkTensorLimiter<Quadrature::gaussLobatto>();
        checkPeriodicPadding();
        checkColdAdvection();
        checkFastContact();
        checkEntropyNeighborhood();
        checkEntropyModes();
        checkBernsteinLimiter<Quadrature::gaussLegendre, Degree::total>();
        checkBernsteinLimiter<Quadrature::gaussLobatto, Degree::tensor>();
        checkMixedBernsteinControl();
        checkProjectedTracer();
        checkMeanRejection();
        checkConservation();
        checkShiftedStep();
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 1, argv, params), 0);
}

}    // namespace
