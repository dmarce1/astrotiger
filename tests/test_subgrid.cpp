// Exercise the production DG step with HPX periodic boundary exchanges.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <ratio>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "gravity.hpp"
#include "hllc_adc.hpp"
#include "hyper_subgrid.hpp"
#include "mhd_state.hpp"
#include "radiation_state.hpp"
#include "runge_kutta.hpp"

namespace {

constexpr int kWidth = 4;

template <int dimensions, int order, typename T = double, Degree degree = Degree::total>
using Grid = HyperSubgrid<T, dimensions, kWidth, order, typename RungeKutta<T, order>::type,
    EulerStateHLLC, degree>;

TEST(Subgrid, FourthOrderStepDampsRepeatedContactMode) {
    // Each cell has the same advected contact at v=1, p=.006. These
    // Legendre amplitudes approximate the rapidly decaying DG eigenmode.
    Grid<1, 4> grid;
    grid.initialize([](auto const& x) {
        using Gas = EulerStateHLLC<double, 1>;
        double const t = 2 * (kWidth * x[0] - std::floor(kWidth * x[0])) - 1;
        double const p2 = (3 * t * t - 1) / 2, p3 = (5 * t * t - 3) * t / 2;
        double const rho = 1 + 1.e-5 * (t - .522 * p2 + 2.714 * p3);
        return Gas({rho, rho, .009 + .5 * rho, Gas::entropyTracer(.009)});
    });
    auto const norm2 = [&] {
        auto const& rho = grid.state().getDensity();
        return sqr(rho[1][0]) / 3 + sqr(rho[2][0]) / 5 + sqr(rho[3][0]) / 7;
    };
    double const before = norm2();
    ASSERT_GT(before, 0.);
    EXPECT_GT(grid.advanceHydro<false>(0., 1.), 0.);
    EXPECT_LT(norm2(), before);
    EXPECT_NEAR(grid.state().getDensity()[0][0], 1., 1.e-14);
}

TEST(Subgrid, UnlimitedAderUsesTheMeasuredCflFactorsBeforeClipping) {
    auto const check = []<int order>(double factor) {
        HyperSubgrid<double, 1, kWidth, order, Ader, EulerStateHLLC> grid;
        grid.initialize([](auto const&) { return EulerStateHLLC<double, 1>({1, 1, 2, 1}); });
        double const reference = grid.beginStep();
        EXPECT_DOUBLE_EQ(grid.template advanceHydro<false>(0., 1.), factor * reference);
        double const remaining = reference / 2;
        EXPECT_EQ(grid.template advanceHydro<false>(0., remaining), remaining);
    };
    check.template operator()<3>(.8);
    check.template operator()<4>(.65);
}

TEST(Subgrid, GravityUsesContiguousDensityMeans) {
    Grid<3, 2> grid;
    grid.initialize([](auto const& x) {
        EulerStateHLLC<double, 3> gas(1.0);
        gas.setDensity(1 + x[1]);
        return gas;
    });
    auto const& rho = grid.state().getDensity()[0];
    gravity::Solver solver(kWidth, 1, {.boundary = gravity::Boundary::periodic, .order = 4});
    solver.solve({std::begin(rho), rho.size()});
    auto const g = solver.acceleration(0, 1, 2);
    EXPECT_NEAR(g[0], 0, 1e-11);
    EXPECT_GT(g[1], 0);
    EXPECT_NEAR(g[2], 0, 1e-11);
}

TEST(Subgrid, BoundaryPrefixMustFitTheModeArray) {
    Grid<2, 2> grid;
    auto const boundary = grid.getBoundaryHandle(Face<2>(0, +1));
    EXPECT_THROW(boundary(-1), std::out_of_range);
    EXPECT_THROW(boundary(4), std::out_of_range);
}

TEST(Subgrid, ShiftedCtFieldUsesTheFluidOrigin) {
    HyperSubgrid<double, 2, 2, 1, Rk1Stage1<double>, MHDState> grid;
    auto const sheet = [](auto const& x) {
        double const bx = x[1] - std::floor(x[1]) < .5 ? 1. : -1.;
        return MHDState<double, 2>::fromPrimitive(1., {}, 1., {bx, 0., 0.});
    };
    for (int const shift : {1, 0, -1}) {
        grid.initialize(sheet, {0, shift});
        auto const& bx = grid.state().getMagnetic(0)[0];
        EXPECT_NEAR(bx[0], shift == 0 ? 1. : -1., 1.e-14);
        EXPECT_NEAR(bx[1], -bx[0], 1.e-14);
    }
}

TEST(Subgrid, CtCheckpointRejectsContradictoryMagneticModes) {
    HyperSubgrid<double, 2, 2, 1, Rk1Stage1<double>, MHDState> grid;
    grid.initialize([](auto const&) {
        return MHDState<double, 2>::fromPrimitive(1., {}, 1., {1., 0., .5});
    });
    auto staged = grid.state();
    MHDState<double, 2>::Transport<2, 1, Degree::total, 1> ct(true);
    auto saved = ct.scratch();
    std::fill_n(saved.begin(), 4, 1.);
    staged[5][0][1] += .001;
    EXPECT_THROW(ct.loadCheckpoint(staged, [] {}), std::runtime_error);
    EXPECT_EQ(ct.data()[0], 0.);
    staged = grid.state();
    EXPECT_NO_THROW(ct.loadCheckpoint(staged, [] {}));
    EXPECT_EQ(ct.data()[0], 1.);
    EXPECT_EQ(staged[7][0][1], .5);
}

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

// Stationary normal shock adapted from Simon & Mandal (2018), section 5.
// An even number of rows supports the undiluted odd-even mode.
template <typename ShockControl, typename Method = Rk1Stage1<double>>
void checkHllcShock() {
    constexpr int width = 12;
    using Gas = EulerStateHLLC<double, 2>;
    constexpr double gamma = Gas::kGamma;
    for (double const mach : {7.0, 20.0}) {
        double const p0 = 1 / (gamma * mach * mach);
        double const downstreamSpeed = (gamma - 1 + 2 / (mach * mach)) / (gamma + 1);
        for (int axis : {0, 1}) {
            SCOPED_TRACE(testing::Message() << "Mach " << mach << ", axis " << axis);
            HyperSubgrid<double, 2, width, 1, Method, EulerStateHLLC,
                Degree::total, void, ShockControl> grid;
            grid.initialize([&](auto const& x) {
                int const i = int(width * x[axis]);
                int const j = int(width * x[1 - axis]);
                double const v = i < width / 2 ? 1.0 : downstreamSpeed;
                double const internal = (p0 + (1 - v)) * Gas::kInverseGammaMinusOne;
                double const perturbation = i == width / 2 ? (j % 2 ? 1e-7 : -1e-7) : 0;
                double const rho = 1 / v + perturbation;
                Gas u;
                u.setDensity(rho);
                u.setMomentum(axis, rho * v);
                u.setEnergy(internal + 0.5 * rho * v * v);
                u.setTau(Gas::entropyTracer(internal));
                return u;
            });
            auto const index = [axis](int i, int j) {
                return axis == 0 ? i * width + j : j * width + i;
            };
            // Hold the two end columns fixed. RK returns increments,
            // while ADER returns the updated states themselves.
            std::array<Gas, 2> boundary;
            if constexpr (std::is_same_v<Method, Ader>) {
                for (int side : {0, 1})
                    for (int f = 0; f < Gas::fieldCount(); ++f)
                        boundary[side][f] = grid.state()[f][0][index(side * (width - 1), 0)];
            }
            for (int step = 0; step < 1200; ++step) {
                grid.beginStep();
                if constexpr (std::is_same_v<Method, Ader>) {
                    auto &state = grid.template aderStep<false>(0.2 / width);
                    for (int side : {0, 1})
                        for (int f = 0; f < Gas::fieldCount(); ++f)
                            for (int j = 0; j < width; ++j)
                                state[f][0][index(side * (width - 1), j)] = boundary[side][f];
                } else {
                    auto& delta = grid.subStep(0.2 / width, 0);
                    for (auto& field : delta) {
                        for (int j = 0; j < width; ++j) {
                            field[0][index(0, j)] = field[0][index(width - 1, j)] = 0;
                        }
                    }
                    grid.endStep();
                }
            }
            auto const& rho = grid.state().getDensity()[0];
            EXPECT_LT(rho[index(2, 0)], 1.1);
            EXPECT_GT(rho[index(width - 3, 0)], 3.0);
            for (int i = 1; i < width - 1; ++i) {
                for (int j = 1; j < width; ++j) {
                    ASSERT_NEAR(rho[index(i, j)], rho[index(i, 0)], 1e-9);
                }
            }
        }
    }
}

TEST(Subgrid, HllcDampsPerturbationsAlongStrongShocks) {
    checkHllcShock<TransverseShocks<2>>();
}

TEST(Subgrid, AderHllcDampsPerturbationsAlongStrongShocks) {
    checkHllcShock<TransverseShocks<2>, Ader>();
}

TEST(Subgrid, HllcAdcWideDampsPerturbationsAlongStrongShocks) {
    checkHllcShock<HllcAdc<double, std::ratio<1, 4>, true>>();
}

template <int dimensions, int order, typename T = double, Degree degree = Degree::total>
void checkUniformStep() {
    using Mesh = Grid<dimensions, order, T, degree>;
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

// Reference the same moment policy as AMR on a single periodic grid.
template <int dimensions, int order, int width = kWidth,
    typename Integrator = typename RungeKutta<double, order>::type>
using MomentGrid = HyperSubgrid<double, dimensions, width, order, Integrator, EulerStateHLLC,
    Degree::total, void, TransverseShocks<dimensions>, PeriodicDomain, true>;

template <int order, typename Method>
void checkSmoothExtremum() {
    constexpr int width = 16;
    constexpr double h = 1.0 / width;
    // The first cell straddles the maximum. Its mean exceeds both neighbors,
    // but the two facing linear traces both support the exact nonzero slope.
    MomentGrid<1, order, width, Method> grid;
    for (double const sign : {-1., 1.}) {
        grid.initialize([=](auto const& x) {
            double const r = std::remainder(x[0] - 0.75 * h, 1.);
            EulerStateHLLC<double, 1> state(0.0);
            state.setDensity(1.0 + sign * r * r);
            state.setEnergy(2.0);
            state.setTau(state.entropyTracer(2.0));
            return state;
        });
        auto const& rho = grid.state().getDensity();
        double const mean = rho[0][0];
        ASSERT_LT((mean - rho[0][width - 1]) * (rho[0][1] - mean), 0.);
        grid.template applyLimiter<false>();    // Test the local face relaxation.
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
    MomentGrid<1, 3, width, Ader> grid;
    grid.initialize([](auto const& x) {
        int const i = int(width * x[0]);
        double const xi = 2 * (width * x[0] - i) - 1;
        double const slope = i == 1 ? .04 : i == 3 ? .16 : .1;
        double const quadratic = i == 2 || i == 1 ? .01 : 0;
        EulerStateHLLC<double, 1> state(0.0);
        state.setDensity(1 + slope * xi + quadratic * (1.5 * xi * xi - .5));
        state.setEnergy(2.);
        state.setTau(state.entropyTracer(2.));
        return state;
    });
    auto const& rho = grid.state().getDensity();
    auto const means = rho[0];
    double const untouched = rho[1][2];
    grid.applyLimiter<false>();    // Inspect the raw minmod, before moment projection.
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
    MomentGrid<2, 3, width, Rk3Stage3<double>> grid;
    auto& u = grid.prepareStage(0);
    auto& rho = u[2];
    u[3][0] = 3.;
    u.getTau()[0] = EulerStateHLLC<double, 2>::entropyTracer(3.);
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
    grid.applyLimiter<false>();    // Test the hierarchy in isolation.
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
        MomentGrid<3, 4> grid;
        auto& u = grid.prepareStage(0);
        auto& rho = u[3];
        rho[0] = 2.;
        u[4][0] = 3.;
        u.getTau()[0] = EulerStateHLLC<double, 3>::entropyTracer(3.);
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
        grid.applyLimiter<false>();    // Test each directional bound before projection.
        EXPECT_EQ(rho[xyz][center], side < 6 ? 2 * h : 6 * h) << "side " << side;
        EXPECT_EQ(rho[xxx][center], h);
        EXPECT_EQ(rho[xx][center], side < 6 ? 0. : h);
        EXPECT_EQ(rho[x][center], side < 6 ? 0. : 4 * h);
    }
}

TEST(Subgrid, PrimitiveJumpsKeepEnergyIndependentWhenTauSuppliesPressure) {
    using State = EulerStateHLLC<double, 2>;
    State const mean({8., -4., 2., 20., 3.});
    ASSERT_TRUE(mean.useTau(mean.energyResidual(0.5)));
    State::PrimitiveJumps const frame(mean);
    State const du({4.5, -1.75, 1., 11.75, -0.5});
    auto const jump = frame.decompose(du);
    EXPECT_EQ(jump[0], 0.5);
    EXPECT_EQ(jump[1], 0.25);
    EXPECT_EQ(jump.getDensity(), 1.);
    EXPECT_EQ(jump.getEnergy(), 0.25);
    EXPECT_EQ(jump.getTau(), -0.5);
    auto const recovered = frame.recompose(jump);
    for (int f = 0; f < State::fieldCount(); ++f) {
        EXPECT_EQ(recovered[f], du[f]);
    }
}

void checkMixedPrimitiveJumps() {
    // Constant means, velocity (1/2, -1/4). Supply the x and y stencils
    // independently for density, scaled velocity, thermal energy and tau.
    MomentGrid<2, 3> grid;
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
        state.setTau(2 + 2 * xy + dx);
        return state;
    });
    grid.applyLimiter();
    auto const& u = grid.state();
    constexpr int cell = kWidth + 1;
    // Only the x velocity and thermal energy have support on both axes.
    constexpr int xy = 4;
    EXPECT_NEAR(u.getDensity()[xy][cell], 0., 2e-14);
    EXPECT_NEAR(u[0][xy][cell], 0.01, 2e-14);
    EXPECT_NEAR(u[1][xy][cell], 0., 2e-14);
    EXPECT_NEAR(u.getEnergy()[xy][cell], 0.015, 2e-14);
    EXPECT_NEAR(u.getTau()[xy][cell], 0., 2e-14);
}

void checkMixedModeAtPeriodicJump() {
    MomentGrid<2, 3> grid;
    grid.initialize([](auto const& x) {
        EulerStateHLLC<double, 2> state(0.0);
        state.setDensity(1 + x[0] * (1 + x[1]));
        state.setEnergy(2.0);
        state.setTau(state.entropyTracer(2.0));
        return state;
    });

    // Public prefix requests return the y mode in slot 1 even though the
    // y limiter uses the x mode (slot 2) to bound the mixed coefficient.
    constexpr double kHalfWidth = 0.5 / kWidth;
    auto const edge = grid.getBoundaryHandle(Face<2>(1, -1))(2).get();
    ASSERT_EQ(edge.getDensity().size(), 6u);
    for (int i = 0; i < kWidth; ++i) {
        EXPECT_NEAR(edge.getDensity()[1][i], (i + 0.5) / kWidth * kHalfWidth, 2e-13);
    }

    grid.applyLimiter();
    auto const cells = grid.createSinglePaddedSubgrid(Face<2>(0, +1));
    for (int i = 0; i < kWidth; ++i) {
        for (int j = 0; j < kWidth; ++j) {
            // Either axis can rule out the whole mixed mode at a periodic jump.
            bool const smooth = i > 0 && i + 1 < kWidth && j > 0 && j + 1 < kWidth;
            EXPECT_NEAR(cells.getDensity()[4][i * kWidth + j],
                smooth ? kHalfWidth * kHalfWidth : 0., 2e-13)
                << "cell " << i << ',' << j;
        }
    }
}

void checkObliqueShock() {
    // An offset shock cuts the cells and stresses the positivity limiter.
    // Check reconstructed states, since testing the mean alone misses this.
    constexpr int width = 16;
    MomentGrid<2, 3, width, Ader> grid;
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
            using State = EulerStateHLLC<double, 2>;
            constexpr int count = kNodeSize<2, 3, kSolverQuadrature>;
            std::array<std::array<double, count>, State::fieldCount()> nodes;
            for (int f = 0; f < State::fieldCount(); ++f) {
                nodes[f] = dgSynthesize<double, 2, 3, kSolverQuadrature>(
                    cell_simd::load<double>(grid.state()[f], i));
            }
            for (int j = 0; j < count; ++j) {
                State u;
                for (int f = 0; f < State::fieldCount(); ++f) {
                    u[f] = nodes[f][j];
                }
                ASSERT_TRUE(u.sanityCheck()) << "step " << step << " cell " << i << " node " << j;
                ASSERT_GT(u.getPressure(), 0.);
            }
        }
    }
}

void checkDensityFallback() {
    MomentGrid<1, 3> grid;
    grid.initialize([](auto const &) { return EulerStateHLLC<double, 1>({0.25, 1, 2, 1}); });
    grid.beginStep();
    auto& u = grid.prepareStage(0);
    auto& density = u[1];
    auto& energy = u[2];
    for (int f = 0; f < 4; ++f) {
        u[f][2] = 0.0;
    }
    // Zero quadratic modes stop the hierarchy. The unsupported density
    // slope crosses zero with nonzero momentum and must fall back locally.
    density[1][1] = 1.5;
    energy[1][1] = 0.25;
    density[1][2] = 0.125;
    grid.applyLimiter<false>();    // The deliberately invalid slope has no physical target.
    EXPECT_EQ(u[0][0][1], 0.25);
    EXPECT_EQ(u.getDensity()[0][1], 1.0);
    EXPECT_EQ(u.getEnergy()[0][1], 2.0);
    EXPECT_EQ(u.getTau()[0][1], 1.0);
    EXPECT_EQ(u.getDensity()[1][1], 0.0);
    EXPECT_EQ(u.getEnergy()[1][1], 0.0);
    EXPECT_EQ(u.getDensity()[1][2], 0.125);
}

void checkTensorLimiter() {
    Grid<2, 2, double, Degree::tensor> grid;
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
            // Either direction crossing the periodic jump vetoes the mixed mode.
            bool const smooth = i > 0 && i + 1 < kWidth && j > 0 && j + 1 < kWidth;
            EXPECT_NEAR(cells.getDensity()[3][i * kWidth + j],
                smooth ? kHalfWidth * kHalfWidth : 0., 2e-13)
                << "cell " << i << ',' << j;
        }
    }
}

void checkPeriodicPadding() {
    Grid<3, 2> original;
    original.initialize([](auto const& x) {
        EulerStateHLLC<double, 3> state(0.0);
        state.setDensity(
            1 + 100 * int(x[0] * kWidth) + 10 * int(x[1] * kWidth) + int(x[2] * kWidth));
        state.setEnergy(2.0);
        return state;
    });
    // A copied or moved grid must exchange its own faces.
    auto copy = original;
    auto grid = std::move(copy);
    original.initialize([](auto const&) { return EulerStateHLLC<double, 3>(7.0); });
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
        // Project the nonlinear tracer with the three Lobatto weights.
        double const left = std::pow(1 + double(i) / kWidth, 0.6);
        double const center = std::pow(1 + (i + 0.5) / kWidth, 0.6);
        double const right = std::pow(1 + double(i + 1) / kWidth, 0.6);
        EXPECT_NEAR(result.getTau()[0][i], (left + 4 * center + right) / 6, 2e-15);
        EXPECT_NEAR(result.getTau()[1][i], (right - left) / 2, 2e-15);
    }
}

template <Degree degree>
void checkBernsteinLimiter() {
    Grid<1, 3, double, degree> grid;
    grid.initialize([](auto const &) { return EulerStateHLLC<double, 1>({0, 1, 1, 1}); });
    grid.beginStep();
    auto &u = grid.prepareStage(0);
    // q = 1 + 0.6 P1 + 1.96 P2 is positive at both sets of nodes and both
    // endpoints, but q(-0.1) < 0. Its Bernstein coefficients are 2.36, -2.92, 3.56.
    // Neighboring slopes support the quadratic, stopping descent to the slope.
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
    using Mesh = Grid<2, 3, double, Degree::tensor>;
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
        // An unresolved density drops to its mean. Energy alone can be rescaled.
        double const expected = field == 2 ? 0. : (mean - margin) / 2;
        EXPECT_NEAR(u[field][8][center], expected, 1e-14);
        auto const controls = dgLegendre2Bernstein<double, 2, 3, Degree::tensor>(
            cell_simd::load<double>(u[field], center));
        for (double value : controls) {
            EXPECT_GT(value, 0);
        }
    }
}

TEST(Subgrid, UnlimitedStepPreservesPositiveProjectedTracer) {
    Grid<1, 2> grid;
    grid.initialize([](auto const& x) {
        // Only the right node in the first cell exceeds the tracer update
        // threshold. The left node needs the tracer to recover pressure.
        double const energy = 1.0005 + 0.16 * std::min(1., kWidth * x[0]);
        return EulerStateHLLC<double, 1>({2, 2, energy, 0.01});
    });
    grid.beginStep();
    grid.subStep<false>(0., 0);
    grid.subStep<false>(0., 1);
    auto const& u = grid.endStep<false>();
    auto const& tau = u.getTau();
    EXPECT_NEAR(tau[0][0], (5 * .01 + std::pow(.1605, .6)) / 6, 1e-14);
    EXPECT_GT(tau[0][0], std::abs(tau[1][0]));
    EXPECT_NEAR(u.getEnergy()[1][0], .08, 1e-14);
}

void checkProjectedTracer() {
    Grid<1, 3> grid;
    grid.initialize([](auto const &) { return EulerStateHLLC<double, 1>({0, 1, 1, 0.01}); });
    grid.beginStep();
    grid.subStep(0.0, 0);
    grid.subStep(0.0, 1);
    // Only the Lobatto node at -1/sqrt(5) refreshes tau. Its normalized
    // weight is 5/12 and its projected contribution at the right face is negative.
    auto &k = grid.subStep(0.0, 2);
    double const slope = 1.25 * std::sqrt(5.0);
    k[0][0][0] = 1.5 * (1.25 - 4);
    k[0][0][1] = 1.5 * 1.25;
    k[0][0][2] = 1.5 * (1.25 + 4);
    k[0][1][1] = 1.5 * slope;
    auto const &u = grid.endStep();
    EXPECT_NEAR(u[0][1][1], slope, 1e-13);
    EXPECT_NEAR(u.getEnergy()[0][1], 1, 1e-14);
    EXPECT_NEAR(u.getTau()[0][1], 0.01 + 0.99 * 5 / 12, 1e-13);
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

void checkTinyPrimitiveSlope() {
    // Velocity and thermal slopes must not leak into a subnormal density slope.
    Grid<1, 2> grid;
    grid.initialize([](auto const& x) {
        double const dx = int(kWidth * x[0]) - 1;
        return EulerStateHLLC<double, 1>({.1 * dx, 1 + .1 * dx, .9 + .15 * dx, 1});
    });
    grid.beginStep();
    auto& state = grid.prepareStage(0);
    state[0][1][1] = .1;
    state[1][1][1] = std::numeric_limits<double>::denorm_min();
    state[2][1][1] = .15;
    grid.applyLimiter<false>();
    EXPECT_EQ(state[1][1][1], std::numeric_limits<double>::denorm_min());
    EXPECT_NEAR(state[0][1][1], .1, 2e-15);
    EXPECT_NEAR(state[2][1][1], .15, 2e-15);
}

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

TEST(Subgrid, RadiationPreservesMeansAndLimitsJointBernsteinControls) {
    using Grid = HyperSubgrid<double, 2, 9, 3, Rk3Stage3<double>, RadiationState>;
    using State = Grid::State<double>;
    Grid grid;
    grid.initialize([](auto const &) { return State({0, 0, 1}); });
    grid.beginStep();
    auto &u = grid.prepareStage(0);
    // Both flux components are individually bounded by E. Their joint norm
    // at the central Bernstein control exceeds E, even for this smooth field.
    for (int i : {0, 8}) {
        u[0][3][i] = 0.4;
        u[1][3][i] = 0.4;
        u[2][3][i] = 0.05;
    }
    u[0][1][1] = 0.125;
    u[1][0][2] = 1;
    u[1][1][2] = u[2][1][2] = 0.25;
    u[2][1][3] = -1;    // Vacuum at a face.
    grid.enforceRealizability();
    for (int i : {0, 8}) {
        double const theta = u[0][3][i] / 0.4;
        EXPECT_GT(theta, 0);
        EXPECT_LT(theta, 1);
        EXPECT_EQ(u[1][3][i], u[0][3][i]);
        EXPECT_EQ(u[2][3][i], 0.05 * theta);
    }
    EXPECT_EQ(u[0][1][1], 0.125);
    EXPECT_EQ(u[1][1][2], 0.25);
    EXPECT_EQ(u[2][1][2], 0.25);
    EXPECT_GT(u[2][1][3], -1);
    for (int i = 0; i < 9; ++i) {
        EXPECT_EQ(u[0][0][i], 0);
        EXPECT_EQ(u[1][0][i], i == 2 ? 1 : 0);
        EXPECT_EQ(u[2][0][i], 1);
        std::array<std::array<double, 9>, 3> net;
        for (int f = 0; f < 3; ++f) {
            net[f] = dgLegendre2Bernstein<double, 2, 3>(cell_simd::load<double>(u[f], i));
        }
        for (int j = 0; j < 9; ++j) {
            EXPECT_TRUE(State({net[0][j], net[1][j], net[2][j]}).sanityCheck());
        }
    }
    u[1][0][8] = 1.01;
    EXPECT_THROW(grid.enforceRealizability(), std::runtime_error);
}

TEST(Subgrid, StreamingRoundoffAtLobattoNodes) {
    using State = RadiationState<double, 1>;
    HyperSubgrid<double, 1, 9, 3, Rk1Stage1<double>, RadiationState> grid;
    grid.initialize([](auto const &) { return State({1, 1}); });
    grid.beginStep();
    auto &u = grid.prepareStage(0);
    for (int i : {0, 8}) {
        // Identical rounded Bernstein controls, but the right interior
        // Lobatto node has F one ulp above E before the check.
        u[0][0][i] = u[1][0][i] = 1;
        u[0][1][i] = 1.25 * std::numeric_limits<double>::epsilon();
        u[1][1][i] = (17.0 / 32) * std::numeric_limits<double>::epsilon();
        u[0][2][i] = u[1][2][i] = 0.375;
    }
    grid.enforceRealizability();
    for (int i : {0, 8}) {
        EXPECT_EQ(u[0][0][i], 1);
        EXPECT_EQ(u[1][0][i], 1);
        auto const flux = dgSynthesize<double, 1, 3, kSolverQuadrature>(
            cell_simd::load<double>(u[0], i));
        auto const energy = dgSynthesize<double, 1, 3, kSolverQuadrature>(
            cell_simd::load<double>(u[1], i));
        for (size_t q = 0; q < energy.size(); ++q) {
            EXPECT_TRUE(State({flux[q], energy[q]}).sanityCheck());
        }
    }
}

TEST(Subgrid, RadiationRejectsInvalidInitialMeans) {
    using Grid = HyperSubgrid<double, 1, 4, 1, Rk1Stage1<double>, RadiationState>;
    Grid grid;
    EXPECT_THROW(grid.initialize([](auto const &) { return Grid::State<double>({0, 0}); }),
        std::runtime_error);
    EXPECT_THROW(grid.initialize([](auto const &) { return Grid::State<double>({-2, 1}); }),
        std::runtime_error);
}

void checkRadiationStages() {
    using State = RadiationState<double, 1>;
    HyperSubgrid<double, 1, kWidth, 3, Rk1Stage1<double>, RadiationState> grid;
    grid.initialize([](auto const &) { return State({0.25, 1}); });
    grid.beginStep();
    auto &u = grid.prepareStage(0);
    u[0][1][0] = 1;
    u[1][1][0] = -1;
    u[1][2][1] = 2;
    u[0][1][2] = 0.1;
    // The source-split path calls stageDerivative directly, bypassing minmod.
    auto &increment = grid.stageDerivative(0, 0, 0.0);
    EXPECT_LT(u[0][1][0], 0.375);
    EXPECT_NEAR(u[0][1][0], 0.375, 3e-6);
    EXPECT_EQ(u[1][1][0], -u[0][1][0]);
    EXPECT_LT(u[1][2][1], 0.375);
    EXPECT_NEAR(u[1][2][1], 0.375, 3e-6);
    EXPECT_EQ(u[0][1][2], 0.1);
    increment[0][1][1] = 2;
    grid.endStep<false>();
    EXPECT_NEAR(u[0][1][1], 0.75, 5e-6);
    EXPECT_EQ(u[1][0][1], 1);

    HyperSubgrid<double, 1, kWidth, 1, Rk1Stage1<double>, RadiationState> rad;
    Grid<1, 1> gas;
    rad.initialize([](auto const &) { return State({0, 1}); });
    gas.initialize([](auto const &) { return EulerStateHLLC<double, 1>({0, 1, 1, 1}); });
    gas.beginStep();
    rad.beginStep();
    int attempts = 0;
    auto const step = [&](double dt) {
        ++attempts;
        EXPECT_EQ(gas.state()[0][0][0], 0);
        EXPECT_EQ(rad.state()[0][0][0], 0);
        gas.prepareStage(0)[0][0][0] = -2 * dt;
        auto &delta = rad.stageDerivative(0, 0, 0.0);
        delta[0][0][0] = 2 * dt;
        rad.endStep<false>();
    };
    EXPECT_EQ(rad.advanceRadiation(0, 1, step, &gas), 0.5);
    EXPECT_EQ(attempts, 2);
    EXPECT_EQ(rad.state()[0][0][0], 1);
    EXPECT_EQ(gas.state()[0][0][0], -1);
}

void checkStationaryRadiationContact() {
    using Mesh = HyperSubgrid<double, 2, kWidth, 1, Rk1Stage1<double>, RadiationStateHLLC>;
    using State = Mesh::State<double>;
    Mesh grid;
    // Both traces have zero normal velocity and radiation pressure 3.
    grid.initialize(
        [](auto const& x) { return x[0] < 0.5 ? State({0, 8, 13}) : State({0, 0, 9}); });
    auto const dt = grid.beginStep();
    auto const& increment = grid.subStep(dt, 0, 0.5);
    for (auto const& field : increment) {
        for (double value : field[0]) {
            EXPECT_NEAR(value, 0.0, 1e-13);
        }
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
    char binding[] = "--hpx:use-process-mask";
    char* argv[] = {name, binding, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=2", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char**) {
        checkUniformStep<1, 1>();
        checkUniformStep<1, 2>();
        checkUniformStep<2, 3>();
        checkUniformStep<2, 2, float>();
        checkUniformStep<3, 2>();
        checkUniformStep<2, 2>();
        checkUniformStep<2, 2, double, Degree::tensor>();
        checkTensorLimiter();
        checkSmoothExtremum<2, Rk2Stage2<double>>();
        checkSmoothExtremum<3, Ader>();
        checkSmoothExtremum<4, Rk10Stage4<double>>();
        checkMomentHierarchy();
        checkTotalDegreeGroups();
        checkThreeAxisMinmod();
        checkMixedPrimitiveJumps();
        checkMixedModeAtPeriodicJump();
        checkObliqueShock();
        checkDensityFallback();
        checkPeriodicPadding();
        checkColdAdvection();
        checkFastContact();
        checkEntropyNeighborhood();
        checkEntropyModes();
        checkBernsteinLimiter<Degree::total>();
        checkBernsteinLimiter<Degree::tensor>();
        checkMixedBernsteinControl();
        checkProjectedTracer();
        checkTinyPrimitiveSlope();
        checkMeanRejection();
        checkConservation();
        checkRadiationStages();
        checkStationaryRadiationContact();
        checkShiftedStep();
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

// Compare every residual mode with scalar, independently traced faces. A
// nonlinear state distinguishes Lobatto fluxes from the interior Gauss rule.
TEST(Subgrid, LobattoTransportMatchesSeparateFaceTransforms) {
    constexpr int kSide = 9;
    constexpr int kOrder = 2;
    constexpr auto kRule = Quadrature::gaussLobatto;
    constexpr Box<3, int> kCells(kSide);
    constexpr double kDt = 0.5 / kSide;    // Unit reference-cell scale.
    using State = EulerStateHLLC<double, 3>;
    HyperSubgrid<double, 3, kSide, kOrder, RungeKutta<double, kOrder>::type, EulerStateHLLC> grid;
    grid.initialize([](auto const& x) {
        State u;
        u.setDensity(1 + x[0] * x[2] + 0.3 * x[1]);
        u.setMomentum({0.1 + x[1], 0.15 - x[2], x[0] * x[1]});
        u.setEnergy(3.0 + x[0] + x[1] * x[2]);
        u.setTau(u.entropyTracer(u.energyResidual(1.0 / u.getDensity())));
        return u;
    });
    auto const& cells = grid.state();
    auto& stage = grid.stageDerivative(kDt, 0);
    grid.computeTimeDerivative(kDt, stage, true);

    auto const trace = [&](size_t i, Face<3> face) {
        std::array<State, kNodeSize<2, kOrder, kRule>> values;
        for (int field = 0; field < State::fieldCount(); ++field) {
            auto const modes =
                dgTrace<double, 3, kOrder>(face, cell_simd::load<double>(cells[field], i));
            auto const nodes = dgSynthesize<double, 2, kOrder, kRule>(modes);
            for (size_t q = 0; q < nodes.size(); ++q) {
                values[q][field] = nodes[q];
            }
        }
        return values;
    };
    forEach(kCells, [&](auto const& point) {
        size_t const i = kCells.flatten(point);
        std::array<State, kNodeSize<3, kOrder, kRule>> volume;
        for (int field = 0; field < State::fieldCount(); ++field) {
            auto const nodes =
                dgSynthesize<double, 3, kOrder, kRule>(cell_simd::load<double>(cells[field], i));
            for (size_t q = 0; q < nodes.size(); ++q) {
                volume[q][field] = nodes[q];
            }
        }
        std::array<std::array<double, kModeSize<3, kOrder>>, State::fieldCount()> expected{};
        for (int dim = 0; dim < 3; ++dim) {
            for (int field = 0; field < State::fieldCount(); ++field) {
                std::array<double, volume.size()> flux;
                for (size_t q = 0; q < volume.size(); ++q) {
                    flux[q] = volume[q].flux(dim)[field];
                }
                // At order two the only derivative in each direction is P'_1.
                expected[field][3 - dim] +=
                    dgAnalyzeDerivative<double, 3, kOrder, kRule>(dim, flux)[0];
            }
            for (int sign : {-1, 1}) {
                auto neighbor = point;
                neighbor[dim] = (point[dim] + sign + kSide) % kSide;
                Face<3> const face(dim, sign);
                auto const local = trace(i, face);
                auto const other = trace(kCells.flatten(neighbor), face.flip());
                std::array<std::array<double, local.size()>, State::fieldCount()> flux;
                for (size_t q = 0; q < local.size(); ++q) {
                    auto const f = sign > 0 ? solveRiemannProblem(local[q], other[q], dim) :
                                              solveRiemannProblem(other[q], local[q], dim);
                    for (int field = 0; field < State::fieldCount(); ++field) {
                        flux[field][q] = f[field];
                    }
                }
                for (int field = 0; field < State::fieldCount(); ++field) {
                    auto const lifted = dgLift<double, 3, kOrder>(
                        face, dgAnalyze<double, 2, kOrder, kRule>(flux[field]));
                    for (size_t m = 0; m < lifted.size(); ++m) {
                        expected[field][m] -= sign * lifted[m];
                    }
                }
            }
        }
        for (int field = 0; field < State::fieldCount(); ++field) {
            for (size_t m = 0; m < expected[field].size(); ++m) {
                EXPECT_NEAR(stage[field][m][i], 2 * expected[field][m], 1e-13)
                    << "cell " << i << " field " << field << " mode " << m;
            }
        }
    });
}

}    // namespace
