#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <experimental/simd>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "box.hpp"
#include "dg/dg_layout.hpp"
#include "dg/dg_nodal.hpp"
#include "hyper_subgrid.hpp"
#include "mhd_problems.hpp"
#include "mhd_state.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"

namespace {

using Gas = MHDState<double, 3>;

struct MhdSettings {
    MhdCleaning const savedCleaning = globalOptions.hydro.mhdCleaning;
    RiemannSolver const savedSolver = globalOptions.hydro.mhdSolver;

    explicit MhdSettings(MhdCleaning cleaning, RiemannSolver solver = kDefaultMhdSolver) {
        globalOptions.hydro.mhdCleaning = cleaning;
        globalOptions.hydro.mhdSolver = solver;
    }
    ~MhdSettings() {
        globalOptions.hydro.mhdCleaning = savedCleaning;
        globalOptions.hydro.mhdSolver = savedSolver;
    }
};

TEST(MHD, ConservedEnergyAndTransverseFlux) {
    std::array<double, 3> const v{1, -2, 0.5}, b{1, 2, 3};
    auto const u = Gas::fromPrimitive(2, v, 2, b, 0.25);
    // gamma=5/3. Thermal, kinetic and magnetic energies are 3, 5.25 and 7.
    EXPECT_NEAR(u.getEnergy(), 15.25, 1e-14);
    auto const gas = u.primitive();
    EXPECT_DOUBLE_EQ(gas.rho, 2);
    EXPECT_NEAR(gas.pressure, 2, 1e-14);
    EXPECT_EQ(gas.velocity, v);
    EXPECT_EQ(gas.magnetic, b);
    EXPECT_DOUBLE_EQ(gas.psi, 0.25);

    // Total pressure = 9, v dot B = -1.5. The GLM scalar carries no gas energy.
    auto const f = u.flux(1, 4.0);
    EXPECT_DOUBLE_EQ(f.getDensity(), -4);
    EXPECT_NEAR(f.getMomentum(0), -6, 1e-14);
    EXPECT_NEAR(f.getMomentum(1), 13, 1e-14);
    EXPECT_NEAR(f.getMomentum(2), -8, 1e-14);
    EXPECT_NEAR(f.getEnergy(), -45.5, 2e-14);
    EXPECT_DOUBLE_EQ(f.getMagnetic(0), -4);
    EXPECT_DOUBLE_EQ(f.getMagnetic(1), 0.25);
    EXPECT_DOUBLE_EQ(f.getMagnetic(2), -7);
    EXPECT_DOUBLE_EQ(f.getPsi(), 32);
}

TEST(MHD, ThermalPressureAndSpeedsAreIndependentOfEnergyUnits) {
    using V = std::experimental::fixed_size_simd<float, 3>;
    V const scale([](auto i) { return i == 0 ? 0x1p-80f : i == 1 ? 1.f : 0x1p80f; });
    auto const u = MHDState<V, 1>::fromPrimitive(
        scale, {V(.25f), V(0), V(0)}, scale, {V(0), sqrt(scale), V(0)});
    ASSERT_TRUE(u.sanityCheck());
    EXPECT_TRUE(std::experimental::all_of(u.interior(u)));
    auto const p = u.getPressure();
    auto const speeds = u.eigenvalues(0);
    for (int i = 0; i < 3; ++i) {
        EXPECT_FLOAT_EQ(p[i] / scale[i], 1.f);
        EXPECT_FLOAT_EQ(speeds.lower()[i], speeds.lower()[1]);
        EXPECT_FLOAT_EQ(speeds.upper()[i], speeds.upper()[1]);
    }
}

TEST(MHD, PressureScalingRetainsDiluteGasWhenOnlyTheSpeedFits) {
    using State = MHDState<float, 1>;
    constexpr float density = 0x1p-90f, pressure = 0x1p60f;
    auto const gas = State::fromPrimitive(density, {}, pressure, {});
    ASSERT_TRUE(gas.sanityCheck());
    EXPECT_FLOAT_EQ(gas.getPressure(), pressure);
    float const speed = std::sqrt(State::adiabaticIndex()) * 0x1p75f;
    EXPECT_FLOAT_EQ(gas.eigenvalues(0).upper(), speed);
}

TEST(MHD, StationaryContactsAtExtremeWaveSpeeds) {
    auto const check = []<typename T>(T rho, T pressure) {
        using std::abs;
        using State = MHDState<T, 1>;
        typename State::Vector const zero{T(0), T(0), T(0)};
        auto const left = State::fromPrimitive(rho, zero, pressure, zero);
        auto const right = State::fromPrimitive(2 * rho, zero, pressure, zero);
        auto const speed = left.eigenvalues(0).upper();
        float const cleaning = std::sqrt(State::adiabaticIndex()) * 0x1p75f;
        for (float const ch : {0.f, cleaning}) {
            std::feclearexcept(FE_ALL_EXCEPT);
            auto const physical = left.flux(0, ch);
            auto const hll = solveRiemannProblem(left, right, 0, ch, RiemannSolver::hll);
            auto const hlld = solveRiemannProblem(left, right, 0, ch, RiemannSolver::hlld);
            EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO), 0);
            for (int i = 0; i < State::fieldCount(); ++i) {
                T const expected = i == 0 ? pressure : T(0);
                EXPECT_TRUE(std::experimental::all_of(physical[i] == expected)) << i;
                EXPECT_TRUE(std::experimental::all_of(hlld[i] == expected)) << i;
                // Only HLL diffuses the density jump.
                T const diffusive = i == 3 ? -0.5f * speed * rho : expected;
                EXPECT_TRUE(std::experimental::all_of(abs(hll[i] - diffusive) <=
                    4 * std::numeric_limits<float>::epsilon() * abs(diffusive))) << i;
            }
        }
    };
    check(0x1p-90f, 0x1p60f);
    check(0x1p82f, 0x1p-78f);
    using V = std::experimental::fixed_size_simd<float, 3>;
    check(V([](auto i) { return i == 0 ? 0x1p-90f : i == 1 ? 0x1p82f : 1.f; }),
        V([](auto i) { return i == 0 ? 0x1p60f : i == 1 ? 0x1p-78f : 1.f; }));
}

TEST(MHD, MagnetosonicSpeedsRemainFiniteAtExtremePressures) {
    using State = MHDState<float, 1>;
    for (float const p : {0x1p-84f, 0x1p66f}) {
        auto const state = State::fromPrimitive(1.f, {}, p, {});
        ASSERT_TRUE(state.sanityCheck());
        float const sound = std::sqrt(State::adiabaticIndex() * p);
        auto const speeds = state.eigenvalues(0);
        EXPECT_FLOAT_EQ(speeds.lower(), -sound);
        EXPECT_FLOAT_EQ(speeds.upper(), sound);
    }
}

TEST(MHD, FastWavesDependOnAngleAndRetainTransverseFieldsInOneDimension) {
    using State = MHDState<double, 1>;
    auto const check = [](std::array<double, 3> const &b, double speed) {
        auto const u = State::fromPrimitive(1, {0.5, -1, 1}, 0.6, b);
        auto const waves = u.eigenvalues(0);
        EXPECT_NEAR(waves.lower(), 0.5 - speed, 1e-14);
        EXPECT_NEAR(waves.upper(), 0.5 + speed, 1e-14);
    };
    check({0, 0, 0}, 1);
    check({1, 0, 0}, 1);
    check({2, 0, 0}, 2);
    check({0, 0, 2}, std::sqrt(5.0));
    check({1, std::sqrt(3.0), 0}, std::sqrt(0.5 * (5 + std::sqrt(21.0))));
}

TEST(MHD, ZeroFieldRecoversEulerHllIndependentOfCleaningSpeed) {
    double const saved = globalOptions.hydro.gamma;
    globalOptions.hydro.gamma = 2;
    auto const left = Gas::fromPrimitive(1, {}, 1, {});
    auto const right = Gas::fromPrimitive(0.125, {}, 0.1, {});
    auto const f = solveRiemannProblem(left, right, 2, 8.0, RiemannSolver::hll);
    globalOptions.hydro.gamma = saved;
    double const speed = std::sqrt(2.0);
    EXPECT_NEAR(f.getDensity(), 0.5 * speed * 0.875, 1e-14);
    EXPECT_NEAR(f.getMomentum(2), 0.55, 1e-14);
    EXPECT_NEAR(f.getEnergy(), 0.5 * speed * 0.9, 1e-14);
    for (int d = 0; d < 3; ++d) {
        EXPECT_DOUBLE_EQ(f.getMagnetic(d), 0);
    }
    EXPECT_DOUBLE_EQ(f.getPsi(), 0);
}

TEST(MHD, HlldResolvesStationaryContactsAndTangentialDiscontinuities) {
    auto const check = [](Gas const &l, Gas const &r) {
        auto const f = solveRiemannProblem(l, r, 0, 4.0);
        auto const expected = l.flux(0, 4.0);
        for (size_t i = 0; i < f.size(); ++i) {
            EXPECT_NEAR(f[i], expected[i], 1e-14);
        }
        auto const hll = solveRiemannProblem(l, r, 0, 4.0, RiemannSolver::hll);
        EXPECT_GT(std::abs(hll.getDensity()), 0.1);
    };
    // Fast and Alfven waves coincide on the light side with a parallel field.
    check(Gas::fromPrimitive(1, {}, 0.6, {2, 0, 0}), Gas::fromPrimitive(4, {}, 0.6, {2, 0, 0}));
    // Bn = 0, equal total pressure, jumps in tangential velocity and field.
    check(Gas::fromPrimitive(1, {0, 1, 0}, 2, {0, 1, 0}),
        Gas::fromPrimitive(2, {0, -1, 1}, 0.5, {0, 0, 2}));
}

TEST(MHD, HlldSamplesAllFourIntermediateStatesOfExactRotationalFan) {
    // Two finite rotations at u-1 and u+1/2 enclose a density jump at u.
    // The common central traces are vt=(1/2,1/4), Bt=(0,1) before field reversal.
    // Translating this fan samples L*, L**, R** and R* in that order.
    for (double u : {1.25, 0.25, -0.25, -1.25}) {
        for (double s : {1.0, -1.0}) {
            auto const l = Gas::fromPrimitive(1, {u, 1.5, -0.75}, 1, {s, s, 0});
            auto const r = Gas::fromPrimitive(4, {u, 1, 0.75}, 1, {s, -s, 0});
            auto const center = Gas::fromPrimitive(u > 0 ? 1 : 4, {u, 0.5, 0.25}, 1, {s, 0, s});
            auto const &sample = u > 1 ? l : u < -0.5 ? r : center;
            auto const expected = sample.flux(0, 4.0);
            auto const f = solveRiemannProblem(l, r, 0, 4.0);
            for (size_t i = 0; i < f.size(); ++i) {
                EXPECT_NEAR(f[i], expected[i], 1e-14);
            }
        }
    }
}

TEST(MHD, HlldCompressedFanWithNontrivialFastAndRotationalJumps) {
    // Fast speed 2, outer bounds +/-2.5, SM=0, rho*=6/5, pT*=3.725.
    // The transverse velocity jumps from 1 to 1 +/- 3/26 and back to 1.
    auto const l = Gas::fromPrimitive(1, {0.5, 1, 0}, 0.6, {1, 1.5, 0});
    auto const r = Gas::fromPrimitive(1, {-0.5, 1, 0}, 0.6, {1, 1.5, 0});
    double const b = (24 - 1.5 * std::sqrt(1.2)) / 13;
    std::array<double, 9> const expected{2.725, -b, 0, 0, -b, 0, -1, 0, 16};
    auto const f = solveRiemannProblem(l, r, 0, 4.0);
    for (size_t i = 0; i < f.size(); ++i) {
        EXPECT_NEAR(f[i], expected[i], 1e-14);
    }
}

TEST(MHD, HlldFallsBackToHllOnlyInTroubledLanes) {
    using V = std::experimental::native_simd<double>;
    MHDState<V, 3> left, right;
    std::array<Gas, V::size()> expected;
    for (size_t i = 0; i < V::size(); ++i) {
        // A strong expansion gives negative intermediate total pressure.
        // Other lanes carry a stationary density jump with nonzero Bn.
        bool const rarefaction = i % 2 == 0;
        auto const l = Gas::fromPrimitive(1, {0, rarefaction ? -3.0 : 0.0, 0}, 0.6, {0.25, 0.5, 0});
        auto const r = Gas::fromPrimitive(2, {0, rarefaction ? 3.0 : 0.0, 0}, 0.6, {0.25, 0.5, 0});
        expected[i] =
            rarefaction ? solveRiemannProblem(l, r, 1, 8.0, RiemannSolver::hll) : l.flux(1, 8.0);
        auto const scalar = solveRiemannProblem(l, r, 1, 8.0);
        for (size_t f = 0; f < left.size(); ++f) {
            EXPECT_NEAR(scalar[f], expected[i][f], 1e-13);
            left[f][i] = l[f];
            right[f][i] = r[f];
        }
    }
    auto const flux = solveRiemannProblem(left, right, 1, 8.0);
    for (size_t i = 0; i < V::size(); ++i) {
        for (size_t f = 0; f < flux.size(); ++f) {
            EXPECT_NEAR(flux[f][i], expected[i][f], 1e-13);
        }
    }
}

TEST(MHD, NormalFieldJumpPreservesGasPressureInGlmStarStates) {
    std::array<double, 3> const v{0.5, -0.25, 0.125};
    auto const l = Gas::fromPrimitive(1, v, 1, {0.25, 1, 0.5}, 1);
    auto const r = Gas::fromPrimitive(1, v, 1, {0.75, 1, 0.5}, -0.5);
    auto const flux = solveRiemannProblem(l, r, 0, 4.0);
    // Bn* = avg(Bn) - jump(psi)/(2 ch), psi* = avg(psi) - ch jump(Bn)/2.
    EXPECT_DOUBLE_EQ(flux.getMagnetic(0), -0.75);
    EXPECT_DOUBLE_EQ(flux.getPsi(), 11);
    auto const star = Gas::fromPrimitive(1, v, 1, {0.6875, 1, 0.5}, -0.75);
    auto const expected = star.flux(0, 4.0);
    for (size_t f = 0; f < flux.size(); ++f) {
        EXPECT_NEAR(flux[f], expected[f], 1e-14);
    }
}

TEST(MHD, SimdHandlesMixedFanAndSupersonicDirections) {
    using V = std::experimental::native_simd<double>;
    MHDState<V, 3> left, right;
    std::array<Gas, V::size()> expected;
    for (size_t i = 0; i < V::size(); ++i) {
        double const v = i % 3 == 0 ? 4 : i % 3 == 1 ? -4 : 0;
        auto const l = Gas::fromPrimitive(1, {0.1, 0, v}, 1, {0.25, 0, 0.5});
        auto const r = Gas::fromPrimitive(2, {-0.1, 0, v}, 0.5, {0, -0.25, 0.5});
        expected[i] = v == 0 ? solveRiemannProblem(l, r, 2, 8.0) : (v > 0 ? l : r).flux(2, 8.0);
        for (size_t f = 0; f < left.size(); ++f) {
            left[f][i] = l[f];
            right[f][i] = r[f];
        }
    }
    auto const flux = solveRiemannProblem(left, right, 2, 8.0);
    for (size_t i = 0; i < V::size(); ++i) {
        for (size_t f = 0; f < flux.size(); ++f) {
            EXPECT_NEAR(flux[f][i], expected[i][f], 1e-13);
        }
    }
}

TEST(MHD, PositivityIncludesKineticAndMagneticEnergy) {
    auto const mean = Gas::fromPrimitive(1, {}, 1, {});
    EXPECT_DOUBLE_EQ(findPositivityPreservingTheta(mean, mean), 1);
    for (int field : {0, 3, 4, 7}) {
        auto bad = mean;
        bad[field] = -4;
        EXPECT_FALSE(bad.sanityCheck());
        double const theta = findPositivityPreservingTheta(mean, bad);
        EXPECT_GT(theta, 0);
        EXPECT_LT(theta, 1);
        auto u = mean;
        u[field] += theta * (bad[field] - mean[field]);
        ASSERT_TRUE(u.sanityCheck());
        EXPECT_GT(u.getDensity(), 0);
        EXPECT_GT(u.getPressure(), 0);
    }
}

TEST(MHD, ConstantThreeDimensionalStateAndCleaningCfl) {
    MhdSettings const settings(MhdCleaning::glm);
    auto const u = Gas::fromPrimitive(1, {1, -2, 0.5}, 1, {2, 1, 3});
    HyperSubgrid<double, 3, 5, 2, Rk2Stage2<double>, MHDState> grid;
    grid.initialize([&](auto const &) { return u; });
    double ch = 0;
    for (int d = 0; d < 3; ++d) {
        auto const waves = u.eigenvalues(d);
        ch = std::max({ch, -waves.lower(), waves.upper()});
        auto const f = u.flux(d, 8);
        auto const numerical = solveRiemannProblem(u, u, d, 8);
        for (int j = 0; j < Gas::fieldCount(); ++j) {
            EXPECT_NEAR(numerical[j], f[j], 1e-13);
        }
    }
    EXPECT_NEAR(grid.beginStep(), 1 / (5 * (3 * 3 + Gas::kDamping) * ch), 1e-15);
    grid.advanceHydro<false>(0, 0.01);
    for (int f = 0; f < Gas::fieldCount(); ++f) {
        for (auto const x : grid.state()[f][0]) {
            EXPECT_NEAR(x, u[f], 1e-13);
        }
    }
}

TEST(MHD, DampingDoesNotAmplifyAnAlternatingCleaningFieldAtTheCflLimit) {
    MhdSettings const settings(MhdCleaning::glm);
    using State = MHDState<double, 1>;
    constexpr int n = 16;
    HyperSubgrid<double, 1, n, 1, Rk1Stage1<double>, MHDState> grid;
    grid.initialize([](auto const &x) {
        double const psi = int(x[0] * n) % 2 ? -0.01 : 0.01;
        return State::fromPrimitive(1, {}, 0.6, {}, psi);
    });
    // Evaluate the residual before taking the first step. With c_h = 1,
    // alternating psi sees a transport rate 2/dx plus the damping rate.
    auto const &delta = grid.stageDerivative(1.0 / n, 0);
    EXPECT_NEAR(delta.getPsi()[0][0], -0.01 * (2 + State::kDamping), 1e-14);
    double const dt = grid.advanceHydro(0, 1);
    EXPECT_NEAR(dt, 1 / (n * (1 + State::kDamping)), 1e-14);
    EXPECT_LT(std::abs(grid.state().getPsi()[0]).max(), 0.01);
}

TEST(MHD, GlmTransportsAndDampsLongitudinalFieldErrors) {
    MhdSettings const settings(MhdCleaning::glm);
    using State = MHDState<double, 1>;
    constexpr int n = 64;
    HyperSubgrid<double, 1, n, 2, Rk2Stage2<double>, MHDState> grid;
    grid.initialize([](auto const &x) {
        return State::fromPrimitive(
            1, {}, 0.6, {0.01 * std::sin(2 * std::numbers::pi * x[0]), 0, 0});
    });
    double time = 0;
    for (double end : {0.1, 1.0}) {
        while (time < end) {
            time += grid.advanceHydro<false>(time, end);
        }
        auto const &b = grid.state().getMagnetic(0)[0];
        auto const &psi = grid.state().getPsi()[0];
        if (end < 1) {
            EXPECT_GT(psi.max(), 0.001);
        } else {
            EXPECT_LT(std::sqrt((b * b + psi * psi).sum() / n), 0.0002);
        }
        EXPECT_NEAR(b.sum(), 0, 1e-13);
    }
}

TEST(MHD, BernsteinLimiterPreservesMeansAndRejectsNegativeMeanPressure) {
    using State = MHDState<double, 1>;
    HyperSubgrid<double, 1, 8, 2, Rk2Stage2<double>, MHDState> grid;
    auto const u = State::fromPrimitive(1, {}, 1, {});
    grid.initialize([&](auto const &) { return u; });
    grid.beginStep();
    auto &fields = grid.prepareStage(0);
    fields[7][1][0] = 4;
    fields[0][1][0] = 2;
    grid.enforceRealizability();
    EXPECT_GT(fields[7][1][0], 0);
    EXPECT_LT(fields[7][1][0], 4);
    EXPECT_DOUBLE_EQ(fields[7][1][0], 2 * fields[0][1][0]);
    for (int f = 0; f < State::fieldCount(); ++f) {
        EXPECT_DOUBLE_EQ(fields[f][0][0], u[f]);
    }
    fields[7][0][0] = 4;
    EXPECT_THROW(grid.enforceRealizability(), std::runtime_error);
}

// Compare the two independently reconstructed traces on every periodic face,
// including the seam. A shared Riemann value would make this check vacuous.
template <typename Grid>
double maxNormalJump(Grid const &grid) {
    constexpr int dims = Grid::kDimensionCount, order = Grid::kModeCount;
    constexpr int width = Grid::kInteriorWidth;
    constexpr Box<dims, int> cells(width);
    constexpr int points = kNodeSize<dims - 1, order, Quadrature::gaussLobatto>;
    double worst = 0;
    for (int i = 0; i < cells.volume(); ++i) {
        auto const left = grid.magneticNodes(i);
        for (int d = 0; d < dims; ++d) {
            int const stride = cells.strides()[d];
            int const next = i / stride % width == width - 1 ? i - (width - 1) * stride : i + stride;
            auto const right = grid.magneticNodes(next);
            for (int q = 0; q < points; ++q) {
                int const hi = dgLobattoFaceIndex<dims, order>(dg::toFace(d, +1), q);
                int const lo = dgLobattoFaceIndex<dims, order>(dg::toFace(d, -1), q);
                double const jump = std::abs(left[d][hi] - right[d][lo]);
                if (!std::isfinite(jump)) {
                    return jump;
                }
                worst = std::max(worst, jump);
            }
        }
    }
    return worst;
}

// Differentiate the reconstructed Lobatto values independently of the
// modal weak derivative used to advance and diagnose the RT coefficients.
template <typename Grid>
double maxNodalDivergence(Grid const &grid) {
    constexpr int dims = Grid::kDimensionCount, q = Grid::kModeCount + 1;
    constexpr int width = Grid::kInteriorWidth;
    constexpr auto &derivative = dg_detail::NodalMatrices<q, Quadrature::gaussLobatto>::strong;
    double worst = 0;
    for (int c = 0; c < ipow(width, dims); ++c) {
        auto const nodes = grid.magneticNodes(c);
        for (int i = 0; i < ipow(q, dims); ++i) {
            double div = 0;
            for (int d = 0; d < dims; ++d) {
                int const stride = ipow(q, dims - 1 - d), l = i / stride % q;
                for (int k = 0; k < q; ++k) {
                    div += derivative[l][k] * nodes[d][i + (k - l) * stride];
                }
            }
            if (!std::isfinite(div)) {
                return div;
            }
            worst = std::max(worst, std::abs(div));
        }
    }
    return 2 * width * worst;
}

TEST(MHD, CtPreservesThreeDimensionalConstraintsAtEveryStage) {
    MhdSettings const settings(MhdCleaning::ct);
    constexpr int n = 5;
    using RK = Rk2Stage2<double>;
    HyperSubgrid<double, 3, n, 2, RK, MHDState> grid;
    grid.initialize([](auto const &x) {
        constexpr double k = 2 * std::numbers::pi;
        return Gas::fromPrimitive(1,
            {0.3 * std::cos(k * x[2]), -0.2 * std::sin(k * x[0]), 0.15 * std::cos(k * x[1])},
            5, {std::sin(k * x[1]), std::cos(k * x[2]), std::sin(k * x[0])});
    });
    auto const &cells = grid.state();
    std::array<double, Gas::kPsi> mean{};
    for (int f = 0; f < Gas::kPsi; ++f) {
        mean[f] = cells[f][0].sum() / (n * n * n);
    }
    auto const check = [&] {
        EXPECT_LT(grid.maxMagneticDivergence(), 1e-11);
        EXPECT_EQ(maxNormalJump(grid), 0);
        EXPECT_LT(maxNodalDivergence(grid), 1e-11);
        for (int f = 0; f < Gas::kPsi; ++f) {
            EXPECT_NEAR(cells[f][0].sum() / (n * n * n), mean[f], 1e-12);
        }
    };
    check();
    double const initial = cells.getMagnetic(0)[0][0];
    double const dt = grid.beginStep();
    grid.prepareStage(0);
    check();
    auto const &delta = grid.stageDerivative(dt, 0);
    double const predicted = initial + delta[5][0][0];
    grid.prepareStage(1);
    check();
    EXPECT_NEAR(cells[5][0][0], predicted, 1e-14);
    grid.stageDerivative(dt, 1);
    grid.endStep<false>();
    check();
    EXPECT_GT(std::abs(cells.getMagnetic(0)[0][0] - initial), 1e-6);
}

TEST(MHD, CtDoesNotMixAcrossAStationaryCurrentSheet) {
    MhdSettings const settings(MhdCleaning::ct);
    constexpr int n = 8;
    HyperSubgrid<double, 2, n, 3, Rk3Stage3<double>, MHDState> grid;
    grid.initialize([](auto const &x) {
        return MHDState<double, 2>::fromPrimitive(
            1, {}, 1, {0, x[0] < 0.5 ? 1.0 : -1.0, 0});
    });
    grid.advanceHydro<false>(0, 0.001);
    for (int c = 0; c < n * n; ++c) {
        EXPECT_NEAR(grid.state()[6][0][c], c < n * n / 2 ? 1 : -1, 1e-14);
        EXPECT_NEAR(grid.state()[0][0][c], 0, 1e-14);
    }
    EXPECT_EQ(maxNormalJump(grid), 0);
}

TEST(MHD, CtRejectsDivergentInitialField) {
    MhdSettings const settings(MhdCleaning::ct);
    HyperSubgrid<double, 2, 8, 3, Rk3Stage3<double>, MHDState> grid;
    auto const divergent = [](auto const &x) {
        return MHDState<double, 2>::fromPrimitive(
            1, {}, 1, {std::sin(2 * std::numbers::pi * x[0]), 0, 0});
    };
    EXPECT_THROW(grid.initialize(divergent), std::invalid_argument);
}

template <int n>
mhd::AlfvenError alfvenError() {
    HyperSubgrid<double, 2, n, 3, Rk3Stage3<double>, MHDState> grid;
    grid.initialize([](auto const &x) { return mhd::alfvenWave(x); });
    constexpr double end = 0.25 / std::numbers::sqrt2;
    double time = 0;
    while (time < end) {
        time += grid.template advanceHydro<false>(time, end);
    }
    auto const result = mhd::alfvenError<n>(grid.state(), time);
    double const div = grid.maxMagneticDivergence(), jump = maxNormalJump(grid);
    bool const ct = getOptions().hydro.mhdCleaning == MhdCleaning::ct;
    std::printf("Alfven solver=%s cleaning=%s n=%d wave_l1=%.9g rho_l1=%.9g "
                "divB_modal_max=%.9g Bn_jump_max=%.9g\n",
        getOptions().hydro.mhdSolver == RiemannSolver::hlld ? "hlld" : "hll", ct ? "ct" : "glm",
        n, result.wave, result.density, div, jump);
    if (ct) {
        EXPECT_LT(div, 1e-10);
        EXPECT_EQ(jump, 0);
        EXPECT_LT(maxNodalDivergence(grid), 1e-10);
    } else {
        EXPECT_TRUE(std::isfinite(div));
        EXPECT_GT(jump, 1e-12);
    }
    return result;
}

TEST(MHD, ObliqueAlfvenConvergence) {
    for (auto const solver : {RiemannSolver::hlld, RiemannSolver::hll}) {
        for (auto const cleaning : {MhdCleaning::ct, MhdCleaning::glm}) {
            SCOPED_TRACE(solver == RiemannSolver::hlld ? "HLLD" : "HLL");
            SCOPED_TRACE(cleaning == MhdCleaning::ct ? "CT" : "GLM");
            MhdSettings const settings(cleaning, solver);
            auto const coarse = alfvenError<8>(), medium = alfvenError<16>(), fine = alfvenError<32>();
            EXPECT_GT(coarse.wave, 5 * medium.wave);
            EXPECT_GT(medium.wave, 6 * fine.wave);
            EXPECT_LT(fine.wave, 1e-5);
            EXPECT_LT(medium.density, coarse.density + 1e-13);
            EXPECT_LT(fine.density, medium.density + 1e-13);
        }
    }
}

TEST(MHD, AlfvenWithIdenticalTimeSteps) {
    constexpr int n = 32, steps = 272;
    constexpr double period = 1 / std::numbers::sqrt2;
    constexpr double dt = period / steps;
    using RK = Rk3Stage3<double>;
    for (auto const cleaning : {MhdCleaning::ct, MhdCleaning::glm}) {
        MhdSettings const settings(cleaning, RiemannSolver::hlld);
        HyperSubgrid<double, 2, n, 3, RK, MHDState> grid;
        grid.initialize([](auto const &x) { return mhd::alfvenWave(x); });
        for (int step = 1; step <= steps; ++step) {
            ASSERT_GE(grid.beginStep(), dt);
            for (int k = 0; k < RK::stageCount(); ++k) {
                grid.subStep<false>(dt, k);
            }
            grid.endStep<false>();
            if (step == steps / 4 || step == steps) {
                auto const error = mhd::alfvenError<n>(grid.state(), step * dt);
                std::printf("Alfven fixed HLLD cleaning=%s step=%d wave_l1=%.9g rho_l1=%.9g\n",
                    cleaning == MhdCleaning::ct ? "ct" : "glm", step, error.wave, error.density);
                EXPECT_LT(error.wave, 1e-6);
                EXPECT_LT(error.density, cleaning == MhdCleaning::ct ? 5e-7 : 4e-6);
            }
        }
    }
}

void checkBrioWu() {
    double const saved = globalOptions.hydro.gamma;
    globalOptions.hydro.gamma = 2;
    constexpr int n = 128;
    HyperSubgrid<double, 1, n, 2, Rk2Stage2<double>, MHDState, Degree::total, void,
        TransverseShocks<1>, mhd::Outflow>
        grid;
    grid.initialize(mhd::brioWu);
    grid.applyLimiter();
    auto const &cells = grid.state();
    double const initialEnergy = cells.getEnergy()[0].sum();
    double time = 0;
    while (time < 0.08) {
        time += grid.advanceHydro(time, 0.08);
    }
    // Left minus right boundary stress while the waves remain in the box.
    EXPECT_NEAR(cells[0][0].sum() / n, 0.9 * time, 1e-10);
    EXPECT_NEAR(cells[1][0].sum() / n, -1.5 * time, 1e-10);
    EXPECT_NEAR(cells.getDensity()[0].sum() / n, 0.5625, 1e-10);
    EXPECT_NEAR(cells.getEnergy()[0].sum(), initialEnergy, 1e-9);
    for (int i = 0; i < n; ++i) {
        MHDState<double, 1> u;
        for (int f = 0; f < u.fieldCount(); ++f) {
            u[f] = cells[f][0][i];
        }
        EXPECT_NEAR(u.getMagnetic(0), 0.75, 1e-13);
        EXPECT_NEAR(u.getPsi(), 0, 1e-13);
        EXPECT_TRUE(u.sanityCheck());
    }
    globalOptions.hydro.gamma = saved;
}

void checkOrszagTang() {
    constexpr int n = 32;
    HyperSubgrid<double, 2, n, 2, Rk2Stage2<double>, MHDState> grid;
    grid.initialize(mhd::orszagTang);
    grid.applyLimiter();
    auto const &cells = grid.state();
    std::array<double, 8> sum;
    for (int f = 0; f < 8; ++f) {
        sum[f] = cells[f][0].sum();
    }
    double time = 0;
    while (time < 0.5) {
        time += grid.advanceHydro(time, 0.5);
    }
    for (int f = 0; f < 8; ++f) {
        EXPECT_NEAR(cells[f][0].sum(), sum[f], 1e-10);
    }
    double div2 = 0, b2 = 0;
    auto const &bx = cells.getMagnetic(0)[0], &by = cells.getMagnetic(1)[0];
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            int const k = i * n + j;
            double const div = 0.5 *
                (bx[(i + 1) % n * n + j] - bx[(i + n - 1) % n * n + j] + by[i * n + (j + 1) % n] -
                    by[i * n + (j + n - 1) % n]);
            div2 += div * div;
            b2 += bx[k] * bx[k] + by[k] * by[k];
        }
    }
    std::printf("Orszag-Tang dx rms(div B)/rms(B) = %.9g\n", std::sqrt(div2 / b2));
    EXPECT_LT(std::sqrt(div2 / b2), 0.1);
    EXPECT_GT(cells.getDensity()[0].min(), 0);
    EXPECT_GT(cells.getDensity()[0].max(), 0.3);
    EXPECT_LT(grid.maxMagneticDivergence(), 1e-10);
    EXPECT_LT(maxNodalDivergence(grid), 1e-10);
    EXPECT_EQ(maxNormalJump(grid), 0);
}

TEST(MHD, ShockTubeAndVortexWithStageLimiting) {
    char name[] = "mhd_test";
    char binding[] = "--hpx:use-process-mask";
    char *argv[] = {name, binding, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char **) {
        checkBrioWu();
        checkOrszagTang();
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

}    // namespace
