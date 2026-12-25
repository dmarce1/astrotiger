#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <experimental/simd>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "mhd_problems.hpp"
#include "mhd_state.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"

namespace {

using Gas = MHDState<double, 3>;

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

template <int n>
double alfvenError() {
    HyperSubgrid<double, 2, n, 3, Rk3Stage3<double>, MHDState> grid;
    grid.initialize([](auto const &x) { return mhd::alfvenWave(x); });
    constexpr double end = 0.25 / std::numbers::sqrt2;
    double time = 0;
    while (time < end) {
        time += grid.template advanceHydro<false>(time, end);
    }
    // Exact cell averages of the transverse, out-of-plane components.
    double const h = std::numbers::pi / n;
    double const sinc = std::sin(h) / h;
    double error = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            auto const exact = mhd::alfvenWave({(i + 0.5) / n, (j + 0.5) / n}, end);
            for (int f : {2, 7}) {
                error += std::abs(grid.state()[f][0][i * n + j] - sinc * sinc * exact[f]);
            }
        }
    }
    return error / (2 * n * n);
}

TEST(MHD, ObliqueAlfvenConvergence) {
    double const coarse = alfvenError<8>(), medium = alfvenError<16>(), fine = alfvenError<32>();
    std::printf("Alfven mean L1 errors at 8, 16, 32: %.9g %.9g %.9g\n", coarse, medium, fine);
    EXPECT_GT(coarse / medium, 5);
    EXPECT_GT(medium / fine, 6);
    EXPECT_LT(fine, 1e-5);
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
