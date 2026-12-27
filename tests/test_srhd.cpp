#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"
#include "srhd_problems.hpp"
#include "srhd_state.hpp"

namespace {

using Gas = SRHDState<double, 2>;

TEST(SRHD, BoostedGasHasRelativisticFluxAndTransverseAcoustics) {
    double const saved = globalOptions.hydro.gamma;
    globalOptions.hydro.gamma = 4.0 / 3.0;
    auto const u = Gas::fromPrimitive(1, {0.6, 0}, 1);
    // W = 5/4, h = 5. The stored energy excludes the lab-frame rest mass.
    EXPECT_NEAR(u.getDensity(), 1.25, 1e-14);
    EXPECT_NEAR(u.getMomentum(0), 4.6875, 1e-14);
    EXPECT_NEAR(u.getEnergy(), 5.5625, 1e-14);
    auto const f = u.flux(0);
    EXPECT_NEAR(f.getDensity(), 0.75, 1e-14);
    EXPECT_NEAR(f.getMomentum(0), 3.8125, 1e-14);
    EXPECT_DOUBLE_EQ(f.getMomentum(1), 0);
    EXPECT_NEAR(f.getEnergy(), 3.9375, 1e-14);

    double const cs = std::sqrt(4.0 / 15.0);
    auto const normal = u.eigenvalues(0);
    EXPECT_NEAR(normal.lower(), (0.6 - cs) / (1 - 0.6 * cs), 1e-14);
    EXPECT_NEAR(normal.upper(), (0.6 + cs) / (1 + 0.6 * cs), 1e-14);
    auto const transverse = u.eigenvalues(1);
    EXPECT_NEAR(transverse.lower(), -8 / std::sqrt(339.), 1e-14);
    EXPECT_NEAR(transverse.upper(), 8 / std::sqrt(339.), 1e-14);
    globalOptions.hydro.gamma = saved;
}

TEST(SRHD, RecoveryIsIndependentOfConservedFieldScale) {
    using V = std::experimental::fixed_size_simd<float, 3>;
    V const scale([](auto i) { return i == 0 ? 0x1p-80f : i == 1 ? 1.f : 0x1p80f; });
    auto const u = SRHDState<V, 1>::fromPrimitive(scale, {V(.25f)}, scale);
    ASSERT_TRUE(u.sanityCheck());
    EXPECT_TRUE(std::experimental::all_of(u.interior(u)));
    auto const gas = u.primitive();
    V const margin = u.margin() / scale;
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(gas.pressure[i] / scale[i], 1.f, 2e-6f);
        EXPECT_NEAR(gas.rho[i] / scale[i], 1.f, 2e-6f);
        EXPECT_NEAR(gas.velocity[0][i], .25f, 2e-6f);
        EXPECT_FLOAT_EQ(margin[i], margin[1]);
    }
}

TEST(SRHD, ColdGasRetainsPressureWhenTheUnscaledDiscriminantUnderflows) {
    using V = std::experimental::fixed_size_simd<float, 2>;
    V const rho([](auto i) { return i == 0 ? 0x1p-55f : 1.f; });
    V const p([](auto i) { return i == 0 ? 0x1p-100f : 1.f; });
    auto const u = SRHDState<V, 1>::fromPrimitive(rho, {V(0.f)}, p, 2.f);
    ASSERT_TRUE(u.sanityCheck());
    EXPECT_TRUE(std::experimental::all_of(u.interior(u)));
    auto const gas = u.primitive(2.f);
    EXPECT_FLOAT_EQ(gas.pressure[0], p[0]);
    EXPECT_FLOAT_EQ(gas.pressure[1], p[1]);
    EXPECT_FLOAT_EQ(u.margin()[0], p[0]);

    auto const cold = Gas::fromPrimitive(0x1p-500, {0., 0.}, 0x1p-600, 2.);
    ASSERT_TRUE(cold.sanityCheck());
    EXPECT_DOUBLE_EQ(cold.primitive(2.).pressure, 0x1p-600);
    EXPECT_DOUBLE_EQ(cold.margin(), 0x1p-600);
}

TEST(SRHD, ScalingPreservesDiluteGasAndUnphysicalControlMargins) {
    using State = SRHDState<float, 1>;
    constexpr float density = 0x1p-90f, pressure = 0x1p60f;
    auto const gas = State::fromPrimitive(density, {0.f}, pressure).primitive();
    EXPECT_FLOAT_EQ(gas.rho, density);
    EXPECT_FLOAT_EQ(gas.pressure, pressure);

    State control;
    control[0] = 1;
    control[1] = control[2] = 0x1p-80f;
    EXPECT_FLOAT_EQ(control.margin(), -1);
}

TEST(SRHD, HotGasRetainsDensityAcrossPressureScaling) {
    using V = std::experimental::fixed_size_simd<float, 2>;
    V const rho([](auto i) { return i == 0 ? 0x1p-120f : 1.f; });
    V const p([](auto i) { return i == 0 ? 0x1p120f : 1.f; });
    auto const u = SRHDState<V, 1>::fromPrimitive(rho, {V(.25f)}, p, 2.f);
    ASSERT_TRUE(u.sanityCheck());
    EXPECT_TRUE(std::experimental::all_of(u.interior(u)));
    auto const gas = u.primitive(2.f);
    for (int i = 0; i < 2; ++i) {
        EXPECT_NEAR(gas.rho[i] / rho[i], 1.f, 2e-6f);
        EXPECT_NEAR(gas.pressure[i] / p[i], 1.f, 2e-6f);
        EXPECT_NEAR(gas.velocity[0][i], .25f, 2e-6f);
    }
    auto hot = Gas::fromPrimitive(0x1p-1000, {0., 0.}, 0x1p1000, 2.);
    EXPECT_DOUBLE_EQ(hot.primitive(2.).rho, 0x1p-1000);
    hot[2] = 0.;
    EXPECT_THROW(hot.primitive(2.), std::domain_error);
}

TEST(SRHD, HotGammaTwoGasHasFiniteAcousticBounds) {
    double const saved = globalOptions.hydro.gamma;
    globalOptions.hydro.gamma = 2;
    auto const gas = Gas::fromPrimitive(1e-160, {0, 0}, 1);
    auto const speeds = gas.eigenvalues(0);
    using Single = SRHDState<float, 1>;
    auto const single = Single::fromPrimitive(1e-20f, {0.f}, 1.f).eigenvalues(0);
    globalOptions.hydro.gamma = saved;
    EXPECT_DOUBLE_EQ(speeds.lower(), -1.);
    EXPECT_DOUBLE_EQ(speeds.upper(), 1.);
    EXPECT_FLOAT_EQ(single.lower(), -1.f);
    EXPECT_FLOAT_EQ(single.upper(), 1.f);
}

TEST(SRHD, HlleUsesBothAcousticBoundsAndUpwindsSupersonicFlow) {
    using State = SRHDStateHLL<double, 2>;
    auto const left = State::fromPrimitive(1, {0, 0}, 1);
    auto const right = State::fromPrimitive(0.125, {0, 0}, 0.1);
    double const speed = std::sqrt(10.0 / 21.0);
    auto const f = solveRiemannProblem(left, right, 0);
    EXPECT_NEAR(f.getDensity(), 0.5 * speed * 0.875, 1e-14);
    EXPECT_NEAR(f.getMomentum(0), 0.55, 1e-14);
    EXPECT_NEAR(f.getEnergy(), 0.5 * speed * 1.35, 1e-14);
    for (double const v : {-0.9, 0.9}) {
        auto const a = State::fromPrimitive(1, {0.1, v}, 0.1);
        auto const b = State::fromPrimitive(2, {-0.1, v}, 0.2);
        auto const flux = solveRiemannProblem(a, b, 1);
        auto const expected = (v > 0 ? a : b).flux(1);
        for (int field = 0; field < State::fieldCount(); ++field) {
            EXPECT_NEAR(flux[field], expected[field], 1e-13);
        }
    }
}

TEST(SRHD, HllcResolvesDensityAndTangentialJumps) {
    using State = SRHDState<double, 3>;
    for (int dim = 0; dim < 3; ++dim) {
        for (double const speed : {-0.2, 0.0, 0.2}) {
            std::array<double, 3> vl{0.1, -0.35, 0.5}, vr{-0.7, 0.4, 0.25};
            vl[dim] = vr[dim] = speed;
            auto const left = State::fromPrimitive(1, vl, 0.5);
            auto const right = State::fromPrimitive(3, vr, 0.5);
            auto const expected = (speed >= 0 ? left : right).flux(dim);
            auto const flux = solveRiemannProblem(left, right, dim);
            for (int f = 0; f < State::fieldCount(); ++f) {
                EXPECT_NEAR(flux[f], expected[f], 2e-14);
            }
        }
    }
}

TEST(SRHD, HllcMatchesRelativisticJumpConditions) {
    using State = SRHDStateHLLC<double, 2>;
    auto const hot = State::fromPrimitive(1, {0, 0}, 1);
    auto const cold = State::fromPrimitive(0.125, {0, 0}, 0.1);
    // For this jump the outer waves are ±sqrt(10/21). Equation (18)
    // gives s = 0.399957399160526 and p* = 0.242953530669136.
    for (int sign : {-1, 1}) {
        auto const f = sign > 0 ? solveRiemannProblem(hot, cold, 0) :
                                  solveRiemannProblem(cold, hot, 0);
        EXPECT_NEAR(f[0], 0.5207333100355274, 2e-14);
        EXPECT_EQ(f[1], 0);
        EXPECT_NEAR(f.getDensity(), sign * 0.2532027644113997, 2e-14);
        EXPECT_NEAR(f.getEnergy(), sign * 0.4413206522060346, 2e-14);
    }

    // Symmetric expansion gives s = 0 and an admissible star with a
    // negative auxiliary p*. HLL would diffuse the tangential momentum.
    auto const left = State::fromPrimitive(1, {-0.8, 0.3}, 1);
    auto const right = State::fromPrimitive(1, {0.8, -0.3}, 1);
    auto const f = solveRiemannProblem(left, right, 0);
    EXPECT_NEAR(f[0], -0.574872328008885, 2e-14);
    EXPECT_NEAR(f[1], 0, 1e-14);
    EXPECT_NEAR(f.getDensity(), 0, 1e-14);
    EXPECT_NEAR(f.getEnergy(), 0, 1e-14);
}

TEST(SRHD, HllcStrongCollisionKeepsStarCheckInRange) {
    // Incoming E^2 fits, but compression would overflow the star's E^2.
    auto const check = []<typename T>(T rho, T v) {
        using State = SRHDStateHLLC<T, 1>;
        auto const a = State::fromPrimitive(rho, {v}, rho);
        auto const b = State::fromPrimitive(rho, {-v}, rho);
        std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
        auto const f = solveRiemannProblem(a, b, 0);
        EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
        T const pressure = a.flux(0)[0] + a.eigenvalues(0).upper() * a[0];
        // Fused multiply-add can leave a roundoff-sized contact speed.
        constexpr T tolerance = 8 * std::numeric_limits<T>::epsilon();
        EXPECT_NEAR(f[0] / pressure, 1, tolerance);
        EXPECT_NEAR(f.getDensity() / a.getDensity(), 0, tolerance);
        EXPECT_NEAR(f.getEnergy() / a.getEnergy(), 0, tolerance);
    };
    check(1e15f, 0.9999f);
    check(5e147, 0.999999);
}

TEST(SRHD, HllcSimdHandlesBothUpwindDirectionsAndBothStars) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    using State = SRHDStateHLLC<double, 2>;
    SRHDStateHLLC<V, 2> left, right;
    std::array<State, 4> expected;
    for (size_t lane = 0; lane < V::size(); ++lane) {
        double const sign = lane % 2 == 0 ? 1 : -1;
        double const v = sign * (lane < 2 ? 0.95 : 0.12);
        auto const l = State::fromPrimitive(1, {0.1, v}, 0.5);
        auto const r = State::fromPrimitive(2, {-0.2, v}, lane < 2 ? 0.1 : 0.5);
        expected[lane] = (v > 0 ? l : r).flux(1);
        for (int f = 0; f < State::fieldCount(); ++f) {
            left[f][lane] = l[f];
            right[f][lane] = r[f];
        }
    }
    auto const flux = solveRiemannProblem(left, right, 1);
    for (size_t lane = 0; lane < V::size(); ++lane) {
        for (int f = 0; f < State::fieldCount(); ++f) {
            EXPECT_NEAR(flux[f][lane], expected[lane][f], 2e-13);
        }
    }
}

TEST(SRHD, SimdRecoversColdHotAndHighlyBoostedGasTogether) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    std::array<double, 4> const rho{1, 0.125, 1, 2};
    std::array<double, 4> const vx{0, -0.3, 0.999999, 0.25};
    std::array<double, 4> const vy{0, 0.7, 0, -0.125};
    std::array<double, 4> const p{1e-24, 1000, 0.125, 1};
    SRHDState<V, 2> packed;
    for (size_t i = 0; i < V::size(); ++i) {
        auto const u = Gas::fromPrimitive(rho[i], {vx[i], vy[i]}, p[i]);
        for (int f = 0; f < Gas::fieldCount(); ++f) {
            packed[f][i] = u[f];
        }
    }
    ASSERT_TRUE(packed.sanityCheck());
    auto const result = packed.primitive();
    auto const waves = packed.eigenvalues(0);
    for (size_t i = 0; i < V::size(); ++i) {
        SCOPED_TRACE(i);
        double const tolerance = i == 2 ? 2e-8 : 1e-12;
        EXPECT_NEAR(result.rho[i], rho[i], tolerance * rho[i]);
        EXPECT_NEAR(result.pressure[i], p[i], tolerance * p[i]);
        EXPECT_NEAR(result.velocity[0][i], vx[i], tolerance);
        EXPECT_NEAR(result.velocity[1][i], vy[i], tolerance);
        EXPECT_GE(waves.lower()[i], -1);
        EXPECT_LE(waves.upper()[i], 1);
        EXPECT_LT(waves.lower()[i], waves.upper()[i]);
    }
}

TEST(SRHD, RejectsNonphysicalStates) {
    EXPECT_THROW(Gas::fromPrimitive(0, {0, 0}, 1), std::domain_error);
    EXPECT_THROW(Gas::fromPrimitive(1, {0, 0}, -1), std::domain_error);
    EXPECT_THROW(Gas::fromPrimitive(1, {1, 0}, 1), std::domain_error);
    EXPECT_THROW(Gas::fromPrimitive(1, {0.8, -0.8}, 1), std::domain_error);
    auto u = Gas::fromPrimitive(1, {0, 0}, 1);
    u[0] = 2;
    EXPECT_TRUE(u.sanityCheck());
    u[1] = 2;
    EXPECT_FALSE(u.sanityCheck());
}

TEST(SRHD, GreshoPressureBalancesRelativisticRotation) {
    double constexpr h = 1e-6;
    for (double const r : {0.1, 0.3, 0.45}) {
        auto const state = problems::srhdGresho({0.5 + r, 0.5});
        auto const gas = state.primitive();
        double const left = problems::srhdGresho({0.5 + r - h, 0.5}).getPressure();
        double const right = problems::srhdGresho({0.5 + r + h, 0.5}).getPressure();
        EXPECT_NEAR(gas.rho, 1.0, 1e-13);
        EXPECT_NEAR(gas.velocity[0], 0, 1e-14);
        EXPECT_NEAR((right - left) / (2 * h), state[1] * gas.velocity[1] / r, 2e-8);
    }
}

TEST(SRHD, LimiterRepairsMomentumWithoutChangingMeans) {
    using State = SRHDState<double, 1>;
    HyperSubgrid<double, 1, 9, 2, Rk2Stage2<double>, SRHDState> grid;
    auto const mean = State::fromPrimitive(1, {0}, 0.25);
    grid.initialize([&](auto const &) { return mean; });
    grid.beginStep();
    auto &cells = grid.prepareStage(0);
    cells[0][1][0] = 2;
    cells[1][1][0] = 0.1;
    cells[0][1][1] = 0.125;
    grid.enforceRealizability();
    EXPECT_GT(cells[0][1][0], 0);
    EXPECT_LT(cells[0][1][0], 2);
    EXPECT_NEAR(cells[1][1][0], cells[0][1][0] * 0.05, 1e-15);
    EXPECT_DOUBLE_EQ(cells[0][1][1], 0.125);
    for (int sign : {-1, 1}) {
        State edge;
        for (int f = 0; f < State::fieldCount(); ++f) {
            EXPECT_NEAR(cells[f][0][0], mean[f], 1e-15);
            edge[f] = cells[f][0][0] + sign * cells[f][1][0];
        }
        EXPECT_TRUE(edge.sanityCheck());
    }
    cells[0][0][8] = 10;
    EXPECT_THROW(grid.enforceRealizability(), std::runtime_error);
}

// A periodic density wave at uniform pressure and velocity is an exact
// contact solution (Cai, Qiu & Wu, 2024, Example 5.2).
void checkAdvectedContact() {
    constexpr int width = 33;    // Include a scalar tail after the SIMD packs.
    constexpr double speed = 0.85;
    constexpr double end = 0.125;
    constexpr double pi = std::numbers::pi;
    using State = SRHDState<double, 1>;
    HyperSubgrid<double, 1, width, 3, Rk3Stage3<double>, SRHDState> grid;
    grid.initialize([](auto const &x) {
        return State::fromPrimitive(1 + 0.2 * std::sin(2 * pi * x[0]), {speed}, 0.125);
    });
    grid.applyLimiter();
    auto const &cells = grid.state();
    std::array<double, State::fieldCount()> initial;
    for (int f = 0; f < State::fieldCount(); ++f) {
        initial[f] = cells[f][0].sum();
    }
    double time = 0;
    while (time < end) {
        time += grid.advanceHydro(time, end);
    }
    for (int f = 0; f < State::fieldCount(); ++f) {
        EXPECT_NEAR(cells[f][0].sum(), initial[f], 2e-13 * initial[f]);
    }
    double const amplitude = 0.2 * std::sin(pi / width) / (pi / width);
    double error = 0;
    for (int i = 0; i < width; ++i) {
        State u;
        for (int f = 0; f < State::fieldCount(); ++f) {
            u[f] = cells[f][0][i];
        }
        ASSERT_TRUE(u.sanityCheck());
        auto const w = u.primitive();
        EXPECT_NEAR(w.velocity[0], speed, 1e-10);
        EXPECT_NEAR(w.pressure, 0.125, 1e-10);
        double const phase = 2 * pi * ((i + 0.5) / width - speed * end);
        error += std::abs(w.rho - (1 + amplitude * std::sin(phase)));
    }
    EXPECT_LT(error / width, 0.003);
}

// Exact star states from the rarefaction invariant and Taub adiabat
// (Rezzolla & Zanotti 2001, shock-rarefaction case). At t=0.2 the
// periodic image is still separated from the two plateaus sampled here.
template <template <typename, int> typename Model>
void checkRelativisticSod() {
    constexpr int width = 128;
    constexpr double end = 0.2;
    using State = Model<double, 1>;
    HyperSubgrid<double, 1, width, 3, Rk3Stage3<double>, Model> grid;
    grid.initialize([](auto const &x) {
        return x[0] < 0.5 ? State::fromPrimitive(1, {0}, 1) :
                            State::fromPrimitive(0.125, {0}, 0.1);
    });
    grid.applyLimiter();
    double time = 0;
    while (time < end) {
        time += grid.advanceHydro(time, end);
    }
    for (int const i : {65, 80}) {
        State u;
        for (int f = 0; f < State::fieldCount(); ++f) {
            u[f] = grid.state()[f][0][i];
        }
        auto const gas = u.primitive();
        EXPECT_NEAR(gas.velocity[0], 0.4370650403, 0.01);
        EXPECT_NEAR(gas.pressure, 0.3089099552, 0.01);
        EXPECT_NEAR(gas.rho, i == 65 ? 0.4941959053 : 0.2412236886, 0.02);
    }
}

TEST(SRHD, PeriodicDgConservesContactAndResolvesSod) {
    char name[] = "srhd_test";
    char binding[] = "--hpx:use-process-mask";
    char *argv[] = {name, binding, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char **) {
        checkAdvectedContact();
        checkRelativisticSod<SRHDStateHLL>();
        checkRelativisticSod<SRHDStateHLLC>();
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

}    // namespace
