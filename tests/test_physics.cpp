// Regression tests for Euler, radiation transport and the Sod reference solution.
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>
#include <valarray>

#include <gtest/gtest.h>

#include "box.hpp"
#include "constants.hpp"
#include "euler_state.hpp"
#include "mms_problem.hpp"
#include "radiation.hpp"
#include "radiation_exchange.hpp"
#include "radiation_state.hpp"
#include "simd.hpp"
#include "sod_shock_tube.hpp"
#include "transverse_shocks.hpp"
#include "util.hpp"

namespace {

TEST(Euler, CopiesOwnMomentumAndRejectNonphysicalStates) {
    EulerState<double, 2> state(0.0);
    state.setDensity(1);
    state.setMomentum({1.0, -2.0});
    state.setEnergy(3);
    state.setTau(1);
    auto copy = state;
    copy.setMomentum(0, 2.0);
    EXPECT_EQ(state.getMomentum(), (std::array<double, 2>{1.0, -2.0}));
    EXPECT_TRUE(state.sanityCheck());
    EXPECT_TRUE(copy.sanityCheck());
    copy.setTau(0);
    EXPECT_FALSE(copy.sanityCheck());
    state.setDensity(-1);
    EXPECT_FALSE(state.sanityCheck());
}

TEST(Euler, StationaryEnergyFluxSurvivesAnOutOfRangeEnthalpySum) {
    EulerState<double, 1> gas;
    gas.setDensity(0x1.8p1023);
    gas.setEnergy(0x1.8p1023);
    gas.setTau(gas.entropyTracer(gas.getEnergy()));
    std::feclearexcept(FE_INVALID | FE_OVERFLOW);
    auto const flux = gas.flux(0);
    EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW), 0);
    EXPECT_EQ(flux.getEnergy(), 0.);
    EXPECT_EQ(flux[0], gas.getPressure());
}

TEST(Euler, LargeEqualStatesHaveTheirPhysicalLlfFlux) {
    EulerState<double, 1, RiemannSolver::llf> gas;
    gas[0] = gas[1] = gas[2] = 0x1p1023;
    gas.setTau(gas.entropyTracer(0x1p1022));
    auto const physical = gas.flux(0);
    std::feclearexcept(FE_INVALID | FE_OVERFLOW);
    auto const flux = solveRiemannProblem(gas, gas, 0);
    EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW), 0);
    for (int f = 0; f < gas.fieldCount(); ++f)
        EXPECT_EQ(flux[f], physical[f]);
}

TEST(Euler, SmallSoundSpeedDoesNotCollapseTheHllFan) {
    EulerState<double, 1, RiemannSolver::hll> gas;
    gas.setDensity(0x1p600);
    gas.setEnergy(0x1p-600);
    gas.setTau(gas.entropyTracer(gas.getEnergy()));
    double speed;
    auto const physical = gas.fluxAndSpeed(0, speed);
    EXPECT_GT(speed, 0.);
    EXPECT_EQ(gas.acoustics().sound, speed);
    auto const flux = solveRiemannProblem(gas, gas, 0);
    for (int f = 0; f < gas.fieldCount(); ++f)
        EXPECT_DOUBLE_EQ(flux[f], physical[f]);
}

TEST(Euler, ObliqueFluxIncludesPressureAndTransverseMomentum) {
    EulerState<double, 2> state;
    state.setDensity(2.0);
    state.setMomentum({4.0, -2.0});
    state.setEnergy(8.0);
    auto const flux = state.flux(1);
    EXPECT_DOUBLE_EQ(flux.getDensity(), -2.0);
    EXPECT_DOUBLE_EQ(flux.getMomentum(0), -4.0);
    EXPECT_DOUBLE_EQ(flux.getMomentum(1), 4.0);
    EXPECT_DOUBLE_EQ(flux.getEnergy(), -10.0);
}

TEST(Euler, WaveSpeedsFollowEigenvectorColumnOrder) {
    EulerState<double, 3> state;
    state.setDensity(2.0);
    state.setMomentum({4.0, -2.0, 1.0});
    state.setEnergy(8.25);
    for (int n = 0; n < 3; ++n) {
        auto const speeds = state.eigenvalues(n);
        auto const system = state.eigenSystem(n);
        auto const velocity = state.getMomentum(n) / state.getDensity();
        for (int k = 0; k < state.fieldCount(); ++k) {
            EXPECT_DOUBLE_EQ(speeds[k], system.speeds[k]);
        }
        EXPECT_DOUBLE_EQ(speeds.front(), velocity - std::sqrt(5.0 / 3.0));
        EXPECT_DOUBLE_EQ(speeds.back(), velocity + std::sqrt(5.0 / 3.0));
        for (int k = 1; k < state.fieldCount() - 1; ++k) {
            EXPECT_DOUBLE_EQ(speeds[k], velocity);
            decltype(state)::BaseType wave{};
            wave[k] = 1.0;
            auto const jump = system.char2con(wave);
            EXPECT_DOUBLE_EQ(jump.getDensity(), k == 3 ? 1.0 : 0.0);
        }
    }
}

template <RiemannSolver solver>
void checkUniformFlux() {
    EulerState<double, 2, solver> state;
    state.setDensity(1.0);
    state.setMomentum({-0.5, 0.25});
    state.setEnergy(2.0);
    for (int d = 0; d < 2; ++d) {
        auto const physical = state.flux(d);
        auto const numerical = solveRiemannProblem(state, state, d);
        for (int k = 0; k < state.fieldCount(); ++k) {
            EXPECT_NEAR(numerical[k], physical[k], 1e-14);
        }
    }
}

TEST(Euler, RiemannSolversReproduceUniformFlux) {
    checkUniformFlux<RiemannSolver::llf>();
    checkUniformFlux<RiemannSolver::hll>();
    checkUniformFlux<RiemannSolver::hllc>();
}

TEST(Euler, PressureAndUpdateSwitchesAreIndependent) {
    using Gas = EulerState<double, 1>;
    Gas const gas({2.0, 1.0, 4.0, 1.0});
    EXPECT_DOUBLE_EQ(gas.getPressure(), 2 * Gas::kGammaMinusOne);
    EXPECT_NEAR(gas.synchronizedTau(4.0), std::pow(2.0, 0.6), 1e-15);
    EXPECT_EQ(gas.synchronizedTau(20.0), 1.0);

    auto const saved = getOptions();
    globalOptions.hydro.dualEnergy.pressureSwitch = 0.5;
    EXPECT_EQ(gas.getPressure(), Gas::kGammaMinusOne);
    EXPECT_NEAR(gas.synchronizedTau(4.0), std::pow(2.0, 0.6), 1e-15);
    globalOptions.hydro.dualEnergy.updateSwitch = 0.5;
    EXPECT_EQ(gas.synchronizedTau(4.0), 1.0);
    globalOptions = saved;
}

TEST(Euler, UnresolvedThermalEnergyUsesTracerButTransportsConservedEnergy) {
    using Gas = EulerStateHLLC<double, 2>;
    Gas const gas({64.0, 1.0, 1.0, 2048.0, 2.0});
    double const pressure = (2.0 / 3) * std::pow(2.0, 5.0 / 3);
    EXPECT_TRUE(gas.sanityCheck());
    EXPECT_NEAR(gas.getPressure(), pressure, 1e-14);
    EXPECT_NEAR(gas.eigenvalues(1).upper(), 1 + std::sqrt(5 * pressure / 3), 1e-14);
    auto const flux = solveRiemannProblem(gas, gas, 1);
    EXPECT_NEAR(flux.getMomentum(1), 1 + pressure, 1e-14);
    EXPECT_NEAR(flux.getEnergy(), 2048 + pressure, 1e-12);
    EXPECT_NEAR(flux.getTau(), 2, 1e-14);
    EXPECT_EQ(gas.synchronizedTau(2048.0), gas.getTau());
    auto node = gas;
    node.setTau(-1.0);
    EXPECT_FALSE(node.sanityCheck());
    double const theta = findPositivityPreservingTheta(gas, node);
    EXPECT_GT(theta, 0.66);
    EXPECT_GT(gas.getTau() + theta * (node.getTau() - gas.getTau()), 0.0);
}

TEST(Euler, ColdLimiterIgnoresCancellationInEnergyResidual) {
    using Gas = EulerState<double, 1>;
    Gas mean({64.0, 1.0, 2048.0 + 1e-8, 0.0});
    EXPECT_FALSE(mean.sanityCheck());
    mean.setTau(1.0);
    auto node = mean;
    node.setMomentum(0, 64.0 + 1e-8);
    EXPECT_TRUE(mean.sanityCheck());
    EXPECT_EQ(findPositivityPreservingTheta(mean, node), 1.0);
    node.setEnergy(-mean.getEnergy());
    EXPECT_LT(findPositivityPreservingTheta(mean, node), 0.5);
}

TEST(Euler, HllcPreservesStationaryContact) {
    EulerStateHLLC<double, 1> left(0.0);
    left.setDensity(2.0);
    left.setEnergy(1.5);
    auto right = left;
    right.setDensity(0.5);
    auto const flux = solveRiemannProblem(left, right, 0);
    EXPECT_EQ(flux.getDensity(), 0.0);
    EXPECT_EQ(flux.getEnergy(), 0.0);
    EXPECT_DOUBLE_EQ(flux.getMomentum(0), 1.0);
}

TEST(Euler, HllcResolvesDiluteStarPressureAndNegativeStarFallback) {
    using Gas = EulerStateHLLC<double, 1>;
    // Unit sound speeds. In the dilute limit S_L = -1, S_R = v + 1,
    // S_* = v - 0.6 and p_* / delta = 1.2 - v.
    constexpr double delta = 1.e-24;
    for (double sign : {1., -1.}) {
        Gas const thin({0., delta, .9 * delta, delta});
        for (double v : {1., 5.}) {
            Gas const dense({sign * v, 1., .9 + .5 * v * v, 1.});
            auto const f = sign > 0 ? solveRiemannProblem(thin, dense, 0) :
                                      solveRiemannProblem(dense, thin, 0);
            if (v == 1.) {
                EXPECT_NEAR(sign * f.getDensity() / delta, 2. / 7., 1.e-11);
                EXPECT_NEAR(f.getMomentum(0) / delta, 11. / 35., 1.e-11);
                EXPECT_NEAR(sign * f.getEnergy() / delta, 11. / 35., 1.e-11);
            } else {
                // Negative star pressure must still select HLLE.
                EXPECT_NEAR(sign * f.getDensity(), -1. / 7., 1.e-11);
                EXPECT_NEAR(f.getMomentum(0), -4.4 / 7., 1.e-11);
                EXPECT_NEAR(sign * f.getEnergy(), -10.4 / 7., 1.e-11);
            }
        }
    }
}

TEST(Euler, HllcUsesEinfeldtBoundsForSod) {
    EulerStateHLLC<double, 1> left(0.0);
    left.setDensity(1.0);
    left.setEnergy(1.5);
    left.setTau(1.25);
    auto right = left;
    right.setDensity(0.125);
    right.setEnergy(0.15);
    right.setTau(0.25);

    // At rest the left bound is local and the right bound is the Roe sound speed.
    double const sL = -std::sqrt(5.0 / 3.0);
    double const weight = std::sqrt(0.125);
    double const sR = std::sqrt((5.0 + 4.0 * weight) / (3.0 * (1.0 + weight)));
    double const contact = -0.9 / (sL - 0.125 * sR);
    double const pressure = 1.0 + sL * contact;
    double const mass = sL * contact / (sL - contact);
    auto const flux = solveRiemannProblem(left, right, 0);
    EXPECT_NEAR(flux.getDensity(), mass, 1e-14);
    EXPECT_NEAR(flux.getTau(), 1.25 * mass, 1e-14);
    EXPECT_NEAR(flux.getMomentum(0), pressure + contact * mass, 1e-14);
    EXPECT_NEAR(flux.getEnergy(), (1.5 + pressure) * mass, 1e-14);

    auto const mirror = solveRiemannProblem(right, left, 0);
    EXPECT_NEAR(mirror.getDensity(), -mass, 1e-14);
    EXPECT_NEAR(mirror.getTau(), -1.25 * mass, 1e-14);
    EXPECT_NEAR(mirror.getMomentum(0), flux.getMomentum(0), 1e-14);
    EXPECT_NEAR(mirror.getEnergy(), -flux.getEnergy(), 1e-14);
}

template <typename T, int dimensions, RiemannSolver solver>
void forEachEulerPair(size_t count, auto makeState, auto body) {
    constexpr int kFields = EulerState<T, dimensions, solver>::fieldCount();
    auto left = repeat<kFields>(std::valarray<T>(count));
    auto right = left;
    for (size_t i = 0; i < count; ++i) {
        cell_simd::store(left, i, makeState(i, true));
        cell_simd::store(right, i, makeState(i, false));
    }
    forEachSimd<T>(Box<1, size_t>(count), [&]<typename V>(auto const& point) {
        using State = EulerState<V, dimensions, solver>;
        size_t const i = point[0];
        State const l(cell_simd::load<V>(left, i));
        State const r(cell_simd::load<V>(right, i));
        body(i, l, r);
    });
}

template <typename T>
void checkHlleFallback(T scale) {
    constexpr size_t kCount = std::experimental::native_simd<T>::size() + 1;
    // Alternate a strong expansion with a stationary contact, ending on a scalar expansion.
    auto const makeState = [scale](size_t i, bool left) {
        EulerStateHLLC<T, 2> state(T(0));
        if (i % 2 == 0) {
            state.setMomentum({left ? T(0) : 8 * scale, left ? -scale : scale});
            state.setDensity(T(1));
            state.setEnergy((left ? 2 : 34) * scale * scale);
        } else {
            state.setDensity(left ? T(2) : T(0.5));
            state.setEnergy(T(1.5));
        }
        return state;
    };
    auto flux = repeat<EulerStateHLLC<T, 2>::fieldCount()>(std::valarray<T>(kCount));
    std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
    forEachEulerPair<T, 2, RiemannSolver::hllc>(
        kCount, makeState, [&](size_t i, auto const& left, auto const& right) {
            cell_simd::store(flux, i, solveRiemannProblem(left, right, 1));
        });
    EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);

    // In units of scale the Roe bounds are ±sqrt(22/3). Only HLLE transports shear here.
    T const speed = std::sqrt(T(22) / T(3));
    T const tol = 64 * std::numeric_limits<T>::epsilon();
    for (size_t i = 0; i < kCount; ++i) {
        T const delta = i % 2 == 0 ? T(1) - speed : T(0);
        T const v = i % 2 == 0 ? scale : T(1);
        auto const f = EulerStateHLLC<T, 2>(cell_simd::load<T>(flux, i));
        EXPECT_NEAR(f.getDensity() / v, 0, tol);
        EXPECT_NEAR(f.getMomentum(0) / (v * v), 4 * delta, 4 * tol);
        EXPECT_NEAR(f.getMomentum(1) / (v * v), 1 + delta, tol);
        EXPECT_NEAR(f.getEnergy() / (v * v * v), 16 * delta, 16 * tol);
    }
}

TEST(Euler, HllPreservesUniformFluxAtHighPressure) {
    using Gas = EulerStateHLL<float, 1>;
    float const energy = 0x1p90f;
    Gas const gas({0.f, 1.f, energy, Gas::entropyTracer(energy)});
    auto const flux = solveRiemannProblem(gas, gas, 0);
    EXPECT_FLOAT_EQ(flux.getMomentum(0), gas.getPressure());
    EXPECT_EQ(flux.getEnergy(), 0);
}

TEST(Euler, HllcFallsBackToHllePerFaceIncludingTail) {
    checkHlleFallback(1.0);
    checkHlleFallback(1.0f);
    checkHlleFallback(0x1p32f);    // The unnormalized HLLE numerator would overflow.
}

TEST(Euler, HllcDetectsACompressionSpreadOverTwoInterfaces) {
    // A pressure rise of 1.42^2 exceeds two even though neither pair does.
    // Reverse the pressure gradient without reversing the compression.
    EXPECT_FALSE(strongPressureJump(1., 1.42));
    EXPECT_TRUE(strongPressureJump(1., 1.42 * 1.42));
    constexpr size_t width = 4;
    for (bool reverse : {false, true}) {
        for (double const ratio : {1.41, 1.42}) {
            std::array<double, width * width> pressure;
            for (size_t i = 0; i < pressure.size(); ++i) {
                size_t const j = reverse ? width - 1 - i / width : i / width;
                pressure[i] = j == 0 ? 1 : j == 1 ? ratio : ratio * ratio;
            }
            TransverseShocks<2> shocks;
            for (double const drop : {0.2, 0.01}) {
                shocks.detect(width, pressure.size(), pressure,
                    [drop](size_t i, int d) { return d == 0 ? -drop * (i / width) : 0.; },
                    [&](size_t i) { return std::sqrt(pressure[i]); });
                bool const active = ratio > std::sqrt(2.) && drop == 0.2;
                EXPECT_EQ(shocks.face<double>(width, 1), active);
                EXPECT_FALSE(shocks.face<double>(width, 0));
            }
        }
    }
}

TEST(Euler, HllcTransverseShockStencilWrapsAndResets) {
    constexpr size_t width = 5;
    constexpr Box<3, size_t> cells(width);
    constexpr auto stride = cells.strides();
    std::array<double, cells.volume()> pressure;
    pressure.fill(1.0);
    pressure[0] = 8.0;
    TransverseShocks<3> shocks;
    auto const sound = [&](size_t i) { return std::sqrt(pressure[i]); };
    for (int d = 0; d < 3; ++d) {
        // Only the incoming jump on axis d is compressive. All other
        // pressure jumps describe expansion or stationary gas.
        shocks.detect(width, cells.volume(), pressure,
            [d](size_t i, int axis) { return i == 0 && axis == d ? -1.0 : 0.0; }, sound);
        for (int a = 0; a < 3; ++a) {
            size_t const last = (width - 1) * stride[a];
            EXPECT_EQ(shocks.face<double>(0, a), a != d);
            EXPECT_EQ(shocks.face<double>(last, a), a != d);
            EXPECT_EQ(shocks.face<double>(0, a, 0), a != d);
            EXPECT_FALSE(shocks.face<double>(last, a, 0));
            EXPECT_EQ(shocks.face<double>(0, a, -1), a != d);
            EXPECT_EQ(shocks.face<double>((width - 1) * stride[d], a), a != d);
            EXPECT_FALSE(shocks.face<double>(2 * stride[a], a));
        }
    }
    for (double const drop : {0., std::numeric_limits<double>::epsilon(), 0.1}) {
        shocks.detect(width, cells.volume(), pressure,
            [drop](size_t i, int) { return i == 0 ? 1. - drop : 1.; }, sound);
        EXPECT_FALSE(shocks.face<double>(0, 0));
    }
}

TEST(Euler, HllcKeepsTheSameFluxBranchAcrossRigidRotation) {
    using Gas = EulerStateHLLC<double, 3>;
    // Along x, rigid rotation changes tangential velocity only. A steep
    // pressure gradient used to switch to HLLE for a one-ulp difference.
    Gas const left({0.25, -0.125, 0, 1, 1.5390625, 1});
    Gas const right({0.5, 0.25, 0, 2, 4.578125, 2});
    auto const reference = solveRiemannProblem(left, right, 0);
    for (double const toward : {0., 1.}) {
        auto gas = left;
        gas[0] = std::nextafter(left[0], toward);
        auto const flux = solveRiemannProblem(gas, right, 0);
        for (int f = 0; f < Gas::kFields; ++f) {
            EXPECT_NEAR(flux[f], reference[f], 1e-14);
        }
    }
}

TEST(Euler, HllcCompressionUsesLocalSoundSpeedPerLane) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    for (double const scale : {0x1p-40, 1., 0x1p40}) {
        V const speed([=](auto i) { return (int(i) - 1) * 0.1 * scale; });
        auto const mask = strongCompression(speed, V(0), V(scale), V(2 * scale));
        for (size_t i = 0; i < V::size(); ++i) {
            EXPECT_EQ(mask[i], i == 3);
        }
    }
}

TEST(Euler, HllcBoundsBothAcousticConesAtNormalShock) {
    using Gas = EulerStateHLLC<double, 2>;
    // Unit densities, normal velocities (1,0), pressures (0.6,1.8).
    // The two acoustic cones widen the bounds to (-sqrt(3), 2).
    Gas const left({1, 0, 1, 1.4, 1});
    Gas const right({0, 0, 1, 2.7, 1});
    auto const flux = solveRiemannProblem(left, right, 0);
    EXPECT_NEAR(flux.getDensity(), 2 / (2 + std::sqrt(3.0)), 1e-14);
}

TEST(Euler, HllcBlendsCompleteNormalShockFlux) {
    using Line = EulerStateHLLC<double, 1>;
    using Gas = EulerStateHLLC<double, 2>;
    using Hll = EulerStateHLL<double, 2>;
    // Unit densities and normal velocities (1,0) give sound speeds (1,sqrt(Q)).
    // The widened bounds (-sqrt(Q),2) coincide with HLL for these states.
    for (int i = -2; i <= 2; ++i) {
        double const ratio = 2 + 0.01 * i;
        double const weight = 0.5 + 0.25 * i;
        Gas left({0.5, 1, 1, 1.525, 1});
        Gas const right({0.5, 0, 1, 0.9 * ratio + 0.125, 2});
        // Lift unmodified 1D HLLC into a flow with tangential velocity 0.5.
        auto const line = solveRiemannProblem(
            Line({1, 1, 1.4, 1}), Line({0, 1, 0.9 * ratio, 2}), 0);
        double const mass = line.getDensity();
        Gas const off({0.5 * mass, line.getMomentum(0), mass, line.getEnergy() + 0.125 * mass,
            line.getTau()});
        auto const on = solveRiemannProblem(Hll(left), Hll(right), 1);
        auto const flux = solveRiemannProblem(left, right, 1);
        left.setMomentum(1, -1);
        auto const mirror = solveRiemannProblem(right, left, 1);
        for (int k = 0; k < Gas::fieldCount(); ++k) {
            double const expected = (1 - weight) * off[k] + weight * on[k];
            EXPECT_NEAR(flux[k], expected, 2e-13);
            EXPECT_NEAR(mirror[k], k == 1 ? expected : -expected, 2e-13);
        }
    }
}

TEST(Euler, HllcNormalTransitionRespectsCompressionAndLaneMasks) {
    using V = std::experimental::fixed_size_simd<double, 6>;
    using Gas = EulerStateHLLC<double, 2>;
    using Packed = EulerStateHLLC<V, 2>;
    // Two blends, an expansion, a stationary jump and two weak compressions.
    // The last two exceed 0.06 aL but fall below 0.06 aR both inside and above the band.
    constexpr std::array<double, V::size()> speed{1, 1, -1, 0, 0.07, 0.07};
    constexpr std::array<double, V::size()> ratio{1.99, 2, 2.01, 3, 2, 3};
    Packed left, right;
    std::array<Gas, V::size()> reference;
    for (size_t i = 0; i < V::size(); ++i) {
        Gas const l({speed[i], 0, 1, 0.9 + 0.5 * speed[i] * speed[i], 1});
        Gas const r({0, 0, 1, 0.9 * ratio[i], 2});
        for (int k = 0; k < Gas::fieldCount(); ++k) {
            left[k][i] = l[k];
            right[k][i] = r[k];
        }
        if (i < 2) {
            reference[i] = solveRiemannProblem(l, r, 0, i == 1);
        } else {
            using Line = EulerStateHLLC<double, 1>;
            auto const f = solveRiemannProblem(Line({speed[i], 1, l.getEnergy(), 1}),
                Line({0, 1, r.getEnergy(), 2}), 0);
            reference[i] = Gas({f[0], 0, f[1], f[2], f[3]});
        }
    }
    V const lane([](auto i) { return int(i); });
    auto const flux = solveRiemannProblem(left, right, 0, lane == 1.0);
    for (size_t i = 0; i < V::size(); ++i) {
        for (int k = 0; k < Gas::fieldCount(); ++k) {
            EXPECT_NEAR(flux[k][i], reference[i][k], 2e-13);
        }
    }
}

TEST(Euler, HllcShockMaskIsLocalToEachLane) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    using Gas = EulerStateHLLC<V, 2>;
    Gas left, right;
    left.setDensity(V(1));
    right.setDensity(V(4));
    left.setEnergy(V(1.5));
    right.setEnergy(V(1.5));
    left.setTau(V(1));
    right.setTau(V(2));
    V const selected([](auto i) { return int(i) % 2; });
    auto const flux = solveRiemannProblem(left, right, 1, selected > 0.0);
    // A pressure-equilibrated contact has zero HLLC mass flux. With
    // Einfeldt bounds (-a, a/sqrt(2)) the HLLE jump weight is -a/(1+sqrt(2)).
    double const weight = -std::sqrt(Gas::kGamma) / (1 + std::sqrt(2.0));
    for (size_t i = 0; i < V::size(); ++i) {
        EXPECT_NEAR(flux.getDensity()[i], 3 * weight * selected[i], 1e-14);
        EXPECT_NEAR(flux.getTau()[i], weight * selected[i], 1e-14);
        EXPECT_NEAR(flux.getMomentum(1)[i], 1, 1e-14);
    }
}

TEST(Euler, SymmetricCollisionHasNoMassOrEnergyFlux) {
    constexpr size_t kCount = std::experimental::native_simd<double>::size() + 1;
    auto const makeState = [](size_t, bool left) {
        EulerStateHLLC<double, 1> state(1.0);
        state.setEnergy(2.0);
        state.setMomentum(0, left ? 1.0 : -1.0);
        return state;
    };
    forEachEulerPair<double, 1, RiemannSolver::hllc>(
        kCount, makeState, [](size_t, auto const& left, auto const& right) {
            using std::abs;
            using std::experimental::all_of;
            auto const flux = solveRiemannProblem(left, right, 0);
            EXPECT_TRUE(all_of(abs(flux.getDensity()) <= 1e-14));
            EXPECT_TRUE(all_of(abs(flux.getEnergy()) <= 1e-14));
            EXPECT_TRUE(all_of(flux.getMomentum(0) > 2.0));
        });
}

TEST(Euler, TracerSuppliesPressureAcrossTheSwitch) {
    EulerState<double, 1> const mean({0, 1, 1, 1});
    auto node = mean;
    node.setMomentum(0, 2);
    EXPECT_EQ(findPositivityPreservingTheta(mean, node), 1);
    EXPECT_LT(node.energyResidual(1), 0);
    EXPECT_GT(node.getPressure(), 0);
    node.setEnergy(-1);
    node.setMomentum(0, 0);
    double const theta = findPositivityPreservingTheta(mean, node);
    EXPECT_LT(theta, 0.5);
    EXPECT_TRUE((mean + theta * (node - mean)).sanityCheck());
}

template <typename T>
void checkPositiveTheta() {
    using Gas = EulerState<T, 1>;
    constexpr size_t kCount = 4 * std::experimental::native_simd<T>::size() + 1;
    T const margin = std::sqrt(std::numeric_limits<T>::epsilon());
    auto const makeState = [=](size_t i, bool mean) {
        Gas state(T(1));
        if (!mean) {
            switch (i % 4) {
            case 0: state.setDensity(T(-1)); break;
            case 1: state.setEnergy(T(0)); break;
            case 2: state.setTau(margin / 2); break;
            case 3: state.setEnergy(T(1e20)); break;
            }
        }
        return state;
    };
    std::valarray<T> theta(kCount);
    std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
    forEachEulerPair<T, 1, RiemannSolver::llf>(
        kCount, makeState, [&](size_t i, auto const &mean, auto const &node) {
            cell_simd::store(theta, i, findPositivityPreservingTheta(mean, node));
        });
    EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
    std::array<T, 4> const expected{
        (1 - margin) / 2, 1 - margin, (1 - margin) / (1 - margin / 2), 1};
    for (size_t i = 0; i < kCount; ++i) {
        EXPECT_EQ(theta[i], expected[i % 4]);
        auto const mean = makeState(i, true);
        EXPECT_TRUE((mean + theta[i] * (makeState(i, false) - mean)).sanityCheck());
    }
}

TEST(Euler, LimiterTreatsLanesIndependently) {
    checkPositiveTheta<float>();
    checkPositiveTheta<double>();
}

template <typename T, RiemannSolver solver>
void checkEulerBatch() {
    using State = EulerState<T, 2, solver>;
    constexpr size_t kCount = 2 * std::experimental::native_simd<T>::size() + 1;
    auto const makeState = [](size_t i, bool left) {
        constexpr std::array<T, 4> kSpeeds{-3, 0.25, 3, -0.25};
        T const u = kSpeeds[i % kSpeeds.size()];
        T const v = left ? T(-0.125) : T(0.25);
        T const rho = left ? T(1.25) : T(0.875);
        State state;
        state.setDensity(rho);
        state.setTau(left ? T(1.5) : T(0.75));
        if (i == 0) {
            state.setMomentum({T(-0.0), T(0.0)});
            state.setEnergy(T(1.5));
            return state;
        }
        state.setMomentum({rho * u, rho * v});
        T const internal = i % 3 == 1 ? T(0) : (left ? T(1.5) : T(1.25));
        state.setEnergy(internal + T(0.5) * rho * (u * u + v * v));
        return state;
    };
    auto const check = [](T actual, T expected) {
        EXPECT_NEAR(
            actual, expected, 64 * std::numeric_limits<T>::epsilon() * (T(1) + std::abs(expected)));
    };
    auto const checkPair = [&](size_t start, auto left, auto const& right) {
        using V = typename decltype(left)::value_type;
        constexpr bool kPacked = std::experimental::is_simd_v<V>;
        constexpr size_t kWidth = kPacked ? std::experimental::native_simd<T>::size() : 1;
        EXPECT_TRUE(left.sanityCheck());
        for (int dim = 0; dim < 2; ++dim) {
            auto const numerical = solveRiemannProblem(left, right, dim);
            auto const physical = left.flux(dim);
            auto const speeds = left.eigenvalues(dim);
            auto const system = left.eigenSystem(dim);
            for (int k = 1; k < State::fieldCount(); ++k) {
                EXPECT_TRUE(std::experimental::all_of(speeds[k - 1] <= speeds[k]));
            }
            auto const amplitudes = system.con2char(right - left);
            for (size_t lane = 0; lane < kWidth; ++lane) {
                auto const get = [lane](V const& value) {
                    if constexpr (kPacked) {
                        return value[lane];
                    } else {
                        return value;
                    }
                };
                size_t const i = start + lane;
                if (solver == RiemannSolver::hllc && i == 0) {
                    EXPECT_EQ(get(numerical.getDensity()), T(0));
                    EXPECT_EQ(get(numerical.getEnergy()), T(0));
                    check(get(numerical.getMomentum(dim)), T(1));
                }
                auto const l = makeState(i, true);
                auto const r = makeState(i, false);
                auto const reference = solveRiemannProblem(l, r, dim);
                auto const flux = l.flux(dim);
                auto const eigenvalues = l.eigenvalues(dim);
                auto const eigensystem = l.eigenSystem(dim);
                auto const expected = eigensystem.con2char(r - l);
                for (int f = 0; f < State::fieldCount(); ++f) {
                    check(get(numerical[f]), reference[f]);
                    check(get(physical[f]), flux[f]);
                    check(get(speeds[f]), eigenvalues[f]);
                    check(get(system.speeds[f]), eigensystem.speeds[f]);
                    check(get(amplitudes[f]), expected[f]);
                    auto basis = repeat<State::fieldCount()>(V(0));
                    basis[f] = V(1);
                    typename State::BaseType unit{};
                    unit[f] = T(1);
                    auto const column = system.char2con(basis);
                    auto const scalar = eigensystem.char2con(unit);
                    for (int k = 0; k < State::fieldCount(); ++k) {
                        check(get(column[k]), scalar[k]);
                    }
                }
            }
        }
        if constexpr (kPacked) {
            left[2][kWidth - 1] = T(-1);
        } else {
            left.setDensity(T(-1));
        }
        EXPECT_FALSE(left.sanityCheck());
    };
    forEachEulerPair<T, 2, solver>(kCount, makeState, checkPair);
}

TEST(Euler, MixedSubsonicAndSupersonicBatchesMatchScalarIncludingTail) {
    checkEulerBatch<double, RiemannSolver::llf>();
    checkEulerBatch<double, RiemannSolver::hll>();
    checkEulerBatch<double, RiemannSolver::hllc>();
    checkEulerBatch<float, RiemannSolver::hllc>();
}

TEST(Characteristics, ReadOnlySpeedsStoreOnlyWaveFamilies) {
    using V = std::experimental::native_simd<double>;
    using Gas = EulerState<double, 3>::Speeds;
    using Radiation = RadiationState<double, 3>::Speeds;
    static_assert(sizeof(Gas) == 3 * sizeof(double));
    static_assert(sizeof(Radiation) == 3 * sizeof(double));
    static_assert(sizeof(EulerState<V, 3>::Speeds) == 3 * sizeof(V));
    static_assert(sizeof(RadiationState<V, 1>::Speeds) == 2 * sizeof(V));
    static_assert(!std::is_assignable_v<decltype(std::declval<Gas&>()[0]), double>);
    constexpr Gas gas{-2, 1, 4};
    constexpr Radiation radiation{-0.5, 0.25, 0.75};
    static_assert(gas.size() == 6 && radiation.size() == 4);
    EXPECT_EQ(gas[0], -2);
    EXPECT_EQ(gas[1], 1);
    EXPECT_EQ(gas[2], 1);
    EXPECT_EQ(gas[3], 1);
    EXPECT_EQ(gas[4], 1);
    EXPECT_EQ(gas[5], 4);
    EXPECT_EQ(radiation[0], -0.5);
    EXPECT_EQ(radiation[1], 0.25);
    EXPECT_EQ(radiation[2], 0.25);
    EXPECT_EQ(radiation[3], 0.75);
}

template <typename State>
void checkEigenvectors(State const& state) {
    constexpr double kStep = 1e-5;
    for (int n = 0; n < State::dimCount(); ++n) {
        auto const system = state.eigenSystem(n);
        auto const speeds = state.eigenvalues(n);
        EXPECT_EQ(speeds.front(), speeds.lower());
        EXPECT_EQ(speeds.back(), speeds.upper());
        for (int k = 1; k < State::fieldCount(); ++k) {
            EXPECT_LE(speeds[k - 1], speeds[k]);
            EXPECT_LE(system.speeds[k - 1], system.speeds[k]);
        }
        for (int col = 0; col < State::fieldCount(); ++col) {
            typename State::BaseType unit{};
            unit[col] = 1.0;
            auto const vector = system.char2con(unit);
            auto const amplitudes = system.con2char(vector);
            auto const restored = system.char2con(system.con2char(unit));
            auto const plus = state + kStep * vector;
            auto const minus = state - kStep * vector;
            auto const slope = (plus.flux(n) - minus.flux(n)) / (2.0 * kStep);
            EXPECT_NEAR(speeds[col], system.speeds[col], 1e-14);
            for (int k = 0; k < State::fieldCount(); ++k) {
                EXPECT_NEAR(amplitudes[k], unit[k], 1e-13);
                EXPECT_NEAR(restored[k], unit[k], 1e-13);
                EXPECT_NEAR(slope[k], speeds[col] * vector[k], 1e-9)
                    << "normal " << n << ", eigenvector " << col << ", component " << k;
            }
        }
    }
}

template <int dimensions>
void checkEulerEigenvectors() {
    EulerState<double, dimensions> state;
    state.setDensity(1.25);
    state.setEnergy(4.0);
    state.setTau(1.75);
    for (int d = 0; d < dimensions; ++d) {
        state.setMomentum(d, 0.75 - d);
    }
    checkEigenvectors(state);
    // Exercise the other pressure derivative away from the switching surface.
    state.setEnergy(0.0);
    state.setEnergy(-state.energyResidual(1.0 / state.getDensity()) - 0.05);
    checkEigenvectors(state);
}

TEST(Euler, FluxJacobianActsOnEachEigenvector) {
    checkEulerEigenvectors<1>();
    checkEulerEigenvectors<2>();
    checkEulerEigenvectors<3>();
}

template <int dimensions>
void checkIsotropicRadiation() {
    RadiationState<double, dimensions> state(0.0);
    state.setEnergy(3.0);
    ASSERT_TRUE(state.sanityCheck());
    for (int n = 0; n < dimensions; ++n) {
        auto const flux = state.flux(n);
        auto const system = state.eigenSystem(n);
        EXPECT_EQ(flux.getEnergy(), 0.0);
        for (int k = 0; k < dimensions; ++k) {
            EXPECT_DOUBLE_EQ(flux.getFlux(k), k == n ? 1.0 : 0.0);
        }
        EXPECT_NEAR(system.speeds.front(), -1.0 / std::sqrt(3.0), 1e-14);
        EXPECT_NEAR(system.speeds.back(), 1.0 / std::sqrt(3.0), 1e-14);
        typename RadiationState<double, dimensions>::BaseType wave{};
        wave.front() = 1.0;
        EXPECT_EQ(system.char2con(wave)[n], system.speeds.front());
        wave.front() = 0.0;
        wave.back() = 1.0;
        EXPECT_EQ(system.char2con(wave)[n], system.speeds.back());
    }
    checkEigenvectors(state);
}

TEST(Radiation, IsotropicPressureInEachDimension) {
    checkIsotropicRadiation<1>();
    checkIsotropicRadiation<2>();
    checkIsotropicRadiation<3>();
}

TEST(Radiation, ReducedFluxDiagnosticIsDebugOnly) {
    using V = std::experimental::fixed_size_simd<double, 2>;
    using State = RadiationState<V, 1>;
    EXPECT_FALSE(State(V(0)).sanityCheck());    // M1 input requires positive energy.
    V flux(0), energy(1);
    energy[0] = 1.e-300;
    flux[1] = std::nextafter(1., 2.);
    State const state({flux, energy});
    auto const valid = state.realizable();
    ASSERT_TRUE(valid[0]);
    ASSERT_FALSE(valid[1]);
#ifndef NDEBUG
    EXPECT_DEATH_IF_SUPPORTED((void) state.eigenvalues(0), "M1 reduced flux");
#else
    // Only the admissible lane has a defined physical result.
    auto const speeds = state.eigenvalues(0);
    EXPECT_NEAR(speeds.lower()[0], -1. / std::sqrt(3.), 1.e-14);
    EXPECT_NEAR(speeds.upper()[0], 1. / std::sqrt(3.), 1.e-14);
#endif
}

TEST(Radiation, ObliqueFluxJacobianActsOnEachEigenvector) {
    checkEigenvectors(RadiationState<double, 1>({0.9, 2.0}));
    checkEigenvectors(RadiationState<double, 2>({0.9, -0.55, 2.0}));
    checkEigenvectors(RadiationState<double, 3>({0.9, -0.55, 0.35, 2.0}));
}

TEST(Radiation, AtFreeStreamingUseConservedJumps) {
    RadiationState<double, 3> state(0.0);
    state.setEnergy(1.0);
    std::array<double, 4> const jump{0.25, -0.5, 1.0, 2.0};
    for (int n = 0; n < 3; ++n) {
        state.setFlux(n, -1.0);
        auto const system = state.eigenSystem(n);
        for (int k = 0; k < 4; ++k) {
            EXPECT_DOUBLE_EQ(system.speeds[k], -1.0);
            EXPECT_EQ(system.con2char(jump)[k], jump[k]);
            EXPECT_EQ(system.char2con(jump)[k], jump[k]);
        }
        state.setFlux(n, 0.0);
    }
}

TEST(Radiation, NearStreamingWavesRemainDistinct) {
    RadiationState<double, 3> state(0.0);
    state.setEnergy(1.0);
    state.setFlux(0, 0.9999);
    std::array<double, 4> const jump{0.25, -0.5, 1.0, 2.0};
    for (int n = 0; n < 3; ++n) {
        auto const system = state.eigenSystem(n);
        EXPECT_LT(system.speeds.front(), system.speeds[1]);
        EXPECT_LT(system.speeds[1], system.speeds.back());
        auto const restored = system.char2con(system.con2char(jump));
        for (int k = 0; k < 4; ++k) {
            EXPECT_NEAR(restored[k], jump[k], 1e-11);
        }
    }
}

template <typename T>
void checkRadiationPacks() {
    using V = std::experimental::native_simd<T>;
    using State = RadiationState<T, 3>;
    std::array<State, 4> const states{State({0, 0, 0, 1}), State({T(0.375), T(-0.5), 0, 1}),
        State({3, -4, 0, 5}), State({0, 0, -1, 1})};
    std::array<T, 4> const jump{T(0.25), T(-0.5), T(1), T(2)};
    T const tolerance = 64 * std::numeric_limits<T>::epsilon();
    for (size_t first = 0; first < states.size(); first += V::size()) {
        RadiationState<V, 3> packed;
        std::array<V, 4> delta;
        for (int k = 0; k < 4; ++k) {
            packed[k] = V([&](auto lane) { return states[(first + lane) % states.size()][k]; });
            delta[k] = V(jump[k]);
        }
        for (int n = 0; n < 3; ++n) {
            std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
            auto const system = packed.eigenSystem(n);
            auto const waves = system.con2char(delta);
            auto const restored = system.char2con(waves);
            EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
            for (int k = 1; k < State::fieldCount(); ++k) {
                EXPECT_TRUE(std::experimental::all_of(system.speeds[k - 1] <= system.speeds[k]));
            }
            for (size_t lane = 0; lane < V::size(); ++lane) {
                auto const index = (first + lane) % states.size();
                auto const scalar = states[index].eigenSystem(n);
                auto const expected = scalar.con2char(jump);
                for (int k = 0; k < 4; ++k) {
                    EXPECT_NEAR(system.speeds[k][lane], scalar.speeds[k], tolerance);
                    EXPECT_NEAR(waves[k][lane], expected[k], tolerance);
                    EXPECT_NEAR(restored[k][lane], jump[k], tolerance);
                    if (index >= 2) {
                        EXPECT_EQ(waves[k][lane], jump[k]);
                    }
                }
            }
        }
    }
}

TEST(Radiation, IsotropicObliqueAndStreamingLanesAreIndependent) {
    checkRadiationPacks<float>();
    checkRadiationPacks<double>();
}

TEST(Radiation, BeamSpeedAndPressureAreIndependentOfMomentScale) {
    using State = RadiationState<float, 2>;
    for (float const scale : {0x1p-80f, 0x1p70f}) {
        State const beam({3 * scale, 4 * scale, 5 * scale});
        State const invalid({3 * scale, 4 * scale, 4 * scale});
        std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
        EXPECT_TRUE(beam.sanityCheck());
        EXPECT_FALSE(invalid.sanityCheck());
        auto const pressure = beam.flux(0);
        ASSERT_FLOAT_EQ(pressure[0] / scale, 1.8f);
        EXPECT_FLOAT_EQ(pressure[1] / scale, 2.4f);
        auto const speeds = beam.eigenvalues(0);
        EXPECT_FLOAT_EQ(speeds.lower(), 0.6f);
        EXPECT_FLOAT_EQ(speeds.upper(), 0.6f);
        EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
    }
}

TEST(Radiation, ObliqueBeamTransportsItsMomentum) {
    RadiationState<double, 2> state;
    state.setEnergy(5.0);
    state.setFlux(0, 3.0);
    state.setFlux(1, -4.0);
    auto const flux = state.flux(1);
    EXPECT_DOUBLE_EQ(flux.getEnergy(), -4.0);
    EXPECT_DOUBLE_EQ(flux.getFlux(0), -2.4);
    EXPECT_DOUBLE_EQ(flux.getFlux(1), 3.2);
}

TEST(Radiation, TangentBeamsHaveZeroNormalHllFlux) {
    RadiationState<double, 2> left(0.0);
    left.setEnergy(1.0);
    left.setFlux(1, 1.0);
    auto right = left;
    right.setFlux(1, -1.0);
    for (double const value : solveRiemannProblem(left, right, 0)) {
        EXPECT_EQ(value, 0.0);
    }
}

TEST(Radiation, HllMatchesPhysicalFluxInPartialStreaming) {
    RadiationState<double, 3> state(0.0);
    state.setEnergy(2.0);
    state.setFlux(2, -1.0);
    auto const flux = solveRiemannProblem(state, state, 2);
    EXPECT_NEAR(flux.getFlux(2), 8.0 / (5.0 + std::sqrt(13.0)), 1e-14);
    EXPECT_DOUBLE_EQ(flux.getEnergy(), -1.0);
}

TEST(Radiation, InterfaceFluxScalesForLargeSeparatingBeams) {
    auto const check = []<typename State>() {
        constexpr double e = 1e308;
        State const left({-e, e}), right({e, e});
        std::feclearexcept(FE_ALL_EXCEPT);
        auto const flux = solveRiemannProblem(left, right, 0);
        EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
        EXPECT_EQ(flux[0], 0.);
        EXPECT_EQ(flux[1], 0.);
    };
    check.template operator()<RadiationStateLLF<double, 1>>();
    check.template operator()<RadiationStateHLL<double, 1>>();
    check.template operator()<RadiationStateHLLC<double, 1>>();
}

TEST(Radiation, PackedHllcPreservesOrdinaryAndLargePressure) {
    using V = std::experimental::fixed_size_simd<double, 2>;
    using State = RadiationStateHLLC<V, 1>;
    V e(3);
    e[1] = 1.4e308;
    State const gas({V(0), e});
    std::feclearexcept(FE_ALL_EXCEPT);
    auto const flux = solveRiemannProblem(gas, gas, 0);
    EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
    for (int i = 0; i < 2; ++i) {
        EXPECT_DOUBLE_EQ(flux[0][i], e[i] / 3);
        EXPECT_EQ(flux[1][i], 0.);
    }
}

TEST(Radiation, HugeDownstreamEnergyKeepsTheUpwindFlux) {
    auto const check = []<typename State>() {
        constexpr double d = std::numeric_limits<double>::denorm_min();
        State const along({d, d}), against({-d, d});
        auto const positive = solveRiemannProblem(along, State({1e308, 1e308}), 0);
        auto const negative = solveRiemannProblem(State({-1e308, 1e308}), against, 0);
        EXPECT_EQ(positive[0], d);
        EXPECT_EQ(positive[1], d);
        EXPECT_EQ(negative[0], d);
        EXPECT_EQ(negative[1], -d);
    };
    check.template operator()<RadiationStateHLL<double, 1>>();
    check.template operator()<RadiationStateHLLC<double, 1>>();
}

TEST(Radiation, SolverSelectionAndLocalLaxFriedrichsSpeed) {
    static_assert(std::is_same_v<RadiationState<double>, RadiationStateHLL<double>>);
    static_assert(std::is_same_v<RadiationStateHLLC<double, 2>,
        RadiationState<double, 2, RiemannSolver::hllc>>);
    using State = RadiationStateLLF<double, 1>;
    State const left({0.75, 1}), right({0.125, 2});
    auto const flux = solveRiemannProblem(left, right, 0);
    double const speed = left.eigenvalues(0).upper();
    auto const expected = 0.5 * (left.flux(0) + right.flux(0) - speed * (right - left));
    for (int k = 0; k < State::fieldCount(); ++k) {
        EXPECT_NEAR(flux[k], expected[k], 1e-14);
    }
}

TEST(Radiation, HllcResolvesMovingContactsInBothDirections) {
    using State = RadiationStateHLLC<double, 3>;
    // Equal pressure 14 and normal velocity +/- 1/3 with a transverse jump.
    for (int n = 0; n < 3; ++n) {
        int const t = (n + 1) % 3;
        for (double const sign : {-1.0, 1.0}) {
            State left(0.0), right(0.0);
            left.setEnergy(58);
            left[n] = sign * 24;
            left[t] = 24;
            right.setEnergy(49);
            right[n] = sign * 21;
            auto const flux = solveRiemannProblem(left, right, n, 1.0);
            auto const expected = (sign > 0 ? left : right).flux(n);
            for (int k = 0; k < State::fieldCount(); ++k) {
                EXPECT_NEAR(flux[k], expected[k], 5e-14);
            }
        }
    }
}

TEST(Radiation, HllcCollidingAndSeparatingBeams) {
    using State = RadiationStateHLLC<double, 2>;
    State const left({3, 4, 5}), right({-3, -4, 5});
    // The colliding beams have a stationary middle wave and nonzero star pressure.
    auto const collision = solveRiemannProblem(left, right, 0);
    EXPECT_NEAR(collision[0], 3.6, 1e-14);
    EXPECT_NEAR(collision[1], 0.0, 1e-14);
    EXPECT_NEAR(collision.getEnergy(), 0.0, 1e-14);
    auto const vacuum = solveRiemannProblem(right, left, 0);
    for (double const value : vacuum) {
        EXPECT_NEAR(value, 0.0, 1e-14);
    }
}

TEST(Radiation, HllcOutgoingBeamDoesNotMaskWeakIncomingRadiation) {
    using State = RadiationStateHLLC<double, 2>;
    // A_L = B_L = 0. The right wave gives Pi* = 0 and speed -1/sqrt(3).
    for (double const scale : {1.0, 0x1p30, 0x1p300}) {
        State const left({-3 * scale, 4 * scale, 5 * scale});
        State const right({0, 0, 1 / scale});
        auto const flux = scale * solveRiemannProblem(left, right, 0);
        EXPECT_NEAR(flux[0], 1.0 / 6, 1e-14);
        EXPECT_NEAR(flux[1], 0.0, 1e-14);
        EXPECT_NEAR(flux.getEnergy(), -0.5 / std::sqrt(3.0), 1e-14);
    }
}

TEST(Radiation, HllcUsesDepthCorrectedHllInThickCells) {
    using State = RadiationStateHLLC<double, 2>;
    State const left({0, 8, 13}), right({0, 0, 9});
    auto const thin = solveRiemannProblem(left, right, 0);
    EXPECT_NEAR(thin[1], 0.0, 1e-14);
    EXPECT_NEAR(thin.getEnergy(), 0.0, 1e-14);
    auto const thick = solveRiemannProblem(left, right, 0, 4.0);
    auto const hll = solveRiemannProblem(
        RadiationStateHLL<double, 2>(left), RadiationStateHLL<double, 2>(right), 0, 4.0);
    EXPECT_GT(hll[1], 1.0);
    EXPECT_GT(hll.getEnergy(), 0.05);
    for (int k = 0; k < State::fieldCount(); ++k) {
        EXPECT_NEAR(thick[k], hll[k], 1e-14);
    }
}

template <typename T>
void checkPackedRadiationHllc() {
    using V = std::experimental::native_simd<T>;
    using State = RadiationStateHLLC<T, 3>;
    // Mix the PLUTO Riemann test (64), tangent beams, thick cells, upwind
    // faces, a separating pair, and a moving contact in the same packs.
    std::array<State, 6> const left{State({0, T(0.5), 0, 1}), State({0, 1, 0, 1}),
        State({0, 8, 0, 13}), State({1, 0, 0, 1}), State({-3, 0, 4, 5}), State({-24, 0, 24, 58})};
    std::array<State, 6> const right{State({0, 0, 0, 1}), State({0, -1, 0, 1}), State({0, 0, 0, 9}),
        State({3, 4, 0, 5}), State({3, 0, -4, 5}), State({-21, 0, 0, 49})};
    std::array<T, 6> const tau{0, 0, 4, 0, 0, 1};
    for (size_t i = 0; i < left.size(); i += V::size()) {
        RadiationStateHLLC<V, 3> l, r;
        for (int k = 0; k < State::fieldCount(); ++k) {
            l[k] = V([&](auto lane) { return left[(i + lane) % left.size()][k]; });
            r[k] = V([&](auto lane) { return right[(i + lane) % left.size()][k]; });
        }
        V const depth([&](auto lane) { return tau[(i + lane) % left.size()]; });
        for (int n = 0; n < 3; ++n) {
            std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
            auto const flux = solveRiemannProblem(l, r, n, depth);
            EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
            for (size_t lane = 0; lane < V::size(); ++lane) {
                size_t const j = (i + lane) % left.size();
                auto const scalar = solveRiemannProblem(left[j], right[j], n, tau[j]);
                for (int k = 0; k < State::fieldCount(); ++k) {
                    EXPECT_NEAR(flux[k][lane], scalar[k],
                        64 * std::numeric_limits<T>::epsilon() * left[j].getEnergy());
                }
            }
        }
    }
}

TEST(Radiation, NativeHllcSelectsFallbackPerLane) {
    checkPackedRadiationHllc<float>();
    checkPackedRadiationHllc<double>();
}

TEST(Radiation, LinearAndQuadraticRealizabilityLimits) {
    RadiationState<double, 1> mean(0.0);
    mean.setEnergy(1.0);
    auto node = mean;
    EXPECT_EQ(findPositivityPreservingTheta(mean, node), 1.0);
    for (double const e : {0.0, 1.0, -2.0}) {
        node.setEnergy(e);
        node.setFlux(0, 1.0);
        if (e == 1.0) {
            node.setFlux(0, 2.0);
        }
        ASSERT_FALSE(node.sanityCheck());
        auto const theta = findPositivityPreservingTheta(mean, node);
        EXPECT_NEAR(theta, e == -2.0 ? 0.25 : 0.5, 5e-6);
        EXPECT_TRUE((mean + theta * (node - mean)).sanityCheck());
    }
}

template <typename T>
void checkRadiationLimiter() {
    using V = std::experimental::native_simd<T>;
    using State = RadiationState<T, 2>;
    State const isotropic({0, 0, 1}), beam({1, 0, 1}), oblique({3, 4, 5});
    // Valid and invalid controls, including a tangent, an outward jump,
    // a crossing through the origin and a crossing through the opposite beam.
    std::array<State, 8> const means{isotropic, oblique, beam, beam, beam, isotropic, isotropic,
        isotropic};
    std::array<State, 8> const nodes{beam, State({7, 1, 5}), State({2, 0, 1}),
        State({-1, 0, -1}), State({-3, 0, 1}), State({0, 0, 0}), State({1, 0, 0}),
        State({0, 1, -2})};
    T const backoff = 1 - std::cbrt(std::numeric_limits<T>::epsilon());
    std::array<T, 8> const expected{
        1, 0, 0, backoff / 2, backoff / 2, backoff, backoff / 2, backoff / 4};
    constexpr int kPower = std::numeric_limits<T>::max_exponent / 3;
    for (int exponent : {-2 * kPower, -kPower, 0, kPower, 2 * kPower}) {
        T const scale = std::ldexp(T(1), exponent);
        for (size_t i = 0; i < nodes.size(); i += V::size()) {
            RadiationState<V, 2> mean, node;
            for (int k = 0; k < State::fieldCount(); ++k) {
                mean[k] = V([&](auto lane) { return scale * means[(i + lane) % nodes.size()][k]; });
                node[k] = V([&](auto lane) { return scale * nodes[(i + lane) % nodes.size()][k]; });
            }
            ASSERT_TRUE(mean.sanityCheck());
            EXPECT_EQ(node.sanityCheck(), V::size() == 1 && i == 0);
            std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
            auto const theta = findPositivityPreservingTheta(mean, node);
            EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
            EXPECT_TRUE((mean + theta * (node - mean)).sanityCheck());
            for (size_t lane = 0; lane < V::size(); ++lane) {
                size_t const j = (i + lane) % nodes.size();
                T const scalar = findPositivityPreservingTheta(scale * means[j], scale * nodes[j]);
                EXPECT_EQ(theta[lane], scalar) << j;
                EXPECT_NEAR(scalar, expected[j], 4 * std::numeric_limits<T>::epsilon()) << j;
            }
        }
    }
}

TEST(Radiation, LargeFluxJumpRetainsTheSmallPositiveConeIntersection) {
    using State = RadiationState<float, 1>;
    State const mean({0, 1});
    State const node({0x1p61f, 0});
    float const theta = findPositivityPreservingTheta(mean, node);
    float const backoff = 1 - std::cbrt(std::numeric_limits<float>::epsilon());
    EXPECT_FLOAT_EQ(theta * node[0], backoff);
}

TEST(Radiation, LimiterTreatsStreamingAndInteriorLanesIndependently) {
    checkRadiationLimiter<float>();
    checkRadiationLimiter<double>();
}

TEST(Radiation, ManufacturedExchangePreservesSpecificHeat) {
    // v = 1/4, so kinetic/rho = 1/32 at every density.
    auto const exchange = [](float rho) {
        return mms::exchange(std::array<float, 9>{rho / 4, 0, 0, rho, rho / 8, 0, 0, 0, 0});
    };
    auto const expected = exchange(1);
    ASSERT_LT(expected[4], 0);
    EXPECT_EQ(exchange(0x1p70f), expected);
    EXPECT_EQ(exchange(0x1p-90f), expected);
}

TEST(Radiation, ManufacturedKineticRoundingIsLaneLocal) {
    using V = std::experimental::fixed_size_simd<float, 2>;
    // In float, 25/28 leaves one ulp of gas heat. Rounding 5/14 first erases it.
    std::array<float, 9> const gas{5, 0, 0, 14, 14979658 * 0x1p-24f, 0, 0, 0, 0};
    auto const reference = mms::exchange(gas);
    ASSERT_LT(reference[4], 0);
    for (float const rho : {1.f, 0x1p70f, 0x1p-90f}) {
        std::array<float, 9> const other{rho == 1 ? 0 : rho / 4, 0, 0, rho, rho / 8, 0, 0, 0, 0};
        std::array<V, 9> pair;
        for (std::size_t f = 0; f < pair.size(); ++f) {
            pair[f][0] = gas[f];
            pair[f][1] = other[f];
        }
        auto const neighbor = mms::exchange(other);
        std::feclearexcept(FE_OVERFLOW | FE_INVALID);
        auto const rate = mms::exchange(pair);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID), 0);
        for (std::size_t f = 0; f < rate.size(); ++f) {
            EXPECT_FLOAT_EQ(rate[f][0], reference[f]);
            EXPECT_FLOAT_EQ(rate[f][1], neighbor[f]);
        }
    }
}

TEST(Radiation, IsotropicExchangeKeepsFiniteEnthalpyProducts) {
    using V = std::experimental::fixed_size_simd<float, 2>;
    V const e([](auto i) { return i == 0 ? 0x1.cp127f : 1.f; });
    // H = 4E/3 overflows in lane zero, while H v and H v^2 both fit.
    std::array<V, 9> const state{V(.125f), V(0), V(0), V(1), V(1), V(0), V(0), V(0), e};
    std::feclearexcept(FE_INVALID | FE_OVERFLOW);
    auto const rate = radiationExchange(state, 0., 1., 0.);
    EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW), 0);
    for (auto const& field : rate) {
        EXPECT_TRUE(std::isfinite(field[0]));
        EXPECT_NEAR(field[0] / e[0], field[1], 2.e-7f);
    }
    std::array<double, 9> const rest{0., 0., 0., 1., 1., 0., 0., 0., 0x1.cp1023};
    EXPECT_EQ(radiationExchange(rest, 0., 1., 0.), (std::array<double, 9>{}));
}

TEST(Radiation, TracerSourceRetainsSubnormalHeating) {
    std::array<double, 9> const state{0, 0, 0, 1, 0x1p-1000, 0, 0, 0, 1};
    double rate = 0;
    auto const source = radiationExchange<double>(state, 0x1p-1074, 1., 0., nullptr, &rate, 2.);
    EXPECT_EQ(source[4], 0x1p-1074);
    EXPECT_EQ(rate, 0x1p-575);
}

TEST(Radiation, TracerSourceUsesPositiveSubnormalHeat) {
    // With gamma=2, tau=sqrt(heat) and d(heat)/dt=1.
    std::array<float, 9> const state{0, 0, 0, 1, 0x1p-140f, 0, 0, 0, 1};
    float rate = 0;
    auto const source = radiationExchange<float>(state, 1., 1., 0., nullptr, &rate, 2.);
    EXPECT_FLOAT_EQ(source[4], 1.f);
    EXPECT_FLOAT_EQ(rate, 0x1p69f);
}

TEST(ImplicitRadiation, TinyFluxPreservesHeatingSmallerThanOneRadiationUlp) {
    for (double const flux : {0., 0x1p-50}) {
        std::array<double, 4> radiation{flux, 0, 0, 1};
        std::array<double, 4> gas{0, 0, 0, 0x1p-80};
        double thermal;
        solveImplicitRadiationStage(radiation, gas, 1., 1., {1, 1, 0}, 2., 0x1p-60,
            nullptr, thermal, 1.);
        EXPECT_DOUBLE_EQ(thermal, 0x1p-60 + 0x1p-80);
        EXPECT_EQ(gas[3], thermal);
        EXPECT_EQ(radiation[3], 1.);
        EXPECT_EQ(radiation[0], flux);
    }
}

TEST(ImplicitRadiation, ZeroResidualLeavesBothStatesUnchanged) {
    std::array<double, 4> radiation{0, 0, 0, 1};
    std::array<double, 4> gas{0, 0, 0, 0.01};
    auto const previous = gas;
    EXPECT_EQ(solveImplicitRadiation(radiation, gas, 1, 1, 0, 1, 1.4, 0.1), 0);
    EXPECT_EQ(gas, previous);
    EXPECT_EQ(radiation, (std::array<double, 4>{0, 0, 0, 1}));
}

TEST(ImplicitRadiation, StiffEmissionSatisfiesTheScalarEnergyEquation) {
    auto const cons = getCodeConstants();
    double const gamma = 5.0 / 3;
    for (double const rho : {1e-3, 1e-5, 1e-8}) {
        std::array<double, 4> uR{0, 0, 0, 1}, uG{0, 0, 0, 1};
        ASSERT_GT(solveImplicitRadiation(uR, uG, rho, 1, 1, 1, gamma, 1), 0);
        double const temp = (gamma - 1) * cons.amu * uG[3] / (cons.kB * rho);
        EXPECT_NEAR(uR[3] - 1 + uR[3] - cons.aR * std::pow(temp, 4), 0, 2e-9);
        EXPECT_DOUBLE_EQ(uG[3] + uR[3], 2);
        EXPECT_GT(uG[3], 0);
    }
}

TEST(ImplicitRadiation, StationaryColdGasResolvesWeakAndDeepAbsorption) {
    // Suppress emission. The transmitted fraction is 1/(1 + kappa c_hat dt)
    // even when the material energy rounds to its initial value.
    for (double ratio : {1., 8.}) {
        for (double depth : {1., 1.e90}) {
            std::array<double, 4> radiation{0, 0, 0, 1.e-30}, gas{0, 0, 0, 1.};
            solveImplicitRadiation(radiation, gas, 1., 1.e-100, {1., 1., 0.},
                1.4, depth * ratio, nullptr, ratio);
            EXPECT_NEAR(radiation[3] * (1. + depth) / 1.e-30, 1., 2.e-14);
            EXPECT_EQ(gas[3], 1.);
        }
    }
}

TEST(ImplicitRadiation, StationaryEmissionRetainsSmallResidualHeat) {
    // At this density nearly all the gas energy is radiated. Subtracting
    // the final radiation energy from the total would erase the heat.
    double const rho = 1.e-25;
    auto const c = getCodeConstants();
    std::array<double, 4> radiation{0, 0, 0, .25}, gas{0, 0, 0, 1.};
    solveImplicitRadiation(radiation, gas, rho, 1., {1., 1., 0.}, 2., 1. / c.c);
    double const temperature = (gas[3] / rho) * (c.amu / c.kB);
    EXPECT_GT(gas[3], 0.);
    EXPECT_DOUBLE_EQ(radiation[3], 1.25);
    EXPECT_NEAR(c.aR * std::pow(temperature, 4), 2.25, 1.e-12);
}

TEST(ImplicitRadiation, RejectsInfiniteDepthInputsBeforeChangingState) {
    std::array<double, 4> const r{0, 0, 0, 1.}, g{0, 0, 0, .25};
    auto radiation = r, gas = g;
    EXPECT_THROW(solveImplicitRadiation(radiation, gas, 1., 1., kMarshakOpacities,
        1.4, std::numeric_limits<double>::infinity()), std::runtime_error);
    EXPECT_EQ(radiation, r);
    EXPECT_EQ(gas, g);
}

TEST(ImplicitRadiation, NearParallelFluxAndVelocitySatisfyAllFourEquations) {
    auto const cons = getCodeConstants();
    double const gamma = 5.0 / 3;
    double const emission = cons.aR * std::pow((gamma - 1) * cons.amu / cons.kB, 4);
    std::array<double, 4> uR{0.1, 0.3, 0.5, 1}, uG{0.010000000000000002, 0.03, 0.05, 0.2};
    auto const initial = uR;
    auto const total = uG + uR;
    ASSERT_GT(solveImplicitRadiation(uR, uG, 1, 1, 0.1, 1, gamma, 0.5), 0);
    std::array<double, 9> const state{uG[0], uG[1], uG[2], 1, uG[3], uR[0], uR[1], uR[2], uR[3]};
    auto const source = radiationExchange(state, 0.1, 1, emission);
    for (int d = 0; d < 4; ++d) {
        EXPECT_NEAR(uR[d] - initial[d], 0.5 * source[5 + d], 2e-10);
        EXPECT_NEAR(uG[d] + uR[d], total[d], 1e-15);
    }
}

TEST(ImplicitRadiation, StreamingAbsorptionBoundsFluxMeanWithoutLosingScattering) {
    std::array<double, 4> uR{1, 0, 0, 1}, uG{0, 0, 0, 1};
    auto referenceR = uR, referenceG = uG;
    solveImplicitRadiation(uR, uG, 100, 1, Opacities{10, 2, 1}, 1.4, 0.1);
    solveImplicitRadiation(referenceR, referenceG, 100, 1, 10, 11, 1.4, 0.1);
    EXPECT_LE(uR[0], uR[3]);
    EXPECT_NEAR(uR[0], referenceR[0], 1e-14);
    EXPECT_NEAR(uR[3], referenceR[3], 1e-14);
}

TEST(ImplicitRadiation, MarshakUsesLinearEmissionAndStationaryMaterial) {
    std::array<double, 4> uR{0, 0, 0, 1}, uG{0, 0, 0, 0.25};
    solveImplicitRadiation(uR, uG, 1, 1, kMarshakOpacities, 1.4, 0.01);
    EXPECT_NEAR(uR[3], 0.75, 1e-14);
    EXPECT_NEAR(uG[3], 0.5, 1e-14);
}

TEST(ImplicitRadiation, RejectsNegativeThermalEnergyWithoutChangingInputs) {
    std::array<double, 4> uR{0, 0, 0, 1}, uG{0.5, 0, 0, 0.01};
    auto const initialR = uR, initialG = uG;
    EXPECT_THROW(solveImplicitRadiation(uR, uG, 1, 1, 1, 1, 1.4, 1), std::runtime_error);
    EXPECT_EQ(uR, initialR);
    EXPECT_EQ(uG, initialG);
}

TEST(ImplicitRadiation, RotationsPreserveExchangeInAllThreeDirections) {
    using State = std::array<double, 4>;
    auto update = [](State radiation, State gas) {
        auto const total = radiation + gas;
        EXPECT_GT(solveImplicitRadiation(radiation, gas, 1, 1, 0, 1, 1.4, 0.1), 0);
        for (size_t i = 0; i < total.size(); ++i) {
            EXPECT_NEAR(radiation[i] + gas[i], total[i], 1e-14);
        }
        return radiation;
    };
    auto const axial = update({0, 0, 0.2, 1}, {0, 0, 0, 0.01});
    EXPECT_LT(axial[2], 0.2);
    EXPECT_EQ(axial[0], 0);
    EXPECT_EQ(axial[1], 0);
    auto const xy = update({0.2, 0, 0, 1}, {0, 0.01, 0, 0.01});
    auto const zx = update({0, 0, 0.2, 1}, {0.01, 0, 0, 0.01});
    EXPECT_NEAR(zx[2], xy[0], 1e-14);
    EXPECT_NEAR(zx[0], xy[1], 1e-14);
    EXPECT_NEAR(zx[1], xy[2], 1e-14);
    EXPECT_NEAR(zx[3], xy[3], 1e-14);
}

TEST(Sod, TwoShockSolutionIsIndependentOfDensityUnits) {
    // Two identical streams at gamma=2. The shocks move at unit speed,
    // doubling density behind each front and raising p/rho_initial to 5/2.
    for (double scale : {0x1p-1025, 0x1p-600, 1., 0x1p600}) {
        SodSolver const solver(scale, 1., .5 * scale, scale, -1., .5 * scale, 2.);
        auto const [rho, u, p] = solver(0., 1.);
        EXPECT_NEAR(rho / scale, 2., 1.e-12);
        EXPECT_EQ(u, 0.);
        EXPECT_NEAR(p / scale, 2.5, 1.e-12);
    }
}

TEST(Sod, RarefactionPreservesDimensionalValuesWhenRatiosUnderflow) {
    constexpr double gamma = 1 + 0x1p-10;
    constexpr double pressure = 0x1p700;
    constexpr double density = gamma * pressure;
    // Unit initial sound speed, central speed zero, fan tails at +/-5/8.
    SodSolver const solver(density, -768., pressure, density, 768., pressure, gamma);
    for (double const xi : {0., -.5, .5, -1.625, 1.625}) {
        auto const [rho, u, p] = solver(xi, 1.);
        long double const change = std::max(0.L, std::abs(xi) - .625L) / 2049;
        long double const sound = .625L + change;
        double const expectedRho = density * std::pow(sound, 2048);
        double const expectedP = pressure * std::pow(sound, 2050);
        EXPECT_NEAR(rho / expectedRho, 1., 5e-13);
        EXPECT_NEAR(p / expectedP, 1., 5e-13);
        EXPECT_NEAR(u, std::copysign(2048 * change, xi), 2e-13);
    }
}

TEST(Sod, StrongExpansionRetainsSubnormalCentralPressure) {
    constexpr double gamma = 1 + 0x1p-9;
    constexpr double pressure = 0x1p1000;
    constexpr double density = gamma * pressure;
    // The two fan tails now have sound speed 1/4. The pressure ratio is 2^-2052.
    SodSolver const solver(density, -768., pressure, density, 768., pressure, gamma);
    auto const [rho, u, p] = solver(0., 1.);
    EXPECT_DOUBLE_EQ(rho, gamma * 0x1p-1048);
    EXPECT_DOUBLE_EQ(p, 0x1p-1052);
    EXPECT_EQ(u, 0.);
}

TEST(Sod, ExtremePressureContrastDoesNotStopNewtonAtTheLowerBound) {
    constexpr double high = 0x1p700, low = 0x1p-700;
    SodSolver const solver(2 * high, 0., high, 2 * low, 1.5, low, 2.);
    // The left rarefaction gives u* = 2 to double precision. For r = p*/pR,
    // the right shock then satisfies (r - 1) / sqrt(3r + 1) = 1/2.
    auto const [rho, u, p] = solver(2., 1.);
    EXPECT_NEAR(p / low, (11 + std::sqrt(73.)) / 8, 1.e-12);
    EXPECT_NEAR(u, 2., 1.e-12);
}

TEST(Sod, NearIsothermalShockCanStartFarBelowTheContactPressure) {
    // Choose velocities from the two wave curves at p* = 1/2, u* = 0.
    // The linear pressure estimate is negative, so Newton starts at pR.
    constexpr double gamma = 1.01, pR = 1.e-250;
    double const uL = 2 * std::sqrt(gamma) / (gamma - 1) *
        std::expm1((gamma - 1) / (2 * gamma) * std::log(.5));
    double const uR = -(.5 - pR) * std::sqrt(2 / (100 * ((gamma + 1) * .5 + (gamma - 1) * pR)));
    for (double sign : {-1., 1.}) {
        auto const solver = sign > 0 ? SodSolver(1, uL, 1, 100, uR, pR, gamma) :
                                       SodSolver(100, -uR, pR, 1, -uL, 1, gamma);
        auto const [rho, u, p] = solver(-.25 * sign, 1.);
        EXPECT_NEAR(rho, std::pow(.5, 1 / gamma), 1.e-12);
        EXPECT_NEAR(u, 0., 1.e-12);
        EXPECT_NEAR(p, .5, 1.e-12);
    }
}

TEST(Sod, LargeRarefactionDerivativeDoesNotFakeConvergence) {
    // Left fan gives u* = v at p*/pL = 1/16. The right shock supplies
    // v/32. At the starting pressure the left derivative is 2^1125.
    constexpr double v = 0x1p450, r = 0x1p-900;
    std::feclearexcept(FE_ALL_EXCEPT);
    SodSolver const solver(r, 0., .5, (64. / 3) * r, (31. / 32) * v, .5 * r, 2.);
    auto const [rho, u, p] = solver(.75 * v, 1.);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    EXPECT_NEAR(rho / r, .25, 1.e-12);
    EXPECT_NEAR(u / v, 1., 1.e-12);
    EXPECT_NEAR(p, .03125, 1.e-12);
}

TEST(Sod, ColdCollidingStreamsHaveFiniteCompression) {
    constexpr double initial = 0x1p400, pressure = 0x1p-400;
    SodSolver const solver(initial, 1., pressure, initial, -1., pressure, 2.);
    auto const [rho, u, p] = solver(0., 1.);
    EXPECT_DOUBLE_EQ(rho / initial, 3.);
    EXPECT_EQ(u, 0.);
    EXPECT_NEAR(p / initial, 1.5, 1.e-12);
}

TEST(Sod, RejectsNonfiniteInitialData) {
    constexpr double inf = std::numeric_limits<double>::infinity();
    EXPECT_THROW(SodSolver(1., 0., 1., 1., inf, 1.), std::invalid_argument);
    EXPECT_THROW(SodSolver(inf, 0., 1., 1., 0., 1.), std::invalid_argument);
    EXPECT_THROW(SodSolver(1., 0., 1., 1., 0., inf), std::invalid_argument);
    EXPECT_THROW(SodSolver(1., 0., 1., 1., 0., 1., inf), std::invalid_argument);
}

TEST(Sod, NearIsothermalPressureRetainsTheExpansion) {
    double const gamma = std::nextafter(1., 2.);
    // Both sound speeds are 1. In the isothermal limit the log pressure
    // change equals minus the magnitude of the rarefaction velocity change.
    SodSolver const sod(gamma, -.5, 1, gamma, .5, 1, gamma);
    for (double xi : {-1.25, 0., 1.25}) {
        auto const [rho, u, p] = sod(xi, 1);
        double const expected = xi == 0 ? std::exp(-.5) : std::exp(-.25);
        EXPECT_NEAR(rho, gamma * expected, 1e-15);
        EXPECT_NEAR(p, expected, 1e-15);
        EXPECT_NEAR(u, .2 * xi, 1e-15);
    }
    // A compressive jump of the same size produces two shocks.
    SodSolver const shock(gamma, .5, 1, gamma, -.5, 1, gamma);
    auto const [rho, u, p] = shock(0, 1);
    EXPECT_NEAR(p, (9 + std::sqrt(17.)) / 8, 1e-14);
    EXPECT_NEAR(u, 0, 1e-15);
}

TEST(Sod, SeparatingStatesCanHavePositivePressure) {
    // gamma = 2, initial sound speed 1, star sound speed 1/2.
    SodSolver const sod(1, -1, 0.5, 1, 1, 0.5, 2);
    auto const [rho, u, p] = sod(0, 1);
    EXPECT_DOUBLE_EQ(rho, 0.25);
    EXPECT_DOUBLE_EQ(u, 0);
    EXPECT_DOUBLE_EQ(p, 0.03125);
}

TEST(Sod, RarefactionAndShockWithZeroInitialPressureEstimate) {
    // The linear pressure estimate is negative here despite the right shock.
    SodSolver const sod(1, 0, 1, 10, 1, 0.125, 2);
    auto const [rho, u, p] = sod(1, 1);
    ASSERT_GT(p, 0.125);
    EXPECT_NEAR(u, 2 * std::sqrt(2.0) * (1 - std::pow(p, 0.25)), 1e-12);
    EXPECT_NEAR(u, 1 + (p - 0.125) * std::sqrt(2 / (30 * (p + 0.125 / 3))), 1e-12);
}

TEST(Sod, FanRemainsPhysicalNextToVacuum) {
    constexpr double gamma = 1.2;
    constexpr double speed = 1 + 2 / (gamma - 1);
    SodSolver const sod(gamma, -speed, 1, gamma, speed, 1, gamma);
    for (double const side : {-1., 1.}) {
        auto const [rho, u, p] = sod(std::nextafter(side, 2 * side), 1);
        EXPECT_GT(rho, 0.);
        EXPECT_GT(p, 0.);
        EXPECT_NEAR(u, side, 5e-15);
    }
}

TEST(Sod, GeneratedVacuumEndsAtTheTwoFanTails) {
    SodSolver const sod(1, -3, 0.5, 1, 3, 0.5, 2);
    // The gas ends at xi = -1 and +1. Both fans reach zero density there.
    for (double const xi : {-1., -0.5, 0., 0.5, 1.}) {
        auto const [rho, u, p] = sod(xi, 1);
        EXPECT_EQ(rho, 0);
        EXPECT_EQ(p, 0);
    }
    auto const [rho, u, p] = sod(2.5, 1);
    EXPECT_DOUBLE_EQ(rho, 0.25);
    EXPECT_DOUBLE_EQ(u, 2);
    EXPECT_DOUBLE_EQ(p, 0.03125);
}

TEST(Sod, DistinctDensitiesAcrossMovingContact) {
    SodSolver const sod(1.0, 0.0, 1.0, 0.125, 0.0, 0.1);
    auto const [rhoL, uL, pL] = sod(0.0, 1.0);
    auto const [rhoR, uR, pR] = sod(1.0, 1.0);
    EXPECT_NEAR(rhoL, 0.426319428178495, 1e-10);
    EXPECT_NEAR(rhoR, 0.265573711705307, 1e-10);
    EXPECT_NEAR(pL, 0.303130178050647, 1e-10);
    EXPECT_NEAR(uL, 0.927452620048951, 1e-10);
    EXPECT_EQ(pL, pR);
    EXPECT_EQ(uL, uR);
    EXPECT_EQ(sod(2.0, 1.0), std::make_tuple(0.125, 0.0, 0.1));
}

TEST(Sod, ColdWavesSurviveACommonDrift) {
    // All wave speeds round to the drift in the lab frame. The state
    // on its trajectory must equal the stationary solution at xi = 0.
    constexpr double p = 0x1p-120;
    for (double drift : {-1., 1.}) {
        for (bool mirrored : {false, true}) {
            auto const solve = [&](double speed) {
                return mirrored ? SodSolver(.125, speed, .1 * p, 1, speed, p) :
                                  SodSolver(1, speed, p, .125, speed, .1 * p);
            };
            auto const [rho0, u0, p0] = solve(0)(0, 1);
            auto const [rho, u, pressure] = solve(drift)(drift, 1);
            EXPECT_DOUBLE_EQ(rho, rho0);
            EXPECT_DOUBLE_EQ(u, drift + u0);
            EXPECT_DOUBLE_EQ(pressure, p0);
        }
    }
    // The double nearest 1/3 lies just below it. At t=3 the exact
    // displacement from the drift is 2^-54, beyond the cold shock.
    constexpr double speed = 1. / 3;
    SodSolver const slow(1, speed, p, .125, speed, .1 * p);
    EXPECT_EQ(slow(1, 3), std::make_tuple(.125, speed, .1 * p));
    // One initial velocity ulp is enough to open a vacuum between the
    // two fans. At the left velocity, a/a_L = 2/3 for gamma = 2.
    SodSolver const fan(1, 1, p, 1, std::nextafter(1., 2.), p, 2);
    auto const [rho, u, pressure] = fan(1, 1);
    EXPECT_NEAR(rho, 4. / 9, 1.e-15);
    EXPECT_NEAR(pressure / p, 16. / 81, 1.e-15);
    EXPECT_EQ(u, 1.);
}

TEST(Sod, ReflectionExchangesShockAndRarefaction) {
    SodSolver const direct(1.0, 0.0, 1.0, 0.125, 0.0, 0.1);
    SodSolver const mirrored(0.125, 0.0, 0.1, 1.0, 0.0, 1.0);
    for (double const x : {-2.0, -0.5, 0.0, 1.0, 2.0}) {
        auto const [rho, v, p] = direct(x, 1.0);
        auto const [rhoMirror, vMirror, pMirror] = mirrored(-x, 1.0);
        EXPECT_DOUBLE_EQ(rho, rhoMirror);
        EXPECT_DOUBLE_EQ(v, -vMirror);
        EXPECT_DOUBLE_EQ(p, pMirror);
    }
}

}    // namespace
