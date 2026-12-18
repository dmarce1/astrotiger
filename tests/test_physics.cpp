// Regression tests for Euler, radiation transport and the Sod reference solution.
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <tuple>
#include <valarray>

#include <gtest/gtest.h>

#include "euler_state.hpp"
#include "radiation.hpp"
#include "radiation_state.hpp"
#include "sod_shock_tube.hpp"

namespace {

TEST(Euler, CopiesOwnMomentumAndRejectNonphysicalStates) {
    EulerState<double, 2> state(0.0);
    state.setDensity(1);
    state.setMomentum({1.0, -2.0});
    state.setEnergy(3);
    auto copy = state;
    copy.setMomentum(0, 2.0);
    EXPECT_EQ(state.getMomentum(), (std::array<double, 2>{1.0, -2.0}));
    EXPECT_TRUE(state.sanityCheck());
    EXPECT_FALSE(copy.sanityCheck());
    state.setDensity(-1);
    EXPECT_FALSE(state.sanityCheck());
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
            EXPECT_DOUBLE_EQ(speeds[k], system.first[k]);
        }
        EXPECT_DOUBLE_EQ(speeds[2], velocity - std::sqrt(5.0 / 3.0));
        EXPECT_DOUBLE_EQ(speeds[4], velocity + std::sqrt(5.0 / 3.0));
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

TEST(Euler, HllcUsesEinfeldtBoundsForSod) {
    EulerStateHLLC<double, 1> left(0.0);
    left.setDensity(1.0);
    left.setEnergy(1.5);
    auto right = left;
    right.setDensity(0.125);
    right.setEnergy(0.15);

    // At rest the left bound is local and the right bound is the Roe sound speed.
    double const sL = -std::sqrt(5.0 / 3.0);
    double const weight = std::sqrt(0.125);
    double const sR = std::sqrt((5.0 + 4.0 * weight) / (3.0 * (1.0 + weight)));
    double const contact = -0.9 / (sL - 0.125 * sR);
    double const pressure = 1.0 + sL * contact;
    double const mass = sL * contact / (sL - contact);
    auto const flux = solveRiemannProblem(left, right, 0);
    EXPECT_NEAR(flux.getDensity(), mass, 1e-14);
    EXPECT_NEAR(flux.getMomentum(0), pressure + contact * mass, 1e-14);
    EXPECT_NEAR(flux.getEnergy(), (1.5 + pressure) * mass, 1e-14);

    auto const mirror = solveRiemannProblem(right, left, 0);
    EXPECT_NEAR(mirror.getDensity(), -mass, 1e-14);
    EXPECT_NEAR(mirror.getMomentum(0), flux.getMomentum(0), 1e-14);
    EXPECT_NEAR(mirror.getEnergy(), -flux.getEnergy(), 1e-14);
}

template <typename T>
void checkHlleFallback(T scale) {
    using Storage = std::valarray<T>;
    constexpr size_t kCount = std::experimental::native_simd<T>::size() + 1;
    EulerStateHLLC<Storage, 2> left(Storage(T(0), kCount));
    left.setDensity(Storage(T(2), kCount));
    left.setEnergy(Storage(T(1.5), kCount));
    auto right = left;
    right.setDensity(Storage(T(0.5), kCount));
    // Alternate a strong expansion with a stationary contact, ending on a scalar expansion.
    for (size_t i = 0; i < kCount; i += 2) {
        left[1][i] = -scale;
        right[1][i] = scale;
        right[0][i] = 8 * scale;
        left[2][i] = right[2][i] = 1;
        left[3][i] = 2 * scale * scale;
        right[3][i] = 34 * scale * scale;
    }
    std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
    auto const flux = solveRiemannProblem(left, right, 1);
    EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);

    // In units of scale the Roe bounds are ±sqrt(22/3). Only HLLE transports shear here.
    T const speed = std::sqrt(T(22) / T(3));
    T const tol = 64 * std::numeric_limits<T>::epsilon();
    for (size_t i = 0; i < kCount; ++i) {
        T const delta = i % 2 == 0 ? T(1) - speed : T(0);
        T const v = i % 2 == 0 ? scale : T(1);
        EXPECT_NEAR(flux.getDensity()[i] / v, 0, tol);
        EXPECT_NEAR(flux.getMomentum(0)[i] / (v * v), 4 * delta, 4 * tol);
        EXPECT_NEAR(flux.getMomentum(1)[i] / (v * v), 1 + delta, tol);
        EXPECT_NEAR(flux.getEnergy()[i] / (v * v * v), 16 * delta, 16 * tol);
    }
}

TEST(Euler, HllcFallsBackToHllePerFaceIncludingTail) {
    checkHlleFallback(1.0);
    checkHlleFallback(1.0f);
    checkHlleFallback(0x1p32f);    // The unnormalized HLLE numerator would overflow.
}

TEST(Euler, SymmetricCollisionHasNoMassOrEnergyFlux) {
    using Storage = std::valarray<double>;
    constexpr size_t kCount = std::experimental::native_simd<double>::size() + 1;
    EulerStateHLLC<Storage, 1> left(Storage(1.0, kCount));
    left.setEnergy(Storage(2.0, kCount));
    auto right = left;
    right.setMomentum(0, Storage(-1.0, kCount));
    auto const flux = solveRiemannProblem(left, right, 0);
    for (size_t i = 0; i < kCount; ++i) {
        EXPECT_NEAR(flux.getDensity()[i], 0.0, 1e-14);
        EXPECT_NEAR(flux.getEnergy()[i], 0.0, 1e-14);
        EXPECT_GT(flux.getMomentum(0)[i], 2.0);
    }
}

TEST(Euler, PressureLimiterChoosesPositiveRoot) {
    EulerState<double, 1> mean(0.0);
    mean.setDensity(1.0);
    mean.setEnergy(1.0);
    auto node = mean;
    node.setMomentum(0, 2.0);
    EXPECT_DOUBLE_EQ(findPositivityPreservingTheta(mean, node), std::sqrt(0.5));
    node.setMomentum(0, 4.0);
    node.setEnergy(3.0);
    EXPECT_DOUBLE_EQ(findPositivityPreservingTheta(mean, node), 0.5);
}

TEST(Euler, LimiterTreatsLanesIndependently) {
    using Storage = std::valarray<double>;
    constexpr size_t kCount = 2 * std::experimental::native_simd<double>::size() + 1;
    EulerState<Storage, 1> mean(Storage(0.0, kCount));
    mean.setDensity(Storage(1.0, kCount));
    mean.setEnergy(Storage(1.0, kCount));
    auto node = mean;
    for (size_t i = 0; i < kCount; ++i) {
        node[0][i] = i % 4 == 1 ? 2.0 : 0.0;
        node[1][i] = i % 4 == 3 ? -1.0 : 1.0;
        node[2][i] = i % 4 == 2 ? -1.0 : 1.0;
    }
    std::feclearexcept(FE_DIVBYZERO | FE_INVALID);
    auto const theta = findPositivityPreservingTheta(mean, node);
    EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID), 0);
    ASSERT_EQ(theta.size(), kCount);
    std::array<double, 4> const expected{1.0, std::sqrt(0.5), 0.5, (1.0 - 1e-13) / 2.0};
    for (size_t i = 0; i < kCount; ++i) {
        EXPECT_DOUBLE_EQ(theta[i], expected[i % 4]);
    }
}

TEST(Euler, InactivePressureLanesSkipDiscriminant) {
    using V = std::experimental::native_simd<float>;
    EulerState<V, 1> mean(V(0));
    mean.setDensity(V(1));
    mean.setEnergy(V(1));
    auto node = mean;
    node.setEnergy(V(1e20f));
    node[2][0] = -1;
    std::feclearexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);
    auto const theta = findPositivityPreservingTheta(mean, node);
    EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
    EXPECT_EQ(theta[0], 0.5f);
    for (size_t i = 1; i < V::size(); ++i) {
        EXPECT_EQ(theta[i], 1.0f);
    }
}

template <typename T, RiemannSolver solver>
void checkEulerBatch() {
    using State = EulerState<T, 2, solver>;
    using Batch = EulerState<std::valarray<T>, 2, solver>;
    constexpr size_t kCount = 2 * std::experimental::native_simd<T>::size() + 1;
    auto const makeState = [](size_t i, bool left) {
        constexpr std::array<T, 4> kSpeeds{-3, 0.25, 3, -0.25};
        T const u = kSpeeds[i % kSpeeds.size()];
        T const v = left ? T(-0.125) : T(0.25);
        T const rho = left ? T(1.25) : T(0.875);
        State state;
        state.setDensity(rho);
        if (i == 0) {
            state.setMomentum({T(-0.0), T(0.0)});
            state.setEnergy(T(1.5));
            return state;
        }
        state.setMomentum({rho * u, rho * v});
        state.setEnergy((left ? T(1.5) : T(1.25)) + T(0.5) * rho * (u * u + v * v));
        return state;
    };
    Batch left{std::valarray<T>(kCount)};
    Batch right{std::valarray<T>(kCount)};
    for (size_t i = 0; i < kCount; ++i) {
        auto const l = makeState(i, true);
        auto const r = makeState(i, false);
        for (int field = 0; field < State::fieldCount(); ++field) {
            left[field][i] = l[field];
            right[field][i] = r[field];
        }
    }
    EXPECT_TRUE(left.sanityCheck());
    auto const check = [](T actual, T expected) {
        EXPECT_NEAR(
            actual, expected, 64 * std::numeric_limits<T>::epsilon() * (T(1) + std::abs(expected)));
    };
    for (int dim = 0; dim < 2; ++dim) {
        auto const numerical = solveRiemannProblem(left, right, dim);
        if constexpr (solver == RiemannSolver::hllc) {
            EXPECT_EQ(numerical.getDensity()[0], T(0));
            EXPECT_EQ(numerical.getEnergy()[0], T(0));
            check(numerical.getMomentum(dim)[0], T(1));
        }
        auto const physical = left.flux(dim);
        auto const speeds = left.eigenvalues(dim);
        auto const system = left.eigenSystem(dim);
        for (size_t i = 0; i < kCount; ++i) {
            auto const l = makeState(i, true);
            auto const r = makeState(i, false);
            auto const reference = solveRiemannProblem(l, r, dim);
            auto const flux = l.flux(dim);
            auto const eigenvalues = l.eigenvalues(dim);
            auto const eigensystem = l.eigenSystem(dim);
            for (int f = 0; f < State::fieldCount(); ++f) {
                check(numerical[f][i], reference[f]);
                check(physical[f][i], flux[f]);
                check(speeds[f][i], eigenvalues[f]);
                check(system.first[f][i], eigensystem.first[f]);
                for (int c = 0; c < State::fieldCount(); ++c) {
                    check(system.second(f, c)[i], eigensystem.second(f, c));
                }
            }
        }
    }
    left[2][kCount - 1] = T(-1);
    EXPECT_FALSE(left.sanityCheck());
}

TEST(Euler, MixedSubsonicAndSupersonicBatchesMatchScalarIncludingTail) {
    checkEulerBatch<double, RiemannSolver::llf>();
    checkEulerBatch<double, RiemannSolver::hll>();
    checkEulerBatch<double, RiemannSolver::hllc>();
    checkEulerBatch<float, RiemannSolver::hllc>();
}

template <int dimensions>
void checkIsotropicRadiation() {
    RadiationState<double, dimensions> state(0.0);
    state.setEnergy(3.0);
    ASSERT_TRUE(state.sanityCheck());
    for (int n = 0; n < dimensions; ++n) {
        auto const flux = state.flux(n);
        auto const [speeds, vectors] = state.eigenSystem(n);
        EXPECT_EQ(flux.getEnergy(), 0.0);
        for (int k = 0; k < dimensions; ++k) {
            EXPECT_DOUBLE_EQ(flux.getFlux(k), k == n ? 1.0 : 0.0);
        }
        EXPECT_NEAR(speeds.front(), 1.0 / std::sqrt(3.0), 1e-14);
        EXPECT_NEAR(speeds.back(), -1.0 / std::sqrt(3.0), 1e-14);
        EXPECT_EQ(vectors(n, 0), speeds.front());
        EXPECT_EQ(vectors(n, dimensions), speeds.back());
    }
}

TEST(Radiation, IsotropicPressureInEachDimension) {
    checkIsotropicRadiation<1>();
    checkIsotropicRadiation<2>();
    checkIsotropicRadiation<3>();
}

TEST(Radiation, ObliqueFluxJacobianActsOnEachEigenvector) {
    RadiationState<double, 3> state;
    state.setEnergy(2.0);
    state.setFlux(0, 0.9);
    state.setFlux(1, -0.55);
    state.setFlux(2, 0.35);
    constexpr double kStep = 1e-5;
    for (int n = 0; n < 3; ++n) {
        auto const [speeds, vectors] = state.eigenSystem(n);
        for (int col = 0; col < 4; ++col) {
            auto plus = state;
            auto minus = state;
            for (int k = 0; k < 4; ++k) {
                plus[k] += kStep * vectors(k, col);
                minus[k] -= kStep * vectors(k, col);
            }
            auto const slope = (plus.flux(n) - minus.flux(n)) / (2.0 * kStep);
            for (int k = 0; k < 4; ++k) {
                EXPECT_NEAR(slope[k], speeds[col] * vectors(k, col), 1e-9)
                    << "normal " << n << ", eigenvector " << col << ", component " << k;
            }
        }
    }
}

TEST(Radiation, AlignedBeamHasFiniteDegenerateEigenvectors) {
    RadiationState<double, 3> state(0.0);
    state.setEnergy(1.0);
    for (int n = 0; n < 3; ++n) {
        state.setFlux(n, -1.0);
        auto const [speeds, vectors] = state.eigenSystem(n);
        for (double const speed : speeds) {
            EXPECT_DOUBLE_EQ(speed, -1.0);
        }
        for (double const component : vectors) {
            EXPECT_TRUE(std::isfinite(component));
        }
        state.setFlux(n, 0.0);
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

TEST(ImplicitRadiation, ZeroResidualLeavesBothStatesUnchanged) {
    std::array<double, 4> radiation{0, 0, 0, 1};
    std::array<double, 4> gas{0, 0, 0, 0.01};
    auto const previous = gas;
    EXPECT_EQ(solveImplicitRadiation(radiation, gas, 1, 1, 0, 1, 1.4, 0.1), 0);
    EXPECT_EQ(gas, previous);
    EXPECT_EQ(radiation, (std::array<double, 4>{0, 0, 0, 1}));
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
