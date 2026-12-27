#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "dg/dg_transforms.hpp"
#include "hllc_adc.hpp"
#include "nodal_ader.hpp"
#include "nodal_hydro.hpp"
#include "nodal_simd.hpp"
#include "runge_kutta.hpp"
#include "sod_shock_tube.hpp"

namespace {

using State = EulerState<double, 1>;

TEST(NodalHydro, PlanarFluxesMatchBothDirectionsWithMixedDualEnergyLanes) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    using Gas = EulerState<V, 2>;
    Gas u;
    u.setDensity(V([](auto lane) { return 1.0 + 0.25 * lane; }));
    u.setMomentum(0, V(-0.5));
    u.setMomentum(1, V(0.25));
    u.setTau(V(0.75));
    u.setEnergy(V([](auto lane) { return lane % 2 ? 0.01 : 2.0; }));
    auto const pair = u.planarFluxes();
    for (int axis = 0; axis < 2; ++axis) {
        auto const single = u.flux(axis);
        for (int f = 0; f < Gas::kFields; ++f) {
            EXPECT_TRUE(std::experimental::all_of(pair[axis][f] == single[f]));
        }
    }
}

State gas(double rho, double v = 0, double p = 1) {
    State u;
    u.setDensity(rho);
    u.setMomentum(0, rho * v);
    double const internal = State::kInverseGammaMinusOne * p;
    u.setEnergy(internal + 0.5 * rho * v * v);
    u.setTau(State::entropyTracer(internal));
    return u;
}

TEST(NodalHydro, AdcUsesBothSidesOfEachTransverseStencil) {
    HllcAdc<> sensor;
    std::array<double, 25> pressure;
    pressure.fill(1);
    pressure[4] = 2;
    pressure[21] = 4;
    sensor.detect(5, pressure.size(), pressure, nullptr);
    EXPECT_EQ(sensor.face<double>(0, 1, 1).omega, 1.0 / 64);
    EXPECT_EQ(sensor.face<double>(1, 1, -1).omega, 1.0 / 64);
    EXPECT_EQ(sensor.face<double>(0, 1, 0).omega, 1);
    EXPECT_EQ(sensor.face<double>(0, 0, 1).omega, 1.0 / 8);
    EXPECT_EQ(sensor.face<double>(5, 0, -1).omega, 1.0 / 8);
    using Pack = std::experimental::fixed_size_simd<double, 4>;
    for (int axis : {0, 1}) {
        for (int side : {-1, 0, 1}) {
            for (size_t start : {0, 1, 20, 21}) {
                auto const packed = sensor.face<Pack>(start, axis, side);
                for (size_t i = 0; i < Pack::size(); ++i) {
                    EXPECT_EQ(packed.omega[i], sensor.face<double>(start + i, axis, side).omega);
                }
            }
        }
    }
    pressure.fill(2);
    sensor.detect(5, pressure.size(), pressure, nullptr);
    EXPECT_EQ(sensor.face<double>(0, 1).omega, 1);
}

TEST(NodalHydro, AdcWrapsOnlyPeriodicPressureStencils) {
    HllcAdc<> sensor;
    for (int axis : {0, 1}) {
        std::array<double, 9> pressure;
        for (int i = 0; i < 9; ++i) {
            pressure[i] = (axis == 0 ? i / 3 : i % 3) == 2 ? 4 : 1;
        }
        sensor.detect(3, pressure.size(), pressure, nullptr, nullptr, 1u << (1 - axis));
        EXPECT_EQ(sensor.face<double>(0, 1 - axis).omega, 1. / 64);
        sensor.detect(3, pressure.size(), pressure, nullptr, nullptr, 1u << axis);
        EXPECT_EQ(sensor.face<double>(0, 1 - axis).omega, 1);
        EXPECT_EQ(sensor.face<double>(axis == 0 ? 3 : 1, 1 - axis).omega, 1. / 64);
    }
}

TEST(NodalHydro, AdcOnlyBlendsMassAndShearMomentum) {
    using Gas = EulerStateHLLC<double, 2>;
    for (int axis : {0, 1}) {
        auto const makeState = [axis](double rho) {
            Gas u;
            u.setDensity(rho);
            u.setMomentum(1 - axis, 0.5 * rho);
            u.setEnergy(Gas::kInverseGammaMinusOne + 0.125 * rho);
            u.setTau(rho);
            return u;
        };
        auto const left = makeState(1);
        auto const right = makeState(4);
        auto const hllc = solveRiemannProblem(left, right, axis);
        auto const hlle = solveRiemannProblem(left, right, axis, true);
        ASSERT_NE(hllc.getDensity(), hlle.getDensity());
        ASSERT_NE(hllc.getEnergy(), hlle.getEnergy());
        for (double const weight : {0.0, 0.25, 1.0}) {
            auto const f = solveRiemannProblem(left, right, axis, AdcWeight<double>{weight});
            for (int i = 0; i < Gas::kFields; ++i) {
                double const expected = i == 2 || i == 1 - axis ?
                    hlle[i] + weight * (hllc[i] - hlle[i]) : hllc[i];
                EXPECT_NEAR(f[i], expected, 1e-14);
            }
        }
    }
}

TEST(NodalHydro, AdcMatchesScalarWithMixedLanes) {
    using Pack = std::experimental::fixed_size_simd<double, 4>;
    using Gas = EulerStateHLLC<double, 2>;
    EulerStateHLLC<Pack, 2> left, right;
    Pack const weights([](size_t i) { return 0.25 * (i + (i == 3)); });
    std::array<Gas, 4> expected;
    for (size_t i = 0; i < 4; ++i) {
        auto const makeState = [](double rho, double v, double p) {
            Gas u;
            u.setDensity(rho);
            u.setMomentum(0, rho * v);
            u.setMomentum(1, 0.5 * rho);
            u.setEnergy(p * Gas::kInverseGammaMinusOne + (0.125 + 0.5 * v * v) * rho);
            u.setTau(1);
            return u;
        };
        auto const l = makeState(1, i == 1 ? -5 : 0, 1);
        auto const r = makeState(0.5, i == 1 ? 5 : -0.2, 0.5);
        for (int f = 0; f < Gas::kFields; ++f) {
            left[f][i] = l[f];
            right[f][i] = r[f];
        }
        expected[i] = solveRiemannProblem(l, r, 0, AdcWeight<double>{weights[i]});
    }
    auto const result = solveRiemannProblem(left, right, 0, AdcWeight<Pack>{weights});
    for (size_t i = 0; i < 4; ++i) {
        for (int f = 0; f < Gas::kFields; ++f) {
            EXPECT_NEAR(result[f][i], expected[i][f], 1e-13);
        }
    }
}

TEST(NodalHydro, SharedLowFluxMatchesEulerRiemannSolver) {
    auto const left = gas(1, 0.2);
    auto const right = gas(0.25, -0.3, 0.1);
    double const speed = std::max(left.eigenvalues(0).upper(), -right.eigenvalues(0).lower());
    auto const edge = nodal::detail::interface(left, right, left.flux(0), right.flux(0), speed);
    auto const expected = solveRiemannProblem(left, right, 0);
    for (int f = 0; f < State::kFields; ++f) {
        EXPECT_NEAR(edge.flux[f], expected[f], 1.e-14);
        EXPECT_NEAR(edge.flux[f], left.flux(0)[f] + speed * (left[f] - edge.bar[f]), 1.e-14);
        EXPECT_NEAR(edge.flux[f], right.flux(0)[f] + speed * (edge.bar[f] - right[f]), 1.e-14);
    }
}

template <int N>
void checkDivergence() {
    using DG = nodal::detail::Line<N>;
    for (int degree = 0; degree < N; ++degree) {
        std::array<State, N> flux;
        for (int i = 0; i < N; ++i) {
            flux[i].setDensity(ipow(DG::nodes[i], degree));
        }
        auto const high = nodal::detail::dgFluxes<1, N>(flux);
        for (int i = 0; i < N; ++i) {
            auto const &left = i ? high[i - 1] : flux.front();
            auto const &right = i + 1 < N ? high[i] : flux.back();
            double const expected = degree ? degree * ipow(DG::nodes[i], degree - 1) : 0;
            EXPECT_NEAR((right - left).getDensity() / DG::weights[i], expected, 2.e-13);
        }
    }
}

TEST(NodalHydro, RecoversStrongDerivativeAtEveryNode) {
    checkDivergence<2>();
    checkDivergence<3>();
    checkDivergence<4>();
}

TEST(NodalHydro, BothSidesConstrainFlux) {
    auto const bar = gas(1);
    State d;
    d.setDensity(0.4);
    EXPECT_NEAR(nodal::detail::fraction(bar, d, 0.9, 1.5, 0.95, 1.1), 0.25, 1.e-14);
    EXPECT_NEAR(nodal::detail::fraction(bar, -d, 1.5, 0.9, 1.1, 0.95), 0.25, 1.e-14);
    EXPECT_EQ(nodal::detail::fraction(bar, d, 1, 1.5, 1, 1.1), 0);
    EXPECT_EQ(nodal::detail::fraction(bar, d, 0.5, 1.5, 1, 1), 1);
}

TEST(NodalHydro, NonlinearPressureAndTracerBounds) {
    auto const bar = gas(1, -0.2);
    for (int field : {0, 2, 3}) {
        State d;
        d[field] = 4;
        double const theta = nodal::detail::fraction(bar, d, 1, 1, 1, 1);
        EXPECT_GT(theta, 0);
        EXPECT_LT(theta, 1);
        for (double const sign : {-1.0, 1.0}) {
            auto const u = bar + (sign * theta) * d;
            EXPECT_GT(u.energyResidual(1 / u.getDensity()), 0);
            EXPECT_GT(u.getTau(), 0);
        }
    }
}

TEST(NodalHydro, MovingFreeStreamIsStationary) {
    for (auto const method : {nodal::Method::dg, nodal::Method::fv, nodal::Method::limited,
             nodal::Method::sensor, nodal::Method::fct}) {
        nodal::Hydro<3, 4> grid(2, method);
        auto u = initSodShockTube<double, 3>({0});
        u.setMomentum({0.3, -0.2, 0.1});
        grid.initialize([&](auto const &, size_t) { return u; });
        grid.advance(0.01, method == nodal::Method::fct ? 0.06 : 0.8);
        for (auto const &v : grid.state()) {
            EXPECT_EQ(v, u);
        }
    }
}

TEST(NodalHydro, ThreeDimensionalPeriodicConservation) {
    nodal::Hydro<3, 3> grid(3);
    grid.initialize([](auto const &, size_t i) {
        auto u = initSodShockTube<double, 3>({i % 7 < 3 ? 0.0 : 0.5});
        u.setMomentum({0.01 * (i % 4), -0.03, 0.02 * (i % 3)});
        return u;
    });
    auto const before = grid.integral();
    for (int i = 0; i < 4; ++i) {
        grid.advance(0.01);
    }
    auto const after = grid.integral();
    for (size_t f = 0; f < after.size(); ++f) {
        EXPECT_NEAR(before[f], after[f], 4.e-14);
    }
    auto const &stats = grid.statistics();
    EXPECT_GT(stats.limited, 0u);
    EXPECT_LT(stats.limited, stats.interfaces);
    EXPECT_GT(stats.fvWeight, 0);
    EXPECT_LT(stats.fvWeight, stats.limited);
}

template <int N>
double sod(nodal::Method method) {
    nodal::Hydro<1, N> grid(32, method);
    grid.initialize(
        [](auto const &, size_t i) { return initSodShockTube<double, 1>({(i / N + 0.5) / 32}); });
    double time = 0;
    while (time < 0.06) {
        time += grid.advance(0.06 - time);
    }
    EXPECT_NEAR(grid.integral().getDensity(), 0.5625, 2.e-14);
    SodSolver const exact(1, 0, 1, 0.125, 0, 0.1, State::kGamma);
    double error = 0;
    grid.visit([&](size_t i, auto const &x, double w) {
        auto const [rho, v, p] = exact(std::min(x[0], 1 - x[0]) - 0.25, time);
        auto const &u = grid.state()[i];
        EXPECT_GT(u.getPressure(), 0);
        error += w * std::abs(u.getDensity() - rho);
    });
    return error;
}

TEST(NodalHydro, OrderOneIsFiniteVolume) {
    EXPECT_EQ(sod<1>(nodal::Method::limited), sod<1>(nodal::Method::fv));
}

TEST(NodalHydro, FctDensityBoundsIncludeAllIncidentCorrections) {
    nodal::detail::DensityBudget budget;
    budget.add(0.25, false);
    budget.add(-0.125, false);
    budget.add(0.25, true);
    budget.add(-0.375, true);
    EXPECT_TRUE(budget.troubled);
    budget.limit(1, 0.875, 1.25);
    EXPECT_EQ(budget.plus, 0.5);
    EXPECT_EQ(budget.minus, 0.25);
}

template <nodal::DensityBounds policy>
void checkAllowance() {
    auto const curvatureAllowance = nodal::detail::curvatureAllowance<policy, double>;
    constexpr auto x = nodal::detail::Line<4>::nodes;
    EXPECT_EQ(curvatureAllowance(1., 1., 1., 1.), 0.);
    EXPECT_NEAR(curvatureAllowance(2 + x[0], 2 + x[1], 2 + x[2], 2 + x[3]), 0., 1.e-15);
    EXPECT_EQ(curvatureAllowance(1., 1., 0.125, 0.125), 0.);
    EXPECT_EQ(curvatureAllowance(1., 0.125, 0.125, 0.125), 0.);
    double const residual = (x[1] - x[0]) * (x[2] - x[1]);
    EXPECT_NEAR(curvatureAllowance(2., 1.2, 1.2, 2.), residual, 1.e-15);
    EXPECT_NEAR(curvatureAllowance(1., 1.8, 1.8, 1.), residual, 1.e-15);
}

TEST(NodalHydro, CurvatureAllowanceRequiresConsistentCurvature) {
    using nodal::DensityBounds;
    checkAllowance<DensityBounds::curvature>();
    checkAllowance<DensityBounds::cubic>();
    // Both interior triples see positive curvature for x^3 on [0,1],
    // but the minimum curvature over the entire element is zero.
    constexpr auto x = nodal::detail::Line<4>::nodes;
    double const b = std::pow((1 + x[1]) / 2, 3);
    double const c = std::pow((1 + x[2]) / 2, 3);
    EXPECT_GT(nodal::detail::curvatureAllowance<DensityBounds::curvature>(0., b, c, 1.), 0.);
    EXPECT_NEAR(nodal::detail::curvatureAllowance<DensityBounds::cubic>(0., b, c, 1.), 0., 1.e-15);
}

TEST(NodalHydro, SensorFreeBoundsAdvectSmoothContactAtFourthOrder) {
    auto const error = []<nodal::DensityBounds policy>(int cells) {
        nodal::SimdHydro<1, 4, policy> grid(
            cells, RiemannSolver::hllc, nodal::Integrator::ssprk104);
        auto const rho = [](double x) { return 1 + 0.2 * std::sin(2 * std::numbers::pi * x); };
        grid.initialize([&](auto const &x, size_t) { return gas(rho(x[0]), 1); });
        for (int step = 0; step < 4 * cells; ++step) {
            EXPECT_DOUBLE_EQ(grid.advance(0.25 / cells, 1.2 / 6), 0.25 / cells);
        }
        double l1 = 0;
        grid.visit([&](size_t i, auto const &x, double w) {
            l1 += w * std::abs(grid.state()[i].getDensity() - rho(x[0]));
        });
        return l1;
    };
    using nodal::DensityBounds;
    auto const check = [&]<DensityBounds policy>() {
        double const e16 = error.template operator()<policy>(16);
        double const e32 = error.template operator()<policy>(32);
        double const e64 = error.template operator()<policy>(64);
        EXPECT_LT(e32, e16 / 14);
        EXPECT_LT(e64, e32 / 14);
        EXPECT_LT(e64, 1.e-8);
    };
    check.template operator()<DensityBounds::relaxed>();
    check.template operator()<DensityBounds::curvature>();
    check.template operator()<DensityBounds::cubic>();
}

TEST(NodalHydro, FctRescalesTowardLowStateForPressureAndTracer) {
    auto const low = gas(1);
    for (int const field : {0, 1, 2, 3}) {
        State delta;
        delta[field] = -4;
        double const factor = nodal::detail::positivityFactor(low, delta, 1);
        ASSERT_GT(factor, 0);
        ASSERT_LT(factor, 1);
        State const corrected = low + factor * delta;
        EXPECT_GE(corrected.getDensity(), 0.1);
        EXPECT_GE(corrected.getTau(), 0.1 * low.getTau());
        EXPECT_GE(corrected.energyResidual(1 / corrected.getDensity()), 0.1 * low.getEnergy());
        EXPECT_EQ(nodal::detail::positivityFactor(low, delta, factor), factor);
    }
}

TEST(NodalHydro, FctOrderOneHasNoInternalCorrection) {
    nodal::Hydro<1, 1> fv(8, nodal::Method::fv), fct(8, nodal::Method::fct);
    auto const initial = [](auto const &x, size_t) { return initSodShockTube<double, 1>(x); };
    fv.initialize(initial);
    fct.initialize(initial);
    ASSERT_EQ(fv.advance(0.001), fct.advance(0.001, 0.06));
    for (size_t i = 0; i < fv.state().size(); ++i) {
        for (int f = 0; f < State::kFields; ++f) {
            EXPECT_NEAR(fv.state()[i][f], fct.state()[i][f], 1.e-14);
        }
    }
    EXPECT_EQ(fct.statistics().interfaces, 0u);
}

TEST(NodalHydro, FctRejectsInvalidPredictorWithoutChangingAcceptedState) {
    nodal::Hydro<1, 4> grid(2, nodal::Method::fct);
    grid.initialize([](auto const &, size_t i) { return i < 4 ? gas(1) : gas(0.125, 0, 0.1); });
    auto const before = grid.state();
    EXPECT_THROW(grid.advance(1, 1), std::domain_error);
    EXPECT_EQ(grid.state(), before);
    EXPECT_EQ(grid.statistics().interfaces, 0u);
    EXPECT_NEAR(grid.advance(1, 0.06), 0.06 * 0.5 / std::sqrt(State::kGamma), 1.e-15);
}

template <int N>
void checkFctShock() {
    nodal::Hydro<2, N> grid(8, nodal::Method::fct);
    grid.initialize([](auto const &, size_t i) {
        size_t const phase = (i / (8 * N) + i % (8 * N)) % (8 * N);
        return initSodShockTube<double, 2>({phase < 4 * N ? 0.0 : 0.5});
    });
    auto const before = grid.integral();
    for (int step = 0; step < 8; ++step) {
        grid.advance(0.01, 0.06);
        for (auto const &u : grid.state()) {
            ASSERT_GT(u.getDensity(), 0);
            EXPECT_GT(u.getTau(), 0);
            EXPECT_GT(u.energyResidual(1 / u.getDensity()), 0);
        }
    }
    auto const after = grid.integral();
    for (size_t f = 0; f < after.size(); ++f) {
        EXPECT_NEAR(before[f], after[f], 4.e-14);
    }
    if constexpr (N == 4) {
        EXPECT_GT(grid.statistics().limited, 0u);
        EXPECT_LT(grid.statistics().limited, grid.statistics().interfaces);
    }
}

TEST(NodalHydro, FctShockIsConservativeAndPositive) {
    checkFctShock<2>();
    checkFctShock<3>();
    checkFctShock<4>();
}

TEST(NodalHydro, SodImprovesOverSubcellFiniteVolume) {
    EXPECT_LT(sod<4>(nodal::Method::limited), 0.7 * sod<4>(nodal::Method::fv));
}

double wave(int cells, nodal::Method method) {
    nodal::Hydro<1, 4> grid(cells, method);
    auto const rho = [](double x) { return 1 + 0.2 * std::sin(2 * std::numbers::pi * x); };
    grid.initialize([&](auto const &x, size_t) { return gas(rho(x[0]), 1); });
    double t = 0;
    while (t < 0.1) {
        t += grid.advance(0.1 - t, method == nodal::Method::fct ? 0.06 : 0.8);
    }
    double error = 0;
    grid.visit([&](size_t i, auto const &x, double w) {
        error += w * std::abs(grid.state()[i].getDensity() - rho(x[0] - t));
    });
    return error;
}

TEST(NodalHydro, SmoothContactRefinement) {
    auto const measure = [&](nodal::Method method, std::string const &label) {
        double const coarse = wave(16, method);
        double const fine = wave(32, method);
        std::ostringstream values;
        values << coarse << " " << fine;
        RecordProperty(label, values.str());
        EXPECT_LT(fine, coarse / (method == nodal::Method::limited ? 1.8 : 8));
        return fine;
    };
    double const dg = measure(nodal::Method::dg, "dg");
    double const sensor = measure(nodal::Method::sensor, "sensor");
    double const fct = measure(nodal::Method::fct, "fct");
    double const strict = measure(nodal::Method::limited, "limited");
    EXPECT_NEAR(sensor, dg, 1.e-12);
    EXPECT_LT(sensor, strict);
    EXPECT_LT(fct, strict);
}

TEST(NodalHydro, SensorStillLimitsShocks) {
    nodal::Hydro<1, 4> grid(8, nodal::Method::sensor);
    grid.initialize(
        [](auto const &, size_t i) { return initSodShockTube<double, 1>({(i / 4 + 0.5) / 8}); });
    grid.advance(0.01);
    EXPECT_GT(grid.statistics().limited, 0u);
    EXPECT_LT(grid.statistics().limited, grid.statistics().interfaces);
}

TEST(NodalHydro, SmoothLinesStillEnforcePositivity) {
    auto const bar = gas(1);
    State d;
    d.setDensity(2);
    d.setEnergy(-2);
    double const theta = nodal::detail::fraction(bar, d, 1, 1, 1, 1, false);
    EXPECT_GT(theta, 0);
    EXPECT_LT(theta, 0.5);
}

TEST(NodalHydro, RejectsInvalidDataAndStep) {
    using Solver = nodal::Hydro<1, 2>;
    EXPECT_THROW(Solver(0), std::invalid_argument);
    Solver grid(1);
    EXPECT_THROW(grid.initialize([](auto const &, size_t) { return State{}; }), std::domain_error);
    EXPECT_THROW(grid.advance(0.01, 1.1), std::invalid_argument);
}

template <int D, int N, nodal::DensityBounds policy = nodal::DensityBounds::sensor>
void checkSimdFct(int cells) {
    nodal::Hydro<D, N, policy> scalar(cells, nodal::Method::fct);
    nodal::SimdHydro<D, N, policy> packed(cells);
    auto const initial = [](auto const &x, size_t i) {
        auto u = initSodShockTube<double, D>({(i * 13 % 29) < 17 ? 0.0 : 0.5});
        u.setDensity(u.getDensity() + 0.001 * (i % 11));
        for (int a = 0; a < D; ++a) {
            u.setMomentum(a, u.getDensity() * (0.08 * x[a] - 0.03 * a));
        }
        return u;
    };
    scalar.initialize(initial);
    packed.initialize(initial);
    auto const before = scalar.integral();
    for (int step = 0; step < 3; ++step) {
        double const dt = scalar.advance(1, 0.06);
        ASSERT_NEAR(packed.advance(1, 0.06), dt, 1.e-14);
        for (size_t i = 0; i < scalar.state().size(); ++i) {
            auto const u = packed.state()[i];
            for (int f = 0; f < D + 3; ++f) {
                ASSERT_NEAR(u[f], scalar.state()[i][f], 2.e-12) << step << " " << i << " " << f;
            }
        }
    }
    auto const after = packed.integral();
    for (int f = 0; f < D + 3; ++f) {
        EXPECT_NEAR(after[f], before[f], 4.e-14);
    }
    auto const &stats = packed.statistics();
    EXPECT_EQ(stats.interfaces, scalar.statistics().interfaces);
    EXPECT_GT(stats.limited, 0u);
    EXPECT_LT(stats.limited, stats.interfaces);
    EXPECT_NEAR(stats.minPressure, scalar.statistics().minPressure, 2.e-12);
    EXPECT_NEAR(stats.minPredictorPressure, scalar.statistics().minPredictorPressure, 2.e-12);
}

TEST(NodalHydro, SimdFctMatchesScalarAcrossPeriodicFacesAndTails) {
    checkSimdFct<1, 3>(17);
    checkSimdFct<2, 4>(16);
    checkSimdFct<2, 4>(9);
    checkSimdFct<3, 2>(9);
    checkSimdFct<2, 4, nodal::DensityBounds::strict>(9);
    checkSimdFct<2, 4, nodal::DensityBounds::relaxed>(9);
    checkSimdFct<2, 4, nodal::DensityBounds::curvature>(9);
    checkSimdFct<2, 4, nodal::DensityBounds::cubic>(9);
}

TEST(NodalHydro, SimdFctRescalesOnlyTheAffectedElements) {
    nodal::Hydro<2, 4> scalar(8, nodal::Method::fct);
    nodal::SimdHydro<2, 4> packed(8);
    auto const initial = [](auto const &, size_t i) {
        auto u = initSodShockTube<double, 2>({0});
        u.setMomentum(1, 0.5);
        u.setTau(i == 34 ? 100 : 1 + 0.01 * (i % 7));
        return u;
    };
    scalar.initialize(initial);
    packed.initialize(initial);
    scalar.advance(1, 0.06);
    packed.advance(1, 0.06);
    ASSERT_GT(scalar.statistics().rescales, 0u);
    EXPECT_EQ(packed.statistics().rescales, scalar.statistics().rescales);
    for (size_t i = 0; i < scalar.state().size(); ++i) {
        EXPECT_NEAR(packed.state()[i].getTau(), scalar.state()[i].getTau(), 2.e-12);
    }
}

TEST(NodalHydro, SimdFctRejectsOneBadLaneWithoutCommitting) {
    nodal::SimdHydro<2, 4> grid(9);
    auto const initial = [](auto const &, size_t i) {
        return initSodShockTube<double, 2>({i == 31 ? 0.0 : 0.5});
    };
    grid.initialize(initial);
    EXPECT_THROW(grid.advance(1, 1), std::domain_error);
    EXPECT_EQ(grid.statistics().interfaces, 0u);
    for (size_t i = 0; i < 36 * 36; ++i) {
        EXPECT_EQ(grid.state()[i], initial(std::array<double, 2>{}, i));
    }
    EXPECT_GT(grid.advance(1, 0.06), 0);
}

TEST(NodalHydro, SimdHllcMatchesModalRk10Tableau) {
    // At one node per element FCT reduces to the periodic finite-volume operator.
    using RK = Rk10Stage4<double>;
    constexpr int cells = 9;
    using Row = std::array<EulerStateHLLC<double, 1>, cells>;
    nodal::SimdHydro<1, 1> grid(cells, RiemannSolver::hllc, nodal::Integrator::ssprk104);
    Row initial;
    double speed = 0;
    grid.initialize([&](auto const &x, size_t i) {
        double const a = 2 * std::numbers::pi * x[0];
        double const v = 0.2 * std::sin(a);
        auto const u = gas(1 + 0.1 * std::cos(a), v, 1 - 0.1 * std::sin(2 * a));
        initial[i] = u;
        speed = std::max(
            speed, std::abs(v) + std::sqrt(State::kGamma * u.getPressure() / u.getDensity()));
        return u;
    });
    double const dt = RK::cfl() / (7 * cells * speed);
    ASSERT_NEAR(grid.advance(1, 1.0 / 7), dt, 1.e-15);
    std::array<Row, RK::stageCount()> delta;
    Row expected = initial;
    for (int s = 0; s < RK::stageCount(); ++s) {
        Row stage = initial;
        for (int j = 0; j < s; ++j) {
            for (int i = 0; i < cells; ++i) {
                stage[i] += RK::a(s, j) * delta[j][i];
            }
        }
        auto left = solveRiemannProblem(stage.back(), stage.front(), 0);
        for (int i = 0; i < cells; ++i) {
            auto const right = solveRiemannProblem(stage[i], stage[(i + 1) % cells], 0);
            delta[s][i] = (dt * cells) * (left - right);
            expected[i] += RK::b(s) * delta[s][i];
            left = right;
        }
    }
    for (int i = 0; i < cells; ++i) {
        for (int f = 0; f < State::kFields; ++f) {
            EXPECT_NEAR(grid.state()[i][f], expected[i][f], 2.e-14) << i << " " << f;
        }
    }
}

TEST(NodalHydro, SimdHllcPreservesStationaryElementContacts) {
    for (auto const rk : {nodal::Integrator::ssprk3, nodal::Integrator::ssprk104}) {
        nodal::SimdHydro<2, 4> grid(9, RiemannSolver::hllc, rk);
        auto const initial = [](auto const &, size_t i) {
            constexpr size_t width = 9 * 4;
            auto u = initSodShockTube<double, 2>({0});
            u.setDensity((i / width / 4 + i % width / 4) % 2 ? 0.25 : 1.0);
            return u;
        };
        grid.initialize(initial);
        EXPECT_EQ(grid.advance(0.0005, 1.0 / 7), 0.0005);
        for (size_t i = 0; i < grid.state().size(); ++i) {
            EXPECT_NEAR(grid.state()[i].getDensity(),
                initial(std::array<double, 2>{}, i).getDensity(), 1.e-14);
        }
    }
}

template <RiemannSolver subcell, typename ShockControl = TransverseShocks<2>>
void checkTransverseContact() {
    constexpr size_t cells = 9;
    constexpr size_t width = 2 * cells;
    using Grid = nodal::SimdHydro<2, 2, nodal::DensityBounds::sensor, subcell, ShockControl>;
    using RK = nodal::Integrator;
    using Correction = nodal::AderCorrection;
    for (int axis : {0, 1}) {
        auto const run = [&](RK rk, int steps, Correction correction) {
            Grid grid(cells, RiemannSolver::hllc, rk, steps, correction);
            grid.initialize([axis, cells](auto const &, size_t i) {
                std::array<size_t, 2> const cell{i / width / 2, i % width / 2};
                // Both the shock and the transverse contact cross periodic seams.
                bool const hot = cell[axis] < 4;
                double const rho = cell[1 - axis] == cells - 1 ? 0.5 : 1;
                double const v = hot ? -1 : 0;
                double const internal = (hot ? 4 : 1) * Grid::State::kInverseGammaMinusOne;
                typename Grid::State u;
                u.setDensity(rho);
                u.setMomentum(axis, rho * v);
                u.setEnergy(internal + 0.5 * rho * v * v);
                u.setTau(Grid::State::entropyTracer(internal));
                return u;
            });
            auto const before = grid.integral();
            constexpr double dt = 1e-6;
            ASSERT_EQ(grid.advance(dt), dt);
            auto const after = grid.integral();
            for (size_t f = 0; f < after.size(); ++f) {
                EXPECT_NEAR(after[f], before[f], 2e-14);
            }
            auto const mean = [&](size_t i, size_t j) {
                size_t const base = axis == 0 ? 2 * (i * width + j) : 2 * (j * width + i);
                double sum = 0;
                for (size_t offset : {size_t(0), size_t(1), width, width + 1}) {
                    sum += grid.state()[base + offset].getDensity();
                }
                return 0.25 * sum;
            };
            // Identical normal fluxes at j=0 and j=2. Only j=0 can lose
            // mass by transverse diffusion. Far from the shock it must not.
            EXPECT_LT(mean(8, 0) - mean(8, 2), -0.1 * dt * cells);
            EXPECT_NEAR(mean(6, 0), mean(6, 2), 1e-12);
        };
        run(RK::ssprk3, 1, Correction::fullStep);
        run(RK::ader, 1, Correction::fullStep);
        run(RK::ader, 2, Correction::fullStep);
        run(RK::ader, 2, Correction::substep);
    }
}

TEST(NodalHydro, AdcConservesAcrossPeriodicSeams) {
    checkTransverseContact<RiemannSolver::llf, HllcAdc<>>();
}

TEST(NodalHydro, HllcDiffusesTransverseContactOnlyAtCompression) {
    checkTransverseContact<RiemannSolver::llf>();
    checkTransverseContact<RiemannSolver::hllc>();
}

namespace {
void checkStationarySubcellContacts(auto &grid) {
    auto const initial = [](auto const &, size_t i) {
        auto u = initSodShockTube<double, 2>({0});
        u.setDensity((i / 36 + i % 36) % 2 ? 0.25 : 1.0);
        return u;
    };
    grid.initialize(initial);
    ASSERT_GT(grid.advance(1, 0.06), 0);
    for (size_t i = 0; i < grid.state().size(); ++i) {
        auto const expected = initial(std::array<double, 2>{}, i);
        for (int f = 0; f < 5; ++f) {
            EXPECT_NEAR(grid.state()[i][f], expected[f], 2.e-14);
        }
    }
    EXPECT_EQ(grid.statistics().limited, 0u);
}

}    // namespace

TEST(NodalHydro, SimdHllcPreservesStationarySubcellContacts) {
    nodal::SimdHydro<2, 4, nodal::DensityBounds::sensor, RiemannSolver::hllc> grid(
        9, RiemannSolver::hllc, nodal::Integrator::ssprk104);
    checkStationarySubcellContacts(grid);
}

TEST(NodalHydro, SubcycledHllcPreservesStationarySubcellContacts) {
    nodal::SimdHydro<2, 4, nodal::DensityBounds::cubic, RiemannSolver::hllc> grid(
        9, RiemannSolver::hllc, nodal::Integrator::ader, 3);
    checkStationarySubcellContacts(grid);
}

TEST(NodalHydro, Rk10SharesFluxesAcrossPeriodicScratchRows) {
    using Grid = nodal::SimdHydro<2, 4, nodal::DensityBounds::cubic>;
    // A power-of-two refinement keeps dt/h identical on both grids.
    // A five-row tile fits in scratch, while 20 rows force repeated
    // wraparound and exercise both native SIMD packs and a scalar tail.
    constexpr int cells = 5, copies = 4;
    constexpr size_t width = 4 * cells, tiledWidth = copies * width;
    auto const local = [](size_t i) {
        return (i / tiledWidth % width) * width + i % width;
    };
    auto const initial = [](size_t i) {
        size_t const phase = (i / width + 2 * (i % width)) % width;
        return initSodShockTube<double, 2>({phase < width / 2 ? 0.0 : 0.5});
    };
    for (auto const flux : {RiemannSolver::llf, RiemannSolver::hllc}) {
        Grid small(cells, flux, nodal::Integrator::ssprk104);
        Grid tiled(copies * cells, flux, nodal::Integrator::ssprk104);
        small.initialize([&](auto const &, size_t i) { return initial(i); });
        tiled.initialize([&](auto const &, size_t i) { return initial(local(i)); });
        for (int step = 0; step < 3; ++step) {
            double const dt = small.advance(1, 0.06);
            EXPECT_NEAR(dt, copies * tiled.advance(1, 0.06), 1.e-14);
            for (size_t i = 0; i < tiled.state().size(); ++i) {
                auto const a = small.state()[local(i)];
                auto const b = tiled.state()[i];
                for (int f = 0; f < Grid::State::kFields; ++f) {
                    ASSERT_NEAR(a[f], b[f], 2.e-12) << step << " " << i << " " << f;
                }
            }
        }
        EXPECT_EQ(tiled.statistics().interfaces, copies * copies * small.statistics().interfaces);
        EXPECT_GT(tiled.statistics().limited, 0u);
    }
}

TEST(NodalHydro, SimdRk10RejectsThenConservesPositiveShock) {
    for (auto const flux : {RiemannSolver::llf, RiemannSolver::hllc}) {
        nodal::SimdHydro<2, 4> grid(9, flux, nodal::Integrator::ssprk104);
        auto const initial = [](auto const &, size_t i) {
            constexpr size_t width = 9 * 4;
            return initSodShockTube<double, 2>(
                {(i / width + i % width) % width < width / 2 ? 0.0 : 0.5});
        };
        grid.initialize(initial);
        auto const before = grid.integral();
        EXPECT_THROW(grid.advance(1, 1), std::domain_error);
        EXPECT_EQ(grid.statistics().interfaces, 0u);
        for (size_t i = 0; i < grid.state().size(); ++i) {
            EXPECT_EQ(grid.state()[i], initial(std::array<double, 2>{}, i));
        }
        for (int i = 0; i < 2; ++i) {
            ASSERT_GT(grid.advance(1, 0.05), 0);
        }
        auto const after = grid.integral();
        for (size_t f = 0; f < after.size(); ++f) {
            EXPECT_NEAR(after[f], before[f], 4.e-14);
        }
        auto const &stats = grid.statistics();
        EXPECT_EQ(stats.interfaces, 2u * Rk10Stage4<double>::stageCount() * 9 * 9 * (2 * 4 * 3));
        EXPECT_GT(stats.limited, 0u);
        EXPECT_GT(stats.minPredictorPressure, 0);
        EXPECT_GT(stats.minDensity, 0);
        EXPECT_GT(stats.minPressure, 0);
        EXPECT_GT(stats.minTau, 0);
    }
}

TEST(NodalHydro, AderPredictsCubicContactAndFallsBackOnlyInFailedLane) {
    using Predictor = nodal::detail::AderPredictor<1, 4>;
    using V = std::experimental::fixed_size_simd<double, 2>;
    auto const rho = [](double x) { return 1 + 0.2 * x * x * x; };
    auto const x = [](int i) { return 0.5 * (1 + nodal::detail::Line<4>::nodes[i]); };
    Predictor::Element<V> initial;
    for (int i = 0; i < 4; ++i) {
        auto const cubic = gas(rho(x(i)), 1);
        // The linear extrapolation becomes negative at the left end of the element.
        auto const steep = gas(0.01 + 2 * x(i), 1);
        for (int f = 0; f < State::kFields; ++f) {
            initial[i][f][0] = cubic[f];
            initial[i][f][1] = steep[f];
        }
    }
    size_t fallbacks = 0;
    constexpr double dtOverH = 0.1;
    auto const q = Predictor::predict<V>(initial, dtOverH, fallbacks);
    EXPECT_EQ(fallbacks, 1u);
    for (int i = 0; i < 4; ++i) {
        double mean = 0;
        for (int t = 0; t < 4; ++t) {
            double const shift = 0.5 * dtOverH * (1 + Predictor::Time::nodes[t]);
            EXPECT_NEAR(q[t][i].getDensity()[0], rho(x(i) - shift), 2.e-14);
            mean += Predictor::weights[t] * q[t][i].getDensity()[0];
            for (int f = 0; f < State::kFields; ++f) {
                EXPECT_EQ(q[t][i][f][1], double(initial[i][f][1]));
            }
        }
        auto const primitive = [](double y) { return y + 0.05 * y * y * y * y; };
        EXPECT_NEAR(mean, (primitive(x(i)) - primitive(x(i) - dtOverH)) / dtOverH, 2.e-14);
    }
}

TEST(NodalHydro, SimdAderAdvectsSmoothContact) {
    auto const error = [](int cells) {
        nodal::SimdHydro<1, 4> grid(cells, RiemannSolver::hllc, nodal::Integrator::ader);
        auto const rho = [](double x) { return 1 + 0.2 * std::sin(2 * std::numbers::pi * x); };
        grid.initialize([&](auto const &x, size_t) { return gas(rho(x[0]), 1); });
        double t = 0;
        while (t < 0.1) {
            t += grid.advance(0.1 - t, 1.0 / 7);
        }
        double l1 = 0;
        grid.visit([&](size_t i, auto const &x, double w) {
            l1 += w * std::abs(grid.state()[i].getDensity() - rho(x[0] - t));
        });
        return l1;
    };
    double const coarse = error(16), medium = error(32), fine = error(64);
    std::ostringstream values;
    values << coarse << " " << medium << " " << fine;
    RecordProperty("ader_contact_l1", values.str());
    EXPECT_LT(medium, coarse / 8);
    EXPECT_LT(fine, medium / 8);
}

template <nodal::DensityBounds policy>
void checkAderShock(int substeps = 1,
    nodal::AderCorrection correction = nodal::AderCorrection::fullStep) {
    constexpr int cells = 9;
    nodal::SimdHydro<2, 4, policy> grid(
        cells, RiemannSolver::hllc, nodal::Integrator::ader, substeps, correction);
    grid.initialize([](auto const &, size_t i) {
        constexpr size_t width = 4 * cells;
        return initSodShockTube<double, 2>(
            {(i / width + i % width) % width < width / 2 ? 0.0 : 0.5});
    });
    auto const before = grid.integral();
    constexpr double cfl = 0.04;
    EXPECT_NEAR(grid.advance(1, cfl), cfl / (2 * cells * std::sqrt(State::kGamma)), 1.e-15);
    for (int step = 1; step < 4; ++step) {
        ASSERT_GT(grid.advance(1, cfl), 0);
    }
    auto const after = grid.integral();
    for (size_t f = 0; f < after.size(); ++f) {
        EXPECT_NEAR(after[f], before[f], 4.e-14);
    }
    EXPECT_GT(grid.statistics().limited, 0u);
    for (size_t i = 0; i < grid.state().size(); ++i) {
        auto const u = grid.state()[i];
        ASSERT_GT(u.getDensity(), 0);
        ASSERT_GT(u.energyResidual(1 / u.getDensity()), 0);
        ASSERT_GT(u.getTau(), 0);
    }
}

TEST(NodalHydro, SimdAderConservesPositiveTiltedShockAcrossTail) {
    checkAderShock<nodal::DensityBounds::sensor>();
}

TEST(NodalHydro, SimdAderCubicConservesPositiveTiltedShockAcrossTail) {
    checkAderShock<nodal::DensityBounds::cubic>();
}

TEST(NodalHydro, SubcycledAderConservesPositiveTiltedShockAcrossTail) {
    for (int m : {2, 3, 8}) {
        checkAderShock<nodal::DensityBounds::cubic>(m);
        checkAderShock<nodal::DensityBounds::cubic>(m, nodal::AderCorrection::substep);
    }
}

TEST(NodalHydro, PairedAderMatchesPeriodicCopiesAcrossScratchRows) {
    using Grid = nodal::SimdHydro<2, 4, nodal::DensityBounds::cubic>;
    // The small domain fits entirely in scratch. Three copies in each
    // direction force reuse across the periodic seam and across SIMD packs.
    constexpr int cells = 7, copies = 3;
    constexpr size_t width = 4 * cells, tiledWidth = copies * width;
    auto const local = [](size_t i) {
        return (i / tiledWidth % width) * width + i % width;
    };
    auto const initial = [](size_t i) {
        size_t const phase = (2 * (i / width) + i % width) % width;
        return initSodShockTube<double, 2>({phase < width / 2 ? 0.0 : 0.5});
    };
    for (auto const flux : {RiemannSolver::llf, RiemannSolver::hllc}) {
        Grid small(cells, flux, nodal::Integrator::ader, 2, nodal::AderCorrection::substep);
        Grid tiled(copies * cells, flux, nodal::Integrator::ader, 2, nodal::AderCorrection::substep);
        small.initialize([&](auto const &, size_t i) { return initial(i); });
        tiled.initialize([&](auto const &, size_t i) { return initial(local(i)); });
        for (int step = 0; step < 5; ++step) {
            double const dt = small.advance(1, 0.06);
            EXPECT_NEAR(dt, copies * tiled.advance(1, 0.06), 1.e-14);
            for (size_t i = 0; i < tiled.state().size(); ++i) {
                auto const a = small.state()[local(i)];
                auto const b = tiled.state()[i];
                for (int f = 0; f < Grid::State::kFields; ++f) {
                    ASSERT_NEAR(a[f], b[f], 2.e-12) << step << " " << i << " " << f;
                }
            }
        }
        EXPECT_GT(tiled.statistics().limited, 0u);
    }
}

TEST(NodalHydro, SubcycledReferenceCancelsWhenCorrectionIsUnlimited) {
    using Grid = nodal::SimdHydro<1, 4>;
    // Each element is initially constant. A face discontinuity changes
    // internal LLF fluxes on substep two even in a constant element.
    auto const initial = [](auto const &, size_t i) { return gas(i / 4 < 5 ? 1.0 : 0.9, 0.6); };
    Grid single(9, RiemannSolver::hllc, nodal::Integrator::ader);
    single.initialize(initial);
    double const dt = single.advance(1, 0.08);
    for (int m : {2, 3, 8}) {
        Grid grid(9, RiemannSolver::hllc, nodal::Integrator::ader, m);
        grid.initialize(initial);
        EXPECT_DOUBLE_EQ(grid.advance(1, 0.08), dt);
        EXPECT_EQ(grid.statistics().limited, 0u);
        EXPECT_EQ(grid.statistics().interfaces, 9u * 3);
        for (size_t i = 0; i < grid.state().size(); ++i) {
            for (int f = 0; f < State::kFields; ++f) {
                EXPECT_NEAR(grid.state()[i][f], single.state()[i][f], 5.e-14);
            }
        }
    }
}

TEST(NodalHydro, AderIntervalAveragesIntegrateFluxPolynomials) {
    using Predictor = nodal::detail::AderPredictor<1, 4>;
    for (int m : {1, 2, 3, 5, 12}) {
        std::array<double, 4> sum{};
        for (int s = 0; s < m; ++s) {
            auto const row = Predictor::intervalWeights(s, m);
            double const x = (2.0 * s + 1) / m - 1;
            double const d2 = 1.0 / (m * m);
            std::array<double, 4> const exact{1, x, x * x + d2 / 3, x * (x * x + d2)};
            std::array<double, 4> integral{};
            for (int i = 0; i < 4; ++i) {
                sum[i] += row[i] / m;
                double term = row[i];
                for (int k = 0; k < 4; ++k) {
                    integral[k] += term;
                    term *= Predictor::Time::nodes[i];
                }
            }
            for (int k = 0; k < 4; ++k) {
                EXPECT_NEAR(integral[k], exact[k], 2.e-15);
            }
        }
        for (int i = 0; i < 4; ++i) {
            EXPECT_NEAR(sum[i], Predictor::weights[i], 2.e-15);
        }
    }
}

TEST(NodalHydro, AderSubstepCorrectionPreservesElementMeansAtShock) {
    using Grid = nodal::SimdHydro<1, 4, nodal::DensityBounds::cubic>;
    auto const initial = [](auto const &, size_t i) {
        return i < 17 ? gas(1, 0.1) : gas(0.125, 0, 0.1);
    };
    Grid one(9, RiemannSolver::hllc, nodal::Integrator::ader);
    Grid split(9, RiemannSolver::hllc, nodal::Integrator::ader, 5,
        nodal::AderCorrection::substep);
    one.initialize(initial);
    split.initialize(initial);
    double const dt = one.advance(1, 0.08);
    EXPECT_DOUBLE_EQ(split.advance(1, 0.08), dt);
    EXPECT_EQ(split.statistics().interfaces, 5 * one.statistics().interfaces);
    EXPECT_GT(split.statistics().limited, 0u);
    double change = 0;
    for (size_t j = 0; j < 9; ++j) {
        State diff{};
        for (int k = 0; k < 4; ++k) {
            size_t const i = j * 4 + k;
            auto const delta = split.state()[i] - one.state()[i];
            diff += Grid::DG::weights[k] * delta;
            change += std::abs(delta.getDensity());
        }
        for (int f = 0; f < State::kFields; ++f) {
            EXPECT_NEAR(diff[f], 0, 1.e-13);
        }
    }
    EXPECT_GT(change, 1.e-7);
}

void checkSmoothAderAverage(int m, nodal::AderCorrection correction) {
    using Grid = nodal::SimdHydro<1, 4, nodal::DensityBounds::cubic>;
    auto const initial = [](auto const &x, size_t) {
        return gas(1 + 0.1 * std::sin(2 * std::numbers::pi * x[0]), 1);
    };
    Grid single(32, RiemannSolver::hllc, nodal::Integrator::ader);
    Grid split(32, RiemannSolver::hllc, nodal::Integrator::ader, m, correction);
    single.initialize(initial);
    split.initialize(initial);
    for (int n = 0; n < 4; ++n) {
        double const dt = single.advance(1, 0.12);
        EXPECT_NEAR(split.advance(dt, 0.12), dt, 1.e-15);
    }
    EXPECT_EQ(single.statistics().limited, 0u);
    EXPECT_EQ(split.statistics().limited, 0u);
    for (size_t i = 0; i < single.state().size(); ++i) {
        for (int f = 0; f < State::kFields; ++f) {
            EXPECT_NEAR(single.state()[i][f], split.state()[i][f], 1.e-13);
        }
    }
}

TEST(NodalHydro, SubcycledReferencePreservesSmoothAderTimeAverage) {
    checkSmoothAderAverage(3, nodal::AderCorrection::fullStep);
    for (int m : {1, 2, 3, 5, 12}) {
        checkSmoothAderAverage(m, nodal::AderCorrection::substep);
    }
}

void checkRejectedAderStep(nodal::AderCorrection correction) {
    using Grid = nodal::SimdHydro<1, 4, nodal::DensityBounds::cubic>;
    EXPECT_THROW(Grid(9, RiemannSolver::hllc, nodal::Integrator::ader, 0), std::invalid_argument);
    EXPECT_THROW(
        Grid(9, RiemannSolver::hllc, nodal::Integrator::ssprk104, 2), std::invalid_argument);
    EXPECT_THROW(Grid(9, RiemannSolver::hllc, nodal::Integrator::ssprk104, 1,
                     nodal::AderCorrection::substep),
        std::invalid_argument);
    int const m = correction == nodal::AderCorrection::substep ? 8 : 12;
    Grid grid(9, RiemannSolver::hllc, nodal::Integrator::ader, m, correction);
    auto const initial = [](auto const &, size_t i) {
        return gas(i / 4 < 5 ? 1.0 : 0.125, 0, i / 4 < 5 ? 1.0 : 0.1);
    };
    grid.initialize(initial);
    try {
        grid.advance(1, 1);
        FAIL() << "Expected an invalid FV reference";
    } catch (std::domain_error const &e) {
        std::string const message(e.what());
        EXPECT_TRUE(message.starts_with("Nonpositive predictor")) << message;
        EXPECT_FALSE(message.ends_with("stage 1")) << message;
    }
    EXPECT_EQ(grid.statistics().interfaces, 0u);
    EXPECT_EQ(grid.statistics().predictorFallbacks, 0u);
    for (size_t i = 0; i < grid.state().size(); ++i) {
        EXPECT_EQ(grid.state()[i], initial(std::array<double, 1>{}, i));
    }
    EXPECT_GT(grid.advance(1, 0.05), 0);
}

TEST(NodalHydro, SubcycledAderRejectsInvalidReferenceAtomically) {
    checkRejectedAderStep(nodal::AderCorrection::fullStep);
    checkRejectedAderStep(nodal::AderCorrection::substep);
}

}    // namespace
