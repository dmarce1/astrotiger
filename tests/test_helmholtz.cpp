#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <stdexcept>

#include <gtest/gtest.h>
#include <helmholtz/eos.hpp>
#include <hpx/hpx_init.hpp>

#include "helmholtz_state.hpp"
#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"

namespace {

using Gas = HelmholtzState<double, 2>;

TEST(Helmholtz, RecoversTotalEnergyPressureAndIsentropicSoundSpeed) {
    helmholtz::Eos const eos;
    auto& h = globalOptions.hydro;
    auto const saved = h;
    for (auto const input :
        {helmholtz::Input{3.1e7, 2.3e3, 4, 2}, helmholtz::Input{2.7e8, 1.3e6, 12, 6},
            helmholtz::Input{1.3e9, 2.1e7, 16, 8}, helmholtz::Input{5.3e9, 8.7e3, 56, 26}}) {
        h.abar = input.abar;
        h.zbar = input.zbar;
        auto const ref = eos.evaluate(input);
        double const v2 = h.velocityUnit * h.velocityUnit;
        double const rho = input.density / h.densityUnit;
        double const p = ref.total.pressure.value / (h.densityUnit * v2);
        double const e = ref.total.energy.value / v2;
        auto const gas = stellar_eos::fromEnergy(rho, e);
        EXPECT_NEAR(gas.temperature / input.temperature, 1, 3e-8);
        EXPECT_NEAR(gas.pressure / p, 1, 2e-10);
        EXPECT_NEAR(stellar_eos::fromPressure(rho, p).energy / e, 1, 2e-10);
        auto const& s = ref.total.entropy;
        auto const& pressure = ref.total.pressure;
        double const dp =
            pressure.d_density - pressure.d_temperature * s.d_density / s.d_temperature;
        EXPECT_NEAR(gas.sound * gas.sound * v2 / dp, 1, 2e-10);
    }
    h = saved;
}

TEST(Helmholtz, LocalCompositionEntersBothInversionsAndCacheKey) {
    auto const c = chemistry::Composition::parse("H2,He-4");
    auto const plasma = c.plasma(std::array{1., 3.}, 0);
    auto const helium = c.plasma(std::array{0., 2.}, 0);
    auto const& h = getOptions().hydro;
    helmholtz::Eos const eos;
    auto const ref = eos.evaluate({1.e8, h.densityUnit, plasma.abar, plasma.zbar});
    double const energy = ref.total.energy.value / (h.velocityUnit * h.velocityUnit);
    double const pressure = ref.total.pressure.value / (h.densityUnit * h.velocityUnit * h.velocityUnit);
    auto const state = Gas::fromPrimitive(1., {}, pressure, plasma);
    EXPECT_NEAR(state.getEnergy() / energy, 1., 2e-10);
    auto const first = state.close(plasma);
    EXPECT_NEAR(first.pressure / pressure, 1., 2e-10);
    EXPECT_NEAR(first.sound * h.velocityUnit / ref.response.newtonian_sound_speed, 1., 2e-10);
    auto const other = state.close(helium);
    EXPECT_GT(std::abs(other.sound - first.sound), 1e-6);
    EXPECT_EQ(state.close(plasma).pressure, first.pressure);
}

TEST(Helmholtz, MovingFluidUsesThermalEnergyAndBothAcousticCones) {
    auto const u = Gas::fromPrimitive(1.2, {0.3, -0.4}, 1.5);
    auto const gas = u.close();
    EXPECT_NEAR(gas.pressure, 1.5, 1e-10);
    EXPECT_NEAR(u.getEnergy() / 1.2 - 0.125, stellar_eos::fromPressure(1.2, 1.5).energy, 1e-12);
    auto const waves = u.eigenvalues(1, gas);
    EXPECT_NEAR(waves.lower(), -0.4 - gas.sound, 1e-14);
    EXPECT_NEAR(waves.upper(), -0.4 + gas.sound, 1e-14);
    auto const f = solveRiemannProblem(u, u, 1, gas, gas);
    EXPECT_NEAR(f.getDensity(), -0.48, 1e-14);
    EXPECT_NEAR(f[0], -0.144, 1e-14);
    EXPECT_NEAR(f[1], 1.5 + 0.192, 1e-10);
    EXPECT_NEAR(f.getEnergy(), -0.4 * (u.getEnergy() + 1.5), 1e-10);
    auto const left = Gas::fromPrimitive(1, {0, 0}, 1);
    auto const right = Gas::fromPrimitive(0.125, {0, 0}, 0.1);
    auto const a = left.close(), b = right.close();
    // Resting shock tube. The two bounds are -A and +A, so the left
    // star follows directly from the three Rankine-Hugoniot conditions.
    double const wave = std::max(a.sound, b.sound);
    double const speed = (a.pressure - b.pressure) / (1.125 * wave);
    double const pressure = (0.125 * a.pressure + b.pressure) / 1.125;
    double const mass = speed * wave / (wave + speed);
    auto const shock = solveRiemannProblem(left, right, 0, a, b);
    EXPECT_NEAR(shock.getDensity(), mass, 1e-13);
    EXPECT_NEAR(shock[0], pressure + speed * mass, 1e-13);
    EXPECT_NEAR(shock.getEnergy(), mass * (left.getEnergy() + pressure), 1e-13);
    auto const reflected = solveRiemannProblem(right, left, 0, b, a);
    EXPECT_NEAR(reflected.getDensity(), -mass, 1e-13);
    EXPECT_NEAR(reflected[0], shock[0], 1e-13);
    EXPECT_NEAR(reflected.getEnergy(), -shock.getEnergy(), 1e-13);
}

TEST(Helmholtz, NormalMomentumFluxRoundsOnceForBothSupersonicDirections) {
    // The exact square is 1 + 2^-26 + 2^-54. The pressure is half an ulp
    // at one, so rounding the square first would round the sum down.
    using V = std::experimental::fixed_size_simd<double, 4>;
    using Pack = HelmholtzState<V, 2>;
    constexpr double expected = 1 + 0x1p-26 + 0x1p-52;
    for (int axis : {0, 1}) {
        for (double const sign : {-1., 1.}) {
            Gas const u{{sign * (1 + 0x1p-27), sign * (1 + 0x1p-27), 1., 2.}};
            Gas::Closure const gas{0x1p-53, 0.5};
            EXPECT_EQ(u.flux(axis, gas)[axis], expected);
            EXPECT_EQ(solveRiemannProblem(u, u, axis, gas, gas)[axis], expected);
            Pack p;
            for (int f = 0; f < Gas::fieldCount(); ++f)
                p[f] = u[f];
            Pack::Closure const packed{V(gas.pressure), V(gas.sound)};
            auto const flux = solveRiemannProblem(p, p, axis, packed, packed);
            for (size_t lane = 0; lane < V::size(); ++lane)
                EXPECT_EQ(flux[axis][lane], expected);
        }
    }
}

TEST(Helmholtz, HllcResolvesStationaryAndMovingShearContacts) {
    for (int axis : {0, 1}) {
        for (double speed : {0.0, 0.3, -0.3}) {
            std::array<double, 2> vl{0.4, 0.4}, vr{-0.6, -0.6};
            vl[axis] = vr[axis] = speed;
            auto const left = Gas::fromPrimitive(1, vl, 1);
            auto const right = Gas::fromPrimitive(2, vr, 1);
            auto const a = left.close(), b = right.close();
            auto const flux = solveRiemannProblem(left, right, axis, a, b);
            auto const expected = speed >= 0 ? left.flux(axis, a) : right.flux(axis, b);
            for (int f = 0; f < Gas::fieldCount(); ++f) {
                EXPECT_NEAR(flux[f], expected[f], 2e-12);
            }
        }
    }
}

TEST(Helmholtz, HllcHandlesMixedSimdFansAndExpansionFallback) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    using Pack = HelmholtzState<V, 2>;
    Pack left, right;
    std::array<Gas, 4> expected;
    // Left and right supersonic flow, a moving contact and a strong
    // symmetric expansion with negative HLLC intermediate pressure.
    for (size_t i = 0; i < V::size(); ++i) {
        double const v = std::array{4.0, -4.0, -0.2, -4.0}[i];
        auto const l = Gas::fromPrimitive(1, {v, 0.25}, 1);
        auto const r = Gas::fromPrimitive(i == 3 ? 1 : 2, {i == 3 ? -v : v, -0.25}, 1);
        auto const a = l.close(), b = r.close();
        auto const fl = l.flux(0, a), fr = r.flux(0, b);
        expected[i] = v > 0 ? fl : fr;
        for (int f = 0; f < Gas::fieldCount(); ++f) {
            left[f][i] = l[f];
            right[f][i] = r[f];
            if (i == 3) {
                double const wave = -v + a.sound;
                expected[i][f] = 0.5 * (fl[f] + fr[f] - wave * (r[f] - l[f]));
            }
        }
    }
    std::feclearexcept(FE_ALL_EXCEPT);
    auto const flux = solveRiemannProblem(left, right, 0, left.close(), right.close());
    EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW), 0);
    for (size_t i = 0; i < V::size(); ++i) {
        for (int f = 0; f < Gas::fieldCount(); ++f) {
            EXPECT_NEAR(flux[f][i], expected[i][f], 2e-12);
        }
    }
}

TEST(Helmholtz, RejectsUnattainableStatesLaneByLane) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    auto const valid = Gas::fromPrimitive(1, {0, 0}, 1);
    HelmholtzState<V, 2> u;
    for (int f = 0; f < Gas::fieldCount(); ++f) {
        u[f] = valid[f];
    }
    u[2][1] = 0;
    u[0][2] = 10;
    u[3][3] = 1e-10;    // Positive, but below the degenerate energy at this density.
    auto const ok = u.realizable();
    EXPECT_TRUE(ok[0]);
    for (int i = 1; i < 4; ++i) {
        EXPECT_FALSE(ok[i]);
    }
    EXPECT_THROW(u.close(), std::domain_error);
    EXPECT_THROW(Gas::fromPrimitive(1, {0, 0}, 1e-10), std::domain_error);
    EXPECT_FALSE(stellar_eos::fromEnergy(1e16, 1).pressure);
    auto corrupt = valid;
    corrupt[0] = 1;
    corrupt[2] = 1e-310;
    std::feclearexcept(FE_ALL_EXCEPT);
    EXPECT_FALSE(corrupt.sanityCheck());
    EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW), 0);
}

TEST(Helmholtz, SpecificEnergyPreservesCallerExceptions) {
    using V = std::experimental::fixed_size_simd<double, 4>;
    HelmholtzState<V, 2> u;
    u[0] = 1;
    u[1] = 2;
    u[2] = 2;
    u[3] = 3.25;
    u[2][1] = 1e-310;    // Momentum / density overflows.
    u[2][2] = 0;
    u[0][3] = 0;
    u[2][3] = 0;         // 0 / 0 in the first kinetic term.

    std::fenv_t saved;
    std::feholdexcept(&saved);
    std::feraiseexcept(FE_INEXACT);
    auto const e = u.specificEnergy();
    int const flags = std::fetestexcept(FE_ALL_EXCEPT);
    std::fesetenv(&saved);

    EXPECT_EQ(flags, FE_INEXACT);
    EXPECT_EQ(e[0], 1.0);
    EXPECT_TRUE(std::isinf(e[1]));
    EXPECT_TRUE(std::isinf(e[2]));
    EXPECT_TRUE(std::isnan(e[3]));
}

TEST(Helmholtz, LimiterPreservesMeansAndGoodNeighbors) {
    using State = HelmholtzState<double, 1>;
    HyperSubgrid<double, 1, 9, 2, Rk2Stage2<double>, HelmholtzState> grid;
    auto const mean = State::fromPrimitive(1, {0}, 1);
    grid.initialize([&](auto const&) { return mean; });
    double const dt = grid.beginStep();
    EXPECT_NEAR(dt, 1.0 / (27 * mean.close().sound), 1e-13);
    auto& cells = grid.prepareStage(0);
    cells[0][1][0] = 10;
    cells[1][1][0] = 0.125;
    cells[0][1][1] = 0.125;
    grid.enforceRealizability();
    for (int f = 0; f < State::fieldCount(); ++f) {
        EXPECT_NEAR(cells[f][0][0], mean[f], 1e-14);
        EXPECT_EQ(cells[f][1][0], 0);
    }
    EXPECT_EQ(cells[0][1][1], 0.125);
    cells[0][0][8] = 10;
    EXPECT_THROW(grid.enforceRealizability(), std::runtime_error);
}

TEST(Helmholtz, FluxRecoveryResetsOnlyFailedCellsBeforeComputingFaces) {
    using State = HelmholtzState<double, 1>;
    using Grid = HyperSubgrid<double, 1, 9, 2, Rk2Stage2<double>, HelmholtzState>;
    Grid fused, separate;
    auto const mean = State::fromPrimitive(1., {}, 1.);
    auto const prepare = [&](Grid &grid) {
        grid.initialize([&](auto const &) { return mean; });
        double const dt = grid.beginStep();
        auto &increment = grid.subStep<false>(dt, 0);
        // Force invalid nodal internal energy in a SIMD lane and the tail.
        // The valid adjacent slope must survive and contribute to its faces.
        increment[0][1][0] = 10.;
        increment[0][1][1] = 0.125;
        increment[0][1][8] = -10.;
        return dt;
    };
    double const dt = prepare(fused);
    ASSERT_EQ(prepare(separate), dt);
    auto const &a = fused.subStep<false>(dt, 1);
    separate.prepareStage(1);
    // Keep the independent pre-flux validation path as the reference.
    auto const &b = separate.stageDerivativeWithScaling(dt, 1, [](auto, auto) {});
    EXPECT_EQ(fused.state()[0][1][0], 0.);
    EXPECT_EQ(fused.state()[0][1][8], 0.);
    EXPECT_NE(fused.state()[0][1][1], 0.);
    for (int f = 0; f < State::fieldCount(); ++f)
        for (int m = 0; m < 2; ++m)
            for (int i = 0; i < 9; ++i) {
                EXPECT_EQ(a[f][m][i], b[f][m][i]);
                EXPECT_EQ(fused.state()[f][m][i], separate.state()[f][m][i]);
            }
}

TEST(Helmholtz, EndpointSpeedsMatchFreshCflAfterClipping) {
    using State = HelmholtzState<double, 1>;
    using Grid = HyperSubgrid<double, 1, 9, 3, Rk3Stage3<double>, HelmholtzState>;
    Grid carried, fresh;
    auto const left = State::fromPrimitive(1., {0.}, 1.);
    auto const right = State::fromPrimitive(.125, {0.}, .1);
    for (auto *grid : {&carried, &fresh}) {
        grid->initialize([&](auto const &x) { return x[0] < .5 ? left : right; });
        grid->applyLimiter();
    }
    auto advance = carried.hydroStepper();
    double time = 0.;
    for (double stop : {1.e-5, .1, .1, .1}) {
        double const dt = advance(time, stop);
        ASSERT_EQ(dt, fresh.advanceHydro(time, stop));
        if (time == 1.e-5) EXPECT_GT(dt, 1.e-5);
        for (int f = 0; f < State::fieldCount(); ++f)
            for (int m = 0; m < 3; ++m)
                for (int i = 0; i < 9; ++i)
                    EXPECT_EQ(carried.state()[f][m][i], fresh.state()[f][m][i]);
        time = carried.stepEndTime(time, dt, stop);
    }
}

TEST(Helmholtz, EvolvingMixtureUsesCorrectedModesForNextStep) {
    using State = HelmholtzState<double, 1>;
    using Grid = HyperSubgrid<double, 1, 10, 3, Rk3Stage3<double>, HelmholtzState>;
    auto &h = globalOptions.hydro;
    auto const saved = h;
    h.eos = "helmholtz";
    h.composition = chemistry::Composition::parse("He-4,C-12");
    h.species = 2;
    for (double threshold : {0., .03}) {
        h.fuShuThreshold = threshold;
        Grid carried, fresh;
        auto const left = State::fromPrimitive(1., {.25}, 1., {4., 2.});
        auto const right = State::fromPrimitive(1., {.25}, 1., {12., 6.});
        for (auto *grid : {&carried, &fresh}) {
            grid->initialize([&](auto const &x) { return x[0] < .5 ? left : right; });
            grid->applyLimiter();
        }
        auto advance = carried.hydroStepper();
        double time = 0.;
        for (double stop : {1.e-5, .1, .1, .1}) {
            double const dt = advance(time, stop);
            EXPECT_EQ(dt, fresh.advanceHydro(time, stop));
            for (int f = 0; f < State::fieldCount(); ++f)
                for (int m = 0; m < 3; ++m)
                    for (int i = 0; i < 10; ++i)
                        EXPECT_EQ(carried.state()[f][m][i], fresh.state()[f][m][i]);
            EXPECT_TRUE(std::ranges::equal(carried.species(), fresh.species()));
            EXPECT_TRUE(std::ranges::equal(carried.speciesModes(), fresh.speciesModes()));
            time = carried.stepEndTime(time, dt, stop);
        }
    }
    h = saved;
}

TEST(Helmholtz, LimitsPrimitiveJumpsAndChecksRecoveryInSmoothCells) {
    using State = HelmholtzState<double, 1>;
    auto const mean = State::fromPrimitive(1., {1.}, 1.);
    double const saved = getOptions().hydro.fuShuThreshold;
    for (double threshold : {0., .03}) {
        globalOptions.hydro.fuShuThreshold = threshold;
        HyperSubgrid<double, 1, 9, 2, Rk2Stage2<double>, HelmholtzState> grid;
        auto &u = grid.prepareStage(0);
        for (int f = 0; f < State::fieldCount(); ++f) u[f][0] = mean[f];
        // At v=1 only the velocity jump is supported. Conserved minmod
        // would retain the original momentum and total energy slopes.
        for (int s : {-1, 1}) {
            u[0][0][2 + s] += s / 8.;
            u[2][0][2 + s] += s / 8.;
        }
        u[0][1][2] = 3. / 32;
        u[1][1][2] = 1. / 16;
        u[2][1][2] = 5. / 64;
        // Momentum alone does not flag a density or total energy jump.
        // The small perturbation is physical but the large one fails the EOS.
        u[0][1][5] = 1. / 32;
        u[0][1][7] = 10.;
        grid.applyLimiter();
        EXPECT_EQ(u[0][1][2], 1. / 32);
        EXPECT_EQ(u[1][1][2], 0.);
        EXPECT_EQ(u[2][1][2], 1. / 32);
        EXPECT_EQ(u[0][1][5], threshold > 0 ? 1. / 32 : 0.);
        EXPECT_EQ(u[0][1][7], 0.);
        for (int f = 0; f < State::fieldCount(); ++f)
            for (int i : {2, 5, 7}) EXPECT_EQ(u[f][0][i], mean[f]);
    }
    globalOptions.hydro.fuShuThreshold = saved;
}

// Check every component of a two-dimensional update against a scalar face
// calculation. Include both periodic seams and a partial SIMD pack.
void checkFluxes() {
    constexpr int width = 5;
    HyperSubgrid<double, 2, width, 1, Rk1Stage1<double>, HelmholtzState> grid;
    grid.initialize([](auto const& x) {
        return Gas::fromPrimitive(1 + 0.2 * x[0], {x[1], -0.4 * x[0]}, 1 + x[0] + x[1]);
    });
    std::array<Gas, width * width> initial;
    for (int i = 0; i < width * width; ++i) {
        for (int f = 0; f < Gas::fieldCount(); ++f) {
            initial[i][f] = grid.state()[f][0][i];
        }
    }
    double const dt = grid.advanceHydro(0, 0.001);
    for (int i = 0; i < width * width; ++i) {
        Gas expected = initial[i];
        for (int d = 0; d < 2; ++d) {
            int const stride = d == 0 ? width : 1;
            int const coord = i / stride % width;
            auto const& l = initial[i + (coord == 0 ? width - 1 : -1) * stride];
            auto const& r = initial[i + (coord == width - 1 ? 1 - width : 1) * stride];
            auto const& u = initial[i];
            auto const low = solveRiemannProblem(l, u, d, l.close(), u.close());
            auto const high = solveRiemannProblem(u, r, d, u.close(), r.close());
            for (int f = 0; f < Gas::fieldCount(); ++f) {
                expected[f] -= dt * width * (high[f] - low[f]);
            }
        }
        for (int f = 0; f < Gas::fieldCount(); ++f) {
            EXPECT_NEAR(grid.state()[f][0][i], expected[f], 2e-13);
        }
    }
}

void checkSod() {
    using State = HelmholtzState<double, 1>;
    constexpr int width = 18;    // Include the scalar tail.
    HyperSubgrid<double, 1, width, 3, Rk3Stage3<double>, HelmholtzState> grid;
    auto const left = State::fromPrimitive(1, {0}, 1);
    auto const right = State::fromPrimitive(0.125, {0}, 0.1);
    grid.initialize([&](auto const& x) { return x[0] < 0.5 ? left : right; });
    grid.applyLimiter();
    auto const& cells = grid.state();
    double time = 0;
    while (time < 0.025) {
        time += grid.advanceHydro(time, 0.025);
    }
    for (int f = 0; f < State::fieldCount(); ++f) {
        EXPECT_NEAR(cells[f][0].sum(), (left[f] + right[f]) * (width / 2), 1e-12);
    }
    EXPECT_GT(cells[0][0][width / 2], 0);
    EXPECT_GT(cells.getDensity()[0][width / 2], right.getDensity());
    EXPECT_LT(cells.getDensity()[0][width / 2 - 1], left.getDensity());
}

void checkCompositionContact() {
    // Pressure and velocity match. Only the ion mixture and hence the energy
    // jump. A fixed or one-sided closure launches a spurious pressure wave.
    auto& h = globalOptions.hydro;
    auto const saved = h;
    h.eos = "helmholtz";
    h.composition = chemistry::Composition::parse("H2,He-4");
    h.species = 2;
    using State = HelmholtzState<double, 1>;
    constexpr int width = 12;
    HyperSubgrid<double, 1, width, 3, Rk3Stage3<double>, HelmholtzState> grid;
    auto const left = State::fromPrimitive(1., {}, 1., h.composition.plasma(std::array{1., 0.}, 0));
    auto const right = State::fromPrimitive(1., {}, 1., {4., 2.});
    grid.initialize([&](auto const& x) { return x[0] < 0.5 ? left : right; });
    EXPECT_THROW(grid.initializeSpecies(1), std::invalid_argument);
    grid.applyLimiter();
    EXPECT_DOUBLE_EQ(grid.advanceHydro(0., 1.e-4), 1.e-4);
    for (int i = 0; i < width; ++i) {
        EXPECT_NEAR(grid.state()[0][0][i], 0., 1.e-11);
        EXPECT_NEAR(grid.state().getEnergy()[0][i],
            (i < width / 2 ? left : right).getEnergy(), 1.e-10);
    }
    h = saved;
}

TEST(Helmholtz, PeriodicSodAdvancesConservatively) {
    char name[] = "helmholtz_test";
    char binding[] = "--hpx:use-process-mask";
    char* argv[] = {name, binding, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char**) {
        checkFluxes();
        checkSod();
        checkCompositionContact();
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

}    // namespace
