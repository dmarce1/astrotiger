#include <cmath>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>
#include <helmholtz/eos.hpp>

#include "constants.hpp"
#include "fld_helmholtz.hpp"
#include "opacities.hpp"
#include "physical_constants.hpp"

namespace {
    using Exchange = fld::HelmholtzExchange;
    using Material = Exchange::Material;
    using Energy = Exchange::Energy;
    using State = Exchange::State;
    using Units = Exchange::Units;
    using Mass = Exchange::MassOpacity;

    constexpr Units cgs{1, 1, 1};
    constexpr Material solar{1.e-3, .70, .02};
    constexpr double kelvinPerKev = static_cast<double>(1.e3L * PhysicalConstants::kelvinPerEv());

    double blackbody(double t) {
        return getCgsConstants().aR * std::pow(t, 4);
    }

    void balance(Energy a, Energy b, double ratio) {
        double const error = (b.gas - a.gas) + ratio * (b.radiation - a.radiation);
        EXPECT_LE(std::abs(error), 8 * std::numeric_limits<double>::epsilon() *
                (a.gas + ratio * a.radiation));
        EXPECT_GT(b.gas, 0);
        EXPECT_GE(b.radiation, 0);
    }

    TEST(FldHelmholtz, GasOnlyAndPhotonInventory) {
        Exchange const model(cgs);
        // Pure H and He give independent, fully ionized number abundances.
        for (auto const m : {Material{.001, 1, 0}, Material{.001, 0, 0}, solar}) {
            double const x = m.hydrogen, z = m.metals;
            // Independent precomputed GN93 metal counts (per atomic mass unit).
            double const h = x / 1.008, he = (1 - z - x) / 4.0026;
            double const ions = h + he + z * (58763.05865609587 / 1000001);
            double const electrons = h + 2 * he + z * (496131.05213275936 / 1000001);
            double const t = 1.e6;
            auto const ref = helmholtz::Eos{}.evaluate({t, m.density, 1 / ions, electrons / ions});
            auto const state = model.equilibrium(m, t);
            EXPECT_NEAR(state.energy.gas / (m.density * ref.gas.energy.value), 1, 2.e-12);
            EXPECT_NEAR(state.heatCapacity / (m.density * ref.gas_response.cv), 1, 2.e-12);
            EXPECT_LT(state.energy.gas, m.density * ref.total.energy.value);
            EXPECT_NEAR(state.energy.radiation / blackbody(t), 1, 2.e-15);
            EXPECT_NEAR(state.kappa / (m.density * topsPlanck(m.density, t, x, z)), 1, 2.e-14);
            EXPECT_NEAR(state.chi / (m.density * opalRosseland(m.density, t, x, z)), 1, 2.e-14);
            double const difference = model.equilibrium(m, t + 10).energy.gas -
                model.equilibrium(m, t - 10).energy.gas;
            EXPECT_NEAR(difference / (20 * state.heatCapacity), 1, 2.e-6);
        }
    }

    TEST(FldHelmholtz, EquilibriumAndRelaxation) {
        for (double const ratio : {1., 4.}) {
            Exchange const model(cgs, ratio);
            auto const start = model.equilibrium(solar, 1.e6);
            ASSERT_GT(start.kappa, start.chi);
            for (double const depth : {1.e-6, 1., 1.e3}) {
                double const dt = depth * ratio / (getCgsConstants().c * start.kappa);
                for (double const offset : {0., -.001, .001, -.5, .5}) {
                    SCOPED_TRACE(::testing::Message() << ratio << " " << depth << " " << offset);
                    Energy const initial{start.energy.gas, (1 + offset) * start.energy.radiation};
                    auto const state = model.solve(solar, initial, dt);
                    auto const after = state.energy;
                    balance(initial, after, ratio);
                    auto const end = model.equilibrium(solar, state.temperature);
                    EXPECT_NEAR(after.gas / end.energy.gas, 1, 1.e-11);
                    double const k = depth * state.kappa / start.kappa;
                    double const b = blackbody(state.temperature);
                    double const exact = (initial.radiation + k * b) / (1 + k);
                    EXPECT_NEAR(after.radiation / exact, 1, 2.e-11);
                    if (offset == 0) {
                        EXPECT_NEAR(after.radiation / initial.radiation, 1, 1.e-11);
                        EXPECT_NEAR(state.temperature / start.temperature, 1, 3.e-12);
                    } else {
                        EXPECT_GT(offset * (initial.radiation - after.radiation), 0);
                        EXPECT_GT(offset * (after.radiation - b), 0);
                        EXPECT_GT(offset * (state.temperature - start.temperature), 0);
                    }
                }
            }
        }
    }

    TEST(FldHelmholtz, LinearizedRelaxationUsesGasHeatCapacity) {
        for (double const ratio : {1., 4.}) {
            Exchange const model(cgs, ratio);
            auto const eq = model.equilibrium(solar, 1.03e6);
            double const k = 2.;
            double const dt = k * ratio / (getCgsConstants().c * eq.kappa);
            double const dE = 1.e-4 * eq.energy.radiation;
            auto const departure = [&](double delta) {
                auto const state = model.solve(
                    solar, {eq.energy.gas, eq.energy.radiation + delta}, dt);
                return state.energy.radiation - blackbody(state.temperature);
            };
            double const slope = (departure(dE) - departure(-dE)) / (2 * dE);
            double const cr = 4 * eq.energy.radiation / eq.temperature;
            EXPECT_NEAR(slope, 1 / (1 + k * (1 + ratio * cr / eq.heatCapacity)), 5.e-7);
        }
    }

    TEST(FldHelmholtz, PureScatteringAndIndependentMeans) {
        Energy const initial = Exchange(cgs).equilibrium(solar, 1.e6).energy;
        Energy const hot{initial.gas, 2 * initial.radiation};
        Exchange const scattering(cgs, 4, Mass{0, 9});
        auto const unchanged = scattering.solve(solar, hot, 1.e9);
        EXPECT_EQ(unchanged.energy.gas, hot.gas);
        EXPECT_EQ(unchanged.energy.radiation, hot.radiation);
        EXPECT_EQ(unchanged.kappa, 0);
        EXPECT_EQ(unchanged.chi, 9 * solar.density);

        // Vary transport at fixed absorption through both orderings of the means.
        auto const solve = [&](double chi) {
            return Exchange(cgs, 4, Mass{2, chi}).solve(solar, hot, 1.e-7);
        };
        auto const a = solve(.5), b = solve(2), c = solve(9);
        EXPECT_LT(a.energy.radiation, hot.radiation);
        EXPECT_EQ(a.energy.gas, b.energy.gas);
        EXPECT_EQ(a.energy.radiation, c.energy.radiation);
        EXPECT_EQ(a.kappa, c.kappa);
        EXPECT_LT(a.chi, b.chi);
        EXPECT_LT(b.chi, c.chi);
        auto const cold = scattering.solve(solar, {initial.gas, 0}, 0);
        EXPECT_EQ(cold.energy.radiation, 0);
        EXPECT_EQ(cold.energy.gas, initial.gas);
        auto const emitted = Exchange(cgs).solve(solar, {initial.gas, 0}, 1.e-7);
        EXPECT_GT(emitted.energy.radiation, 0);
        balance({initial.gas, 0}, emitted.energy, 1);
    }

    // Manufacture a backward Euler step straddling a table knot. Given
    // T0,T1 and k(T1), conservation and the source determine E0 and E1.
    void crossKnot(double knot, double direction) {
        double const t0 = knot * (1 - .001 * direction);
        double const t1 = knot * (1 + .001 * direction);
        double const ratio = 4, k = 2;
        Exchange const physical(cgs, ratio);
        auto const a = physical.equilibrium(solar, t0);
        auto const b = physical.equilibrium(solar, t1);
        double const gain = (b.energy.gas - a.energy.gas) / ratio;
        double const e1 = b.energy.radiation + gain / k;
        double const e0 = e1 + gain;
        double const seconds = k * ratio / (getCgsConstants().c * b.kappa);
        ASSERT_GT(e0, 0);
        ASSERT_NE(a.kappa, b.kappa);
        for (auto const units : {cgs, Units{2.e7, 3.e4, 5.e8}}) {
            double const scale = units.density * units.speed * units.speed;
            auto m = solar;
            m.density /= units.density;
            Energy const initial{a.energy.gas / scale, e0 / scale};
            auto const answer = Exchange(units, ratio).solve(
                m, initial, seconds * units.speed / units.length);
            balance(initial, answer.energy, ratio);
            EXPECT_NEAR(answer.temperature / t1, 1, 8.e-12);
            EXPECT_NEAR(answer.energy.gas * scale / b.energy.gas, 1, 1.e-11);
            EXPECT_NEAR(answer.energy.radiation * scale / e1, 1, 5.e-11);
            EXPECT_NEAR(answer.heatCapacity * scale / b.heatCapacity, 1, 2.e-10);
            EXPECT_NEAR(answer.kappa / units.length / b.kappa, 1, 2.e-10);
            EXPECT_NEAR(answer.chi / units.length / b.chi, 1, 2.e-10);
        }
    }

    TEST(FldHelmholtz, BothTemperatureGridsInPhysicalAndCodeUnits) {
        for (double const direction : {-1., 1.}) {
            crossKnot(1.e6, direction);                    // OPAL log T = 6
            crossKnot(.09 * kelvinPerKev, direction);    // TOPS 0.09 keV
        }
    }

    TEST(FldHelmholtz, RejectsUncoveredStatesBeforeCommit) {
        Exchange const model(cgs);
        // Marked TOPS substitution for pure He, a blank OPAL cell at
        // log T = 7.15, log R = 1, and an OPAL node below TOPS coverage.
        EXPECT_THROW((void)model.equilibrium({1.e-8, 0, 0}, .0005 * kelvinPerKev),
            std::out_of_range);
        EXPECT_THROW((void)model.equilibrium({std::pow(10., 4.45), .7, .02}, std::pow(10., 7.15)),
            std::out_of_range);
        EXPECT_THROW((void)model.equilibrium({1.e-10, .7, .02}, std::pow(10., 3.75)),
            std::out_of_range);
        EXPECT_THROW((void)model.equilibrium({.001, .7, .101}, 1.e6), std::out_of_range);
        EXPECT_THROW((void)model.equilibrium({.001, 1, .02}, 1.e6), std::invalid_argument);

        // The predictor is covered. Heating would require a temperature
        // above the low-R edge at this density. Do not replace the table.
        auto const a = model.equilibrium(solar, 1.e6);
        Energy accepted{a.energy.gas, 1.e10 * a.energy.radiation};
        auto const saved = accepted;
        EXPECT_THROW(accepted = model.solve(solar, accepted, 1.e6).energy, std::out_of_range);
        EXPECT_EQ(accepted.gas, saved.gas);
        EXPECT_EQ(accepted.radiation, saved.radiation);
    }

    TEST(FldHelmholtz, RejectsInvalidParameters) {
        EXPECT_THROW((void)Exchange({1, 0, 1}), std::invalid_argument);
        EXPECT_THROW((void)Exchange(cgs, .5), std::invalid_argument);
        EXPECT_THROW((void)Exchange(cgs, 1, Mass{-1, 2}), std::invalid_argument);
        Exchange const model(cgs);
        EXPECT_THROW((void)model.solve(solar, {1, -1}, 1), std::invalid_argument);
        EXPECT_THROW((void)model.solve(solar, {1, 1}, -1), std::invalid_argument);
        EXPECT_THROW((void)model.solve(solar, {0, 0}, 1), std::invalid_argument);
        EXPECT_THROW((void)model.equilibrium(solar, std::numeric_limits<double>::infinity()),
            std::invalid_argument);
    }
}    // namespace
