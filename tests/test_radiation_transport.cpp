#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "../src/benchmark_slab.hpp"
#include "constants.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "options.hpp"
#include "radiation.hpp"
#include "radiation_exchange.hpp"
#include "radiation_problems.hpp"
#include "radiation_state.hpp"
#include "thermal_root.hpp"

namespace {

using radiation::M2;
using Gas = std::array<double, 4>;
constexpr double kGamma = 5.0 / 3;
constexpr double heat = 0.01, blackbody = 0.001;

// rho = c = 1, B(heat) = blackbody.
double molecularWeight() {
    auto const c = getCodeConstants();
    return std::pow(blackbody / c.aR, 0.25) * c.kB / ((kGamma - 1) * c.amu * heat);
}

TEST(SlabTransport, ThickPlanarInterfacesPreserveRealizabilityAtShockCfl) {
    using namespace problems::slab;
    auto const cell = [](double e) { return Cell{{}, {e, 0., e / 3}, 0., 10.}; };
    auto const check = [&]<int rank>(double high, double middle) {
        auto const center = cell(middle);
        auto const left = face<rank>(cell(high), center, 0., 0., 1., false, true, .75).rad;
        auto const right = face<rank>(center, cell(.01), 0., 0., 1., false, true, .75).rad;
        double const e = middle + .75 * (left.e - right.e);
        double const h = .75 * (left.h - right.h);
        EXPECT_GT(e, std::abs(h));
        if constexpr (rank == 2) {
            double const p = middle / 3 + .75 * (left.p - right.p);
            EXPECT_GT(e * p, h * h);
            EXPECT_LT(p, e);
        }
    };
    check.template operator()<1>(7., 1.);
    check.template operator()<2>(1., .25);
}

TEST(MixedFrame, SinglePrecisionBlackbodyBalancesAtExtremeSpecificEnergies) {
    for (int const power : {-40, 40}) {
        float const heat = std::ldexp(1.f, power);
        double const emission = std::ldexp(1., -3 * power);
        std::array<float, 9> const state{0, 0, 0, 1, heat, 0, 0, 0, heat};
        EXPECT_EQ(radiationExchange(state, 1, 1, emission), (std::array<float, 9>{}));
    }
}

TEST(MixedFrame, StiffMixedOpacityRelaxesAnOpposingBeam) {
    Gas const gas0{.1, 0, 0, .006};
    auto const check = [&](auto initial, auto solve, auto rate) {
        for (Opacities const op : {Opacities{10, 11, 1}, Opacities{10, 20, 10},
                 Opacities{10, 40, 30}, Opacities{10, 1010, 1000}}) {
            SCOPED_TRACE(op.chi);
            auto gas = gas0;
            auto u = initial;
            solve(u, gas, 1, 1, op, kGamma, 1, nullptr, 1, true);
            ASSERT_GT(u[0], 0.);
            EXPECT_LE(std::abs(u[1]), u[0]);
            EXPECT_NEAR(gas[0] + u[1], gas0[0] + initial[1], 1e-16);
            EXPECT_NEAR(gas[3] + u[0], gas0[3] + initial[0], 1e-17);
            auto const direct = rate(u, gas, 1, 1, op, kGamma, 0, 1, true);
            for (std::size_t f = 0; f < u.size(); ++f)
                EXPECT_NEAR(u[f], initial[f] + direct[f], 2e-14) << f;
        }
    };
    check(M2{.001, -.001, 0, 0, .001}, radiation::solveImplicitM2, radiation::m2StageRate);
    check(radiation::M3{.001, -.001, 0, 0, .001, 0, 0, 0, 0, -.001},
        radiation::solveImplicitM3, radiation::m3StageRate);
}

TEST(MixedFrame, StiffForwardBeamWithComparableAbsorptionAndScattering) {
    // 80% beam plus isotropic background. Lagging the entire scattering
    // source here exhausts the iteration budget before reaching equilibrium.
    Gas gas{.2, 0, 0, .03};
    M2 u{1e-5, 8e-6, 0, 0, 8e-6 + 2e-6 / 3, 0, 0, 2e-6 / 3};
    auto const initial = u;
    Opacities const op{100, 199, 99};
    double const mu = .1 * molecularWeight();
    radiation::solveImplicitM2(u, gas, 1, mu, op, kGamma, 1, nullptr, 1, true);
    auto const direct = radiation::m2StageRate(u, gas, 1, mu, op, kGamma, 0, 1, true);
    for (std::size_t f = 0; f < u.size(); ++f)
        EXPECT_NEAR(u[f], initial[f] + direct[f], 2e-16) << f;
    EXPECT_NEAR(gas[3] + u[0], .03 + initial[0], 1e-17);
}

TEST(MixedFrame, ThinAbsorptionSurvivesSubcycling) {
    // At rest the first-order transfer is kappa dt (E - B).
    constexpr double initial = 2 * blackbody;
    for (int rank : {1, 2, 3}) {
        SCOPED_TRACE(rank);
        for (double kappa : {1e-8, 1e-12}) {
            SCOPED_TRACE(kappa);
            Gas gas{0, 0, 0, heat}, m1{0, 0, 0, initial};
            M2 m2{initial, 0, 0, 0, initial / 3, 0, 0, initial / 3};
            radiation::M3 m3{initial, 0, 0, 0, initial / 3, 0, 0, initial / 3};
            Opacities const op{kappa, kappa, 0};
            for (int step = 0; step < 10; ++step) {
                if (rank == 1) {
                    solveImplicitRadiation(m1, gas, 1, molecularWeight(), op, kGamma, .1);
                } else if (rank == 2) {
                    radiation::solveImplicitM2(m2, gas, 1, molecularWeight(), op, kGamma, .1);
                } else {
                    radiation::solveImplicitM3(m3, gas, 1, molecularWeight(), op, kGamma, .1);
                }
            }
            double const energy = rank == 1 ? m1[3] : rank == 2 ? m2[0] : m3[0];
            double const transfer = kappa * (initial - blackbody);
            // Each substep rounds the accumulated gas energy once.
            double const tolerance = 10 * std::numeric_limits<double>::epsilon() * heat;
            EXPECT_NEAR(initial - energy, transfer, tolerance);
            EXPECT_NEAR(gas[3] - heat, transfer, tolerance);
        }
    }
}

TEST(MixedFrame, ImplicitConeAndEquilibriumSurviveExtremeScales) {
    for (double energy : {1e-200, 1e200}) {
        SCOPED_TRACE(energy);
        Gas gas{0, 0, 0, 1}, photons{0, 0, 0, energy};
        auto const initial = photons;
        std::feclearexcept(FE_ALL_EXCEPT);
        solveImplicitRadiation(photons, gas, 1, 1, 0, 1, kGamma, .1);
        EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
        EXPECT_EQ(photons, initial);
        EXPECT_EQ(gas, (Gas{0, 0, 0, 1}));

        // Squaring before scaling would give either 0 <= 0 or inf <= inf.
        photons[0] = photons[1] = .8 * energy;
        EXPECT_THROW(solveImplicitRadiation(photons, gas, 1, 1, 0, 1, kGamma, 0),
            std::runtime_error);
    }
}

TEST(MixedFrame, PureScatteringSkipsOverflowingThermalEmission) {
    std::array<float, 9> const state{0, 0, 0, 1, 1e10f, 0, 0, 0, 1};
    EXPECT_EQ(radiationExchange(state, 0, 1, 1), (std::array<float, 9>{}));
    Gas gas{0, 0, 0, 1e100}, photons{0, 0, 0, 3};
    solveImplicitRadiation(photons, gas, 1, 1, 0, 1, kGamma, 1);
    EXPECT_EQ(photons, (Gas{0, 0, 0, 3}));
    M2 const u{3, 0, 0, 0, 1, 0, 0, 1};
    radiation::M3 const v{3, 0, 0, 0, 1, 0, 0, 1};
    auto const check = [](auto const& rate) {
        for (std::size_t i = 0; i < rate.size(); ++i) {
            // Fused evaluation of E * (1/3) - P retains the rounding of 1/3.
            double const tolerance = i == 4 || i == 7 ? std::numeric_limits<double>::epsilon() : 0;
            EXPECT_NEAR(rate[i], 0., tolerance) << i;
        }
    };
    for (double dt : {0., 1.}) {
        check(radiation::m2StageRate(u, gas, 1, 1, {0, 1, 1}, kGamma, dt, 1, false));
        check(radiation::m3StageRate(v, gas, 1, 1, {0, 1, 1}, kGamma, dt, 1, false));
    }
}

TEST(MixedFrame, ScatteringSourceScalesLinearlyWithRadiationMoments) {
    auto const rate = [](float energy) {
        std::array<float, 9> state{0.125f, 0, 0, 1, 1, 0, 0.25f * energy, 0, energy};
        return radiationExchange(state, 0, 1, 0);
    };
    auto const reference = rate(1);
    for (float energy : {0x1p-80f, 0x1p70f}) {
        auto const source = rate(energy);
        for (size_t field = 0; field < source.size(); ++field) {
            EXPECT_FLOAT_EQ(source[field] / energy, reference[field]);
        }
    }
}

TEST(MixedFrame, SubnormalInputsCanProduceNormalSourceTerms) {
    auto const source = [](float rho, float energy) {
        std::array<float, 9> state{.25f * rho, 0, 0, rho, .125f * rho, energy, 0, 0, energy};
        return radiationExchange(state, 0, 1024, 0);
    };
    auto const reference = source(1, 1);
    for (float rho : {1.f, 0x1p-130f}) {
        for (float energy : {1.f, 0x1p-130f}) {
            auto const rate = source(rho, energy);
            for (int f : {0, 4, 5, 8}) {
                EXPECT_FLOAT_EQ(rate[f] / energy, reference[f]);
            }
        }
    }
}

TEST(MixedFrame, AbsorbingBeamContinuesNewtonUntilItIsCausal) {
    for (double energy : {1e-5, 3e-5, 1e-4}) {
        Gas photons{energy, 0, 0, energy}, gas{0, 0, 0, heat};
        solveImplicitRadiation(photons, gas, 1, 1, {3, 3, 0}, kGamma, 1);
        EXPECT_GT(photons[3], 0);
        EXPECT_LT(photons[3], energy);
        EXPECT_NEAR(photons[0] / photons[3], 1, 1e-9);
        EXPECT_TRUE((RadiationState<double, 3>(photons).sanityCheck()));
        EXPECT_DOUBLE_EQ(gas[3] + photons[3], heat + energy);
        EXPECT_DOUBLE_EQ(gas[0] + photons[0], energy);
    }
}

TEST(MixedFrame, MomentumIterationConvergesInFastDiluteFlow) {
    // Fixed sample from testRadiation, |v|/c = 0.9904.
    Gas photons{-1.1616455471017344e-42, -4.420305156047974e-43, 2.8875170927860762e-43,
        1.5187558802379373e-42};
    Gas gas{0.00068583005533676947, -0.00021317393592728388, 0.00068197681363548173,
        0.00049044924633980913};
    auto const initial = gas;
    solveImplicitRadiation(photons, gas, .001, 4. / 3, 1, 1, kGamma, 1);
    EXPECT_TRUE((RadiationState<double, 3>(photons).sanityCheck()));
    EXPECT_EQ(gas, initial);
}

TEST(MixedFrame, AbsorbedBeamRemainsAdmissibleForTransport) {
    double const c = getCodeConstants().c;
    double const energy = std::ldexp(sqr(c), -60);
    Gas photons{energy, 0, 0, energy};
    Gas gas{0, 0, 0, 1e-10};
    solveImplicitRadiation(photons, gas, 1, 1, {9, 9, 0}, kGamma, 1 / c);
    EXPECT_TRUE((RadiationState<double, 3>(photons).sanityCheck()));
    EXPECT_NEAR(photons[3] / energy, 0.1, 1e-14);
    EXPECT_DOUBLE_EQ(gas[0] * c + photons[0], energy);
    EXPECT_DOUBLE_EQ(gas[3] + photons[3], 1e-10 + energy);
}

TEST(MixedFrame, StationaryScatteringPreservesUnresolvedGasEnergy) {
    Gas photons{0, 0, 0, 7};
    Gas gas{0, 0, 0, 1e-20};
    auto const initial = photons;
    // (7 / 100) * 100 differs from 7 by more than all of the gas energy.
    double const rho = 100 / sqr(getCodeConstants().c);
    solveImplicitRadiation(photons, gas, rho, 1, {0, 1, 1}, kGamma, 1);
    EXPECT_EQ(photons, initial);
    EXPECT_EQ(gas[3], 1e-20);
}

TEST(MixedFrame, ScatteringKeepsThermalTracerAtExtremeDensities) {
    // Isotropic radiation boosted to v/c = 1/4 is stationary in the gas frame.
    double const c = getCodeConstants().c;
    for (double rho : {0x1p-600, 0x1p600}) {
        SCOPED_TRACE(rho);
        double const unit = rho * sqr(c), h = unit / 1024, p = 15 * h / 64;
        Gas photons{h / 4, 0, 0, h - p}, gas{rho * c / 4, 0, 0, 5 * unit / 32};
        double const expected = std::pow(unit / 8, 1 / kGamma);
        double tau = expected;
        std::feclearexcept(FE_ALL_EXCEPT);
        solveImplicitRadiation(photons, gas, rho, 1, {0, 1, 1}, kGamma, .01, &tau);
        EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
        EXPECT_NEAR(tau / expected, 1., 1e-14);
    }
}

TEST(MixedFrame, ZeroSwitchesKeepThermalTracerWhenKineticEnergyRoundsToTotal) {
    auto& switches = globalOptions.hydro.dualEnergy;
    auto const saved = switches;
    switches.pressureSwitch = 0;
    double const c = getCodeConstants().c;
    Gas const initial{0.25 * c, 0, 0, 0.03125 * sqr(c)};
    double const thermal = 1e-5;
    // Boost an isotropic pure-scattering equilibrium with enthalpy 1/1024.
    constexpr double h = 1. / 1024, p = 15 * h / 64;
    for (double update : {saved.updateSwitch, 0.0}) {
        switches.updateSwitch = update;
        for (bool m2 : {false, true}) {
            SCOPED_TRACE(update);
            SCOPED_TRACE(m2);
            auto gas = initial;
            double tau = std::pow(thermal, 1 / kGamma);
            if (m2) {
                M2 u{h - p, h / 4, 0, 0, p + h / 16, 0, 0, p, 0};
                EXPECT_NO_THROW(radiation::solveImplicitM2(u, gas, 1, 1, {0, 1, 1}, kGamma, 0.01, &tau));
            } else {
                Gas u{h / 4, 0, 0, h - p};
                EXPECT_NO_THROW(solveImplicitRadiation(u, gas, 1, 1, {0, 1, 1}, kGamma, 0.01, &tau));
            }
            EXPECT_EQ(gas, initial);
            EXPECT_NEAR(std::pow(tau, kGamma), thermal, 1e-16);
        }
    }
    // Computing v first would round the kinetic energy one ulp below the total.
    switches.updateSwitch = .1;
    Gas gas{3, 0, 0, .45}, photons{.3 * h, 0, 0, .7725 * h};
    double tau = std::pow(thermal, 1 / kGamma);
    EXPECT_NO_THROW(solveImplicitRadiation(photons, gas, 10, 1, {0, 1, 1}, kGamma, .01, &tau));
    EXPECT_NEAR(std::pow(tau, kGamma), thermal, 1e-16);
    switches = saved;
}

TEST(MixedFrame, ColdGasUsesStoredMomentumForBothTracerSwitches) {
    auto& switches = globalOptions.hydro.dualEnergy;
    auto const saved = switches;
    constexpr double heat = 1e-5, e = 3e-20;
    // Work and longitudinal impulse are below one ulp of Eg and mx.
    // The code-unit velocity round trip can leave a false positive residual.
    Gas const initial{1, 0, 0, 1. / 26};
    for (double update : {0., .1}) {
        switches.pressureSwitch = 0;
        switches.updateSwitch = update;
        for (int rank : {1, 2, 3}) {
            SCOPED_TRACE(update);
            SCOPED_TRACE(rank);
            Gas gas = initial;
            double tau = std::pow(heat, 1 / kGamma);
            if (rank == 1) {
                Gas u{0, 0, 0, e};
                EXPECT_NO_THROW(solveImplicitRadiation(u, gas, 13, 1, {0, 1, 1}, kGamma, .01, &tau));
            } else if (rank == 2) {
                M2 u{e, 0, 0, 0, e / 3, 0, 0, e / 3};
                EXPECT_NO_THROW(radiation::solveImplicitM2(u, gas, 13, 1, {0, 1, 1}, kGamma, .01, &tau));
            } else {
                radiation::M3 u{e, 0, 0, 0, e / 3, 0, 0, e / 3};
                EXPECT_NO_THROW(radiation::solveImplicitM3(u, gas, 13, 1, {0, 1, 1}, kGamma, .01, &tau));
            }
            EXPECT_EQ(gas[0], initial[0]);
            EXPECT_EQ(gas[3], initial[3]);
            EXPECT_NEAR(std::pow(tau, kGamma), heat, 1e-16);
        }
    }
    switches = saved;
}

TEST(MixedFrame, MovingLteWithUnequalMeansIsStationaryAtHighOpticalDepth) {
    // Lorentz boost of an isotropic blackbody, not an expansion in v/c.
    constexpr double x = 0.012, y = -0.016, z = 0.02;
    constexpr double v2 = x * x + y * y + z * z;
    constexpr double w = (4.0 / 3) * blackbody / (1 - v2);
    constexpr double p = blackbody / 3, e = w - p;
    Gas const gas0{x, y, z, heat + v2 / 2};
    Gas const m1{w * x, w * y, w * z, e};
    M2 const m2{
        e, w * x, w * y, w * z, p + w * x * x, w * x * y, w * x * z, p + w * y * y, w * y * z};
    for (double const ratio : {1., 7.}) {
        for (auto const k : {Opacities{2e5, 9e5, 7e5}, Opacities{0, 1e6, 1e6},
                 Opacities{0, 1e8, 1e8}}) {
            auto u1 = m1, gas1 = gas0, gas2 = gas0;
            auto u2 = m2;
            solveImplicitRadiation(u1, gas1, 1, molecularWeight(), k, kGamma, 1, nullptr, ratio);
            radiation::solveImplicitM2(
                u2, gas2, 1, molecularWeight(), k, kGamma, 1, nullptr, ratio);
            for (int j = 0; j < 4; ++j) {
                EXPECT_NEAR(u1[j], m1[j], 1e-14);
                EXPECT_NEAR(gas1[j], gas0[j], 1e-14);
                EXPECT_NEAR(gas2[j], gas0[j], 1e-14);
            }
            for (int j = 0; j < 9; ++j) {
                EXPECT_NEAR(u2[j], m2[j], 1e-14);
            }
        }
    }
}

TEST(MixedFrame, StiffRelaxationBuildsAdvectiveFluxAndBoostedEnergy) {
    // Start with no flux and a heat imbalance. At large optical depth
    // the radiation should approach a boosted blackbody at the NEW gas state.
    for (double const ratio : {1., 4.}) {
        for (bool const m2 : {false, true}) {
            Gas gas{0.02, 0, 0, heat + 0.0002};
            constexpr double energy = 1.2 * blackbody;
            constexpr Opacities op{1e8, 3e8, 2e8};
            Gas u{0, 0, 0, energy};
            if (m2) {
                M2 moments{energy, 0, 0, 0, energy / 3, 0, 0, energy / 3, 0};
                radiation::solveImplicitM2(
                    moments, gas, 1, molecularWeight(), op, kGamma, 1, nullptr, ratio);
                u = {moments[1], moments[2], moments[3], moments[0]};
            } else {
                solveImplicitRadiation(u, gas, 1, molecularWeight(), op, kGamma, 1, nullptr, ratio);
            }
            double const b = gas[0];
            double const B = blackbody * std::pow((gas[3] - 0.5 * b * b) / heat, 4);
            EXPECT_NEAR(u[0] / u[3], 4 * b / (3 + b * b), 1e-9);
            EXPECT_NEAR(u[3] / B, (1 + b * b / 3) / (1 - b * b), 1e-8);
            EXPECT_NEAR(gas[3] + ratio * u[3], heat + 0.0002 + ratio * energy, 1e-16);
            EXPECT_NEAR(gas[0] + ratio * u[0], 0.02, 1e-16);
        }
    }
}

TEST(MixedFrame, MatchesSecondOrderExpansionIncludingPressureWork) {
    // Direct He et al. (2024) eqs. 3-4, with a non-axis-aligned flux.
    constexpr double k = 0.3, chi = 2.4, e = 1.5, B = 0.75;
    constexpr double h[] = {0.7, -0.8, 0.1};
    constexpr double b[] = {1.2e-5, 1.6e-5, -2e-5};
    constexpr double b2 = 8e-10;
    double const g = b[0] * h[0] + b[1] * h[1] + b[2] * h[2];
    double const p = (std::sqrt(4 * e * e - 3 * (0.49 + 0.64 + 0.01)) - e) / 3;
    double const power = k * (e - B) * (1 + b2 / 2) + (chi - 2 * k) * g +
        (k - chi) * ((e + p) * b2 + g * g / (e + p));
    std::array<double, 9> const u{b[0], b[1], b[2], 1, 1 + b2 / 2, h[0], h[1], h[2], e};
    auto const rate = radiationExchange(u, k, chi, B);
    EXPECT_NEAR(rate[4], power, 1e-13);
    for (int j = 0; j < 3; ++j) {
        double const pb = p * b[j] + h[j] * g / (e + p);
        double const force =
            chi * ((1 + b2 / 2) * h[j] - pb) - (k * B + (chi - k) * (e - 2 * g)) * b[j];
        EXPECT_NEAR(rate[j], force, 1e-13);
    }
}

TEST(MixedFrame, RadiationDominatedGasResolvesHeatBelowOneRadiationUlp) {
    // A temperature change by a factor of two is smaller than one ulp
    // of radiation energy. Set B(target) = E, so at unit optical depth
    // the new heat agrees with target to rounding accuracy.
    constexpr double energy = 0x1p15, target = 0x1p-44;
    double const mu = molecularWeight() * (heat / target) * std::pow(energy / blackbody, .25);
    for (double ratio : {1., 8.}) {
        for (double initial : {target / 2, 2 * target}) {
            Gas gas{0, 0, 0, initial}, photons{0, 0, 0, energy};
            double tau = std::pow(initial, 1 / kGamma);
            solveImplicitRadiation(photons, gas, 1, mu, {1, 1, 0}, kGamma, ratio, &tau, ratio);
            EXPECT_NEAR(gas[3] / target, 1., 2e-14);
            EXPECT_NEAR(std::pow(tau, kGamma) / target, 1., 2e-14);
            EXPECT_EQ(photons[3], energy);
            EXPECT_EQ(gas[3] + ratio * photons[3], initial + ratio * energy);
        }
    }
}

TEST(MixedFrame, HotM1BlackbodyAvoidsUnweightedFourthPowerOverflow) {
    constexpr double rho = 1e240, energy = 1e248;
    double const mu = molecularWeight() * (heat * rho / energy) * std::pow(energy / blackbody, .25);
    Gas gas{0, 0, 0, energy}, photons{0, 0, 0, energy};
    std::feclearexcept(FE_ALL_EXCEPT);
    solveImplicitRadiation(photons, gas, rho, mu, {1, 1, 0}, kGamma, 1);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    EXPECT_NEAR(photons[3] / energy, 1., 1e-13);
    EXPECT_NEAR(gas[3] / energy, 1., 1e-13);
}

TEST(MixedFrame, ColdStationaryAbsorberRetainsResidualRadiation) {
    // Negligible thermal emission. Depth 1e309 exceeds double range,
    // but the transmitted radiation is still representable.
    constexpr double dt = 1.e307;
    Gas gas{0, 0, 0, .25}, photons{0, 0, 0, 1};
    std::feclearexcept(FE_ALL_EXCEPT);
    solveImplicitRadiation(photons, gas, 1, 1.e-100, {100, 100, 0}, kGamma, dt);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    EXPECT_DOUBLE_EQ(gas[3], 1.25);
    EXPECT_NEAR(photons[3] * dt, .01, 1.e-15);
}

TEST(MixedFrame, StiffMarshakExchangeReachesWeightedEquilibrium) {
    for (double dt : {1.e306, 1.e307}) {
        Gas gas{0, 0, 0, .25}, photons{.1, 0, 0, 1};
        std::feclearexcept(FE_ALL_EXCEPT);
        solveImplicitRadiation(photons, gas, 1, 1, kMarshakOpacities, kGamma, dt);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
        EXPECT_DOUBLE_EQ(gas[3], .625);
        EXPECT_DOUBLE_EQ(photons[3], .625);
        EXPECT_NEAR(photons[0] * dt, .001, 1.e-15);
    }
}

TEST(MixedFrame, ReducedSpeedConservesWeightedTotalsAndMarshakHeat) {
    constexpr double ratio = 5;
    problems::Moments slab({0.1, 1});
    double e = 0.25;
    problems::marshakExchange(slab, e, 0.01, ratio);
    EXPECT_NEAR(slab[0], 0.1 / 1.2, 1e-15);
    EXPECT_NEAR(e + ratio * slab[1], 0.25 + ratio, 1e-15);
    EXPECT_NEAR(e - 0.25, slab[1] - e, 1e-15);
    Gas a{0.1, 0, 0, 1}, gas{0, 0, 0, 0.25};
    solveImplicitRadiation(a, gas, 1, 1, kMarshakOpacities, kGamma, 0.01, nullptr, ratio);
    EXPECT_DOUBLE_EQ(a[0], slab[0]);
    EXPECT_DOUBLE_EQ(a[3], slab[1]);
    EXPECT_DOUBLE_EQ(gas[3], e);
    EXPECT_THROW(
        solveImplicitRadiation(a, gas, 1, 1, kMarshakOpacities, kGamma, 0.01, nullptr, 0.5),
        std::runtime_error);
}

TEST(M2Transport, RejectsNonfiniteGridAndRatesBeforeChangingOutput) {
    constexpr double inf = std::numeric_limits<double>::infinity();
    std::array<M2, 1> const initial{{{3., 0., 0., 0., 1., 0., 0., 1.}}};
    std::array<M2, 1> next{};
    auto const original = next;
    EXPECT_THROW(radiation::transportM2(initial, next, {1, 1, 1}, inf, .1), std::invalid_argument);
    EXPECT_THROW(radiation::transportM2(initial, next, {1, 1, 1}, 1., 0., inf), std::invalid_argument);
    EXPECT_EQ(next, original);
    std::array<radiation::M3, 1> const cubic{};
    std::array<radiation::M3, 1> out{};
    EXPECT_THROW(radiation::transportM3(cubic, out, {1, 1, 1}, 1., 0., inf), std::invalid_argument);
    EXPECT_EQ(out, cubic);
}

TEST(M2Transport, ExtremeBeamsCrossOneCellWithoutOverflow) {
    constexpr double e = 1.e308;
    for (double const sign : {-1., 1.}) {
        std::array<M2, 3> u{}, next{};
        std::array<radiation::M3, 3> v{}, out{};
        u[1] = {e, sign * e, 0, 0, e};
        v[1] = {e, sign * e, 0, 0, e, 0, 0, 0, 0, sign * e};
        std::feclearexcept(FE_ALL_EXCEPT);
        double const dx = getCodeConstants().c;    // Exactly unit Courant number for dt = 1.
        radiation::transportM2(u, next, {3, 1, 1}, dx, 1, 0, 1);
        radiation::transportM3(v, out, {3, 1, 1}, dx, 1, 0, 1);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID), 0);
        for (int i = 0; i < 3; ++i) {
            EXPECT_EQ(next[i], i == 1 + sign ? u[1] : M2{});
            EXPECT_EQ(out[i], i == 1 + sign ? v[1] : radiation::M3{});
        }
    }
}

TEST(MixedFrame, DiluteBlackbodyStaysInEquilibrium) {
    // Set B(x) = 1e270 x^4 in specific units. At x=1e-90, B=x,
    // even though forming the unweighted fourth power gives zero.
    constexpr double rho = 1.e-150, energy = rho * 1.e-90;
    double const mu = molecularWeight() * std::pow(1.e115, .25);
    for (int rank : {2, 3}) {
        SCOPED_TRACE(rank);
        Gas gas{0, 0, 0, energy};
        M2 u{energy, 0, 0, 0, energy / 3, 0, 0, energy / 3};
        radiation::M3 v{energy, 0, 0, 0, energy / 3, 0, 0, energy / 3};
        if (rank == 2) {
            radiation::solveImplicitM2(u, gas, rho, mu, {1, 1, 0}, kGamma, 1);
            auto const rate = radiation::m2StageRate(u, gas, rho, mu, {1, 1, 0}, kGamma, 0, 1, false);
            EXPECT_NEAR(rate[0] / energy, 0., 1.e-13);
        } else {
            radiation::solveImplicitM3(v, gas, rho, mu, {1, 1, 0}, kGamma, 1);
            auto const rate = radiation::m3StageRate(v, gas, rho, mu, {1, 1, 0}, kGamma, 0, 1, false);
            EXPECT_NEAR(rate[0] / energy, 0., 1.e-13);
        }
        EXPECT_NEAR((rank == 2 ? u[0] : v[0]) / energy, 1., 1.e-13);
        EXPECT_NEAR(gas[3] / energy, 1., 1.e-13);
    }
}

TEST(MixedFrame, ThermalRootBoundsSurviveExtremeRatios) {
    std::feclearexcept(FE_ALL_EXCEPT);
    // 1 + 2^-53 rounds to 1, but the root of x + 2^-53 x^4 = 1
    // rounds to the double immediately below 1.
    EXPECT_EQ(radiation::thermalRoot(1., 0x1p-53), std::nextafter(1., 0.));
    EXPECT_NEAR(radiation::thermalRoot(1.e200, 1.e-200) / 1.e100, 1., 1.e-13);
    EXPECT_EQ(radiation::thermalRoot(1.e-200, 1.e200), 1.e-200);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
}

TEST(MixedFrame, DustShellHeatWhenRadiationMomentsAlternateByOneUlp) {
    // Two atmospheric cells in the dusty shell. In code units c = 1.
    // At convergence H (M2) or Q (M3) can still alternate by one ulp.
    constexpr double ratio = 174.29794069767442;
    constexpr double gamma = 1 + 2. / 3;
    // Preserve the captured B(e)/e^4 in code units as physical constants evolve.
    // As in molecularWeight(), solve for mu rather than changing the heat targets.
    constexpr double emission = 5.122099214351385e-11;
    auto const c = getCodeConstants();
    double const mu = std::pow(emission / c.aR, .25) * c.kB / ((gamma - 1) * c.amu * c.c * c.c);
    auto const check = [&](auto solve, auto u, Gas gas, double rho, double kappa,
                           double dt, double tau, double specificHeat, double tolerance) {
        double const total = gas[3] + ratio * u[0];
        double const momentum = gas[0] + ratio * u[1];
        solve(u, gas, rho, mu, Opacities{kappa, kappa, 0}, gamma, dt, &tau, ratio, true);
        EXPECT_NEAR(gas[3] + ratio * u[0], total, 3e-15 * total);
        EXPECT_NEAR(gas[0] + ratio * u[1], momentum, 3e-15 * momentum);
        // The M3 sample is kinetic-energy dominated and uses its tracer.
        double const internal = radiationThermalEnergy(
            gas[3], radiationGasKinetic(gas, rho), &tau, gamma);
        EXPECT_GT(internal, 0.);
        EXPECT_NEAR(internal / rho, specificHeat, tolerance * specificHeat);
        EXPECT_NEAR(std::pow(tau, gamma), internal, 1e-11 * internal);
    };
    check(radiation::solveImplicitM2,
        M2{8.0516356821298459e-58, 6.8151870566780534e-58, 0, 0, 5.8635773230356878e-58,
            0, 0, 1.094029179547079e-58, 0},
        {2.6328973583614668e-59, 0, 0, 8.6465320853800507e-65}, 4.4684413915582976e-54,
        1.2037409286483875e-24, 2.5211011090800686e18, 9.3230777212279413e-40,
        1.99116821625236e-12, 1e-5);
    check(radiation::solveImplicitM3,
        radiation::M3{3.0782207217572722e-57, 6.3676477992445582e-58, 0, 0,
            1.3486597433717777e-57, 0, 0, 8.6478048919274723e-58, 0, 5.8412521774081189e-58,
            0, 0, 2.631978109182196e-59, 0, 0, 0},
        {1.2378882163590773e-53, 0, 0, 5.92897802739829e-58}, 1.2934801409191751e-49,
        3.4844699741609702e-20, 5.0422022181601372e18, 5.4181670243011371e-37,
        2.78425263523714e-12, 1e-8);
}

TEST(M2Transport, OpposingBeamsCrossAtReducedLightSpeed) {
    // CFL=1 on x. The packets coincide after one step and separate on the next.
    std::array<M2, 5> a{}, b{};
    M2 const right{2, 2, 0, 0, 2}, left{1, -1, 0, 0, 1};
    a[1] = right;
    a[3] = left;
    radiation::transportM2(a, b, {5, 1, 1}, 1, 4, 0, 4);
    for (int j = 0; j < 9; ++j) {
        EXPECT_DOUBLE_EQ(b[2][j], left[j] + right[j]);
    }
    radiation::transportM2(b, a, {5, 1, 1}, 1, 1);
    for (int j = 0; j < 9; ++j) {
        EXPECT_NEAR(a[1][j], left[j], 1e-15);
        EXPECT_NEAR(a[3][j], right[j], 1e-15);
        EXPECT_NEAR(a[2][j], 0, 1e-15);
    }
}

TEST(M2Transport, UnsplitThreeDimensionalFluxAndScattering) {
    std::array<M2, 27> initial{}, next{};
    initial[0] = {3, 0, 0, 0, 1, 0, 0, 1, 0};
    radiation::transportM2(initial, next, {3, 3, 3}, 1, 0.5, 4, 2);
    EXPECT_DOUBLE_EQ(next[0][0], 0.75);
    for (int d = 0, stride = 1; d < 3; ++d, stride *= 3) {
        EXPECT_DOUBLE_EQ(next[stride][0], 0.375);
        EXPECT_DOUBLE_EQ(next[stride][1 + d], 0.0625);
        EXPECT_DOUBLE_EQ(next[2 * stride][1 + d], -0.0625);
    }
    M2 total{};
    for (auto const& cell : next) {
        for (int j = 0; j < 9; ++j) {
            total[j] += cell[j];
        }
    }
    EXPECT_EQ(total, initial[0]);
    EXPECT_THROW(radiation::transportM2(initial, next, {3, 3, 3}, 1, 0.34), std::invalid_argument);
    EXPECT_THROW(radiation::transportM2(initial, next, {3, 0, 3}, 1, 0.1), std::invalid_argument);
    EXPECT_THROW(
        radiation::transportM2(initial, initial, {3, 3, 3}, 1, 0.1), std::invalid_argument);
}

TEST(M2Transport, ZeroAndSubRoundoffDiagonalsReturnPhysicalRates) {
    constexpr double rho = 2, e = 2 * blackbody;
    Gas const gas{0, 0, 0, rho * heat};
    M2 const u{e, 0.25 * e, 0, 0, 0.4 * e, 0, 0, 0.3 * e, 0};
    constexpr Opacities op{3, 7, 4};
    constexpr double emission = op.kappa * blackbody + (op.chi - op.kappa) * e;
    M2 const expected{op.kappa * (blackbody - e), -op.chi * u[1], 0, 0,
        emission / 3 - op.chi * u[4], 0, 0, emission / 3 - op.chi * u[7], 0};
    for (double const ratio : {1., 5.}) {
        for (double const dt : {0., 1e-30}) {
            for (bool const slab : {false, true}) {
                auto const rate = radiation::m2StageRate(
                    u, gas, rho, molecularWeight(), op, kGamma, dt, ratio, slab);
                for (int f = 0; f < 9; ++f) {
                    EXPECT_NEAR(rate[f], expected[f] / ratio, 1e-16);
                }
            }
        }
    }
    EXPECT_EQ(radiation::m2StageRate(u, gas, rho, 1, {}, kGamma, 0.1, 1, true), M2{});
}

TEST(M2Transport, ImplicitStageDampsSubToleranceShear) {
    constexpr double p = 1. / 1024, shear = 0x1p-62;
    M2 const u{3 * p, 0, 0, 0, p, shear, 0, p, 0};
    Gas const gas{0, 0, 0, heat};
    for (double const chi : {1., 0x1p27}) {
        for (double const ratio : {1., 4.}) {
            auto const rate = radiation::m2StageRate(
                u, gas, 1, 1, {0, chi, chi}, kGamma, 1, ratio, false);
            EXPECT_NEAR(rate[5] / shear, -chi / (ratio + chi), 1e-14);
            auto updated = u;
            auto material = gas;
            radiation::solveImplicitM2(updated, material, 1, 1, {0, chi, chi}, kGamma, 1,
                nullptr, ratio);
            EXPECT_NEAR(updated[5] / shear, ratio / (ratio + chi), 1e-14);
            EXPECT_EQ(rate[0], 0.);
        }
    }
}

TEST(M2Transport, SlabRateSolvesTheCoupledImplicitStage) {
    constexpr double dt = 0.3, v = -0.025;
    Gas const gas{v, 0, 0, heat + 0.5 * v * v};
    M2 const u{0.002, 0.0005, 0, 0, 0.0008, 0, 0, 0.0006, 0};
    constexpr Opacities op{2, 2, 0};
    for (double const ratio : {1., 4.}) {
        auto const rate =
            radiation::m2StageRate(u, gas, 1, molecularWeight(), op, kGamma, dt, ratio, true);
        auto stage = u;
        auto material = gas;
        for (int f = 0; f < 9; ++f) {
            stage[f] += dt * rate[f];
        }
        material[0] -= ratio * dt * rate[1];
        material[3] -= ratio * dt * rate[0];
        auto const direct =
            radiation::m2StageRate(stage, material, 1, molecularWeight(), op, kGamma, 0, ratio, true);
        for (int f = 0; f < 9; ++f) {
            EXPECT_NEAR(rate[f], direct[f], 2e-14);
        }
        EXPECT_NEAR(rate[7], (rate[0] - rate[4]) / 2, 1e-17);
    }
}

TEST(M2Transport, BackwardEulerSatisfiesAllNineMixedFrameEquations) {
    Gas const gas0{0.02, 0.01, -0.015, 0.012};
    M2 const u0{0.002, 0.0001, 0.0002, -0.0003, 0.0008, -0.00004, 0.00012, 0.0005, 0.00005};
    constexpr Opacities op{3, 7, 4};
    constexpr double dt = 0.6;
    for (double const ratio : {1., 3.5}) {
        auto gas = gas0;
        auto u = u0;
        double tau = 1;
        radiation::solveImplicitM2(u, gas, 1, molecularWeight(), op, kGamma, dt, &tau, ratio);
        auto const rate =
            radiation::m2StageRate(u0, gas0, 1, molecularWeight(), op, kGamma, dt, ratio, false);
        for (int f = 0; f < 9; ++f) {
            EXPECT_NEAR(u0[f] + dt * rate[f], u[f], 2e-14);
        }
        double const b2 = sqr(gas[0]) + sqr(gas[1]) + sqr(gas[2]);
        double const g = gas[0] * u[1] + gas[1] * u[2] + gas[2] * u[3];
        double const l = 1 / std::sqrt(1 - b2);
        double const B = blackbody * std::pow((gas[3] - b2 / 2) / heat, 4);
        EXPECT_NEAR(std::pow(tau, kGamma), gas[3] - b2 / 2, 2e-15);
        EXPECT_NEAR(gas[3] + ratio * u[0], gas0[3] + ratio * u0[0], 1e-16);
        auto const q = radiation::closeM2(u);
        double pb[3]{};
        for (int i = 0; i < 3; ++i) {
            auto const flux = radiation::m2Flux(u, q, i);
            for (int j = 0; j < 3; ++j) {
                pb[i] += flux[1 + j] * gas[j];
            }
        }
        double const J = sqr(l) * (u[0] - 2 * g + gas[0] * pb[0] + gas[1] * pb[1] + gas[2] * pb[2]);
        double const A = op.kappa * B + (op.chi - op.kappa) * J;
        double const z = dt * l / ratio;
        EXPECT_NEAR(u[0] - u0[0], z * (A - op.chi * (u[0] - g)), 2e-14);
        for (int i = 0; i < 3; ++i) {
            EXPECT_NEAR(gas[i] + ratio * u[1 + i], gas0[i] + ratio * u0[1 + i], 1e-16);
            EXPECT_NEAR(
                u[1 + i] - u0[1 + i], z * (A * gas[i] - op.chi * (u[1 + i] - pb[i])), 2e-14);
        }
        // Independent polar integral for normalized emission along the velocity.
        double parallel = 0;
        constexpr int n = 4096;
        for (int k = 0; k <= n; ++k) {
            double const x = (2.0 * k - n) / n;
            int const weight = k == 0 || k == n ? 1 : k % 2 == 0 ? 2 : 4;
            parallel += weight * x * x / std::pow(1 - x * std::sqrt(b2), 3);
        }
        parallel *= sqr(1 - b2) / (3 * n);
        int f = 4;
        for (int i = 0; i < 2; ++i) {
            for (int j = i; j < 3; ++j, ++f) {
                double const r =
                    0.5 * ((i == j ? 1 - parallel : 0) + (3 * parallel - 1) * gas[i] * gas[j] / b2);
                double const qb = q(i, j, 0) * gas[0] + q(i, j, 1) * gas[1] + q(i, j, 2) * gas[2];
                EXPECT_NEAR(u[f] - u0[f], z * (A * r - op.chi * (u[f] - qb)), 2e-14);
            }
        }
    }
}

TEST(M2Transport, FailedImplicitExchangeDoesNotModifyInputs) {
    M2 u{1, 0.9, 0, 0, 0.25, 0, 0, 0.25, 0};
    Gas gas{0, 0, 0, heat};
    auto const initial = u;
    auto const gas0 = gas;
    double tau = 0.1;
    EXPECT_THROW(
        radiation::solveImplicitM2(u, gas, 1, 1, {1, 1, 0}, kGamma, 0.1, &tau), std::domain_error);
    EXPECT_EQ(u, initial);
    EXPECT_EQ(gas, gas0);
    EXPECT_EQ(tau, 0.1);
}

TEST(M2Transport, ColdAbsorptionPreservesASingleRay) {
    for (double const v : {0., -0.03, 0.03}) {
        M2 u{0.001, 0.001, 0, 0, 0.001};
        Gas gas{v, 0, 0, heat + v * v / 2};
        radiation::solveImplicitM2(u, gas, 1, 1, {1, 1, 0}, kGamma, 1);
        double const beta = gas[0];
        double const attenuation = (1 - beta) / std::sqrt(1 - beta * beta);
        EXPECT_NEAR(u[0], 0.001 / (1 + attenuation), 1e-15);
        EXPECT_NEAR(u[1], u[0], 1e-17);
        EXPECT_NEAR(u[4], u[0], 1e-17);
    }
}

TEST(M2Transport, PureScatteringRetainsSmallThermalEnergy) {
    M2 u{3, 0, 0, 0, 1, 0, 0, 1, 0};
    Gas gas{0, 0, 0, 1e-20};
    radiation::solveImplicitM2(u, gas, 1, 1, {0, 1, 1}, kGamma, 1);
    EXPECT_DOUBLE_EQ(gas[3], 1e-20);
}

}    // namespace
