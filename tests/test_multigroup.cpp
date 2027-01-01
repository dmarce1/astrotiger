#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "physical_constants.hpp"
#include "constants.hpp"
#include "gray_exchange_step.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "multigroup.hpp"
#include "planck.hpp"
#include "radiation.hpp"

namespace {

using Gas = std::array<double, 4>;
using radiation::FrequencyGroup;
using radiation::MultigroupExchange;
constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr double rho = 1.25, gammaGas = 5. / 3, heat = .01, blackbody = .001;
// 15/pi^4 times the Planck integral on [0,3] and its log-frequency derivative
// at the upper edge, evaluated independently by summing exp(-n x) in the tail.
constexpr double fraction = .39301544027341906, edge = .653540347837288;

template <typename Solver>
struct Multigroup : testing::Test {
    using Moments = typename Solver::Moments;
    Constants const c = getCodeConstants();
    double const temperature = std::pow(blackbody / c.aR, .25);
    double const mu = temperature * rho * c.kB / ((gammaGas - 1) * c.amu * heat);

    static Moments isotropic(double energy) {
        Moments u{energy};
        if constexpr (u.size() >= 9) {
            u[4] = u[7] = energy / 3;
        }
        return u;
    }
};

using Solvers = testing::Types<MultigroupExchange<1>, MultigroupExchange<2>, MultigroupExchange<3>>;
TYPED_TEST_SUITE(Multigroup, Solvers);

TYPED_TEST(Multigroup, AllBandsSeeTheSameImplicitTemperature) {
    std::array<FrequencyGroup, 2> const bands{{{3 * this->temperature, 1, 3}, {infinity, 16, 0}}};
    TypeParam solver(bands);
    constexpr double ratio = 2, dt = .5;
    // Prescribe the final heat. Construct the required initial gas energy
    // from the exact backward Euler balance for each absorption coefficient.
    for (bool const equilibrium : {false, true}) {
        std::array u{this->isotropic(.002), this->isotropic(.00015)};
        Gas gas{0, 0, 0, heat};
        auto expected = u;
        for (int g = 0; g < 2; ++g) {
            double const b = blackbody * (g == 0 ? fraction : 1 - fraction);
            if (equilibrium) {
                u[g] = this->isotropic(b);
            }
            double const k = this->c.c * dt * bands[g].absorption / ratio;
            expected[g] = this->isotropic((u[g][0] + k * b) / (1 + k));
            gas[3] += ratio * (expected[g][0] - u[g][0]);
        }
        solver.solve(u, gas, rho, this->mu, gammaGas, dt, ratio, true);
        EXPECT_NEAR(gas[3], heat, 2e-15);
        for (int g = 0; g < 2; ++g) {
            for (std::size_t f = 0; f < u[g].size(); ++f) {
                EXPECT_NEAR(u[g][f], expected[g][f], 2e-15) << g << ' ' << f;
            }
        }
    }
}

TYPED_TEST(Multigroup, IsolatedNarrowLineRecoversPrescribedTemperature) {
    // Invert the backward-Euler balance at the desired temperature.
    // Evaluate the narrow line independently by composite Simpson quadrature
    // in physical frequency, preserving the actual binary64 edge spacing.
    auto const c = this->c;
    constexpr double bolometric = 1.e6 * heat;
    double const t = std::pow(bolometric / c.aR, .25);
    double const mu = t * rho * c.kB / ((gammaGas - 1) * c.amu * heat);
    for (double width : {1.e-4, 3.e-4, 1.e-3, 3.e-3, 1.e-2}) {
        SCOPED_TRACE(width);
        double const lo = 3 * t, hi = (3 + width) * t;
        constexpr int n = 32;
        long double const dx = (hi - lo) / (n * static_cast<long double>(t));
        long double sum = 0;
        for (int j = 0; j <= n; ++j) {
            long double const x = static_cast<long double>(lo) / t + j * dx;
            sum += (j == 0 || j == n ? 1 : j % 2 ? 4 : 2) * x * x * x / std::expm1(x);
        }
        double const line = bolometric * 5 * dx * sum / std::pow(std::acos(-1.L), 4);
        std::array<FrequencyGroup, 3> const groups{{{lo, 0., 30.}, {hi, 1000., 30.}, {infinity, 0., 30.}}};
        TypeParam solver(groups);
        Gas gas{0., 0., 0., .8 * heat};
        double const initial = line + (heat - gas[3]) * 1.001;
        std::array u{this->isotropic(0.), this->isotropic(initial), this->isotropic(0.)};
        solver.solve(u, gas, rho, mu, gammaGas, 1. / c.c, 1., true);
        EXPECT_NEAR(gas[3] / heat, 1., 1.e-14);
        EXPECT_NEAR((u[1][0] + gas[3]) / (initial + .8 * heat), 1., 3.e-14);
    }
}

TYPED_TEST(Multigroup, StationaryHeatSurvivesRoundedRadiationLoss) {
    std::array<FrequencyGroup, 1> const bands{{{infinity, 1., 0.}}};
    TypeParam solver(bands);
    auto const c = this->c;
    double const mu = c.kB / c.amu / std::pow(c.aR, .25);
    // B(h) = h^4. A depth of half an ulp above 1 is one ulp below it.
    std::array<typename TypeParam::Moments, 1> u{this->isotropic(1.)};
    Gas gas{0., 0., 0., 0x1p-80};
    solver.solve(u, gas, 1., mu, 2., 0x1p-53, 1., true);
    EXPECT_DOUBLE_EQ(gas[3], 0x1p-53 + 0x1p-80);
    EXPECT_EQ(u[0][0], std::nextafter(1., 0.));

    // The net exchange at depth one is not an integral number of radiation
    // ulps. Verify the common temperature against the implicit heat equation.
    u[0] = this->isotropic(1.);
    gas[3] = 0x1p-32;
    solver.solve(u, gas, 1., mu * 0x1.8p31, 2., 1., 1., true);
    EXPECT_NEAR(gas[3] + .5 * std::pow(0x1.8p31 * gas[3], 4), .5 + 0x1p-32, 2.e-14);
    EXPECT_NEAR(u[0][0] + gas[3], 1. + 0x1p-32, 2.e-14);
}

TYPED_TEST(Multigroup, HotMaterialCanCoolAcrossManyDecades) {
    auto const c = this->c;
    double const scale = c.kB / c.amu / std::pow(c.aR, .25);
    std::array<FrequencyGroup, 1> const bands{{{infinity, 1., 0.}}};
    TypeParam solver(bands);
    // B = (factor * h)^4. The first case exhausts ordinary Newton steps,
    // the second overflows a trial B, and the last overflows dB/dh alone.
    for (auto const [initial, factor] : {std::pair{1., 0x1p60}, std::pair{1., 0x1p300},
             std::pair{0x1p-940, 0x1p965}}) {
        std::array<typename TypeParam::Moments, 1> u{this->isotropic(.5)};
        Gas gas{0., 0., 0., initial};
        std::feclearexcept(FE_ALL_EXCEPT);
        solver.solve(u, gas, 1., scale * factor, 2., 1., 1., true);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
        EXPECT_NEAR(gas[3] + .5 * std::pow(factor * gas[3], 4), initial + .25, 3.e-14);
        EXPECT_NEAR(gas[3] + u[0][0], initial + .5, 3.e-14);
        EXPECT_GT(gas[3], 0.);
    }
}

TYPED_TEST(Multigroup, InstantaneousRatesRespectThermalUnits) {
    auto const c = this->c;
    double const scale = c.kB / c.amu / std::pow(c.aR, .25);
    std::array<FrequencyGroup, 1> const bands{{{infinity, 1., 0.}}};
    TypeParam solver(bands);
    for (double h : {0x1p-1000, 1., 0x1p1000}) {
        // Reciprocal changes in h and mu keep the emitted energy at one.
        std::array<typename TypeParam::Moments, 1> rate{this->isotropic(.5)};
        std::feclearexcept(FE_ALL_EXCEPT);
        solver.stageRate(rate, {0., 0., 0., h}, 1., scale / h, 2., 0., 1., true);
        EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
        EXPECT_NEAR(rate[0][0], .5, 3.e-14);
    }

    // a_R/rho underflows while the specific band energy still fits.
    constexpr double density = 0x1p960;
    std::array<typename TypeParam::Moments, 1> rate{this->isotropic(1.)};
    solver.stageRate(rate, {0., 0., 0., density}, density, 0x1p90 * c.kB / c.amu, 2., 0., 1., true);
    EXPECT_NEAR(rate[0][0] / (0x1p360 * c.aR - 1), 1., 3.e-14);
}

TYPED_TEST(Multigroup, HotBandsRetainSeparateAbsorptionWeights) {
    auto const c = this->c;
    double const t = 1 / std::pow(c.aR, .25);
    double const mu = t * c.kB / c.amu * 0x1p120;
    std::array<FrequencyGroup, 2> const bands{{{3 * t, 1., 0.}, {infinity, 3., 0.}}};
    TypeParam solver(bands);
    // At h=2^-120 the total blackbody is one and the band edge is x=3.
    auto u = std::array{this->isotropic(.125), this->isotropic(.25)};
    double const initial = .5 * (fraction - .125) + .75 * (1 - fraction - .25);
    Gas gas{0., 0., 0., initial};
    auto rates = u;
    solver.stageRate(rates, gas, 1., mu, 2., 1., 1., true);
    solver.solve(u, gas, 1., mu, 2., 1., 1., true);
    EXPECT_NEAR(gas[3] * 0x1p120, 1., 1.e-14);
    EXPECT_NEAR(u[0][0], (.125 + fraction) / 2, 1.e-14);
    EXPECT_NEAR(u[1][0], (.25 + 3 * (1 - fraction)) / 4, 1.e-14);
    EXPECT_NEAR(rates[0][0] + .125, u[0][0], 1.e-14);
    EXPECT_NEAR(rates[1][0] + .25, u[1][0], 1.e-14);
}

TYPED_TEST(Multigroup, UnresolvedLossesInTwoScatteringBandsHeatTheGas) {
    std::array<FrequencyGroup, 2> const bands{{{1., 1., .5}, {infinity, 3., 2.}}};
    TypeParam solver(bands);
    std::array u{this->isotropic(.5), this->isotropic(.5)};
    Gas gas{0., 0., 0., 0x1p-80};
    // With R=2, the two absorption depths are 2^-60 and 3*2^-60.
    // Gas gains R times the lost energy even though both bands round back.
    solver.solve(u, gas, 1., 1., 2., 0x1p-59, 2., true);
    EXPECT_DOUBLE_EQ(gas[3], 0x1p-80 + 0x1p-58);
    EXPECT_EQ(u[0][0], .5);
    EXPECT_EQ(u[1][0], .5);
}

TYPED_TEST(Multigroup, StationaryOpticallyThickMomentsRemainFinite) {
    auto const c = this->c;
    double const mu = c.kB / c.amu / std::pow(c.aR, .25);
    // h=2 gives B=16. The absorption/emission and scattering terms
    // separately overflow in unnormalized form, even at equilibrium.
    for (auto const band : {FrequencyGroup{infinity, 0x1p1022, 0.},
             FrequencyGroup{infinity, 0., 0x1p1022},
             FrequencyGroup{infinity, 0x1p1021, 0x1p1021}}) {
        std::array const bands{band};
        TypeParam solver(bands);
        for (double dt : {1., 8.}) {
            Gas gas{0., 0., 0., 2.};
            auto const expected = this->isotropic(16.);
            auto initial = expected;
            if constexpr (expected.size() >= 9) {
                initial[4] = 8.;
                initial[7] = 4.;
            }
            std::array<typename TypeParam::Moments, 1> u{initial};
            auto rates = u;
            std::feclearexcept(FE_ALL_EXCEPT);
            solver.stageRate(rates, gas, 1., mu, 2., dt, 1., true);
            solver.solve(u, gas, 1., mu, 2., dt, 1., true);
            EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
            EXPECT_NEAR(gas[3], 2., 2.e-14);
            for (std::size_t i = 0; i < expected.size(); ++i) {
                EXPECT_NEAR(u[0][i], expected[i], 2.e-13);
                EXPECT_NEAR(initial[i] + dt * rates[0][i], expected[i], 2.e-13);
            }
        }
    }
}

TYPED_TEST(Multigroup, DiluteIsotropicScatteringIsIndependentOfStepUnits) {
    // The depth is one. Dividing a small moment by dt separately loses it.
    std::array<FrequencyGroup, 1> const bands{{{infinity, 0., 0x1p-1000}}};
    TypeParam solver(bands);
    auto const expected = this->isotropic(0x1p-200);
    std::array<typename TypeParam::Moments, 1> u{expected};
    Gas gas{0., 0., 0., 1.};
    solver.solve(u, gas, 1., 1., 2., 0x1p1000, 1., true);
    EXPECT_EQ(u[0], expected);
    EXPECT_EQ(gas[3], 1.);
}

TYPED_TEST(Multigroup, OpposingFluxesScatterWithoutAcceleratingGas) {
    std::array<FrequencyGroup, 3> const bands{{{1, 0, 8}, {2, 0, 8}, {infinity, 0, 0}}};
    TypeParam solver(bands);
    auto const iso = this->isotropic(.003);
    std::array u{iso, iso, iso};
    for (int g = 0; g < 3; ++g) {
        u[g][1] = g == 1 ? -.0003 : .0003;
        if constexpr (iso.size() >= 9) {
            u[g][4] = .0012;
            u[g][7] = .0009;
        }
        if constexpr (iso.size() == 16) {
            u[g][9] = .6 * u[g][1];
            u[g][12] = .2 * u[g][1];
        }
    }
    auto const initial = u;
    Gas gas{0, 0, 0, heat};
    solver.solve(u, gas, rho, this->mu, gammaGas, 1, 4, true);
    EXPECT_EQ(u[2], initial[2]);
    EXPECT_NEAR(gas[0], 0, 2e-15);
    EXPECT_NEAR(gas[3], heat, 2e-15);
    for (int g = 0; g < 2; ++g) {
        for (std::size_t f = 0; f < iso.size(); ++f) {
            EXPECT_NEAR(u[g][f] - iso[f], (initial[g][f] - iso[f]) / 3, 2e-15);
        }
    }
}

TYPED_TEST(Multigroup, MovingThermalEmissionIncludesFiniteBandEdges) {
    std::array<FrequencyGroup, 2> const bands{{{3 * this->temperature, 1, 0}, {infinity, 1, 0}}};
    TypeParam solver(bands);
    constexpr double v = 1e-5;
    Gas const gas{rho * v, 0, 0, heat + rho * v * v / 2};
    std::array rate{
        this->isotropic(blackbody * fraction), this->isotropic(blackbody * (1 - fraction))};
    solver.stageRate(rate, gas, rho, this->mu, gammaGas, 0, 1, true);
    // He et al. (2024), eq. 26. At H=0 the source restores the moving
    // equilibrium flux. The two edge contributions have opposite signs.
    for (int g = 0; g < 2; ++g) {
        double const slope = blackbody * (g == 0 ? 4 * fraction - edge : 4 * (1 - fraction) + edge);
        EXPECT_NEAR(rate[g][1] / v, slope / 3, 2e-12);
        if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
            EXPECT_NEAR(rate[g][9] / v, slope / 5, 2e-12);
            EXPECT_NEAR(rate[g][12] / v, slope / 15, 2e-12);
        }
    }
}

TYPED_TEST(Multigroup, SmoothScatteringSpectrumHasSignedDopplerEdgeMoments) {
    std::array<FrequencyGroup, 2> const bands{{{3 * this->temperature, 0, 1}, {infinity, 0, 1}}};
    TypeParam solver(bands), independent(bands, radiation::Redistribution::none);
    constexpr std::array n{2. / 7, -3. / 7, 6. / 7};
    auto const dipole = [&](auto& u, double h) {
        for (int d = 0; d < 3; ++d) {
            u[d + 1] = h * n[d];
        }
        if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
            u[9] = 3 * u[1] / 5;
            u[10] = u[2] / 5;
            u[11] = u[15] = u[3] / 5;
            u[12] = u[1] / 5;
            u[14] = 3 * u[2] / 5;
        }
    };
    // For H = f E n and beta = v n, the net gain of the lower band
    // has angular density v (f - n.omega) times the edge energy.
    constexpr double f = .1;
    auto expected = this->isotropic(f);
    dipole(expected, -1. / 3);
    for (double v : {-1e-5, 1e-5}) {
        Gas const gas{rho * v * n[0], rho * v * n[1], rho * v * n[2], heat + rho * v * v / 2};
        std::array rate{
            this->isotropic(blackbody * fraction), this->isotropic(blackbody * (1 - fraction))};
        for (auto& u : rate) {
            dipole(u, f * u[0]);
        }
        auto base = rate;
        solver.stageRate(rate, gas, rho, this->mu, gammaGas, 0, 1);
        independent.stageRate(base, gas, rho, this->mu, gammaGas, 0, 1);
        for (std::size_t i = 0; i < expected.size(); ++i) {
            double const low = rate[0][i] - base[0][i];
            double const high = rate[1][i] - base[1][i];
            EXPECT_NEAR(low, v * blackbody * edge * expected[i], 2e-18) << i;
            EXPECT_NEAR(low + high, 0, 2e-19) << i;
        }
    }
}

TYPED_TEST(Multigroup, ScatteringPopulatesAnEmptyBandOnlyInMotion) {
    constexpr double ratio = 2;
    for (double opacity : {0., 6.}) {
        std::array<FrequencyGroup, 2> const bands{
            {{3 * this->temperature, 0, 6}, {infinity, 0, opacity}}};
        TypeParam solver(bands);
        for (double v : {0., 1e-5}) {
            Gas const gas{rho * v, 0, 0, heat + rho * v * v / 2};
            std::array rate{this->isotropic(blackbody * fraction), this->isotropic(0)};
            solver.stageRate(rate, gas, rho, this->mu, gammaGas, 0, ratio, true);
            // Averaging max(mu_out - mu_in, 0) over isotropic incidence
            // gives (1 + mu_out)^2 / 4. Integrate its outgoing moments.
            double const s = v * 6 * blackbody * edge / ratio;
            EXPECT_NEAR(rate[1][0], s / 3, 2e-18);
            EXPECT_NEAR(rate[1][1], s / 6, 2e-18);
            if constexpr (std::tuple_size_v<typename TypeParam::Moments> >= 9) {
                EXPECT_NEAR(rate[1][4], 2 * s / 15, 2e-18);
                EXPECT_NEAR(rate[1][7], s / 10, 2e-18);
            }
            if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
                EXPECT_NEAR(rate[1][9], s / 10, 2e-18);
                EXPECT_NEAR(rate[1][12], s / 30, 2e-18);
            }
        }
    }
}

TYPED_TEST(Multigroup, ScatteredBeamShiftsAgainstItsIncidentDirection) {
    // A co-flowing beam can only redshift. A counterflowing beam can only
    // blueshift. The receiving bands are transparent and initially empty.
    std::array<FrequencyGroup, 3> const bands{
        {{this->temperature, 0, 0}, {3 * this->temperature, 0, 1}, {infinity, 0, 0}}};
    TypeParam solver(bands);
    constexpr double v = 0.01;
    Gas const gas{rho * v, 0, 0, heat + rho * v * v / 2};
    for (double sign : {-1., 1.}) {
        typename TypeParam::Moments beam{blackbody, sign * blackbody};
        if constexpr (beam.size() >= 9) {
            beam[4] = blackbody;
        }
        if constexpr (beam.size() == 16) {
            beam[9] = beam[1];
        }
        std::array rate{this->isotropic(0), beam, this->isotropic(0)};
        solver.stageRate(rate, gas, rho, this->mu, gammaGas, 0, 1, true);
        auto const& received = rate[sign > 0 ? 0 : 2];
        EXPECT_GT(received[0], 0);
        EXPECT_NEAR(received[1], -sign * received[0] / 3, 1e-19);
        EXPECT_EQ(rate[sign > 0 ? 2 : 0], this->isotropic(0));
    }
}

TYPED_TEST(Multigroup, NearAlignedBeamPopulatesEmptyBandWithoutCancellation) {
    std::array<FrequencyGroup, 2> const bands{{{3 * this->temperature, 0, 1}, {infinity, 0, 0}}};
    TypeParam solver(bands);
    // For an incident cone with this cosine 1 - 2f + f^2 rounds to
    // zero, while the upward rate proportional to (1-f)^2 is positive.
    constexpr double f = 1 - 0x1p-29;
    typename TypeParam::Moments cone{1, f};
    if constexpr (cone.size() >= 9) {
        cone[4] = f * f;
        cone[7] = (1 - f * f) / 2;
    }
    if constexpr (cone.size() == 16) {
        cone[9] = f * f * f;
        cone[12] = f * cone[7];
    }
    Gas const gas{.01, 0, 0, heat + .00005};
    std::array rate{cone, this->isotropic(0)};
    solver.stageRate(rate, gas, 1, this->mu, gammaGas, 0, 1, true);
    auto const& received = rate[1];
    ASSERT_GT(received[0], 0);
    EXPECT_LE(std::abs(received[1]), received[0]);
    if constexpr (cone.size() >= 9) {
        EXPECT_NEAR(received[1] / received[0], (2 + f) / 3, 1e-14);
        EXPECT_NEAR(received[4] / received[0], (3 + 2 * f + f * f) / 6, 1e-14);
    }
}

TYPED_TEST(Multigroup, StiffTransferThroughNarrowBand) {
    // The Doppler shift exceeds the width of the middle band. It both
    // receives and scatters in this single backward Euler step.
    for (double sigma : {10., 1e7}) {
        SCOPED_TRACE(sigma);
        double const k = sigma == 10 ? 2 : 0;
        std::array<FrequencyGroup, 3> const bands{{{2 * this->temperature, k, sigma},
            {2.000001 * this->temperature, k, sigma}, {infinity, k, sigma}}};
        TypeParam solver(bands);
        std::array u{this->isotropic(1e-4), this->isotropic(1e-9), this->isotropic(1e-9)};
        Gas gas{.01, 0, 0, heat + .00005};
        auto const initial = u;
        auto const before = gas;
        solver.solve(u, gas, 1, this->mu, gammaGas, 1, 1, true);
        auto rate = u;
        solver.stageRate(rate, gas, 1, this->mu, gammaGas, 0, 1, true);
        double energy = gas[3] - before[3], momentum = gas[0] - before[0];
        for (int i = 0; i < 3; ++i) {
            EXPECT_GT(u[i][0], std::abs(u[i][1]));
            for (std::size_t f = 0; f < u[i].size(); ++f) {
                EXPECT_NEAR(u[i][f] - initial[i][f], rate[i][f], 1e-16 * sigma);
            }
            energy += u[i][0] - initial[i][0];
            momentum += u[i][1] - initial[i][1];
        }
        EXPECT_NEAR(energy, 0, 2e-17);
        EXPECT_NEAR(momentum, 0, 2e-17);
    }
}

TEST(FrequencyGroup, StiffDopplerTransferPreservesColdGas) {
    auto const c = getCodeConstants();
    double const t = (gammaGas - 1) * c.amu / c.kB * 1e-6;
    std::array<FrequencyGroup, 2> const bands{{{3 * t, 0, 200}, {infinity, 0, 0}}};
    MultigroupExchange<2> solver(bands);
    std::array<MultigroupExchange<2>::Moments, 2> u{};
    u[0][0] = .001;
    u[0][4] = u[0][7] = u[0][0] / 3;
    Gas gas{.01, 0, 0, .000051};
    solver.solve(u, gas, 1, 1, gammaGas, 1, 1, true);
    EXPECT_GT(u[1][0], 0);
    EXPECT_GT(gas[3], .5 * (sqr(gas[0]) + sqr(gas[1]) + sqr(gas[2])));
    EXPECT_NEAR(gas[3] + u[0][0] + u[1][0], .001051, 1e-17);
    EXPECT_NEAR(gas[0] + u[0][1] + u[1][1], .01, 1e-17);
}

// Keep kT well below the electron rest energy. Scale the material density
// with the Planck energy to retain a finite radiation-to-gas energy ratio.
struct ThermalSpectrum {
    static constexpr double t = 1e7, ratio = 2;
    static constexpr std::array x{.5, 3., 7.};    // Representative h nu / (kB T)
    static constexpr std::array<FrequencyGroup, 3> bands{
        {{t, 0, 2}, {5 * t, 0, 2}, {infinity, 0, 2}}};
    Constants const c = getCodeConstants();
    double const bb = c.aR * t * t * t * t;
    double const density = bb / 1e-4;
    double const mu = t * c.kB / ((gammaGas - 1) * c.amu * heat);
    Gas const rest{0, 0, 0, heat * density};
};

// kT exceeds m_e c^2, and the highest representative photon energy exceeds
// 5 m_e c^2. The last midpoint uses the width of the preceding finite band.
struct RelativisticSpectrum {
    static constexpr double t = 1e10, ratio = 2;
    static constexpr std::array x{.25, .75, 1.75, 3.25};
    static constexpr std::array<FrequencyGroup, 4> bands{
        {{.5 * t, 0, 2}, {t, 0, 2}, {2.5 * t, 0, 2}, {infinity, 0, 2}}};
    Constants const c = getCodeConstants();
    double const bb = c.aR * sqr(sqr(t));
    double const density = bb / 1e-4;
    double const mu = t * c.kB / ((gammaGas - 1) * c.amu * heat);
    Gas const rest{0, 0, 0, heat * density};
};

TYPED_TEST(Multigroup, RelativisticComptonScalesOnceWithComovingDonorEnergy) {
    RelativisticSpectrum const p;
    TypeParam solver(p.bands, radiation::Redistribution::none, radiation::Compton::relativistic);
    constexpr bool m1 = std::tuple_size_v<typename TypeParam::Moments> == 4;
    constexpr double v = .125, b2 = v * v;
    double const lorentz = m1 ? 1 + .5 * b2 : 1 / std::sqrt(1 - b2);
    double const frame = m1 ? 1 + (1 + b2) * (4. / 3) * b2 : (1 + b2 / 3) / (1 - b2);
    Gas const moving{p.density * v, 0, 0, p.density * (heat + .5 * b2)};
    // Match J and the gas temperature. An empty receiver has no local source
    // or stimulated gain, so only the overall collision clock changes.
    for (int source : {0, 3}) {
        std::array<typename TypeParam::Moments, 4> rest{}, boosted{};
        rest[source] = this->isotropic(.005 * p.bb);
        boosted[source] = this->isotropic(rest[source][0] / frame);
        solver.stageRate(rest, p.rest, p.density, p.mu, gammaGas, 0, p.ratio, true);
        solver.stageRate(boosted, moving, p.density, p.mu, gammaGas, 0, p.ratio, true);
        int const receiver = 3 - source;
        ASSERT_GT(rest[receiver][0], 0);
        EXPECT_NEAR(boosted[receiver][0] / rest[receiver][0], lorentz, 1.e-11);
    }
}

TYPED_TEST(Multigroup, RelativisticComptonRecoversColdKleinNishinaExtinction) {
    // At h nu = m_e c^2 the angle-integrated Klein-Nishina cross section
    // divided by sigma_T is 5/3 - (9/8) ln(3). Allow O(theta) thermal corrections.
    ThermalSpectrum const p;
    double const rest = PhysicalConstants::electronMass<double>() * getUnits().g2code() * sqr(p.c.c) / p.c.kB;
    constexpr double theta = 1e-3, sigma = 2;
    std::array<FrequencyGroup, 3> const bands{
        {{.75 * rest, 0, sigma}, {1.25 * rest, 0, sigma}, {infinity, 0, sigma}}};
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::relativistic);
    std::array<typename TypeParam::Moments, 3> u{};
    u[1] = this->isotropic(1e-6 * p.bb);
    double const h = .1 * u[1][0];
    u[1][1] = h;
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
        u[1][9] = .6 * h;
        u[1][12] = .2 * h;
    }
    double const mu = p.mu * theta * rest / p.t;
    solver.updateTransport(theta * rest);
    EXPECT_NEAR(solver.transportExtinction(1) / sigma, 5. / 3 - 9. / 8 * std::log(3.), theta);
    solver.stageRate(u, p.rest, p.density, mu, gammaGas, 0, p.ratio, true);
    EXPECT_NEAR(-u[1][1] * p.ratio / (p.c.c * sigma * h), 5. / 3 - 9. / 8 * std::log(3.), theta);
}

TYPED_TEST(Multigroup, RelativisticComptonColdElectronRecoil) {
    // At h nu = m_e c^2, integrate (1-r) d sigma_KN / sigma_T from
    // r=1/3 to 1. The mean loss per incident photon per Thomson depth
    // includes the reduced collision probability.
    ThermalSpectrum const p;
    double const rest = PhysicalConstants::electronMass<double>() * getUnits().g2code() * sqr(p.c.c) / p.c.kB;
    constexpr int source = 96;
    double const width = rest / (source + .5);
    std::vector<FrequencyGroup> bands(source + 2);
    for (int g = 0; g <= source; ++g) {
        bands[g] = {(g + 1) * width, 0, 2};
    }
    bands.back() = {infinity, 0, 2};
    std::vector<typename TypeParam::Moments> u(bands.size());
    u[source] = this->isotropic(p.bb);
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::relativistic);
    solver.stageRate(u, p.rest, p.density, p.mu * 1.e-6 * rest / p.t, gammaGas, 0, p.ratio, true);
    double power = 0;
    for (auto const& du : u) {
        power += du[0];
    }
    double const loss = -power * p.ratio / (2 * p.c.c * p.bb);
    EXPECT_NEAR(loss, 97. / 54 - 1.5 * std::log(3.), .003);
}

TYPED_TEST(Multigroup, RelativisticComptonSoftPhotonAmplification) {
    // For a dilute, soft line the Thomson energy gain in a Maxwell–Jüttner
    // gas is 4 <p^2>/3 = 4 theta K3(1/theta)/K2(1/theta) per Thomson depth.
    RelativisticSpectrum const p;
    double const rest = PhysicalConstants::electronMass<double>() * getUnits().g2code() * sqr(p.c.c) / p.c.kB;
    double const theta = p.t / rest;
    double const expected = 4 * theta * std::cyl_bessel_k(3, 1 / theta) /
        std::cyl_bessel_k(2, 1 / theta);
    constexpr int n = 161;
    std::vector<FrequencyGroup> bands(n);
    std::vector<typename TypeParam::Moments> u(n);
    for (int i = 0; i < n; ++i) {
        bands[i] = {i + 1 == n ? infinity : rest * 1.e-7 * std::exp(.09 * (i - 64)), 0, 2};
    }
    double const initial = p.bb * 1.e-34;
    for (auto mode : {radiation::Compton::relativistic, radiation::Compton::full}) {
        SCOPED_TRACE(static_cast<int>(mode));
        std::fill(u.begin(), u.end(), typename TypeParam::Moments{});
        u[64] = this->isotropic(initial);
        TypeParam solver(bands, radiation::Redistribution::none, mode);
        solver.stageRate(u, p.rest, p.density, p.mu, gammaGas, 0, p.ratio, true);
        double gain = 0;
        for (auto const& du : u) {
            gain += du[0] / initial;
        }
        EXPECT_NEAR(gain * p.ratio / (2 * p.c.c), expected, .02 * expected);
    }
}

TYPED_TEST(Multigroup, RelativisticComptonPreservesPlanckAndBoseEquilibria) {
    RelativisticSpectrum const p;
    TypeParam solver(p.bands, radiation::Redistribution::none, radiation::Compton::relativistic);
    for (double lambda : {1., 2.}) {
        SCOPED_TRACE(lambda);
        std::array<typename TypeParam::Moments, 4> initial{};
        double lo = 0;
        for (int g = 0; g < 4; ++g) {
            double const hi = p.bands[g].upper / p.t;
            double const b = p.bb * radiation::planckBand(lo, hi).fraction;
            double const r = std::expm1(p.x[g]) / (lambda * std::exp(p.x[g]) - 1);
            initial[g] = this->isotropic(b * r);
            lo = hi;
        }
        auto gas = p.rest;
        auto u = initial, rate = initial;
        solver.stageRate(rate, gas, p.density, p.mu, gammaGas, 0, p.ratio, true);
        solver.solve(u, gas, p.density, p.mu, gammaGas, 20, p.ratio, true);
        for (int g = 0; g < 4; ++g) {
            EXPECT_NEAR(rate[g][0], 0, 2e-14 * p.bb);
            EXPECT_NEAR(u[g][0], initial[g][0], 2e-13 * p.bb);
        }
        EXPECT_NEAR(gas[3], p.rest[3], 2e-13 * p.bb);
    }
}

TYPED_TEST(Multigroup, RelativisticComptonSkipsBandsAndConservesPhotons) {
    RelativisticSpectrum const p;
    TypeParam solver(p.bands, radiation::Redistribution::none, radiation::Compton::relativistic);
    for (int source : {0, 3}) {
        SCOPED_TRACE(source);
        std::array<typename TypeParam::Moments, 4> u{};
        u[source] = this->isotropic(.005 * p.bb);
        auto gas = p.rest;
        auto const initial = u;
        auto rate = u;
        // A zero diagonal isolates a single collision. An implicit nearest-
        // neighbor diffusion step alone could also fill the opposite band.
        solver.stageRate(rate, gas, p.density, p.mu, gammaGas, 0, p.ratio, true);
        EXPECT_GT(rate[3 - source][0], 1e-10 * p.bb);
        solver.solve(u, gas, p.density, p.mu, gammaGas, 10, p.ratio, true);
        double photons = 0, photonRate = 0, energy = gas[3] - p.rest[3];
        for (int g = 0; g < 4; ++g) {
            EXPECT_GT(u[g][0], 0);
            double const change = u[g][0] - initial[g][0];
            photons += change / p.x[g];
            photonRate += rate[g][0] / p.x[g];
            energy += p.ratio * change;
        }
        EXPECT_NEAR(photonRate, 0, 1e-14 * p.bb);
        EXPECT_NEAR(photons, 0, 1e-14 * p.bb);
        EXPECT_NEAR(energy, 0, 5e-14 * p.bb);
        EXPECT_GT((source == 0 ? -1 : 1) * (gas[3] - p.rest[3]), 0);
    }
}

TYPED_TEST(Multigroup, RelativisticComptonAndDopplerSatisfyEveryStageMoment) {
    RelativisticSpectrum const p;
    TypeParam solver(p.bands, radiation::Redistribution::doppler, radiation::Compton::relativistic);
    constexpr double dt = 3, v = .01;
    Gas const before{p.density * v, 0, 0, p.density * (heat + .5 * v * v)};
    std::array initial{this->isotropic(.002 * p.bb), this->isotropic(.01 * p.bb),
        this->isotropic(.02 * p.bb), this->isotropic(.04 * p.bb)};
    initial[2][1] = .1 * initial[2][0];
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
        initial[2][9] = .6 * initial[2][1];
        initial[2][12] = .2 * initial[2][1];
    }
    auto gas = before;
    auto u = initial, stage = initial;
    solver.solve(u, gas, p.density, p.mu, gammaGas, dt, p.ratio, true);
    solver.stageRate(stage, before, p.density, p.mu, gammaGas, dt, p.ratio, true);
    auto direct = u;
    solver.stageRate(direct, gas, p.density, p.mu, gammaGas, 0, p.ratio, true);
    double energy = gas[3] - before[3], momentum = gas[0] - before[0];
    for (int g = 0; g < 4; ++g) {
        for (std::size_t f = 0; f < u[g].size(); ++f) {
            double const delta = u[g][f] - initial[g][f];
            EXPECT_NEAR(delta, dt * stage[g][f], 2e-12 * p.bb) << g << ' ' << f;
            EXPECT_NEAR(delta, dt * direct[g][f], 2e-12 * p.bb) << g << ' ' << f;
        }
        energy += p.ratio * (u[g][0] - initial[g][0]);
        momentum += p.ratio * (u[g][1] - initial[g][1]) / p.c.c;
    }
    EXPECT_NEAR(energy, 0, 5e-14 * p.bb);
    EXPECT_NEAR(momentum, 0, 5e-14 * p.bb);
}

// D is fixed lab mass, heat is proper specific internal energy in units of c².
// Construct S and E-D independently of primitive recovery in the source.
Gas boostedMaterial(RelativisticSpectrum const& p, std::array<double, 3> const& beta) {
    double const w = 1 / std::sqrt(1 - sqr(beta[0]) - sqr(beta[1]) - sqr(beta[2]));
    double const scale = p.density * p.c.c * w * (1 + gammaGas * heat);
    double const tau = w - 1 + heat * (1 + gammaGas * (w * w - 1)) / w;
    return {scale * beta[0], scale * beta[1], scale * beta[2], p.density * sqr(p.c.c) * tau};
}

TYPED_TEST(Multigroup, FullComptonThomsonAngularEigenvalues) {
    // 3(1+cos² psi)/4 = 1 + P2(cos psi)/2. The quadrupole gain is
    // 1/10 of the incoming quadrupole. No odd harmonic survives.
    ThermalSpectrum const p;
    constexpr double t = 60;
    std::array<FrequencyGroup, 2> const bands{{{2 * t, 0, 2}, {infinity, 0, 2}}};
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::full);
    double const e = 1.e-6 * p.c.aR * sqr(sqr(t));
    std::array<typename TypeParam::Moments, 2> u{};
    auto& line = u[0];
    line[0] = e;
    line[1] = .1 * e;
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> >= 9) {
        line[4] = .45 * e;
        line[7] = .275 * e;
    }
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
        line[9] = .06 * e;
        line[12] = .02 * e;
    }
    auto thin = u;
    solver.stageRate(u, p.rest, p.density, p.mu * t / p.t, gammaGas, 0, p.ratio, true);
    solver.stageRate(thin, p.rest, p.density, p.mu * t / p.t, gammaGas, 1.e-22, p.ratio, true);
    for (std::size_t g = 0; g < u.size(); ++g) {
        for (std::size_t f = 0; f < line.size(); ++f) {
            EXPECT_NEAR(thin[g][f], u[g][f], 2e-13 * e * p.c.c);
        }
    }
    auto const change = [&](int f) { return (u[0][f] + u[1][f]) / (e * p.c.c); };
    EXPECT_NEAR(change(1), -.1, 5.e-5);
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> >= 9) {
        EXPECT_NEAR(change(4) - change(0) / 3, -.9 * (.45 - 1. / 3), 5.e-5);
    }
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
        EXPECT_NEAR(change(9), -.06, 5.e-5);
    }
}

TYPED_TEST(Multigroup, FullComptonColdRecoilAndMomentumTransfer) {
    // At x=1 the KN recoil loss integral L is known analytically. Because
    // r(1-z)=1-r, the transport loss integral of 1-rz is exactly 2L.
    ThermalSpectrum const p;
    double const rest = PhysicalConstants::electronMass<double>() * getUnits().g2code() * sqr(p.c.c) / p.c.kB;
    std::array<FrequencyGroup, 4> const bands{
        {{.5 * rest, 0, 2}, {.75 * rest, 0, 2}, {1.25 * rest, 0, 2}, {infinity, 0, 2}}};
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::full);
    std::array<typename TypeParam::Moments, 4> u{};
    u[2] = this->isotropic(p.bb);
    u[2][1] = .1 * p.bb;
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
        u[2][9] = .06 * p.bb;
        u[2][12] = .02 * p.bb;
    }
    solver.stageRate(u, p.rest, p.density, p.mu * 1.e-6 * rest / p.t, gammaGas, 0, p.ratio, true);
    double loss = 0, drag = 0;
    for (auto const& du : u) {
        loss -= du[0] / (p.c.c * p.bb);
        drag -= du[1] / (p.c.c * .1 * p.bb);
    }
    double const expected = 97. / 54 - 1.5 * std::log(3.);
    EXPECT_NEAR(loss, expected, 5e-4);
    EXPECT_NEAR(drag, 2 * expected, 5e-4);
}

TYPED_TEST(Multigroup, FullComptonIsotropicSoftLineSeesRelativisticBulkDrag) {
    // The cold Thomson four-force in isotropic lab radiation has
    // dE/dtau = beta dH/dtau = (4/3) W³ beta² E per proper-density depth.
    RelativisticSpectrum const p;
    constexpr double beta = .8, t = 1.e4;
    double const w = 1 / std::sqrt(1 - beta * beta);
    auto const gas = boostedMaterial(p, {beta, 0, 0});
    constexpr int n = 61;
    std::vector<FrequencyGroup> bands(n);
    std::vector<typename TypeParam::Moments> u(n);
    for (int g = 0; g < n; ++g) {
        bands[g] = {g == n - 1 ? infinity : .01 * t * std::exp(.1 * (g - n / 2)), 0, 2};
    }
    double const e = 1.e-16 * p.c.aR * sqr(sqr(t));
    u[n / 2] = this->isotropic(e);
    TypeParam solver(bands, radiation::Redistribution::doppler, radiation::Compton::full);
    solver.stageRate(u, gas, p.density, p.mu * t / p.t, gammaGas, 0, p.ratio, true);
    double gain = 0, force = 0;
    for (auto const& du : u) {
        gain += du[0] / (e * p.c.c);
        force += du[1] / (e * p.c.c);
    }
    double const expected = 4. / 3 * w * w * w * beta * beta;
    EXPECT_NEAR(gain, expected, .02 * expected);
    EXPECT_NEAR(beta * force, expected, .02 * expected);
}

TYPED_TEST(Multigroup, FullComptonPreservesBoseEquilibria) {
    RelativisticSpectrum const p;
    TypeParam solver(p.bands, radiation::Redistribution::doppler, radiation::Compton::full);
    for (double lambda : {1., 2.}) {
        std::array<typename TypeParam::Moments, 4> u{};
        double lo = 0;
        for (int g = 0; g < 4; ++g) {
            double const hi = p.bands[g].upper / p.t;
            double const b = p.bb * radiation::planckBand(lo, hi).fraction;
            u[g] = this->isotropic(b * std::expm1(p.x[g]) / (lambda * std::exp(p.x[g]) - 1));
            lo = hi;
        }
        solver.stageRate(u, p.rest, p.density, p.mu, gammaGas, 0, p.ratio, true);
        for (auto const& du : u) {
            for (double v : du) {
                EXPECT_NEAR(v, 0, 2e-14 * p.bb * p.c.c);
            }
        }
    }
}

TYPED_TEST(Multigroup, FullComptonConservesPhotonsAndFourMomentumAtHighSpeed) {
    RelativisticSpectrum const p;
    TypeParam solver(p.bands, radiation::Redistribution::doppler, radiation::Compton::full);
    double const dt = .25 / p.c.c;
    std::array const initial{this->isotropic(.001 * p.bb), this->isotropic(.003 * p.bb),
        this->isotropic(.007 * p.bb), this->isotropic(.005 * p.bb)};
    auto const run = [&](double beta) {
        SCOPED_TRACE(beta);
        auto const before = boostedMaterial(p, {beta, 0, 0});
        auto gas = before;
        auto u = initial, stage = initial;
        solver.solve(u, gas, p.density, p.mu, gammaGas, dt, p.ratio, true);
        solver.stageRate(stage, before, p.density, p.mu, gammaGas, dt, p.ratio, true);
        auto direct = u;
        solver.stageRate(direct, gas, p.density, p.mu, gammaGas, 0, p.ratio, true);
        double photons = 0;
        Gas change{};
        for (std::size_t g = 0; g < u.size(); ++g) {
            EXPECT_GT(u[g][0], std::abs(u[g][1]));
            EXPECT_NEAR(u[g][2], 0, 1e-14 * p.bb);
            EXPECT_NEAR(u[g][3], 0, 1e-14 * p.bb);
            photons += (u[g][0] - initial[g][0]) / p.x[g];
            for (std::size_t f = 0; f < u[g].size(); ++f) {
                double const delta = u[g][f] - initial[g][f];
                EXPECT_NEAR(delta, dt * stage[g][f], 2e-13 * p.bb) << g << ' ' << f;
                EXPECT_NEAR(delta, dt * direct[g][f], 2e-13 * p.bb) << g << ' ' << f;
                if (f < 4) {
                    change[(f + 3) % 4] += p.ratio * delta / (f == 0 ? 1 : p.c.c);
                }
            }
        }
        EXPECT_NEAR(photons, 0, 2e-13 * p.bb);
        EXPECT_GT(beta * change[0], 1e-7 * p.bb / p.c.c);
        for (int d = 0; d < 4; ++d) {
            // S and tau can both exceed the exchanged amount by seven orders of magnitude.
            EXPECT_NEAR(gas[d] - before[d], -change[d],
                8e-15 * std::abs(before[d]) + 2e-13 * p.bb);
        }
        return u;
    };
    auto const right = run(.8), left = run(-.8);
    for (std::size_t g = 0; g < right.size(); ++g) {
        for (std::size_t f = 0; f < right[g].size(); ++f) {
            bool const odd = (f >= 1 && f <= 3) || f >= 9;
            EXPECT_NEAR(right[g][f], odd ? -left[g][f] : left[g][f], 2e-12 * p.bb);
        }
    }
}

TYPED_TEST(Multigroup, FullComptonObliqueBoostCouplesAllAxes) {
    RelativisticSpectrum const p;
    std::array<FrequencyGroup, 2> const bands{{{p.t, 0, 2}, {infinity, 0, 2}}};
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::full);
    std::array const initial{this->isotropic(.001 * p.bb), this->isotropic(.002 * p.bb)};
    auto const rate = [&](double sign) {
        auto const gas = boostedMaterial(p, {.6 * sign, -.4 * sign, .3 * sign});
        auto u = initial;
        solver.stageRate(u, gas, p.density, p.mu, gammaGas, 0, p.ratio);
        return u;
    };
    auto const a = rate(1), b = rate(-1);
    double const unit = p.bb * p.c.c;
    for (std::size_t g = 0; g < a.size(); ++g) {
        for (std::size_t f = 0; f < a[g].size(); ++f) {
            bool const odd = (f >= 1 && f <= 3) || f >= 9;
            EXPECT_NEAR(a[g][f], odd ? -b[g][f] : b[g][f], 2e-12 * unit);
        }
    }
    EXPECT_GT(a[0][1] + a[1][1], 1e-8 * unit);
    EXPECT_LT(a[0][2] + a[1][2], -1e-8 * unit);
    EXPECT_GT(a[0][3] + a[1][3], 1e-8 * unit);
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> >= 9) {
        EXPECT_GT(std::abs(a[0][5]) + std::abs(a[1][5]), 1e-10 * unit);    // Pxy
    }
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
        EXPECT_GT(std::abs(a[0][13]) + std::abs(a[1][13]), 1e-10 * unit);    // Qxyz
    }
}

TYPED_TEST(Multigroup, FullComptonObliquePencilBeam) {
    ThermalSpectrum const p;
    double constexpr t = 60;
    std::array<FrequencyGroup, 2> const bands{{{2 * t, 0, 2}, {infinity, 0, 2}}};
    TypeParam solver(bands, radiation::Redistribution::none, radiation::Compton::full);
    double const e = 1.e-6 * p.c.aR * sqr(sqr(t));
    std::array<typename TypeParam::Moments, 2> u{};
    std::array const beam{1., .8, -.6, 0., .64, -.48, 0., .36, 0.,
        .512, -.384, 0., .288, 0., -.216, 0.};
    for (std::size_t f = 0; f < u[0].size(); ++f) {
        u[0][f] = e * beam[f];
    }
    solver.stageRate(u, p.rest, p.density, p.mu * t / p.t, gammaGas, 0, p.ratio);
    auto const change = [&](int f) { return (u[0][f] + u[1][f]) / (e * p.c.c); };
    EXPECT_NEAR(change(1), -.8, 5.e-4);
    EXPECT_NEAR(change(2), .6, 5.e-4);
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> >= 9) {
        EXPECT_NEAR(change(5), .9 * .48, 5.e-4);
    }
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
        EXPECT_NEAR(change(10), .384, 5.e-4);
    }
}

TYPED_TEST(Multigroup, FullComptonStiffEmissionRespectsHeatBudget) {
    // The first frozen-temperature emission exceeds the available heat by
    // nearly an order of magnitude. Check recovery and every implicit row.
    ThermalSpectrum const p;
    std::array<FrequencyGroup, 2> const bands{{{2 * p.t, 10, 2}, {infinity, 10, 2}}};
    TypeParam solver(bands, radiation::Redistribution::doppler, radiation::Compton::full);
    double const density = p.bb / .1;
    Gas gas{0, 0, 0, heat * density};
    double const initial = gas[3];
    std::array<typename TypeParam::Moments, 2> u{};
    double const dt = 1 / p.c.c;
    solver.solve(u, gas, density, p.mu, gammaGas, dt, p.ratio, true);
    ASSERT_GT(gas[3], 0);
    EXPECT_LT(gas[3], initial);
    EXPECT_NEAR(gas[3] + p.ratio * (u[0][0] + u[1][0]), initial, 1e-13 * initial);
    auto rate = u;
    solver.stageRate(rate, gas, density, p.mu, gammaGas, 0, p.ratio, true);
    for (std::size_t g = 0; g < u.size(); ++g) {
        for (std::size_t f = 0; f < u[g].size(); ++f) {
            EXPECT_NEAR(dt * rate[g][f], u[g][f], 2e-11 * initial);
        }
    }
}

TYPED_TEST(Multigroup, FullComptonRejectsNegativePressureWithoutMutation) {
    RelativisticSpectrum const p;
    TypeParam solver(p.bands, radiation::Redistribution::doppler, radiation::Compton::full);
    auto before = p.rest;
    // |S| < D c passes a speed-only check, but E² - |S|² c² < D² c⁴.
    before[0] = .5 * p.density * p.c.c;
    auto gas = before;
    std::array<typename TypeParam::Moments, 4> u{};
    u[0] = this->isotropic(.01 * p.bb);
    auto const initial = u;
    EXPECT_THROW(solver.solve(u, gas, p.density, p.mu, gammaGas, .1, p.ratio, true),
        std::domain_error);
    EXPECT_EQ(gas, before);
    EXPECT_EQ(u, initial);
}

TEST(FrequencyGroup, ComptonRequiresMultipleBandsAndOneThomsonOpacity) {
    using enum radiation::Redistribution;
    std::array<FrequencyGroup, 1> const gray{{{infinity, 0, 1}}};
    EXPECT_THROW((void) MultigroupExchange<1>(gray, none, true), std::invalid_argument);
    for (double sigma : {0., 1.}) {
        std::array<FrequencyGroup, 2> const bands{{{1, 0, sigma}, {infinity, 0, 0}}};
        EXPECT_THROW((void) MultigroupExchange<2>(bands, doppler, true), std::invalid_argument);
    }
    ThermalSpectrum const p;
    MultigroupExchange<3> solver(p.bands, none, true);
    std::array<MultigroupExchange<3>::Moments, 3> u{};
    auto gas = p.rest;
    EXPECT_THROW(solver.solve(u, gas, p.density, p.mu * 1000, gammaGas, 1, p.ratio, true),
        std::domain_error);
    EXPECT_EQ(gas, p.rest);
}

TEST(FrequencyGroup, UnresolvedKleinNishinaEnergyFailsBeforeDivision) {
    constexpr double edge = 2 * std::numeric_limits<double>::denorm_min();
    std::array<FrequencyGroup, 2> const bands{{{edge, 0, 2}, {infinity, 0, 2}}};
    for (auto mode : {radiation::Compton::relativistic, radiation::Compton::full}) {
        MultigroupExchange<1> solver(bands, radiation::Redistribution::none, mode);
        std::feclearexcept(FE_ALL_EXCEPT);
        EXPECT_THROW(solver.updateTransport(1.e7), std::domain_error);
        EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
    }
}

TEST(FrequencyGroup, UnresolvedComptonBandsFailWithoutFloatingPointTraps) {
    ThermalSpectrum const p;
    // At the first edge the weight overflows. At the second the Planck
    // fraction itself is zero. Neither is a resolvable frequency bin.
    for (double x : {1.e-100, 1.e-120}) {
        std::array<FrequencyGroup, 2> const bands{{{x * p.t, 0, 2}, {infinity, 0, 2}}};
        MultigroupExchange<1> solver(bands, radiation::Redistribution::none, true);
        std::array<MultigroupExchange<1>::Moments, 2> u{{{p.bb}, {p.bb}}};
        auto gas = p.rest;
        std::feclearexcept(FE_ALL_EXCEPT);
        EXPECT_THROW(solver.solve(u, gas, p.density, p.mu, gammaGas, 1, p.ratio, true),
            std::domain_error);
        EXPECT_EQ(std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW), 0);
        EXPECT_EQ(gas, p.rest);
    }
}

TYPED_TEST(Multigroup, ComptonPreservesResolvedTailWithUnderflowingMidpoint) {
    // The second band starts at x=520. Its midpoint occupation exp(-780)
    // rounds to zero, but the integrated energy and their ratio are normal.
    constexpr double t = 1.e6;
    constexpr std::array<FrequencyGroup, 2> bands{{{520 * t, 0, 2}, {infinity, 0, 2}}};
    TypeParam solver(bands, radiation::Redistribution::none, true);
    double const bb = this->c.aR * sqr(sqr(t));
    double const tail = bb * radiation::planckBand(520, infinity).fraction;
    ASSERT_TRUE(std::isnormal(tail));
    double const density = bb / 1.e-4;
    double const mu = t * this->c.kB / ((gammaGas - 1) * this->c.amu * heat);
    Gas gas{0, 0, 0, heat * density};
    std::array u{this->isotropic(bb), this->isotropic(tail)};
    solver.solve(u, gas, density, mu, gammaGas, 1., 1., true);
    EXPECT_NEAR(u[1][0] / tail, 1., 2e-13);
}

TYPED_TEST(Multigroup, ComptonApproachesBlackbodyEnergyTransferRate) {
    // Integration of the continuum Kompaneets equation for Planck radiation
    // at Tr gives dE/dt = 4 (c/R) sigma E kB (T-Tr) / (me c^2).
    ThermalSpectrum const p;
    double const rest = PhysicalConstants::electronMass<double>() * getUnits().g2code() * sqr(p.c.c) / p.c.kB;
    constexpr double sigma = 2;
    for (double r : {.5, 1.5}) {
        SCOPED_TRACE(r);
        double const energy = p.bb * sqr(sqr(r));
        double const expected = 4 * p.c.c / p.ratio * sigma * energy * p.t * (1 - r) / rest;
        auto const error = [&](int n) {
            std::vector<FrequencyGroup> bands(n + 1);
            std::vector<typename TypeParam::Moments> u(n + 1);
            double lo = 0;
            for (int g = 0; g <= n; ++g) {
                double const hi = g == n ? infinity : 36. * (g + 1) / n;
                bands[g] = {hi * p.t, 0, sigma};
                u[g] = this->isotropic(energy * radiation::planckBand(lo / r, hi / r).fraction);
                lo = hi;
            }
            TypeParam solver(bands, radiation::Redistribution::none, true);
            solver.stageRate(u, p.rest, p.density, p.mu, gammaGas, 0, p.ratio, true);
            double measured = 0;
            for (auto const& du : u) {
                measured += du[0];
            }
            return std::abs(measured / expected - 1);
        };
        double const coarse = error(96), fine = error(384);
        EXPECT_LT(fine, .005);
        EXPECT_LT(fine, coarse / 6);
    }
}

TYPED_TEST(Multigroup, ComptonPreservesBoseEquilibriumAndIncludesStimulatedScattering) {
    ThermalSpectrum const p;
    TypeParam solver(p.bands, radiation::Redistribution::none, true);
    auto const spectrum = [&](double lambda, double scale) {
        std::array<typename TypeParam::Moments, 3> u{};
        double lo = 0;
        for (int g = 0; g < 3; ++g) {
            double const hi = p.bands[g].upper / p.t;
            double const b = p.bb * radiation::planckBand(lo, hi).fraction;
            double const r =
                lambda == 1 ? 1 : std::expm1(p.x[g]) / (lambda * std::exp(p.x[g]) - 1);
            u[g] = this->isotropic(scale * b * r);
            lo = hi;
        }
        return u;
    };
    for (double lambda : {1., 2.}) {
        auto const initial = spectrum(lambda, 1);
        auto u = initial, rate = initial;
        auto gas = p.rest;
        solver.stageRate(rate, gas, p.density, p.mu, gammaGas, 0, p.ratio, true);
        solver.solve(u, gas, p.density, p.mu, gammaGas, 2000, p.ratio, true);
        for (int g = 0; g < 3; ++g) {
            EXPECT_NEAR(rate[g][0], 0, 1e-15 * p.bb);
            EXPECT_NEAR(u[g][0], initial[g][0], 2e-13 * p.bb);
        }
        EXPECT_NEAR(gas[3], p.rest[3], 2e-13 * p.bb);
    }
    // At a times the Planck spectrum, the net rate scales as a(a-1).
    auto bright = spectrum(1, 2), dim = spectrum(1, .5);
    solver.stageRate(bright, p.rest, p.density, p.mu, gammaGas, 0, p.ratio, true);
    solver.stageRate(dim, p.rest, p.density, p.mu, gammaGas, 0, p.ratio, true);
    EXPECT_GT(bright[0][0], 0);
    for (int g = 0; g < 3; ++g) {
        EXPECT_NEAR(bright[g][0], -8 * dim[g][0], 1e-15 * p.bb);
    }
}

TYPED_TEST(Multigroup, ComptonConservesPhotonsAndExchangesHeatInBothDirections) {
    ThermalSpectrum const p;
    TypeParam solver(p.bands, radiation::Redistribution::none, true);
    for (int source : {0, 2}) {
        SCOPED_TRACE(source);
        std::array<typename TypeParam::Moments, 3> initial{};
        initial[source] = this->isotropic(.025 * p.bb);
        for (double dt : {.5, 2000.}) {
            SCOPED_TRACE(dt);
            auto gas = p.rest;
            auto u = initial, stage = initial;
            solver.solve(u, gas, p.density, p.mu, gammaGas, dt, p.ratio, true);
            solver.stageRate(stage, p.rest, p.density, p.mu, gammaGas, dt, p.ratio, true);
            auto direct = u;
            solver.stageRate(direct, gas, p.density, p.mu, gammaGas, 0, p.ratio, true);
            double photons = 0, energy = gas[3] - p.rest[3];
            for (int g = 0; g < 3; ++g) {
                EXPECT_GT(u[g][0], 0);
                double const change = u[g][0] - initial[g][0];
                photons += change / p.x[g];
                energy += p.ratio * change;
                auto const iso = this->isotropic(u[g][0]);
                for (std::size_t f = 0; f < iso.size(); ++f) {
                    double const delta = u[g][f] - initial[g][f];
                    EXPECT_NEAR(u[g][f], iso[f], 1e-14 * p.bb);
                    EXPECT_NEAR(delta, dt * stage[g][f], 1e-14 * p.bb);
                    EXPECT_NEAR(delta, dt * direct[g][f], 2e-12 * p.bb);
                }
            }
            EXPECT_NEAR(photons, 0, 1e-14 * p.bb);
            EXPECT_NEAR(energy, 0, 5e-14 * p.bb);
            EXPECT_GT((source == 0 ? -1 : 1) * (gas[3] - p.rest[3]), 0);
        }
    }
}

TYPED_TEST(Multigroup, ComptonAndDopplerShareAnImplicitStage) {
    ThermalSpectrum const p;
    TypeParam solver(p.bands, radiation::Redistribution::doppler, true), coherent(p.bands);
    constexpr double dt = 8, v = .01;
    Gas const before{p.density * v, 0, 0, p.density * (heat + .5 * v * v)};
    std::array initial{
        this->isotropic(.02 * p.bb), this->isotropic(.04 * p.bb), this->isotropic(.08 * p.bb)};
    initial[0][1] = .1 * initial[0][0];
    if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
        initial[0][9] = .6 * initial[0][1];
        initial[0][12] = .2 * initial[0][1];
    }
    auto u = initial;
    auto gas = before;
    solver.solve(u, gas, p.density, p.mu, gammaGas, dt, p.ratio, true);
    auto rate = u, elastic = u;
    solver.stageRate(rate, gas, p.density, p.mu, gammaGas, 0, p.ratio, true);
    coherent.stageRate(elastic, gas, p.density, p.mu, gammaGas, 0, p.ratio, true);
    EXPECT_GT(std::abs(rate[0][0] - elastic[0][0]), 1e-9 * p.bb);
    double energy = gas[3] - before[3], momentum = gas[0] - before[0];
    for (int g = 0; g < 3; ++g) {
        for (std::size_t f = 0; f < u[g].size(); ++f) {
            EXPECT_NEAR(u[g][f] - initial[g][f], dt * rate[g][f], 2e-13 * p.bb);
        }
        energy += p.ratio * (u[g][0] - initial[g][0]);
        momentum += p.ratio * (u[g][1] - initial[g][1]) / p.c.c;
    }
    EXPECT_NEAR(energy, 0, 5e-14 * p.bb);
    EXPECT_NEAR(momentum, 0, 5e-14 * p.bb);
}

TYPED_TEST(Multigroup, MovingStageSatisfiesAllMomentsAndConservesWeightedTotals) {
    constexpr double dt = .25, ratio = 3;
    Gas const gas0{.025, -.014, .01, .012};
    std::array const initial{this->isotropic(.0012), this->isotropic(.0004)};
    for (double scattering : {0., 180.}) {
        SCOPED_TRACE(scattering);
        std::array<FrequencyGroup, 2> const bands{
            {{3 * this->temperature, 2, 3}, {infinity, 7, scattering}}};
        TypeParam solver(bands);
        auto gas = gas0;
        auto u = initial, rate = initial;
        solver.solve(u, gas, rho, this->mu, gammaGas, dt, ratio);
        solver.stageRate(rate, gas0, rho, this->mu, gammaGas, dt, ratio);
        auto direct = u;
        solver.stageRate(direct, gas, rho, this->mu, gammaGas, 0, ratio);
        for (int g = 0; g < 2; ++g) {
            for (std::size_t f = 0; f < u[g].size(); ++f) {
                EXPECT_NEAR(u[g][f], initial[g][f] + dt * direct[g][f], 2e-14) << g << ' ' << f;
                EXPECT_NEAR(rate[g][f], direct[g][f], 5e-14) << g << ' ' << f;
            }
        }
        for (int d = 0; d < 4; ++d) {
            int const f = (d + 1) % 4;
            double const delta = (u[0][f] - initial[0][f]) + (u[1][f] - initial[1][f]);
            EXPECT_NEAR(gas[d] - gas0[d], -ratio * delta / (d == 3 ? 1 : this->c.c), 1e-16);
        }
    }
}

TYPED_TEST(Multigroup, SingleBandMatchesGrayExchange) {
    constexpr std::array<FrequencyGroup, 1> bands{{{infinity, 2, 3}}};
    TypeParam solver(bands);
    constexpr Opacities op{2, 5, 3};
    constexpr double dt = .25, ratio = 3;
    Gas gas{0, 0, 0, heat};
    std::array<typename TypeParam::Moments, 1> u{this->isotropic(.0017)};
    auto gray = u[0];
    auto material = gas;
    solver.solve(u, gas, rho, this->mu, gammaGas, dt, ratio, true);
    if constexpr (gray.size() == 4) {
        std::array<double, 4> m1{gray[1], gray[2], gray[3], gray[0]};
        solveImplicitRadiation(m1, material, rho, this->mu, op, gammaGas, dt, nullptr, ratio);
        gray = {m1[3], m1[0], m1[1], m1[2]};
    } else if constexpr (gray.size() == 9) {
        radiation::solveImplicitM2(
            gray, material, rho, this->mu, op, gammaGas, dt, nullptr, ratio, true);
    } else {
        radiation::solveImplicitM3(
            gray, material, rho, this->mu, op, gammaGas, dt, nullptr, ratio, true);
    }
    for (std::size_t f = 0; f < gray.size(); ++f) {
        EXPECT_NEAR(u[0][f], gray[f], 2e-14);
    }
    EXPECT_NEAR(gas[3], material[3], 2e-14);
}

void compareGrayM1(double temperature, double radiationTemperature, double ratio, double reducedFlux,
    double speed, double absorption, double scattering) {
    auto const c = getCodeConstants();
    constexpr double mu = .6;
    double const energy = c.aR * std::pow(radiationTemperature, 4);
    double const internal = energy / ratio;
    double const density = internal * (gammaGas - 1) * mu * c.amu / (c.kB * temperature);
    std::array<double, 3> const beam{.93796, .30348, .16770};
    std::array<double, 3> const motion{-.04511, -.99779, -.04873};
    Gas gas{0, 0, 0, internal};
    std::array<MultigroupExchange<1>::Moments, 1> u{{{energy, reducedFlux * energy}}};
    for (int d = 0; d < 3; ++d) {
        if (speed != 0)
            u[0][1 + d] = reducedFlux * energy * beam[d];
        gas[d] = density * c.c * speed * motion[d];
        gas[3] += .5 * gas[d] * gas[d] / density;
    }
    auto const before = gas;
    auto const initial = u.front();
    Gas gray{initial[1], initial[2], initial[3], energy};
    auto material = gas;
    Opacities const op{absorption, absorption + scattering, scattering};
    solveImplicitRadiation(gray, material, density, mu, op, gammaGas, 1, nullptr, 1);
    std::array<FrequencyGroup, 1> const bands{{{infinity, absorption, scattering}}};
    MultigroupExchange<1> solver(bands);
    solver.solve(u, gas, density, mu, gammaGas, 1, 1, false);
    double kinetic = 0, grayKinetic = 0;
    for (int d = 0; d < 3; ++d) {
        kinetic += .5 * gas[d] * gas[d] / density;
        grayKinetic += .5 * material[d] * material[d] / density;
        EXPECT_NEAR(u[0][d + 1], gray[d], 3e-14 * energy);
        EXPECT_NEAR(c.c * (gas[d] - before[d]), initial[d + 1] - u[0][d + 1],
            2e-15 * (energy + c.c * std::abs(before[d])));
    }
    EXPECT_GT(gas[3], kinetic);
    EXPECT_NEAR(gas[3] - kinetic, material[3] - grayKinetic, 2e-9 * internal);
    EXPECT_NEAR(u[0][0], gray[3], 3e-14 * energy);
    EXPECT_NEAR(gas[3] - before[3], energy - u[0][0], 2e-15 * energy);
}

TEST(MultigroupM1, RadiationDominatedRecoilMatchesGray) {
    for (double flux : {0., .5}) {
        SCOPED_TRACE(flux);
        compareGrayM1(1e5, 1e5, 1e5, flux, 0, 10, 0);
    }
}

TEST(MultigroupM1, DragBeforeThermalBalanceMatchesGray) {
    // The first lagged scattering gain exceeds the gas heat for kappa=2.0346.
    for (double absorption : {0., 2.0346}) {
        SCOPED_TRACE(absorption);
        compareGrayM1(227818.6, .5553 * 227818.6, 842.6, .68874, .0055722, absorption, 81566.27);
    }
}

TEST(MultigroupM1, UnconvergedAngularIterationDoesNotCommit) {
    // The linearized coherent flux iteration contracts by about -0.86 per sweep.
    std::array<FrequencyGroup, 1> const bands{{{infinity, 0, 100}}};
    MultigroupExchange<1> solver(bands);
    Gas gas{0, 0, 0, 1e-6};
    std::array<MultigroupExchange<1>::Moments, 1> u{{{.65, 1e-5}}};
    auto const initial = u;
    auto const material = gas;
    EXPECT_THROW(solver.solve(u, gas, 1, .6, gammaGas, 1, 1, false), std::runtime_error);
    EXPECT_EQ(u, initial);
    EXPECT_EQ(gas, material);
}

TEST(MultigroupM1, DragCannotRescueNegativeInitialHeat) {
    std::array<FrequencyGroup, 1> const bands{{{infinity, 2.0346, 81566.27}}};
    MultigroupExchange<1> solver(bands);
    Gas gas{.005, 0, 0, 1e-5};
    std::array<MultigroupExchange<1>::Moments, 1> u{{{4e-5, -2e-5}}};
    auto const initial = u;
    auto const material = gas;
    EXPECT_THROW(solver.solve(u, gas, 1, .6, gammaGas, 1, 1, false), std::domain_error);
    EXPECT_EQ(u, initial);
    EXPECT_EQ(gas, material);
}

TYPED_TEST(Multigroup, StiffAbsorptionAgainstMaterialMotion) {
    for (double scattering : {0., 1., 300.}) {
        SCOPED_TRACE(scattering);
        auto const c = getCodeConstants();
        double const beta = -0.05;
        Gas gas{beta, 0, 0, heat + 0.5 * beta * beta};
        std::array<FrequencyGroup, 2> const bands{{{1, 0, 0}, {infinity, 100, scattering}}};
        TypeParam exchange(bands, radiation::Redistribution::none);
        std::array u{this->isotropic(1e-6), this->isotropic(1e-5)};
        // A mixture of an isotropic field (20%) and a forward beam (80%).
        u[1][1] = 8e-6;
        if constexpr (std::tuple_size_v<typename TypeParam::Moments> >= 9) {
            u[1][4] = 8e-6 + 2e-6 / 3;
            u[1][7] = 2e-6 / 3;
        }
        if constexpr (std::tuple_size_v<typename TypeParam::Moments> == 16) {
            u[1][9] = 8e-6;
        }
        auto const old = u;
        auto const gas0 = gas;
        double const mu = std::pow(1e-15 / c.aR, .25) * c.kB / ((gammaGas - 1) * c.amu * heat);
        exchange.solve(u, gas, 1, mu, gammaGas, 1, 1, true);
        EXPECT_EQ(u[0], old[0]);
        EXPECT_GT(u[1][0], std::abs(u[1][1]));
        EXPECT_LT(u[1][0], old[1][0] / 90);
        EXPECT_NEAR(gas[3] + u[1][0], gas0[3] + old[1][0], 1e-16);
        auto rate = u;
        exchange.stageRate(rate, gas, 1, mu, gammaGas, 0, 1, true);
        EXPECT_NEAR(u[1][0], old[1][0] + rate[1][0], 1e-18);
        EXPECT_NEAR(u[1][1], old[1][1] + rate[1][1], 1e-18);
    }
}

TYPED_TEST(Multigroup, FailureLeavesEveryBandAndMaterialUnchanged) {
    std::array<FrequencyGroup, 2> const bands{{{3 * this->temperature, 1, 0}, {infinity, 2, 0}}};
    TypeParam solver(bands);
    std::array u{this->isotropic(.001), this->isotropic(.002)};
    u.back()[1] = 0.004;
    Gas gas{0, 0, 0, heat};
    auto const old = u;
    auto const oldGas = gas;
    EXPECT_THROW(solver.solve(u, gas, rho, this->mu, gammaGas, .05, 1, true), std::domain_error);
    EXPECT_EQ(u, old);
    EXPECT_EQ(gas, oldGas);
}

TYPED_TEST(Multigroup, UnresolvedEquilibriumTransferCannotEraseColdGas) {
    double constexpr cold = 1e-18;
    auto const c = getCodeConstants();
    double const temperature =
        std::pow((1 + 4 * std::numeric_limits<double>::epsilon()) / c.aR, .25);
    double const mu = temperature * c.kB / ((gammaGas - 1) * c.amu * cold);
    std::array<FrequencyGroup, 1> const bands{{{infinity, 1, 0}}};
    TypeParam exchange(bands);
    std::array<typename TypeParam::Moments, 1> u{this->isotropic(1)};
    Gas gas{0, 0, 0, cold};
    exchange.solve(u, gas, 1, mu, gammaGas, 1, 1, true);
    EXPECT_DOUBLE_EQ(gas[3], cold);
    EXPECT_DOUBLE_EQ(u[0][0], 1);
}

TEST(ExchangeSweep, RejectInvalidFixedInputsEvenForZeroDuration) {
    using radiation::detail::M1Step;
    using radiation::detail::MomentStep;
    Opacities const vacuum{0, 0, 0};
    EXPECT_ANY_THROW((void) M1Step(infinity, 1, vacuum, gammaGas, 0, 1));
    EXPECT_ANY_THROW((void) M1Step(rho, infinity, vacuum, gammaGas, 0, 1));
    EXPECT_THROW((void) MomentStep(rho, 1, vacuum, infinity, 0, 1), std::invalid_argument);
    EXPECT_THROW((void) MomentStep(rho, 1, vacuum, gammaGas, 0, infinity), std::invalid_argument);
    EXPECT_THROW((void) radiation::MultigroupStep(rho, 1, gammaGas, infinity, 1),
        std::invalid_argument);
    Gas gas{0, 0, 0, heat};
    radiation::M2 u{};
    EXPECT_THROW(radiation::solveImplicitM2(u, gas, rho, infinity, vacuum, gammaGas, 0, nullptr, 1),
        std::invalid_argument);
    Gas rad{0, 0, 0, blackbody};
    EXPECT_ANY_THROW(solveImplicitRadiation(rad, gas, rho, 1, vacuum, gammaGas, 0, nullptr, infinity));
}

TYPED_TEST(Multigroup, SweepChecksEachCellAndMatchesScalarExchange) {
    std::array<FrequencyGroup, 1> const bands{{{infinity, 1, 0}}};
    TypeParam solver(bands);
    radiation::MultigroupStep const step(rho, this->mu, gammaGas, .5, 1);
    for (double energy : {.002, .001, .0002}) {
        std::array<typename TypeParam::Moments, 1> u{this->isotropic(energy)};
        Gas gas{0, 0, 0, heat};
        auto reference = u;
        auto material = gas;
        solver.solve(reference, material, rho, this->mu, gammaGas, .5, 1, true);
        solver.solve(u, gas, step, true);
        EXPECT_EQ(u, reference);
        EXPECT_EQ(gas, material);
        gas[3] = -heat;
        EXPECT_THROW(solver.solve(u, gas, step, true), std::domain_error);
        EXPECT_EQ(u, reference);
    }
}

TEST(MultigroupStage, RejectInvalidSharedInputsAndLocalSteps) {
    using radiation::MultigroupStage;
    using radiation::MultigroupStep;
    EXPECT_THROW(MultigroupStage(infinity, gammaGas, 1.), std::invalid_argument);
    EXPECT_THROW(MultigroupStage(1., infinity, 1.), std::invalid_argument);
    EXPECT_THROW(MultigroupStage(1., gammaGas, infinity), std::invalid_argument);
    MultigroupStage const stage(1., gammaGas, 1.);
    EXPECT_THROW(MultigroupStep(infinity, 0., stage), std::invalid_argument);
    EXPECT_THROW(MultigroupStep(rho, infinity, stage), std::invalid_argument);
    EXPECT_THROW(MultigroupStep(rho, -1., stage), std::invalid_argument);
    EXPECT_NO_THROW(MultigroupStep(rho, 0., stage));
}

TEST(FrequencyGroup, RejectInvalidPartitions) {
    for (auto const& groups : {std::array<FrequencyGroup, 2>{{{1, 1, 1}, {2, 1, 1}}},
             std::array<FrequencyGroup, 2>{{{0, 1, 1}, {infinity, 1, 1}}},
             std::array<FrequencyGroup, 2>{{{1, 1, 1}, {infinity, -1, 2}}},
             std::array<FrequencyGroup, 2>{{{1, 1, infinity}, {infinity, 1, 1}}}}) {
        EXPECT_THROW((void) MultigroupExchange<1>(groups), std::invalid_argument);
    }
}

}    // namespace
