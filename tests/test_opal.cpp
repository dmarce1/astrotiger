#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "opacities.hpp"
#include "radiation.hpp"

namespace {

double logOpacity(double const logT, double const logR, double const X = .7, double const Z = .02) {
    double const rhoCgs = std::pow(10., logR + 3 * (logT - 6));
    return std::log10(opalRosseland(rhoCgs, std::pow(10., logT), X, Z));
}

TEST(Opal, ReproducesGn93hzNodes) {
    // Table 73 (X=0.70, Z=0.02), including the iron bump and both grid ends.
    EXPECT_NEAR(logOpacity(3.75, -8), -.767, 2.e-14);
    EXPECT_NEAR(logOpacity(5.30, -3), 1.540, 2.e-14);
    EXPECT_NEAR(logOpacity(6, -3), .585, 2.e-14);
    EXPECT_NEAR(logOpacity(6, 1), 2.844, 2.e-14);
    EXPECT_NEAR(logOpacity(8.7, -1.5), -1.051, 2.e-14);
    EXPECT_NEAR(logOpacity(3.75, -4, 0., 0.), -6.025, 2.e-14);    // Table 1
    EXPECT_NEAR(logOpacity(6, -3, .92, .08), 1.077, 2.e-14);      // Table 126
}

TEST(Opal, InterpolatesLogOpacityOnTheNonuniformGrid) {
    // Table 73 crosses zero between log R = -4 and -3.5 on this row.
    EXPECT_NEAR(logOpacity(6, -3.75), (-.137 + .159) / 2, 2.e-14);
    EXPECT_NEAR(logOpacity(5.975, -3), (.623 + .585) / 2, 2.e-14);
    EXPECT_NEAR(logOpacity(6.05, -2.75), (.585 + 1.054 + .507 + .956) / 4, 2.e-14);
    EXPECT_NEAR(logOpacity(8.2, -3), (-.569 - .638) / 2, 2.e-14);
    // Tables 59, 60, 72 and 73 at log T = 6 and log R = -3.
    EXPECT_NEAR(logOpacity(6, -3, .6, .015), (.371 + .546 + .403 + .585) / 4, 2.e-14);
}

TEST(Opal, FollowsTheHydrogenRichBoundary) {
    // At Z=.05 the point X=.945 is 90% of the way from X=.90 to Y=0.
    // Project onto X=.954 at Z=.04 and X=.936 at Z=.06.
    EXPECT_NEAR(
        logOpacity(6, -3, .945, .05), .30 * .838 + .20 * .840 + .05 * .970 + .45 * .977, 2.e-14);
    EXPECT_NEAR(logOpacity(6, -3, .95, .05), (.840 + .977) / 2, 2.e-14);
    EXPECT_NEAR(logOpacity(6, -3, .905, .09), (1.073 + 1.077 + 2 * 1.155) / 4, 2.e-14);
    EXPECT_NEAR(logOpacity(6, -3, .90, .10), 1.155, 2.e-14);
    for (double const z : {.04 - 1.e-10, .04, .04 + 1.e-10}) {
        EXPECT_NEAR(logOpacity(6, -3, .95, z), .838, 1.e-8);
    }
}

TEST(Opal, RejectsHolesWithoutContaminatingValidNodes) {
    // 9.999 markers in pure helium and blank high-temperature row tails.
    EXPECT_THROW(logOpacity(3.75, -8, 0., 0.), std::out_of_range);
    EXPECT_THROW(logOpacity(3.75, -4.25, 0., 0.), std::out_of_range);
    EXPECT_THROW(logOpacity(3.75, -8, .05, 0.), std::out_of_range);
    EXPECT_NEAR(logOpacity(3.75, -8, .10, 0.), -1.445, 2.e-14);
    EXPECT_THROW(logOpacity(8.7, -1), std::out_of_range);
    EXPECT_THROW(logOpacity(7.15, 1), std::out_of_range);
    EXPECT_NEAR(logOpacity(7.1, 1), 1.336, 2.e-14);
}

TEST(Opal, RejectsInvalidAndUnsupportedStates) {
    double const nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(opalRosseland(0., 1.e6, .7, .02), std::invalid_argument);
    EXPECT_THROW(opalRosseland(.001, -1., .7, .02), std::invalid_argument);
    EXPECT_THROW(opalRosseland(.001, 1.e6, nan, .02), std::invalid_argument);
    EXPECT_THROW(opalRosseland(.001, 1.e6, .99, .02), std::invalid_argument);
    EXPECT_THROW(logOpacity(6, -3, .7, -.01), std::invalid_argument);
    EXPECT_THROW(logOpacity(6, -3, .7, .101), std::out_of_range);
    EXPECT_THROW(logOpacity(3.74, 0), std::out_of_range);
    EXPECT_THROW(logOpacity(8.71, -3), std::out_of_range);
    EXPECT_THROW(logOpacity(6, -8.01), std::out_of_range);
    EXPECT_THROW(logOpacity(6, 1.01), std::out_of_range);
    EXPECT_THROW(opalOpacities(0., 1., .62, 1.4, .7, .02), std::invalid_argument);
    EXPECT_THROW(opalOpacities(1., 1., .62, 1., .7, .02), std::invalid_argument);
    EXPECT_THROW(opalOpacities(1.e-300, 1.e300, .62, 1.4, .7, .02), std::out_of_range);
}

class OpalUnits : public testing::Test {
    double const original = getUnits().code2cm();

protected:
    void TearDown() override {
        setLengthScale(original);
    }

    static double density(double const rhoCgs) {
        auto const& u = getUnits();
        return rhoCgs * std::pow(u.code2cm(), 3) / u.code2g();
    }
};

TEST_F(OpalUnits, ReplacesOnlyTotalExtinctionInCodeUnits) {
    auto const c = getCgsConstants();
    for (double const length : {1., c.pc}) {
        setLengthScale(length);
        double const rho = density(.001);
        double const e = rho * c.kB * 1.e6 / (.4 * .62 * c.amu * c.c * c.c);
        auto const fit = opacities(rho, e, .62, 1.4, .7, .02);
        auto const eos = opalOpacities(rho, 1.e6, .7, .02);
        auto const gas = opalOpacities(rho, e, .62, 1.4, .7, .02);
        for (auto const& result : {eos, gas}) {
            EXPECT_NEAR(result.chi / (.001 * length), std::pow(10., .585), 1.e-13);
            EXPECT_NEAR(result.kappa / fit.kappa, 1., 1.e-13);
            EXPECT_NEAR(result.scattering / fit.scattering, 1., 1.e-13);
            EXPECT_FALSE(result.marshak);
        }
    }
}

TEST_F(OpalUnits, LimitsScatteringAndHandlesVacuum) {
    setLengthScale(1.);
    double const rhoCgs = std::pow(10., -10.75);
    auto const cold = opalOpacities(density(rhoCgs), std::pow(10., 3.75), 0., 0.);
    EXPECT_NEAR(std::log10(cold.chi / rhoCgs), -6.025, 1.e-13);
    EXPECT_EQ(cold.scattering, cold.chi);
    auto const vacuum = opalOpacities(0., 0., .62, 1.4, .7, .02);
    EXPECT_EQ(vacuum.chi, 0.);
    EXPECT_EQ(vacuum.scattering, 0.);
    EXPECT_EQ(vacuum.kappa, 0.);
}

TEST_F(OpalUnits, ImplicitExchangeConservesEnergyAndMomentum) {
    setLengthScale(1.);
    auto const c = getCodeConstants();
    double const rho = density(.001);
    double const e = rho * c.kB * 1.e6 / (.4 * .62 * c.amu);
    auto const opacity = opalOpacities(rho, e, .62, 1.4, .7, .02);
    std::array<double, 4> gas{0., 0., 0., e};
    std::array<double, 4> radiation{.1 * c.aR * 1.e24, 0., 0., .5 * c.aR * 1.e24};
    auto const old = radiation;
    solveImplicitRadiation(radiation, gas, rho, .62, opacity, 1.4, .1 / opacity.kappa, nullptr, 1.);
    EXPECT_GT(radiation[3], old[3]);
    EXPECT_LT(radiation[0], old[0]);
    EXPECT_NEAR(gas[3] + radiation[3], e + old[3], e * 1.e-13);
    EXPECT_NEAR(gas[0] + radiation[0], old[0], old[0] * 1.e-13);
}

}    // namespace
