#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "physical_constants.hpp"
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

// Independent references from the LANL TOPS ATOMIC gray output. The stored
// log10 values are rounded to 1e-8, or at most 1.16e-8 relative in kappa.
constexpr double kKelvinPerKev = static_cast<double>(1.e3L * PhysicalConstants::kelvinPerEv());
constexpr double kTolerance = 1.16e-8;

TEST(Tops, ReproducesPlanckAbsorptionOnTheNativeGrid) {
    EXPECT_NEAR(topsPlanck(1.e-12, 5802.25906078, .7, .02) / 212.39, 1., kTolerance);
    EXPECT_NEAR(topsPlanck(1.e-3, .1 * kKelvinPerKev, .7, .02) / 14.469, 1., kTolerance);
    EXPECT_NEAR(topsPlanck(1.e-3, .1 * kKelvinPerKev, .92, .08) / 54.707, 1., kTolerance);
    EXPECT_NEAR(topsPlanck(1.e-3, 60 * kKelvinPerKev, .7, .02) / 2.7838e-10, 1., kTolerance);
}

TEST(Tops, InterpolatesLogAbsorptionAndComposition) {
    // Table 73 midway in both log density and log temperature.
    double const rho = std::sqrt(1.e-3 * 3.1623e-3);
    double const T = std::sqrt(.09 * .1) * kKelvinPerKev;
    double const mean = std::pow(19.646 * 40.073 * 14.469 * 30.033, .25);
    EXPECT_NEAR(topsPlanck(rho, T, .7, .02) / mean, 1., kTolerance);

    // Tables 59, 60, 72, 73 and the hydrogen-rich edge of tables 124, 125.
    double const mid = std::pow(7.9057 * 13.608 * 8.3500 * 14.469, .25);
    EXPECT_NEAR(topsPlanck(.001, .1 * kKelvinPerKev, .6, .015) / mid, 1., kTolerance);
    double const edge = std::sqrt(28.802 * 41.848);
    EXPECT_NEAR(topsPlanck(.001, .1 * kKelvinPerKev, .95, .05) / edge, 1., kTolerance);
}

TEST(Tops, RequiresOnlyContributingRowsAtBandBoundaries) {
    // The lower density limit jumps from 1e-12 to 1e-10 across these rows.
    double const T = std::sqrt(.015 * .02) * kKelvinPerKev;
    EXPECT_NEAR(topsPlanck(1.e-5, T, .7, .02) / std::sqrt(305.00 * 123.89), 1., kTolerance);
    EXPECT_NEAR(topsPlanck(1.e-12, .015 * kKelvinPerKev, .7, .02) / 19.840, 1., kTolerance);
    EXPECT_THROW(topsPlanck(1.e-12, T, .7, .02), std::out_of_range);
    EXPECT_THROW(topsPlanck(10., T, .7, .02), std::out_of_range);
}

TEST(Tops, RejectsSubstitutionsAndUnsupportedStates) {
    double const T = .0005 * kKelvinPerKev;
    EXPECT_THROW(topsPlanck(1.e-8, T, 0., 0.), std::out_of_range);
    EXPECT_THROW(topsPlanck(2.e-8, T, 0., 0.), std::out_of_range);
    EXPECT_THROW(topsPlanck(1.e-8, T, .05, 0.), std::out_of_range);
    EXPECT_NEAR(topsPlanck(3.1623e-8, T, 0., 0.) / 1.2856e-6, 1., kTolerance);
    EXPECT_THROW(topsPlanck(1.e-3, 61 * kKelvinPerKev, .7, .02), std::out_of_range);
    EXPECT_THROW(topsPlanck(1.e-13, T, .7, .02), std::out_of_range);
    EXPECT_THROW(topsPlanck(1.e-3, T, 1., .02), std::invalid_argument);
    EXPECT_THROW(topsPlanck(0., T, .7, .02), std::invalid_argument);
}

TEST(Tops, DistinguishesPrintedHalfDecadeFromNominalDensity) {
    // A missing lower neighbor contributes at sqrt(10), but not at the
    // printed node or within its snapping tolerance.
    double const T = .0005 * kKelvinPerKev;
    for (auto lookup : {topsPlanck, topsScattering}) {
        EXPECT_THROW(lookup(std::sqrt(10.) * 1.e-8, T, 0., 0.), std::out_of_range);
        EXPECT_THROW(lookup(3.1623e-8 * (1. - 1.e-11), T, 0., 0.), std::out_of_range);
        EXPECT_EQ(lookup(3.1623e-8 * (1. - 1.e-12), T, 0., 0.), lookup(3.1623e-8, T, 0., 0.));
        double const hot = 60 * kKelvinPerKev;
        EXPECT_EQ(lookup(1.e7 * (1. + 1.e-12), hot, .7, .02), lookup(1.e7, hot, .7, .02));
        EXPECT_THROW(lookup(1.e7 * (1. + 1.e-11), hot, .7, .02), std::out_of_range);
    }
}

TEST(Tops, ScatteringTracksIonizationRecoilAndDegeneracy) {
    // Mixture 73. Reference values checked by direct quadrature in momentum
    // and a bracketed root solve for the chemical potential. The No. Free
    // count rises from 0.00026011 in the cool case to 1.1028 in the hot gas.
    auto const check = [](double const kev, double const rho, double const expected) {
        EXPECT_NEAR(topsScattering(rho, kev * kKelvinPerKev, .7, .02) / expected, 1., 2.e-8);
    };
    check(.0005, 1.e-7, 7.97757222e-5);
    check(.1, .001, .336691203);
    check(.1, 100., .0968174511);
    check(10., 10., .265576561);
    check(40., 10., .175045541);
    check(10., 1.e5, .0746252181);    // eta = 4.56, inside the fit
    check(10., 1.e7, .00703615572);   // eta = 65.62, strong degeneracy
    check(60., 1.e7, .0151463933);
}

TEST(Tops, UsesThePlanckGridForElectronScattering) {
    double const T = .0005 * kKelvinPerKev;
    EXPECT_THROW(topsScattering(1.e-8, T, 0., 0.), std::out_of_range);
    EXPECT_THROW(topsScattering(2.e-8, T, 0., 0.), std::out_of_range);
    EXPECT_THROW(topsScattering(1.e-8, T, .05, 0.), std::out_of_range);
    EXPECT_GT(topsScattering(3.1623e-8, T, 0., 0.), 0.);
    EXPECT_THROW(topsScattering(.001, T, .99, .02), std::invalid_argument);
    double const between = std::sqrt(.015 * .02) * kKelvinPerKev;
    EXPECT_THROW(topsScattering(1.e-12, between, .7, .02), std::out_of_range);
    EXPECT_GT(topsScattering(1.e-12, .015 * kKelvinPerKev, .7, .02), 0.);
    double const a = topsScattering(.001, between, .7, .01);
    double const b = topsScattering(.001, between, .7, .02);
    EXPECT_NEAR(topsScattering(.001, between, .7, .015), std::sqrt(a * b), 1.e-14);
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

TEST_F(OpalUnits, ConvertsBothMassMeansToCodeUnits) {
    auto const c = getCgsConstants();
    // Table 73 at 1e-3 g/cm³ brackets one million K at 0.08 and 0.09 keV.
    double const f = std::log(1.e6 / (.08 * kKelvinPerKev)) / std::log(.09 / .08);
    double const planck = 27.063 * std::pow(19.646 / 27.063, f);
    for (double const length : {1., c.pc}) {
        setLengthScale(length);
        double const rho = density(.001);
        double const e = rho * c.kB * 1.e6 / (.4 * .62 * c.amu * c.c * c.c);
        double const scattering = .336589776597 * std::pow(.336640811548 / .336589776597, f);
        auto const eos = opalOpacities(rho, 1.e6, .7, .02);
        auto const gas = opalOpacities(rho, e, .62, 1.4, .7, .02);
        for (auto const& result : {eos, gas}) {
            EXPECT_NEAR(result.chi / (.001 * length), std::pow(10., .585), 1.e-13);
            EXPECT_NEAR(result.kappa / (.001 * length * planck), 1., kTolerance);
            EXPECT_GT(result.kappa, result.chi);
            EXPECT_NEAR(result.scattering / (.001 * length * scattering), 1., kTolerance);
            EXPECT_FALSE(result.marshak);
        }
    }
}

TEST_F(OpalUnits, RequiresBothTablesWithoutAnalyticFallback) {
    setLengthScale(1.);
    // Valid OPAL cell below the TOPS floor. TOPS also extends above OPAL.
    EXPECT_THROW(opalOpacities(density(1.e-10), std::pow(10., 3.75), .7, .02), std::out_of_range);
    EXPECT_THROW(opalOpacities(density(.001), 60 * kKelvinPerKev, .7, .02), std::out_of_range);
    EXPECT_THROW(opalOpacities(density(1.e-8), .0005 * kKelvinPerKev, 0., 0.), std::out_of_range);
}

TEST_F(OpalUnits, LimitsScatteringAndHandlesVacuum) {
    setLengthScale(1.);
    auto const cold = opalOpacities(density(1.e-7), .0005 * kKelvinPerKev, 0., 0.);
    EXPECT_NEAR(cold.kappa / (1.e-7 * 1.4335e-6), 1., kTolerance);
    EXPECT_GT(cold.chi, 0.);
    EXPECT_GT(cold.scattering, 0.);
    EXPECT_LT(cold.scattering, cold.chi);
    // At 40 keV the independent electron estimate exceeds the OPAL total.
    auto const hot = opalOpacities(density(10.), 40 * kKelvinPerKev, .7, .02);
    EXPECT_GT(10. * topsScattering(10., 40 * kKelvinPerKev, .7, .02), hot.chi);
    EXPECT_EQ(hot.scattering, hot.chi);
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
