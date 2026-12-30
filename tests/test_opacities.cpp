#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "opacities.hpp"

namespace {

class OpacityUnits : public testing::TestWithParam<double> {
    double const originalLength = getUnits().code2cm();

protected:
    void SetUp() override {
        setLengthScale(GetParam());
    }

    void TearDown() override {
        setLengthScale(originalLength);
    }

    double volume() const {
        return std::pow(GetParam(), 3);
    }

    double density(double const rhoCgs) const {
        return rhoCgs * volume() / getUnits().code2g();
    }
};

void checkOpacities(Opacities const& result, double const kappa, double const chi,
    double const scattering, bool const marshak = false) {
    EXPECT_NEAR(result.kappa, kappa, 1e-13 * kappa);
    EXPECT_NEAR(result.chi, chi, 1e-13 * chi);
    EXPECT_NEAR(result.scattering, scattering, 1e-13 * scattering);
    EXPECT_EQ(result.marshak, marshak);
}

TEST_P(OpacityUnits, InvalidLengthDoesNotChangeTheCurrentUnits) {
    for (double length : {0., -1., std::numeric_limits<double>::infinity(),
             std::numeric_limits<double>::quiet_NaN()}) {
        EXPECT_THROW(setLengthScale(length), std::invalid_argument);
        EXPECT_EQ(getUnits().code2cm(), GetParam());
    }
}

TEST_P(OpacityUnits, NormalizedConstantsSurviveExtremeLengthScales) {
    setLengthScale(1.);
    auto const reference = getCodeConstants();
    auto const &base = getUnits();
    EXPECT_EQ(reference.g, getCgsConstants().g / (base.g2code() * sqr(base.s2code())));
    double const force = getUnits().code2dyne();
    for (double length : {0x1p-360, 0x1p360, 0x1p540}) {
        setLengthScale(length);
        auto const c = getCodeConstants();
        EXPECT_DOUBLE_EQ(c.c, 1.);
        EXPECT_DOUBLE_EQ(c.g, 1.);
        EXPECT_DOUBLE_EQ(getUnits().code2dyne(), force);
        EXPECT_DOUBLE_EQ(c.aR / length / length, reference.aR);
        EXPECT_DOUBLE_EQ(shockOpacities(length).chi,
            (3.115e-10 / 7.78e-10) * getUnits().code2g() / length);
    }
}

TEST_P(OpacityUnits, InverseUnitsAndPowerDoNotRequireTheForwardConversionToFit) {
    Units const small(1.e-300);
    EXPECT_EQ(small.hz2code(), small.code2s());
    auto const solarPower = getCodeConstants().lsol;
    setLengthScale(0x1p900);
    auto const& units = getUnits();
    EXPECT_DOUBLE_EQ(units.erg2code(), units.dyne2code() / units.code2cm());
    EXPECT_NEAR(getCodeConstants().lsol / solarPower, 1., 2.e-15);
}

TEST_P(OpacityUnits, OversizedMassUnitThrowsBeforeFloatingPointOverflow) {
    std::feclearexcept(FE_OVERFLOW);
    EXPECT_THROW(setLengthScale(std::numeric_limits<double>::max()), std::overflow_error);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW), 0);
    EXPECT_EQ(getUnits().code2cm(), GetParam());
}

TEST_P(OpacityUnits, DerivedUnitsSurviveOverflowOfRelatedConstants) {
    auto const cgs = getCgsConstants();
    double const force = getUnits().code2dyne();
    std::feclearexcept(FE_OVERFLOW);
    setLengthScale(8.e185);
    auto const large = getCodeConstants();
    EXPECT_TRUE(std::isinf(large.aR));
    EXPECT_NEAR(large.sigma / 8.e185 / 8.e185 * force * cgs.c / cgs.sigma, 1., 2.e-15);
    setLengthScale(2.e-187);
    auto const small = getCodeConstants();
    EXPECT_TRUE(std::isinf(small.h));
    EXPECT_NEAR(small.hbar * 2.e-187 * 2.e-187 * force / cgs.c / cgs.hbar, 1., 2.e-15);
    setLengthScale(3.e-290);
    EXPECT_NEAR(getCodeConstants().pc * 3.e-290 / cgs.pc, 1., 2.e-15);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW), 0);
}

TEST_P(OpacityUnits, SubnormalTimePreservesLengthIndependentUnits) {
    double const force = getUnits().code2dyne();
    double const power = getCodeConstants().lsol;
    setLengthScale(1.e-313);
    EXPECT_EQ(std::fpclassify(getUnits().code2s()), FP_SUBNORMAL);
    auto const c = getCodeConstants();
    EXPECT_DOUBLE_EQ(c.c, 1.);
    EXPECT_DOUBLE_EQ(c.g, 1.);
    EXPECT_DOUBLE_EQ(getUnits().code2dyne(), force);
    EXPECT_NEAR(c.lsol / power, 1., 2.e-15);
}

TEST_P(OpacityUnits, FiniteExtinctionCanHaveAnOversizedMassColumn) {
    setLengthScale(1.);
    double const rho = 2.e280;
    double const shock = (3.115e-10 / 7.78e-10) * getUnits().code2g() * rho;
    double const sphere = (1.19e-11 / 3.e-11) * getUnits().code2g() * rho;
    checkOpacities(shockOpacities(rho), shock, shock, 0.);
    checkOpacities(sphereOpacities(rho), 0., sphere, sphere);
}

TEST_P(OpacityUnits, HotScatteringUsesTheReducedTemperature) {
    setLengthScale(1.);
    auto const cgs = getCgsConstants();
    // T = 4.5e8 * 1.e302 exceeds double range, but e and T/4.5e8 both fit.
    double const e = (cgs.kB / cgs.amu / sqr(cgs.c) * 4.5e8) * 1.e302;
    double const scattering = .2 * getUnits().code2g() / std::pow(1.e302, .86);
    checkOpacities(opacities(1., e, 1., 2., 0., 0.), 0., scattering, scattering);
}

TEST_P(OpacityUnits, HighTemperatureScatteringRemainsFinite) {
    auto const cgs = getCgsConstants();
    double const rho = density(1.);
    double const temperature = 1.e160;
    double const e = rho * (cgs.kB / cgs.amu / (cgs.c * cgs.c)) * temperature;
    double const scattering = .2 * GetParam() / std::pow(temperature / 4.5e8, .86);
    checkOpacities(opacities(rho, e, 1., 2., 0., 0.), 0., scattering, scattering);
}

TEST_P(OpacityUnits, RadiationConstantGivesCgsBlackbodyEnergyDensity) {
    double const temperature = 1e6;
    double const energy = getCodeConstants().aR * std::pow(temperature / getUnits().code2K(), 4);
    double const expected = getCgsConstants().aR * std::pow(temperature, 4);
    EXPECT_NEAR(energy * getUnits().code2erg() / volume(), expected, 1e-13 * expected);
}

TEST_P(OpacityUnits, VacuumHasZeroOpacity) {
    checkOpacities(opacities(0, 0, 0.62, 5.0 / 3, 0.70, 0.02), 0, 0, 0);
}

TEST_P(OpacityUnits, StellarMeansMatchCgsFits) {
    auto const cgs = getCgsConstants();
    double const rho = 0.01;
    double const T = 1e6;
    double const mu = 0.62;
    double const gamma = 5.0 / 3.0;
    double const X = 0.70;
    double const Z = 0.02;
    double const e = rho * cgs.kB * T / ((gamma - 1) * mu * cgs.amu);
    auto const result = opacities(density(rho), e * volume() / getUnits().code2erg(), mu, gamma, X, Z);

    // Reference mass opacities in cm²/g at the specified CGS temperature and density.
    double const ffBf = 4e25 * (1 + X) * rho * std::pow(T, -3.5);
    double const scattering = 0.2 * (1 + X) /
        ((1 + 2.7e11 * rho / (T * T)) * (1 + std::pow(T / 4.5e8, 0.86)));
    double const column = rho * GetParam();
    checkOpacities(result, column * 30.262 * (Z + 0.0001) * ffBf,
        column * ((Z + 0.001) * ffBf + scattering), column * scattering);
}

TEST_P(OpacityUnits, ShockAndSphereExtinctionScaleWithDensityAndLength) {
    for (double const factor : {1.0, 0.25}) {
        double const shock = factor * 3.115e-10 * GetParam();
        checkOpacities(shockOpacities(density(factor * 7.78e-10)), shock, shock, 0);

        double const rho = density(factor * 3e-11);
        double const chi = factor * 1.19e-11 * GetParam();
        checkOpacities(sphereOpacities(rho), 0, chi, chi);
        checkOpacities(sphereOpacities(rho, kHeatingAbsorption), 1e-5 * chi, chi, (1 - 1e-5) * chi);
        checkOpacities(sphereOpacities(rho, kCoolingAbsorption), 1e-7 * chi, chi, (1 - 1e-7) * chi);
    }
}

TEST_P(OpacityUnits, MarshakAndGaussianUseFixedCodeOpacities) {
    checkOpacities(kMarshakOpacities, 100, 100, 0, true);
    checkOpacities(kGaussianOpacities, 0, 5, 5);
}

INSTANTIATE_TEST_SUITE_P(LengthScales, OpacityUnits, testing::Values(1.0, getCgsConstants().pc));

}    // namespace
