#include <cmath>
#include <iostream>
#include <type_traits>

#include "constants.hpp"
#include "mcfld/physical_constants.hpp"
#include "physical_constants.hpp"

namespace {
using P = PhysicalConstants;

constexpr bool near(long double actual, long double expected, long double tolerance) {
    return actual >= expected * (1 - tolerance) && actual <= expected * (1 + tolerance);
}

static_assert(std::is_same_v<decltype(P::speedOfLight()), long double>);
static_assert(std::is_same_v<decltype(P::speedOfLight<double>()), double>);
static_assert(std::is_same_v<decltype(P::speedOfLight<float>()), float>);
// Independent reference assertions against the CODATA 2022 table and IAU resolutions.
static_assert(P::speedOfLight() == 29979245800.L);
static_assert(P::gravitationalConstant() == 6.67430e-8L);
static_assert(P::astronomicalUnit() == 14959787070000.L);
static_assert(P::solarMassParameter() == 1.3271244e26L);
// AME2026 (Chin. Phys. C 50, 120003), Table A.
static_assert(P::hydrogenRelativeMass() == 1.007825031907L);
static_assert(P::deuteriumRelativeMass() == 2.014101777844L);
static_assert(P::helium4RelativeMass() == 4.002603254655L);
static_assert(P::neutronRelativeMass() == 1.008664915901L);
static_assert(near(P::protonMass(), 1.67262192595e-24L, 1.e-9L));
static_assert(near(P::deuteronMass(), 3.3435837768e-24L, 1.e-9L));
static_assert(near(P::neutronMass(), 1.67492750056e-24L, 1.e-9L));
static_assert(near(P::reducedPlanck(), 1.054571817e-27L, 1.e-9L));
static_assert(near(P::stefanBoltzmann(), 5.670374419e-5L, 1.e-9L));
static_assert(near(P::thomsonCrossSection(), 6.6524587051e-25L, 1.e-9L));
static_assert(near(P::bohrRadius(), 5.29177210544e-9L, 1.e-9L));
static_assert(near(P::criticalMagneticField(), 4.4140052e13L, 1.e-7L));
static_assert(near(P::parsec(), 3.0856775814913673e18L, 1.e-15L));
static_assert(near(P::heliumIonization() / P::electronVolt(), 24.587389011L, 1.e-15L));
static_assert(near(P::heliumPlusIonization() / P::electronVolt(), 54.4177655282L, 1.e-15L));
static_assert(P::radiationConstant<float>() == static_cast<float>(P::radiationConstant()));
static_assert(P::elementaryCharge<double>() == static_cast<double>(P::elementaryCharge()));
static_assert(mcfld::physical_constants::radiation.value() == P::radiationConstant<double>());
static_assert(mcfld::physical_constants::stefanBoltzmann.value() == P::stefanBoltzmann<double>());

bool unitsAreConsistent(double length) {
    setLengthScale(length);
    auto const &u = getUnits();
    auto const c = getCodeConstants();
    constexpr long double tol = 8.e-15L;
    return near(c.c, 1., tol) && near(c.g, 1., tol) &&
        near(c.amu * u.code2g(), P::atomicMass(), tol) &&
        near(c.kB * u.code2erg() / u.code2K(), P::boltzmann(), tol) &&
        near(c.h * u.code2erg() * u.code2s(), P::planck(), tol) &&
        near(c.hbar * u.code2erg() * u.code2s(), P::reducedPlanck(), tol) &&
        near(c.aR * u.code2dyne() / (length * length), P::radiationConstant(), tol) &&
        near(c.sigma * u.code2dyne() / (length * length) * P::speedOfLight(), P::stefanBoltzmann(), tol) &&
        near(c.msol * u.code2g(), P::solarMass(), tol) &&
        near(c.pc * length, P::parsec(), tol) &&
        near(c.ly * length, P::lightYear(), tol);
}
}

int main() {
    if (unitsAreConsistent(1.) && unitsAreConsistent(P::megaparsec<double>()))
        return 0;
    std::cerr << "CGS/geometric unit round trip failed\n";
    return 1;
}
