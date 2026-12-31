// Compute physical constants at the configured length scale.
/******************************************************************************
 Copyright (C) 2024  Dominic C. Marcello
 *******************************************************************************/

#include <cmath>
#include <iomanip>
#include <limits>
#include <stdexcept>

#include "constants.hpp"

Units::Units(double code2cm) {
    if (!(code2cm > 0 && std::isfinite(code2cm)))
        throw std::invalid_argument("Length scale must be finite and positive");
    Constants const cgsConstants = getCgsConstants();
    code2cm_ = code2cm;
    code2s_ = code2cm_ / cgsConstants.c;
    // c^2/G is below 2^94. Leave room for it before checking the mass
    // unit, even when floating-point overflow traps are enabled.
    bool const large = code2cm_ > 0x1p900;
    double const length = large ? code2cm_ * 0x1p-128 : code2cm_;
    double const mass = length * sqr(cgsConstants.c) / cgsConstants.g;
    if (code2s_ == 0 || (large && mass > std::numeric_limits<double>::max() * 0x1p-128))
        throw std::overflow_error("Length scale gives unrepresentable base units");
    code2g_ = large ? mass * 0x1p128 : mass;
    code2K_ = 1.0;
}

double Units::code2cm() const {
    return code2cm_;
}

double Units::code2s() const {
    return code2s_;
}

double Units::code2g() const {
    return code2g_;
}

double Units::code2K() const {
    return code2K_;
}

double Units::code2dyne() const {
    // Both ratios are independent of the chosen length. Squaring the
    // dimensional time first can give zero or infinity.
    // A subnormal time unit has already lost significant bits.
    double const secondsPerCm = code2s_ < std::numeric_limits<double>::min() ?
        1.0 / getCgsConstants().c : code2s_ / code2cm_;
    return (code2g_ / code2cm_) / sqr(secondsPerCm);
}

double Units::code2erg() const {
    return code2dyne() * code2cm_;
}

double Units::code2Hz() const {
    return 1.0 / code2s_;
}

double Units::cm2code() const {
    return 1.0 / code2cm_;
}

double Units::s2code() const {
    return 1.0 / code2s_;
}

double Units::g2code() const {
    return 1.0 / code2g_;
}

double Units::k2code() const {
    return 1.0 / code2K();
}

double Units::dyne2code() const {
    return 1.0 / code2dyne();
}

double Units::erg2code() const {
    // The forward energy unit can overflow while its reciprocal still fits.
    return dyne2code() / code2cm_;
}

double Units::hz2code() const {
    return code2s_;
}

std::ostream& operator<<(std::ostream& os, Units const& u) {
    os << std::setprecision(10);
    os << "Units (code → CGS):\n";
    os << "  code2cm = " << u.code2cm_ << " cm\n";
    os << "  code2s  = " << u.code2s_ << " s\n";
    os << "  code2g  = " << u.code2g_ << " g\n";
    os << "  code2Hz   = " << 1.0 / u.code2s_ << " Hz\n";
    os << "  code2dyne = " << u.code2dyne() << " dyn\n";
    os << "  code2erg  = " << u.code2erg() << " erg\n";
    return os;
}

static Units currentUnits{};

void setLengthScale(double code2cm) {
    currentUnits = Units(code2cm);
}

Units const& getUnits() {
    return currentUnits;
}

Constants getCgsConstants() {
    return {
        .c = PhysicalConstants::speedOfLight<double>(),
        .g = PhysicalConstants::gravitationalConstant<double>(),
        .amu = PhysicalConstants::atomicMass<double>(),
        .kB = PhysicalConstants::boltzmann<double>(),
        .h = PhysicalConstants::planck<double>(),
        .hbar = PhysicalConstants::reducedPlanck<double>(),
        .sigma = PhysicalConstants::stefanBoltzmann<double>(),
        .aR = PhysicalConstants::radiationConstant<double>(),
        .msol = PhysicalConstants::solarMass<double>(),
        .rsol = PhysicalConstants::solarRadius<double>(),
        .lsol = PhysicalConstants::solarLuminosity<double>(),
        .au = PhysicalConstants::astronomicalUnit<double>(),
        .pc = PhysicalConstants::parsec<double>(),
        .ly = PhysicalConstants::lightYear<double>(),
    };
}

static Constants codeConstants(Units const& units) {
    auto const cgs = getCgsConstants();
    Constants constants;
    // Normalize the units before taking powers. Checkpoints compare the
    // resulting code constants exactly.
    double const speed = units.code2cm() / units.code2s();
    constants.c = cgs.c / speed;
    constants.g = cgs.g / ((units.code2cm() / units.code2g()) * sqr(speed));
    constants.amu = cgs.amu * units.g2code();
    constants.kB = cgs.kB * units.erg2code() / units.k2code();
    constants.h = cgs.h * units.erg2code() / units.hz2code();
    constants.hbar = constants.h / (2.0 * constants.kPi);
    // Forming kB^4 in code units underflows at parsec length scales.
    long double const length = units.code2cm();
    constants.aR = cgs.aR * length * length / units.code2dyne() * ipow(units.code2K(), 4);
    constants.sigma = constants.aR * constants.c / 4.0;
    constants.msol = cgs.msol * units.g2code();
    constants.rsol = cgs.rsol * units.cm2code();
    // Power is force times speed. Both units are independent of length.
    constants.lsol = cgs.lsol * units.dyne2code() / speed;
    constants.au = cgs.au * units.cm2code();
    constants.pc = cgs.pc * units.cm2code();
    constants.ly = cgs.ly * units.cm2code();
    return constants;
}

Constants getCodeConstants() {
    double const length = currentUnits.code2cm();
    // At one centimeter h and aR are both below 2^-200. Scaling either
    // by at most 2^1200 keeps it finite. Preserve ordinary rounding here.
    if (length >= 0x1p-600 && length <= 0x1p600)
        return codeConstants(currentUnits);

    // An overflowing h or aR need not imply an overflowing hbar or sigma.
    // Scale each constant independently from one centimeter. Speed, G
    // and luminosity are length independent.
    auto c = codeConstants(Units{});
    auto const narrow = [](long double value) {
        return value > std::numeric_limits<double>::max() ?
            std::numeric_limits<double>::infinity() : static_cast<double>(value);
    };
    long double const cm = length;
    long double const area = cm * cm;
    c.amu = narrow(c.amu / cm);
    c.kB = narrow(c.kB / cm);
    c.h = narrow(c.h / area);
    c.hbar = narrow(c.hbar / area);
    c.sigma = narrow(c.sigma * area);
    c.aR = narrow(c.aR * area);
    c.msol = narrow(c.msol / cm);
    c.rsol = narrow(c.rsol / cm);
    c.au = narrow(c.au / cm);
    c.pc = narrow(c.pc / cm);
    c.ly = narrow(c.ly / cm);
    return c;
}

std::ostream& operator<<(std::ostream& os, Constants const& constants) {
    os << std::setprecision(10);
    os << "  c     = " << constants.c << "\n";
    os << "  G     = " << constants.g << "\n";
    os << "  kB    = " << constants.kB << "\n";
    os << "  h     = " << constants.h << "\n";
    os << "  hbar  = " << constants.hbar << "\n";
    os << "  sigma = " << constants.sigma << "\n";
    os << "  aR    = " << constants.aR << "\n";
    os << "  Msol  = " << constants.msol << "\n";
    os << "  Rsol  = " << constants.rsol << "\n";
    os << "  Lsol  = " << constants.lsol << "\n";
    os << "  AU    = " << constants.au << "\n";
    os << "  pc    = " << constants.pc << "\n";
    os << "  ly    = " << constants.ly << "\n";
    return os;
}
