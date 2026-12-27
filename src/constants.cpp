// Compute physical constants at the configured length scale.
/******************************************************************************
 Copyright (C) 2024  Dominic C. Marcello
 *******************************************************************************/

#include <cmath>
#include <iomanip>
#include <stdexcept>

#include "constants.hpp"

Units::Units(double code2cm) {
    if (!(code2cm > 0 && std::isfinite(code2cm)))
        throw std::invalid_argument("Length scale must be finite and positive");
    Constants const cgsConstants = getCgsConstants();
    code2cm_ = code2cm;
    code2g_ = code2cm_ * sqr(cgsConstants.c) / cgsConstants.g;
    code2s_ = code2cm_ / cgsConstants.c;
    if (!(code2s_ > 0 && std::isfinite(code2g_)))
        throw std::overflow_error("Length scale gives unrepresentable base units");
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
    return (code2g_ / code2cm_) / sqr(code2s_ / code2cm_);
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

static Units units{};

void setLengthScale(double code2cm) {
    units = Units(code2cm);
}

Units const& getUnits() {
    return units;
}

Constants getCgsConstants() {
    Constants constants;
    constants.c = 2.99792458e10;
    constants.g = 6.67259e-8;
    constants.amu = 1.6605402e-24;
    constants.kB = 1.380658e-16;
    constants.h = 6.6260755e-27;
    constants.hbar = constants.h / (2.0 * constants.kPi);
    constants.sigma = (sqr(constants.kPi) * ipow(constants.kB, 4)) /
        (60.0 * ipow(constants.hbar, 3) * sqr(constants.c));
    constants.aR = 4.0 * constants.sigma / constants.c;
    constants.msol = 1.99e33;
    constants.rsol = 6.96e10;
    constants.lsol = 3.9e33;
    constants.au = 1.496e13;
    constants.pc = constants.au * (360.0 * 60.0 * 60.0) / (2.0 * constants.kPi);
    constants.ly = constants.c * (365.25 * 24.0 * 60.0 * 60.0);
    return constants;
}

Constants getCodeConstants() {
    auto const cgs = getCgsConstants();
    Constants constants;
    // Normalize the units before taking powers. Keep the original rounding
    // at one centimeter: checkpoints compare the gravity constant exactly.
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
    constants.pc = constants.au * (360.0 * 60.0 * 60.0) / (2.0 * constants.kPi);
    constants.ly = constants.c * (365.25 * 24.0 * 60.0 * 60.0 * units.s2code());
    return constants;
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
