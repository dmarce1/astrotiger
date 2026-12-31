// Physical constants and conversions between CGS and code units.
/*
 * constants.hpp
 *
 *  Created on: Jan 12, 2025
 *      Author: dmarce1
 */

#ifndef INCLUDE_CONSTANTS123_HPP_
#define INCLUDE_CONSTANTS123_HPP_

#include <ostream>

#include "physical_constants.hpp"
#include "util.hpp"

class Units;

struct Constants {
    static constexpr double kPi = PhysicalConstants::pi<double>();
    double c;        // Speed of light.
    double g;        // Gravitational constant.
    double amu;      // Atomic mass unit.
    double kB;       // Boltzmann constant.
    double h;        // Planck constant.
    double hbar;     // Reduced Planck constant.
    double sigma;    // Stefan–Boltzmann constant.
    double aR;       // Radiation constant.
    double msol;     // Solar mass.
    double rsol;     // Solar radius.
    double lsol;     // Solar luminosity.
    double au;       // Astronomical unit.
    double pc;       // Parsec.
    double ly;       // Light-year.
};

void setLengthScale(double);
Constants getCodeConstants();
Constants getCgsConstants();
Units const& getUnits();

class Units {
    double code2cm_;    // Centimeters per code length.
    double code2g_;     // Grams per code mass.
    double code2s_;     // Seconds per code time.
    double code2K_;     // Kelvin per code temperature.

public:
    Units(double = 1.0);
    double code2cm() const;
    double code2s() const;
    double code2g() const;
    double code2K() const;
    double code2dyne() const;
    double code2erg() const;
    double code2Hz() const;
    double cm2code() const;
    double s2code() const;
    double g2code() const;
    double k2code() const;
    double dyne2code() const;
    double erg2code() const;
    double hz2code() const;
    friend std::ostream& operator<<(std::ostream& os, Units const& u);
};

std::ostream& operator<<(std::ostream&, Constants const&);

#endif /* INCLUDE_CONSTANTS_HPP_ */
