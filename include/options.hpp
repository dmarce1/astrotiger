// Runtime parameters and command-line parsing interface.
/*
 * options.hpp
 *
 *  Created on: Jan 13, 2025
 *      Author: dmarce1
 */

#ifndef INCLUDE_OPTIONS_HPP_
#define INCLUDE_OPTIONS_HPP_

#include <string>

struct Options {
    std::string configFile;             // Optional input file path.
    std::string integrator;             // Hydro time integration method.
    double dualEnergyPressureSwitch;    // Pressure recovery threshold.
    double dualEnergyUpdateSwitch;      // Internal energy update threshold.
    double fluidGamma;                  // Gas adiabatic index.
    double gridScale;                   // Domain length in code units.
    double totalMass;                   // Mass in code units.
    int gridLength;                     // Cells along each axis.
    size_t particleCount;               // Requested number of particles.
};

Options const& getOptions();
bool processOptions(int, char*[]);

#endif /* INCLUDE_OPTIONS_HPP_ */
