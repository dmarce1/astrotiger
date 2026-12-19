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
    std::string configFile;                     // Optional input file path.
    double dualEnergyPressureSwitch = 0.001;    // Pressure recovery threshold.
    double dualEnergyUpdateSwitch = 0.1;        // Entropy synchronization threshold.
    double fluidGamma;                          // Gas adiabatic index.
    double gridScale;                           // Domain length in code units.
    double totalMass;                           // Mass in code units.
    int gridLength;                             // Cells along each axis.
    size_t particleCount;                       // Requested number of particles.
};

// Header-only users (including the convergence driver) use the same defaults
// as HPX localities before processOptions distributes the parsed settings.
inline Options globalOptions{};

inline Options const& getOptions() {
    return globalOptions;
}

bool processOptions(int, char*[]);

#endif /* INCLUDE_OPTIONS_HPP_ */
