// Runtime parameters and command-line parsing interface.
/*
 * options.hpp
 *
 *  Created on: Jan 13, 2025
 *      Author: dmarce1
 */

#ifndef INCLUDE_OPTIONS_HPP_
#define INCLUDE_OPTIONS_HPP_

#include <cstddef>
#include <string>

struct Options {
    std::string problem;
    std::string mode;
    double finalTime;
    int order;
    int multipoleDegree = 4;
    int outputEvery;
    bool noOutput;
    bool listProblems;
    std::string configFile;             // Optional input file path.
    double clight_rsla = 1;             // c / c_hat. Only radiation time derivatives are rescaled.
    double dualEnergyPressureSwitch = 0.001;    // Pressure recovery threshold.
    double dualEnergyUpdateSwitch = 0.1;        // Entropy synchronization threshold.
    double fluidGamma = 5.0 / 3.0;      // SRHD ideal-gas adiabatic index.
    double gridScale;                   // Domain length in code units.
    double totalMass;                   // Mass in code units.
    int gridLength;                     // Cells along each axis.
    size_t particleCount;               // Requested number of particles.
    std::string restart;                // HDF5 checkpoint to resume.
    int checkpointInterval;             // Completed steps per checkpoint, or zero to disable.

    void serialize(auto& ar, unsigned) {
        ar & problem & mode & finalTime & order & multipoleDegree & outputEvery & noOutput & listProblems &
            configFile & clight_rsla & dualEnergyPressureSwitch & dualEnergyUpdateSwitch & fluidGamma &
            gridScale & totalMass & gridLength & particleCount & restart & checkpointInterval;
    }
};

// Header-only users (including the convergence driver) use the same defaults
// as HPX localities before processOptions distributes the parsed settings.
inline Options globalOptions{};

inline Options const& getOptions() {
    return globalOptions;
}

bool processOptions(int, char*[]);

#endif /* INCLUDE_OPTIONS_HPP_ */
