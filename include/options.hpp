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
    std::string integrator = "rk";
    double finalTime;
    int order;
    int outputEvery;
    bool noOutput;
    bool listProblems;
    std::string configFile;             // Optional input file path.
    double dualEnergyPressureSwitch = 0.001;    // Pressure recovery threshold.
    double dualEnergyUpdateSwitch = 0.1;        // Entropy synchronization threshold.
    double fluidGamma;                  // Gas adiabatic index.
    double gridScale;                   // Domain length in code units.
    double totalMass;                   // Mass in code units.
    int gridLength;                     // Cells along each axis.
    size_t particleCount;               // Requested number of particles.
    std::string restart;                // HDF5 checkpoint to resume.
    int amrLevels = 0;
    bool amrSubcycle = false;
    double amrThreshold = 0.08;
    int regridInterval = 4;
    int checkpointInterval;             // Completed steps per checkpoint, or zero to disable.

    void serialize(auto& ar, unsigned) {
        ar & problem & mode & integrator & finalTime & order & outputEvery & noOutput & listProblems &
            configFile & dualEnergyPressureSwitch & dualEnergyUpdateSwitch & fluidGamma &
            gridScale & totalMass & gridLength & particleCount & restart & checkpointInterval &
            amrLevels & amrThreshold & regridInterval & amrSubcycle;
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
