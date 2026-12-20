// Read simulation options and distribute them to HPX localities.
/*
 * options.cpp
 *
 *  Created on: Jan 13, 2025
 *      Author: dmarce1
 */

#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

#include <hpx/hpx.hpp>

#include "options.hpp"

static void setOptions(Options const& opts);

HPX_PLAIN_ACTION(setOptions);

bool processOptions(int argc, char* argv[]) {
    namespace po = hpx::program_options;
    Options opts{};
    po::options_description commandOptions("options");
    commandOptions.add_options()    //
        ("problem", po::value<std::string>(&opts.problem)->default_value("sod"),
            "initial data and evolution (see --list-problems)")
        ("list-problems", po::bool_switch(&opts.listProblems), "list the available problems and exit")
        ("mode", po::value<std::string>(&opts.mode), "MMS mode (hydro, radiation, coupled)")
        ("integrator", po::value<std::string>(&opts.integrator), "hydro time integrator (rk or ader)")
        ("final-time", po::value<double>(&opts.finalTime), "positive end time (problem default if omitted)")
        ("order", po::value<int>(&opts.order), "DG order (MMS supports 1-4)")
        ("no-output", po::bool_switch(&opts.noOutput), "skip solution files")
        ("output-every", po::value<int>(&opts.outputEvery), "hydro steps between snapshots (0 for endpoints only)")
        ("configFile", po::value<std::string>(&(opts.configFile))->default_value(""),
            "configuration file")    //
        ("dualEnergyPressureSwitch",
            po::value<double>(&opts.dualEnergyPressureSwitch)
                ->default_value(opts.dualEnergyPressureSwitch),
            "recover pressure from tau at or below this thermal energy fraction")    //
        ("dualEnergyUpdateSwitch",
            po::value<double>(&opts.dualEnergyUpdateSwitch)
                ->default_value(opts.dualEnergyUpdateSwitch),
            "refresh tau above this fraction of the neighborhood maximum energy")    //
        ("fluidGamma", po::value<double>(&(opts.fluidGamma))->default_value(5.0 / 3.0),
            "fluid gamma (default 5.0 / 3.0)")    //
        ("gridScale", po::value<double>(&(opts.gridScale))->default_value(1.0),
            "scale of simulation domain (default 1.0)")    //
        ("totalMass", po::value<double>(&(opts.totalMass))->default_value(1.0e-3),
            "total mass in domain (default 0.001)")    //
        ("gridLength", po::value<int>(&opts.gridLength),
            "cells per axis (problem default if omitted)")    //
        ("particleCount", po::value<size_t>(&(opts.particleCount))->default_value(10000),
            "number of particles (default 2000)")    //
        ("amr-levels", po::value<int>(&opts.amrLevels),
            "maximum number of 2:1 refinements for periodic hydro (0 disables AMR)")
        ("amr-subcycle", po::bool_switch(&opts.amrSubcycle),
            "take two fine steps per coarse step (AMR hydro only)")
        ("amr-threshold", po::value<double>(&opts.amrThreshold),
            "relative density or total energy jump for refinement (default 0.08)")
        ("regrid-interval", po::value<int>(&opts.regridInterval),
            "completed synchronized cycles between regrids (default 4, 0 keeps the initial mesh)")
        ("restart", po::value<std::string>(&opts.restart), "resume hydro from an HDF5 checkpoint")
        ("checkpoint-interval", po::value<int>(&opts.checkpointInterval)->default_value(100),
            "checkpoint hydro every N steps and at completion (0 disables checkpoints)")
        ("help", "produce help message");
    po::variables_map variableMap;
    po::store(po::parse_command_line(argc, argv, commandOptions), variableMap);
    po::notify(variableMap);
    if (variableMap.count("help")) {
        std::cout << commandOptions << "\n";
        return false;
    }
    if (!opts.configFile.empty()) {
        std::ifstream configFile{opts.configFile};
        if (!configFile) {
            throw std::invalid_argument("Cannot open configuration file " + opts.configFile);
        }
        po::store(po::parse_config_file(configFile, commandOptions), variableMap);
        po::notify(variableMap);
    }
    if (!(opts.dualEnergyPressureSwitch >= 0 && opts.dualEnergyUpdateSwitch >= 0 &&
            std::isfinite(opts.dualEnergyPressureSwitch) &&
            std::isfinite(opts.dualEnergyUpdateSwitch))) {
        throw std::invalid_argument("Dual energy switches must be finite and nonnegative");
    }
    if (opts.integrator != "rk" && opts.integrator != "ader") {
        throw std::invalid_argument("Expected --integrator=rk or --integrator=ader");
    }
    if (opts.amrLevels < 0 || opts.regridInterval < 0 ||
        !(opts.amrThreshold > 0 && std::isfinite(opts.amrThreshold))) {
        throw std::invalid_argument("Expected nonnegative AMR levels and interval, positive threshold");
    }
    if (opts.amrSubcycle && !opts.amrLevels) {
        throw std::invalid_argument("--amr-subcycle requires --amr-levels > 0");
    }
    if (opts.checkpointInterval < 0) {
        throw std::invalid_argument("--checkpoint-interval must be nonnegative");
    }
    if ((variableMap.count("final-time") && !(opts.finalTime > 0)) ||
        (variableMap.count("gridLength") && opts.gridLength <= 0) ||
        (variableMap.count("order") && opts.order <= 0) || opts.outputEvery < 0) {
        throw std::invalid_argument("Expected positive time, width and order and nonnegative output interval");
    }
    if (!variableMap.count("output-every") && opts.problem == "sod") {
        opts.outputEvery = 1;
    }
    setOptions(opts);
    return true;
}

void setOptions(Options const& opts) {
    if (hpx::get_locality_id() == 0) {
        std::vector<hpx::future<void>> futs;
        auto const localities = hpx::find_all_localities();
        int const cnt = localities.size();
        for (int i = 1; i < cnt; i++) {
            futs.push_back(hpx::async<setOptions_action>(localities[i], opts));
        }
        hpx::wait_all(futs.begin(), futs.end());
    }
    globalOptions = opts;
}
