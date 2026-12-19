// Read simulation options and distribute them to HPX localities.
/*
 * options.cpp
 *
 *  Created on: Jan 13, 2025
 *      Author: dmarce1
 */

#include <fstream>
#include <stdexcept>

#include <hpx/hpx.hpp>

#include "options.hpp"

#define SHOW(opt) show(#opt, opts.opt)

// static void show(const char*, bool);
static void show(char const*, int);
static void show(char const*, size_t);
static void show(char const*, double);
static void show(char const*, std::string);
static void setOptions(Options const& opts);
Options const& getOptions();

static Options globalOptions;

HPX_PLAIN_ACTION(setOptions);

Options const& getOptions() {
    return globalOptions;
}

bool processOptions(int argc, char* argv[]) {
    namespace po = hpx::program_options;
    Options opts{};
    bool success;
    po::options_description commandOptions("options");
    commandOptions.add_options()    //
        ("configFile", po::value<std::string>(&(opts.configFile))->default_value(""),
            "configuration file")    //
        ("dualEnergyPressureSwitch",
            po::value<double>(&(opts.dualEnergyPressureSwitch))->default_value(0.001),
            "dual energy pressure switch (default 0.001)")    //
        ("dualEnergyUpdateSwitch",
            po::value<double>(&(opts.dualEnergyUpdateSwitch))->default_value(0.1),
            "dual energy update switch (default 0.1)")    //
        ("fluidGamma", po::value<double>(&(opts.fluidGamma))->default_value(5.0 / 3.0),
            "fluid gamma (default 5.0 / 3.0)")    //
        ("gridScale", po::value<double>(&(opts.gridScale))->default_value(1.0),
            "scale of simulation domain (default 1.0)")    //
        ("totalMass", po::value<double>(&(opts.totalMass))->default_value(1.0e-3),
            "total mass in domain (default 0.001)")    //
        ("gridLength", po::value<int>(&(opts.gridLength))->default_value(64),
            "length of grid edge in cells (default 64)")    //
        ("particleCount", po::value<size_t>(&(opts.particleCount))->default_value(10000),
            "number of particles (default 2000)")    //
        ("restart", po::value<std::string>(&opts.restart), "resume from an HDF5 checkpoint")
        ("checkpoint-interval", po::value<int>(&opts.checkpointInterval)->default_value(100),
            "write HDF5 every N steps and at completion (0 disables checkpoints)")
        ("help", "produce help message");
    printf("Processing options\n");
    po::variables_map variableMap;
    po::store(po::parse_command_line(argc, argv, commandOptions), variableMap);
    po::notify(variableMap);
    if (variableMap.count("help")) {
        std::cout << commandOptions << "\n";
        return false;
    } else {
        if (!opts.configFile.empty()) {
            std::ifstream configFile{variableMap["configFile"].as<std::string>()};
            if (configFile) {
                po::store(po::parse_config_file(configFile, commandOptions), variableMap);
                success = true;
            } else {
                printf("Configuration file %s not found!\n", opts.configFile.c_str());
                return false;
            }
        } else {
            success = true;
        }
    }
    if (success) {
        po::notify(variableMap);
    }
    if (opts.checkpointInterval < 0) {
        throw std::invalid_argument("--checkpoint-interval must be nonnegative");
    }
    SHOW(configFile);
    SHOW(dualEnergyPressureSwitch);
    SHOW(dualEnergyUpdateSwitch);
    SHOW(fluidGamma);
    SHOW(gridScale);
    SHOW(totalMass);
    SHOW(gridLength);
    SHOW(particleCount);
    SHOW(restart);
    SHOW(checkpointInterval);
    setOptions(opts);
    return success;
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

// static void show(const char *name, bool opt) {
//	printf("%-20s: %c\n", name, opt ? 'T' : 'F');
// }

static void show(char const* name, int opt) {
    printf("%-20s: %i\n", name, opt);
}

static void show(char const* name, size_t opt) {
    printf("%-20s: %li\n", name, opt);
}

static void show(char const* name, double opt) {
    printf("%-20s: %e\n", name, opt);
}

static void show(char const* name, std::string opt) {
    printf("%-20s: %s\n", name, opt.c_str());
}
