#pragma once

#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>

#include <hpx/modules/program_options.hpp>

inline void readRunConfig(hpx::program_options::options_description const& settings,
    hpx::program_options::variables_map& values) {
    namespace po = hpx::program_options;
    if (values.count("run.configFile")) {
        auto const& path = values["run.configFile"].as<std::string>();
        std::ifstream file{path};
        if (!file) {
            throw std::invalid_argument("Cannot open configuration file " + path);
        }
        po::store(po::parse_config_file(file, settings), values);
        if (file.bad()) {
            throw std::invalid_argument("Cannot read configuration file " + path);
        }
    }
}

// Validate effective external values before option processing or a solver can
// compare them with traps enabled. Leave internal defaults and sentinels alone.
inline void checkFiniteOptions(hpx::program_options::variables_map const& values) {
    for (auto const& [key, value] : values) {
        if (value.defaulted())
            continue;
        if (auto const* x = hpx::any_cast<double>(&value.value()); x && !std::isfinite(*x))
            throw std::invalid_argument("--" + key + " must be finite");
    }
}
