#pragma once

#include <stdexcept>
#include <string>

#include "options.hpp"

inline void addStarFormationOptions(auto &group, star_formation::Parameters &s, auto withDefault) {
    group.add_options()
        ("starFormation.enabled", withDefault(s.enabled), "Enzo Cen-Ostriker creation in local 3D gas + particles")
        ("starFormation.useJeans", withDefault(s.useJeans), "require Jeans instability of the gas")
        ("starFormation.overdensityThreshold", withDefault(s.overdensityThreshold),
            "gas density in code units, relative to mean total matter in cosmology_3d")
        ("starFormation.efficiency", withDefault(s.efficiency), "fraction converted per free-fall time")
        ("starFormation.minimumMass", withDefault(s.minimumMass), "minimum particle mass in solar masses")
        ("starFormation.minimumTime", withDefault(s.minimumTime), "minimum stored dynamical time in years")
        ("starFormation.temperatureThreshold", withDefault(s.temperatureThreshold),
            "maximum temperature in K for formation without rapid cooling")
        ("starFormation.coolingTime", withDefault(s.coolingTime), "cooling time in code units (-1 for no cooling)");
}

inline void checkStarFormationOptions(Options const &opts, auto const &values, std::string const &problem) {
    if (!opts.starFormation.enabled) {
        for (auto const &[key, value] : values)
            if (key.starts_with("starFormation.") && key != "starFormation.enabled" && !value.defaulted())
                throw std::invalid_argument(key + " requires --starFormation.enabled=true");
        return;
    }
    opts.starFormation.validate();
    if (!opts.gravity.darkMatter || opts.amr.distributed || opts.hydro.eos != "ideal" ||
        (problem != "cosmology_3d" && problem != "sod_3d" && problem != "sedov_3d" &&
            problem != "jeans_stable" && problem != "jeans_unstable" && problem != "gravitating_slab"))
        throw std::invalid_argument("Star formation requires local periodic 3D ideal gas with gravity.darkMatter");
}
