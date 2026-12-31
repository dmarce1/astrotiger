#pragma once

#include <stdexcept>
#include <string>

#include "options.hpp"

inline void addStarFormationOptions(auto &group, star_formation::Parameters &s, auto withDefault) {
    group.add_options()
        ("starFormation.enabled", withDefault(s.enabled), "Enzo Cen-Ostriker creation in periodic 3D gas + particles")
        ("starFormation.useJeans", withDefault(s.useJeans), "require Jeans instability of the gas")
        ("starFormation.overdensityThreshold", withDefault(s.overdensityThreshold),
            "gas density in code units, relative to mean total matter in cosmology_3d")
        ("starFormation.efficiency", withDefault(s.efficiency), "fraction converted per free-fall time")
        ("starFormation.minimumMass", withDefault(s.minimumMass), "minimum particle mass in solar masses")
        ("starFormation.minimumTime", withDefault(s.minimumTime), "minimum stored dynamical time in years")
        ("starFormation.temperatureThreshold", withDefault(s.temperatureThreshold),
            "maximum temperature in K for formation without rapid cooling")
        ("starFormation.coolingTime", withDefault(s.coolingTime), "cooling time in code units (-1 for no cooling)")
        ("starFormation.feedback", withDefault(s.feedback), "enable Enzo thermal feedback and mass return")
        ("starFormation.ejectionFraction", withDefault(s.ejectionFraction), "fraction of formed mass returned as gas")
        ("starFormation.metalYield", withDefault(s.metalYield), "new metal mass per unit formed primordial mass")
        ("starFormation.thermalEfficiency", withDefault(s.thermalEfficiency), "thermal energy per unit formed rest energy")
        ("starFormation.feedbackDistRadius", withDefault(s.feedbackDistRadius), "Enzo stencil half-width in cells")
        ("starFormation.feedbackDistCellStep", withDefault(s.feedbackDistCellStep), "maximum face steps from stencil center")
        ("starFormation.radiativeFeedback", withDefault(s.radiativeFeedback), "emit normal-star UV into M1")
        ("starFormation.stellarUV", withDefault(s.stellarUV), "Enzo StarEnergyToStellarUV efficiency")
        ("starFormation.uvOpacity", withDefault(s.uvOpacity), "effective H I mass opacity in code area per mass");
}

inline void checkStarFormationOptions(Options const &opts, auto const &values, std::string const &problem) {
    if (!opts.starFormation.enabled) {
        for (auto const &[key, value] : values)
            if (key.starts_with("starFormation.") && key != "starFormation.enabled" && !value.defaulted())
                throw std::invalid_argument(key + " requires --starFormation.enabled=true");
        return;
    }
    if (!opts.starFormation.feedback) {
        for (auto const &key : {"starFormation.ejectionFraction", "starFormation.metalYield",
                                "starFormation.thermalEfficiency", "starFormation.feedbackDistRadius",
                                "starFormation.feedbackDistCellStep", "starFormation.radiativeFeedback"})
            if (values.count(key) && !values.at(key).defaulted())
                throw std::invalid_argument(std::string(key) + " requires --starFormation.feedback=true");
    }
    if (!opts.starFormation.radiativeFeedback) {
        for (auto const &key : {"starFormation.stellarUV", "starFormation.uvOpacity"})
            if (values.count(key) && !values.at(key).defaulted())
                throw std::invalid_argument(std::string(key) + " requires --starFormation.radiativeFeedback=true");
    }
    opts.starFormation.validate();
    if (!opts.gravity.darkMatter || opts.hydro.eos != "ideal" ||
        (problem != "cosmology_3d" && problem != "sod_3d" && problem != "sedov_3d" &&
            problem != "jeans_stable" && problem != "jeans_unstable" && problem != "gravitating_slab"))
        throw std::invalid_argument("Star formation requires periodic 3D ideal gas with gravity.darkMatter");
}
