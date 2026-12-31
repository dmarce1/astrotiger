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
        ("starFormation.uvOpacity", withDefault(s.uvOpacity), "effective H I mass opacity in code area per mass")
        ("starFormation.ionizationChemistry", withDefault(s.ionizationChemistry), "evolve H, H+ and free electrons")
        ("starFormation.initialIonizedFraction", withDefault(s.initialIonizedFraction), "initial H+ fraction of hydrogen")
        ("starFormation.heliumFraction", withDefault(s.heliumFraction), "initial inert helium mass fraction")
        ("starFormation.radiationPressure", withDefault(s.radiationPressure), "transfer absorbed UV momentum to gas");
}

inline void checkStarFormationOptions(Options &opts, auto const &values, std::string const &problem) {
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
        for (auto const &key : {"starFormation.stellarUV", "starFormation.uvOpacity",
                                "starFormation.ionizationChemistry", "starFormation.radiationPressure"})
            if (values.count(key) && !values.at(key).defaulted())
                throw std::invalid_argument(std::string(key) + " requires --starFormation.radiativeFeedback=true");
    }
    auto const &s = opts.starFormation;
    s.validate();
    if (!s.ionizationChemistry) {
        for (auto const &key : {"starFormation.initialIonizedFraction", "starFormation.heliumFraction"})
            if (values.count(key) && !values.at(key).defaulted())
                throw std::invalid_argument(std::string(key) + " requires --starFormation.ionizationChemistry=true");
    } else {
        auto &h = opts.hydro;
        if (h.composition.empty()) {
            h.composition = chemistry::Composition::parse(s.heliumFraction ? "H,H+,He" : "H,H+");
            if (!values.at("hydro.species").defaulted() && h.species != int(h.composition.size()))
                throw std::invalid_argument("Incompatible stellar hydrogen species count");
            h.species = int(h.composition.size());
        }
        auto const pure = [&](int i, char const *name) {
            return i < h.species && h.composition[i].size() == 1 &&
                h.composition[i][0].particle == chemistry::Particle::parse(name);
        };
        if (!pure(0, "H") || !pure(1, "H+") || (s.heliumFraction && !pure(2, "He")))
            throw std::invalid_argument("Live ionization needs H,H+ first, then He for nonzero heliumFraction");
        for (int i = 2; i < h.species; ++i)
            for (auto const &component : h.composition[i])
                if (component.particle.charge() || component.particle.elementFraction(1) != 0)
                    throw std::invalid_argument("Extra stellar tracers must be neutral and hydrogen-free");
    }
    if (!opts.gravity.darkMatter || opts.hydro.eos != "ideal" ||
        (problem != "cosmology_3d" && problem != "sod_3d" && problem != "sedov_3d" &&
            problem != "jeans_stable" && problem != "jeans_unstable" && problem != "gravitating_slab"))
        throw std::invalid_argument("Star formation requires periodic 3D ideal gas with gravity.darkMatter");
}
