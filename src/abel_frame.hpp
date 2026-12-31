// Primordial network options and physical units for the gas frame.
#pragma once

#include <charconv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "physical_constants.hpp"
#include "constants.hpp"
#include "options.hpp"

namespace abel_frame {

inline std::vector<abel::PhotonBin> parseSpectrum(std::string_view text) {
    std::vector<abel::PhotonBin> bins;
    auto const read = [&](double& value, char delimiter) {
        auto const end = text.data() + text.size();
        auto const [next, error] = std::from_chars(text.data(), end, value);
        if (error != std::errc{} || (next == end ? delimiter != ',' : *next != delimiter))
            throw std::invalid_argument("Expected --abel.spectrum=eV:flux[,eV:flux,...]");
        text.remove_prefix(next - text.data());
    };
    if (!text.empty()) {
        for (;;) {
            auto& bin = bins.emplace_back();
            read(bin.energy, ':');
            text.remove_prefix(1);
            read(bin.flux, ',');
            if (text.empty())
                break;
            text.remove_prefix(1);
        }
    }
    return bins;
}

inline void configureAbel(Options& opts, auto const& values, std::string const& initial,
    std::string const& spectrum, double flux, double ratio) {
    auto& a = opts.abel;
    if (!a.hydro) {
        for (auto const& [key, value] : values)
            if (key.starts_with("abel.") && key != "abel.hydro" && !value.defaulted())
                throw std::invalid_argument(key + " requires --abel.hydro=true");
        return;
    }
#ifdef OCTOII_NUCLEAR
    if (opts.burn.hydro)
        throw std::invalid_argument("Abel and nuclear hydro sources require different equations of state");
#endif
    auto& h = opts.hydro;
    auto const& model = values["abel.model"].template as<std::string>();
    if (model != "modern" && model != "abel97")
        throw std::invalid_argument("--abel.model must be modern or abel97");
    a.modern = model == "modern";
    int const fields = a.modern ? int(abel::modern::massive) : int(abel::electron);
    if (h.eos != "ideal" || (!values["hydro.species"].defaulted() && h.species != fields))
        throw std::invalid_argument("Abel chemistry requires ideal gas and " +
            std::to_string(fields) + " transported species");
    if (!values.count("hydro.densityUnit"))
        h.densityUnit = 1.e-24;
    if (values["hydro.velocityUnit"].defaulted())
        h.velocityUnit = 1.e6;
    if (!(h.densityUnit > 0. && std::isnormal(h.densityUnit * (h.velocityUnit * h.velocityUnit)) &&
            a.timeUnit > 0. && std::isnormal(a.timeUnit) && a.tolerance > 0. && a.tolerance < 1. &&
            a.maxEnergyFraction > 0. && a.maxEnergyFraction <= 1.))
        throw std::invalid_argument("Invalid Abel units, tolerance or maximum energy fraction");
    if (!values.count("hydro.composition"))
        h.composition = chemistry::Composition::parse(
            a.modern ? "H,H+,H-,H2,H2+,He,He+,He++,D,D+,HD" : "H,H+,H-,H2,H2+,He,He+,He++");
    h.species = fields;
    if (a.modern)
        a.modernNetwork.emplace(h.composition);
    else
        a.network.emplace(h.composition);
    double const length = a.field.shieldingLength;
    if (!std::isfinite(length) || length < 0. || (!a.modern && length != 0.))
        throw std::invalid_argument("LW shielding requires modern chemistry and nonnegative length");
    a.field = abel::environment(parseSpectrum(spectrum), flux, ratio, a.field.redshift);
    a.field.shieldingLength = length;
    a.initial.assign(fields, 0.);
    auto const mixture = chemistry::Composition::parse(a.modern && values["abel.initial"].defaulted() ?
            "{{0.759862,H},{0.0001,H+},{0.24,He},{0.000038,D}}" : initial);
    if (mixture.size() != 1)
        throw std::invalid_argument("--abel.initial requires one mass mixture");
    for (auto const& component : mixture[0]) {
        std::size_t slot = 0;
        while (slot < h.composition.size() && h.composition[slot][0].particle != component.particle)
            ++slot;
        if (slot == h.composition.size())
            throw std::invalid_argument("Unknown species in --abel.initial");
        a.initial[slot] += component.massFraction;
    }
    // Check charge neutrality before allocating a grid.
    if (a.modern)
        a.modernNetwork->densities(a.initial, 0);
    else
        a.network->densities(a.initial, 0);
}

inline void checkExpansion(Options const& options, bool volume, bool selfGravity) {
    if (options.grid.scale.enabled() && options.run.mode == "2lpt" && options.gravity.darkMatter) {
        if (!volume || options.grid.omega.rotating() || options.hydro.eos != "ideal" ||
            options.gravity.isolated || options.starFormation.enabled || options.rockstar.enabled)
            throw std::invalid_argument(
                "lpt.live requires periodic ideal gas without rotation, star formation or ROCKSTAR");
        return;
    }
    if (options.grid.scale.enabled() &&
        (!volume || options.grid.boxLength != 1 || options.gravity.darkMatter ||
            (selfGravity && !options.abel.hydro) ||
            options.run.mode == "srhd" || options.hydro.eos != "ideal")) {
        throw std::invalid_argument(
            "grid.scale requires ideal-gas Euler AMR on the unit cube without particles and Abel for self-gravity");
    }
}

inline void checkSource(Options const& options, bool planar, bool volume, bool cosmology) {
    if (options.abel.hydro && ((!planar && !volume) || options.grid.omega.rotating() ||
            options.hydro.eos != "ideal" || options.starFormation.enabled ||
            (cosmology ? options.run.mode != "2lpt" :
                (!options.run.mode.empty() && options.run.mode != "newtonian")))) {
        throw std::invalid_argument(
            "Abel chemistry requires nonrotating Newtonian ideal-gas hydro without star formation");
    }
}

// Set the physical frame only after resolving the cosmology options.
inline void configureAbelFrame(Options& options, auto const& values, bool lpt) {
    auto& source = options.abel;
    if (!source.hydro) return;
    auto const& scale = options.grid.scale;
    if ((lpt || scale.enabled()) && !values["abel.redshift"].defaulted())
        throw std::invalid_argument("Abel derives the CMB redshift from grid.scale.initial");
    if (lpt) {
        // Length is Mpc, speed is c, and G_code = G_cgs rho_unit t_unit^2.
        if (values.count("hydro.densityUnit") || !values["hydro.velocityUnit"].defaulted() ||
            !values["abel.timeUnit"].defaulted())
            throw std::invalid_argument("cosmology_3d derives the Abel density, velocity and time units");
        auto const cgs = getCgsConstants();
        options.hydro.velocityUnit = cgs.c;
        source.timeUnit = PhysicalConstants::megaparsecLightCrossingTime<double>();
        options.hydro.densityUnit = getCodeConstants().g / (cgs.g * source.timeUnit * source.timeUnit);
        if (!(options.lptEpoch > 0 && std::isfinite(options.lptEpoch)))
            throw std::invalid_argument("Invalid Abel initial epoch");
        source.field.redshift = 1. / options.lptEpoch - 1.;
    }
}

inline double abelGravityConstant(Options const& options) {
    long double const seconds = options.abel.timeUnit;
    long double const g = seconds * seconds * getCgsConstants().g * options.hydro.densityUnit;
    if (!(g >= std::numeric_limits<double>::min() && g <= std::numeric_limits<double>::max()))
        throw std::invalid_argument("Abel units give an unrepresentable gravity constant");
    return double(g);
}

}    // namespace abel_frame
