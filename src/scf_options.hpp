#pragma once

#include <stdexcept>
#include <string>

#include <hpx/modules/program_options.hpp>

#include "scf.hpp"

inline void addScfOptions(hpx::program_options::options_description& grid, scf::Parameters& p) {
    namespace po = hpx::program_options;
    auto const value = [](auto& field) { return po::value(&field)->default_value(field); };
    // clang-format off
    grid.add_options()
        ("scf.size", value(p.size), "equatorial radius or initial separation in box lengths")
        ("scf.axisRatio", value(p.axisRatio), "single star polar to equatorial radius")
        ("scf.massRatio", value(p.massRatio), "binary secondary to primary mass ratio (0,1]")
        ("scf.contact", value(p.contact), "shared envelope fill between inner and outer saddles [0,1]")
        ("scf.freeMassRatio", value(p.freeMassRatio), "hold contact fixed, use massRatio only as the initial guess")
        ("scf.flowTolerance", value(p.flowTolerance), "detached rotation force and divergence tolerance in dynamical units")
        ("scf.relaxation", value(p.relaxation), "SCF density mixing fraction")
        ("scf.tolerance", value(p.tolerance), "SCF relative mass defect tolerance")
        ("scf.maxIterations", value(p.maxIterations), "SCF iteration limit");
    for (int i = 0; i < 2; ++i) {
        auto &s = p.star[i];
        std::string const prefix = i ? "scf.secondary." : "scf.primary.";
        grid.add_options()
            ((prefix + "mesaProfile").c_str(), value(s.mesaProfile), "MESA profile.data or OctoTiger profile")
            ((prefix + "mesaCoreRadius").c_str(), value(s.mesaCoreRadius), "fractional profile radius for n=3 gas replacement (0 keeps all zones)")
            ((prefix + "mesaParticle").c_str(), value(s.mesaParticle), "fit a softened particle inside the MESA gas core")
            ((prefix + "mesaRotation").c_str(), value(s.mesaRotation), "import the MESA differential rotation law")
            ((prefix + "mesaMass").c_str(), value(s.mesaMass), "input stellar mass in solar masses for rotation or particle fitting (0 reads the profile)")
            ((prefix + "index").c_str(), value(s.index), "envelope polytropic index")
            ((prefix + "coreIndex").c_str(), value(s.coreIndex), "core index (0 for a simple polytrope)")
            ((prefix + "interface").c_str(), value(s.interface), "interface / central enthalpy")
            ((prefix + "densityJump").c_str(), value(s.densityJump), "core / envelope density at interface")
            ((prefix + "fill").c_str(), value(s.fill), "potential fill towards L1 for separate envelopes");
    }
    // clang-format on
}

inline void checkScfOptions(hpx::program_options::variables_map const& values,
    std::string const& problem, std::string const& mode, double contact) {
    for (auto const& [name, option] : values) {
        if (!name.starts_with("scf.") || option.defaulted())
            continue;
        if (problem != "scf")
            throw std::invalid_argument(name + " requires --run.problem=scf");
        if (mode != "binary" &&
            (name.starts_with("scf.secondary.") || name.ends_with(".fill") ||
                name == "scf.flowTolerance" || name == "scf.massRatio" || name == "scf.contact" ||
                name == "scf.freeMassRatio"))
            throw std::invalid_argument(name + " requires --run.mode=binary");
        if (name.ends_with(".mesaProfile")) {
            if (option.as<std::string>().empty())
                throw std::invalid_argument(name + " requires a nonempty filename");
            std::string const prefix = name.substr(0, name.rfind('.') + 1);
            for (auto const* key : {"index", "interface", "coreIndex", "densityJump"}) {
                auto const it = values.find(prefix + key);
                if (it != values.end() && !it->second.defaulted())
                    throw std::invalid_argument(name + " is incompatible with " + prefix + key);
            }
        }
        if (contact && name.ends_with(".fill"))
            throw std::invalid_argument("Shared SCF surfaces use scf.contact only");
    }
}
