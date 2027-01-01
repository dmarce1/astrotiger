#include <stdexcept>
#include <string>

#include <hpx/modules/program_options.hpp>

#include "dwd.hpp"

namespace dwd {

void checkOptions(hpx::program_options::variables_map const &values, std::string const &problem) {
    for (auto const &[key, v] : values) {
        if (v.defaulted() || v.empty()) continue;
        if (problem != "dwd_merger") {
            if (key.starts_with("dwd."))
                throw std::invalid_argument("Double_Det parameters require --run.problem=dwd_merger");
        } else if (!key.starts_with("dwd.") && key != "run.configFile" &&
            key != "run.problem" && key != "run.finalTime")
            throw std::invalid_argument("Unsupported option for Double_Det: " + key);
    }
}

void addOptions(hpx::program_options::options_description &options) {
    using hpx::program_options::value;
    options.add_options()
        ("dwd.preset", value(&input.preset), "Mehta Double_Det")
        ("dwd.directory", value(&input.directory), "new run directory or matching restart directory")
        ("dwd.primary", value(&input.primary), "primary MESA profile")
        ("dwd.secondary", value(&input.secondary), "secondary MESA profile")
        ("dwd.equilibriumOnly", value(&input.equilibriumOnly), "stop after profiles and binary SCF checks")
        ("dwd.width", value(&input.width), "base cells per side")
        ("dwd.levels", value(&input.levels), "dyadic refinement depth")
        ("dwd.length", value(&input.length), "domain side in cm")
        ("dwd.separation", value(&input.separation), "SCF seed separation in cm")
        ("dwd.regrid", value(&input.regrid), "accepted steps between regrids")
        ("dwd.checkpoint", value(&input.checkpoint), "accepted steps per checkpoint")
        ("dwd.dt", value(&input.dt), "upper bound on synchronized step in s")
        ("dwd.fraction", value(&input.fraction), "maximum burn fraction per sound crossing")
        ("dwd.comparison", value(&input.comparison), "enable local CPU stability comparisons")
        ("dwd.rotationLimiter", value(&input.rotationLimiter), "retain admissible angular slopes in CPU comparisons")
        ("dwd.burning", value(&input.burning), "evolve reactions after stellar initialization")
        ("dwd.driveKmS", value(&input.driveKmS), "positive shrink speed in km/s, zero for no drive")
        ("dwd.testL1Cutoff", value(&input.testL1Cutoff), "regression-only release density in g/cm^3")
        ("dwd.steps", value(&input.steps), "absolute cycle cap, zero for unlimited")
        ("dwd.restart", value(&input.restart), "resume matched checkpoint in run directory")
        ("dwd.recoverFrom", value(&input.recoverFrom), "copy matched prefixes from an interrupted run")
        ("dwd.regression", value(&input.regression), "allow underresolved CI mesh");
}

}    // namespace dwd
