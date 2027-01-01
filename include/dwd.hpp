#pragma once

#include <string>

#include <hpx/modules/program_options.hpp>

namespace dwd {

#ifdef OCTOII_DWD
// Local driver. Keep its private input out of the Options action.
struct Settings {
    std::string preset = "Double_Det", directory = "double_det", primary, secondary, recoverFrom;
    int width = 64, levels = 1, regrid = 4, checkpoint = 50, steps = 0;
    double length = 8.e9, separation = 2.88e9, dt = .01, fraction = .1;
    bool restart = false, regression = false, equilibriumOnly = false;
    // Only local CPU comparisons may depart from the reference inspiral.
    bool comparison = false, burning = true;
    double driveKmS = 100., testL1Cutoff = 1.e4;
    bool rotationLimiter = false;
};

inline Settings input;
void addOptions(hpx::program_options::options_description &options);
void checkOptions(hpx::program_options::variables_map const &values, std::string const &problem);
void evolve(Settings const &settings, double seconds);
#else
inline void checkOptions(hpx::program_options::variables_map const &, std::string const &) {}
inline void addOptions(hpx::program_options::options_description &) {}
#endif

}    // namespace dwd
