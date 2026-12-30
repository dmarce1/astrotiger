#pragma once

#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>

#ifdef OCTOII_BUILD_MMS
#include "amr_mms.hpp"
#include "mms_study.hpp"
#endif
#ifdef OCTOII_NUCLEAR
#include "amr_nuclear_burn.hpp"
#include "nuclear.hpp"
#endif
#include "options.hpp"
#include "problems.hpp"

namespace problems {

#ifdef OCTOII_BUILD_MMS
template <mms::Mode mode>
inline void runMms(Run const &run) {
    if (getOptions().amr.levels > 0)
        return amrMms(run);
    constexpr std::array solvers{&mms::run<1>, &mms::run<2>, &mms::run<3>, &mms::run<4>};
    if (run.order > 4 || (run.width != 8 && run.width != 16 && run.width != 32)) {
        throw std::invalid_argument(
            "MMS requires grid.order 1-4 and grid.cellsPerAxis 8, 16 or 32");
    }
    auto const integrator =
        run.integrator == "ader" ? mms::Integrator::ader : mms::Integrator::rk;
    auto const result =
        solvers[run.order - 1](mms::Profile{}, mode, run.width, run.finalTime, integrator, 0.8);
    double error = 0, reference = 0;
    for (int f = 0; f < 9; ++f) {
        error = std::hypot(error, result.norms.l2[f]);
        reference = std::hypot(reference, result.norms.referenceL2[f]);
    }
    if (!(reference > 0 && std::isfinite(error) && std::isfinite(reference))) {
        throw std::runtime_error("Invalid MMS norms");
    }
    std::printf("steps=%d relative_l2=%.17g\n", result.steps, error / reference);
}
#endif

#ifdef OCTOII_NUCLEAR
inline void runNuclearBurn(Run const &run) {
    if (getOptions().amr.levels > 0)
        return amrNuclearBurn(run);
    auto const &initial = getOptions().burn;
    auto x = nuclear::fuel(chemistry::Composition::parse(initial.fuel));
    auto const result =
        nuclear::Network{}.burn(initial.density, initial.temperature, run.finalTime, x);
    std::printf("network=%s density=%.17g temperature=%.17g delta_e=%.17g Ye=%.17g\n",
        nuclear::name.data(), initial.density, result.temperature, result.specificHeatRelease,
        result.electronFraction);
    auto const &nuclei = nuclear::isotopes();
    for (std::size_t i = 0; i < nuclei.size(); ++i) {
        std::printf("Z=%u A=%u X=%.17g\n", nuclei[i].Z, nuclei[i].A, x[i]);
    }
}
#endif

} // namespace problems
