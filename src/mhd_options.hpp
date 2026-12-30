#pragma once

#include <cmath>
#include <stdexcept>
#include <string>

#include "options.hpp"
#include "problems.hpp"

inline void configureMHD(Options &opts, auto const &values) {
    auto const mhdSolver = values.find("hydro.mhdSolver");
    auto const mhdCleaning = values.find("hydro.mhdCleaning");
    if ((mhdSolver != values.end() || mhdCleaning != values.end()) && !problems::isMHD(opts.run.problem)) {
        throw std::invalid_argument(mhdSolver != values.end() ?
            "--hydro.mhdSolver requires an MHD problem" : "--hydro.mhdCleaning requires an MHD problem");
    }
    if (mhdSolver != values.end()) {
        auto const &solver = mhdSolver->second.template as<std::string>();
        if (solver == "hll") {
            opts.hydro.mhdSolver = RiemannSolver::hll;
        } else if (solver == "hlld") {
            opts.hydro.mhdSolver = RiemannSolver::hlld;
        } else {
            throw std::invalid_argument("--hydro.mhdSolver must be hll or hlld");
        }
    }
    if (mhdCleaning != values.end()) {
        auto const &cleaning = mhdCleaning->second.template as<std::string>();
        if (cleaning == "ct") {
            opts.hydro.mhdCleaning = MhdCleaning::ct;
        } else if (cleaning == "glm") {
            opts.hydro.mhdCleaning = MhdCleaning::glm;
        } else {
            throw std::invalid_argument("--hydro.mhdCleaning must be ct or glm");
        }
    }
    auto const &hydro = opts.hydro;
    double const eta = hydro.magneticDiffusivity;
    if (!(std::isfinite(eta) && eta >= 0))
        throw std::invalid_argument("--hydro.magneticDiffusivity must be finite and nonnegative");
    if (eta && opts.amr.distributed)
        throw std::invalid_argument("Ohmic diffusion requires single-locality MHD");
    if (eta && (!problems::isMHD(opts.run.problem) || hydro.mhdCleaning != MhdCleaning::ct ||
                   hydro.integrator != "rk" || hydro.reconstruction != "modal"))
        throw std::invalid_argument("Ohmic diffusion requires Newtonian MHD, modal DG, CT and RK");
}
