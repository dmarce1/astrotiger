#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

#ifdef ASTROTIGER_BUILD_MMS
#include "mms_study.hpp"
#endif
#include "options.hpp"
#include "problems.hpp"

namespace problems {
namespace {

#ifdef ASTROTIGER_BUILD_MMS
    template <mms::Mode mode>
    void runMms(Run const& run) {
        constexpr std::array solvers{&mms::run<1>, &mms::run<2>, &mms::run<3>, &mms::run<4>};
        if (run.order > 4 || (run.width != 8 && run.width != 16 && run.width != 32)) {
            throw std::invalid_argument("MMS requires order 1-4 and gridLength 8, 16 or 32");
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

    struct Problem {
        char const* name;
        double finalTime;
        Mesh mesh;
        void (*solve)(Run const&);
        char const* description;
    };

    constexpr Problem catalog[] = {
        {"sod", 0.125, kHydro, runHydro, "periodic Sod shock tube"},
        {"sedov", 0.1, kHydro, runHydro, "cylindrical Sedov blast"},
        {"kelvin_helmholtz", 1.5, kHydro, runHydro, "Kelvin-Helmholtz shear layers"},
        {"gresho", 3, kHydro, runHydro, "stationary Gresho vortex"},
        {"radiation_front", 0.15, kSlab, runFront, "periodic M1 streaming front"},
        {"marshak", 1, kSlab, runMarshak, "boundary-driven M1 radiation and stationary material"},
        {"gaussian_pulse", 0.2, kPulse, runGaussian, "P1 scattering with exact telegraph solution"},
        {"gaussian_pulse_m1", 0.2, kPulse, runGaussianM1, "M1 scattering with P1 comparison"},
        {"radiation_diffusion", 0.05, kDiffusion, runDiffusion, "optically thick M1 cosine mode"},
#ifdef ASTROTIGER_BUILD_MMS
        {"mms_hydro", 0.05, {16, 3}, runMms<mms::Mode::hydro>, "manufactured Euler solution"},
        {"mms_radiation", 0.05, {16, 3}, runMms<mms::Mode::radiation>, "manufactured M1 solution"},
        {"mms_coupled", 0.05, {16, 3}, runMms<mms::Mode::coupled>,
            "manufactured radiation hydrodynamics"},
#endif
    };

}    // namespace

void list() {
    std::puts("problem              t_end   width  order  description");
    for (auto const& p : catalog) {
        std::printf("%-20s %-7g %5d %6d  %s\n", p.name, p.finalTime, p.mesh.width, p.mesh.order,
            p.description);
    }
}

void run(Options const& options) {
    std::string name = options.problem;
    std::replace(name.begin(), name.end(), '-', '_');
    if (name == "mms") {
        name += "_";
        name += options.mode.empty() ? (options.integrator == "ader" ? "hydro" : "coupled") :
                                       options.mode;
    } else if (!options.mode.empty()) {
        throw std::invalid_argument("--mode requires --problem=mms");
    }
    if (name == "blast") {
        name = "sedov";
    } else if (name == "gaussian") {
        name = "gaussian_pulse";
    }
    bool const mms = name.starts_with("mms_");
#ifndef ASTROTIGER_BUILD_MMS
    if (mms) {
        throw std::invalid_argument(
            "MMS support is disabled. Configure with ASTROTIGER_BUILD_MMS=ON");
    }
#endif
    for (auto const& p : catalog) {
        if (name != p.name) {
            continue;
        }
        Run const request{p.name, options.finalTime ? options.finalTime : p.finalTime,
            options.gridLength ? options.gridLength : p.mesh.width,
            options.order ? options.order : p.mesh.order, !options.noOutput, options.outputEvery,
            options.restart, options.checkpointInterval, options.integrator};
        if (!std::isfinite(request.finalTime) || request.finalTime <= 0 || request.order < 1 ||
            request.width < 1) {
            throw std::invalid_argument("Invalid end time, order or grid width");
        }
        if (options.integrator == "ader" && p.solve != runHydro && name != "mms_hydro") {
            throw std::invalid_argument("--integrator=ader requires hydrodynamics");
        }
        bool const adaptive = options.amrLevels > 0;
        if (adaptive && p.solve != runHydro) {
            throw std::invalid_argument("--amr-levels requires a periodic hydro problem");
        }
        if (!mms &&
            ((!adaptive && request.width != p.mesh.width) || request.order != p.mesh.order)) {
            throw std::invalid_argument(name + " requires gridLength=" +
                std::to_string(p.mesh.width) + " and order=" + std::to_string(p.mesh.order));
        }
        if (p.solve != runHydro && !request.restart.empty()) {
            throw std::invalid_argument("--restart is supported for hydro problems only");
        }
        if (p.solve != runHydro && request.outputEvery) {
            throw std::invalid_argument("--output-every is supported for hydro snapshots only");
        }
        std::printf("problem=%s final_time=%.12g width=%d order=%d integrator=%s\n", p.name,
            request.finalTime, request.width, request.order, options.integrator.c_str());
        p.solve(request);
        return;
    }
    throw std::invalid_argument("Unknown problem '" + name + "'. Use --list-problems");
}

}    // namespace problems
