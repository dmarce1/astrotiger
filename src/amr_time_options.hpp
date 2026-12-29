#pragma once

#include <stdexcept>

#include "amr_collectives.hpp"
#include "amr_problem_options.hpp"
#include "options.hpp"
#include "problem_catalog.hpp"

inline void configureAmrTime(Options &opts, auto const &values, bool fld) {
    auto &a = opts.amr;
    bool const refined = a.levels > 0 || a.radiationLevels > 0;
    if (!values.count("amr.subcycle"))
        a.subcycle = refined && !fld;
    if (fld && a.subcycle)
        throw std::invalid_argument("FLD solves all occupied levels in one synchronized step");
    if (a.subcycle && !refined)
        throw std::invalid_argument("--amr.subcycle requires --amr.levels > 0");
    bool const automatic = !values.count("amr.regridInterval");
    a.regridByFineStep = a.subcycle && !a.patchTime && automatic;
    if (!a.patchTime)
        return;

    namespace catalog = problems::catalog_detail;
    auto const name = catalog::normalize(opts.run.problem);
    auto const &h = opts.hydro;
    if (!a.levels || !a.subcycle || a.ratio != 2 || a.shadow)
        throw std::invalid_argument("--amr.patchTime requires amr.levels>0, amr.subcycle=true, "
            "amr.ratio=2 and amr.shadow=false");
    if (a.distributed || amr::distributed::sites() != 1)
        throw std::invalid_argument("--amr.patchTime requires one HPX locality and amr.distributed=false");
    catalog::requireCpu("--amr.patchTime");
    if (h.integrator != "ader" || h.reconstruction != "modal" || h.eos != "ideal" ||
        opts.run.mode == "srhd" || !(catalog::planarHydro(name) || name == "sod_3d" || name == "sedov_3d"))
        throw std::invalid_argument("--amr.patchTime requires periodic modal ideal Euler with hydro.integrator=ader");
    if (opts.gravity.selfGravity || opts.gravity.darkMatter || h.species || opts.reacting() ||
        opts.grid.omega.rotating() || opts.grid.scale.enabled())
        throw std::invalid_argument("--amr.patchTime excludes gravity, species, reactions, rotation and expansion");

    // The spatial level span no longer determines the number of temporal ticks.
    if (automatic)
        a.regridInterval = 1;
}
