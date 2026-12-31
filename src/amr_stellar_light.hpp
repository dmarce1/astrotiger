// Shared endpoint operation for local and HPX-resident star formation.
#pragma once

#include "amr_light.hpp"
#include "amr_stellar_feedback.hpp"
#include "options.hpp"
#include "stellar_hydrogen.hpp"

namespace problems::stellar {

inline void advanceUV(auto &mesh, double length, double dt, star_formation::Feedback const &source, bool haveStars) {
    namespace d = amr::distributed;
    auto const &opts = getOptions();
    auto const method = opts.amr.subcycle ? amr::TimeStepping::subcycle :
                                            amr::TimeStepping::synchronized;
    auto const key = d::stellarLightKey();
    double const ratio = opts.radiation.clightRsla;
    auto const &s = opts.starFormation;
    double const c = source.lightSpeed;
    if (!haveStars) {
        if (s.ionizationChemistry)
            star_formation::hydrogen::advance(mesh, d::lightMesh(key), source, opts.hydro.composition,
                dt, ratio, d::darkEnergyFloor, s.radiationPressure);
        return;
    }
    // M1 advances a unit box in light-crossing times. Each owner,
    // including owners with no stars, participates in every halo exchange.
    double const end = dt * c / length;
    double elapsed = 0;
    while (elapsed < end) {
        double const step = d::advanceLight(key, end - elapsed, method, ratio, elapsed);
        if (s.ionizationChemistry)
            star_formation::hydrogen::advance(mesh, d::lightMesh(key), source, opts.hydro.composition,
                step * length / c, ratio, d::darkEnergyFloor, s.radiationPressure);
        else if (s.uvOpacity)
            star_formation::detail::photoheat(mesh, d::lightMesh(key),
                s.uvOpacity * (step / ratio * length), ratio, d::darkEnergyFloor,
                s.radiationPressure ? ratio / c : 0.);
        elapsed += step;
    }
}

}    // namespace problems::stellar
