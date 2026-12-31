// Shared endpoint operation for local and HPX-resident star formation.
#pragma once

#include "amr_light.hpp"
#include "amr_stellar_feedback.hpp"
#include "options.hpp"

namespace problems::stellar {

inline void advanceUV(auto &mesh, double length, double dt, double c) {
    namespace d = amr::distributed;
    auto const &opts = getOptions();
    auto const method = opts.amr.subcycle ? amr::TimeStepping::subcycle :
                                            amr::TimeStepping::synchronized;
    auto const key = d::stellarLightKey();
    double const ratio = opts.radiation.clightRsla;
    double const opacity = opts.starFormation.uvOpacity;
    // M1 advances a unit box in light-crossing times. Each owner,
    // including owners with no stars, participates in every halo exchange.
    double const end = dt * c / length;
    double elapsed = 0;
    while (elapsed < end) {
        double const step = d::advanceLight(key, end - elapsed, method, ratio, elapsed);
        if (opacity)
            star_formation::detail::photoheat(mesh, d::lightMesh(key),
                opacity * (step / ratio * length), ratio, d::darkEnergyFloor);
        elapsed += step;
    }
}

}    // namespace problems::stellar
