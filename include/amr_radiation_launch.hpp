#pragma once

#include "amr_launch.hpp"
#include "amr_radiation.hpp"

namespace amr::distributed {

// A fixed hierarchy between two regrids. All localities already have the
// problem options, including the reduced light speed and subcycle flag.
struct RadiationInterval {
    double time, end;
    int maxCycles;
    bool planar, gaussian;

    void serialize(auto& ar, unsigned) {
        ar & time & end & maxCycles & planar & gaussian;
    }
};

// Local and distributed runs use one compiled update and moment checker.
template <class State, int D>
Result evolveRadiation(Radiation<State, D>& mesh, RadiationInterval const& interval);

template <class State, int D>
Result launchRadiation(Radiation<State, D>& mesh, int width, RadiationInterval const& interval);

}    // namespace amr::distributed
