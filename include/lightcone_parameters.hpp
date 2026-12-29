#pragma once

#include <string>

namespace lightcone {

struct Parameters {
    bool enabled = false;
    int mapSize = -1;
    std::string directory = "lightcone";
    double observerTime = 0;    // Physical code time. Zero selects the run endpoint.
    int interval = 0;          // Additional flush cadence in synchronized steps.
};

}    // namespace lightcone
