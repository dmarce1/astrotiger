// CosmicTiger cosmology.ini defaults for a single collisionless matter species.
#pragma once

#include <cstdint>

#include "boltzmann.hpp"

namespace cosmology {

struct LptParameters {
    BoltzmannParameters background;
    double sigma8 = 0.8607;
    double spectralIndex = 0.96605;
    std::uint64_t seed = 42;
    bool closePack = false;
};

}    // namespace cosmology
