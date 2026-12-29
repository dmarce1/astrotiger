// Split both clumps across particle ID owners. The first crosses the box seam.
#include <array>
#include <stdexcept>

#include "constants.hpp"
#include "dark_matter_io.hpp"

int main(int argc, char **argv) {
    if (argc != 2)
        throw std::invalid_argument("Expected the path of the test checkpoint");
    std::array<dark_matter::Particle, 64> particles;
    for (int i = 0; i < 64; ++i) {
        double const x = (i % 2) * 0.5 + (double(i / 32) - 0.5) / 1024;
        double const y = 0.25 + (double(i / 2 % 4) - 1.5) / 1024;
        double const z = 0.625 + (double(i / 8 % 4) - 1.5) / 1024;
        particles[i] = {{x < 0 ? x + 1 : x, y, z}, {}, 1. / 1024};
    }
    dark_matter::Parameters const config{4, 2, 1., getCodeConstants().g, {}};
    dark_matter::writeCheckpoint(argv[1], config, {0, 0., {1., 0.}}, particles);
}
