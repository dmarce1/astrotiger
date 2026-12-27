// Device interface shared by RK spatial quadrature and the ADER predictor.
#pragma once

#include <cstddef>
#include <vector>

namespace astro_cuda::species_device {

struct VolumeBasis {
    int dimensions, order, nodes;
    bool spaceTime;
    // Columns of the evaluation, weak derivative and Picard operators.
    std::vector<double> coefficients;
    int average[10];    // Spatial modes at zero time degree, up to quadratic degree in 3D.
};

struct Planes {
    double* mean;
    double* higher;
};

void volume(VolumeBasis const& basis, double scale, double const* gas, std::size_t pitch,
    std::size_t first, std::size_t n, std::size_t cells, int species,
    double const* density, double const* higher, Planes update, Planes predictor);

}    // namespace astro_cuda::species_device
