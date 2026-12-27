// C++17 interface to the spatial and space-time species face quadrature.
#pragma once

#include <cstddef>
#include <memory>
#include <vector>

namespace astro_cuda::species_device {

struct Face {
    std::size_t left, right;
    int dim, boundary;
};

// Rows evaluate the mass flux, evaluate each oriented trace and project
// onto the time-independent face modes, in that order.
struct FaceBasis {
    int modes, faceModes, nodes, surface;
    std::vector<double> coefficients;
};

class FaceDevice {
    struct Storage;
    std::unique_ptr<Storage> storage_;

public:
    FaceDevice();
    ~FaceDevice();
    void prepare(FaceBasis const& basis, std::size_t cells, int species,
        double const* density, double const* higher, double const* reference);
    void project(std::size_t count, Face const* faces, double const* mass, double* output);
};

}    // namespace astro_cuda::species_device
