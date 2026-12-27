// C++17 interface to the spatial and space-time species face quadrature.
#pragma once

#include <cstddef>
#include <memory>
#include <vector>

namespace astro_cuda::species_device {

struct Face {
    std::size_t left, right, slot;
    int dim, boundary;
    int next[2];    // Batch-local links, indexed by the low/high cell side.
};

// Every spatial test mode has one tangential mode on a given side.
struct FaceLift {
    int mode;
    double factor;
};

// Rows evaluate the mass flux, evaluate each oriented trace and project
// onto the time-independent face modes, in that order.
struct FaceBasis {
    int modes, faceModes, nodes, surface, spatial;
    std::vector<double> coefficients;
    std::vector<FaceLift> lift;
};

struct FaceOutput {
    double *density, *higher, *transfers;
    std::size_t stride;
    double scale, weight;
};

class FaceDevice {
    struct Storage;
    std::unique_ptr<Storage> storage_;

public:
    FaceDevice();
    ~FaceDevice();
    void apply(FaceBasis const& basis, std::size_t cells, int species,
        double const* density, double const* higher, double const* reference,
        std::size_t count, Face* faces, double const* mass, FaceOutput out);
};

}    // namespace astro_cuda::species_device
