#pragma once

#include <cstddef>

namespace grrad::gpu::moments {

// Raw POD bridge, independent of the host radiation, HPX and SIMD headers.
struct Vector {
    double v[3];
#ifdef __CUDACC__
    __host__ __device__
#endif
        double& operator[](int i) {
        return v[i];
    }
#ifdef __CUDACC__
    __host__ __device__
#endif
        double operator[](int i) const {
        return v[i];
    }
};

struct Metric {
    double alpha, volume;
    Vector shift, dLapse, dShift[3];
    // Symmetric arrays follow FO-CCZ4 ordering xx, xy, xz, yy, yz, zz.
    double spatial[6], curvature[6], dSpatial[3][6];
    Vector lower[3], inverse[3];    // L and L^-1, gamma = L L^T
};

struct Medium {
    Vector velocity;
    double lorentz, absorption, scattering, equilibrium;
};

struct Sample {
    Vector n;
    double weight;
};

struct Layout {
    int degree, fields, directions;
    bool pn, singleMetric, singleMedium, gain, stress;
    std::size_t cells, bands;
    int totals;
};

struct Input {
    Metric const* metric;
    Medium const* medium;
    Sample const* samples;
    double const* local;
    // High gray orders only. First slot 0 followed by intensities, or
    // first slot 1 followed by the direction of a delta distribution.
    double const* entropy;
};

struct Output {
    double *rhs, *flux, *positive, *negative, *totals;
};

void launch(Layout layout, Input in, Output out);

}    // namespace grrad::gpu::moments
