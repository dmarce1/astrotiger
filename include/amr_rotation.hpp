// Time-dependent multipliers for the angular velocity at synchronization.
// Trivially copyable so the host and CUDA kernels use the same coefficients.
#pragma once

namespace amr {

struct RkRotation {
    double factor[3];
};

template <int order>
struct RotationProfile {
    double factor[order + 1];
    double product[order][order];

    void project();
};

}    // namespace amr
