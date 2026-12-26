#pragma once

namespace radiation {

struct PlanckBand {
    double fraction;      // B_g / (a_R T^4)
    double derivative;    // (dB_g/dT) / (a_R T^3) at fixed frequency edges
};

// Endpoints are h nu / (k_B T), with 0 <= lower <= upper <= infinity.
PlanckBand planckBand(double lower, double upper);

}    // namespace radiation
