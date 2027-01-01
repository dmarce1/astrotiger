#pragma once

namespace radiation {

struct PlanckBand {
    double fraction;      // B_g / (a_R T^4)
    double derivative;    // (dB_g/dT) / (a_R T^3) at fixed frequency edges
};

// Endpoints are h nu / (k_B T), with 0 <= lower <= upper <= infinity.
PlanckBand planckBand(double lower, double upper);

// Consecutive wide bands share a dimensionless edge. Keep only its
// integral to infinity. A skipped band may leave a different next edge.
class PlanckBandSweep {
public:
    PlanckBand integrate(double lower, double upper);

    // Fixed lab edges. Preserve the physical width before scaling the
    // endpoints, even if their dimensionless values round to the same x.
    template <class T>
    PlanckBand integrate(double lower, double upper, double edgeWidth, T temperature);

private:
    double edge_ = 0;
    PlanckBand tail_{1, 4};
};

}    // namespace radiation
