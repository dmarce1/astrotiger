// Valencia GRHD on FO-CCZ4 slices, with gamma-law or BSk24 hybrid gas and G = c = 1.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stddef.h>

#include "bsk24.hpp"
#include "eigenvalues.hpp"
#include "fo_ccz4.hpp"
#include "fo_ccz4_metric.hpp"

namespace valencia {

using Vector = std::array<double, 3>;
using Conserved = std::array<double, 5>; // sqrt(det gamma) times (S_i, rho W, E - rho W)
inline constexpr int mass = 3, tau = 4;

struct Primitive {
    double rho;
    Vector velocity; // Eulerian, contravariant v^i
    double pressure;
};

// Exact vacuum is the all-zero state. Otherwise rho, p > 0 and 1 < gamma <= 2.
Conserved fromPrimitive(fo_ccz4::State const &g, Primitive const &v, Eos eos);

// Recover once per quadrature point and share the geometry and Eulerian
// projections of the stress tensor among fluxes, sources and backreaction.
struct Point {
    Primitive primitive{};
    double energy{};               // E, including rest mass
    Vector momentum{}, raised{};   // S_i and S^i, without the volume factor
    double lapse, volume, phi2;    // alpha, sqrt(det gamma), phi^2
    fo_ccz4::Metric metric;        // conformal metric

    // Pass correctedTau to permit a cold-floor repair at fixed D and S_i.
    // It receives the densitized tau to use in subsequent flux calculations.
    Point(fo_ccz4::State const &g, Conserved const &u, Eos eos,
        double *correctedTau = nullptr);
    Conserved flux(fo_ccz4::State const &g, Conserved const &u, int axis) const;
    Eigenvalues<double, 5> eigenvalues(fo_ccz4::State const &g, int axis) const;
    double maxSpeed(fo_ccz4::State const &g, int axis) const;

private:
    // In vacuum bound signal propagation by the local light cone.
    double acousticWeight_ = 1, advectiveWeight_ = 0;
};

// When applying a strong-form DG face correction, reuse both one-sided fluxes.
template <class Fields>
Fields hll(Fields const &ul, Fields const &ur, Fields const &fl, Fields const &fr,
    double lower, double upper) {
    if (lower >= 0) {
        return fl;
    }
    if (upper <= 0) {
        return fr;
    }
    Fields result;
    double const weight = -lower / (upper - lower);
    for (std::size_t i = 0; i < result.size(); ++i) {
        double const jump = (fr[i] - fl[i]) - upper * (ur[i] - ul[i]);
        result[i] = std::fma(weight, jump, fl[i]);
    }
    return result;
}

Conserved hll(fo_ccz4::State const &gl, Conserved const &ul, Point const &left,
    fo_ccz4::State const &gr, Conserved const &ur, Point const &right, int axis);

} // namespace valencia

namespace problems {

struct Run;
void runValencia(Run const &run);

} // namespace problems
