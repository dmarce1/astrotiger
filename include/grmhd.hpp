// Ideal Valencia GRMHD with hyperbolic divergence cleaning, G = c = 1.
// The magnetic field absorbs the factor 1/sqrt(4 pi).
#pragma once

#include <array>

#include "valencia.hpp"

namespace grmhd {

using Vector = valencia::Vector;
using Conserved = std::array<double, 9>; // sqrt(det gamma) times (S_i, D, E-D, B^i, Phi)
inline constexpr int mass = 3, tau = 4, magnetic = 5, cleaning = 8;

struct Primitive {
    double rho;
    Vector velocity; // Eulerian contravariant v^i
    double pressure;
    Vector magnetic; // Eulerian contravariant B^i
    double cleaning;
};

Conserved fromPrimitive(fo_ccz4::State const &g, Primitive const &v, valencia::Eos eos);

struct Point {
    Primitive primitive{};
    double energy{};             // Eulerian E, including rest mass and field energy
    Vector momentum{}, raised{}; // undensitized S_i and S^i
    double lapse, volume, phi2;
    fo_ccz4::Metric metric;
    double totalPressure{}; // p + b^2/2
    Vector tension{}, lowerTension{}, lowerMagnetic{}; // b^i/W in Eulerian frame, b_i/W, B_i

    // Pass correctedTau to permit a cold-floor repair at fixed D and S_i.
    // It receives the densitized tau to use in subsequent flux calculations.
    Point(fo_ccz4::State const &g, Conserved const &u, valencia::Eos eos,
        double *correctedTau = nullptr);
    Conserved flux(fo_ccz4::State const &g, Conserved const &u, int axis) const;

    double magneticVelocity() const {
        return magneticVelocity_;
    }

private:
    double magneticVelocity_{}; // B_i v^i
};

} // namespace grmhd
