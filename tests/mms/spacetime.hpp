#pragma once

#include <array>
#include <span>

namespace manufactured {

using In = std::span<double const>;
using Out = std::span<double>;

// FO-CCZ4 spans contain the 58 geometry fields. Valencia spans contain
// (S_x, S_y, S_z, D, tau), optionally followed by (B^x, B^y, B^z, Phi) for
// GRMHD. All are densitized. The spans are empty in vacuum.
void exactGr(
    double phase, double rho, double pressure, Out g, Out gas, Out fg, Out fgas, Out sg, Out sgas);

// Assign the volume rates, then accumulate each oriented interface once.
void volumeGr(In g, In gas, In slopeG, Out dg, Out dgas);
void faceGr(In gL, In gasL, In gR, In gasR, double invDx, Out dgL, Out dgasL, Out dgR, Out dgasR);
void projectGr(Out g);

struct GrGas {
    double rho, pressure, lapse, lorentz, vx;
    std::array<double, 3> lowerVelocity;
};

GrGas recoverGr(In g, In gas);

}    // namespace manufactured
