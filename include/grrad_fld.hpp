#pragma once

#include <span>

#include "grrad_transport.hpp"

namespace grrad {

// Periodic, static orthogonal grid. Unknown J is undensitized energy in
// the normal observer frame. Same frame for the material. Use one entry or
// one per cell for geometry and opacity. Frozen-limiter backward Euler, with
// a single shared flux per face. Return CG iterations, commit on success.
int implicitDiffusion(Shape shape, Vec const &dx, double dt,
    std::span<fo_ccz4::State const> geometry, std::span<Material const> matter,
    std::span<double> energy, bool limited = true, double tolerance = 1.e-12);

} // namespace grrad
