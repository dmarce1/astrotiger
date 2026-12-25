#pragma once

enum class RiemannSolver : int {
    llf,     // Local Lax–Friedrichs flux.
    hll,     // Two-wave Harten–Lax–van Leer flux.
    hllc,    // HLL with a resolved contact wave.
    hlld     // MHD fan with a contact and two rotational waves.
};

inline constexpr RiemannSolver kDefaultMhdSolver = RiemannSolver::hlld;
inline constexpr RiemannSolver kDefaultSrhdSolver = RiemannSolver::hllc;
