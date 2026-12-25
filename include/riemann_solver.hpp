#pragma once

enum class RiemannSolver : int {
    llf,    // Local Lax–Friedrichs flux.
    hll,    // Two-wave Harten–Lax–van Leer flux.
    hllc    // HLL with a resolved contact wave.
};

inline constexpr RiemannSolver kDefaultSrhdSolver = RiemannSolver::hllc;
