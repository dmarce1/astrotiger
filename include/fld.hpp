// Cell-centered, implicit flux-limited diffusion for stationary material.
#pragma once

#include <cstddef>
#include <memory>
#include <span>

namespace fld {

enum class Boundary { periodic, reflecting };

struct Options {
    Boundary boundary = Boundary::periodic;
    double tolerance = 1.e-11;
    int maxCycles = 100;    // Per band.
    // Bound D/(c_hat h) on nearly uniform, transparent faces. Use positive
    // infinity to disable this regularization for well-conditioned problems.
    double maxDiffusionLength = 2048;    // Cell widths.
    bool cuda = false;    // Require CUDA transport. Never silently fall back.
};

bool cudaAvailable() noexcept;

struct Result {
    std::size_t cycles = 0;          // Total V-cycles over all bands.
    double relativeResidual = 0;     // Largest relative L2 defect.
};

// Uniform cube with power-of-two width >= 2. One reusable multigrid hierarchy
// serves all bands. No angular moments or gas variables are needed for transport.
class Solver {
public:
    Solver(int width, double length, Options options = {});
    ~Solver();

    // Backward Euler transport with face limiters evaluated at the old state.
    // Energy densities in [band][x][y][z] order, one band for gray. Supply
    // extinction (absorption + transport scattering, inverse length) per band
    // or per band and cell in the same order. lightTravel = c_hat * dt.
    // Commits one band at a time. A failed solve throws before writing that band.
    Result advance(std::span<double> energy, std::span<double const> extinction, double lightTravel);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace fld
