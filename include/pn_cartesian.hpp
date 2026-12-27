#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace radiation {

// Full-sphere real harmonics orthonormal under dOmega/(4*pi), without
// the Condon-Shortley phase. Slot l*(l+1)+m is cosine for positive m,
// sine for negative m and zonal for m=0. P0 stores only E. For N >= 1
// the first four coefficients are E, sqrt(3)*Fy/c, sqrt(3)*Fz/c and sqrt(3)*Fx/c.
class PnCartesian {
public:
    explicit PnCartesian(int degree);

    std::size_t fields() const {
        return fields_;
    }

    // Physical flux divided by c along x, y or z (axis 0, 1 or 2).
    // Both spans hold one cell, and must be disjoint.
    void flux(std::span<double const> u, std::span<double> out, int axis) const;

    // Periodic finite volumes, x fastest, moments contiguous in each cell.
    // Disjoint buffers. One Rusanov step then implicit isotropic scattering.
    // Each nonsingleton axis contributes clight*dt/(clight_rsla*dx) to CFL
    // for N >= 1. P0 has zero wave speed and leaves E unchanged.
    void transport(std::span<double const> input, std::span<double> output,
        std::array<std::size_t, 3> shape, double dx, double dt, double chi = 0,
        double clight_rsla = 1, double clight = 1) const;

private:
    struct Link {
        std::size_t low, high;
        double weight;
    };

    std::size_t fields_;
    std::array<std::vector<Link>, 3> links_;
};

}    // namespace radiation
