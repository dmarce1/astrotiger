// Host interface to periodic radiation transport.
#pragma once

#include <cstddef>
#include <memory>

namespace astro_cuda {

struct RadiationGrid {
    int extent[3];
    // A reflected octant omits the outer halo on the device. On odd meshes
    // the low face cuts the central cell, so its image is the next cell.
    int mirror = -1;    // -1 periodic, 0 even octant, 1 odd octant
};

struct AngularRule {
    int n;
    double const *data;    // (z, radius, weight) per latitude, then (cos, sin) per azimuth
};

AngularRule angularRule(int rank);

// Successful GPU transport steps or DG derivatives on this calling thread,
// excluding rejected fits.
std::size_t radiationSteps() noexcept;

// Input and output point at the first interior cell. For an octant, the host
// has one halo cell on each side. They may coincide for a resident evolution.
// A false return leaves output untouched for the CPU's full closure solver.
bool radiationTransport(int rank, RadiationGrid grid, void const *input, void *output,
    int steps, double courant, double damping, double faceDepth, AngularRule rule);

namespace hydro {
template <int D>
struct Basis;
}

template <int D>
struct RadiationModes {
    static constexpr int modes = D == 3 ? 10 : 6;
    double value[D + 1][modes];
};

template <int D>
bool radiationDerivative(hydro::Basis<D> const &basis, RadiationModes<D> *cells, int width,
    int count, double scale, double depth);

#ifndef __CUDACC__
// The solver owns the stage storage and applies all source and limiter
// updates. Replace its transport increment only after every cell succeeds.
template <int D>
bool uniformM1(hydro::Basis<D> const &basis, auto const &input, auto &stage, int width,
    int count, double scale, double depth = 0) {
    using Cell = RadiationModes<D>;
    auto packed = std::make_unique_for_overwrite<Cell[]>(count);
    for (int i = 0; i < count; ++i) {
        for (int f = 0; f <= D; ++f) {
            for (int m = 0; m < Cell::modes; ++m) {
                packed[i].value[f][m] = input[f][m][i];
            }
        }
    }
    if (!radiationDerivative(basis, packed.get(), width, count, scale, depth)) {
        return false;
    }
    for (int i = 0; i < count; ++i) {
        for (int f = 0; f <= D; ++f) {
            for (int m = 0; m < Cell::modes; ++m) {
                stage[f][m][i] = packed[i].value[f][m];
            }
        }
    }
    return true;
}
#endif

}    // namespace astro_cuda
