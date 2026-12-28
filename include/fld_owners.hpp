// Synchronized CPU gray diffusion on a fixed composite layout. One
// instance per HPX owner, retained across multiple driver intervals.
#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <span>

#include "fld_amr.hpp"

namespace fld {

struct GrayMedium {
    double absorption, scattering;
    double density, molecularWeight, gamma, lightRatio;
};

struct GrayBatch {
    Result diffusion;
    std::size_t updates = 0, materialSolves = 0;
    std::size_t haloBytes = 0, haloPackets = 0;
};

class GrayOwner {
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    // Called only for owned cells, with level coordinates. The two
    // entries are radiation energy density and material internal energy.
    using Initial = std::function<std::array<double, 2>(int, amr::PointD<3> const &)>;
    GrayOwner(Layout const &layout, int width, double length, GrayMedium medium,
        Initial const &initial, Options options = {});
    ~GrayOwner();

    // Invoke on all sites with identical coefficients and interval.
    // Commit one full diffusion + material step at a time. Rejection
    // leaves all sites at the previous common accepted time.
    GrayBatch advance(double dt, int steps);
    double time() const;
    std::size_t steps() const;
    std::size_t cells() const;
    long double localEnergy() const;
    // Owned patches in layout order, box.flatten order within each patch.
    std::span<double const> values() const;
};

}    // namespace fld
