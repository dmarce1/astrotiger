// Console-side checkpoint stream for the independent, unit-cube M1 mesh.
#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "amr_ownership.hpp"
#include "amr_radiation.hpp"

namespace amr::distributed {

using LightMesh = Radiation<RadiationState<double, 3>>;

// On each locality only, between coordinated HPX phases. A stale key or
// unfinished read cannot expose the coefficients to a coupled source solve.
LightMesh &lightMesh(MeshToken key);

class ResidentLight {
    int width_, levels_, block_;
    LayoutMode mode_;
    bool subcycle_;
    MeshToken token_ = 0;
    bool ready_ = false;
    std::size_t patch_ = 0, first_ = 0;

public:
    using Layout = std::vector<PatchBox<3>>;
    static constexpr std::size_t maxCells = 4096;
    static constexpr std::size_t fields = 4;

    ResidentLight(int width, int levels, LayoutMode mode, int block, bool subcycle);
    ResidentLight(ResidentLight const &) = delete;
    ResidentLight &operator=(ResidentLight const &) = delete;
    ~ResidentLight();

    int baseWidth() const { return width_; }
    int maxLevel() const { return levels_; }
    int blockSize() const { return block_; }
    LayoutMode layoutMode() const { return mode_; }
    MeshToken key() const { return ready_ ? token_ : 0; }
    MeshStamp stamp() const;
    std::size_t size() const;
    PatchBox<3> const &region(std::size_t p) const;
    std::size_t owner(std::size_t p) const;

    // Stream exactly once in patch order and then box.flatten order.
    // firstCell counts cells, each slab stores Hx, Hy, Hz, Er per cell.
    void beginLightRead(Layout const &layout);
    void acceptLight(std::size_t p, std::size_t firstCell, std::span<double const> values);
    void finishLightRead();
    // The enclosing joint reader can still discard a finished light mesh
    // if a later gas or metadata check fails. Closing twice is a no-op.
    void cancelLightRead() noexcept;
    void fetchLight(std::size_t p, std::size_t firstCell, std::span<double> values) const;
};

}    // namespace amr::distributed
