// Synchronized driver view of owner-resident AMR fields.
#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

#include "amr_hydro.hpp"
#include "amr_launch.hpp"
#include "amr_ownership.hpp"

namespace problems {

template <class Base>
class ResidentMesh {
    using Result = amr::distributed::Result;
    int width_, levels_, block_;
    amr::LayoutMode mode_;
    amr::distributed::MeshToken key_ = 0;
    mutable std::size_t peak_ = 0;

public:
    using Owner = Base;
    static constexpr bool isSrhd = Base::isSrhd;
    using Fields = Base::Fields;
    using State = Base::State;
    using Layout = Base::Layout;
    static constexpr int dimensions = Base::dimensions, order = Base::order;

    ResidentMesh(int width, int levels, amr::LayoutMode mode, int block,
        Options::Grid::Omega const &, cosmology::ScaleFactor const & = {})
      : width_(width), levels_(levels), block_(block), mode_(mode) {}
    ResidentMesh(ResidentMesh const &) = delete;
    ResidentMesh &operator=(ResidentMesh const &) = delete;
    ~ResidentMesh();

    int baseWidth() const { return width_; }
    int maxLevel() const { return levels_; }
    int blockSize() const { return block_; }
    auto layoutMode() const { return mode_; }
    auto const &omega() const { return getOptions().grid.omega; }
    auto const &scale() const { return getOptions().grid.scale; }
    auto frame(double time) const { return AmrFrame(time, getOptions().grid); }
    std::size_t size() const;
    std::size_t cells() const;
    amr::PatchBox<dimensions> const &region(std::size_t p) const;
    int speciesCount() const;
    Fields const &state(std::size_t p) const;
    std::span<double const> species(std::size_t p) const;
    std::span<double const> speciesModes(std::size_t p) const;

    amr::distributed::MeshStamp stamp() const;
    void beginGasRead(Layout const &layout, int count);
    void acceptGas(std::size_t p, Fields const &fields, species::Block const *composition);
    void finishGasRead(bool advancing);
    void cancelGasRead() noexcept;
    void create();
    void initialize(double length);
    using Totals = std::array<double, dimensions + 2>;
    Totals totals() const;
    double densityError(double time) const;
    Result advance(double time, double end, int cycles, double length, double constant, bool binding);
    bool adapt(double threshold, Result *refresh = nullptr, double time = 0,
        double length = 0, double constant = 0);
    void report() const;

private:
    struct Patch {
        std::size_t index;
        Fields fields;
        species::Field composition;
    };
    mutable std::optional<Patch> cache_;
    void fetch(std::size_t p) const;
};

namespace mixed {
void installPlanes(int width, std::size_t first, std::size_t end, std::vector<double> &gas);
}

}    // namespace problems
