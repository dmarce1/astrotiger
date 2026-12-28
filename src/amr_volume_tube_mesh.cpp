#include <cstddef>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "amr_partition.hpp"
#include "amr_volume_tube_mesh.hpp"

namespace amr::volume_tube {

Layout layout(int width, std::string_view name) {
    auto const& a = getOptions().amr;
    int const b = a.blockSize;
    if (width < 4 || a.levels < 0 || a.levels > 1 || a.ratio != 2 ||
        !fitsHierarchy<3>(width, a.levels, 128) || b < 2 || b % 2 || width % b)
        throw std::invalid_argument("Invalid 3D FV tube hierarchy");

    // As in the line solver, seed the cut cell or both neighbors at an
    // aligned discontinuity. Extrude whole tiles, not individual cells.
    std::vector<std::vector<PointD<3>>> tags(a.levels);
    int last = -1;
    auto const slab = [&](int i) {
        if (!a.levels || i / b == last) return;
        last = i / b;
        for (int j = 0; j < width; j += b)
            for (int k = 0; k < width; k += b)
                tags.front().push_back({i, j, k});
    };
    auto const jump = [&](int numerator, int denominator) {
        int const n = width * numerator;
        slab((n - 1) / denominator);
        if (n % denominator == 0) slab(n / denominator);
    };
    if (name == "double_rarefaction_3d") jump(1, 2);
    else if (name == "shu_osher_3d") jump(1, 10);
    else if (name == "interacting_blasts_3d") {
        jump(1, 10);
        jump(9, 10);
    } else if (name == "leblanc_3d") jump(1, 3);
    else if (name == "noh_wall_3d") slab(0);
    else throw std::invalid_argument("Unknown 3D FV tube");
    return makeLayout<3>(width, std::move(tags), LayoutMode::octree, b, topology);
}

template <class State>
Mesh<State>::Mesh(int n, Layout patches)
  : width(n)
  , layout(std::move(patches))
  , plan(layout, n, validateLayout(layout, n, getOptions().amr.levels, topology), false, false)
  , part(layout, plan, distributed::partition(layout, getOptions().amr.levels, distributed::sites(), false)) {
    // No adaptation or coordinate lookups after building the interface list.
    plan.index = {};
    plan.interfaces.shrink_to_fit();
    cells = field();
}

template <class State>
auto Mesh<State>::field() const -> Field {
    Field result(layout.size());
    for (std::size_t p = 0; p < layout.size(); ++p)
        result[p].resize(part.owns(p) ? layout[p].box.volume() : part.interfaceCount(p));
    return result;
}

template <class State>
PointD<3> Mesh<State>::point(Cell c) const {
    auto const& box = layout.at(c.patch).box;
    if (!part.owns(c.patch) || c.index < 0 || c.index >= int(box.volume()))
        throw std::out_of_range("Expected an owned 3D FV tube cell");
    int const ny = int(box.span(1)), nz = int(box.span(2));
    return {box.lowerBound(0) + c.index / (ny * nz),
        box.lowerBound(1) + c.index / nz % ny, box.lowerBound(2) + c.index % nz};
}

// Positive faces only. Partition deduplicates all subfaces and directions
// before packing a single contiguous buffer per peer in donor order.
template <class State>
void Mesh<State>::exchange() {
    if (distributed::sites() == 1) return;
    part.halos<distributed::HaloStencil::interfaces>(0, layout, State::fieldCount(), 0,
        [&](Cell c, bool, auto const& transfer) {
            for (double& v : cells[c.patch][c.index]) transfer(v);
        });
}

template <class State>
void Mesh<State>::exchangeEnergy(Field& field) {
    if (distributed::sites() == 1) return;
    part.halos<distributed::HaloStencil::interfaces>(0, layout, 1, 0,
        [&](Cell c, bool, auto const& transfer) { transfer(field[c.patch][c.index][4]); });
}

template struct Mesh<problems::literature_hydro::VolumeAir>;
template struct Mesh<problems::literature_hydro::VolumeMonatomic>;

}    // namespace amr::volume_tube
