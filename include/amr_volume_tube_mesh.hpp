// Synchronized FV1 on a fixed octree. Only x has physical boundaries.
#pragma once

#include <string_view>
#include <vector>

#include "amr_distribution.hpp"
#include "literature_hydro.hpp"

namespace amr::volume_tube {

using Layout = std::vector<PatchBox<3>>;
inline constexpr Topology<3> topology{{true, false, false}};

Layout layout(int width, std::string_view name);

template <class State>
struct Mesh {
    using Field = std::vector<std::vector<State>>;

    int width;
    Layout layout;
    ExchangePlanD<3> plan;
    distributed::Partition<3> part;
    Field cells;

    Mesh(int width, Layout layout);
    Field field() const;
    PointD<3> point(Cell owned) const;

    // Refresh compact remote interface slots, preserving all owned data.
    void exchange();
    void exchangeEnergy(Field& field);
};

}    // namespace amr::volume_tube
