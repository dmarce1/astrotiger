// Active Q3 elements, indexed in the same order as the AMR exchange plan.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include "amr_exchange.hpp"
#include "nodal_hydro.hpp"

namespace nodal::adaptive {

inline constexpr int order = 4;
using Gas = EulerState<double, 2>;
using Cell = std::array<Gas, order * order>;
using Face = std::array<Gas, order>;
using Plan = amr::ExchangePlanD<2>;
using Layout = Plan::Layout;

struct Mesh {
    Layout layout;
    std::vector<std::size_t> offset;
    std::vector<Cell> state;
    Plan plan;

    Mesh(int width, Layout boxes)
      : layout(std::move(boxes))
      , offset(layout.size() + 1)
      , plan(layout, width, amr::validateLayout(layout, width), false, false) {
        for (std::size_t p = 0; p < layout.size(); ++p)
            offset[p + 1] = offset[p] + layout[p].box.volume();
        state.resize(offset.back());
    }

    std::size_t index(amr::Cell c) const {
        return offset[c.patch] + c.index;
    }
};

inline Gas mean(Cell const &u) {
    auto const &w = detail::Line<order>::weights;
    Gas result;
    for (int i = 0; i < order; ++i)
        for (int j = 0; j < order; ++j)
            result += (0.25 * w[i] * w[j]) * u[order * i + j];
    return result;
}

inline bool admissible(Gas const &u) {
    for (double value : u)
        if (!std::isfinite(value)) return false;
    return u.getDensity() > 0 && u.getTau() > 0 && u.energyResidual(1 / u.getDensity()) > 0;
}

}    // namespace nodal::adaptive
