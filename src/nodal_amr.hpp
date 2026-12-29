// Active Q3 elements, indexed in the same order as the AMR exchange plan.
#pragma once

#include <algorithm>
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

    std::vector<std::size_t> owners;
    std::size_t rank;
    int first = 0, last = 0, regridOffset = 0;
    unsigned matching = 0, mixed = 0;

    Mesh(int width, Layout boxes, std::vector<std::size_t> partition = {}, std::size_t site = 0)
      : layout(std::move(boxes))
      , offset(layout.size() + 1)
      , plan(layout, width, amr::validateLayout(layout, width), false, false)
      , owners(std::move(partition))
      , rank(site) {
        first = layout.front().level;
        for (std::size_t p = 0; p < layout.size(); ++p) {
            first = std::min(first, layout[p].level);
            last = std::max(last, layout[p].level);
            offset[p + 1] = offset[p] + (owns(p) ? layout[p].box.volume() : 0);
        }
        state.resize(offset.back());
        if (owners.empty()) return;
        // Compute global participation before pruning the local face list.
        // Even idle sites must agree about which exchanges can be skipped.
        std::erase_if(plan.interfaces, [&](amr::Interface f) {
            auto const l = f.left.patch, r = f.right.patch;
            if (owner(l) != owner(r)) {
                int const level = std::min(layout[l].level, layout[r].level);
                (f.half < 0 ? matching : mixed) |= 1u << level;
            }
            return !owns(l) && !owns(r);
        });
    }

    std::size_t owner(std::size_t p) const { return owners.empty() ? 0 : owners[p]; }
    bool owns(std::size_t p) const { return owner(p) == rank; }

    int steps(int level, bool subcycle) const {
        return subcycle ? amr::refinementPower(level - first) : 1;
    }
    int fineSteps(bool subcycle) const { return steps(last, subcycle); }

    std::size_t updates(bool subcycle) const {
        std::size_t n = 0;
        for (auto const &p : layout)
            n += std::size_t(p.box.volume()) * steps(p.level, subcycle);
        return n;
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
