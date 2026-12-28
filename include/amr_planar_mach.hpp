// Woodward & Colella (1984), sec. IVc, doi:10.1016/0021-9991(84)90142-6.
// A 4 x 1 physical box, extruded periodically in z for the volume test.
#pragma once

#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_exchange.hpp"
#include "literature_hydro.hpp"
#include "options.hpp"

namespace amr::physical {

template <int D>
inline constexpr Topology<D> machTopology = [] {
    static_assert(D == 2 || D == 3);
    Topology<D> t;
    t.physical[0] = t.physical[1] = true;
    return t;
}();

// Rectangular forests of blocks as in Stone et al. (2020), sec. 2.1,
// doi:10.3847/1538-4365/ab929b. Our fixed mask covers the initial shock,
// entirely in the first unit square, with the same tags at every depth.
template <int D>
auto machLayout(int w) {
    auto const& a = getOptions().amr;
    int const b = a.blockSize;
    if (w < 4 || w > (D == 2 ? 64 : 32) || b < 2 || b % 2 || w % b ||
        a.levels < 0 || a.levels > 1 || a.ratio != 2)
        throw std::invalid_argument("Invalid double Mach hierarchy");
    std::vector<std::vector<PointD<D>>> tags(a.levels);
    if (a.levels) {
        using problems::literature_hydro::machFront;
        forEach(Region<D>(w / b), [&](auto x) {
            for (int& i : x) i *= b;
            if (double(x[0]) / w <= machFront(double(x[1] + b) / w, 0) &&
                double(x[0] + b) / w >= machFront(double(x[1]) / w, 0))
                tags[0].push_back(x);
        });
    }
    auto result = makeLayout<D>(w, std::move(tags), LayoutMode::octree, b, machTopology<D>);
    auto const coarse = makeLayout<D>(w, {}, LayoutMode::octree, b, machTopology<D>);
    result.reserve(result.size() + 3 * coarse.size());
    for (int slab = 1; slab < 4; ++slab)
        for (auto const& patch : coarse) result.push_back({0, patch.box.shift(0, slab * w)});
    return result;
}

// The square/cubic planner already handles subfaces within each unit box.
// Join the three internal x cuts before partitioning. The block on the
// right of each cut is always coarse. No volume halos or padded cells.
template <int D>
ExchangePlanD<D> machPlan(std::vector<PatchBox<D>> const& layout, int w, Topology<D> faces) {
    int const levels = getOptions().amr.levels;
    if (w < 4 || w > (D == 2 ? 64 : 32) || faces.physical != machTopology<D>.physical ||
        levels < 0 || levels > 1 || refinementRatio() != 2)
        throw std::invalid_argument("Invalid double Mach domain");
    ExchangePlanD<D> result;
    int begin = 0, end = 0;
    for (int slab = 0; slab < 4; ++slab) {
        int const previous = begin;
        begin = end;
        std::vector<PatchBox<D>> local;
        while (end < int(layout.size())) {
            auto const& [level, box] = layout[end];
            if (level < 0 || level > levels || (slab && level))
                throw std::invalid_argument("Invalid double Mach refinement");
            int const n = w << level;
            if (box.lowerBound(0) >= (slab + 1) * n) break;
            local.push_back({level, box.shift(0, -slab * n)});
            ++end;
        }
        ExchangePlanD<D> plan(local, w, validateLayout(local, w, levels, faces), false, false);
        for (int p = previous; p < begin; ++p) {
            auto const& [level, box] = layout[p];
            int const edge = slab * (w << level);
            if (box.upperBound(0) != edge) continue;
            forEach(box.slice(0, edge - 1), [&](auto x) {
                Cell const left{p, int(box.flatten(x))};
                x[0] = 0;
                auto right = plan.locate(local, level, x);
                right.patch += begin;
                result.interfaces.push_back({left, right, 0, level ? childIndex(x) / 2 : -1});
            });
        }
        for (auto f : plan.interfaces) {
            f.left.patch += begin;
            f.right.patch += begin;
            result.interfaces.push_back(f);
        }
    }
    if (end != int(layout.size())) throw std::invalid_argument("Extra double Mach blocks");
    return result;
}

}    // namespace amr::physical
