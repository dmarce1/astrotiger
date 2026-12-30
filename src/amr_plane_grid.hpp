// Rectangular block forests and area-matched FV faces, as in Stone et al.
// (2020), sections 2–3, doi:10.3847/1538-4365/ab929b. One synchronization
// time for both levels, so no flux register or temporal interpolation.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_distribution.hpp"
#include "amr_partition.hpp"
#include "options.hpp"

namespace problems::plane::adaptive {

namespace d = amr::distributed;
using Box2 = amr::Region<2>;
using Layout = std::vector<amr::PatchBox<2>>;
using Point = amr::PointD<2>;

// The native loop sweeps x fastest. Use this ordering also for the
// interface donor ids. Partition compacts imports in donor order.
inline int offset(Box2 const &box, Point const &x) {
    return (x[1] - box.lowerBound(1)) * int(box.span(0)) + x[0] - box.lowerBound(0);
}

// Intersect base tiles with a unit tag on the impulse, the beam crossing
// or the absorber. A threshold above one selects a uniform control.
// Fractions are in twentieths, to avoid rounding a tangency onto a tile.
inline Box2 footprint(int nx, int ny, bool line, bool crossing) {
    auto const &a = getOptions().amr;
    if (a.threshold > 1) return {};
    int const b = a.blockSize;
    auto const lo = [b](int n) { return n / (20 * b) * b; };
    auto const hi = [b](int n) { return (n + 20 * b - 1) / (20 * b) * b; };
    int const x = line ? 8 : crossing ? 4 : 7;
    int const y = line ? 8 : 6;
    return {{lo(x * nx), crossing ? 0 : lo(y * ny)},
        {hi((20 - x) * nx), crossing ? hi(y * nx) : std::min(ny, hi((20 - y) * ny))}};
}

// Use a separate Morton cut in each unit square of the tall crossing
// domain. Otherwise the inlet and the whole illuminated refined region
// can reside on a single site while its peers evolve vacuum.
struct Grid {
    Layout layout;
    std::vector<std::size_t> owners;
    int finest = 0;
    std::size_t cells = 0;

    Grid(int nx, int ny, bool line, bool crossing) {
        auto const &a = getOptions().amr;
        int const b = a.blockSize;
        if (nx < 4 || nx > 256 || b < 2 || b % 2 || nx % b || a.ratio != 2 || a.levels != 1 ||
            (a.layout != "octree" && a.layout != "patch"))
            throw std::invalid_argument("Invalid planar radiation AMR grid");
        auto const cut = footprint(nx, ny, line, crossing);
        finest = !cut.empty();
        for (int j = 0; j < ny; j += nx) {
            int const top = std::min(j + nx, ny);
            Box2 const slab({0, j}, {nx, top});
            Layout blocks;
            if (a.layout == "patch") {
                if (slab.intersects(cut) && !cut.empty()) {
                    for (auto const &box : amr::subtract(slab, cut)) blocks.push_back({0, box});
                    blocks.push_back({1, amr::refine(cut)});
                } else {
                    blocks.push_back({0, slab});
                }
            } else {
                for (int y = j; y < top; y += b) {
                    int const h = std::min(b, top - y);
                    for (int x = 0; x < nx; x += b) {
                        Box2 const box({x, y}, {x + b, y + h});
                        if (cut.contains(Point{x, y})) {
                            // Clip the last y tile before dividing it. The shadow
                            // problem rounds ny once on the base mesh only.
                            for (int yy : {2 * y, 2 * y + h})
                                for (int xx : {2 * x, 2 * x + b})
                                    blocks.push_back({1, Box2({xx, yy}, {xx + b, yy + h})});
                        } else {
                            blocks.push_back({0, box});
                        }
                    }
                }
            }
            auto sites = d::partition(blocks, 1, d::sites(), false);
            for (auto const &patch : blocks) cells += patch.box.volume();
            layout.insert(layout.end(), blocks.begin(), blocks.end());
            owners.insert(owners.end(), sites.begin(), sites.end());
        }
    }
};

// Enumerate positive exterior faces only. A coarse face has exactly two
// fine neighbors in 2D. Coordinates are in the true rectangular domain,
// including the x-periodic seam for crossing beams.
inline amr::ExchangePlanD<2> interfaces(Grid const &grid, int nx, int ny, bool crossing) {
    auto const &layout = grid.layout;
    auto const &owner = grid.owners;
    amr::ExchangePlanD<2> plan;
    std::vector<Box2> boxes;
    boxes.reserve(layout.size());
    for (auto const &[l, box] : layout) boxes.push_back(l ? box : amr::refine(box));
    amr::LayoutIndex<2> const index(boxes, 1);
    auto const rank = d::rank();
    for (int p = 0; p < int(layout.size()); ++p) {
        auto const &[l, box] = layout[p];
        for (int axis : {0, 1}) {
            int const edge = box.upperBound(axis);
            bool const end = edge == ((axis ? ny : nx) << l);
            if (end && (axis || !crossing)) continue;
            forEach(box.slice(axis, edge - 1), [&](Point x) {
                amr::Cell const left{p, offset(box, x)};
                x[axis] = end ? 0 : edge;
                int const q = index.locate(layout, l, x);
                auto const append = [&](int r, Point const &y, int half) {
                    if (owner[p] == rank || owner[r] == rank)
                        plan.interfaces.push_back({left, {r, offset(layout[r].box, y)}, axis, half});
                };
                if (layout[q].level == l) append(q, x, -1);
                else if (l) append(q, amr::parent(x), x[1 - axis] % 2);
                else {
                    Point y{2 * x[0], 2 * x[1]};
                    append(q, y, 0);
                    ++y[1 - axis];
                    append(index.locate(layout, 1, y), y, 1);
                }
            });
        }
    }
    return plan;
}

}    // namespace problems::plane::adaptive
