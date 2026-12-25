// Index the active cells once per regrid. All boxes use global level indices.
#pragma once

#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "amr_layout.hpp"

namespace amr {

struct Cell {
    int patch;
    int index;
};

using Point = Region<2>::Point;

inline Point parent(Point x) {
    return {x[0] / 2, x[1] / 2};
}

inline int childIndex(Point x) {
    return (x[0] & 1) | ((x[1] & 1) << 1);
}

inline Point childPoint(Point x, int child) {
    return {2 * x[0] + (child & 1), 2 * x[1] + (child >> 1)};
}

// A limiter ghost represents the receiving cell's full volume. A mortar
// covers only the touching face, so it needs just two of the four fine donors.
struct Ghost {
    Point point;
    std::array<Cell, 4> donors{};
    int child = -1;    // Which subcell to take when the donor is coarser.
    int count = 1;
};

struct Interface {
    Cell left;
    Cell right;
    int axis;
    int half;    // Tangential half of the coarse face, or -1 for equal widths.
};

struct ExchangePlan {
    struct Halo {
        std::array<std::vector<Ghost>, 2> faces;
        std::vector<Ghost> corners;
    };
    std::vector<Halo> halos;
    std::vector<Interface> interfaces;

    // Find the cell containing the lower corner of a requested volume.
    static Cell locate(std::vector<PatchBox<2>> const& layout, int level, Point x) {
        for (int p = 0; p < int(layout.size()); ++p) {
            auto const& [l, box] = layout[p];
            int const delta = l - level;
            Point const y = delta >= 0 ? Point{x[0] << delta, x[1] << delta} :
                                         Point{x[0] >> -delta, x[1] >> -delta};
            if (box.contains(y)) {
                return {p, int(box.flatten(y))};
            }
        }
        throw std::logic_error("Missing AMR cell");
    }

    ExchangePlan() = default;

    ExchangePlan(std::vector<PatchBox<2>> const& layout, int width)
      : halos(layout.size()) {
        for (int p = 0; p < int(layout.size()); ++p) {
            auto const& [level, box] = layout[p];
            int const n = width << level;
            auto const ghost = [&](Point point) {
                Point x = point;
                for (int& i : x) {
                    if (i < 0) {
                        i += n;
                    } else if (i >= n) {
                        i -= n;
                    }
                }
                Ghost g{point};
                g.donors[0] = locate(layout, level, x);
                int const source = layout[g.donors[0].patch].level;
                if (source < level) {
                    g.child = childIndex(x);
                } else if (source > level) {
                    g.count = 4;
                    for (int c = 0; c < 4; ++c) {
                        auto const cell = locate(layout, level + 1, childPoint(x, c));
                        if (layout[cell.patch].level != level + 1) {
                            throw std::invalid_argument(
                                "AMR ghost requires one properly nested level");
                        }
                        g.donors[c] = cell;
                    }
                }
                return g;
            };
            for (int d = 0; d < 2; ++d) {
                auto& faces = halos[p].faces[d];
                faces.reserve(2 * box.span(1 - d));
                for (int sign : {-1, 1}) {
                    int const edge = sign < 0 ? box.lowerBound(d) - 1 : box.upperBound(d);
                    forEach(box.slice(d, edge), [&](Point x) {
                        auto const g = ghost(x);
                        faces.push_back(g);
                        if (sign > 0) {
                            // Only the positive side owns the solve, even across a periodic seam.
                            --x[d];
                            Cell const left{p, int(box.flatten(x))};
                            if (g.count == 4) {
                                for (int half = 0; half < 2; ++half) {
                                    interfaces.push_back(
                                        {left, g.donors[half << (1 - d)], d, half});
                                }
                            } else {
                                int const half = g.child < 0 ? -1 : (x[1 - d] & 1);
                                interfaces.push_back({left, g.donors[0], d, half});
                            }
                        }
                    });
                }
            }
            for (int x : {box.lowerBound(0) - 1, box.upperBound(0)}) {
                for (int y : {box.lowerBound(1) - 1, box.upperBound(1)}) {
                    halos[p].corners.push_back(ghost({x, y}));
                }
            }
        }
    }
};

}    // namespace amr
