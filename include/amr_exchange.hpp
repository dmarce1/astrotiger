// Index the active cells once per regrid. All boxes use global level indices.
#pragma once

#include <array>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_layout.hpp"

namespace amr {

enum class TimeStepping { synchronized, subcycle };

struct Cell {
    int patch;
    int index;
};

template <size_t D = 2>
constexpr auto parent(std::array<int, D> x) {
    for (int& i : x) {
        // An odd negative ghost belongs to the lower parent.
        i >>= 1;
    }
    return x;
}

// Child bit d selects the upper half in axis d. Face quadrants omit the
// normal bit and retain the same order for the remaining tangential bits.
template <size_t D = 2>
constexpr int childIndex(std::array<int, D> const& x) {
    int result = 0;
    for (size_t d = 0; d < D; ++d) {
        result |= (x[d] & 1) << d;
    }
    return result;
}

template <size_t D = 2>
constexpr auto childPoint(std::array<int, D> x, int child) {
    for (size_t d = 0; d < D; ++d) {
        x[d] = 2 * x[d] + ((child >> d) & 1);
    }
    return x;
}

// Limiter ghosts represent full volumes, so restriction uses all 2^D
// children. A face needs just the 2^(D-1) children touching that face.
template <int D>
struct GhostD {
    PointD<D> point;
    std::array<Cell, 1 << D> donors{};
    int child = -1;    // Which subcell to take when the donor is coarser.
    int count = 1;
};

struct Interface {
    Cell left;
    Cell right;
    int axis;
    int half;    // Tangential half or quadrant, or -1 for equal widths.
};

template <int D>
struct ExchangePlanD {
    static_assert(D >= 1 && D <= 3);
    using Ghost = GhostD<D>;
    using Point = PointD<D>;
    using Layout = std::vector<PatchBox<D>>;

    struct Halo {
        std::array<std::vector<Ghost>, D> faces;
        std::vector<Ghost> corners;    // Includes edge ghosts in 3D.
    };
    std::vector<Halo> halos;
    std::vector<Interface> interfaces;

    LayoutIndex<D> index;

    Cell locate(Layout const& layout, int level, Point x) const {
        int const p = index.locate(layout, level, x);
        auto const& [l, box] = layout[p];
        int const delta = l - level;
        for (int& i : x) {
            i = delta >= 0 ? i << delta : i >> -delta;
        }
        return {p, int(box.flatten(x))};
    }

    ExchangePlanD() = default;

    ExchangePlanD(Layout const& layout, int width)
      : ExchangePlanD(layout, width, validateLayout(layout, width)) {}

    // First-order transport needs only the positive faces, with no limiter halos.
    ExchangePlanD(Layout const& layout, int width, LayoutIndex<D> lookup, bool keepHalos = true,
        bool keepCorners = true)
      : halos(keepHalos ? layout.size() : 0)
      , index(std::move(lookup)) {
        for (int p = 0; p < int(layout.size()); ++p) {
            auto const& [level, box] = layout[p];
            layout_detail::checkPatchSize(box);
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
                int const q = g.donors[0].patch;
                auto const& donor = layout[q];
                if (std::abs(donor.level - level) > 1) {
                    throw std::invalid_argument("AMR exchange requires 2:1 balance");
                }
                if (donor.level < level) {
                    g.child = childIndex(x);
                } else if (donor.level > level) {
                    g.count = 1 << D;
                    // Generated patches keep sibling cells together. A custom
                    // partition can split the siblings across several patches.
                    for (int c = 1; c < g.count; ++c) {
                        auto const child = childPoint(x, c);
                        if (donor.box.contains(child)) {
                            g.donors[c] = {q, int(donor.box.flatten(child))};
                        } else {
                            auto const cell = locate(layout, level + 1, child);
                            if (layout[cell.patch].level != level + 1) {
                                throw std::invalid_argument(
                                    "AMR ghost requires one properly nested level");
                            }
                            g.donors[c] = cell;
                        }
                    }
                }
                return g;
            };
            for (int d = 0; d < D; ++d) {
                if (keepHalos) {
                    halos[p].faces[d].reserve(2 * box.volume() / box.span(d));
                }
                int const lower = (1 << d) - 1;
                for (int sign : {-1, 1}) {
                    if (!keepHalos && sign < 0) {
                        continue;
                    }
                    int const edge = sign < 0 ? box.lowerBound(d) - 1 : box.upperBound(d);
                    forEach(box.slice(d, edge), [&](Point x) {
                        auto const g = ghost(x);
                        if (keepHalos) {
                            halos[p].faces[d].push_back(g);
                        }
                        if (sign > 0) {
                            // Only the positive side owns the solve, even across a periodic seam.
                            --x[d];
                            Cell const left{p, int(box.flatten(x))};
                            if (g.count > 1) {
                                for (int half = 0; half < (1 << (D - 1)); ++half) {
                                    int const c = (half & lower) | ((half & ~lower) << 1);
                                    interfaces.push_back({left, g.donors[c], d, half});
                                }
                            } else {
                                int const half = g.child < 0 ?
                                    -1 :
                                    (g.child & lower) | ((g.child >> 1) & ~lower);
                                interfaces.push_back({left, g.donors[0], d, half});
                            }
                        }
                    });
                }
            }
            if (!keepHalos || !keepCorners) {
                continue;
            }
            // Enumerate disjoint exterior edges and corners without traversing
            // the interior. Their values are needed for entropy synchronization.
            auto& corners = halos[p].corners;
            size_t count = box.pad(1).volume() - box.volume();
            for (auto const& faces : halos[p].faces) {
                count -= faces.size();
            }
            corners.reserve(count);
            forEach(Region<D>(-1, 2), [&](Point const& direction) {
                int outside = 0;
                auto strip = box;
                for (int d = 0; d < D; ++d) {
                    if (direction[d]) {
                        ++outside;
                        strip = strip.slice(
                            d, direction[d] < 0 ? box.lowerBound(d) - 1 : box.upperBound(d));
                    }
                }
                if (outside >= 2) {
                    forEach(strip, [&](Point const& x) { corners.push_back(ghost(x)); });
                }
            });
        }
    }
};

using Ghost = GhostD<2>;
using ExchangePlan = ExchangePlanD<2>;

}    // namespace amr
