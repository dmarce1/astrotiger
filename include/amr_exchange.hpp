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
auto parent(std::array<int, D> x) {
    int const r = refinementRatio();
    for (int& i : x) {
        // Round toward negative infinity even for negative ghost coordinates.
        i = i < 0 ? -1 - ((-1 - i) / r) : i / r;
    }
    return x;
}

// Axis zero is the least significant base-r digit. Omit the normal digit
// when indexing the tangential subfaces.
template <size_t D = 2>
int childIndex(std::array<int, D> const& x) {
    int const r = refinementRatio();
    int result = 0;
    for (size_t d = D; d-- > 0;) {
        int const digit = x[d] % r;
        result = r * result + (digit < 0 ? digit + r : digit);
    }
    return result;
}

template <size_t D = 2>
auto childPoint(std::array<int, D> x, int child) {
    int const r = refinementRatio();
    for (int& i : x) {
        i = r * i + child % r;
        child /= r;
    }
    return x;
}

// The common same-level or coarse donor needs no allocation. Only a
// restricted volume needs the remaining r^D - 1 children.
struct GhostDonors {
    Cell first{};
    std::vector<Cell> others;

    Cell& operator[](int i) { return i ? others[i - 1] : first; }
    Cell const& operator[](int i) const { return i ? others[i - 1] : first; }
};

template <int D>
struct GhostD {
    PointD<D> point;
    GhostDonors donors{};
    int child = -1;    // Which subcell to take when the donor is coarser.
    int count = 1;
};

struct Interface {
    Cell left;
    Cell right;
    int axis;
    int half;    // Tangential subface index, or -1 for equal widths.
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

private:
    // Distributed owners may release the spatial index after planning.
    int width_ = 0;
    Topology<D> topology_{};

    int levelWidth(int level) const {
        int const scale = refinementPower(level);
        if (width_ <= 0 || width_ > std::numeric_limits<int>::max() / scale) {
            throw std::invalid_argument("Invalid AMR exchange width or level");
        }
        return width_ * scale;
    }

public:
    // Bit 2*d (low) or 2*d+1 (high) for each physical face crossed by
    // this ghost. Apply the model's boundary data after level transfer.
    unsigned physicalFaces(int level, Point const& point) const {
        int const n = levelWidth(level);
        unsigned mask = 0;
        for (int d = 0; d < D; ++d) {
            if (topology_.physical[d] && (point[d] < 0 || point[d] >= n)) {
                mask |= 1u << (2 * d + (point[d] >= n));
            }
        }
        return mask;
    }

    // Call for each owned patch. Physical faces have one interior cell,
    // no peer and no stored interface, even on a flux-only plan.
    void forEachPhysicalFace(Layout const& layout, int patch, auto const& visit) const {
        auto const& [level, box] = layout.at(patch);
        int const n = levelWidth(level);
        for (int d = 0; d < D; ++d) {
            if (!topology_.physical[d]) {
                continue;
            }
            for (int sign : {-1, 1}) {
                int const edge = sign < 0 ? 0 : n - 1;
                if (sign < 0 ? box.lowerBound(d) == 0 : box.upperBound(d) == n) {
                    forEach(box.slice(d, edge), [&](Point const& x) {
                        visit(Cell{patch, int(box.flatten(x))}, d, sign);
                    });
                }
            }
        }
    }

    Cell locate(Layout const& layout, int level, Point x) const {
        int const p = index.locate(layout, level, x);
        auto const& [l, box] = layout[p];
        int const delta = l - level;
        if (delta) {
            int const scale = refinementPower(std::abs(delta));
            for (int& i : x) i = delta > 0 ? i * scale : i / scale;
        }
        return {p, int(box.flatten(x))};
    }

    ExchangePlanD() = default;

    ExchangePlanD(Layout const& layout, int width, Topology<D> topology = {})
      : ExchangePlanD(layout, width, validateLayout(layout, width, topology)) {}

    // First-order transport needs only the positive faces, with no limiter halos.
    ExchangePlanD(Layout const& layout, int width, LayoutIndex<D> lookup, bool keepHalos = true,
        bool keepCorners = true)
      : halos(keepHalos ? layout.size() : 0)
      , index(std::move(lookup))
      , width_(width)
      , topology_(index.topology()) {
        for (int p = 0; p < int(layout.size()); ++p) {
            auto const& [level, box] = layout[p];
            layout_detail::checkPatchSize(box);
            int const n = levelWidth(level);
            int const r = refinementRatio();
            auto const ghost = [&](Point point, int lower = 0) {
                Point x = point;
                for (int d = 0; d < D; ++d) {
                    if (!topology_.neighbor(d, x[d], n)) {
                        // Mirror one layer normally. Tangential coordinates
                        // may still cross a periodic seam or refinement cut.
                        x[d] = x[d] < 0 ? 0 : n - 1;
                    }
                }
                Ghost g{point};
                g.donors[0] = locate(layout, level, x);
                int const q = g.donors[0].patch;
                auto const& donor = layout[q];
                if (std::abs(donor.level - level) > 1) {
                    throw std::invalid_argument("AMR exchange requires one-level balance");
                }
                if (donor.level < level) {
                    g.child = childIndex(x);
                } else if (donor.level > level) {
                    // A flux-only plan visits the r^(D-1) touching children.
                    // A limiter also needs every child in the full volume.
                    g.count = refinementPower(keepHalos ? D : D - 1);
                    g.donors.others.resize(g.count - 1);
                    for (int c = 1; c < g.count; ++c) {
                        int const id = keepHalos ? c : c % lower + (c / lower) * (r * lower);
                        auto const child = childPoint(x, id);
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
                int const lower = refinementPower(d);
                for (int sign : {-1, 1}) {
                    if (!keepHalos && sign < 0) {
                        continue;
                    }
                    int const edge = sign < 0 ? box.lowerBound(d) - 1 : box.upperBound(d);
                    if (topology_.physical[d] && (edge < 0 || edge == n)) {
                        if (keepHalos) {
                            // Preserve face slots without looking up a remote donor.
                            forEach(box.slice(d, edge - sign), [&](Point x) {
                                Cell const inside{p, int(box.flatten(x))};
                                x[d] = edge;
                                Ghost g{x};
                                g.donors[0] = inside;
                                halos[p].faces[d].push_back(std::move(g));
                            });
                        }
                        continue;
                    }
                    forEach(box.slice(d, edge), [&](Point x) {
                        auto g = ghost(x, lower);
                        if (sign > 0) {
                            // Only the positive side owns the solve, even across a periodic seam.
                            --x[d];
                            Cell const left{p, int(box.flatten(x))};
                            if (layout[g.donors[0].patch].level > level) {
                                for (int half = 0; half < refinementPower(D - 1); ++half) {
                                    int const c = keepHalos ? half % lower + (half / lower) * (r * lower) : half;
                                    interfaces.push_back({left, g.donors[c], d, half});
                                }
                            } else {
                                int const half = g.child < 0 ?
                                    -1 :
                                    g.child % lower + (g.child / (r * lower)) * lower;
                                interfaces.push_back({left, g.donors[0], d, half});
                            }
                        }
                        if (keepHalos) halos[p].faces[d].push_back(std::move(g));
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
