// Index the active cells once per regrid. All boxes use global level indices.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_layout.hpp"

namespace amr {

enum class TimeStepping { synchronized, subcycle, patch };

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

// Keep the usual single donor inline. The other children of a restricted
// volume share one buffer per patch. Store a padded cell index, including
// exterior faces, so WENO and dual energy can address it directly.
template <int D>
struct GhostD {
    Cell first{};
    std::uint32_t slot = 0;
    std::uint32_t group = 0;
    int child = -1;    // Which subcell to take when the donor is coarser.
    int count = 1;

    PointD<D> point(Region<D> const& padded) const {
        PointD<D> x;
        auto i = slot;
        for (int d = D - 1; d > 0; --d) {
            auto const n = std::uint32_t(padded.span(d));
            x[d] = padded.lowerBound(d) + int(i % n);
            i /= n;
        }
        x[0] = padded.lowerBound(0) + int(i);
        return x;
    }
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
        std::vector<Cell> extra;

        // All restrictions in a patch have the same number of children.
        // Index the group, not the individual cells, to keep large ratios safe.
        Cell& donor(Ghost& g, int i) {
            return i ? extra[size_t(g.group) * (g.count - 1) + i - 1] : g.first;
        }
        Cell const& donor(Ghost const& g, int i) const {
            return i ? extra[size_t(g.group) * (g.count - 1) + i - 1] : g.first;
        }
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
        Halo scratch;
        for (int p = 0; p < int(layout.size()); ++p) {
            auto const& [level, box] = layout[p];
            layout_detail::checkPatchSize(box);
            auto& halo = keepHalos ? halos[p] : scratch;
            auto const padded = keepHalos ? box.pad(1) : box;
            if (keepHalos && !std::in_range<std::uint32_t>(padded.volume() - 1))
                throw std::overflow_error("Padded AMR patch exceeds ghost index range");
            // At most one group per exterior slot, strictly fewer than
            // the padded volume since each patch has at least one cell.
            std::uint32_t groups = 0;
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
                Ghost g{locate(layout, level, x)};
                if (keepHalos) g.slot = std::uint32_t(padded.flatten(point));
                int const q = g.first.patch;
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
                    if (keepHalos)
                        g.group = groups++;
                    else
                        halo.extra.clear();
                    for (int c = 1; c < g.count; ++c) {
                        int const id = keepHalos ? c : c % lower + (c / lower) * (r * lower);
                        auto const child = childPoint(x, id);
                        if (donor.box.contains(child)) {
                            halo.extra.push_back({q, int(donor.box.flatten(child))});
                        } else {
                            auto const cell = locate(layout, level + 1, child);
                            if (layout[cell.patch].level != level + 1) {
                                throw std::invalid_argument(
                                    "AMR ghost requires one properly nested level");
                            }
                            halo.extra.push_back(cell);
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
                                halo.faces[d].push_back({inside, std::uint32_t(padded.flatten(x))});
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
                            if (layout[g.first.patch].level > level) {
                                for (int half = 0; half < refinementPower(D - 1); ++half) {
                                    int const c = keepHalos ? half % lower + (half / lower) * (r * lower) : half;
                                    interfaces.push_back({left, halo.donor(g, c), d, half});
                                }
                            } else {
                                int const half = g.child < 0 ?
                                    -1 :
                                    g.child % lower + (g.child / (r * lower)) * lower;
                                interfaces.push_back({left, g.first, d, half});
                            }
                        }
                        if (keepHalos) halos[p].faces[d].push_back(std::move(g));
                    });
                }
            }
            if (!keepHalos || !keepCorners) {
                if (keepHalos) halo.extra.shrink_to_fit();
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
            halo.extra.shrink_to_fit();
        }
    }
};

using Ghost = GhostD<2>;
using ExchangePlan = ExchangePlanD<2>;

}    // namespace amr
