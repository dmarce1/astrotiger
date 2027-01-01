// Physical point ownership on one static, verified generation of a mapped forest.
#pragma once

#include <algorithm>
#include <cmath>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

#include "coord/forest_geometry.hpp"

namespace coord::particle {

template <int D>
struct Location {
    RootId root;
    forest::Index leaf;    // Flat index within this generation, independent of locality.
    Point<D> local;        // Leaf coordinates in [-1,1].
};

template <int D>
class Locator {
    static_assert(Root<D>::version == 1);
    static constexpr double tolerance = geometry_detail::tolerance;
    using Leaf = forest::Leaf<D>;

    struct Box {
        Point<D> lo, hi;

        explicit Box(Root<D> const &root) {
            Point<D> q;
            q.fill(-1);
            lo = hi = root.map(q).x;
            auto const extend = [&](Point<D> const &p) {
                auto const x = root.map(p).x;
                for (int d = 0; d < D; ++d) {
                    lo[d] = std::min(lo[d], x[d]);
                    hi[d] = std::max(hi[d], x[d]);
                }
            };
            q.fill(1);
            extend(q);
            if constexpr (D > 1) {
                if (root.kind() == Chart::annulus) {
                    // Both angle endpoints are on the positive x ray.
                    double const radius = hi[0];
                    lo[0] = lo[1] = -radius;
                    hi[1] = radius;
                } else if (root.kind() == Chart::wedge || root.kind() == Chart::shell) {
                    // Maximal normal at the outer pole. Each tangential extremum
                    // has just one nonzero tangent. Corners bound the inner normal.
                    q = {1.};
                    extend(q);
                    for (int i = 1; i < D; ++i) {
                        q[i] = -1;
                        extend(q);
                        q[i] = 1;
                        extend(q);
                        q[i] = 0;
                    }
                }
            }
            for (int d = 0; d < D; ++d) {
                double const pad = 4 * tolerance * std::max(std::abs(lo[d]), std::abs(hi[d]));
                lo[d] -= pad;
                hi[d] += pad;
            }
        }

        bool contains(Point<D> const &x) const {
            for (int d = 0; d < D; ++d)
                if (!(lo[d] <= x[d] && x[d] <= hi[d])) return false;
            return true;
        }
    };

    std::span<Root<D> const> roots_;
    std::span<Leaf const> leaves_;
    forest::detail::Lookup<D> lookup_;
    std::vector<Box> boxes_;
    double zLow_ = 0, period_ = 0;

    // Only the closed annular angle and a common, untwisted axial period
    // have a canonical representative here. Reject other periodic layouts.
    void checkLinks(forest::Connectivity<D> const &mesh, Root<D> const &root) {
        RootId const r = root.id();
        bool const polar = root.kind() == Chart::annulus;
        for (int d = 0; d < D; ++d) {
            auto const &lower = mesh.link({r, 2 * d});
            auto const &upper = mesh.link({r, 2 * d + 1});
            bool const paired = lower.kind == forest::Kind::periodic;
            if (paired != (upper.kind == forest::Kind::periodic) ||
                (paired && (lower.peer != forest::RootFace{r, 2 * d + 1} ||
                               lower.orientation != forest::Orientation<D>{})))
                throw std::invalid_argument("Expected opposite periodic faces of one root");
            if (polar && d == 1) {
                if (!paired || lower.shift != Point<D>{})
                    throw std::invalid_argument("Expected a closed annular angle");
                continue;
            }
            if constexpr (D == 3) {
                if (d == 2) {
                    if (r && paired != (period_ > 0))
                        throw std::invalid_argument("Inconsistent axial periodicity");
                    if (!paired) continue;
                    double const lo = root.map({0, 0, -1}).x[2];
                    double const hi = root.map({0, 0, 1}).x[2];
                    double const length = lower.shift[2];
                    if (!(length > 0) || lower.shift[0] || lower.shift[1] ||
                        std::abs(hi - lo - length) > tolerance * length ||
                        (r && (lo != zLow_ || length != period_)))
                        throw std::invalid_argument("Expected a common axial translation");
                    zLow_ = lo;
                    period_ = length;
                    continue;
                }
            }
            if (paired) throw std::invalid_argument("Unsupported particle periodicity");
        }
    }

    Location<D> owner(RootId r, Point<D> q) const {
        // Bias only the integer key. All dyadic subdivisions are planes of
        // the finest lattice, so this resolves hanging and corner ties too.
        constexpr int n = 1 << forest::maxLevel;
        Leaf key{r, forest::maxLevel, {}};
        for (int d = 0; d < D; ++d)
            key.lower[d] = std::min(n - 1, int((q[d] + tolerance + 1) * (n / 2)));
        auto const index = lookup_.locate(key);
        auto const &leaf = leaves_[index];
        int const scale = 1 << leaf.level;
        for (int d = 0; d < D; ++d) {
            double const center = (2 * leaf.lower[d] + 1 - scale) / double(scale);
            double const t = (q[d] - center) * scale;
            q[d] = std::abs(t) >= 1 - tolerance * scale ? std::copysign(1., t) : t;
        }
        return {r, index, q};
    }

public:
    // The ordered roots and leaves must remain alive and unchanged.
    Locator(forest::Connectivity<D> const &mesh, std::span<Root<D> const> roots,
        std::span<Leaf const> leaves)
      : roots_(roots)
      , leaves_(leaves)
      , lookup_(mesh.roots(), leaves) {
        if (roots.size() != mesh.roots()) throw std::invalid_argument("Wrong root count");
        boxes_.reserve(roots.size());
        for (auto const &root : roots) {
            if (root.id() != boxes_.size()) throw std::invalid_argument("Unordered root maps");
            checkLinks(mesh, root);
            boxes_.emplace_back(root);
        }
    }

    // Use the same periodic representative for stored positions and ownership.
    void wrap(Point<D> &x) const {
        if constexpr (D == 3) {
            if (period_ > 0) {
                double const dz = x[2] - zLow_;
                if (dz < 0 || dz >= period_) {
                    double const offset = std::fmod(dz, period_);
                    x[2] = zLow_ + (offset < 0 ? period_ + offset : offset);
                }
                if (x[2] - zLow_ >= (1 - 0.5 * tolerance) * period_) x[2] = zLow_;
            }
        }
    }

    [[nodiscard]] std::optional<Location<D>> locate(Point<D> x) const {
        wrap(x);
        for (auto const &root : roots_) {
            if (!boxes_[root.id()].contains(x)) continue;
            auto q = inverse(root, Bounds<D>{}, x);
            if (!q) continue;
            if constexpr (D > 1) {
                if (root.kind() == Chart::annulus && (*q)[1] >= 1 - tolerance) (*q)[1] = -1;
            }
            return owner(root.id(), *q);
        }
        return std::nullopt;
    }
};

}    // namespace coord::particle
