// Adapter between integer mortars and the analytic geometry contract.
#pragma once

#include <cassert>

#include "coord/forest.hpp"
#include "coord/geometry.hpp"

namespace coord::forest {

template <int D>
Bounds<D> bounds(Leaf<D> const &leaf) {
    double const h = 2. / (1 << leaf.level);
    Point<D> lo, hi;
    for (int d = 0; d < D; ++d) {
        lo[d] = h * leaf.lower[d] - 1.;
        hi[d] = lo[d] + h;
    }
    return {lo, hi};
}

// Use this single unweighted outward area for flux and its negative for
// the peer. u is always in the canonical tile frame, even on the fine side.
template <int D>
FacePoint<D> ownerPoint(Mortar<D> const &m, Leaf<D> const &leaf, Root<D> const &root,
    Point<D - 1> const &u) {
    assert(leaf.root == root.id());
    auto point = facePoint(root, bounds(leaf), m.ownerFace, m.ownerCoordinates(u));
    if (m.tile >= 0)
        for (double &a : point.area) a *= m.ownerScale();
    return point;
}

// Independent evaluation for chart validation. Never average two metrics.
template <int D>
FacePoint<D> peerPoint(Mortar<D> const &m, Leaf<D> const &leaf, Root<D> const &root,
    Point<D - 1> const &u) {
    assert(leaf.root == root.id());
    return facePoint(root, bounds(leaf), m.peerFace, m.orientation.apply(u));
}

}    // namespace coord::forest
