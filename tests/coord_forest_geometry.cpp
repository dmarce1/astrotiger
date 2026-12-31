#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "coord/forest_geometry.hpp"

namespace {

using namespace coord;
using namespace coord::forest;

void close(double x, double y, double scale) {
    if (!(std::abs(x - y) <= 128 * std::numeric_limits<double>::epsilon() * scale))
        throw std::runtime_error("Mapped forest seam mismatch");
}

template <int D>
void compare(Connectivity<D> const &mesh, auto const &make, std::vector<Leaf<D>> const &leaves) {
    std::vector<Root<D>> roots;
    for (Index r = 0; r < mesh.roots(); ++r) roots.push_back(make(r));
    plan(mesh, leaves, [&](Mortar<D> const &m) {
        auto const &a = leaves[m.owner], &b = leaves[m.peer];
        Point<D> shift{};
        if (m.rootSeam) shift = mesh.link({a.root, m.ownerFace}).shift;
        // Three-point Gauss plus endpoints to check shared corners and edges.
        constexpr std::array nodes{-1., -0.7745966692414834, 0., 0.7745966692414834, 1.};
        for (int k = 0; k < (D == 3 ? 25 : D == 2 ? 5 : 1); ++k) {
            Point<D - 1> u{};
            if constexpr (D > 1) u[0] = nodes[k % 5];
            if constexpr (D > 2) u[1] = nodes[k / 5];
            auto const x = ownerPoint(m, a, roots[a.root], u);
            auto const y = peerPoint(m, b, roots[b.root], u);
            double scale = 0.;
            for (double component : x.area) scale = std::max(scale, std::abs(component));
            if (!(scale > 0.)) throw std::runtime_error("Degenerate regular seam");
            for (int d = 0; d < D; ++d) {
                close(x.x[d] + shift[d], y.x[d], 4.);
                close(x.area[d], -y.area[d], scale);
            }
        }
    }, [](Index, RootFace) {});
}

template <int D>
void charts(Connectivity<D> const &mesh, auto const &make) {
    // Every inter-root connection has each side coarse in turn. Both
    // tangential tile ordering and positions must survive a root offset.
    std::vector<int> levels(mesh.roots(), 1);
    compare(mesh, make, uniform<D>(levels));
    for (int &level : levels) {
        level = 2;
        compare(mesh, make, uniform<D>(levels));
        level = 1;
    }
}

}    // namespace

int main() {
    charts(coreWedges<2>(), [](Index i) { return Root<2>::disk(i, .5, 2.); });
    charts(coreWedges<3>(2), [](Index i) { return Root<3>::cylinder(i, .5, 2., -.75, 1.5); });
    charts(coreWedges<3>(), [](Index i) { return Root<3>::ball(i, .5, 2.); });
    charts(polar<3>(), [](Index i) { return Root<3>::annulus(i, .5, 2., -.75, 1.5); });
    Connectivity<1> line;
    line.periodic({0, 0}, {0, 1}, {3.});
    charts(line, [](Index i) { return Root<1>::affine(i, {-1.}, {2.}); });
    Connectivity<2> square;
    square.periodic({0, 0}, {0, 1}, {1., 0.});
    square.periodic({0, 2}, {0, 3}, {0., 1.});
    for (int parent = 0; parent < 4; ++parent) {
        auto leaves = uniform<2>(std::array{1});
        auto const leaf = leaves[parent];
        leaves.erase(leaves.begin() + parent);
        for (int j = 3; j >= 0; --j) leaves.insert(leaves.begin() + parent, leaf.child(j));
        compare(polar<2>(), [](Index i) { return Root<2>::annulus(i, .5, 2.); }, leaves);
        compare(square, [](Index i) { return Root<2>::warp(i); }, leaves);
    }
}
