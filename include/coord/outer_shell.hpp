// Concentric six-wedge layers, optionally enclosing a filled ball.
#pragma once

#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include "coord/forest.hpp"
#include "coord/geometry_charts.hpp"
#include "coord/outer.hpp"

namespace coord::outer {

struct ShellForest {
    forest::Connectivity<3> mesh;
    std::vector<Root<3>> roots;
};

// Roots are in radial order, then in the frame order of coreWedges<3>().
// Omitting coreHalfWidth leaves the matching sphere as an inner boundary.
inline ShellForest shells(
    FiniteShell const &grading, int layers, std::optional<double> coreHalfWidth = std::nullopt) {
    using forest::Index;
    Index const prefix = coreHalfWidth ? 7 : 0;
    if (layers <= 0 || Index(layers) > (std::numeric_limits<Index>::max() - prefix) / 6) {
        throw std::invalid_argument("Invalid shell layer count");
    }
    Index const count = prefix + 6 * Index(layers);
    ShellForest domain{forest::Connectivity<3>(count), {}};
    domain.roots.reserve(count);
    auto const pattern = forest::coreWedges<3>();
    double inner = grading.sample(0).radius;
    if (coreHalfWidth) {
        for (Index id = 0; id < prefix; ++id)
            domain.roots.push_back(Root<3>::ball(id, *coreHalfWidth, inner));
        for (int f = 0; f < 6; ++f) {
            auto const &link = pattern.link({0, f});
            domain.mesh.connect({0, f}, link.peer, link.orientation);
        }
    }
    for (int i = 1; i <= layers; ++i) {
        double const outer = grading.sample(double(i) / layers).radius;
        for (int w = 1; w <= 6; ++w)
            domain.roots.push_back(Root<3>::shell(Index(domain.roots.size()), inner, outer, w));
        inner = outer;
    }

    // Reuse the integer angular orientations even across a flip of the other tangent.
    Index const first = coreHalfWidth ? 1 : 0;
    for (Index base = first; base < count; base += 6) {
        for (Index w = 1; w <= 6; ++w) {
            Index const id = base + (w - 1);
            if (base != first)
                domain.mesh.connect({id - 6, 1}, {id, 0});
            for (int f = 2; f < 6; ++f) {
                auto const &link = pattern.link({w, f});
                if (w < link.peer.root)
                    domain.mesh.connect(
                        {id, f}, {base + (link.peer.root - 1), link.peer.face}, link.orientation);
            }
        }
    }
    return domain;
}

}    // namespace coord::outer
