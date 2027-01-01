#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "coord/magnetic.hpp"
#include "dg/dg_matrices.hpp"

namespace {

namespace ct = coord::magnetic;
namespace forest = coord::forest;
using Vec = coord::Point<3>;
using Leaf = forest::Leaf<3>;
using Chart = coord::Root<3>;
using Mesh = forest::Connectivity<3>;
using Rule = dg_detail::Rule<16, Quadrature::gaussLegendre>;
constexpr double eps = std::numeric_limits<double>::epsilon();
constexpr double dt = .25;

void require(bool ok, char const *why) {
    if (!ok) throw std::runtime_error(why);
}

Vec uniform(Vec) { return {1., -2., .5}; }
Vec potential(Vec p) {
    auto const [x, y, z] = p;
    return {.5 * z * z, .5 * x * x, .5 * y * y + x * y};
}
Vec curl(Vec p) {
    auto const [x, y, z] = p;
    return {x + y, z - y, x};
}
Vec updated(Vec p) {
    auto b = uniform(p);
    auto const c = curl(p);
    for (int i = 0; i < 3; ++i) b[i] -= dt * c[i];
    return b;
}

// Integrate the full side in its own chart, including coarse and peer
// sides. Neither the mortar mapping nor the edge list enters this oracle.
double reference(Chart const &root, Leaf const &leaf, int side, auto field) {
    auto const box = forest::bounds(leaf);
    double sum = 0.;
    coord::quadrature<2, Rule>([&](coord::Point<2> const &u, double w) {
        auto const p = coord::facePoint(root, box, side, u);
        auto const b = field(p.x);
        for (int d = 0; d < 3; ++d) sum += w * p.area[d] * b[d];
    });
    return sum;
}

void verify(ct::Topology const &mesh, std::span<Leaf const> leaves,
    std::span<Chart const> roots, std::span<double const> flux, auto field) {
    std::vector<std::array<double, 6>> bins(leaves.size());
    for (std::size_t f = 0; f < flux.size(); ++f) {
        auto const &m = mesh.faces()[f].tile;
        bins[m.owner][m.ownerFace] += flux[f];
        if (m.peer != ct::exterior) bins[m.peer][m.peerFace] -= flux[f];
    }
    std::vector<double> net(leaves.size());
    mesh.balance(flux, net);
    double maxDiv = 0., l1 = 0., volume = 0.;
    for (std::size_t i = 0; i < leaves.size(); ++i) {
        auto const &leaf = leaves[i];
        auto const &chart = roots[leaf.root];
        auto const box = forest::bounds(leaf);
        double sum = 0., scale = 0.;
        for (int side = 0; side < 6; ++side) {
            double const exact = reference(chart, leaf, side, field);
            double const area = coord::faceMeasure<Rule>(chart, box, side);
            require(std::abs(bins[i][side] - exact) <= 512 * eps * area,
                "CT signed face disagrees with physical integral");
            scale += area;
            sum += bins[i][side];
        }
        double const v = coord::cellMeasure<Rule>(chart, box);
        require(std::abs(sum - net[i]) <= 16 * eps * scale, "CT balance assembly");
        require(std::abs(sum) <= 256 * eps * scale, "CT divergence");
        maxDiv = std::max(maxDiv, std::abs(sum) / v);
        l1 += std::abs(sum);
        volume += v;
    }
    std::cout << " maxDiv=" << maxDiv << " L1=" << l1 / volume;
}

void check(Mesh const &mesh, std::vector<Leaf> const &leaves, auto chart, bool mixed) {
    std::vector<Chart> roots;
    for (forest::Index r = 0; r < mesh.roots(); ++r) roots.push_back(chart(r));
    ct::Topology const ctMesh(mesh, leaves);
    std::vector<double> flux(ctMesh.faces().size()), emf(ctMesh.edges().size()), net(leaves.size());
    // Each column of div(curl) must vanish exactly. A random aggregate
    // alone could conceal duplicated or unused edge unknowns.
    for (double &e : emf) {
        e = 1.;
        std::fill(flux.begin(), flux.end(), 0.);
        ctMesh.advance(flux, emf);
        ctMesh.balance(flux, net);
        require(std::ranges::any_of(flux, [](double x) { return x != 0.; }), "Unused CT edge");
        require(std::ranges::all_of(net, [](double x) { return x == 0.; }), "CT incidence defect");
        e = 0.;
    }

    for (std::size_t i = 0; i < emf.size(); ++i) {
        auto const &edge = ctMesh.edges()[i];
        emf[i] = edge.integral<Rule>(roots[edge.root], potential);
    }
    std::vector<double> initial(flux.size());
    int split = 0, seams = 0, turned = 0, negatives = 0;
    for (std::size_t f = 0; f < flux.size(); ++f) {
        auto const &face = ctMesh.faces()[f];
        auto const &m = face.tile;
        auto const &owner = leaves[m.owner];
        initial[f] = face.flux<Rule>(owner, roots[owner.root], uniform);
        flux[f] = face.circulation(emf);
        for (auto const &s : face.sides)
            split += std::max(s.first, s.last) - std::min(s.first, s.last) > 1;
        if (!m.rootSeam) continue;
        seams += m.tile >= 0;
        if (m.orientation == forest::Orientation<3>{}) continue;
        ++turned;
        auto wrong = face;
        std::swap(wrong.sides[0].first, wrong.sides[0].last);
        negatives += std::abs(wrong.circulation(emf) - flux[f]) > 1.e-6;
    }
    if (mixed) {
        require(split && seams >= 4, "Missing 2:1 seam or edge test");
        require(turned >= 3 && negatives >= 3, "Reversed edge did not change circulation");
    }
    std::cout << "leaves=" << leaves.size() << " faces=" << flux.size()
              << " edges=" << emf.size() << " split=" << split << " turns=" << turned;
    verify(ctMesh, leaves, roots, initial, uniform);
    verify(ctMesh, leaves, roots, flux, curl);
    for (auto &e : emf) e *= dt;
    ctMesh.advance(initial, emf);
    verify(ctMesh, leaves, roots, initial, updated);
    std::cout << '\n';
}

}    // namespace

int main() {
    auto const ball = [](unsigned i) { return Chart::ball(i, .5, 2.); };
    auto const mesh = forest::coreWedges<3>();
    std::array levels{1, 1, 1, 1, 1, 1, 1};
    check(mesh, forest::uniform<3>(levels), ball, false);
    levels[2] = levels[5] = 2;
    check(mesh, forest::uniform<3>(levels), ball, true);
    check(forest::polar<3>(), forest::uniform<3>(std::array{1}),
        [](unsigned i) { return Chart::annulus(i, .5, 2., -1., 1.); }, false);
    Mesh wrong(2);
    wrong.connect({0, 1}, {1, 0}, {{-1, 2}});
    try {
        ct::Topology const invalid(wrong, forest::uniform<3>(std::array{1, 1}));
    } catch (std::invalid_argument const &) {
        return 0;
    }
    throw std::runtime_error("CT accepted a seam with equal outward orientation");
}
