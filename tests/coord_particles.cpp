// Static physical samples only. No time stepping, deposition or migration.
#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <iostream>
#include <limits>
#include <source_location>
#include <span>
#include <stdexcept>
#include <vector>

#include "coord/particle.hpp"

namespace {

using coord::Point;
using coord::Root;
using coord::RootId;
using coord::forest::Connectivity;
using coord::forest::Leaf;
using coord::forest::uniform;
using coord::particle::Locator;

void require(bool ok, std::source_location where = std::source_location::current()) {
    if (!ok) {
        std::cerr << where.file_name() << '(' << where.line() << ") " << where.function_name() << '\n';
        throw std::runtime_error("Unexpected particle ownership");
    }
}

void reject(auto const &construct) {
    try {
        construct();
    } catch (std::invalid_argument const &) {
        return;
    }
    require(false);
}

template <int D>
void verify(Locator<D> const &locator, auto const &roots, auto const &leaves, Point<D> x,
    RootId expected, std::source_location where = std::source_location::current()) {
    auto const hit = locator.locate(x);
    require(hit && hit->root == expected && hit->leaf < leaves.size(), where);
    auto const &leaf = leaves[hit->leaf];
    require(leaf.root == expected, where);
    auto const y = coord::position(roots[expected], coord::forest::bounds(leaf), hit->local);
    for (int d = 0; d < D; ++d) {
        require(std::abs(hit->local[d]) <= 1, where);
        require(std::abs(y[d] - x[d]) <= 512 * std::numeric_limits<double>::epsilon() *
                std::max(1., std::abs(x[d])), where);
    }
}

template <int D>
void checkCenters(Locator<D> const &locator, auto const &roots, auto const &leaves) {
    for (unsigned i = 0; i < leaves.size(); ++i) {
        auto const &leaf = leaves[i];
        auto const x = coord::position(roots[leaf.root], coord::forest::bounds(leaf), {});
        auto const hit = locator.locate(x);
        require(hit && hit->leaf == i && hit->root == leaf.root);
        for (double t : hit->local) require(std::abs(t) < 1.e-12);
    }
}

void line() {
    Connectivity<1> const mesh;
    auto const roots = std::array{Root<1>::affine(0, {-1}, {1})};
    // A single chain of splits, down to the deepest supported level.
    constexpr int depth = coord::forest::maxLevel;
    std::vector<Leaf<1>> leaves{{0, depth, {0}}};
    for (int l = depth; l > 0; --l) leaves.push_back({0, l, {1}});
    Locator<1> const locator(mesh, roots, leaves);
    checkCenters(locator, roots, leaves);
    double const split = -1 + 2. / (1 << depth);
    require(locator.locate({split - 0x1p-40}).value().leaf == 0);
    for (double x : {split - 0x1p-48, split, split + 0x1p-48}) {
        auto const hit = locator.locate({x}).value();
        require(hit.leaf == 1 && hit.local[0] == -1);
    }
    require(locator.locate({-1}).value().leaf == 0);
    require(locator.locate({1}).value().leaf == depth);
    require(!locator.locate({1 + 0x1p-40}));
    require(!locator.locate({std::numeric_limits<double>::quiet_NaN()}));
    auto const stretched = std::array{Root<1>::stretch(0, -2, 4, .25)};
    auto const regular = uniform<1>(std::array{3});
    Locator<1> const nonlinear(mesh, stretched, regular);
    checkCenters(nonlinear, stretched, regular);
    require(nonlinear.locate({1.75}).value().leaf == 4);
}

void hanging() {
    auto const roots = std::array{Root<2>::affine(0, {-1, -1}, {1, 1})};
    auto leaves = uniform<2>(std::array{1});
    auto const first = leaves.front();
    leaves.erase(leaves.begin());
    for (int j = 3; j >= 0; --j) leaves.insert(leaves.begin(), first.child(j));
    Connectivity<2> const mesh;
    coord::forest::plan(mesh, leaves, [](auto const &) {}, [](auto, auto) {});
    Locator<2> const locator(mesh, roots, leaves);
    checkCenters(locator, roots, leaves);
    // T junction between two fine children and their coarse neighbor.
    require(locator.locate({-0x1p-32, -.5}).value().leaf == 3);
    require(locator.locate({0, -.5}).value().leaf == 4);
    require(locator.locate({0, 0}).value().leaf == 6);
    require(locator.locate({-.5, -.5}).value().leaf == 3);
    auto const warp = std::array{Root<2>::warp(0)};
    Locator<2> const warped(mesh, warp, leaves);
    checkCenters(warped, warp, leaves);
    require(warped.locate({.30, .25}).value().leaf == 3);
    require(warped.locate({.30 - 0x1p-32, .25}).value().leaf == 2);
    reject([&] { Locator<2>(mesh, {}, leaves); });
    reject([&] { Locator<2>(mesh, std::array{Root<2>::warp(1)}, leaves); });
    reject([&] { Locator<2>(mesh, roots, std::span(leaves).first(6)); });
}

void polar() {
    auto const mesh = coord::forest::polar<2>();
    auto const leaves = uniform<2>(std::array{2});
    auto const roots = std::array{Root<2>::annulus(0, .5, 2)};
    Locator<2> const locator(mesh, roots, leaves);
    checkCenters(locator, roots, leaves);
    for (double y : {0., -0., 0x1p-50, -0x1p-50}) {
        auto const hit = locator.locate({1, y}).value();
        require(leaves[hit.leaf].lower[1] == 0 && hit.local[1] == -1);
    }
    require(leaves[locator.locate({1, -0x1p-32}).value().leaf].lower[1] == 3);
    require(leaves[locator.locate({1, 0x1p-32}).value().leaf].lower[1] == 0);
    verify(locator, roots, leaves, {0, 2}, 0);
    verify(locator, roots, leaves, {-2, 0}, 0);
    verify(locator, roots, leaves, {0, -2}, 0);
    require(!locator.locate({.49, 0}));
    for (double inner : {0x1p-50, 1.e-10}) {
        auto const thin = std::array{Root<2>::annulus(0, inner, 1)};
        Locator<2> const hole(mesh, thin, leaves);
        require(!hole.locate({0, 0}) && !hole.locate({inner / 2, 0}));
        require(hole.locate({inner, 0}).has_value());
    }
    reject([&] { Locator<2>(Connectivity<2>{}, roots, leaves); });

    auto tube = coord::forest::polar<3>();
    tube.periodic({0, 4}, {0, 5}, {0, 0, 2.});
    auto const charts = std::array{Root<3>::annulus(0, .5, 2, -1, 1)};
    auto const cells = uniform<3>(std::array{1});
    Locator<3> const cylindrical(tube, charts, cells);
    checkCenters(cylindrical, charts, cells);
    auto const seam = cylindrical.locate({2, -0., 3}).value();
    require(seam.leaf == 1 && seam.local == Point<3>{1, -1, -1});
}

void disk() {
    std::vector<Root<2>> roots;
    for (RootId r = 0; r <= 4; ++r) roots.push_back(Root<2>::disk(r, .5, 2));
    auto const leaves = uniform<2>(std::array{1, 2, 1, 2, 1});
    auto const mesh = coord::forest::coreWedges<2>();
    Locator<2> const locator(mesh, roots, leaves);
    checkCenters(locator, roots, leaves);
    for (double x : {-1., 1.})
        for (double y : {-1., 1.}) {
            verify(locator, roots, leaves, {.5 * x, .5 * y}, 0);
            verify(locator, roots, leaves, {x, y}, x > 0 ? 1 : 2);
            verify(locator, roots, leaves, {x, y * (1 + 0x1p-32)}, y > 0 ? 3 : 4);
        }
    // Tangency to the curved internal surface s=1/2 on the +x axis.
    for (double t : {-0x1p-12, 0., 0x1p-12}) {
        auto const hit = locator.locate({1.25, t}).value();
        require(hit.root == 1 && leaves[hit.leaf].lower[0] == 2);
    }
    require(leaves[locator.locate({1.25 - 0x1p-32, 0}).value().leaf].lower[0] == 1);

    constexpr double a = 0x1p-50;
    std::vector<Root<2>> small;
    for (RootId r = 0; r <= 4; ++r) small.push_back(Root<2>::disk(r, a, 1));
    Locator<2> const tiny(mesh, small, leaves);
    require(tiny.locate({a, a}).value().root == 0);
    require(tiny.locate({2 * a, a}).value().root == 1);
}

void ball() {
    auto const mesh = coord::forest::coreWedges<3>();
    std::vector<Root<3>> roots;
    for (RootId r = 0; r <= 6; ++r) roots.push_back(Root<3>::ball(r, .5, 2));
    auto const leaves = uniform<3>(std::array{0, 1, 1, 1, 1, 1, 1});
    coord::forest::plan(mesh, leaves, [](auto const &) {}, [](auto, auto) {});
    Locator<3> const locator(mesh, roots, leaves);
    checkCenters(locator, roots, leaves);
    constexpr double h = 0x1p-32;
    for (double sign : {1., -1.})
        for (int i = -1; i <= 1; ++i) {
            double const x = .5 + sign * i * h;
            verify(locator, roots, leaves, {x, .125, .25}, x <= .5 ? 0 : 1);
            require(locator.locate({x, .125, .25}).value().leaf == (x <= .5 ? 0 : 1 + 6));
            // Off-axis straight track through the +x/+y seam.
            double const y = 1 + sign * i * h;
            verify(locator, roots, leaves, {1, y, .125}, y <= 1 ? 1 : 3);
        }
    for (double x : {-1., 1.})
        for (double y : {-1., 1.})
            for (double z : {-1., 1.}) {
                verify(locator, roots, leaves, {.5 * x, .5 * y, .5 * z}, 0);
                verify(locator, roots, leaves, {x, y, z}, x > 0 ? 1 : 2);
                verify(locator, roots, leaves, {x, y, z * (1 + h)}, z > 0 ? 5 : 6);
                verify(locator, roots, leaves, {x, y * (1 + h), z}, y > 0 ? 3 : 4);
            }
    for (int axis = 0; axis < 3; ++axis)
        for (double sign : {-1., 1.}) {
            Point<3> x{};
            x[axis] = 2 * sign;
            verify(locator, roots, leaves, x, 1 + 2 * axis + (sign < 0));
            x[axis] *= 1 + h;
            require(!locator.locate(x));
        }
}

void shells() {
    auto const leaves = uniform<3>(std::array{2});
    for (int frame = 1; frame <= 6; ++frame) {
        for (double inner : {0x1p-50, .75}) {
            auto const roots = std::array{Root<3>::shell(0, inner, 2, frame)};
            Locator<3> const locator(Connectivity<3>{}, roots, leaves);
            checkCenters(locator, roots, leaves);
            Point<3> x{};
            int const axis = (frame - 1) / 2;
            x[axis] = frame % 2 ? inner : -inner;
            verify(locator, roots, leaves, x, 0);
            x[axis] *= .5;
            require(!locator.locate(x));
            x[axis] = frame % 2 ? std::sqrt(2.) : -std::sqrt(2.);
            x[(axis + 1) % 3] = std::sqrt(2.);
            verify(locator, roots, leaves, x, 0);
        }
    }
}

void cylinder() {
    auto mesh = coord::forest::coreWedges<3>(2);
    std::vector<Root<3>> roots;
    for (RootId r = 0; r <= 4; ++r) roots.push_back(Root<3>::cylinder(r, .5, 2, -.75, 1.5));
    auto const leaves = uniform<3>(std::array{1, 2, 1, 2, 1});
    Locator<3> const finite(mesh, roots, leaves);
    require(!finite.locate({1, 1, 1.5 + 0x1p-32}));
    require(finite.locate({1, 1, 1.5}).value().local[2] == 1);
    mesh.periodic({0, 4}, {0, 5}, {0, 0, 2.25});
    reject([&] { Locator<3>(mesh, roots, leaves); });
    for (RootId r = 1; r <= 4; ++r) mesh.periodic({r, 4}, {r, 5}, {0, 0, 2.25});
    coord::forest::plan(mesh, leaves, [](auto const &) {}, [](auto, auto) {});
    Locator<3> const locator(mesh, roots, leaves);
    checkCenters(locator, roots, leaves);
    double maxError = 0;
    for (int k = -16; k <= 16; ++k) {
        double const z = -.75 + 2.25 * k;
        for (double dz : {-0x1p-32, 0., 0x1p-32, .75}) {
            auto const hit = locator.locate({1, 1, z + dz}).value();
            auto const &leaf = leaves[hit.leaf];
            require(hit.root == 1 && leaf.lower[2] == (dz < 0 ? 3 : dz < .5625 ? 0 : 1));
            auto const x = coord::position(roots[1], coord::forest::bounds(leaf), hit.local);
            require(std::abs(x[0] - 1) < 1.e-14 && std::abs(x[1] - 1) < 1.e-14);
            if (dz == 0) require(hit.local[2] == -1);
            double const expected = (dz < 0 ? 1.5 : -.75) + dz;
            maxError = std::max(maxError, std::abs(x[2] - expected));
        }
        for (double t : {-0x1p-12, 0., 0x1p-12}) {
            require(locator.locate({2, t, z}).has_value() == (t == 0));
            require(locator.locate({2 - 0x1p-24, t, z}).has_value());
        }
    }
    std::cout << "Maximum axial round-trip error " << maxError << '\n';
    require(maxError <= 8 * std::numeric_limits<double>::epsilon() * 2.25);
    Connectivity<3> bad;
    bad.periodic({0, 4}, {0, 5}, {0, 0, -2.25});
    reject([&] { Locator<3>(bad, std::span(roots).first(1), std::span(leaves).first(8)); });
}

}    // namespace

int main() {
    int failures = 0;
    for (auto check : {line, hanging, disk, ball, cylinder, polar, shells}) {
        try {
            check();
        } catch (std::exception const &error) {
            std::cerr << error.what() << '\n';
            ++failures;
        }
    }
    if (failures) return 1;
    std::cout << "Static particle ownership checks passed\n";
}
