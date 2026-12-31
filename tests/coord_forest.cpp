#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include "coord/forest.hpp"

namespace {

using namespace coord::forest;

void check(bool ok) {
    if (!ok) throw std::runtime_error("Forest topology check failed");
}

void reject(auto const &work) {
    try {
        work();
    } catch (std::invalid_argument const &) {
        return;
    }
    throw std::runtime_error("Invalid forest accepted");
}

template <int D>
void coverage(Connectivity<D> const &mesh, std::vector<Leaf<D>> const &leaves,
    auto const &inspect) {
    constexpr unsigned full = (1u << (1 << (D - 1))) - 1;
    std::vector<std::array<unsigned, 2 * D>> used(leaves.size());
    auto const mark = [&](Index i, int f, int tile) {
        auto &mask = used.at(i).at(f);
        if (tile < 0) {
            check(!mask);
            mask = full;
        } else {
            check(mask == (1u << tile) - 1);    // No skips, duplicates or reorderings.
            mask |= 1u << tile;
        }
    };
    plan(mesh, leaves, [&](Mortar<D> const &m) {
        check(m.tile < 0 ? (m.owner < m.peer || (m.owner == m.peer && m.ownerFace < m.peerFace))
                         : leaves[m.owner].level + 1 == leaves[m.peer].level);
        mark(m.owner, m.ownerFace, m.tile);
        mark(m.peer, m.peerFace, -1);
        inspect(m);
    }, [&](Index i, RootFace f) {
        check(f.root == leaves[i].root && mesh.link(f).kind == Kind::physical);
        check(leaves[i].lower[f.face / 2] == (f.face % 2 ? (1 << leaves[i].level) - 1 : 0));
        mark(i, f.face, -1);
    });
    for (auto const &faces : used)
        for (unsigned mask : faces) check(mask == full);
}

template <int D>
void orientations() {
    for (int f = 0; f < 2 * D; ++f) {
        for (int g = 0; g < 2 * D; ++g) {
            for (int code = 0; code < (D == 3 ? 8 : 2); ++code) {
                Orientation<D> o;
                if constexpr (D == 3)
                    if (code & 4) std::swap(o.axis[0], o.axis[1]);
                for (int j = 0; j < D - 1; ++j)
                    if ((code >> j) & 1) o.axis[j] *= -1;
                Connectivity<D> mesh(2);
                mesh.connect({0, f}, {1, g}, o);
                auto const &back = mesh.link({1, g});
                check(back.peer == RootFace{0, f} && back.orientation.inverse() == o);
                for (auto levels : {std::array{1, 1}, std::array{1, 2}, std::array{2, 1}}) {
                    auto const leaves = uniform<D>(levels);
                    std::size_t seams = 0;
                    coverage(mesh, leaves, [&](Mortar<D> const &m) {
                        if (!m.rootSeam) return;
                        ++seams;
                        bool const reverse = levels[0] > levels[1];
                        auto const &a = leaves[m.owner], &b = leaves[m.peer];
                        check(a.root == unsigned(reverse) && b.root != a.root);
                        check(m.ownerFace == (reverse ? g : f) && m.peerFace == (reverse ? f : g));
                        check(a.lower[m.ownerFace / 2] == m.ownerFace % 2);
                        int const n = 1 << b.level;
                        check(b.lower[m.peerFace / 2] == m.peerFace % 2 * (n - 1));
                        check((m.tile >= 0) == (n == 4));
                        // Compare on the finest common lattice using the original
                        // forward transform even when root one owns the tiles.
                        for (int j = 0; j < D - 1; ++j) {
                            int const s = D == 3 && (code & 4) ? 1 - j : j;
                            int const u = reverse ? j : s, v = reverse ? s : j;
                            int k = a.lower[u + (u >= m.ownerFace / 2)];
                            if (n == 4) k = 2 * k + ((m.tile >> u) & 1);
                            int const l = b.lower[v + (v >= m.peerFace / 2)];
                            check(((code >> j) & 1) ? k + l == n - 1 : k == l);
                        }
                    });
                    check(seams == 1u << ((D - 1) * std::max(levels[0], levels[1])));
                }
            }
        }
    }
}

template <int D>
void corners(int radial, int expected) {
    auto const mesh = coreWedges<D>(radial);
    int seams = 0;
    coverage(mesh, uniform<D>(std::vector<int>(mesh.roots())), [&](auto const &) { ++seams; });
    check(seams == expected);
    for (int c = 0; c < 1 << D; ++c) {
        for (int d = -1; d < D; ++d) {
            Entity const seed{0, c, d < 0 ? c : c ^ (1 << d)};
            auto const group = mesh.incident(seed);
            check(group.size() == unsigned(1 + radial - (d >= 0 && d < radial)));
            for (auto other : group) {
                auto const peers = mesh.incident(other);
                check(std::is_permutation(group.begin(), group.end(), peers.begin(), peers.end()));
                std::swap(other.first, other.last);
                auto const reversed = mesh.incident(other);
                check(std::find(reversed.begin(), reversed.end(), Entity{0, seed.last, seed.first})
                    != reversed.end());
            }
        }
    }
}

void mixed() {
    Connectivity<2> cart;
    auto const root = uniform<2>(std::array{0});
    check(root[0].box() == Box<2, int>(1));
    coverage(cart, root, [](auto const &) { check(false); });
    auto const leaves = uniform<2>(std::array{1});
    auto refine = [](auto input, int i) {
        auto const parent = input.at(i);
        input.erase(input.begin() + i);
        for (int j = 3; j >= 0; --j) input.insert(input.begin() + i, parent.child(j));
        return input;
    };
    auto const split = refine(leaves, 1);
    auto const deep = refine(split, 2);    // Far lower-right child away from both coarse faces.
    coverage(cart, deep, [](auto const &) {});
    reject([&] { coverage(cart, refine(split, 1), [](auto const &) {}); });
    auto broken = leaves;
    std::swap(broken[1], broken[2]);
    reject([&] { coverage(cart, broken, [](auto const &) {}); });
    broken[1] = broken[2];
    reject([&] { coverage(cart, broken, [](auto const &) {}); });
    broken = leaves;
    broken.pop_back();
    reject([&] { coverage(cart, broken, [](auto const &) {}); });
    reject([&] { uniform<3>(std::array{15}); });
    reject([&] { uniform<2>(std::array{-1}); });
    reject([&] { cart.connect({0, 0}, {0, 0}); });
    reject([&] { cart.periodic({0, 0}, {0, 1}, {std::numeric_limits<double>::infinity(), 0.}); });
    reject([&] { Connectivity<3>().connect({0, 0}, {0, 1}, {{-2, 2}}); });
    reject([&] { cart.connect({0, 0}, {0, 1}, {{0}}); });
    cart.periodic({0, 0}, {0, 1}, {3., 0.});
    cart.periodic({0, 2}, {0, 3}, {0., 4.});
    check(cart.link({0, 1}).shift[0] == -3. && cart.incident({0, 0, 0}).size() == 4);
    reject([&] { cart.connect({0, 0}, {0, 1}); });
    coverage(cart, root, [](auto const &m) { check(m.rootSeam && m.owner == m.peer); });
    coverage(cart, split, [](auto const &) {});
    auto const angle = polar<2>();
    check(angle.link({0, 2}).kind == Kind::periodic && angle.link({0, 2}).shift[0] == 0.);
    coverage(angle, split, [](auto const &) {});
    Connectivity<1> line(2);
    line.connect({0, 1}, {1, 0});
    coverage(line, uniform<1>(std::array{1, 2}), [](auto const &m) {
        if (m.rootSeam) check(m.tile == 0 && m.ownerScale() == 1.);
    });
}

}    // namespace

int main() {
    orientations<2>();
    orientations<3>();
    corners<2>(2, 8);
    corners<3>(2, 8);
    corners<3>(3, 18);
    mixed();
}
