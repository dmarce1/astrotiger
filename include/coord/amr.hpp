// Synchronized, one-generation adaptation on a fixed mapped forest.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "coord/forest_geometry.hpp"

namespace coord::adaptivity {

using forest::Index;
using forest::Leaf;

enum class Tag : std::int8_t { coarsen = -1, keep = 0, refine = 1 };

namespace detail {

    template <int D>
    bool same(Leaf<D> const &a, Leaf<D> const &b) {
        return a.root == b.root && a.level == b.level && a.lower == b.lower;
    }

    template <int D>
    Leaf<D> parent(Leaf<D> leaf) {
        --leaf.level;
        for (int &x : leaf.lower) x >>= 1;
        return leaf;
    }

    template <int D>
    bool siblings(auto const &leaf, Index first, Leaf<D> const &p) {
        for (int b = 0; b < 1 << D; ++b)
            if (!same(leaf(first + b), p.child(b))) return false;
        return true;
    }

    // An old mortar witnesses every new contact except those internal to a
    // split family. Raise only the lower target, withdrawing whole merges.
    template <int D, bool omitUnchanged = false>
    std::vector<Leaf<D>> balance(std::size_t n, auto const &leaf, std::span<Tag const> tags,
        auto const &faces, std::vector<std::int8_t> &level) {
        constexpr Index children = 1 << D;
        if (tags.size() != n || n > std::numeric_limits<Index>::max())
            throw std::invalid_argument("Invalid forest tag count");
        level.resize(n);
        for (Index i = 0; i < n;) {
            auto const &cell = leaf(i);
            int const l = cell.level;
            if (l < 0 || l > forest::maxLevel ||
                (tags[i] == Tag::refine && l == forest::maxLevel))
                throw std::invalid_argument("Invalid AMR level");
            if (tags[i] == Tag::coarsen && l && n - i >= children &&
                siblings<D>(leaf, i, parent(cell)) &&
                std::all_of(tags.begin() + i, tags.begin() + i + children,
                    [](Tag t) { return t == Tag::coarsen; })) {
                std::fill_n(level.begin() + i, children, l - 1);
                i += children;
            } else {
                if (tags[i] != Tag::coarsen && tags[i] != Tag::keep && tags[i] != Tag::refine)
                    throw std::invalid_argument("Invalid forest tag");
                level[i] = l + (tags[i] == Tag::refine);
                ++i;
            }
        }

        bool changed;
        do {
            changed = false;
            faces([&](forest::Mortar<D> const &m) {
                Index i = m.owner, j = m.peer;
                if (level[i] > level[j]) std::swap(i, j);
                if (level[j] - level[i] <= 1) return;
                auto const &low = leaf(i);
                if (level[i] < low.level) {
                    Index bits = 0;
                    for (int d = 0; d < D; ++d) bits |= (low.lower[d] & 1) << d;
                    std::fill_n(level.begin() + (i - bits), children, low.level);
                }
                level[i] = level[j] - 1;
                changed = true;
            });
        } while (changed);

        std::size_t count = 0;
        bool any = false;
        for (Index i = 0; i < n;) {
            int const diff = level[i] - leaf(i).level;
            any |= diff != 0;
            count += diff > 0 ? children : 1;
            i += diff < 0 ? children : 1;
        }
        if (omitUnchanged && !any) return {};
        if (count > std::numeric_limits<Index>::max())
            throw std::overflow_error("Too many adapted leaves");
        std::vector<Leaf<D>> out;
        out.reserve(count);
        for (Index i = 0; i < n;) {
            auto const &cell = leaf(i);
            if (level[i] < cell.level) {
                out.push_back(parent(cell));
                i += children;
            } else {
                if (level[i] == cell.level) out.push_back(cell);
                else
                    for (Index b = 0; b < children; ++b) out.push_back(cell.child(b));
                ++i;
            }
        }
        return out;
    }

    template <int D>
    void families(std::size_t n, auto const &oldLeaf, std::size_t m, auto const &newLeaf,
        auto const &visit) {
        constexpr Index children = 1 << D;
        if (!n || n > std::numeric_limits<Index>::max() || m > std::numeric_limits<Index>::max())
            throw std::invalid_argument("Invalid AMR layout size");
        Index i = 0, j = 0;
        while (i < n && j < m) {
            auto const &a = oldLeaf(i);
            auto const &b = newLeaf(j);
            Index take = 1, put = 1;
            if (a.level < b.level && m - j >= children && siblings<D>(newLeaf, j, a)) {
                put = children;
            } else if (b.level < a.level && n - i >= children && siblings<D>(oldLeaf, i, b)) {
                take = children;
            } else if (!same(a, b)) {
                throw std::invalid_argument("Expected one complete dyadic generation");
            }
            visit(i, take, j, put);
            i += take;
            j += put;
        }
        if (i != n || j != m) throw std::invalid_argument("Unmatched AMR leaves");
    }

}    // namespace detail

template <int D>
std::vector<Leaf<D>> adapt(forest::Connectivity<D> const &mesh,
    std::type_identity_t<std::span<Leaf<D> const>> leaves, std::span<Tag const> tags) {
    std::vector<std::int8_t> level;
    return detail::balance<D>(leaves.size(), [&](Index i) -> auto const & { return leaves[i]; },
        tags, [&](auto const &visit) { forest::plan(mesh, leaves, visit, [](auto, auto) {}); },
        level);
}

// As with forest::plan, callback output is provisional until traversal succeeds.
// Both inputs are complete, validated Morton sequences.
template <int D>
void forEachFamily(std::span<Leaf<D> const> oldLeaves, std::span<Leaf<D> const> newLeaves,
    auto const &visit) {
    detail::families<D>(oldLeaves.size(), [&](Index i) -> auto const & { return oldLeaves[i]; },
        newLeaves.size(), [&](Index i) -> auto const & { return newLeaves[i]; }, visit);
}

template <class State>
struct Budget {
    State delta{}, limiterDelta{};
    double minTheta = 1;
    Index splits = 0, merges = 0, limited = 0;
};

template <class Field, class State>
struct Transfer {
    Field field;
    Budget<State> budget;
};

namespace detail {

    inline void check(double difference, double scale) {
        constexpr double tol = 1024 * std::numeric_limits<double>::epsilon();
        if (!(std::isfinite(scale) && std::abs(difference) <= tol * scale))
            throw std::domain_error("Nonconservative mapped family");
    }

    // Owner direction and tile count can change. Compare only the canonical
    // oriented root-face pairs of the two validated mortar lists.
    template <int D>
    void checkSeams(auto const &oldOp, auto const &next) {
        struct Seam {
            forest::RootFace peer{0, -1};
            forest::Orientation<D> orientation;
            bool seen = false;
        };
        std::vector<std::array<Seam, 2 * D>> seams(oldOp.leaf(oldOp.size() - 1).root + 1);
        auto const visit = [&](auto const &op, bool compare) {
            for (auto const &m : op.faces()) {
                if (!m.rootSeam) continue;
                forest::RootFace a{op.leaf(m.owner).root, m.ownerFace};
                forest::RootFace b{op.leaf(m.peer).root, m.peerFace};
                auto orientation = m.orientation;
                if (a.root > b.root || (a.root == b.root && a.face > b.face)) {
                    std::swap(a, b);
                    orientation = orientation.inverse();
                }
                auto &link = seams.at(a.root)[a.face];
                if (compare) {
                    if (link.peer != b || link.orientation != orientation)
                        throw std::invalid_argument("AMR changed a root seam");
                    link.seen = true;
                } else {
                    link = {b, orientation, false};
                }
            }
        };
        visit(oldOp, false);
        visit(next, true);
        for (auto const &root : seams)
            for (auto const &link : root)
                if (link.peer.face >= 0 && !link.seen)
                    throw std::invalid_argument("AMR dropped a root seam");
    }

    template <class State>
    void accumulate(State &sum, State &scale, auto const &policy, auto const &op,
        Index i, auto const &data, State const &q) {
        for (std::size_t f = 0; f < sum.size(); ++f) sum[f] += q[f];
        if constexpr (requires { policy.scale(op, i, data); }) {
            auto const s = policy.scale(op, i, data);
            for (std::size_t f = 0; f < sum.size(); ++f) scale[f] += s[f];
        } else {
            for (std::size_t f = 0; f < sum.size(); ++f) scale[f] += std::abs(q[f]);
        }
    }

}    // namespace detail

// The policy owns the method's moments and positivity operation. Validate
// every changed family separately so compensating errors cannot cancel.
template <int D, class Op, class Policy>
auto remap(Op const &oldOp, typename Op::Field const &u, Op const &newOp, Policy const &policy) {
    using State = std::remove_cvref_t<decltype(policy.integral(oldOp, 0, u[0]))>;
    if (u.size() != oldOp.size()) throw std::invalid_argument("Missing AMR field data");
    Transfer<typename Op::Field, State> result;
    auto &[v, budget] = result;
    v.reserve(newOp.size());
    Index root = std::numeric_limits<Index>::max();
    detail::families<D>(oldOp.size(), [&](Index i) -> decltype(auto) { return oldOp.leaf(i); },
        newOp.size(), [&](Index i) -> decltype(auto) { return newOp.leaf(i); },
        [&](Index i, Index take, Index j, Index put) {
            if (oldOp.leaf(i).root != root) {
                root = oldOp.leaf(i).root;
                if (oldOp.root(i) != newOp.root(j))
                    throw std::invalid_argument("AMR cannot change a root map");
            }
            if (take == put) {
                v.push_back(u[i]);
                return;
            }
            budget.splits += put > 1;
            budget.merges += take > 1;
            State before{}, after{}, scale{};
            double oldV = 0, newV = 0;
            for (Index k = i; k < i + take; ++k) {
                oldV += oldOp.cell(k).volume();
                detail::accumulate(before, scale, policy, oldOp, k, u[k],
                    policy.integral(oldOp, k, u[k]));
            }
            for (Index k = j; k < j + put; ++k) {
                newV += newOp.cell(k).volume();
                v.push_back(put > 1 ? policy.prolong(oldOp, i, u[i], newOp, k, int(k - j))
                                    : policy.restrict(oldOp, i, u, newOp, k));
                auto &data = v.back();
                auto const raw = policy.integral(newOp, k, data);
                double const theta = policy.limit(newOp, k, data);
                if (!(theta >= 0 && theta <= 1))
                    throw std::domain_error("Rejected mapped transfer");
                auto const q = policy.integral(newOp, k, data);
                detail::accumulate(after, scale, policy, newOp, k, data, q);
                if (theta < 1) {
                    ++budget.limited;
                    budget.minTheta = std::min(budget.minTheta, theta);
                }
                for (std::size_t f = 0; f < q.size(); ++f) {
                    detail::check(q[f] - raw[f], scale[f]);
                    budget.limiterDelta[f] += q[f] - raw[f];
                }
            }
            detail::check(newV - oldV, oldV);
            for (std::size_t f = 0; f < scale.size(); ++f) {
                detail::check(after[f] - before[f], scale[f]);
                budget.delta[f] += after[f] - before[f];
            }
        });
    return result;
}

// Reuse the current operator's oriented mortar list. All throwing work,
// including solver construction and limiting, precedes both publication swaps.
template <int D, class Op, class Policy>
auto regrid(Op &op, typename Op::Field &u, std::span<Tag const> tags,
    auto const &makeOperator, Policy const &policy) {
    static_assert(std::is_nothrow_swappable_v<Op> &&
        std::is_nothrow_swappable_v<typename Op::Field>);
    using Report = decltype(remap<D>(op, u, op, policy).budget);
    static_assert(std::is_nothrow_copy_constructible_v<Report>);
    if (u.empty() || u.size() != op.size()) throw std::invalid_argument("Missing AMR field data");
    std::vector<std::int8_t> level;
    auto leaves = detail::balance<D, true>(op.size(),
        [&](Index i) -> decltype(auto) { return op.leaf(i); }, tags, [&](auto const &visit) {
            for (auto const &m : op.faces()) visit(m);
        }, level);
    if (leaves.empty()) return Report{};
    auto const count = leaves.size();
    Op next = makeOperator(std::move(leaves));
    if (next.size() != count) throw std::invalid_argument("Unexpected AMR layout size");
    // An ordered forest is fixed by its level sequence. remap also checks
    // root IDs, coordinates and every sibling in each changed family.
    for (Index i = 0, j = 0; i < op.size();) {
        int const diff = level[i] - op.leaf(i).level;
        if (next.leaf(j).level != level[i])
            throw std::invalid_argument("AMR builder changed requested levels");
        i += diff < 0 ? 1 << D : 1;
        j += diff > 0 ? 1 << D : 1;
    }
    detail::checkSeams<D>(op, next);
    auto trial = remap<D>(op, u, next, policy);
    using std::swap;
    swap(op, next);
    swap(u, trial.field);
    return trial.budget;
}

}    // namespace coord::adaptivity
