// Single-locality finite-volume reference. Rebuild once per forest generation.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "coord/modal_hydro.hpp"
#include "coord/weno_fit.hpp"

namespace coord::weno {

template <int D, int N, class Law = modal::Euler<D>>
class Operator {
    static_assert(N == 1 || N == 3);

public:
    static constexpr int dimension = D;
    static constexpr int order = N;
    static constexpr int fields = Law::fields;
    using Modal = modal::Operator<D, N, Law>;
    using State = typename Law::State;
    using Field = std::vector<State>;
    using Modes = typename Modal::Modes;
    using Cell = typename Modal::Cell;
    using Leaf = forest::Leaf<D>;

    Operator(forest::Connectivity<D> const &mesh, std::vector<Root<D>> roots,
        std::vector<Leaf> leaves, Law law = {})
      : modal_(mesh, std::move(roots), std::move(leaves), law)
      , law_(law) {
        if constexpr (N == 3) build(mesh);
    }

    std::size_t size() const { return modal_.size(); }
    auto const &faces() const { return modal_.faces(); }
    auto const &cell(Index i) const { return modal_.cell(i); }
    auto const &leaf(Index i) const { return modal_.leaf(i); }
    auto const &root(Index i) const { return modal_.root(i); }
    auto const &transport() const { return modal_; }
    auto const &moments(Index i) const requires(N == 3) { return moments_[i]; }
    auto const &fit(Index i) const requires(N == 3) { return fits_[i]; }

    State integral(Index i, State const &u) const {
        State q{};
        modal::detail::add(q, cell(i).volume(), u);
        return q;
    }

    bool admissible(Index i, State const &u) const {
        Modes constant{u};
        return law_.limit(cell(i), constant) >= 0;
    }

    Field project(auto const &sample) const {
        Field result(size());
        for (Index i = 0; i < size(); ++i) {
            auto const box = forest::bounds(leaf(i));
            auto const q = modal::detail::rule<N>(root(i).kind(), leaf(i).level);
            State sum{};
            modal::detail::integrate<D>(q, [&](Point<D> const &t, double w) {
                auto const g = evaluate(root(i), box, t);
                modal::detail::add(sum, w * g.J, sample(g.x));
            });
            double const inverse = 1 / cell(i).volume();
            for (int f = 0; f < fields; ++f) {
                result[i][f] = sum[f] * inverse;
                if (!std::isfinite(result[i][f]))
                    throw std::domain_error("Nonfinite initial WENO data");
            }
            if (!admissible(i, result[i])) throw std::domain_error("Invalid initial WENO mean");
        }
        return result;
    }

    // Call with values at a single stage or predictor time.
    auto polynomial(Index i, Field const &u) const requires(N == 3) {
        assert(i < size() && u.size() == size());
        return fit(i).reconstruct(u[i], [&](Index j) -> State const & { return u[j]; });
    }

    // The modal adapter projects the physical polynomial to the mapped test space.
    // Anchor the constant explicitly, since P2(x) need not be P2(t) on a curved cell.
    double reconstruct(Index i, Field const &u, Modes &m) const {
        assert(i < size() && u.size() == size());
        m = Modes{u[i]};
        if constexpr (N == 3) {
            if (!fit(i).fallback()) {
                auto p = polynomial(i, u);
                p.mean = {};    // Project only fluctuations. Constants remain bitwise constant.
                m = cell(i).project(root(i), leaf(i),
                    [&](Point<D> const &x) { return p.value(moments(i), x); });
                auto const mean = cell(i).mean(m);
                for (int f = 0; f < fields; ++f) m[0][f] += u[i][f] - mean[f];
            }
        }
        return law_.limit(cell(i), m);
    }

private:
    Modal modal_;
    [[no_unique_address]] Law law_;
    std::vector<Moments<D>> moments_;
    std::vector<Fit<D>> fits_;

    struct Neighbor {
        Index index;
        int face;
        Point<D> shift;
    };

    // Traverse the oriented mortar graph, never a position lookup. Accumulate
    // periodic translations in the target frame, including multi-axis images.
    void build(forest::Connectivity<D> const &mesh) {
        std::vector<std::vector<Neighbor>> graph(size());
        for (auto const &m : faces()) {
            Point<D> shift{};
            if (m.rootSeam) shift = mesh.link({leaf(m.owner).root, m.ownerFace}).shift;
            graph[m.peer].push_back({m.owner, m.peerFace, shift});
            for (double &s : shift) s = -s;
            graph[m.owner].push_back({m.peer, m.ownerFace, shift});
        }
        moments_.reserve(size());
        for (Index i = 0; i < size(); ++i) moments_.push_back(Moments<D>::cell(root(i), leaf(i)));
        fits_.reserve(size());
        std::vector<Neighbor> queue;
        std::vector<typename Fit<D>::Donor> donors;
        donors.reserve(Fit<D>::capacity);
        for (Index i = 0; i < size(); ++i) {
            queue.clear();
            queue.push_back({i, -1, {}});
            std::size_t first = 0;
            constexpr int depth = D == 3 ? 3 : 2;
            for (int ring = 1; ring <= depth + 1; ++ring) {
                std::size_t const end = queue.size();
                for (std::size_t k = first; k < end; ++k) {
                    for (auto next : graph[queue[k].index]) {
                        if (ring > 1) next.face = -1;
                        for (int d = 0; d < D; ++d) next.shift[d] += queue[k].shift[d];
                        if (std::none_of(queue.begin(), queue.end(), [&](Neighbor const &other) {
                                return other.index == next.index && other.shift == next.shift;
                            })) queue.push_back(next);
                    }
                }
                first = end;
                if (queue.size() > Fit<D>::capacity || (ring >= depth &&
                        queue.size() > Moments<D>::count + 1)) break;
            }
            auto const image = [&](Neighbor const &item) {
                auto m = moments_[item.index];
                for (int d = 0; d < D; ++d) m.center[d] += item.shift[d];
                return m;
            };
            if (queue.size() > Fit<D>::capacity + 1) {
                // Retain every earlier ring (including all hanging tiles).
                auto const distance = [&](Neighbor const &other) {
                    auto const x = image(other).center;
                    double sum = 0;
                    for (int d = 0; d < D; ++d) {
                        double const dx = x[d] - moments_[i].center[d];
                        sum += dx * dx;
                    }
                    return sum;
                };
                std::partial_sort(queue.begin() + first, queue.begin() + Fit<D>::capacity + 1,
                    queue.end(), [&](auto const &a, auto const &b) {
                        double const x = distance(a), y = distance(b);
                        if (x != y) return x < y;
                        if (a.index != b.index) return a.index < b.index;
                        return a.shift < b.shift;
                    });
                queue.resize(Fit<D>::capacity + 1);
            }
            donors.clear();
            for (std::size_t k = 1; k < queue.size(); ++k) {
                auto const &item = queue[k];
                donors.push_back({item.index, image(item), item.face});
            }
            fits_.emplace_back(moments_[i], donors, 1. / (1 << leaf(i).level));
        }
    }
};

// Phase 06 owns family traversal, budget checks, rejection and publication.
// Borrow the operator and field objects only for the synchronous remap.
// Never retain a cell, stencil, or field element across publication.
template <class Op>
class Transfer {
public:
    using State = typename Op::State;
    using Field = typename Op::Field;

    Transfer(Op const &op, Field const &field)
      : old_(op)
      , means_(field) {
        if (field.size() != op.size()) throw std::invalid_argument("Missing WENO donors");
    }
    Transfer(Op const &&, Field const &) = delete;
    Transfer(Op const &, Field const &&) = delete;

    State integral(Op const &op, Index i, State const &u) const { return op.integral(i, u); }

    State prolong(Op const &old, Index i, State const &u, Op const &next, Index j, int) const {
        if (&old != &old_ || means_.size() != old.size() || &u != &means_[i])
            throw std::invalid_argument("Stale WENO transfer");
        if constexpr (Op::order == 1) {
            return u;
        } else {
            return old.polynomial(i, means_).average(old.moments(i), next.moments(j));
        }
    }

    State restrict(Op const &old, Index first, Field const &u, Op const &next, Index j) const {
        if (&old != &old_ || &u != &means_ || u.size() != old.size())
            throw std::invalid_argument("Stale WENO transfer");
        State q{};
        for (Index k = first; k < first + (1 << Op::dimension); ++k)
            modal::detail::add(q, old.cell(k).volume(), u[k]);
        for (double &v : q) v /= next.cell(j).volume();
        return q;
    }

    double limit(Op const &op, Index i, State const &u) const {
        return op.admissible(i, u) ? 1. : -1.;
    }

private:
    Op const &old_;
    Field const &means_;
};

}    // namespace coord::weno
