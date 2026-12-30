// Adapted from CosmicTiger src/analysis/bh.cpp and cosmictiger/analysis/bh.hpp.
// Copyright (C) 2021 Dominic C. Marcello
// Distributed under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

#include "rockstar_detail.hpp"

namespace rockstar::detail {
namespace {

constexpr Index bucketSize = 64;
constexpr double relativeError = 0.04;

double separation2(Vector const &x, Vector const &y) {
    double const dx = x[0] - y[0], dy = x[1] - y[1], dz = x[2] - y[2];
    return dx * dx + dy * dy + dz * dz;
}

// CosmicTiger's default Ferrers density is proportional to (1 - q^2)^2,
// q = r / h. The potential is Newtonian outside the comoving support h.
struct Kernel {
    double h2, inverseH;

    double operator()(double r2) const {
        if (r2 > h2)
            return 1 / std::sqrt(r2);
        double const u = r2 * inverseH * inverseH;
        return (35 + u * (-35 + u * (21 - 5 * u))) * (inverseH / 16);
    }
};

// Count each pair inside the same bucket once, excluding the particle itself
// but retaining the finite interaction of distinct coincident particles.
void direct(std::span<double> phi, Kernel kernel, auto const &position) {
    for (Index i = 0; i < phi.size(); ++i) {
        auto const &x = position(i);
        for (Index j = 0; j < i; ++j) {
            double const value = kernel(separation2(x, position(j)));
            phi[i] += value;
            phi[j] += value;
        }
    }
}

struct Node {
    Vector center{};
    double radius, opening;
    Index begin, end, right = 0;    // Preorder, left child follows the parent.
};

class Tree {
    Points points_;
    std::span<Index const> members_;
    Members order_;
    std::vector<Node> nodes_;
    Kernel kernel_;

    Vector const &position(Index i) const {
        return points_[members_[order_[i]]].x;
    }

    Index build(Index begin, Index end, double h) {
        Index const index = static_cast<Index>(nodes_.size());
        auto &node = nodes_.emplace_back();
        node.begin = begin;
        node.end = end;
        auto const &origin = position(begin);
        Vector low = origin, high = origin;
        for (Index i = begin; i < end; ++i) {
            auto const &x = position(i);
            for (int d = 0; d < 3; ++d) {
                node.center[d] += x[d] - origin[d];
                low[d] = std::min(low[d], x[d]);
                high[d] = std::max(high[d], x[d]);
            }
        }
        int axis = 0;
        for (int d = 0; d < 3; ++d) {
            node.center[d] = origin[d] + node.center[d] / (end - begin);
            if (high[d] - low[d] > high[axis] - low[axis])
                axis = d;
        }

        // ROCKSTAR Appendix B, Eqs. B1-B3. Use the larger of the monopole
        // error bound and the radius beyond which all sources are Newtonian.
        double maximum = 0, sum = 0;
        for (Index i = begin; i < end; ++i) {
            double const r2 = separation2(node.center, position(i));
            sum += r2;
            maximum = std::max(maximum, r2);
        }
        node.radius = std::nextafter(std::sqrt(maximum), std::numeric_limits<double>::infinity());
        double const half = node.radius / 2;
        node.opening = std::max(node.radius + h,
            half + std::sqrt(half * half + sum / (end - begin) / relativeError));

        if (end - begin > bucketSize) {
            // Median splits bound both recursion depth and node count even on ties.
            Index const mid = begin + (end - begin) / 2;
            std::nth_element(order_.begin() + begin, order_.begin() + mid, order_.begin() + end,
                [&](Index i, Index j) {
                    return points_[members_[i]].x[axis] < points_[members_[j]].x[axis];
                });
            build(begin, mid, h);
            nodes_[index].right = build(mid, end, h);
        }
        return index;
    }

    void walk(std::span<double> phi, Node const &sink, Index index) const {
        auto const &source = nodes_[index];
        double const limit = sink.radius + source.opening;
        if (separation2(sink.center, source.center) > limit * limit) {
            double const count = source.end - source.begin;
            for (Index i = sink.begin; i < sink.end; ++i)
                phi[i - sink.begin] += count / std::sqrt(separation2(position(i), source.center));
        } else if (source.right) {
            walk(phi, sink, index + 1);
            walk(phi, sink, source.right);
        } else if (&sink == &source) {
            direct(phi, kernel_, [&](Index i) -> Vector const & { return position(sink.begin + i); });
        } else {
            for (Index i = sink.begin; i < sink.end; ++i) {
                auto const &x = position(i);
                double sum = 0;
                for (Index j = source.begin; j < source.end; ++j)
                    sum += kernel_(separation2(x, position(j)));
                phi[i - sink.begin] += sum;
            }
        }
    }

public:
    Tree(Points points, std::span<Index const> members, Kernel kernel, double h)
      : points_(points), members_(members), order_(members.size()), kernel_(kernel) {
        std::iota(order_.begin(), order_.end(), Index{0});
        auto const leaves = std::bit_ceil((members.size() + bucketSize - 1) / bucketSize);
        nodes_.reserve(2 * leaves - 1);
        build(0, static_cast<Index>(members.size()), h);
    }

    void evaluate(std::span<double> phi) const {
        for (auto const &sink : nodes_) {
            if (sink.right)
                continue;
            std::array<double, bucketSize> sums{};
            walk(std::span(sums).first(sink.end - sink.begin), sink, 0);
            for (Index i = sink.begin; i < sink.end; ++i)
                phi[order_[i]] = sums[i - sink.begin];
        }
    }
};

}    // namespace

std::vector<double> potentials(Points points, std::span<Index const> members, Context const &context) {
    std::vector<double> phi(members.size());
    if (members.size() < 2)
        return phi;
    double const h = context.softening;
#ifndef NDEBUG
    if (!(h > 0 && std::isfinite(h)))
        throw std::invalid_argument("Rockstar requires a positive finite softening length");
#endif
    Kernel const kernel{h * h, 1 / h};
    if (members.size() <= bucketSize) {
        direct(phi, kernel, [&](Index i) -> Vector const & { return points[members[i]].x; });
    } else {
        Tree(points, members, kernel, h).evaluate(phi);
    }
    double const factor = -context.gm / context.a;
    for (auto &value : phi)
        value *= factor;
    return phi;
}

}    // namespace rockstar::detail
