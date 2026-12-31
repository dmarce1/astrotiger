// Tensor integration over analytical charts using the caller's existing 1D rule.
#pragma once

#include <cstddef>
#include <iterator>

#include "coord/geometry.hpp"

namespace coord {

// Axis zero varies fastest, including on the face. A 1D endpoint has weight one.
template <int D, class Rule>
void quadrature(auto const& visit) {
    static_assert(D >= 0 && D <= 3);
    constexpr auto n = std::size(Rule::nodes);
    static_assert(n > 0 && n == std::size(Rule::weights));
    Point<D> t;
    auto const traverse = [&]<int axis>(auto const& self, double weight) -> void {
        if constexpr (axis < 0) {
            visit(t, weight);
        } else {
            for (std::size_t j = 0; j < n; ++j) {
                t[axis] = static_cast<double>(Rule::nodes[j]);
                self.template operator()<axis - 1>(
                    self, weight * static_cast<double>(Rule::weights[j]));
            }
        }
    };
    traverse.template operator()<D - 1>(traverse, 1.);
}

template <class Rule, int D>
double cellMeasure(Root<D> const& root, Bounds<D> const& bounds) {
    if (root.kind() == Chart::affine) {
        return (1 << D) * evaluate(root, bounds, {}).J;
    }
    double volume = 0;
    quadrature<D, Rule>(
        [&](Point<D> const& t, double w) { volume += w * evaluate(root, bounds, t).J; });
    return volume;
}

template <class Rule, int D>
double faceMeasure(Root<D> const& root, Bounds<D> const& bounds, int face) {
    if (root.kind() == Chart::affine) {
        return (1 << (D - 1)) * facePoint(root, bounds, face, {}).measure();
    }
    double area = 0;
    quadrature<D - 1, Rule>([&](Point<D - 1> const& u, double w) {
        area += w * facePoint(root, bounds, face, u).measure();
    });
    return area;
}

}    // namespace coord
