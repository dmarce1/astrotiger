// Isolated 3D Newtonian reference. All positions and vector components are physical.
#pragma once

#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <span>
#include <stdexcept>

#include "coord/geometry_quadrature.hpp"

namespace coord::gravity_reference {

struct Source {
    Point<3> x;
    double mass;
};

struct Field {
    double potential{};
    Point<3> acceleration{};

    Field &operator+=(Field const &other) {
        potential += other.potential;
        for (int i = 0; i < 3; ++i)
            acceleration[i] += other.acceleration[i];
        return *this;
    }
};

namespace detail {

    Source sample(Root<3> const &root, Bounds<3> const &bounds, Point<3> const &t,
        double weight, auto const &density) {
        auto const metric = evaluate(root, bounds, t);
        double const mass = density(metric.x) * (weight * metric.J);
        assert(std::isfinite(mass));
        return {metric.x, mass};
    }

    // Accumulate before rounding to the field precision, especially for cancellations.
    class Sum {
        Point<3> target;
        double G;
        long double phi{};
        std::array<long double, 3> g{};

    public:
        Sum(Point<3> const &x, double constant)
          : target(x)
          , G(constant) {
            if (!(G > 0 && std::isfinite(G)))
                throw std::invalid_argument("Expected a positive finite gravitational constant");
            for (double value : x)
                if (!std::isfinite(value))
                    throw std::invalid_argument("Expected a finite gravity target");
        }

        void add(Source const &source) {
            assert(std::isfinite(source.mass));
            if (source.mass == 0)
                return;
            std::array<long double, 3> d;
            long double r2 = 0;
            for (int i = 0; i < 3; ++i) {
                assert(std::isfinite(source.x[i]));
                d[i] = static_cast<long double>(source.x[i]) - target[i];
                r2 += d[i] * d[i];
            }
            if (r2 == 0)
                throw std::domain_error("Coincident Newtonian point source and target");
            long double const mOverR = source.mass / std::sqrt(r2);
            phi -= mOverR;
            long double const factor = mOverR / r2;
            for (int i = 0; i < 3; ++i)
                g[i] += factor * d[i];
        }

        Field field(long double diagonal = 0) const {
            Field result;
            result.potential = static_cast<double>(G * (phi + diagonal));
            for (int i = 0; i < 3; ++i)
                result.acceleration[i] = static_cast<double>(G * g[i]);
            return result;
        }
    };

}    // namespace detail

// Visit every node once in coord::quadrature order. The caller chooses storage.
template <class Rule>
void sources(Root<3> const &root, Bounds<3> const &bounds, auto const &density,
    auto const &visit) {
    quadrature<3, Rule>([&](Point<3> const &t, double weight) {
        visit(detail::sample(root, bounds, t, weight, density));
    });
}

inline Field direct(std::span<Source const> points, Point<3> const &target, double G) {
    detail::Sum sum(target, G);
    for (auto const &source : points)
        sum.add(source);
    return sum.field();
}

// For the default unsmoothed Cartesian FMM comparison only. Its potential uses a
// corrected trapezoidal diagonal. Acceleration here is the analytic pair field.
inline Field cubicNode(std::span<Source const> lattice, std::size_t node, double h, double G) {
    if (node >= lattice.size() || !(h > 0 && std::isfinite(h)))
        throw std::invalid_argument("Invalid cubic gravity sample or spacing");
    auto const &self = lattice[node];
    assert(std::isfinite(self.mass));
    detail::Sum sum(self.x, G);
    for (auto const &source : lattice)
        if (&source != &self)
            sum.add(source);
    constexpr long double regular = 2.83729747948061947667L;
    return sum.field(-regular * self.mass / h);
}

// One leaf of a continuous density. Include *all* incident leaves at a seam.
template <class Rule>
Field integrate(Root<3> const &root, Bounds<3> const &bounds, Point<3> const &target,
    auto const &density, double G) {
    static_assert([] {
        for (double x : Rule::nodes)
            if (!(x > -1 && x < 1))
                return false;
        return true;
    }(), "Gravity volume integrals require an open quadrature rule");

    detail::Sum sum(target, G);
    auto const apex = inverse(root, bounds, target);
    if (!apex) {
        sources<Rule>(root, bounds, density, [&](Source const &s) { sum.add(s); });
        return sum.field();
    }
    if (root.kind() == Chart::annulus && bounds.lower[1] == -1 && bounds.upper[1] == 1 &&
        std::abs((*apex)[1]) == 1)
        throw std::invalid_argument("Split the annulus in angle before integrating a seam target");

    // Duffy transformation in leaf coordinates. Connect the target to each face.
    // The radial Jacobian s^2 cancels the strongest (acceleration) singularity.
    for (int axis = 0; axis < 3; ++axis) {
        for (double side : {-1., 1.}) {
            double const height = std::abs(side - (*apex)[axis]);
            if (height == 0)
                continue;
            quadrature<3, Rule>([&](Point<3> const &u, double weight) {
                double const s = 0.5 * (1 + u[0]);
                Point<3> t;
                for (int i = 0, j = 1; i < 3; ++i) {
                    double const face = i == axis ? side : u[j++];
                    t[i] = (*apex)[i] + s * (face - (*apex)[i]);
                }
                sum.add(detail::sample(root, bounds, t, weight * (0.5 * height) * s * s, density));
            });
        }
    }
    return sum.field();
}

}    // namespace coord::gravity_reference
