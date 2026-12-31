// Analytic polar integrals independent of the chart, Jacobian and quadrature code.
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "coord/modal_hydro.hpp"
#include "coord/nodal_hydro.hpp"
#include "coord/weno.hpp"

namespace {

namespace tree = coord::forest;
using Gas = coord::modal::Euler<2>::State;
using Leaf = tree::Leaf<2>;

Gas sample(coord::Point<2> const &x) {
    Gas u{};
    u.setDensity(1 + x[0] * x[0] + x[1] * x[1]);
    u[0] = x[0] / 4;
    u[1] = x[1] / 8;
    u.setEnergy(5);
    u.setTau(1);
    return u;
}

struct Sector {
    double angle, left, a, b, area;

    // The angular lower index counts from the positive x-axis.
    explicit Sector(Leaf const &leaf)
      : angle(std::ldexp(2 * std::numbers::pi, -leaf.level))
      , left(angle * leaf.lower[1])
      , a(1 + std::ldexp(double(leaf.lower[0]), -leaf.level))
      , b(a + std::ldexp(1., -leaf.level))
      , area(angle * (b * b - a * a) / 2) {}

    bool matches(Gas const &q, bool nodal) const {
        double const mass = area * (1 + (a * a + b * b) / 2);
        double const radial = (b * b * b - a * a * a) / 3;
        double const x = radial * (std::sin(left + angle) - std::sin(left));
        double const y = radial * (std::cos(left) - std::cos(left + angle));
        // The three-node angular interpolant integrates as Gauss-3. For sin
        // and cos, |f^(6)| <= 1. Radial moments are polynomial and exact.
        double const roundoff = 1.e-12 * area;
        double const bound = roundoff + (nodal ? radial * std::pow(angle, 7) / 2016000 : 0.);
        return std::abs(q.getDensity() - mass) <= roundoff &&
            std::abs(q.getEnergy() - 5 * area) <= roundoff &&
            std::abs(4 * q[0] - x) <= bound && std::abs(8 * q[1] - y) <= bound;
    }
};

template <class Op>
void check(std::vector<Leaf> const &leaves, bool nodal = false) {
    Op const op(tree::polar<2>(), {coord::Root<2>::annulus(0, 1., 2.)}, leaves);
    auto const field = op.project(sample);
    for (tree::Index i = 0; i < leaves.size(); ++i) {
        Sector const sector(leaves[i]);
        auto const q = [&] {
            if constexpr (requires { op.integral(i, field[i]); })
                return op.integral(i, field[i]);
            else
                return op.cell(i).integral(field[i]);
        }();
        if (!sector.matches(q, nodal)) throw std::runtime_error("Incorrect physical sector integral");
        // Shared sign and weight errors would survive a method-to-method comparison.
        auto wrong = q;
        wrong[1] = -q[1];
        if (sector.matches(wrong, nodal)) throw std::runtime_error("Missed reflected momentum");
        wrong = q;
        auto const [angle, left, a, b, area] = sector;
        wrong.setDensity(area * (1 + (a * a + a * b + b * b) / 3));
        if (sector.matches(wrong, nodal)) throw std::runtime_error("Missed unweighted density");
    }
}

} // namespace

int main() {
    std::vector<Leaf> leaves;
    for (auto const &leaf : tree::uniform<2>(std::array{3})) {
        if (leaf.lower[1] == 0) {
            for (int i = 0; i < 4; ++i) leaves.push_back(leaf.child(i));
        } else {
            leaves.push_back(leaf);
        }
    }
    check<coord::modal::Operator<2, 3>>(leaves);
    check<coord::nodal::Operator<2, 3>>(leaves, true);
    check<coord::weno::Operator<2, 3>>(leaves);
    std::cout << "Analytic moments and two negative controls per sector passed for "
              << leaves.size() << " sectors in all three methods\n";
}
