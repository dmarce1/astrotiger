#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

#include "coord/geometry_quadrature.hpp"
#include "coord/modal_hydro.hpp"

namespace check_modal {

using namespace coord;
namespace cf = coord::forest;
namespace cm = coord::modal;
constexpr double eps = std::numeric_limits<double>::epsilon();

inline void require(bool ok, char const *message) {
    if (!ok) throw std::runtime_error(message);
}

inline void near(double x, double y, double tol, char const *message) {
    if (!(std::abs(x - y) <= tol)) {
        std::cerr << message << " actual " << x << " expected " << y << " tolerance " << tol << '\n';
        throw std::runtime_error(message);
    }
}

template <int D>
using Gas = typename cm::Euler<D>::State;

template <int D>
Gas<D> gas(double density, Point<D> const &v, double pressure = 1.) {
    Gas<D> u;
    double const e = pressure * Gas<D>::kInverseGammaMinusOne;
    double energy = e;
    for (int a = 0; a < D; ++a) {
        u[a] = density * v[a];
        energy += 0.5 * v[a] * u[a];
    }
    u.setDensity(density);
    u.setEnergy(energy);
    u.setTau(Gas<D>::entropyTracer(e));
    return u;
}

template <int D>
auto wedges(int radial = D) {
    std::vector<Root<D>> roots;
    for (int i = 0; i <= 2 * radial; ++i) {
        if constexpr (D == 2)
            roots.push_back(Root<2>::disk(i, 0.5, 2.));
        else
            roots.push_back(radial == 3 ? Root<3>::ball(i, 0.5, 2.) :
                                          Root<3>::cylinder(i, 0.5, 2., -0.5, 0.5));
    }
    return roots;
}

template <class Op>
auto totals(Op const &op, typename Op::Field const &u) {
    std::array<long double, Op::fields> sum{};
    for (cf::Index i = 0; i < op.size(); ++i) {
        auto const q = op.cell(i).integral(u[i]);
        for (std::size_t f = 0; f < sum.size(); ++f) sum[f] += q[f];
    }
    return sum;
}

}    // namespace check_modal
