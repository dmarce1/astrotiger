#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "nodal_reciprocal.hpp"

// Supply the older nodal_reciprocal.hpp in a separate namespace. Both sets
// of rows will be fed to the same compiled contractions and James hierarchy.
#define nodal reference
#include ASTROTIGER_HERMITE_REFERENCE
#undef nodal

namespace {
using Transfer = nodal::detail::HermiteTransfer;
using Vector = std::array<double, 3>;
using Clock = std::chrono::steady_clock;

template <class Row>
std::vector<Transfer> makeRows(int side, int degree, double h) {
    std::vector<Transfer> rows;
    rows.reserve(side * (degree + 1));
    for (int j = 0; j <= degree; ++j)
        for (int i = 0; i < side; ++i) {
            auto &r = rows.emplace_back(2 * side, 2 * i, h, degree, j);
            if constexpr (!std::is_same_v<Row, Transfer>) {
                Row const old(2 * side, 2 * i, h, degree, j);
                if (old.first != r.first || old.count != r.count)
                    throw std::runtime_error("Transfer support mismatch");
                r.value = old.value;
                r.slope = old.slope;
            }
        }
    return rows;
}

void measure(int side) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    double const h = 1.5 / side;
    int const n = 2 * side;
    gravity::Solver solver(n, 3.,
        {.boundary = gravity::Boundary::james,
            .order = 4,
            .gravitationalConstant = 1 / (4 * std::numbers::pi),
            .symmetricCycles = 24,
            .simdSmoother = true});
    std::vector<double> rho(64 * side * side * side), phi(rho.size());
    std::vector<Vector> g(rho.size());
    for (int i = 0; i < int(rho.size()); ++i) {
        Vector x;
        for (int e = i / 64, q = i % 64, a = 2; a >= 0; --a, e /= side, q /= 4)
            x[a] = h * (2 * (e % side) + 1 + Line::nodes[q % 4] - side);
        double const r = std::hypot(x[0], x[1], x[2]);
        rho[i] = std::pow(std::max(0., 1 - r * r), 4);
    }
    auto const density = [&](std::size_t i) { return rho[i]; };
    for (int degree : {1, 2, 3}) {
        auto const old = makeRows<reference::detail::HermiteTransfer>(side, degree, h);
        auto const current = makeRows<Transfer>(side, degree, h);
        for (int trial = 0; trial <= 8; ++trial) {
            for (int step = 0; step < 2; ++step) {
                bool const updated = (step + trial) % 2;
                auto const &axis = updated ? current : old;
                auto const begin = Clock::now();
                nodal::detail::reciprocalGravity(axis, side, n, solver, density, phi, g);
                double const elapsed = std::chrono::duration<double>(Clock::now() - begin).count();
                if (trial) {
                    std::cout << side << ',' << degree << ',' << trial << ',' << step << ','
                              << (updated ? "new" : "old") << ',' << elapsed << ',' << phi[0] << ','
                              << g[0][0] << std::endl;
                }
            }
        }
    }
}
}    // namespace

int main() {
    std::cout << std::setprecision(15)
              << "M,degree,repeat,order,projection,gravity_s,phi0,gx0\n";
    for (int side : {8, 16})
        measure(side);
}
