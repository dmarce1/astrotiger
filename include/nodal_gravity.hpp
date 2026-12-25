#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "dg/dg_nodal.hpp"
#include "gravity.hpp"
#include "stellar_profile.hpp"

namespace nodal {

// Cubic LGL elements in lexicographic order, last index contiguous. Each
// element overlaps a 4^3 stencil of cell centers at half the element spacing.
// Duplicate endpoint traces share their stencil but each carries its own mass.
class IsolatedGravity {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    using Vector = std::array<double, 3>;
    static constexpr int nodes = 64;
    int side_, width_;
    gravity::Solver solver_;

    static int width(int side) {
        if (side < 2 || std::size_t(side) > std::vector<double>().max_size() / nodes / side / side)
            throw std::invalid_argument("Invalid number of nodal elements");
        return int(std::bit_ceil(2u * unsigned(side)));
    }

    // The same interpolation matrix B is used in both directions. For
    // deposition the ratio of nodal volume to gravity volume is wx*wy*wz.
    static void stencil(auto&& visit) {
        for (int q = 0; q < nodes; ++q) {
            int const x = q / 16, y = q / 4 % 4, z = q % 4;
            auto const left = [](int k) { return k == 0 ? 0 : k == 3 ? 2 : 1; };
            auto const fraction = [&](int k) { return 1.5 + Line::nodes[k] - left(k); };
            int const base = 16 * left(x) + 4 * left(y) + left(z);
            double const a = fraction(x), b = fraction(y), c = fraction(z);
            double const volume = Line::weights[x] * Line::weights[y] * Line::weights[z];
            visit(q, volume, [&](auto&& corner) {
                for (int i = 0; i < 2; ++i)
                    for (int j = 0; j < 2; ++j)
                        for (int k = 0; k < 2; ++k)
                            corner(base + 16 * i + 4 * j + k,
                                (i ? a : 1 - a) * (j ? b : 1 - b) * (k ? c : 1 - c));
            });
        }
    }

    // Center the box in the next dyadic mesh. If the box fills the mesh,
    // extend the outermost center constantly to the physical endpoint.
    void tiles(auto&& visit) const {
        auto const indices = [&](int elem) {
            std::array<int, 4> p;
            for (int j = 0; j < 4; ++j)
                p[j] = std::clamp(width_ / 2 - side_ + 2 * elem - 1 + j, 0, width_ - 1);
            return p;
        };
        std::size_t base = 0;
        for (int i = 0; i < side_; ++i)
            for (int j = 0; j < side_; ++j)
                for (int k = 0; k < side_; ++k) {
                    visit(base, [&](auto&& cell) {
                        int p = 0;
                        for (int x : indices(i))
                            for (int y : indices(j))
                                for (int z : indices(k))
                                    cell(p++, x, y, z);
                    });
                    base += nodes;
                }
    }

public:
    IsolatedGravity(int side, double length, double gravitationalConstant, int cycles = 24,
        bool simdSmoother = true)
      : side_(side)
      , width_(width(side))
      , solver_(width_, length * width_ / (2 * side),
            {.boundary = gravity::Boundary::james,
                .order = 4,
                .gravitationalConstant = gravitationalConstant,
                .symmetricCycles = cycles,
                .simdSmoother = simdSmoother}) {
        if (cycles <= 0)
            throw std::invalid_argument("Nodal gravity requires fixed symmetric cycles");
    }

    int smootherWidth() const {
        return solver_.smootherWidth();
    }

    // rho reads the accepted nodal density, independently of both outputs.
    // Potential-only solves during equilibrium recovery skip all derivatives.
    gravity::Result solve(auto&& rho, std::span<double> phi, std::span<Vector> g = {}) {
        if (phi.size() != std::size_t(side_) * side_ * side_ * nodes ||
            (!g.empty() && g.size() != phi.size()))
            throw std::invalid_argument("Incorrect nodal field extent");

        // The destination can hold the entire RHS until the solve returns.
        auto density = phi.first(std::size_t(width_) * width_ * width_);
        std::fill(density.begin(), density.end(), 0.);
        tiles([&](std::size_t base, auto cells) {
            std::array<double, nodes> tile{};
            stencil([&](int q, double volume, auto corners) {
                double const mass = rho(base + q) * volume;
                if (mass != 0)
                    corners([&](int p, double weight) { tile[p] += weight * mass; });
            });
            cells([&](int p, int x, int y, int z) {
                density[(std::size_t(x) * width_ + y) * width_ + z] += tile[p];
            });
        });
        STELLAR_REGION(poisson);
        auto const result = solver_.solve(density);
        STELLAR_REGION(gather);
        tiles([&](std::size_t base, auto cells) {
            std::array<double, nodes> potential;
            std::array<Vector, nodes> force;
            cells([&](int p, int x, int y, int z) {
                potential[p] = solver_.potential(x, y, z);
                if (!g.empty())
                    force[p] = solver_.acceleration(x, y, z);
            });
            stencil([&](int q, double, auto corners) {
                double value = 0;
                Vector acceleration{};
                corners([&](int p, double weight) {
                    value += weight * potential[p];
                    if (!g.empty())
                        for (int d = 0; d < 3; ++d)
                            acceleration[d] += weight * force[p][d];
                });
                phi[base + q] = value;
                if (!g.empty())
                    g[base + q] = acceleration;
            });
        });
        return result;
    }
};

}    // namespace nodal
