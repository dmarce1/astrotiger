#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "dg/dg_nodal.hpp"
#include "gravity.hpp"
#include "gravity_density.hpp"
#include "gravity_hermite.hpp"
#include "nodal_reciprocal.hpp"
#include "stellar_profile.hpp"

namespace nodal {

struct HermiteOptions {
    int degree = 0;    // 0 keeps the symmetric trilinear James solver.
    bool finiteVolume = false;
    int multipoleDegree = 4;
    bool james = false;          // Adjoint deposition and symmetric James gravity.
    bool independent = false;    // One James solve per tensor derivative.
};

// Cubic LGL elements in lexicographic order, last index contiguous. Each
// element overlaps a 4^3 stencil of cell centers at half the element spacing.
// Duplicate endpoint traces share their stencil but each carries its own mass.
class IsolatedGravity {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    using Vector = std::array<double, 3>;
    static constexpr int nodes = 64;
    int side_, width_;
    double h_;
    HermiteOptions hermite_;
    gravity::Solver solver_;
    std::vector<detail::HermiteTransfer> transfer_;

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

    template <int N>
    gravity::Result solveHermite(auto const &rho, std::span<double> phi, std::span<Vector> g) {
        using H = gravity::Hermite<N>;
        int const offset = width_ / 2 - side_;
        std::size_t const cells = std::size_t(width_) * width_ * width_;
        gravity::MultipoleMoments moments(hermite_.multipoleDegree);
        auto const source = solver_.hermiteSources();
        auto const averages = phi.first(cells);
        auto const input = hermite_.finiteVolume ? averages : source;
        if (offset)
            std::fill(input.begin(), input.end(), 0.);
        auto const elements = [&](auto const &visit) {
            std::size_t base = 0;
            for (int i = 0; i < side_; ++i)
                for (int j = 0; j < side_; ++j)
                    for (int k = 0; k < side_; ++k) {
                        visit(base, offset + 2 * i, offset + 2 * j, offset + 2 * k);
                        base += nodes;
                    }
        };

        elements([&](std::size_t base, int x, int y, int z) {
            std::array<double, nodes> values;
            // Use the hydro quadrature masses for the exterior. In particular
            // a deconvolution stencil can reach beyond the physical surface.
            auto const coord = [&](int start, int q) {
                return ((start + 1 - width_ / 2) + Line::nodes[q]) / width_;
            };
            for (int q = 0; q < nodes; ++q) {
                values[q] = rho(base + q);
                if (values[q] != 0) {
                    int const i = q / 16, j = q / 4 % 4, k = q % 4;
                    double const weight = Line::weights[i] * Line::weights[j] * Line::weights[k];
                    moments.add({coord(x, i), coord(y, j), coord(z, k)}, values[q] * weight);
                }
            }
            auto const cell = [&](int i, int j, int k) {
                return ((std::size_t(x + i) * width_ + y + j) * width_ + z + k);
            };
            if (hermite_.finiteVolume) {
                // Integrate the DG polynomial over each half element.
                using Cube = DgNodal<double, 3, 4, Quadrature::gaussLobatto>;
                auto const subcells = Cube::toSubcell(values);
                for (int i = 0; i < 2; ++i)
                    for (int j = 0; j < 2; ++j)
                        for (int k = 0; k < 2; ++k) {
                            double sum = 0;
                            int const start = 32 * i + 8 * j + 2 * k;
                            for (int d : {0, 1, 4, 5, 16, 17, 20, 21})
                                sum += subcells[start + d];
                            averages[cell(i, j, k)] = sum / 8;
                        }
            } else {
                gravity::dgDensity<N>(
                    h_, values, [&](int i, int j, int k, int component, double value) {
                        source[component * cells + cell(i, j, k)] = value;
                    });
            }
        });
        if (hermite_.finiteVolume)
            gravity::finiteVolumeDensity<N>(width_, h_, averages, source);
        STELLAR_REGION(poisson);
        auto const result = solver_.solve(source, std::move(moments));
        STELLAR_REGION(gather);

        // Both traces use the exact same dual cell and evaluation point.
        // The first ghost shell supplies faces, edges and corners of the box.
        constexpr std::array<int, 4> left{-1, 0, 0, 1};
        std::array<typename H::Row, 4> value, gradient;
        for (int q = 0; q < 4; ++q) {
            double const t = .5 + Line::nodes[q] - left[q];
            value[q] = H::weights(t, h_, 0);
            if (!g.empty())
                gradient[q] = H::weights(t, h_, 1);
        }
        elements([&](std::size_t base, int x, int y, int z) {
            for (int q = 0; q < nodes; ++q) {
                int const a = q / 16, b = q / 4 % 4, c = q % 4;
                auto const read = solver_.hermiteCell(x + left[a], y + left[b], z + left[c], N);
                double potential = 0;
                Vector force{};
                constexpr int r = N + 1;
                for (int i = 0; i < H::width; ++i) {
                    double plane = 0, dy = 0, dz = 0;
                    for (int j = 0; j < H::width; ++j) {
                        double line = 0, slope = 0;
                        for (int k = 0; k < H::width; ++k) {
                            double const f =
                                read(i / r, j / r, k / r, H::index(i % r, j % r, k % r));
                            line += value[c][k] * f;
                            if (!g.empty())
                                slope += gradient[c][k] * f;
                        }
                        plane += value[b][j] * line;
                        if (!g.empty()) {
                            dy += gradient[b][j] * line;
                            dz += value[b][j] * slope;
                        }
                    }
                    potential += value[a][i] * plane;
                    if (!g.empty()) {
                        force[0] -= gradient[a][i] * plane;
                        force[1] -= value[a][i] * dy;
                        force[2] -= value[a][i] * dz;
                    }
                }
                phi[base + q] = potential;
                if (!g.empty())
                    g[base + q] = force;
            }
        });
        return result;
    }

public:
    IsolatedGravity(int side, double length, double gravitationalConstant, int cycles = 24,
        bool simdSmoother = true, HermiteOptions hermite = {})
      : side_(side)
      , width_(width(side))
      , h_(length / (2 * side))
      , hermite_(hermite)
      , solver_(width_, length * width_ / (2 * side),
            {.boundary = hermite.degree && !hermite.james ? gravity::Boundary::multipole :
                                                            gravity::Boundary::james,
                .order = 4,
                .gravitationalConstant = gravitationalConstant,
                .degree = hermite.multipoleDegree,
                .symmetricCycles = cycles,
                .simdSmoother = simdSmoother,
                .hermiteDegree = hermite.james ? 0 : hermite.degree}) {
        if (hermite.independent && !hermite.james)
            throw std::invalid_argument("Independent moment projection requires James gravity");
        if (hermite.james) {
            if (hermite.finiteVolume || hermite.degree < 1 || hermite.degree > 3)
                throw std::invalid_argument(
                    "Reciprocal Hermite requires degree 1..3 and adjoint deposition");
            int const count = hermite.independent ? hermite.degree + 1 : 1;
            transfer_.reserve(side * count);
            for (int j = 0; j < count; ++j)
                for (int e = 0; e < side; ++e)
                    transfer_.emplace_back(width_, width_ / 2 - side + 2 * e, h_, hermite.degree,
                        hermite.independent ? j : -1);
        }
        if (cycles <= 0)
            throw std::invalid_argument("Nodal gravity requires fixed symmetric cycles");
    }

    bool reciprocal() const {
        return hermite_.degree == 0 || hermite_.james;
    }

    int smootherWidth() const {
        return solver_.smootherWidth();
    }

    // rho reads the accepted nodal density, independently of both outputs.
    // Potential-only solves skip the final gradient evaluation.
    gravity::Result solve(auto&& rho, std::span<double> phi, std::span<Vector> g = {}) {
        if (phi.size() != std::size_t(side_) * side_ * side_ * nodes ||
            (!g.empty() && g.size() != phi.size()))
            throw std::invalid_argument("Incorrect nodal field extent");

        if (hermite_.james)
            return detail::reciprocalGravity(transfer_, side_, width_, solver_, rho, phi, g);
        switch (hermite_.degree) {
        case 1:
            return solveHermite<1>(rho, phi, g);
        case 2:
            return solveHermite<2>(rho, phi, g);
        case 3:
            return solveHermite<3>(rho, phi, g);
        }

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
