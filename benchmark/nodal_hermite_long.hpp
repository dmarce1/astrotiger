// Fixed-size benchmark for the 16^3 degree-three stellar comparison.
// The production reciprocal transfer remains the bitwise reference.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <exception>
#include <memory>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include <omp.h>

#include "nodal_reciprocal.hpp"

namespace nodal::detail::long_star {

using Vector = std::array<double, 3>;
constexpr int side = 16, n = 32, width = 16, channels = 64, cells = n * n * n;
struct Element {
    int x, y, z;
    double mass[4][4][4];
};

// Keep the DG traversal and all four successive additions into each
// density sample. Only independent k values are vectorized here.
inline void deposit(std::span<Element const> wet, Axis x, Axis y, Axis z, double *source) {
    std::fill_n(source, cells, 0.);
    for (auto const &e : wet) {
        auto const &X = x[e.x], &Y = y[e.y], &Z = z[e.z];
        for (int i = 0; i < width; ++i) {
            double plane[4][4]{};
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                    for (int c = 0; c < 4; ++c)
                        plane[b][c] += X.value[a][i] * e.mass[a][b][c];
            for (int j = 0; j < width; ++j) {
                double line[4]{};
                for (int b = 0; b < 4; ++b)
                    for (int c = 0; c < 4; ++c)
                        line[c] += Y.value[b][j] * plane[b][c];
                auto *row = source + ((X.first + i) * n + Y.first + j) * n + Z.first;
#pragma omp simd
                for (int k = 0; k < width; ++k)
                    for (int c = 0; c < 4; ++c)
                        row[k] += Z.value[c][k] * line[c];
            }
        }
    }
}

// Different DG elements reuse most of the same stencil. Contract each
// unique grid line and plane just once for this channel and z element.
// Each final component still gets the original sequence of additions.
template <bool force>
void gather(int ez, Axis x, Axis y, Axis z, double const *field, double *phi, Vector *g) {
    auto const &Z = z[ez];
    double line[n][n][4], slope[n][n][4];
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            auto const *row = field + (i * n + j) * n + Z.first;
            for (int c = 0; c < 4; ++c) {
                double value = 0, d = 0;
                for (int k = 0; k < width; ++k) {
                    value += Z.value[c][k] * row[k];
                    if constexpr (force)
                        d += Z.slope[c][k] * row[k];
                }
                line[i][j][c] = value;
                if constexpr (force)
                    slope[i][j][c] = d;
            }
        }
    for (int ey = 0; ey < side; ++ey) {
        auto const &Y = y[ey];
        double plane[n][4][4]{}, dy[n][4][4]{}, dz[n][4][4]{};
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < width; ++j)
                for (int b = 0; b < 4; ++b)
                    for (int c = 0; c < 4; ++c) {
                        double const l = line[i][Y.first + j][c];
                        plane[i][b][c] += Y.value[b][j] * l;
                        if constexpr (force) {
                            dy[i][b][c] += Y.slope[b][j] * l;
                            dz[i][b][c] += Y.value[b][j] * slope[i][Y.first + j][c];
                        }
                    }
        for (int ex = 0; ex < side; ++ex) {
            auto const &X = x[ex];
            int const base = ((ex * side + ey) * side + ez) * 64;
            for (int i = 0; i < width; ++i)
                for (int a = 0; a < 4; ++a)
                    for (int b = 0; b < 4; ++b)
                        for (int c = 0; c < 4; ++c) {
                            int const q = base + a * 16 + b * 4 + c, r = X.first + i;
                            phi[q] += X.value[a][i] * plane[r][b][c];
                            if constexpr (force) {
                                g[q][0] -= X.slope[a][i] * plane[r][b][c];
                                g[q][1] -= X.value[a][i] * dy[r][b][c];
                                g[q][2] -= X.value[a][i] * dz[r][b][c];
                            }
                        }
        }
    }
}

struct Pool {
    std::vector<std::unique_ptr<gravity::Solver>> solvers;
    std::vector<Element> wet;
    std::vector<double> fields;
    bool checked = false;
    Pool()
      : fields(channels * cells) {
        // FFTW planning is serial. Each worker owns a complete solver,
        // including its screening buffers. No Poisson cycles are elided.
        for (int i = 0; i < omp_get_max_threads(); ++i)
            solvers.push_back(std::make_unique<gravity::Solver>(n, 10.,
                gravity::Options{.boundary = gravity::Boundary::james,
                    .order = 4,
                    .gravitationalConstant = 1 / (4 * std::numbers::pi),
                    .symmetricCycles = 24,
                    .simdSmoother = true}));
    }
};

inline Pool &team() {
    static Pool pool;
    return pool;
}

inline gravity::Result evaluate(auto const &table, int size, gravity::Solver &original,
    auto const &rho, std::span<double> phi, std::span<Vector> g) {
    auto const axis = [&](int a, int b, int c) -> Axis {
        if constexpr (requires { table(a, b, c); })
            return table(a, b, c);
        else
            return Axis(table).subspan(a * side, side);
    };
    if (size != n || phi.size() != side * side * side * 64 || axis(0, 0, 0).front().count != width)
        throw std::invalid_argument("Long run requires the 16 cubed jet3 setup");
    auto &pool = team();
    if (omp_get_max_threads() != int(pool.solvers.size()))
        throw std::logic_error("Changed OpenMP team");
    std::array<std::array<Axis, 3>, channels> axes;
    for (int t = 0; t < channels; ++t) {
        int const a = t / 16, b = t / 4 % 4, c = t % 4;
        axes[t] = {axis(a, b, c), axis(b, a, c), axis(c, a, b)};
    }
    auto const &w = DgNodal<double, 1, 4, Quadrature::gaussLobatto>::weights;
    pool.wet.clear();
    for (int block = 0; block < side * side * side; ++block) {
        bool wet = false;
        Element e{block / 256, block / 16 % 16, block % 16, {}};
        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b)
                for (int c = 0; c < 4; ++c) {
                    double const mass = rho(block * 64 + a * 16 + b * 4 + c);
                    wet |= mass != 0.;
                    e.mass[a][b][c] = mass * w[a] * w[b] * w[c];
                }
        if (wet)
            pool.wet.push_back(e);
    }
    std::array<gravity::Result, channels> results{};
    std::array<std::exception_ptr, channels> errors{};
#pragma omp parallel for schedule(dynamic, 1)
    for (int t = 0; t < channels; ++t) {
        auto &solver = *pool.solvers[omp_get_thread_num()];
        auto const [x, y, z] = axes[t];
        try {
            auto source = solver.scalarSource();
            deposit(pool.wet, x, y, z, source.data());
            results[t] = solver.solve(source);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    std::copy_n(solver.potentialRow(i, j).data(), n,
                        pool.fields.data() + t * cells + (i * n + j) * n);
        } catch (...) {
            errors[t] = std::current_exception();
        }
    }
    gravity::Result maxima{};
    auto const update = [](auto &dest, auto const &src) {
        dest.cycles = std::max(dest.cycles, src.cycles);
        dest.relativeResidual = std::max(dest.relativeResidual, src.relativeResidual);
    };
    for (int t = channels - 1; t >= 0; --t) {
        if (errors[t])
            std::rethrow_exception(errors[t]);
        update(maxima.final, results[t].final);
        update(maxima.screening, results[t].screening);
    }
    std::fill(phi.begin(), phi.end(), 0.);
    std::fill(g.begin(), g.end(), Vector{});
#pragma omp parallel for schedule(static)
    for (int ez = 0; ez < side; ++ez)
        for (int t = channels - 1; t >= 0; --t) {
            auto const [x, y, z] = axes[t];
            auto const *p = pool.fields.data() + t * cells;
            if (g.empty())
                gather<false>(ez, x, y, z, p, phi.data(), nullptr);
            else
                gather<true>(ez, x, y, z, p, phi.data(), g.data());
        }
    if (!pool.checked && !g.empty()) {
        std::vector<double> ref(phi.size());
        std::vector<Vector> force(g.size());
        if constexpr (requires { table(0, 0, 0); })
            reciprocalGravity(table, n, original, rho, ref, force);
        else
            reciprocalGravity(table, side, n, original, rho, ref, force);
        if (std::memcmp(ref.data(), phi.data(), phi.size_bytes()) ||
            std::memcmp(force.data(), g.data(), g.size_bytes()))
            throw std::runtime_error("Parallel gravity did not match the serial reference");
        pool.checked = true;
    }
    return maxima;
}

// The original projection predates the mixed-filter table.
inline gravity::Result evaluate(auto const &table, int elements, int size, gravity::Solver &solver,
    auto const &rho, std::span<double> phi, std::span<Vector> g) {
    if (elements != side)
        throw std::invalid_argument("Unexpected element count");
    return evaluate(table, size, solver, rho, phi, g);
}
}    // namespace nodal::detail::long_star
