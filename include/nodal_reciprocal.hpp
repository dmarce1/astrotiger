#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>

#include "dg/dg_nodal.hpp"
#include "gravity.hpp"
#include "gravity_hermite.hpp"
#include "stellar_profile.hpp"

namespace nodal::detail {

// One axis of a Q3 element. Fuse the grid-to-derivative stencils into
// the Hermite rows once. Four knots and at most four neighbors on either side.
struct HermiteTransfer {
    static constexpr int size = 12;
    using Row = std::array<double, size>;
    using Matrix = std::array<Row, 4>;
    Matrix value{}, slope{};
    int first, count;

    // Unit-grid derivatives at a knot. The even rows reproduce powers
    // through five and annihilate the alternating mode. Without the latter,
    // the transpose of cubic interpolation deposits linear density with
    // an alternating first moment on the two centers of each DG element.
    static constexpr double centered[3][7] = {
        {1. / 64, -6. / 64, 15. / 64, 44. / 64, 15. / 64, -6. / 64, 1. / 64},
        {-1. / 60, 9. / 60, -45. / 60, 0, 45. / 60, -9. / 60, 1. / 60},
        {-1. / 12, 5. / 12, 1. / 12, -10. / 12, 1. / 12, 5. / 12, -1. / 12}};

    // For degrees 2 and 3, the LGL masses excite the alternating mode
    // even in the odd derivative channels. These antisymmetric rows
    // differentiate powers through six and annihilate (-1)^j j. Cubic
    // Hermite already cancels that moment and needs just seven points.
    static constexpr double odd[2][4] = {
        {163. / 320, 29. / 320, -83. / 960, 11. / 640}, {-3. / 4, 1. / 8, 1. / 4, -1. / 16}};

    // At a boundary use the local interpolation polynomial on interior
    // centers only. Its transpose is automatically included in deposition.
    static void edge(int n, int first, double x, int order, double weight, Row &row) {
        int const points = std::min(n, 5);
        int const start = std::clamp(int(x) - 2, 0, n - points);
        for (int i = start; i < start + points; ++i) {
            std::array<double, 4> c{1.};
            for (int j = start; j < start + points; ++j) {
                if (i == j)
                    continue;
                for (int d = order; d > 0; --d)
                    c[d] = ((x - j) * c[d] + d * c[d - 1]) / (i - j);
                c[0] *= (x - j) / (i - j);
            }
            row[i - first] += weight * c[order];
        }
    }

    template <int N>
    void prepare(int n, int base, double h) {
        using H = gravity::Hermite<N>;
        using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
        constexpr int left[4] = {-1, 0, 0, 1};
        for (int q = 0; q < 4; ++q) {
            int const l = base + left[q];
            double const t = .5 + Line::nodes[q] - left[q];
            for (int d = 0; d <= 1; ++d) {
                auto &row = d ? slope[q] : value[q];
                auto const w = H::weights(t, 1, d);
                if (l < 0 || l + 1 == n) {
                    edge(n, first, l + t, d, 1, row);
                } else {
                    for (int end = 0; end < 2; ++end)
                        for (int r = 0; r <= N; ++r) {
                            double const a = w[(N + 1) * end + r];
                            int const center = l + end;
                            bool const wide = N > 1 && r % 2;
                            int const radius = wide ? 4 : 3;
                            if (center < radius || center + radius >= n) {
                                edge(n, first, center, r, a, row);
                            } else if (wide) {
                                for (int j = 1; j <= 4; ++j) {
                                    double const v = a * odd[r / 2][j - 1];
                                    row[center + j - first] += v;
                                    row[center - j - first] -= v;
                                }
                            } else {
                                for (int j = 0; j < 7; ++j)
                                    row[center + j - 3 - first] += a * centered[r][j];
                            }
                        }
                }
                if (d)
                    for (double &v : row)
                        v /= h;
            }
        }
    }

    // For each channel remove the lower moment of the same parity,
    // normalize the leading derivative, and match its next even moment
    // over both passes. See benchmark/nodal_hermite.md for the derivation.
    struct Moment {
        double lower, gain, curvature;
    };
    static constexpr Moment moments[3][4] = {{{0, 1, 1. / 80}, {0, 40, 17. / 720}},
        {{0, 1, 13. / 1600}, {0, 800. / 23, 331. / 16560}, {1. / 160, 192000. / 103, 287. / 24720}},
        {{0, 1, 21. / 3200}, {0, 4800. / 149, 569. / 35760},
            {43. / 4800, 11520000. / 9061, 1793. / 167280},
            {21. / 2980, 643680000. / 431, 1279. / 172400}}};

    template <int N>
    void independent(int n, int base, double h, int channel) {
        using H = gravity::Hermite<N>;
        using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
        constexpr int left[4] = {-1, 0, 0, 1};
        auto const [lower, gain0, a0] = moments[N - 1][channel];
        // A difference of the lower channel adds derivative response without
        // reintroducing the moment removed by the subtraction.
        double const beta = channel >= 2 ? lower / 4 : 0;
        auto const low = moments[N - 1][channel % 2];
        double const added = beta / low.gain;
        double const gain = 1 / (1 / gain0 + added);
        double const a = gain * (a0 / gain0 + added * (low.curvature + lower / 2));
        double const scale = std::sqrt(gain);
        constexpr int radius = N == 1 ? 3 : 4;
        auto const polynomial = [](std::array<double, 5> const &coeff) {
            std::array<double, 2 * radius + 1> filter{};
            for (int p = radius; p >= 0; --p) {
                auto const prev = filter;
                for (int i = 0; i <= 2 * radius; ++i)
                    filter[i] = .5 * prev[i] -
                        .25 * ((i ? prev[i - 1] : 0) + (i == 2 * radius ? 0 : prev[i + 1]));
                filter[radius] += coeff[p];
            }
            return filter;
        };
        auto const filter = N == 1 ? polynomial({1, 4 * a, 0, -(1 + 4 * a), 0}) :
                                     polynomial({1, 4 * a, 0, -(4 + 12 * a), 3 + 8 * a});
        // -4t(1-t)^2(1+7t/3) with t=(2I-shift-shift^T)/4.
        auto const correction = polynomial({0, -4, -4. / 3, 44. / 3, -28. / 3});
        for (int q = 0; q < 4; ++q) {
            int const l = base + left[q];
            double const t = .5 + Line::nodes[q] - left[q];
            for (int d = 0; d <= 1; ++d) {
                auto &row = d ? slope[q] : value[q];
                if (l < 0 || l + 1 == n) {
                    if (channel == 0) {
                        edge(n, first, l + t, d, 1, row);
                        edge(n, first, l + t, d + 2, -a, row);
                    }
                } else {
                    auto const w = H::weights(t, 1, d);
                    for (int end = 0; end < 2; ++end) {
                        int const center = l + end;
                        int const index = (N + 1) * end + channel;
                        double const v =
                            scale * (w[index] - (channel >= 2 ? lower * w[index - 2] : 0.));
                        double const delta = channel >= 2 ? scale * beta * w[index - 2] : 0;
                        if (center < radius || center + radius >= n) {
                            edge(n, first, center, 0, v, row);
                            edge(n, first, center, 2, delta - a * v, row);
                        } else {
                            for (int j = 0; j <= 2 * radius; ++j)
                                row[center - radius + j - first] +=
                                    v * filter[j] + delta * correction[j];
                        }
                    }
                }
                if (d)
                    for (double &v : row)
                        v /= h;
            }
        }
    }

    HermiteTransfer(int n, int base, double h, int degree, int channel = -1) {
        int const radius = degree == 1 ? 3 : 4;
        count = std::min(n, 4 + 2 * radius);
        first = std::clamp(base - 1 - radius, 0, n - count);
        auto const make = [&]<int N>() {
            if (channel < 0)
                prepare<N>(n, base, h);
            else
                independent<N>(n, base, h, channel);
        };
        switch (degree) {
        case 1:
            make.template operator()<1>();
            break;
        case 2:
            make.template operator()<2>();
            break;
        case 3:
            make.template operator()<3>();
            break;
        }
    }
};

using Axis = std::span<HermiteTransfer const>;
inline gravity::Result solveChannel(Axis xs, Axis ys, Axis zs, int n, gravity::Solver &solver,
    auto const &rho, std::span<double> phi, std::span<std::array<double, 3>> g) {
    using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
    auto const &w = Line::weights;
    STELLAR_REGION(deposit);
    auto source = solver.scalarSource();
    std::fill(source.begin(), source.end(), 0.);
    int const m = xs.front().count;
    auto const elements = [&](auto const &visit) {
        std::size_t base = 0;
        for (auto const &x : xs)
            for (auto const &y : ys)
                for (auto const &z : zs) {
                    visit(base, x, y, z);
                    base += 64;
                }
    };
    // Scatter B^T W rho / h^3 in three contractions. Reuse each slice
    // before advancing, using the solver RHS for every channel.
    elements([&](std::size_t base, auto const &x, auto const &y, auto const &z) {
        double block[4][4][4];
        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b)
                for (int c = 0; c < 4; ++c)
                    block[a][b][c] = rho(base + 16 * a + 4 * b + c) * w[a] * w[b] * w[c];
        for (int i = 0; i < m; ++i) {
            double plane[4][4]{};
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                    for (int c = 0; c < 4; ++c)
                        plane[b][c] += x.value[a][i] * block[a][b][c];
            for (int j = 0; j < m; ++j) {
                double line[4]{};
                for (int b = 0; b < 4; ++b)
                    for (int c = 0; c < 4; ++c)
                        line[c] += y.value[b][j] * plane[b][c];
                auto const p = (std::size_t(x.first + i) * n + y.first + j) * n + z.first;
                for (int k = 0; k < m; ++k)
                    for (int c = 0; c < 4; ++c)
                        source[p + k] += z.value[c][k] * line[c];
            }
        }
    });
    STELLAR_REGION(poisson);
    auto const result = solver.solve(source);
    STELLAR_REGION(gather);
    elements([&](std::size_t base, auto const &x, auto const &y, auto const &z) {
        for (int i = 0; i < m; ++i) {
            double plane[4][4]{}, dy[4][4]{}, dz[4][4]{};
            for (int j = 0; j < m; ++j) {
                double line[4]{}, slope[4]{};
                auto const row = solver.potentialRow(x.first + i, y.first + j);
                for (int k = 0; k < m; ++k) {
                    double const f = row[z.first + k];
                    for (int c = 0; c < 4; ++c) {
                        line[c] += z.value[c][k] * f;
                        if (!g.empty())
                            slope[c] += z.slope[c][k] * f;
                    }
                }
                for (int b = 0; b < 4; ++b)
                    for (int c = 0; c < 4; ++c) {
                        plane[b][c] += y.value[b][j] * line[c];
                        if (!g.empty()) {
                            dy[b][c] += y.slope[b][j] * line[c];
                            dz[b][c] += y.value[b][j] * slope[c];
                        }
                    }
            }
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                    for (int c = 0; c < 4; ++c) {
                        auto const q = base + 16 * a + 4 * b + c;
                        phi[q] += x.value[a][i] * plane[b][c];
                        if (!g.empty()) {
                            g[q][0] -= x.slope[a][i] * plane[b][c];
                            g[q][1] -= x.value[a][i] * dy[b][c];
                            g[q][2] -= x.value[a][i] * dz[b][c];
                        }
                    }
        }
    });
    return result;
}

inline gravity::Result reciprocalGravity(Axis axis, int side, int n, gravity::Solver &solver,
    auto const &rho, std::span<double> phi, std::span<std::array<double, 3>> g) {
    std::fill(phi.begin(), phi.end(), 0.);
    std::fill(g.begin(), g.end(), std::array<double, 3>{});
    // Each component can be accumulated immediately. Reuse one scalar
    // hierarchy, its RHS and its James screening workspace for all solves.
    gravity::Result result{};
    auto const update = [](gravity::Convergence &maxima, gravity::Convergence current) {
        maxima.cycles = std::max(maxima.cycles, current.cycles);
        maxima.relativeResidual = std::max(maxima.relativeResidual, current.relativeResidual);
    };
    for (std::size_t a = 0; a < axis.size(); a += side)
        for (std::size_t b = 0; b < axis.size(); b += side)
            for (std::size_t c = 0; c < axis.size(); c += side) {
                auto const r = solveChannel(axis.subspan(a, side), axis.subspan(b, side),
                    axis.subspan(c, side), n, solver, rho, phi, g);
                update(result.final, r.final);
                update(result.screening, r.screening);
            }
    return result;
}
}    // namespace nodal::detail
