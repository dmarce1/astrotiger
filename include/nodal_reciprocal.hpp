#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

#include "dg/dg_nodal.hpp"
#include "gravity.hpp"
#include "gravity_hermite.hpp"
#include "stellar_profile.hpp"

namespace nodal::detail {

// One axis of a Q3 element. Fuse the grid-to-derivative stencils into
// the Hermite rows once. Four knots and at most six neighbors on either side.
struct HermiteTransfer {
    static constexpr int size = 16;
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
    static void edge(
        int n, int first, double x, int order, double weight, Row &row, int width = 5) {
        int const points = std::min(n, width);
        int const start = std::clamp(int(x) - 2, 0, n - points);
        for (int i = start; i < start + points; ++i) {
            std::array<double, 6> c{1.};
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

    // Two centers per element. About the first, the two half-weight endpoint
    // traces coincide at -1/2 and the interior nodes lie to the right. The
    // other phase reflects both the offset and the Hermite basis. See
    // benchmark/nodal_hermite_projection.md for the two-pass moment equations.
    struct Moment {
        double lower, gain, quadratic, quartic;
    };

    // In the odd pair use E = z^2 + oddSixth*z^6 + O(z^8), z = h*d/dx.
    // Compensate in the upper smooth row to keep its z^7 moment and gain.
    static constexpr double oddSixth = 3. / 8;

    template <int N>
    static constexpr Moment match(int channel) {
        using H = gravity::Hermite<N>;
        using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
        auto const moment = [](int j, int k) {
            double sum = 0;
            for (int q = 0; q < 3; ++q) {
                double const x = .5 + Line::nodes[q];
                double const t = q ? x : -x;
                double term = H::weights(t, 1, 0)[j] * Line::weights[q] * (q ? 1 : 2);
                if (!q && j % 2)
                    term = -term;
                for (int i = 1; i <= k; ++i)
                    term *= x / i;
                sum += term;
            }
            double const reflected = (j + k) % 2 ? -sum : sum;
            return .5 * (sum + reflected);
        };
        int const l = channel % 2;
        int const u = l + 2;
        double const leading = moment(l, l);
        double const m2 = moment(l, l + 2) / leading;
        double const m4 = moment(l, l + 4) / leading;
        double const c = u <= N ? moment(u, l) / leading : 0.;
        double const beta = c / 4;
        if (channel < 2) {
            double const f = (c - m2) / 2;
            return {0., 1 / leading, f, -(m4 + 2 * f * m2 + f * f + beta) / 2};
        }
        // Subtraction isolates the upper moment. The difference correction
        // passes through the upper filter only once in the round trip.
        auto const p = [&](int k) { return moment(u, k) - c * moment(l, k); };
        double const added = beta * leading;
        double const denom = 2 * p(u) + added;
        double const f = -(p(u + 2) + added * m2) / denom;
        double const sixth = l == 1 ? oddSixth : 0.;
        double const b =
            -(p(u + 4) + 2 * f * p(u + 2) + f * f * p(u) + added * (m4 + f * m2 + sixth)) / denom;
        return {c, 1 / (p(u) + added), f, b};
    }

    template <int N>
    static Moment projection(int channel) {
        static constexpr auto moments = [] {
            std::array<Moment, N + 1> m{};
            for (int j = 0; j <= N; ++j)
                m[j] = match<N>(j);
            return m;
        }();
        return moments[channel];
    }

    // Leave room for a complete scatter and gather on a finite mesh.
    static constexpr int support(int n) {
        return std::min(6, n / 4);
    }

    // Full degree-three first-channel filters. The free coefficients leave
    // the smooth and alternating matches unchanged. See nodal_hermite_mixed.md.
    struct FirstFilter {
        double cubic, a, b, g0, g2;
    };
    static constexpr FirstFilter firstFilters[] = {
        {-2.5, -1968, -944, 3.75, -880},    // pure first derivative
        {0.885, -4080.0287, 364.3528, 3.4153, -899.6426},    // two or three first derivatives
        {6.5107, -1051.299, 1150.4519, 3.1381, -1390.6127},    // one first derivative with higher transverse orders
    };

    // T=(2I-P-P^T)/4. Each factor (1-T) pairs adjacent phases, with a
    // double zero at the alternating frequency. Use all three in the bulk.
    using Filter = std::array<double, 13>;
    static constexpr Filter filter(
        int radius, int channel, double f, double b, bool difference, int degree,
        int variant = 0) {
        int const pairs = radius == 6 ? 3 : (radius == 5 || (radius == 4 && channel == 3) ? 2 : 1);
        double const x = pairs, y = x * (x + 1) / 2;
        double const e = y + x / 3 + 8. / 45;
        // T^3 = -z^6/64 + O(z^8). Its smooth coefficient is free for
        // the first derivative, including the shorter radius 4 and 5 rows.
        // Only degree three has a coupled upper odd channel.
        double high = pairs == 3 ? 10 : pairs == 2 ? 4 : 1;
        if (channel == 1) {
            double const full[] = {0, -6, 0, firstFilters[variant].cubic};
            high = radius == 6 ? full[degree] : radius == 5 ? (degree == 1 ? -5.5 : -4.) : .5;
        }
        double const correction = channel == 3 ? 64 * oddSixth : 0.;
        std::array<double, 4> const c = difference ?
            std::array<double, 4>{0., -4., -4 * (x + 1. / 3), -4 * e - correction} :
            std::array<double, 4>{1., x - 4 * f, y - 4 * (x + 1. / 3) * f + 16 * b,
                high - 4 * e * f + (x + 2. / 3) * 16 * b};
        Filter a{};
        for (int k = radius - pairs; k >= -pairs; --k) {
            auto const prev = a;
            for (int j = 0; j < 13; ++j)
                a[j] = .5 * prev[j] +
                    (k < 0 ? .25 : -.25) * ((j ? prev[j - 1] : 0.) + (j < 12 ? prev[j + 1] : 0.));
            if (k >= 0)
                a[6] += c[k];
        }
        return a;
    }

    // Spectral corrections for full-width rows. The same rows supply
    // deposition and return. See benchmark/nodal_hermite_spectrum.md.
    template <int N>
    static void addFirst(double *center, typename gravity::Hermite<N>::Row const &w, int end,
        int variant = 0) {
        int const i = (N + 1) * end;
        // (P-P^T)/2 T^3 (1-T)^2. The even bases have zero constant
        // phase difference, giving a sixth-order zero in the deposit.
        constexpr Filter skew{1, -2, -4, 10, 5, -20, 0, 20, -5, -10, 4, 2, -1};
        double const scale = [&] {
            if constexpr (N == 1)
                return -5.5 * w[i];
            else if constexpr (N == 2)
                return -2.75 * w[i] - 192 * w[i + 2];
            else {
                auto const &p = firstFilters[variant];
                return p.g0 * w[i] + p.g2 * w[i + 2];
            }
        }() / 2048;
        for (int j = 0; j < 13; ++j)
            center[j - 6] += scale * skew[j];

        if constexpr (N == 3) {
            // U = T^4 (1-T)^2, V = T^5 (1-T). Both start at z^8.
            // The two rational factors cancel the constant and quadratic
            // alternating moments of the odd Hermite bases.
            constexpr Filter u{1, -4, 2, 12, -17, -8, 28, -8, -17, 12, 2, -4, 1};
            constexpr Filter v{-1, 8, -26, 40, -15, -48, 84, -48, -15, 40, -26, 8, -1};
            double const first = w[i + 1], odd = w[i + 3] - first / 32;
            auto const &p = firstFilters[variant];
            double const a = p.a, b = p.b;
            double const cu = (a * odd - b * (769. / 15360) * first) / 4096;
            double const cv = b * odd / 4096;
            for (int j = 0; j < 13; ++j)
                center[j - 6] += cu * u[j] + cv * v[j];
        }
    }

    template <int N>
    void independent(int n, int base, double h, int channel, int variant) {
        using H = gravity::Hermite<N>;
        using Line = DgNodal<double, 1, 4, Quadrature::gaussLobatto>;
        constexpr int left[4] = {-1, 0, 0, 1};
        auto const [lower, gain, f, b] = projection<N>(channel);
        double const beta = lower / 4;
        double const scale = std::sqrt(gain);
        int const radius = support(n);
        int const outer = radius == 6 ? 7 : 5;
        // Reuse the same few stencils at all quadrature nodes, both for
        // values and for derivatives of the Hermite basis.
        std::array<Filter, 4> smooth, correction;
        for (int k = 3; k <= radius; ++k) {
            smooth[k - 3] = filter(k, channel, f, b, false, N, variant);
            if (channel >= 2)
                correction[k - 3] = filter(k, channel, f, b, true, N);
        }
        for (int q = 0; q < 4; ++q) {
            int const l = base + left[q];
            double const t = .5 + Line::nodes[q] - left[q];
            for (int d = 0; d <= 1; ++d) {
                auto &row = d ? slope[q] : value[q];
                if (l < 0 || l + 1 == n) {
                    if (channel == 0) {
                        edge(n, first, l + t, d, 1, row, outer);
                        edge(n, first, l + t, d + 2, f, row, outer);
                        if (outer > 5)
                            edge(n, first, l + t, d + 4, b, row, outer);
                    }
                } else {
                    auto const w = H::weights(t, 1, d);
                    for (int end = 0; end < 2; ++end) {
                        int const center = l + end;
                        int const index = (N + 1) * end + channel;
                        double const v =
                            scale * (w[index] - (channel >= 2 ? lower * w[index - 2] : 0.));
                        double const delta = channel >= 2 ? scale * beta * w[index - 2] : 0;
                        int const reach = std::min({center, n - 1 - center, radius});
                        if (reach < 3) {
                            edge(n, first, center, 0, v, row);
                            edge(n, first, center, 2, delta + f * v, row);
                            edge(n, first, center, 4, b * v, row);
                        } else {
                            for (int j = -reach; j <= reach; ++j)
                                row[center + j - first] += v * smooth[reach - 3][6 + j] +
                                    (channel >= 2 ? delta * correction[reach - 3][6 + j] : 0.);
                            if (reach == 6 && channel == 1)
                                addFirst<N>(row.data() + (center - first), w, end, variant);
                        }
                    }
                }
                if (d)
                    for (double &v : row)
                        v /= h;
            }
        }
    }

    HermiteTransfer(int n, int base, double h, int degree, int channel = -1, int variant = 0) {
        int const radius = channel < 0 ? (degree == 1 ? 3 : 4) : support(n);
        count = std::min(n, 4 + 2 * radius);
        first = std::clamp(base - 1 - radius, 0, n - count);
        auto const make = [&]<int N>() {
            if (channel < 0)
                prepare<N>(n, base, h);
            else
                independent<N>(n, base, h, channel, variant);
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

// Select the first-derivative row by the other two tensor indices. Use
// the same permutation-invariant rule on all axes and both transfers.
constexpr int transferIndex(int j, int b, int c, bool mixed) {
    if (!mixed || j != 1 || (b == 0 && c == 0))
        return j;
    return b == 1 || c == 1 ? 4 : 5;
}

struct Transfers {
    std::vector<HermiteTransfer> rows;
    int side = 0;
    int count = 0;

    Axis operator()(int j, int b, int c) const {
        int const index = transferIndex(j, b, c, rows.size() > std::size_t(count * side));
        return Axis(rows).subspan(index * side, side);
    }
};

inline Transfers makeTransfers(int side, int n, double h, int degree, bool independent) {
    Transfers table;
    table.side = side;
    table.count = independent ? degree + 1 : 1;
    bool const mixed = table.count == 4 && HermiteTransfer::support(n) == 6;
    int const sets = table.count + (mixed ? 2 : 0);
    table.rows.reserve(side * sets);
    for (int i = 0; i < sets; ++i) {
        int const channel = i >= table.count ? 1 : (independent ? i : -1);
        int const variant = i >= table.count ? i - table.count + 1 : 0;
        for (int e = 0; e < side; ++e)
            table.rows.emplace_back(n, n / 2 - side + 2 * e, h, degree, channel, variant);
    }
    return table;
}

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

inline gravity::Result reciprocalGravity(Transfers const &axis, int n, gravity::Solver &solver,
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
    // Add the small derivative contributions before the dominant potential.
    for (int a = axis.count - 1; a >= 0; --a)
        for (int b = axis.count - 1; b >= 0; --b)
            for (int c = axis.count - 1; c >= 0; --c) {
                auto const r = solveChannel(axis(a, b, c), axis(b, a, c), axis(c, a, b), n, solver,
                    rho, phi, g);
                update(result.final, r.final);
                update(result.screening, r.screening);
            }
    return result;
}
}    // namespace nodal::detail
