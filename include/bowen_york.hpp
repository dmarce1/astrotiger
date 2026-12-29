#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

class BowenYork {
    using Tensor = std::array<double, 6>;

    struct Row {
        double lo, hi, width;
    };

    struct Coeff {
        double bl, source, diag;
    };

    int n;
    double d, m, p;
    std::vector<double> x, u;

    std::size_t index(int i, int j, int k) const {
        return (std::size_t(k) * n + j) * n + i;
    }

    static int mirror(int i) {
        return i < 0 ? -(i + 1) : i;
    }

    std::pair<double, Tensor> seed(double X, double Y, double Z) const {
        Tensor a{};
        double bl = 1.0;
        for (double const sign : {-1.0, 1.0}) {
            double const dx = X - sign * d;
            double const ir = 1.0 / std::sqrt(dx * dx + Y * Y + Z * Z);
            double const l = dx * ir, b = Y * ir, c = Z * ir;
            double const q = 1.5 * sign * p * ir * ir;
            bl += 0.5 * m * ir;
            a[0] += q * b * (l * l - 1.0);
            a[1] += q * l * (1.0 + b * b);
            a[2] += q * l * b * c;
            a[3] += q * b * (1.0 + b * b);
            a[4] += q * c * (1.0 + b * b);
            a[5] += q * b * (c * c - 1.0);
        }
        return {bl, a};
    }

    static double seventh(double t) {
        double const t2 = t * t;
        return t2 * t2 * t2 * t;
    }

public:
    int sweeps = 0;
    double residual = 0.0, adm = 0.0;

    double coordinate(int i) const {
        double const v = x.at(mirror(i));
        return i < 0 ? -v : v;
    }

    // Signed indices -n ... n-1. Components xx, xy, xz, yy, yz, zz.
    std::pair<double, Tensor> initial(int i, int j, int k) const {
        auto [bl, a] = seed(coordinate(i), coordinate(j), coordinate(k));
        double const psi = bl + u[index(mirror(i), mirror(j), mirror(k))];
        double const W = 1.0 / (psi * psi);
        double const scale = W * W * W;
        for (double &v : a) {
            v *= scale;
        }
        return {W, a};
    }

    BowenYork(int N, double h, double L, double halfsep, double mass,
              double momentum)
        : n(N), d(halfsep), m(mass), p(momentum) {
        if (n < 2 || !(h > 0 && L >= n * h && d > 0 && d < L && m > 0)
            || !std::isfinite(L) || !std::isfinite(m) || !std::isfinite(p)
            || std::size_t(n) > std::vector<Coeff>().max_size() / n / n) {
            throw std::invalid_argument("Invalid Bowen-York grid or parameters");
        }
        std::size_t const nn = std::size_t(n) * n;
        x.resize(n);
        u.resize(nn * n);
        for (int i = 0; i < n; ++i) {
            double const t = i + 0.5;
            x[i] = h * t + (L - n * h) * std::pow(t / n, 9);
        }

        adm = 2.0 * m;
        if (p == 0.0) {
            return;
        }

        std::vector<Row> row(n);
        double invsum = 0.0;
        for (int i = 0; i < n; ++i) {
            double const left = i ? 0.5 * (x[i - 1] + x[i]) : 0.0;
            double const right = i + 1 < n ? 0.5 * (x[i] + x[i + 1]) : L;
            double const w = right - left;
            double const lo = i ? 1.0 / (x[i] - x[i - 1]) : 0.0;
            double const hi = i + 1 < n ? 1.0 / (x[i + 1] - x[i]) : 0.0;
            row[i] = {lo / w, hi / w, w};
            invsum += lo;
        }
        // At the face, du/dn = -L u_face / r_face^2.
        // Eliminate u_face using the center-to-face distance.
        auto const diagonal = [&](int i, int j, int k) {
            double v = row[i].lo + row[i].hi;
            if (i == n - 1) {
                double const r2 = L * L + x[j] * x[j] + x[k] * x[k];
                v += L / (row[i].width * (r2 + L * (L - x[i])));
            }
            return v;
        };

        std::vector<Coeff> coeff(u.size());
        double peak = 0.0;
        for (int k = 0; k < n; ++k) {
            for (int j = 0; j < n; ++j) {
                for (int i = 0; i < n; ++i) {
                    auto const [bl, a] = seed(x[i], x[j], x[k]);
                    double const s = 0.125 * (a[0] * a[0] + a[3] * a[3]
                        + a[5] * a[5] + 2.0 * (a[1] * a[1] + a[2] * a[2]
                        + a[4] * a[4]));
                    double const D = diagonal(i, j, k) + diagonal(j, i, k)
                        + diagonal(k, i, j);
                    coeff[index(i, j, k)] = {bl, s, D};
                    peak = std::max(peak, s * seventh(1.0 / bl));
                }
            }
        }

        // Heuristic SOR weight. Convergence is checked independently.
        double const omega = 2.0 / (1.0 + std::sqrt(0.35 / (L * invsum)));
        auto const pass = [&](bool update) {
            double worst = 0.0, step = 0.0, integral = 0.0;
            for (int k = 0; k < n; ++k) {
                for (int j = 0; j < n; ++j) {
                    for (int i = 0; i < n; ++i) {
                        std::size_t const t = index(i, j, k);
                        auto const &c = coeff[t];
                        double const inv = 1.0 / (c.bl + u[t]);
                        double const source = c.source * seventh(inv);
                        double sum = 0.0;
                        if (i) sum += row[i].lo * u[t - 1];
                        if (i + 1 < n) sum += row[i].hi * u[t + 1];
                        if (j) sum += row[j].lo * u[t - n];
                        if (j + 1 < n) sum += row[j].hi * u[t + n];
                        if (k) sum += row[k].lo * u[t - nn];
                        if (k + 1 < n) sum += row[k].hi * u[t + nn];
                        double const R = sum - c.diag * u[t] + source;
                        double const du = R / (c.diag + 7.0 * source * inv);
                        if (!std::isfinite(du)) {
                            throw std::runtime_error("Nonfinite puncture correction");
                        }
                        if (update) {
                            u[t] = std::max(0.0, u[t] + omega * du);
                        } else {
                            worst = std::max(worst, std::abs(R));
                            step = std::max(step, std::abs(du));
                            integral += source * row[i].width * row[j].width
                                * row[k].width;
                        }
                    }
                }
            }
            if (!update) {
                residual = worst;
                adm = 2.0 * m + (4.0 / std::numbers::pi) * integral;
            }
            return worst <= 1e-8 * peak && step <= 1e-11;
        };

        for (sweeps = 1; sweeps <= 30000; ++sweeps) {
            pass(true);
            if (sweeps % 16 == 0 && pass(false)) {
                return;
            }
        }
        throw std::runtime_error("Bowen-York solve failed residual checks");
    }
};
