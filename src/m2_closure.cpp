// Frequency-integrated entropy law of Monreal & Frank (2008), equations 14–15.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>

#include "dg/dg_matrices.hpp"
#include "m2_closure.hpp"

namespace radiation {
namespace {

    using Matrix = std::array<M2, 9>;
    constexpr double kRoundoff = 64 * std::numeric_limits<double>::epsilon();

#ifndef ASTROTIGER_M2_LATITUDES
#define ASTROTIGER_M2_LATITUDES 64
#endif
    constexpr int n = ASTROTIGER_M2_LATITUDES;
    static_assert(n >= 4 && n % 2 == 0);
    using Rule = dg_detail::Rule<n, Quadrature::gaussLegendre>;

    double dot(M2 const& a, M2 const& b) {
        return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
    }

    struct Pair {
        double even, odd, hEven, hOdd;
    };

    auto const ring = [] {
        std::array<std::array<double, 2>, 2 * n> result;
        for (int j = 0; j < 2 * n; ++j) {
            double const phi = (j + 0.5) * std::numbers::pi / n;
            result[j] = {std::cos(phi), std::sin(phi)};
        }
        return result;
    }();

    // Pair n and -n and group the even basis entries before the three odd
    // ones. Store only the latitude and azimuth rules, never the product.
    bool integrate(M2 const& alpha, auto const& accumulate) {
        for (int i = n / 2; i < n; ++i) {
            double const z = Rule::nodes[i];
            double const r = std::sqrt(1 - z * z);
            double const weight = Rule::weights[i] / (4 * n);
            for (auto const& [cosine, sine] : ring) {
                double const x = r * cosine, y = r * sine;
                M2 const m{1, x * x, x * y, x * z, y * y, y * z, x, y, z};
                // The two masses are w/(a +/- b)^4. Factor their difference
                // to retain tiny fluxes, then form the derivative weights
                // 4 w/(a +/- b)^5 using the same reciprocal.
                double const a = std::inner_product(m.begin(), m.begin() + 6, alpha.begin(), 0.0);
                double const b = x * alpha[6] + y * alpha[7] + z * alpha[8];
                if (!(a > std::abs(b))) {
                    return false;
                }
                double const inverse = 1 / ((a + b) * (a - b));
                double const factor = 2 * weight * sqr(sqr(inverse));
                double const sum = a * a + b * b, cross = 2 * a * b;
                double const even = factor * (sum * sum + cross * cross);
                double const odd = -2 * factor * sum * cross;
                accumulate(m,
                    Pair{even, odd, 4 * inverse * (a * even - b * odd),
                        4 * inverse * (a * odd - b * even)});
            }
        }
        return true;
    }

    // Residual = -gradient of alpha.U + sum w/(3 z^3).
    // H = sum (4 w/z^5) m m^T is positive definite in the interior.
    bool derivatives(
        M2 const& alpha, M2 const& target, M2& residual, Matrix& h, double& objective) {
        residual = {};
        h = {};
        if (!integrate(alpha, [&](M2 const& m, Pair const& p) {
                for (int i = 0; i < 9; ++i) {
                    residual[i] += m[i] * (i < 6 ? p.even : p.odd);
                    double const weight = m[i] * (i < 6 ? p.hEven : p.hOdd);
                    for (int j = 0; j <= std::min(i, 5); ++j) {
                        h[i][j] += weight * m[j];
                    }
                }
            })) {
            return false;
        }
        // n_i n_j is itself an even basis entry, with zz from the trace.
        h[6][6] = h[1][0];
        h[7][6] = h[2][0];
        h[8][6] = h[3][0];
        h[7][7] = h[4][0];
        h[8][7] = h[5][0];
        h[8][8] = h[0][0] - h[1][0] - h[4][0];
        objective = dot(alpha, target) + dot(alpha, residual) / 3;
        for (int i = 0; i < 9; ++i) {
            residual[i] -= target[i];
        }
        return true;
    }

    // In-place Cholesky and triangular solves. An unresolved pivot near
    // the edge of the discrete cone is a failed closure.
    bool solve(Matrix& h, M2& step) {
        for (int i = 0; i < 9; ++i) {
            for (int j = 0; j < i; ++j) {
                for (int k = 0; k < j; ++k) {
                    h[i][j] -= h[i][k] * h[j][k];
                }
                h[i][j] /= h[j][j];
                h[i][i] -= h[i][j] * h[i][j];
                step[i] -= h[i][j] * step[j];
            }
            if (!(h[i][i] > 0)) {
                return false;
            }
            h[i][i] = std::sqrt(h[i][i]);
            step[i] /= h[i][i];
        }
        for (int i = 8; i >= 0; --i) {
            for (int j = i + 1; j < 9; ++j) {
                step[i] -= h[j][i] * step[j];
            }
            step[i] /= h[i][i];
        }
        return true;
    }

    bool invert(M2 const& target, M2& alpha) {
        double const flux =
            std::max({std::abs(target[6]), std::abs(target[7]), std::abs(target[8])});
        alpha = {1};
        M2 residual{0, 1.0 / 3 - target[1], -target[2], -target[3], 1.0 / 3 - target[4], -target[5],
            -target[6], -target[7], -target[8]};
        Matrix h;
        double objective = 4.0 / 3;
        for (int iteration = 0; iteration < 64; ++iteration) {
            bool done = true;
            for (int i = 0; i < 9; ++i) {
                done &= std::abs(residual[i]) <= 3e-13 * (i < 6 ? 1.0 : flux);
            }
            if (done) {
                return true;
            }
            M2 step = residual;
            if (iteration == 0) {
                // At isotropy H = 4 <m m^T>. Its inverse scales degree-one
                // harmonics by 3/4 and traceless quadratic forms by 15/8.
                double const zz = -1.875 * (residual[1] + residual[4]);
                step = {zz, 1.875 * residual[1] - zz, 3.75 * residual[2], 3.75 * residual[3],
                    1.875 * residual[4] - zz, 3.75 * residual[5], 0.75 * residual[6],
                    0.75 * residual[7], 0.75 * residual[8]};
            } else if (!solve(h, step)) {
                return false;
            }
            double const descent = dot(residual, step);
            if (!(descent > 0)) {
                return false;
            }
            // Backtrack on the convex dual, maintaining positive z at every
            // node. Keep the accepted gradient and Hessian for the next step.
            // The two dot products in the dual can lose digits for a
            // narrow distribution with large, nearly cancelling multipliers.
            double scale = std::abs(objective);
            for (int i = 0; i < 9; ++i) {
                scale += std::abs(alpha[i] * target[i]);
            }
            double const bound = objective + kRoundoff * scale;
            double fraction = 1;
            M2 trial;
            while (true) {
                for (int i = 0; i < 9; ++i) {
                    trial[i] = alpha[i] + fraction * step[i];
                }
                if (derivatives(trial, target, residual, h, objective) &&
                    objective <= bound - 1e-4 * fraction * descent) {
                    break;
                }
                fraction *= 0.5;
                if (fraction < 1e-10) {
                    return false;
                }
            }
            alpha = trial;
        }
        return false;
    }

    // If C = P - f f^T has rank one, the only possible directions are the
    // endpoints of a chord n = f + t e. On the sphere, t^2 + 2 (f.e)t =
    // tr C, so <t^3> = -2 (f.e) tr C. Rank zero is a single beam.
    bool beams(M2 const& t, double const energy, ThirdMoment& result) {
        auto const* f = t.data() + 6;
        double c[3][3] = {{t[1], t[2], t[3]}, {t[2], t[4], t[5]}, {t[3], t[5], 1 - t[1] - t[4]}};
        int pivot = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                c[i][j] -= f[i] * f[j];
            }
            if (c[i][i] < -kRoundoff) {
                throw std::domain_error("Negative M2 angular variance");
            }
            if (c[i][i] > c[pivot][pivot]) {
                pivot = i;
            }
        }
        double const d = c[pivot][pivot];
        double const inv = d > kRoundoff ? 1 / d : 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j <= i; ++j) {
                if (std::abs(c[i][j] - inv * c[i][pivot] * c[pivot][j]) > kRoundoff) {
                    return false;
                }
            }
        }
        double const trace = c[0][0] + c[1][1] + c[2][2];
        int index = 0;
        for (int i = 0; i < 3; ++i) {
            double const skew =
                trace > kRoundoff ? 2 * std::inner_product(c[i], c[i] + 3, f, 0.0) / trace : 0;
            for (int j = i; j < 3; ++j) {
                for (int k = j; k < 3; ++k) {
                    result.q[index++] = energy *
                        (f[i] * f[j] * f[k] + (f[i] - skew) * c[j][k] + f[j] * c[i][k] +
                            f[k] * c[i][j]);
                }
            }
        }
        return true;
    }

}    // namespace

ThirdMoment closeM2(M2 const& u) {
    double const energy = u[0];
    if (u == M2{}) {
        return {};
    }
    if (!(energy > 0 && std::isfinite(energy))) {
        throw std::domain_error("Invalid M2 energy");
    }
    M2 target{1, u[4], u[5], u[6], u[7], u[8], u[1], u[2], u[3]};
    for (int i = 1; i < 9; ++i) {
        if (!(std::abs(target[i]) <= energy)) {
            throw std::domain_error("Invalid M2 moment");
        }
        target[i] /= energy;
    }
    ThirdMoment result;
    if (beams(target, energy, result)) {
        return result;
    }
    M2 alpha;
    double const zz = 1 - target[1] - target[4];
    if (!(zz > sqr(Rule::nodes[n / 2]) && zz < sqr(Rule::nodes.back())) || !invert(target, alpha)) {
        throw std::domain_error("Unresolved gray M2 state on the angular grid");
    }

    if (alpha[6] == 0 && alpha[7] == 0 && alpha[8] == 0) {
        return result;
    }
    // Seven independent components. Recover the other three from Q_ijj = F_i/c.
    auto& q = result.q;
    if (!integrate(alpha, [&](M2 const& m, Pair const& p) {
            double const xx = m[1] * p.odd, yy = m[4] * p.odd;
            q[0] += xx * m[6];
            q[1] += xx * m[7];
            q[2] += xx * m[8];
            q[3] += yy * m[6];
            q[4] += m[2] * p.odd * m[8];
            q[6] += yy * m[7];
            q[7] += yy * m[8];
        })) {
        throw std::domain_error("Nonpositive M2 multiplier");
    }
    for (double& value : q) {
        value *= energy;
    }
    q[5] = u[1] - q[0] - q[3];
    q[8] = u[2] - q[1] - q[6];
    q[9] = u[3] - q[2] - q[7];
    return result;
}

M2 m2Flux(M2 const& u, ThirdMoment const& q, int const dimension) {
    if (dimension < 0 || dimension >= 3) {
        throw std::out_of_range("Invalid M2 flux direction");
    }
    double const p[3][3] = {
        {u[4], u[5], u[6]}, {u[5], u[7], u[8]}, {u[6], u[8], u[0] - u[4] - u[7]}};
    auto const& row = p[dimension];
    return {u[dimension + 1], row[0], row[1], row[2], q(0, 0, dimension), q(0, 1, dimension),
        q(0, 2, dimension), q(1, 1, dimension), q(1, 2, dimension)};
}

M2 m2Flux(M2 const& u, int const dimension) {
    return m2Flux(u, closeM2(u), dimension);
}

}    // namespace radiation
