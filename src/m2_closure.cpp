// Frequency-integrated entropy law of Monreal & Frank (2008), equations 14–15.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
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

    // The two masses are w/(a +/- b)^4. Factor their difference
    // to retain tiny fluxes, then form the derivative weights
    // 4 w/(a +/- b)^5 using the same reciprocal.
    Pair massPair(double const a, double const b, double const weight) {
        double const inverse = 1 / ((a + b) * (a - b));
        double const factor = 2 * weight * sqr(sqr(inverse));
        double const sum = a * a + b * b, cross = 2 * a * b;
        double const even = factor * (sum * sum + cross * cross);
        double const odd = -2 * factor * sum * cross;
        return Pair{
            even, odd, 4 * inverse * (a * even - b * odd), 4 * inverse * (a * odd - b * even)};
    }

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
                double const a = std::inner_product(m.begin(), m.begin() + 6, alpha.begin(), 0.0);
                double const b = x * alpha[6] + y * alpha[7] + z * alpha[8];
                if (!(a > std::abs(b))) {
                    return false;
                }
                accumulate(m, massPair(a, b, weight));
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
    template <std::size_t D>
    bool solve(std::array<std::array<double, D>, D>& h, std::array<double, D>& step) {
        for (std::size_t i = 0; i < D; ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                for (std::size_t k = 0; k < j; ++k) {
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
        for (std::size_t i = D; i-- > 0;) {
            for (std::size_t j = i + 1; j < D; ++j) {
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

    using Slab = std::array<double, 3>;

    // For m = (1, mu, mu^2), H_ij depends only on i+j. Accumulate Qxxx
    // alongside the residual so no extra angular pass is needed at convergence.
    struct SlabIntegral {
        Slab residual;
        std::array<Slab, 3> h;
        double third, objective;

        bool evaluate(Slab const& alpha, double const f, double const p) {
            double h0 = 0, h1 = 0, h2 = 0, h3 = 0, h4 = 0;
            double energy = 0, flux = 0, pressure = 0;
            third = 0;
            for (int i = n / 2; i < n; ++i) {
                double const mu = Rule::nodes[i], mu2 = mu * mu;
                double const a = alpha[0] + mu2 * alpha[2], b = mu * alpha[1];
                if (!(a > std::abs(b))) {
                    return false;
                }
                Pair const pair = massPair(a, b, Rule::weights[i] * 0.5);
                double const odd = mu * pair.odd;
                energy += pair.even;
                flux += odd;
                pressure += mu2 * pair.even;
                third += mu2 * odd;
                h0 += pair.hEven;
                h1 += mu * pair.hOdd;
                h2 += mu2 * pair.hEven;
                h3 += mu2 * (mu * pair.hOdd);
                h4 += mu2 * mu2 * pair.hEven;
            }
            h = {{{h0, 0, 0}, {h1, h2, 0}, {h2, h3, h4}}};
            residual = {energy - 1, flux - f, pressure - p};
            objective = alpha[0] * (1 + energy / 3) + alpha[1] * (f + flux / 3) +
                alpha[2] * (p + pressure / 3);
            return true;
        }
    };

    // Monreal & Frank eq. (30), with the fixed Gauss rule and the same
    // convex dual and positive line search as the full angular inversion.
    double slabThird(double const f, double const p, Slab* multipliers = nullptr) {
        if (std::abs(p - f * f) <= kRoundoff) {
            return f * f * f;    // One direction cosine, eq. (21).
        }
        if (!(p > f * f && p > sqr(Rule::nodes[n / 2]) && p < sqr(Rule::nodes.back()))) {
            throw std::domain_error("Unresolved M2 slab moments on the polar grid");
        }
        if (f == 0 && !multipliers) {
            return 0;
        }
        Slab alpha{1, 0, 0};
        double const diff = 1.0 / 3 - p;
        // The initial isotropic Hessian is H_ij=4/(i+j+1) for even i+j.
        Slab step{-15.0 / 16 * diff, -0.75 * f, 45.0 / 16 * diff};
        SlabIntegral fit;
        fit.residual = {0, -f, diff};
        fit.objective = 4.0 / 3;
        for (int iteration = 0; iteration < 64; ++iteration) {
            double const descent =
                std::inner_product(step.begin(), step.end(), fit.residual.begin(), 0.0);
            double const scale = std::abs(fit.objective) + std::abs(alpha[0]) +
                std::abs(f * alpha[1]) + std::abs(p * alpha[2]);
            double const bound = fit.objective + kRoundoff * scale;
            double fraction = 1;
            while (true) {
                Slab const trial{alpha[0] + fraction * step[0], alpha[1] + fraction * step[1],
                    alpha[2] + fraction * step[2]};
                if (fit.evaluate(trial, f, p) &&
                    fit.objective <= bound - 1e-4 * fraction * descent) {
                    alpha = trial;
                    break;
                }
                fraction *= 0.5;
                if (fraction < 1e-10) {
                    throw std::domain_error("M2 slab line search failed");
                }
            }
            if (std::abs(fit.residual[0]) <= 3e-13 &&
                std::abs(fit.residual[1]) <= 3e-13 * std::abs(f) &&
                std::abs(fit.residual[2]) <= 3e-13) {
                if (multipliers) {
                    *multipliers = alpha;
                }
                return fit.third;
            }
            step = fit.residual;
            if (!solve(fit.h, step)) {
                break;
            }
        }
        throw std::domain_error("Unresolved M2 slab state on the polar grid");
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

ThirdMoment closeM2Slab(M2 const& u) {
    double const energy = u[0];
    if (u == M2{}) {
        return {};
    }
    double const tolerance = kRoundoff * energy;
    if (!(energy > 0 && std::isfinite(energy) && std::abs(u[1]) - energy <= tolerance &&
            u[4] >= -tolerance && u[4] - energy <= tolerance)) {
        throw std::domain_error("Invalid M2 slab moments");
    }
    ThirdMoment result;
    if (u[2] == 0 && u[3] == 0 && u[5] == 0 && u[6] == 0 && u[8] == 0 &&
        std::abs(u[7] - 0.5 * (energy - u[4])) <= tolerance) {
        if (std::abs(u[4] - energy) <= tolerance) {
            // Counterstreaming axial rays, eq. (28). Preserve the exact
            // identity Qxxx = Hx even when the DG trace differs by an ulp.
            result.q[0] = u[1];
            return result;
        }
        double const xxx = energy * slabThird(u[1] / energy, u[4] / energy);
        result.q[0] = xxx;
        result.q[3] = result.q[5] = 0.5 * (u[1] - xxx);
        return result;
    }
    // (x',y',z')=(y,z,x) keeps the same polar rule for nonsymmetric input.
    M2 const rotated{energy, u[2], u[3], u[1], u[7], u[8], u[5], energy - u[4] - u[7], u[6]};
    auto const q = closeM2(rotated);
    int index = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            for (int k = j; k < 3; ++k) {
                result.q[index++] = q((i + 2) % 3, (j + 2) % 3, (k + 2) % 3);
            }
        }
    }
    return result;
}

std::array<double, 3> outgoingM2Slab(
    double const energy, double const flux, double const pressure, int const outward) {
    if (outward != -1 && outward != 1) {
        throw std::invalid_argument("M2 slab normal must be -1 or 1");
    }
    if (energy == 0 && flux == 0 && pressure == 0) {
        return {};
    }
    if (!(energy > 0 && std::isfinite(energy) && std::abs(flux) <= energy &&
            pressure >= 0 && pressure <= energy)) {
        throw std::domain_error("Invalid M2 slab boundary moments");
    }
    double const f = flux / energy, p = pressure / energy;
    if (1 - p <= kRoundoff) {
        double const ray = 0.5 * (energy + outward * flux);
        return {outward * ray, ray, outward * ray};
    }
    if (std::abs(p - f * f) <= kRoundoff) {
        return outward * f > 0 ? Slab{flux, pressure, pressure * f} : Slab{};
    }
    if (f == 0 && std::abs(p - 1.0 / 3) <= kRoundoff) {
        return {outward * energy / 4, energy / 6, outward * energy / 8};
    }

    Slab alpha{};
    slabThird(f, p, &alpha);
    // Map the whole Gauss rule to the outgoing half to integrate mu^j I(mu)
    // without introducing a discontinuity at zero into the quadrature.
    Slab result{};
    for (int i = 0; i < n; ++i) {
        double const mu = outward * 0.5 * (1 + Rule::nodes[i]);
        double const z = alpha[0] + mu * (alpha[1] + mu * alpha[2]);
        if (!(z > 0)) {
            throw std::domain_error("Unresolved M2 slab boundary intensity");
        }
        double const h = 0.25 * Rule::weights[i] * mu / sqr(sqr(z));
        result[0] += h;
        result[1] += mu * h;
        result[2] += mu * mu * h;
    }
    for (auto& moment : result) {
        moment *= energy;
    }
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
