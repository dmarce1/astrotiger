// Frequency-integrated entropy law of Monreal & Frank (2008), equations 14–15.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <numeric>
#include <stdexcept>

#include "dg/dg_matrices.hpp"
#include "gray_boundary.hpp"
#include "gray_simd.hpp"
#include "m2_closure.hpp"
#include "m2_predict.hpp"

namespace radiation {
namespace {

    using Matrix = std::array<M2, 9>;
    constexpr double kRoundoff = kMomentRoundoff<double>;

#ifndef ASTROTIGER_M2_LATITUDES
#define ASTROTIGER_M2_LATITUDES 64
#endif
    constexpr int n = ASTROTIGER_M2_LATITUDES;
    static_assert(n >= 4 && n % 2 == 0);
    using Rule = dg_detail::Rule<n, Quadrature::gaussLegendre>;

    double dot(M2 const& a, M2 const& b) {
        return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
    }

    using Angles = gray::angular::Pack<2 * n>;

    // Residual = -gradient of alpha.U + sum w/(3 z^3).
    // H = sum (4 w/z^5) m m^T is positive definite in the interior.
    bool derivatives(
        M2 const& alpha, M2 const& target, M2& residual, Matrix& h, double& objective) {
        // Accumulate the 39 independent lower-triangular entries across
        // azimuths. Reduce once per trial before the scalar Newton solve.
        std::array<Angles, 9> sum{};
        std::array<Angles, 39> gram{};
        if (!gray::angular::sphere<Rule, Angles>(alpha, [&](auto const& m, auto const& p) {
                int entry = 0;
                for (int i = 0; i < 9; ++i) {
                    sum[i] += m[i] * (i < 6 ? p.even : p.odd);
                    Angles const weight = m[i] * (i < 6 ? p.hEven : p.hOdd);
                    for (int j = 0; j <= std::min(i, 5); ++j) {
                        gram[entry++] += weight * m[j];
                    }
                }
            })) {
            return false;
        }
        int entry = 0;
        for (int i = 0; i < 9; ++i) {
            residual[i] = std::experimental::reduce(sum[i]);
            for (int j = 0; j <= std::min(i, 5); ++j) {
                h[i][j] = std::experimental::reduce(gram[entry++]);
            }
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
            // A resolved diffusion flux can have an unrepresentably small
            // squared residual. Still enforce the line search and residual test.
            if (!(descent >= 0)) {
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
                    trial[i] = std::fma(fraction, step[i], alpha[i]);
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

    using Slab = AxialM2;

    // For m = (1, mu, mu^2), H_ij depends only on i+j. Accumulate Qxxx
    // alongside the residual so no extra angular pass is needed at convergence.
    struct SlabIntegral {
        Slab residual;
        std::array<Slab, 3> h;
        double third, objective;

        bool evaluate(Slab const& alpha, double const f, double const p) {
            std::array<double, 4> moments;
            std::array<double, 5> gram;
            if (!gray::angular::slab<Rule>(alpha, moments, gram)) {
                return false;
            }
            auto const [h0, h1, h2, h3, h4] = gram;
            auto const [energy, flux, pressure, q] = moments;
            third = q;
            h = {{{h0, 0, 0}, {h1, h2, 0}, {h2, h3, h4}}};
            residual = {energy - 1, flux - f, pressure - p};
            objective = alpha[0] * (1 + energy / 3) + alpha[1] * (f + flux / 3) +
                alpha[2] * (p + pressure / 3);
            return true;
        }
    };

    bool validSlab(double energy, double flux, double pressure, double roundoff) {
        double const tolerance = roundoff * energy;
        return energy > 0 && std::isfinite(energy) && std::abs(flux) - energy <= tolerance &&
            pressure >= -tolerance && pressure - energy <= tolerance;
    }

    struct SlabFit {
        Slab alpha;
        double mass;
    };

    // Correct a trial with the Newton direction on the *same* 64-node rule.
    // Keep the original fit for boundaries, alternate grids or a failed check.
    bool correctedThird(double f, double p, double& result) {
        Slab step;
        if (!gray::predictM2(f, p, step)) {
            return false;
        }
        double const descent = step[2] * (1. / 3 - p) - step[1] * f;
        Slab const alpha{1 + step[0], step[1], step[2]};
        std::array<double, 4> u;
        std::array<double, 6> h;
        if (!(descent >= 0) || !gray::angular::slab<Rule>(alpha, u, h)) {
            return false;
        }
        auto const [energy, flux, pressure, q] = u;
        double const objective = alpha[0] * (1 + energy / 3) + alpha[1] * (f + flux / 3) +
            alpha[2] * (p + pressure / 3);
        if (!(energy < 1.01 && objective <= 4. / 3 + kRoundoff * (7. / 3) - 1e-4 * descent)) {
            return false;
        }

        // LDL^T for the 3x3 Hankel matrix. Retain h for residual checks.
        Slab const r{energy - 1, flux - f, pressure - p};
        double const inv = 1 / h[0], l10 = h[1] * inv, l20 = h[2] * inv;
        double const d1 = std::fma(-l10, h[1], h[2]);
        if (!(d1 > 0)) {
            return false;
        }
        double const inv1 = 1 / d1;
        double const v = std::fma(-l20, h[1], h[3]), l21 = v * inv1;
        double const d2 = std::fma(-l21, v, std::fma(-l20, h[2], h[4]));
        if (!(d2 > 0)) {
            return false;
        }
        double const b1 = std::fma(-l10, r[0], r[1]);
        double const b2 = std::fma(-l21, b1, std::fma(-l20, r[0], r[2]));
        double const z = b2 / d2, y = std::fma(-l21, z, b1 * inv1);
        double const x = std::fma(-l10, y, std::fma(-l20, z, r[0] * inv));
        auto const product = [&](int i) {
            return std::fma(x, h[i], std::fma(y, h[i + 1], z * h[i + 2]));
        };

        // On GL64 every w/2 > .0008, so energy < 1.01 implies every
        // denominator exceeds .15. With |delta z| < .001 they stay positive.
        // Taylor's theorem bounds the nonlinear remainder of each moment
        // by 10/(4*.15)*(1-.001/.15)^-6 delta^T H delta < 20 delta^T H delta.
        // The dual curvature increases by at most (1-.001/.15)^-5, hence
        // a resolved Newton direction also passes the Armijo decrease test.
        double const t0 = product(0), t1 = product(1), t2 = product(2);
        double const curvature = x * t0 + y * t1 + z * t2;
        double const slope = x * r[0] + y * r[1] + z * r[2];
        double const af = std::abs(f);
        if (!(std::abs(x) + std::abs(y) + std::abs(z) < .001 &&
                curvature >= 0 && curvature <= 1.5 * slope && 20 * curvature <= 1.e-13 * af &&
                std::abs(t0 - r[0]) <= 1.e-14 && std::abs(t1 - r[1]) <= 1.e-14 * af &&
                std::abs(t2 - r[2]) <= 1.e-14)) {
            return false;
        }
        result = q - product(3);
        return true;
    }

    // Monreal & Frank eq. (30), with the fixed Gauss rule and the same
    // convex dual and positive line search as the full angular inversion.
    double slabThird(
        double const f, double const p, double const roundoff, SlabFit* fitValues = nullptr) {
        if (std::abs(p - f * f) <= roundoff) {
            return f * f * f;    // One direction cosine, eq. (21).
        }
        if (!(p > f * f && p > sqr(Rule::nodes[n / 2]) && p < sqr(Rule::nodes.back()))) {
            throw std::domain_error("Unresolved M2 slab moments on the polar grid");
        }
        if (f == 0 && !fitValues) {
            return 0;
        }
        if constexpr (n == 64) {
            double q;
            if (!fitValues && correctedThird(f, p, q)) {
                return q;
            }
        }
        Slab alpha{1, 0, 0};
        double const fluxTolerance = 3e-13 * std::abs(f);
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
                Slab const trial{std::fma(fraction, step[0], alpha[0]),
                    std::fma(fraction, step[1], alpha[1]), std::fma(fraction, step[2], alpha[2])};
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
                std::abs(fit.residual[1]) <= fluxTolerance &&
                std::abs(fit.residual[2]) <= 3e-13) {
                if (fitValues) {
                    *fitValues = {alpha, 1};
                }
                return fit.third;
            }
            // As in the M3 slab fit, cancellation in a narrow peak can
            // leave a common scale error in the positive angular weights.
            // Normalize only if both moment ratios pass the same tolerances.
            if (iteration >= 24 && std::abs(fit.residual[0]) < 1.e-8) {
                double const mass = 1 + fit.residual[0];
                if (std::abs(fit.residual[1] - f * fit.residual[0]) <= fluxTolerance * mass &&
                    std::abs(fit.residual[2] - p * fit.residual[0]) <= 3e-13 * mass) {
                    if (fitValues) {
                        *fitValues = {alpha, mass};
                    }
                    return fit.third / mass;
                }
            }
            step = fit.residual;
            if (!solve(fit.h, step)) {
                break;
            }
        }
        throw std::domain_error("Unresolved M2 slab state on the polar grid");
    }

    double axialThird(double energy, double flux, double pressure, double roundoff) {
        // Counterstreaming rays, eq. (28). Keep Qxxx = Hx exactly even
        // if the DG pressure trace differs from the energy by an ulp.
        if (std::abs(pressure - energy) <= roundoff * energy) {
            return flux;
        }
        return energy * slabThird(flux / energy, pressure / energy, roundoff);
    }

    // If C = P - f f^T has rank one, the only possible directions are the
    // endpoints of a chord n = f + t e. On the sphere, t^2 + 2 (f.e)t =
    // tr C, so <t^3> = -2 (f.e) tr C. Rank zero is a single beam.
    bool beams(M2 const& t, double const energy, ThirdMoment& result, double roundoff) {
        auto const* f = t.data() + 6;
        double c[3][3] = {{t[1], t[2], t[3]}, {t[2], t[4], t[5]}, {t[3], t[5], 1 - t[1] - t[4]}};
        int pivot = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                c[i][j] -= f[i] * f[j];
            }
            if (c[i][i] < -roundoff) {
                throw std::domain_error("Negative M2 angular variance");
            }
            if (c[i][i] > c[pivot][pivot]) {
                pivot = i;
            }
        }
        double const d = c[pivot][pivot];
        double const inv = d > roundoff ? 1 / d : 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j <= i; ++j) {
                if (std::abs(c[i][j] - inv * c[i][pivot] * c[pivot][j]) > roundoff) {
                    return false;
                }
            }
        }
        double const trace = c[0][0] + c[1][1] + c[2][2];
        int index = 0;
        for (int i = 0; i < 3; ++i) {
            double const skew =
                trace > roundoff ? 2 * std::inner_product(c[i], c[i] + 3, f, 0.0) / trace : 0;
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

ThirdMoment closeM2(M2 const& u, double roundoff) {
    double const energy = u[0];
    if (u == M2{}) {
        return {};
    }
    if (!(energy > 0 && std::isfinite(energy))) {
        throw std::domain_error("Invalid M2 energy");
    }
    M2 target{1, u[4], u[5], u[6], u[7], u[8], u[1], u[2], u[3]};
    for (int i = 1; i < 9; ++i) {
        if (!(std::abs(target[i]) - energy <= roundoff * energy)) {
            throw std::domain_error("Invalid M2 moment");
        }
        target[i] = std::clamp(target[i], -energy, energy) / energy;
    }
    ThirdMoment result;
    if (beams(target, energy, result, roundoff)) {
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
    std::array<Angles, 7> sum{};
    if (!gray::angular::sphere<Rule, Angles>(alpha, [&](auto const& m, auto const& p) {
            Angles const xx = m[1] * p.odd, yy = m[4] * p.odd;
            sum[0] += xx * m[6];
            sum[1] += xx * m[7];
            sum[2] += xx * m[8];
            sum[3] += yy * m[6];
            sum[4] += m[2] * p.odd * m[8];
            sum[5] += yy * m[7];
            sum[6] += yy * m[8];
        })) {
        throw std::domain_error("Nonpositive M2 multiplier");
    }
    constexpr int indices[] = {0, 1, 2, 3, 4, 6, 7};
    for (std::size_t i = 0; i < sum.size(); ++i) {
        q[indices[i]] = energy * std::experimental::reduce(sum[i]);
    }
    q[5] = u[1] - q[0] - q[3];
    q[8] = u[2] - q[1] - q[6];
    q[9] = u[3] - q[2] - q[7];
    return result;
}

double closeAxialM2(AxialM2 const& u, double roundoff) {
    if (u == AxialM2{}) {
        return 0;
    }
    if (!validSlab(u[0], u[1], u[2], roundoff)) {
        throw std::domain_error("Invalid M2 slab moments");
    }
    return axialThird(u[0], u[1], u[2], roundoff);
}

ThirdMoment closeM2Slab(M2 const& u, double roundoff) {
    double const energy = u[0];
    if (u == M2{}) {
        return {};
    }
    double const tolerance = roundoff * energy;
    if (!validSlab(energy, u[1], u[4], roundoff)) {
        throw std::domain_error("Invalid M2 slab moments");
    }
    ThirdMoment result;
    if (u[2] == 0 && u[3] == 0 && u[5] == 0 && u[6] == 0 && u[8] == 0 &&
        std::abs(u[7] - 0.5 * (energy - u[4])) <= tolerance) {
        double const xxx = axialThird(energy, u[1], u[4], roundoff);
        result.q[0] = xxx;
        result.q[3] = result.q[5] = 0.5 * (u[1] - xxx);
        return result;
    }
    // (x',y',z')=(y,z,x) keeps the same polar rule for nonsymmetric input.
    M2 const rotated{energy, u[2], u[3], u[1], u[7], u[8], u[5], energy - u[4] - u[7], u[6]};
    auto const q = closeM2(rotated, roundoff);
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
    if (!validSlab(energy, flux, pressure, kRoundoff)) {
        throw std::domain_error("Invalid M2 slab boundary moments");
    }
    if (std::abs(energy - pressure) <= kRoundoff * energy) {
        double const ray = std::midpoint(energy, std::clamp(outward * flux, -energy, energy));
        return {outward * ray, ray, outward * ray};
    }
    double const f = flux / energy, p = std::max(0., pressure) / energy;
    if (std::abs(p - f * f) <= kRoundoff) {
        double const xx = std::max(0., pressure);
        return outward * f > 0 ? Slab{flux, xx, xx * f} : Slab{};
    }
    if (f == 0 && std::abs(p - 1.0 / 3) <= kRoundoff) {
        return {outward * energy / 4, energy / 6, outward * energy / 8};
    }

    SlabFit fit{};
    double const q = slabThird(f, p, kRoundoff, &fit);
    return gray::outgoing<Rule>(energy / fit.mass, outward, fit.alpha,
        {fit.mass * f, fit.mass * p, fit.mass * q});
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
