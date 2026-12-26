// Gray M3 in x-polar coordinates. The transverse moments remain independent.
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "gray_boundary.hpp"
#include "gray_closure.hpp"
#include "m3_closure.hpp"

namespace radiation {
namespace {
    using namespace gray;
    using Slab = std::array<double, 4>;

    bool axial(M3 const& u, double roundoff) {
        // Successive modal transforms round the two transverse traces
        // separately. Use the closure's normalized even-moment tolerance.
        double const tol = std::max(3.e-13, roundoff) * u[0];
        return u[2] == 0 && u[3] == 0 && u[5] == 0 && u[6] == 0 && u[8] == 0 && u[10] == 0 &&
            u[11] == 0 && u[13] == 0 && u[14] == 0 && u[15] == 0 &&
            std::abs(u[7] - (u[0] - u[4]) / 2) <= tol && std::abs(u[12] - (u[1] - u[9]) / 2) <= tol;
    }

    enum class Support { invalid, unresolved, boundary, interior };

    // Schneider (2016), Lemma 3.4. The Hankel matrices of (1 +/- mu)I
    // must be positive semidefinite. At equality the support lies at the
    // endpoint -s and a single other cosine t, so mu^2=(t-s)mu+s*t.
    Support support(double f, double p, double q, double& fourth, double roundoff,
        std::array<double, 2>* rays = nullptr) {
        if (!(std::abs(f) <= 1 + roundoff && p >= f * f - roundoff && p <= 1 + roundoff &&
                std::abs(q) <= p + roundoff)) {
            return Support::invalid;
        }
        double const plus = (1 + f) * (p + q) - (f + p) * (f + p);
        double const minus = (1 - f) * (p - q) - (f - p) * (f - p);
        if (1 - p <= roundoff) {
            if (std::abs(q - f) > 4 * roundoff) {
                return Support::invalid;
            }
            fourth = 1;
            if (rays) {
                *rays = {-1, 1};
            }
            return Support::boundary;
        }
        if (p - f * f <= roundoff) {
            if (std::abs(q - f * f * f) > 6 * roundoff) {
                return Support::invalid;
            }
            fourth = p * p;
            if (rays) {
                *rays = {f, f};
            }
            return Support::boundary;
        }
        // Near a pole, an absolute determinant tolerance would admit
        // skewness errors of order epsilon/(1 - |f|). Check both signs
        // before accepting either endpoint solution.
        if (plus < -roundoff * (1 + f) || minus < -roundoff * (1 - f)) {
            return Support::invalid;
        }
        for (int s : {1, -1}) {
            double const mass = 1 + s * f;
            if ((s > 0 ? plus : minus) <= roundoff * mass) {
                double const t = (f + s * p) / mass;
                fourth = (t - s) * q + s * t * p;
                if (rays) {
                    *rays = {-double(s), t};
                }
                return Support::boundary;
            }
        }
        // On the discrete grid the facets are cubics through one endpoint
        // and two adjacent nodes. The tightest chord brackets the weighted
        // mean. Check both endpoint weights without scanning all latitudes.
        double const b = Rule::nodes.back();
        if (!(p < b * b)) {
            return Support::unresolved;
        }
        for (int s : {1, -1}) {
            double const mass = b + s * f, first = b * f + s * p, second = b * p + s * q;
            auto const end = Rule::nodes.end();
            auto const hi = std::upper_bound(Rule::nodes.begin(), end, first / mass);
            if (hi == end || hi == Rule::nodes.begin() ||
                !(second > (*hi + hi[-1]) * first - (*hi * hi[-1]) * mass)) {
                return Support::unresolved;
            }
        }
        return Support::interior;
    }

    // Use the same mass, derivative weights and convex dual as the full
    // solve. The four-by-four Hessian has only seven distinct entries.
    struct Fit {
        Slab residual;
        std::array<double, 7> gram;
        double fourth, objective;

        bool evaluate(Slab const& a, Slab const& target) {
            Slab moments{};
            gram = {};
            fourth = 0;
            for (int i = n / 2; i < n; ++i) {
                double const x = Rule::nodes[i], x2 = x * x;
                double const even = a[0] + x2 * a[2], odd = x * (a[1] + x2 * a[3]);
                if (!(even > std::abs(odd))) {
                    return false;
                }
                auto const pair = massPair(even, odd, 0.5 * Rule::weights[i]);
                moments[0] += pair.even;
                moments[1] += x * pair.odd;
                moments[2] += x2 * pair.even;
                moments[3] += x2 * (x * pair.odd);
                fourth += x2 * x2 * pair.even;
                double const h = x * pair.hOdd;
                gram[0] += pair.hEven;
                gram[1] += h;
                gram[2] += x2 * pair.hEven;
                gram[3] += x2 * h;
                gram[4] += x2 * x2 * pair.hEven;
                gram[5] += x2 * x2 * h;
                gram[6] += x2 * x2 * x2 * pair.hEven;
            }
            objective = 0;
            for (int i = 0; i < 4; ++i) {
                residual[i] = moments[i] - target[i];
                objective += a[i] * (target[i] + moments[i] / 3);
            }
            return true;
        }
    };

    double fitSlab(double f, double p, double q, Slab& a, double& mass) {
        Slab const target{1, f, p, q};
        a = {1, 0, 0, 0};
        Fit fit{{0, -f, 1.0 / 3 - p, -q}, {4, 0, 4.0 / 3, 0, 4.0 / 5, 0, 4.0 / 7}, 0.2, 4.0 / 3};
        for (int iteration = 0; iteration <= 64; ++iteration) {
            double const oddTolerance = 5.e-13 * std::max(std::abs(f), std::abs(q));
            if (std::abs(fit.residual[0]) <= 3.e-13 && std::abs(fit.residual[2]) <= 3.e-13 &&
                std::abs(fit.residual[1]) <= oddTolerance &&
                std::abs(fit.residual[3]) <= oddTolerance) {
                return fit.fourth;
            }
            // Near a narrow peak the terms in the cubic multiplier nearly
            // cancel. A common error in intensity can dominate all four
            // residuals. Normalize the positive quadrature measure explicitly
            // and still require the original tolerances on every moment.
            if (iteration >= 24 && std::abs(fit.residual[0]) < 1.e-8) {
                double const m = 1 + fit.residual[0];
                auto const error = [&](int j) {
                    return std::abs(fit.residual[j] - target[j] * fit.residual[0]) / m;
                };
                if (error(1) <= oddTolerance && error(2) <= 3.e-13 && error(3) <= oddTolerance) {
                    mass = m;
                    return fit.fourth / m;
                }
            }
            if (iteration == 64) {
                break;
            }
            std::array<Slab, 4> h;
            double scale = std::abs(fit.objective);
            for (int i = 0; i < 4; ++i) {
                scale += std::abs(a[i] * target[i]);
                for (int j = 0; j <= i; ++j) {
                    h[i][j] = fit.gram[i + j];
                }
            }
            auto step = fit.residual;
            if (!solve(h, step)) {
                break;
            }
            double const descent =
                std::inner_product(step.begin(), step.end(), fit.residual.begin(), 0.);
            double const bound = fit.objective + kRoundoff * scale;
            double fraction = 1;
            for (;;) {
                Slab trial;
                for (int i = 0; i < 4; ++i) {
                    trial[i] = a[i] + fraction * step[i];
                }
                if (fit.evaluate(trial, target) &&
                    fit.objective <= bound - 1.e-4 * fraction * descent) {
                    a = trial;
                    break;
                }
                fraction *= 0.5;
                if (fraction < 1.e-10) {
                    throw std::domain_error("M3 slab line search failed");
                }
            }
        }
        throw std::domain_error("M3 slab angular inversion did not converge");
    }

    double slabFourth(double f, double p, double q, double roundoff) {
        double boundary;
        switch (support(f, p, q, boundary, roundoff)) {
        case Support::invalid:
        case Support::unresolved:
            throw std::domain_error("Unresolved M3 slab moments on the polar grid");
        case Support::boundary:
            return boundary;
        case Support::interior:
            break;
        }
        Slab a;
        double mass = 1;
        return fitSlab(f, p, q, a, mass);
    }

    // Rotate (x',y',z')=(y,z,x) to keep the same polar grid if transverse
    // structure requires the full entropy solve.
    M3 toPolarX(M3 const& u) {
        auto const q = thirdMoment(u);
        return {u[0], u[2], u[3], u[1], u[7], u[8], u[5], u[0] - u[4] - u[7], u[6], q(1, 1, 1),
            q(1, 1, 2), q(1, 1, 0), q(1, 2, 2), q(1, 2, 0), q(2, 2, 2), q(2, 2, 0)};
    }

    // A sufficient certificate near isotropy. Bound the three nonconstant
    // spherical harmonic blocks of the P3 reconstruction by Cauchy-Schwarz.
    // The product rule integrates every degree-six basis product exactly.
    bool positiveP3(M3 const& u) {
        auto const q = thirdMoment(u);
        double const e = u[0];
        double const h2 = sqr(u[1]) + sqr(u[2]) + sqr(u[3]);
        double const p2 =
            sqr(u[4]) + sqr(u[7]) + sqr(e - u[4] - u[7]) + 2 * (sqr(u[5]) + sqr(u[6]) + sqr(u[8]));
        double const q2 = sqr(u[9]) + sqr(u[14]) + sqr(q.q[9]) + 6 * sqr(u[13]) +
            3 * (sqr(u[10]) + sqr(u[11]) + sqr(u[12]) + sqr(q.q[5]) + sqr(u[15]) + sqr(q.q[8]));
        return 3 * std::sqrt(h2) + 7.5 * std::sqrt(std::max(0., p2 - e * e / 3)) +
            17.5 * std::sqrt(std::max(0., q2 - 0.6 * h2)) <
            0.99 * e;
    }
}    // namespace

bool m3Realizable(M3 const& u, bool slab, M3Check check, double roundoff) {
    bool const interior = check == M3Check::interior;
    if (u[0] == 0) {
        return !interior && u == M3{};
    }
    if (!(u[0] > 0 && std::isfinite(u[0]))) {
        return false;
    }
    if (slab && axial(u, roundoff)) {
        double fourth;
        auto const kind = support(u[1] / u[0], u[4] / u[0], u[9] / u[0], fourth, roundoff);
        // Halving the step after weak scattering of an exact ray drives
        // the mean even farther outside the grid. Report it immediately.
        if (kind == Support::unresolved && check == M3Check::mean) {
            throw std::domain_error(
                "M3 cell average outside the polar grid, increase ASTROTIGER_M3_LATITUDES");
        }
        return kind == Support::interior || (!interior && kind == Support::boundary);
    }
    M3 normalized;
    for (int j = 0; j < 16; ++j) {
        if (!(std::abs(u[j]) - u[0] <= roundoff * u[0])) {
            return false;
        }
        normalized[j] = u[j] / u[0];
    }
    if (positiveP3(normalized)) {
        return true;
    }
    // Directional constraints alone do not establish joint realizability.
    // A converged positive fit or a verified analytic beam supplies a witness.
    try {
        gray::fitM3(slab ? toPolarX(u) : u, interior, roundoff);
        return true;
    } catch (gray::UnresolvedAngularPressure const&) {
        if (check != M3Check::mean) {
            return false;
        }
        // The discrete pressure bound alone cannot distinguish a narrow
        // physical beam from an invalid predictor. Keep retrying if any
        // directional third moment violates the continuous support bounds.
        auto const q = thirdMoment(normalized);
        double const p[] = {normalized[4], normalized[7], 1 - normalized[4] - normalized[7]};
        for (int d = 0; d < 3; ++d) {
            double fourth;
            if (support(normalized[1 + d], p[d], q(d, d, d), fourth, roundoff) == Support::invalid) {
                return false;
            }
        }
        throw;
    } catch (std::domain_error const&) {
        return false;
    }
}

FourthMoment closeM3Slab(M3 const& u, double roundoff) {
    double const e = u[0];
    if (u == M3{}) {
        return {};
    }
    if (!(e > 0 && std::isfinite(e))) {
        throw std::domain_error("Invalid M3 energy");
    }
    FourthMoment result;
    if (axial(u, roundoff)) {
        double const xxxx = e * slabFourth(u[1] / e, u[4] / e, u[9] / e, roundoff);
        double const xxyy = (u[4] - xxxx) / 2;
        double const yyzz = ((e - u[4]) - (u[4] - xxxx)) / 8;
        result.r[0] = xxxx;
        result.r[3] = result.r[5] = xxyy;
        result.r[10] = result.r[14] = 3 * yyzz;
        result.r[12] = yyzz;
        return result;
    }
    auto const rotated = closeM3(toPolarX(u), roundoff);
    bool const reflectY =
        u[2] == 0 && u[5] == 0 && u[8] == 0 && u[10] == 0 && u[13] == 0 && u[14] == 0;
    bool const reflectZ =
        u[3] == 0 && u[6] == 0 && u[8] == 0 && u[11] == 0 && u[13] == 0 && u[15] == 0;
    int index = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            for (int k = j; k < 3; ++k) {
                for (int l = k; l < 3; ++l) {
                    auto const odd = [&](int d) {
                        return ((i == d) + (j == d) + (k == d) + (l == d)) % 2;
                    };
                    if (!(reflectY && odd(1)) && !(reflectZ && odd(2))) {
                        result.r[index] =
                            rotated((i + 2) % 3, (j + 2) % 3, (k + 2) % 3, (l + 2) % 3);
                    }
                    ++index;
                }
            }
        }
    }
    return result;
}

std::array<double, 4> outgoingM3Slab(
    double energy, double flux, double pressure, double third, int outward) {
    if (outward != -1 && outward != 1) {
        throw std::invalid_argument("M3 slab normal must be -1 or 1");
    }
    if (energy == 0 && flux == 0 && pressure == 0 && third == 0) {
        return {};
    }
    if (!(energy > 0 && std::isfinite(energy))) {
        throw std::domain_error("Invalid M3 slab boundary energy");
    }
    double const f = flux / energy, p = pressure / energy, q = third / energy;
    double fourth;
    std::array<double, 2> rays{};
    switch (support(f, p, q, fourth, kRoundoff, &rays)) {
    case Support::invalid:
    case Support::unresolved:
        throw std::domain_error("Unresolved M3 slab boundary moments");
    case Support::boundary: {
        // A single ray, two axial rays, or an endpoint and one other ray.
        // Only split the masses if the cosines have opposite signs.
        auto const [x, y] = rays;
        if (outward * x <= 0 && outward * y <= 0) {
            return {};
        }
        if (outward * x >= 0 && outward * y >= 0) {
            return {flux, pressure, third, energy * fourth};
        }
        double const mu = outward * x > 0 ? x : y;
        double const other = outward * x > 0 ? y : x;
        // Keep the weak ray when the flux nearly equals the energy,
        // without ever forming twice the energy of the dominant ray.
        double const h = x == -1 && y == 1 ?
            outward * std::midpoint(energy, std::clamp(outward * flux, -energy, energy)) :
            mu * std::clamp((f - other) / (mu - other), 0., 1.) * energy;
        return {h, mu * h, mu * mu * h, mu * mu * mu * h};
    }
    case Support::interior:
        break;
    }
    if (f == 0 && q == 0 && std::abs(p - 1.0 / 3) <= gray::kRoundoff) {
        return {outward * energy / 4, energy / 6, outward * energy / 8, energy / 10};
    }

    Slab a;
    double mass = 1;
    fourth = fitSlab(f, p, q, a, mass);
    return gray::outgoing<gray::Rule>(energy / mass, outward, a,
        {mass * f, mass * p, mass * q, mass * fourth});
}

M3 m3Flux(M3 const& u, FourthMoment const& r, int d) {
    if (d < 0 || d > 2) {
        throw std::out_of_range("M3 flux direction");
    }
    auto const q = thirdMoment(u);
    double const p[3][3] = {
        {u[4], u[5], u[6]}, {u[5], u[7], u[8]}, {u[6], u[8], u[0] - u[4] - u[7]}};
    return {u[1 + d], p[0][d], p[1][d], p[2][d], q(0, 0, d), q(0, 1, d), q(0, 2, d), q(1, 1, d),
        q(1, 2, d), r(0, 0, 0, d), r(0, 0, 1, d), r(0, 0, 2, d), r(0, 1, 1, d), r(0, 1, 2, d),
        r(1, 1, 1, d), r(1, 1, 2, d)};
}

M3 m3Flux(M3 const& u, int d) {
    return m3Flux(u, closeM3(u), d);
}
}    // namespace radiation
