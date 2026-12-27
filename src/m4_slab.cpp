// Axial gray M4 in x-polar coordinates. Retain all transverse moments
// whenever the radiation is not rotationally symmetric about x.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

#include "gray_boundary.hpp"
#include "gray_m4.hpp"
#include "gray_simd.hpp"
#include "gray_slab_correction.hpp"
#include "m4_closure.hpp"

namespace radiation {
namespace {
    using namespace gray;
    using Slab = AxialM4;

    bool bounded(double e, double f, double p, double q, double r, double roundoff) {
        double const tol = roundoff * e;
        return std::abs(f) - e <= tol && std::abs(p) - e <= tol && std::abs(q) - e <= tol &&
            std::abs(r) - e <= tol;
    }

    bool axial(M4 const& u, double roundoff, Slab& moments) {
        double const e = u[0];
        if (!(u[2] == 0 && u[3] == 0 && u[5] == 0 && u[6] == 0 && u[8] == 0 && u[10] == 0 &&
                u[11] == 0 && u[13] == 0 && u[14] == 0 && u[15] == 0 && u[17] == 0 && u[18] == 0 &&
                u[20] == 0 && u[21] == 0 && u[22] == 0 && u[24] == 0 &&
                bounded(e, u[1], u[4], u[9], u[16], roundoff) &&
                bounded(e, u[7], u[12], u[19], u[23], roundoff))) {
            return false;
        }
        // Bound each ratio before forming it, even for invalid DG controls.
        // Modal transforms round the transverse traces independently.
        moments = {1, u[1] / e, u[4] / e, u[9] / e, u[16] / e};
        double const tol = std::max(3.e-13, roundoff);
        // DG flux differences round on the E scale even for a weak Hx.
        // Allow a few ulps of that cancellation, capped relative to the
        // odd moments so a weak transverse skew still gets the full fit.
        constexpr double eps = std::numeric_limits<double>::epsilon();
        double const odd = std::max(std::abs(moments[1]), std::abs(moments[3]));
        double const oddTol = std::max(tol * odd, std::min(8 * eps, std::sqrt(eps) * odd));
        double const transverse = (1 - moments[2]) * .5;
        double const mixed = (moments[2] - moments[4]) * .5;
        return std::abs(u[7] / e - transverse) <= tol &&
            std::abs(u[12] / e - .5 * (moments[1] - moments[3])) <= oddTol &&
            std::abs(u[19] / e - mixed) <= tol &&
            std::abs(u[23] / e - .75 * (transverse - mixed)) <= tol;
    }

    // The discrete cone is the cyclic polytope of Alldredge & Schneider
    // (2015), Appendix A. Each facet pairs two adjacent-node quadratics,
    // including the wraparound pair b^2 - mu^2. For each first quadratic
    // the tightest second chord brackets its weighted mean. No facet table.
    bool onGrid(double f, double p, double q, double r, double lower, double upper) {
        constexpr auto& nodes = angular::polar<Rule4, false>[0];
        constexpr double b2 = nodes.back() * nodes.back();
        if (!(p < b2)) {
            return false;
        }
        // The P4 reconstruction, when positive, supplies positive weights
        // on this very grid (Gauss integrates polynomials through degree 8).
        if (3 * std::abs(f) + 2.5 * std::abs(3 * p - 1) + 3.5 * std::abs(5 * q - 3 * f) +
                1.125 * std::abs(35 * r - 30 * p + 3) <
            .99) {
            return true;
        }
        constexpr double maxGap = [] {
            auto const& t = angular::polar<Rule4, false>[0];
            double gap = 2 * t.front();
            for (int i = 1; i < n4 / 2; ++i) {
                gap = std::max(gap, t[i] - t[i - 1]);
            }
            return gap;
        }();
        // Certify all facets together well inside the grid. With g the
        // largest squared half-gap and Var(x) > g, replacing both squared
        // half-gaps by g can only decrease the expected chord product.
        // For chord centers c,d the new product is
        // ((x-c)(x-d)-g)^2 - g*(c-d)^2. The mean square of every monic
        // quadratic is at least lower. For the wraparound pair, replacing
        // 1-x^2 by b^2-x^2 costs at most 4*(1-b^2), since |x-c| <= 2.
        // Leave marginal cases to the individual chord tests below.
        constexpr double g = .25 * maxGap * maxGap;
        constexpr double guard = 4096 * std::numeric_limits<double>::epsilon();
        if (p - f * f > g + guard && lower > 4 * g + guard &&
            upper > 4 * (1 - b2) + g + guard) {
            return true;
        }
        auto const check = [&](double sum, double product) {
            // Reweight by mu^2 - sum * mu + product.
            double const mass = p - sum * f + product;
            double const second = r - sum * q + product * p;
            if (!(mass > 0 && second < b2 * mass)) {
                return false;
            }
            double const first = std::abs(q - sum * p + product * f);
            // The vertical separation between a chord and the parabola
            // never exceeds a quarter of the squared node spacing.
            if (mass * (second - g * mass) > first * first) {
                return true;
            }
            auto const hi = std::upper_bound(nodes.begin(), nodes.end(), first / mass);
            if (hi == nodes.end()) {
                return false;
            }
            double const lo = hi == nodes.begin() ? -nodes.front() : hi[-1];
            return second > (lo + *hi) * first - (lo * *hi) * mass;
        };
        if (!check(0, -nodes.front() * nodes.front())) {
            return false;
        }
        for (int i = 1; i < n4 / 2; ++i) {
            double const sum = nodes[i - 1] + nodes[i], product = nodes[i - 1] * nodes[i];
            if (!check(sum, product) || !check(-sum, product)) {
                return false;
            }
        }
        return true;
    }

    enum class Support { invalid, unresolved, single, lower, upper, interior };

    struct Boundary {
        double fifth;
        double parameter;
    };

    // Schneider (2016), Lemma 3.4, N=4. Take Schur complements of
    // <[1,mu,mu^2]^T [1,mu,mu^2]> and <(1-mu^2)[1,mu]^T [1,mu]>.
    // Compare fourth moments directly, including when a pivot is tiny.
    Support support(double f, double p, double q, double r, double tol, Boundary& limit) {
        if (!(std::abs(f) <= 1 + tol && p >= f * f - tol && p <= 1 + tol &&
                std::abs(q) <= p + tol && r >= p * p - tol && r <= p + tol)) {
            return Support::invalid;
        }
        double const v = p - f * f, w = 1 - p;
        double const c = q - f * p, t = f - q;
        // Cov(mu,mu^2) is bounded by twice Var(mu). The first moment
        // weighted by 1-mu^2 cannot exceed its mass.
        if (std::abs(c) > 2 * v + 4 * tol || std::abs(t) > w + 3 * tol) {
            return Support::invalid;
        }
        if (w <= tol) {
            limit = {std::clamp(f, -1., 1.), 0};
            return Support::upper;
        }
        if (v <= tol) {
            if (r - p * p > 6 * tol) {
                return Support::invalid;
            }
            limit = {std::clamp(f * p * p, -1., 1.), f};
            return Support::single;
        }
        double const slope = c / v, ring = t / w;
        double const lower = r - p * p - c * slope;
        double const upper = p - r - t * ring;
        if (lower < -tol || upper < -tol) {
            return Support::invalid;
        }
        if (upper <= tol) {
            // The support is contained in {-1,ring,1}.
            limit = {std::clamp(q - ring * (p - r), -1., 1.), std::clamp(ring, -1., 1.)};
            return Support::upper;
        }
        if (lower <= tol) {
            // The two support cosines obey mu^2 = p + slope * (mu - f).
            limit = {std::clamp(p * q + slope * (r - f * q), -1., 1.), slope};
            return Support::lower;
        }
        return onGrid(f, p, q, r, lower, upper) ? Support::interior : Support::unresolved;
    }

    // Monreal & Frank (2008), eqs. 14-15. The five multipliers give a
    // quartic denominator. Only nine entries of the Hessian are distinct.
    struct Fit {
        Slab residual;
        std::array<double, 9> gram;
        double fifth, objective;

        bool evaluate(Slab const& a, Slab const& target) {
            std::array<double, 6> moments;
            if (!angular::slab<Rule4>(a, moments, gram)) {
                return false;
            }
            fifth = moments[5];
            objective = 0;
            for (int i = 0; i < 5; ++i) {
                residual[i] = moments[i] - target[i];
                objective += a[i] * (target[i] + moments[i] / 3);
            }
            return true;
        }
    };

    double fitSlab(double f, double p, double q, double r, Slab& a, double& mass) {
        Slab const target{1, f, p, q, r};
        a = {1};
        Fit fit{{0, -f, 1.0 / 3 - p, -q, .2 - r},
            {4, 0, 4.0 / 3, 0, 4.0 / 5, 0, 4.0 / 7, 0, 4.0 / 9}, 0, 4.0 / 3};
        double const oddTolerance = 5.e-13 * std::max(std::abs(f), std::abs(q));
        for (int iteration = 0; iteration <= 80; ++iteration) {
            // Keep relative accuracy even when both odd moments are tiny.
            // As in M3, allow a common normalization correction near a peak.
            double const err = fit.residual[0];
            if (std::abs(err) <= 3.e-13 || (iteration >= 24 && std::abs(err) < 1.e-8)) {
                double const correction = std::abs(err) <= 3.e-13 ? 0 : err;
                auto const error = [&](int j) {
                    return std::abs(fit.residual[j] - target[j] * correction) / (1 + correction);
                };
                if (error(1) <= oddTolerance && error(2) <= 3.e-13 && error(3) <= oddTolerance &&
                    error(4) <= 3.e-13) {
                    mass = 1 + correction;
                    return fit.fifth / mass;
                }
            }
            std::array<Slab, 5> h;
            double scale = std::abs(fit.objective);
            for (int i = 0; i < 5; ++i) {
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
                for (int i = 0; i < 5; ++i) {
                    trial[i] = std::fma(fraction, step[i], a[i]);
                }
                if (fit.evaluate(trial, target) &&
                    fit.objective <= bound - 1.e-4 * fraction * descent) {
                    a = trial;
                    break;
                }
                fraction *= .5;
                if (fraction < 1.e-10) {
                    throw std::domain_error("M4 slab line search failed");
                }
            }
        }
        throw std::domain_error("M4 slab angular inversion did not converge");
    }

    bool normalizeAxial(Slab const& u, double roundoff, Slab& moments) {
        double const e = u[0];
        if (!(e > 0 && std::isfinite(e) && bounded(e, u[1], u[2], u[3], u[4], roundoff))) {
            return false;
        }
        moments = {1, u[1] / e, u[2] / e, u[3] / e, u[4] / e};
        return true;
    }

    bool admissible(Slab const& moments, M3Check check, double roundoff) {
        Boundary limit;
        auto const kind = support(moments[1], moments[2], moments[3], moments[4], roundoff, limit);
        if (kind == Support::unresolved && check == M3Check::mean) {
            throw std::domain_error(
                "M4 cell average outside the polar grid, increase OCTOII_M4_LATITUDES");
        }
        return kind == Support::interior ||
            (check != M3Check::interior && kind != Support::invalid && kind != Support::unresolved);
    }

    double normalizedFifth(Slab const& moments, double roundoff) {
        double const f = moments[1], p = moments[2], q = moments[3], r = moments[4];
        Boundary limit;
        auto const kind = support(f, p, q, r, roundoff, limit);
        if (kind == Support::invalid || kind == Support::unresolved) {
            throw std::domain_error("Unresolved M4 slab moments on the polar grid");
        }
        if (kind == Support::interior) {
            if constexpr (n4 == 64) {
                if (f == 0 && q == 0 && std::abs(1. / 3 - p) <= 3.e-13 &&
                    std::abs(.2 - r) <= 3.e-13) {
                    return 0;
                }
                double fifth;
                if (predict::corrected<Rule4>(moments, fifth)) {
                    return fifth;
                }
            }
            Slab a;
            double mass;
            return fitSlab(f, p, q, r, a, mass);
        }
        return limit.fifth;
    }

    // At the lower bound only two cosines contribute. At the upper
    // bound the endpoint opposite the interior cosine is isolated.
    Slab outgoingBoundary(
        Support kind, Boundary const& limit, double f, double p, double q, double r, int outward) {
        Slab full{f, p, q, r, limit.fifth};
        if (kind == Support::single) {
            return outward * f > 0 ? full : Slab{};
        }
        if (kind == Support::upper) {
            double const t = limit.parameter;
            double const side = t < 0 ? 1 : -1;
            double const weight = .5 * (1 + side * f - (1 - p) / (1 + std::abs(t)));
            double const m = std::clamp(weight, 0., 1.);
            Slab const isolated{side * m, m, side * m, m, side * m};
            if (outward == side) {
                return isolated;
            }
            for (int i = 0; i < 5; ++i) {
                full[i] -= isolated[i];
            }
            return full;
        }
        double const center = limit.parameter * .5;
        double const radius = std::sqrt((center - f) * (center - f) + (p - f * f));
        double const mu = center + outward * radius;
        double const other = center - outward * radius;
        if (outward * mu <= 0) {
            return {};
        }
        if (outward * other >= 0) {
            return full;
        }
        double const h = mu * std::clamp((f - other) / (mu - other), 0., 1.);
        double const mu2 = mu * mu;
        return {h, h * mu, h * mu2, h * mu2 * mu, h * mu2 * mu2};
    }
}    // namespace

bool axialM4Realizable(AxialM4 const& u, M3Check check, double roundoff) {
    if (u[0] == 0) {
        return check != M3Check::interior && u == AxialM4{};
    }
    Slab moments;
    return normalizeAxial(u, roundoff, moments) && admissible(moments, check, roundoff);
}

double closeAxialM4(AxialM4 const& u, double roundoff) {
    if (u == AxialM4{}) {
        return 0;
    }
    Slab moments;
    if (!normalizeAxial(u, roundoff, moments)) {
        throw std::domain_error("Invalid axial M4 state");
    }
    double const fifth = normalizedFifth(moments, roundoff);
    return 1 - moments[2] <= roundoff ? std::clamp(u[1], -u[0], u[0]) : u[0] * fifth;
}

bool m4Realizable(M4 const& u, bool slab, M3Check check, double roundoff) {
    bool const interior = check == M3Check::interior;
    if (u[0] == 0) {
        return !interior && u == M4{};
    }
    if (!(u[0] > 0 && std::isfinite(u[0]))) {
        return false;
    }
    Slab moments;
    if (slab && axial(u, roundoff, moments)) {
        return admissible(moments, check, roundoff);
    }
    M4 normalized;
    for (int j = 0; j < 25; ++j) {
        if (!(std::abs(u[j]) - u[0] <= roundoff * u[0])) {
            return false;
        }
        normalized[j] = u[j] / u[0];
    }
    if (detail::positiveP4(normalized)) {
        return true;
    }
    try {
        gray::fitM4(u, interior, roundoff, slab);
        return true;
    } catch (gray::UnresolvedAngularPressure const&) {
        if (check != M3Check::mean) {
            return false;
        }
        // A predictor violating even the continuous bounds can recover
        // by timestep reduction. A narrow physical mean needs resolution.
        auto const q = thirdMoment(normalized);
        auto const r = fourthMoment(normalized);
        double const p[] = {normalized[4], normalized[7], 1 - normalized[4] - normalized[7]};
        for (int d = 0; d < 3; ++d) {
            Boundary limit;
            if (support(normalized[1 + d], p[d], q(d, d, d), r(d, d, d, d), roundoff, limit) ==
                Support::invalid) {
                return false;
            }
        }
        throw;
    } catch (std::domain_error const&) {
        return false;
    }
}

FifthMoment closeM4Slab(M4 const& u, double roundoff) {
    double const e = u[0];
    if (u == M4{}) {
        return {};
    }
    if (!(e > 0 && std::isfinite(e))) {
        throw std::domain_error("Invalid M4 slab energy");
    }
    Slab moments;
    if (!axial(u, roundoff, moments)) {
        return gray::fitM4(u, false, roundoff, true);
    }
    double const f = moments[1], p = moments[2], q = moments[3];
    double const fifth = normalizedFifth(moments, roundoff);
    FifthMoment result;
    // On the two poles all odd moments are identical. A round trip
    // through (Hx / E) * E can move a DG control off this face of the
    // realizability cone and spuriously limit a smooth beam.
    if (1 - p <= roundoff) {
        result.s[0] = std::clamp(u[1], -e, e);
        return result;
    }
    result.s[0] = e * fifth;
    result.s[3] = result.s[5] = e * (.5 * (q - fifth));
    result.s[12] = e * (.125 * ((f - q) - (q - fifth)));
    result.s[10] = result.s[14] = 3 * result.s[12];
    return result;
}

std::array<double, 5> outgoingM4Slab(
    double energy, double flux, double pressure, double third, double fourth, int outward) {
    if (outward != -1 && outward != 1) {
        throw std::invalid_argument("M4 slab normal must be -1 or 1");
    }
    if (energy == 0 && flux == 0 && pressure == 0 && third == 0 && fourth == 0) {
        return {};
    }
    if (!(energy > 0 && std::isfinite(energy) &&
            bounded(energy, flux, pressure, third, fourth, kRoundoff))) {
        throw std::domain_error("Invalid M4 slab boundary moments");
    }
    double const f = flux / energy, p = pressure / energy, q = third / energy, r = fourth / energy;
    Boundary limit;
    auto const kind = support(f, p, q, r, kRoundoff, limit);
    if (kind == Support::invalid || kind == Support::unresolved) {
        throw std::domain_error("Unresolved M4 slab boundary moments");
    }
    if (kind != Support::interior) {
        if (1 - p <= kRoundoff) {
            // Subtract the dimensional flux before normalization to keep
            // a weak counterbeam. The midpoint also avoids adding two E.
            double const m = std::midpoint(energy, std::clamp(outward * flux, -energy, energy));
            return {outward * m, m, outward * m, m, outward * m};
        }
        auto result = outgoingBoundary(kind, limit, f, p, q, r, outward);
        for (double& value : result) {
            value *= energy;
        }
        return result;
    }
    if (f == 0 && q == 0 && std::abs(p - 1.0 / 3) <= kRoundoff && std::abs(r - .2) <= kRoundoff) {
        return {outward * energy / 4, energy / 6, outward * energy / 8, energy / 10,
            outward * energy / 12};
    }
    Slab a;
    double mass;
    double const fifth = fitSlab(f, p, q, r, a, mass);
    return gray::outgoing<gray::Rule4>(
        energy / mass, outward, a, {mass * f, mass * p, mass * q, mass * r, mass * fifth});
}
}    // namespace radiation
