#include <cmath>
#include <numbers>
#include <stdexcept>

#include "dg/dg_matrices.hpp"
#include "planck.hpp"

namespace radiation {
namespace {

    constexpr double normalization = 15 / sqr(sqr(std::numbers::pi));
    constexpr double maxWidth = 1.25;

    // Integrate both positive densities directly on narrow bands. Subtracting
    // two nearly equal cumulative values would lose the group energy and slope.
    // See Lewis & McClarren (2025), arXiv:2503.08892, Sec. 5.3.
    PlanckBand narrow(double lower, double width) {
        using Rule = dg_detail::Rule<8, Quadrature::gaussLegendre>;
        double energy = 0, slope = 0;
        // Beyond 40 the Bose correction to the Wien limit rounds away.
        // Factor exp(-lower) so tiny offsets survive rounding and neither
        // density underflows before multiplication by its polynomial.
        bool const wien = lower > 40;
        double const scale = wien ? std::exp(-0.5 * lower) : 1;
        for (int i = 0; i < 8; ++i) {
            double const dx = width * static_cast<double>((1 + Rule::nodes[i]) / 2);
            double const x = lower + dx;
            double const r = wien ? x * std::exp(-dx) : x / std::expm1(x);
            double const density = static_cast<double>(Rule::weights[i]) * x * x * r;
            energy += density;
            slope = std::fma(density, wien ? x : x + r, slope);
        }
        double const weight = (0.5 * normalization * width) * scale;
        return {energy * weight * scale, slope * weight * scale};
    }

    // Integral from x to infinity. Expand 1/(exp(t)-1) in exp(-t) and
    // integrate t^3 exp(-n t) analytically. Each successive term is bounded
    // by exp(-x) times the preceding one. Sum backwards with Horner's rule.
    PlanckBand exponentialTail(double x, double norm) {
        double const q = std::exp(-0.5 * x);
        double const z = q * q;
        double const x2 = x * x;
        double const x3 = x * x2;
        double const threeX2 = 3 * x2;
        double sum = 0;
        for (int n = 1 + static_cast<int>(37 / x); n > 0; --n) {
            double const y = 1.0 / n;
            double const term = std::fma(y, std::fma(6 * y, x + y, threeX2), x3);
            sum = std::fma(z, sum, y * term);
        }
        // At a fixed frequency edge dx/dT = -x/T, giving the x^4 term.
        double const weight = norm * q;
        return {weight * sum * q, weight * (4 * sum + x2 * x2 / (1 - z)) * q};
    }

    PlanckBand tail(double x) {
        if (x >= 800) {
            return {};
        }
        if (x < maxWidth) {
            auto const low = x < 1e-110 ? PlanckBand{} : narrow(0, x);
            return {1 - low.fraction, 4 - low.derivative};
        }
        return exponentialTail(x, normalization);
    }

}    // namespace

PlanckBand planckBand(double lower, double upper) {
    return PlanckBandSweep{}.integrate(lower, upper);
}

PlanckBand PlanckBandSweep::integrate(double lower, double upper) {
    return integrate(lower, upper, lower >= 0 && upper > lower ? upper - lower : 0., 1.);
}

template <class T>
PlanckBand PlanckBandSweep::integrate(double lower, double upper, double edgeWidth, T temperature) {
    if (!(lower >= 0 && upper >= lower)) {
        throw std::invalid_argument("Invalid dimensionless Planck band");
    }
    if (edgeWidth == 0 || upper < 1e-110 || lower >= 800) {
        return {};
    }
    if (upper - lower <= maxWidth) {
        return narrow(lower, edgeWidth / temperature);
    }
    // Here the tails can be subnormal. Subtract before rounding to
    // subnormal precision, bypassing any already rounded cached edge.
    // The 128 extra exponent bits keep both tails normal through x=800.
    if (lower >= 720 && upper < 800) {
        auto const lo = exponentialTail(lower, 0x1p128 * normalization);
        auto const hi = exponentialTail(upper, 0x1p128 * normalization);
        return {(lo.fraction - hi.fraction) * 0x1p-128,
            (lo.derivative - hi.derivative) * 0x1p-128};
    }
    auto const lo = lower == edge_ ? tail_ : tail(lower);
    auto const hi = tail(upper);
    edge_ = upper;
    tail_ = hi;
    return {lo.fraction - hi.fraction, lo.derivative - hi.derivative};
}

template PlanckBand PlanckBandSweep::integrate(double, double, double, double);
template PlanckBand PlanckBandSweep::integrate(double, double, double, long double);

}    // namespace radiation
