// Polarized single-photon magnetic conversion, in the local E=0 frame.
// Differential rates from Baier & Katkov (2007), Eqs. (2.9)-(2.13).
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "physical_constants.hpp"
#include "positronium_levels.hpp"

namespace radiation::magnetic {

inline constexpr double lightSpeed = PhysicalConstants::speedOfLight<double>();   // cm/s
inline constexpr double criticalGauss = PhysicalConstants::criticalMagneticField<double>();
enum class Mode { parallel, perpendicular };    // E_wave in / normal to the (k,B) plane

// A straight path segment with constant field strength and linearly varying
// sin(theta_kB). Split at extrema and at reversals of the parallel direction.
struct Segment {
    double seconds, gauss, electricStatvoltPerCm;
    double sineBegin, sineEnd;
    int along;    // sign of k dot B, +/-1
};

namespace detail {

inline constexpr int maxLevel = 12;
inline constexpr double inverseBohrCm = PhysicalConstants::inverseBohrRadius<double>();

// j >= k. An unequal pair represents both assignments to the charges.
struct Channel {
    int j, k;
    double threshold, difference;
};

inline double mass(int j, double b) {
    return std::sqrt(1 + 2 * j * b);
}

inline double ceiling(double b) {
    return 1 + mass(maxLevel + 1, b);
}

inline void validate(double epsilon, Mode mode, Segment const &s) {
    if (!(epsilon > 0 && std::isfinite(epsilon) &&
            (mode == Mode::parallel || mode == Mode::perpendicular) &&
            s.seconds >= 0 && std::isfinite(s.seconds * lightSpeed) &&
            s.gauss >= 0 && s.gauss <= 10 * criticalGauss &&
            s.sineBegin >= 0 && s.sineBegin <= 1 && s.sineEnd >= 0 && s.sineEnd <= 1 &&
            (s.along == 1 || s.along == -1))) {
        throw std::invalid_argument("Invalid magnetic photon ray or path");
    }
    if (s.electricStatvoltPerCm != 0) {
        throw std::domain_error("Magnetic conversion requires a local frame with zero electric field");
    }
}

template <class Visit>
inline void channels(double w, double b, Mode mode, Visit visit) {
    // For b <= .002 all supported open channels have z >= 1000,
    // so even the largest level polynomial leaves zero opacity in double.
    if (w < 2 || b <= .002) {
        return;
    }
    for (int j = mode == Mode::parallel ? 0 : 1; j <= maxLevel; ++j) {
        double const mj = mass(j, b);
        if (1 + mj > w) {
            break;
        }
        for (int k = 0; k <= j; ++k) {
            double const mk = mass(k, b);
            if (mj + mk > w) {
                break;
            }
            visit(Channel{j, k, mj + mk, mj - mk});
        }
    }
}

// Recurrence for L_k^n(z). The degree here is at most 12.
inline double laguerre(int k, int n, double z) {
    double a = 0, p = 1;
    for (int i = 1; i <= k; ++i) {
        double const next = ((2 * i - 1 + n - z) * p - (i - 1 + n) * a) / i;
        a = p;
        p = next;
    }
    return p;
}

// Return p' times the coefficient per lab cm, regular even at a threshold.
// w = epsilon sin(theta), p' is the magnitude of either longitudinal
// momentum in the frame where the photon is perpendicular to B.
inline double numerator(Channel c, double w, double b, double epsilon, Mode mode) {
    double const r = .25 * w * w, z = 2 * r / b;
    if (z > 900) {
        return 0;    // Even the polynomial times exp(-z) has underflowed.
    }
    int const n = c.j - c.k;
    double const u = n * b / w;
    double d = .5 * (c.j + c.k) * b - u * u;
    if (mode == Mode::parallel) {
        d += 1;
    }
    if (c.k > 0) {
        double const p = laguerre(c.k, n, z), q = laguerre(c.k - 1, n, z);
        double const f = p * p + (double(c.j) / c.k) * q * q;
        double const cross = 2 * b * c.j;
        if (mode == Mode::parallel) {
            d = d * f + cross * p * q;
        } else {
            // L_k^(n-1) = L_k^n - L_(k-1)^n also works for n=0.
            d = d * f + cross * (2 * laguerre(c.k - 1, n + 1, z) * (p - q) - p * q);
        }
    }
    assert(d >= 0);
    double factor = n == 0 ? .5 : 1.;
    for (int i = c.k + 1; i <= c.j; ++i) {
        factor *= z / i;
    }
    double const scale = (4 * inverseBohrCm * b / w) * factor * d / epsilon;
    if (z < 700) {
        return scale * std::exp(-z);
    }
    double const root = std::exp(-.5 * z);
    return (scale * root) * root;
}

inline double momentumScale(Channel c, double w) {
    double const a = c.difference / w;
    return .5 * std::sqrt((w + c.threshold) * (1 - a * a));
}

inline double point(Channel c, double w, double b, double epsilon, Mode mode) {
    if (w == c.threshold) {
        throw std::domain_error("Stationary ray on a zero-width Landau resonance");
    }
    return numerator(c, w, b, epsilon, mode) /
        (std::sqrt(w - c.threshold) * momentumScale(c, w));
}

// Gauss-Legendre nodes and weights on [-1,1], positive half only.
inline constexpr std::array<double, 4> nodes{
    .1834346424956498, .5255324099163290, .7966664774136267, .9602898564975363};
inline constexpr std::array<double, 4> weights{
    .3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763};

// Integrate one open channel using y = sqrt(w - w_jk) to cancel its
// inverse square-root singularity. Return the mean over the entire segment.
inline double mean(Channel c, double lo, double hi, double b, double epsilon, Mode mode) {
    if (lo == hi) {
        return point(c, hi, b, epsilon, mode);
    }
    if (hi == c.threshold) {
        return 0;
    }
    double const start = std::max(lo, c.threshold);
    double const left = std::sqrt(start - c.threshold), right = std::sqrt(hi - c.threshold);
    double const width = (hi - start) / (left + right);
    // Limit variation in the exponential per panel, including very weak B.
    double const dz = (hi - start) * (hi + start) / (2 * b);
    int const panels = 1 + static_cast<int>(dz / 4);
    double const half = .5 * width / panels;
    double sum = 0;
    for (int i = 0; i < panels; ++i) {
        double const center = left + (2 * i + 1) * half;
        auto const integrand = [&](double y) {
            double const w = c.threshold + y * y;
            return numerator(c, w, b, epsilon, mode) / momentumScale(c, w);
        };
        for (int a = 0; a < 4; ++a) {
            double const dy = nodes[a] * half;
            sum += weights[a] * (integrand(center - dy) + integrand(center + dy));
        }
    }
    return (width / (hi - lo)) * (sum / panels);
}

inline double rate(double start, double end, double b, double epsilon, Mode mode) {
    auto const [lo, hi] = std::minmax(start, end);
    double sum = 0;
    channels(hi, b, mode, [&](Channel c) {
        sum += mean(c, lo, hi, b, epsilon, mode);
    });
    return sum;
}

}    // namespace detail

// A deterministic optical-depth integral, also useful for survival curves.
inline double opticalDepth(double epsilon, Mode mode, Segment const &s) {
    detail::validate(epsilon, mode, s);
    double const b = s.gauss / criticalGauss;
    if (b == 0 || s.seconds == 0) {
        return 0;
    }
    double const start = epsilon * s.sineBegin, end = epsilon * s.sineEnd;
    if (std::max(start, end) > detail::ceiling(b) || (start == end && start == detail::ceiling(b))) {
        throw std::domain_error("Ray outside resolved Landau levels");
    }
    return (lightSpeed * s.seconds) * detail::rate(start, end, b, epsilon, mode);
}

}    // namespace radiation::magnetic
