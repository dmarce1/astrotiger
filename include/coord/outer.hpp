// Standalone radial references. Compactified endpoints have no finite chart metric.
#pragma once

#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace coord::outer {

namespace detail {

    // Reserve exponent headroom for ratios, inverse scales and squared radii.
    inline void checkScale(double x) {
        if (!(x >= 0x1p-510 && x <= 0x1p510)) {
            throw std::invalid_argument("Outer domain scale out of range");
        }
    }

}    // namespace detail

// Geometric spacing of finite shell faces for equally spaced xi in [0,1].
class FiniteShell {
public:
    struct Sample {
        double radius;
        double drDxi;
    };

    FiniteShell(double inner, double outer)
      : inner_(inner)
      , outer_(outer) {
        detail::checkScale(inner);
        detail::checkScale(outer);
        if (!(outer - inner > 64 * std::numeric_limits<double>::epsilon() * outer)) {
            throw std::invalid_argument("Expected separated increasing shell radii");
        }
        logSpan_ = std::log1p((outer - inner) / inner);
    }

    Sample sample(double xi) const {
        assert(xi >= 0 && xi <= 1);
        // Keep both supplied interface radii exact and avoid overshoot near the outer face.
        double const r =
            xi <= 0.5 ? inner_ * std::exp(xi * logSpan_) : outer_ * std::exp((xi - 1) * logSpan_);
        return {r, r * logSpan_};
    }

private:
    double inner_, outer_, logSpan_;
};

// Source-free exterior, Phi(infinity) = 0. The normal points away from the interior.
class Vacuum {
public:
    struct Mode {
        double potential;
        double radialDerivative;
        double fluxPerSolidAngle;    // r^2 dPhi/dr, also defined at infinity
    };

    Vacuum(double matchRadius, double sourceBound)
      : radius_(matchRadius) {
        detail::checkScale(matchRadius);
        if (!(sourceBound >= 0 && sourceBound < matchRadius)) {
            throw std::invalid_argument("Source support must lie inside the matching sphere");
        }
    }

    // One harmonic coefficient in any fixed normalization. s = R/r, including s = 0.
    Mode mode(unsigned ell, double phiAtR, double s) const {
        assert(s >= 0 && s <= 1);
        assert(std::isfinite(phiAtR));
        double const scaled = ell == 0 ? phiAtR : phiAtR * std::pow(s, ell);
        double const slope = -(ell + 1.) * scaled;    // -dPhi/ds
        return {s * scaled, slope * s * (s / radius_), radius_ * slope};
    }

private:
    double radius_;
};

// Outgoing scalar q = r^2 E, q_t + c q_r = 0. No incoming characteristics.
class OutgoingLayer {
public:
    struct Sample {
        double inverseRadius;
        double heightSlope;          // dh/dr, tau = t - h(r)
        double physicalTimeSpeed;    // dxi/dt on an outgoing ray
        double retardedTimeSpeed;    // dxi/dtau on the same ray
        double delay;                // tau at observation minus emission time at R
    };

    OutgoingLayer(double matchRadius, double length, double speed)
      : radius_(matchRadius)
      , length_(length)
      , speed_(speed) {
        detail::checkScale(matchRadius);
        detail::checkScale(length);
        detail::checkScale(speed);
    }

    Sample sample(double xi) const {
        assert(xi >= 0 && xi <= 1);
        // r = R + L xi/(1-xi). Evaluate regular expressions even at xi = 1.
        double const u = 1 - xi;
        double const rate = speed_ / length_;
        return {u / (radius_ * u + length_ * xi), xi * (2 - xi) / speed_, rate * u * u, rate,
            xi * length_ / speed_};
    }

private:
    double radius_, length_, speed_;
};

}    // namespace coord::outer
