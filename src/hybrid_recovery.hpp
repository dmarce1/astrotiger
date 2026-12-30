// Valencia and ValenciaDivClean share the same BSk24 recovery at B = 0.
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "bsk24.hpp"

namespace valencia::detail {

// Allow headroom for both W^2 and 1/(gamma-1) in the forward map.
inline bool needsEnergyScaling(double density, double pressure) {
    return std::max(density, pressure) >= 0x1p900;
}

// E_fluid - D = D (W-1) + rho epsilon + (rho epsilon + p) W^2 v^2.
// Subtract the rest energy analytically, including in the dilute crust.
inline double fluidExcess(double rho, double pressure, double w, double u2, Eos eos,
    bool large) {
    // Divide before multiplying when the kinetic numerator may overflow.
    double const kinetic = large ? rho * w * (u2 / (w + 1)) : rho * w * u2 / (w + 1);
    if (!eos.hybrid) {
        double const thermal = pressure / (eos.gamma - 1);
        return kinetic + thermal * (1 + eos.gamma * u2);
    }
    auto const c = cold(rho);
    if (!(std::isfinite(pressure)
            && pressure >= (1 - 64 * std::numeric_limits<double>::epsilon()) * c.pressure)) {
        throw std::domain_error("Pressure outside the BSk24 hybrid EOS");
    }
    double const internal = rho * c.epsilon + std::max(0., pressure - c.pressure) / (eos.gamma - 1);
    if (large) [[unlikely]] {
        // Form the enthalpy in half units before multiplying by u^2.
        return kinetic + internal + (0.5 * internal + 0.5 * pressure) * (2 * u2);
    }
    return kinetic + internal + (internal + pressure) * u2;
}

struct HybridSolution {
    double rho, pressure, inverseW, bv, inverseInertia, correction;
    double acoustic, advective;

    void correct(double &energy, double volume, double *correctedTau) const {
        if (correction > 0) {
            if (!correctedTau) {
                throw std::domain_error("BSk24 state requires a cold energy correction");
            }
            energy += correction;
            *correctedTau = std::fma(volume, correction, *correctedTau);
        }
    }
};

// Mignone & McKinney (2007), Appendix A, using y = Q-D, Q = rho h W^2.
// As in Kastaun et al. (arXiv:2005.01821), impose the cold energy bound
// inside the solve. This preserves D, S_i and B^i even on the cold branch.
// Mass is densitized. Arguments following unit use unit as energy scale
// and sqrt(unit) for B.
// Look up the EOS at the unscaled rest-mass density.
template <bool Magnetic>
HybridSolution recoverHybrid(double gamma, double mass, double volume, double unit,
    double excess, double s2, double b2 = 0, double sb = 0) {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    double const density = mass * (1 / volume);
    double const d = density / unit;
    double const available = excess - 0.5 * b2;
    if (!(available > 0 && b2 >= 0 && s2 >= 0 && std::isfinite(sb)
            && s2 <= (1 + 64 * eps) * excess * (2 * d + excess))) {
        throw std::domain_error("Invalid momentum or energy for BSk24 recovery");
    }

    double const cross2 = std::max(0., b2 * s2 - sb * sb);
    double const limit = maxDensity();
    // Compare before undoing the volume factor. In a curved metric the
    // last knot can round upward by one ulp when undensitized.
    if (s2 == 0 && mass > volume * limit) {
        throw std::domain_error("Static density outside causal BSk24 range");
    }
    double lo = 0, hi = std::numeric_limits<double>::infinity();
    double y = 2 * available;
    for (int iteration = 0; iteration < 96; ++iteration) {
        double const q = d + y;
        double const inv = 1 / (q + b2);
        double const bv = sb / q;
        double const v2 = (s2 + (2 * q + b2) * bv * bv) * inv * inv;
        double const z = std::sqrt(std::max(0., 1 - v2));
        if (!(z > 0 && q * z >= (1 - 64 * eps) * d)) {
            lo = y; // No subluminal solution with h >= 1 below this Q.
        } else if (density * z > (1 + 64 * eps) * limit) {
            hi = y; // rho increases with Q, even when D exceeds the table.
        } else {
            // A moving state at the upper endpoint can reconstruct a few
            // ulps above the last knot as the velocity solve converges.
            double const rho = std::min(limit, density * z);
            auto const c = cold(rho);
            double const pc = c.pressure / unit;
            double const hc = 1 + c.epsilon + c.pressure / rho;
            double const electric2 = cross2 * inv * inv;
            double const fluid = available - 0.5 * electric2;
            double const internal = fluid - v2 * (y + d * z / (1 + z));
            double const heat = internal - d * z * c.epsilon;
            double const thermal = (gamma - 1) * std::max(0., heat);
            // Below the cold curve solve Q/W^2 = rho h_c instead of
            // Q = E_fluid + p. Rationalize 1 - z for cold, slow flows.
            double const residual = heat < 0
                ? y * z * z - d * z * (v2 / (1 + z) + c.epsilon) - pc
                : y - fluid - (pc + thermal);
            // At rest rho = D and the energy equation gives the pressure
            // directly. Avoid another table lookup on static TOV nodes.
            if (v2 == 0 || std::abs(residual) <= 8 * eps * std::max(y, available)) {
                double const correction =
                    heat < -64 * eps * std::max(y, excess) ? -unit * heat : 0;
                double const pressure = c.pressure + unit * thermal;
                if (!(pressure > 0 && std::isfinite(pressure) && std::isfinite(correction))) {
                    break;
                }
                double const inertiaInv = v2 == 0 ? 1 / (q - residual + b2) : inv;
                HybridSolution result{rho, pressure, z, bv, inertiaInv, correction, 0, 0};
                if constexpr (!Magnetic) {
                    // rho h c_s^2 = rho P_c' + gamma p_th. Keep the
                    // complementary weight accurate even for hot gamma=2.
                    double const a = z * z * (d * z * c.derivative + gamma * thermal);
                    double const b = d * z * (hc - c.derivative)
                        + (2 - gamma) * gamma * std::max(0., heat);
                    if (!(a >= 0 && b >= 0 && a + b > 0)) {
                        throw std::domain_error("Noncausal BSk24 sound speed");
                    }
                    double const inverse = 1 / (a + b);
                    result.acoustic = a * inverse;
                    result.advective = b * inverse;
                }
                return result;
            }
            if (residual < 0) {
                lo = y;
            } else {
                hi = y;
            }
            // q z dz/dy = m, d(rho h_c)/d(rho) = h_c + P_c'.
            double const m = v2 - electric2 * inv;
            double const drho = d * m / (q * z);
            double const slope = heat < 0
                ? z * z + 2 * m - (hc + c.derivative) * drho
                : z * z + (2 - gamma) * m + ((gamma - 1) * hc - c.derivative) * drho;
            if (slope > 0) {
                double const trial = y - residual / slope;
                if (
#ifndef NDEBUG
                    std::isfinite(trial) &&
#endif
                    trial > lo && trial < hi) {
                    y = trial;
                    continue;
                }
            }
        }
        y = std::isfinite(hi) ? 0.5 * (lo + hi) : lo + std::max(lo, d);
        if (!(y > lo && y < hi)) {
            break;
        }
    }
    throw std::domain_error("No physical BSk24 primitive state in the recovery bracket");
}

} // namespace valencia::detail
