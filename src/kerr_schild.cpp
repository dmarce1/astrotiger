#include <cmath>
#include <stdexcept>

#include "kerr_schild.hpp"

namespace fo_ccz4::kerr_schild {

// Dumbser et al., arXiv:1707.09910, Sec. IV.D, Eqs. (55)-(56).
Data sample(Vector const &x, double spin) {
    if (!(std::abs(spin) < 1)) {
        throw std::invalid_argument("Kerr-Schild requires |spin| < 1");
    }
    double const a2 = spin * spin;
    double const q = x[0] * x[0] + x[1] * x[1] + x[2] * x[2] - a2;
    double const az = spin * x[2];
    double const sigma = std::hypot(q, 2 * az);
    if (!(sigma > 0 && std::isfinite(sigma))) {
        throw std::domain_error("Invalid Kerr-Schild coordinates");
    }
    // Rationalize the positive root inside the Cartesian sphere |x| < |a|.
    double const r = q >= 0 ? std::sqrt(0.5 * q + 0.5 * sigma)
                            : std::abs(az) * std::sqrt(2 / (sigma - q));
    if (!(r > 0)) {
        throw std::domain_error("Kerr-Schild data require positive radial coordinate");
    }
    double const invSigma = 1 / sigma;
    double const invDelta = 1 / (r * r + a2);
    Vector const l{(r * x[0] + spin * x[1]) * invDelta,
        (r * x[1] - spin * x[0]) * invDelta, x[2] / r};
    double const h = r * invSigma;
    double const u = 1 / (1 + 2 * h);
    double const f = 2 * h * u;
    double const alpha = std::sqrt(u);
    AdmData adm{};
    adm.lapse = alpha;
    for (int i = 0; i < 3; ++i) {
        adm.shift[i] = f * l[i];
        for (int j = i; j < 3; ++j) {
            adm.spatial[metric(i, j)] = std::fma(2 * h * l[i], l[j], i == j ? 1. : 0.);
        }
    }

    // l.grad r = 1, l.grad(z/r) = 0, div l = 2H. Thus H_r = l.grad H
    // and K = div_gamma(beta)/alpha = alpha [(1 + alpha^2) H_r + 4H^2].
    double const hr = invSigma - 2 * h * h;
    double const traceFactor = std::fma(1 + u, hr, 4 * h * h);
    double const dx = x[0] - 2 * r * l[0], dy = x[1] - 2 * r * l[1];
    Vector dK0{};
    for (int k = 0; k < 3; ++k) {
        double const dr = (r * x[k] + (k == 2 ? a2 * l[2] : 0.)) * invSigma;
        double const dc = ((k == 2 ? 1. : 0.) - l[2] * dr) / r;
        double const dSigma = 2 * (r * dr + a2 * l[2] * dc);
        double const dh = (dr - h * dSigma) * invSigma;
        double const du = -2 * u * u * dh;
        double const dhr = -dSigma * invSigma * invSigma - 4 * h * dh;
        Vector const dl{
            (dx * dr + (k == 0 ? r : k == 1 ? spin : 0.)) * invDelta,
            (dy * dr + (k == 1 ? r : k == 0 ? -spin : 0.)) * invDelta,
            dc};
        adm.dLapse[k] = -alpha * u * dh;
        for (int i = 0; i < 3; ++i) {
            adm.dShift[k][i] = f * dl[i] - du * l[i];
            for (int j = i; j < 3; ++j) {
                adm.dSpatial[k][metric(i, j)] = 2 * (dh * l[i] * l[j]
                    + h * (dl[i] * l[j] + l[i] * dl[j]));
            }
        }
        // Stationary advective 1+log slicing gives K0 = K + H u^2 H_r.
        double const dK = adm.dLapse[k] * traceFactor
            + alpha * ((1 + u) * dhr + du * hr + 8 * h * dh);
        dK0[k] = std::fma(u * u, dh * hr + h * dhr, dK) + f * du * hr;
    }

    // Stationarity implies 2 alpha K_ij = (Lie_beta gamma)_ij.
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            double lie = 0;
            for (int k = 0; k < 3; ++k) {
                lie += adm.shift[k] * adm.dSpatial[k][metric(i, j)]
                    + adm.spatial[metric(k, j)] * adm.dShift[i][k]
                    + adm.spatial[metric(i, k)] * adm.dShift[j][k];
            }
            adm.extrinsic[metric(i, j)] = lie / (2 * alpha);
        }
    }
    auto const state = fromAdm(adm);
    return {state, {state[K] + h * u * u * hr, dK0}};
}

Parameters gauge() {
    return {.harmonic = false, .frozenShift = false, .k1 = 0, .k2 = 0, .k3 = 0,
        .eta = 0, .f = 0.75, .e = 2, .advectShift = false};
}

State stationaryRhs(State const &u, Gradient const &du, Slicing const &reference) {
    // The physical solution evolves freely. Only the prescribed K0 profile
    // is stationary. Differentiate its contribution in the A_i equation too.
    auto rate = rhs(u, du, gauge());
    rate[logAlpha] += 2 * reference.k0;
    for (int k = 0; k < 3; ++k) {
        rate[A + k] += 2 * reference.dK0[k];
    }
    return rate;
}

} // namespace fo_ccz4::kerr_schild
