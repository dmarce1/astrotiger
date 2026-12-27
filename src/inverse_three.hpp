// Three photons -> free e+ e-. Isotropic photon directions in the fluid frame.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "three_photon.hpp"

namespace radiation::angular::pairs {

// Energies are in m_e c². Each callback gives the Lorentz factor of either
// lepton and a weight. Weights sum to <v X / (abc)> for an ordered photon
// triple. The caller supplies pi alpha / 32, the reduced Compton volume
// and the densities. The spin average in the inverse process is half the
// forward one (8 incoming polarization states versus 4 incoming spins).
// See Prakapenia et al. (2020), Eqs. 2-9, for the reciprocal integral.
inline void inverseThree(double a, double b, double c, double cutoff, auto const& add) {
    if (!(a > 0 && b > 0 && c > 0 && std::isfinite(a + b + c) &&
            cutoff > 0 && cutoff < 2. / 3)) {
        throw std::invalid_argument("Invalid inverse three-photon energies or cutoff");
    }
    // Keep the softest photon on the outer leg of the triangle.
    std::array energies{a, b, c};
    std::sort(energies.begin(), energies.end());
    a = energies[2];
    b = energies[1];
    c = energies[0];
    double const energy = (a + b) + c;
    if (energy <= 2) {
        return;
    }

    // P = |k1+k2+k3|, p = |k1+k2|. The two relative cosines and the
    // azimuth of k3 about k1+k2 give the measure P dP dp dphi/(4abc pi)
    // with reflection symmetry restricting phi to [0,pi]. Each COM energy
    // fraction x_i lies in [cutoff, min(1, 2-2 cutoff)] and satisfies
    // x_i (energy-P) <= 2 E_i <= x_i (energy+P).
    double const xmax = std::min(1., 2 * (1 - cutoff));
    double const minP = std::max({0., 2 * a / xmax - energy, energy - 2 * c / cutoff});
    double const span = (energy - minP) * (energy + minP) - 4;
    if (span <= 0) {
        return;
    }
    double const inverse = 1 / (a * b * c);
    double const ab = a + b;
    // P² = minP² + span sin²(t) resolves both P=0 and the pair threshold.
    kn::integrate<10>(0., std::numbers::pi / 2, [&](double t, double wt) {
        double const st = std::sin(t), ct = std::cos(t);
        double const P = std::sqrt(minP * minP + span * st * st);
        double const s = 1 + .25 * span * ct * ct;
        double const f = 2 * s;
        // q_ij = k_i dot k_j. The COM cutoff on x3 = 1-q12/f limits p.
        double const lo = std::max({a - b, std::abs(P - c),
            std::sqrt(std::max(0., ab * ab - 2 * f * (1 - cutoff)))});
        double const hi = std::min(P + c,
            std::sqrt(std::max(0., ab * ab - 2 * f * (1 - xmax))));
        if (!(hi > lo)) {
            return;
        }
        three_detail::AxisRule const axis(s);
        double average = 0;
        kn::integrate<6>(lo, hi, [&](double p, double wp) {
            double const q12 = .5 * (ab - p) * (ab + p);
            double const x3 = std::clamp(1 - q12 / f, cutoff, xmax);
            // mu and nu are cosines of k1 and k3 relative to k1+k2.
            double const mu = std::clamp((p * p + (a - b) * ab) / (2 * p * a), -1., 1.);
            double const nu = std::clamp(((P - p) * (P + p) - c * c) / (2 * p * c), -1., 1.);
            double const center = a * c * (1 - mu * nu);
            double const width = a * c * std::sqrt((1 - mu * mu) * (1 - nu * nu));
            // q13 = center - width cos(phi). Restrict the angular interval
            // before sampling to resolve the other two COM cutoffs.
            double const lower = std::max(0., f * cutoff - q12);
            double const upper = std::min(f - q12, f * (1 - cutoff));
            if (center + width < lower || center - width > upper) {
                return;
            }
            auto const angle = [&](double q) {
                return std::acos(std::clamp((center - q) / width, -1., 1.));
            };
            double const first = width > 0 ? angle(lower) : 0.;
            double const last = width > 0 ? angle(upper) : std::numbers::pi;
            if (last <= first) {
                return;
            }
            kn::integrate<6>(first, last, [&](double phi, double w) {
                double const x2 = std::clamp(1 - (center - width * std::cos(phi)) / f, cutoff, 1.);
                double const x1 = std::clamp(2 - x3 - x2, cutoff, 1.);
                average += wp * w * axis.average(s, {x1, x2, x3});
            });
        });
        double const v = std::sqrt((s - 1) / s);
        double const weight =
            wt * st * ct * span * inverse * inverse * v * average / (4 * std::numbers::pi);
        if (!(weight >= 0 && std::isfinite(weight))) {
            throw std::domain_error("Invalid inverse three-photon differential rate");
        }
        if (weight == 0) {
            return;
        }
        // The same angle-averaged COM approximation as the forward kernel.
        // Symmetric boosting preserves mean energy even at low order.
        double const mean = .5 * energy;
        double const spread = std::min(mean - 1, .5 * P * v);
        kn::integrate<6>(0., 1., [&](double u, double w) {
            add(mean - spread * u, .5 * weight * w);
            add(mean + spread * u, .5 * weight * w);
        });
    });
}

}    // namespace radiation::angular::pairs
