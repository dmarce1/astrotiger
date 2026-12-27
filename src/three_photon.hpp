// Direct e+ e- -> 3 gamma. Energies in m_e c², rates in c sigma_T.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "compton_quadrature.hpp"

namespace radiation::angular::pairs {

namespace three_detail {

// The crossed double Compton matrix element, summed over photon polarizations
// and averaged over spins. Ravenni & Chluba (2020), A.1, with the crossing
// of Prakapenia et al. (2020), Eq. 9. Both kappa sets are positive now.
// Crossing one fermion reverses the overall sign of X. Return -X divided by
// sum_i 1/(1-t_i²), the unnormalized density of the three angular rules.
inline double weightedMatrix(double s, std::array<double, 3> const& energy,
    std::array<double, 3> const& t, double minimum) {
    double a = 0, b = 0, c = 0, z = 0, A = 1, B = 1, density = 0, off = 0;
    for (int i = 0; i < 3; ++i) {
        // t = beta_cm cos(theta). Guard very narrow collinear cones where
        // 1 - beta rounds to zero using 1/(s (1 + beta)) instead.
        double const minus = std::max(minimum, 1 - t[i]);
        double const plus = std::max(minimum, 1 + t[i]);
        double const k = energy[i] * minus, l = energy[i] * plus;
        double const inv = 1 / (k * l);
        // Form ab - c without subtracting the soft photon's diagonal pole.
        off += (a * k + b * l) * inv;
        a += l * inv;
        b += k * inv;
        c += inv;
        z += k * l;
        A *= k;
        B *= l;
        density += sqr(energy[i]) * inv;
    }
    double const x = 2 * s;
    double const rho = 4 * density - 6;
    double const tail = (A + B) * (1 + x) + x * x * (1 - z) + 2 * z -
        (a * A + b * B) * (2 + (1 - x) * z / x);
    return (2 * off * (off + 8 - (a + b) * (2 + x)) + 2 * x * (a * a + b * b) +
        2 * (off + c * (2 - x)) * rho + 8 * c - 4 * x * tail / (A * B)) / density;
}

// Isotropic incident axis relative to the COM photon triangle. Each photon
// serves as the polar axis once, with atanh(beta cos(theta)) uniform. Weight
// by the reciprocal *sum* of sampling densities to avoid double counting.
// Charge conjugation and reflection in the triangle remove two half-ranges.
struct AxisRule {
    struct Polar {
        double parallel, transverse, weight;
    };
    std::array<Polar, 10> polar;
    std::array<double, 12> cosine;
    double minimum;

    explicit AxisRule(double s) {
        double const beta = std::sqrt((s - 1) / s);
        double const rapidity = std::asinh(std::sqrt(s - 1));
        minimum = 1 / (s * (1 + beta));
        int i = 0;
        kn::integrate<10>(0, 1, [&](double u, double w) {
            double const t = std::tanh(u * rapidity);
            polar[i++] = {t, std::sqrt(std::max(0., (beta - t) * (beta + t))),
                w * (beta > 0 ? rapidity / beta : 1.) / cosine.size()};
        });
        for (int j = 0; j < static_cast<int>(cosine.size()); ++j) {
            cosine[j] = std::cos(std::numbers::pi * (j + .5) / cosine.size());
        }
    }

    double average(double s, std::array<double, 3> const& x) const {
        // At threshold the Ore-Powell expression is independent of angle.
        if (s == 1) {
            return 16 * (sqr(x[0] * (1 - x[0])) + sqr(x[1] * (1 - x[1])) +
                sqr(x[2] * (1 - x[2]))) / sqr(x[0] * x[1] * x[2]);
        }
        double const area2 = 2 * std::sqrt((1 - x[0]) * (1 - x[1]) * (1 - x[2]));
        double result = 0;
        for (int i = 0; i < 3; ++i) {
            int const j = (i + 1) % 3, k = (i + 2) % 3;
            double const cij = 1 - 2 * (1 - x[k]) / (x[i] * x[j]);
            double const cik = 1 - 2 * (1 - x[j]) / (x[i] * x[k]);
            double const sij = area2 / (x[i] * x[j]), sik = area2 / (x[i] * x[k]);
            std::array const energy{s * x[i], s * x[j], s * x[k]};
            for (auto const& p : polar) {
                double sum = 0;
                for (double cp : cosine) {
                    double const v = p.transverse * cp;
                    std::array const t{p.parallel, p.parallel * cij + v * sij,
                        p.parallel * cik - v * sik};
                    sum += weightedMatrix(s, energy, t, minimum);
                }
                result += p.weight * sum;
            }
        }
        return result;
    }
};

}    // namespace three_detail

// s = gamma_cm², x_i = photon energy / sqrt(s) in the pair COM. Each call
// to add(x_i, weight) supplies one photon with weight gamma+ gamma- times
// the event rate in Thomson units. The three x_i sum to two, pointwise.
// A positive COM cutoff resolves the infrared divergence at nonzero speed
// (Lee 2020, Eq. 1). No virtual corrections or positronium formation.
inline void threePhoton(double s, double cutoff, auto const& add) {
    if (!(s >= 1 && std::isfinite(s) && cutoff > 0 && cutoff < 2. / 3)) {
        throw std::invalid_argument("Expected gamma_cm² >= 1 and 0 < three-photon cutoff < 2/3");
    }
    constexpr double alpha = 7.2973525643e-3;    // CODATA 2022
    // dPhi_3 = 4s dx1 dx2 / (128 pi³) after averaging orientations.
    // Ordering x1 <= x2 <= x3 cancels the identical-particle 1/3! factor.
    double const prefactor = 3 * alpha * s / (16 * std::numbers::pi);
    three_detail::AxisRule const rule(s);
    auto const integrate = [&](double x1, double w1) {
        kn::integrate<10>(std::max(x1, 1 - x1), 1 - x1 / 2, [&](double x2, double w2) {
            std::array const x{x1, x2, 1 + ((1 - x2) - x1)};
            double const weight = prefactor * w1 * w2 * rule.average(s, x);
            for (double value : x) {
                add(value, weight);
            }
        });
    };
    // Integrate the soft pole with d log(x1). Split at the change in the
    // lower x2 bound and limit panel width even for small cutoffs.
    double upper = .5;
    while (cutoff < upper) {
        double const lower = std::max(cutoff, upper / 16);
        kn::integrate<12>(std::log(lower), std::log(upper), [&](double t, double w) {
            double const x = std::exp(t);
            integrate(x, w * x);
        });
        upper = lower;
    }
    kn::integrate<12>(std::max(cutoff, .5), 2. / 3, integrate);
}

}    // namespace radiation::angular::pairs
