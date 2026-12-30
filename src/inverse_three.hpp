// Three photons -> free e+ e-. Isotropic and directional photon distributions.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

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
                average = std::fma(wp * w, axis.average(s, {x1, x2, x3}), average);
            });
        });
        double const v = std::sqrt((s - 1) / s);
        double const weight =
            wt * st * ct * span * inverse * inverse * v * average / (4 * std::numbers::pi);
        if (
#ifndef NDEBUG
            !std::isfinite(weight) ||
#endif
            !(weight >= 0)) {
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
            double const offset = spread * u;
            double const contribution = .5 * weight * w;
            add(mean - offset, contribution);
            add(mean + offset, contribution);
        });
    });
}

// The unpolarized COM kernel is symmetric in the three photons. After
// sorting, write their energy fractions as x, 1-x+xt, 1-xt. Interpolate
// only x² X (remove the soft pole), never the threshold or the cutoff.
// The grid also covers the regular collinear edge t=0.
struct DirectionalMatrix {
    static constexpr int resolution = 16;
    static constexpr int angles = 12;
    // Near s=1 the infrared enhancement switches on over a small
    // interval. Subdivide the first cell, keeping the high-energy grid.
    static constexpr int first = 8;
    static double coordinate(double logS) {
        double const value = resolution * logS;
        return value < 1 ? first * value : value + first - 1;
    }
    static constexpr std::size_t limit = 524288;    // four MiB
    std::vector<double>& values;
    std::size_t width, stride;

    DirectionalMatrix(std::vector<double>& table, double cutoff, double highest)
      : values(table)
      , width(2 + static_cast<std::size_t>(resolution * std::log2((2. / 3) / cutoff)))
      , stride(width * (angles + 1)) {
        if (values.empty() && highest > 2. / 3) {
            auto const layers = 2 + static_cast<std::size_t>(
                coordinate(2 * std::log2(1.5 * highest)));
            values.assign(std::min(layers, limit / stride) * stride, -1.);
        }
    }

    double operator()(double s, std::array<double, 3> fractions) {
        std::sort(fractions.begin(), fractions.end());
        double const x = fractions[0];
        double const a = coordinate(std::log2(s));
        double const b = resolution * std::max(0., std::log2((2. / 3) / x));
        double const c = std::clamp(2 * angles * (1 - fractions[2]) / x, 0., double(angles));
        auto const i = static_cast<std::size_t>(a), j = static_cast<std::size_t>(b);
        int const k = std::min(angles - 1, static_cast<int>(c));
        if ((i + 2) * stride > values.size() || j + 1 >= width || c == 0) {
            return three_detail::AxisRule(s).average(s, fractions);
        }
        auto const point = [&](std::size_t l, std::size_t m, int p) {
            auto& entry = values[l * stride + m * (angles + 1) + p];
            if (entry < 0) {
                double const z = (2. / 3) * std::exp2(-double(m) / resolution);
                double const y = z * p / (2 * angles);
                double const layer = l < first ? double(l) / first : double(l - first + 1);
                double const r = std::exp2(layer / resolution);
                entry = z * z * three_detail::AxisRule(r).average(r, {z, 1 - z + y, 1 - y});
            }
            return entry;
        };
        auto const edge = [&](std::size_t l, std::size_t m) {
            return std::lerp(point(l, m, k), point(l, m, k + 1), c - k);
        };
        auto const plane = [&](std::size_t l) {
            return std::lerp(edge(l, j), edge(l, j + 1), b - j);
        };
        return std::lerp(plane(i), plane(i + 1), a - i) / (x * x);
    }
};

// q_ij = k_i dot k_j. The incoming measure N/E is Lorentz invariant
// for each ray. Consequently both the total rate and the cutoff depend
// only on lab products. The outgoing Doppler interval uses fluid energies.
inline void directionalThree(double q12, double q13, double q23, double cutoff,
    DirectionalMatrix& matrix, auto const& add) {
    double const sum = q12 + q13 + q23;
    if (sum <= 2) {
        return;
    }
    double const s = .5 * sum;
    std::array const x{std::min(1., (q12 + q13) / sum), std::min(1., (q12 + q23) / sum),
        std::min(1., (q13 + q23) / sum)};
    if (std::min({x[0], x[1], x[2]}) < cutoff) {
        return;
    }
    double const v = std::sqrt((s - 1) / s);
    double const rate = v * matrix(s, x);
    if (
#ifndef NDEBUG
        !std::isfinite(rate) ||
#endif
        !(rate >= 0)) {
        throw std::domain_error("Invalid directional three-photon absorption rate");
    }
    add(s, v, rate, x);
}

}    // namespace radiation::angular::pairs
