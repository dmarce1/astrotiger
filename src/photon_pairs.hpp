// gamma + gamma <-> e+ + e-. Photon energies in m_e c², rates per path.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>

#include "compton_quadrature.hpp"

namespace radiation::angular::pairs {

// s times the unpolarized Breit-Wheeler cross section in Thomson units.
// Accept s-1 so even a thermally broadened line very near threshold resolves
// the square-root onset. log((1+v) sqrt(s)) = atanh(v), also when v rounds to 1.
inline double cross(double excess) {
    if (excess <= 0) {
        return 0;
    }
    double const inverse = 1 / (1 + excess);
    double const v = std::sqrt(excess * inverse);
    return .375 *
        ((3 - sqr(sqr(v))) * (std::log1p(v) + .5 * std::log1p(excess)) - v * (1 + inverse));
}

// Average the relative flux times sigma over the incident ring azimuth.
// Same-ring, same-band events are allowed, including in a single slab bin.
inline double collision(Ray const& a, Ray const& b, double product, bool slab) {
    // The squared chord vanishes exactly for coincident 3D beams.
    double const center = slab ?
        1 - a.lab[0] * b.lab[0] :
        .5 * (sqr(a.lab[0] - b.lab[0]) + sqr(a.lab[1] - b.lab[1]) + sqr(a.lab[2] - b.lab[2]));
    double const transverse = slab ? a.lab[1] * b.lab[1] : 0;
    double const half = .5 * product;
    if (half * (center + transverse) <= 1) {
        return 0;
    }
    if (transverse == 0) {
        return cross(half * center - 1) / half;
    }
    // Poutanen & Svensson (1996), A.5. Integrate only above threshold.
    // phi = pi - phi_max (1-u²) removes the root at the moving endpoint.
    double const limit = std::acos(std::clamp((1 / half - center) / transverse, -1., 1.));
    double sum = 0;
    kn::integrate<8>(0, 1, [&](double u, double wt) {
        double const q = center + transverse * std::cos(limit * (1 - u * u));
        sum += wt * u * cross(q * half - 1);
    });
    return 2 * limit * sum / (std::numbers::pi * half);
}

// Spontaneous thermal two-photon emissivity per n+ n- c sigma_T, integrated
// in the fluid frame. Svensson, Larsson & Poutanen (1996), Eq. (1).
// t=(x-1)/sqrt(x theta), s=1+x theta u² remove both narrow exponentials.
// Evaluate exp(1/theta) K_2(1/theta) by the Jüttner momentum integral.
inline void line(double theta, double rest, double scale, std::span<Ray const> rays,
    auto const& bands, auto& emission) {
    struct Point {
        double u2, weight;
    };
    std::array<Point, 24> points;
    int i = 0;
    double k = 0;
    auto const radial = [&](double u, double weight) {
        double const w = weight * u * std::exp(-u * u);
        double const y = theta * u * u;
        k += w * u * (1 + y) * std::sqrt(2 + y);
        points[i++] = {u * u, w};
    };
    kn::integrate<12>(0, 2.5, radial);
    kn::integrate<12>(2.5, 7, radial);
    k *= 2 * std::sqrt(theta);
    auto const spectrum = [&](double t) {
        double const y = .5 * t * std::sqrt(theta);
        double const root = std::sqrt(1 + y * y) + std::abs(y);
        double const x = y < 0 ? 1 / sqr(root) : sqr(root);
        double const dx = 2 * x * std::sqrt(x * theta) / (1 + x);
        double integral = 0;
        for (auto const& p : points) {
            integral += p.weight * cross(x * theta * p.u2);
        }
        return std::array{x, dx * (4 * x / sqr(k)) * std::exp(-t * t) * integral};
    };

    // Integrate each linear deposition interval, even on fine grids or
    // when the cold line is much narrower than a single interval.
    auto const n = bands.size();
    emission.assign(n * (rays.size() / 2), 0.);
    for (std::size_t j = 1; j < rays.size(); j += 2) {
        double const d = rays[j].doppler;
        auto* row = emission.data() + (j / 2) * n;
        if (j > 1 && d == rays[j - 2].doppler) {
            std::copy_n(row - n, n, row);
            continue;
        }
        double low = -7;
        std::size_t receiver = 0;
        auto const integrate = [&](double high) {
            if (low < high) {
                kn::integrate<12>(low, high, [&](double t, double weight) {
                    auto const [x, photons] = spectrum(t);
                    deposit(row, bands, x * rest / d, scale * weight * photons, receiver);
                });
                low = high;
            }
        };
        // Merge the moving boundaries with four panels resolving exp(-t²).
        std::size_t g = 0;
        for (double end : {-2.5, 0., 2.5, 7.}) {
            while (g < n) {
                double const x = d * bands[g].photon / rest;
                double const t = (x - 1) / std::sqrt(x * theta);
                if (t >= end) {
                    break;
                }
                integrate(t);
                ++g;
            }
            integrate(end);
        }
    }
    // Fluid half of the dual grid. Recover dOmega_fluid / 4pi before
    // projection. Four-volume is invariant, and the lab photon energy is x/D.
    for (std::size_t j = 1; j < rays.size(); j += 2) {
        double const omega = rays[j].weight * (1 + 1 / sqr(rays[j].doppler));
        for (std::size_t g = 0; g < n; ++g) {
            emission[(j / 2) * n + g] *= omega;
        }
    }
}

// Radiation densities are in D c² / R. The extra unknown 2 b z (b is the
// background electron mass per D) is in the same count units as E_g / eps_g.
// With no absorption, all matrix columns preserve their sum. Freeze the
// collision partners, never the population being consumed.
inline void assemble(auto& cache, auto const& bands, auto& work, std::span<Ray const> rays,
    bool slab, double rest, double theta, double w, double chi, double ratio, double b, double z) {
    auto const m = rays.size(), n = bands.size();
    auto& emission = cache.annihilation;
    line(theta, rest, .5 * ratio * chi * (1 + z) / w, rays, bands, emission);

    // One partner is a lab photon, so chi = sigma_T n_net(proper) needs W.
    // Add both destruction rates once per unordered pair of phase space cells.
    auto& loss = cache.pair;
    loss.assign(m * n, 0.);
    double const factor = chi * w / (ratio * b);
    for (std::size_t g = 0; g < n; ++g) {
        double const eg = bands[g].photon / rest;
        for (std::size_t h = g; h < n; ++h) {
            double const eh = bands[h].photon / rest;
            if (eg * eh <= 1) {
                continue;
            }
            double const aRate = factor * work[g].state[0] / eg;
            double const bRate = factor * work[h].state[0] / eh;
            for (std::size_t i = g * m; i < (g + 1) * m; ++i) {
                for (std::size_t j = g == h ? i : h * m; j < (h + 1) * m; ++j) {
                    double const rate = collision(rays[i - g * m], rays[j - h * m], eg * eh, slab);
                    loss[i] += rate * bRate * cache.nodes[j].fraction;
                    if (i != j) {
                        loss[j] += rate * aRate * cache.nodes[i].fraction;
                    }
                }
            }
        }
    }
    for (std::size_t g = 0; g < n; ++g) {
        auto& p = cache.counts[g];
        p.creation = p.annihilation = 0;
        for (std::size_t i = 0; i < m; ++i) {
            auto& node = cache.nodes[g * m + i];
            double const rate = loss[g * m + i];
            node.loss += rate;
            p.creation += rate * node.fraction;
            if (i % 2) {
                p.annihilation += emission[(i / 2) * n + g];
            }
        }
    }
}

}    // namespace radiation::angular::pairs
