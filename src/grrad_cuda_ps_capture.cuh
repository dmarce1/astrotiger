// Capture on thermal and resolved shells, following positronium.hpp.
// Each incident shell owns a single knot histogram and transition row.
#pragma once

#include <cmath>

#include "grrad_cuda_kinetics.hpp"
#include "grrad_cuda_leptons.cuh"
#include "grrad_cuda_ps_match.cuh"

namespace grrad::gpu::collisions::ps {

struct Capture {
    Model const &m;
    Zone &zone;
    int donor;
    Channel state;
    double normalization, norm;
    double population{}, total{};
    bool ok = true;

    __device__ void add(double energy, double weight) {
        double const gain = normalization * population * weight;
        if (!(gain >= 0 && energy > 0 && isfinite(gain) && isfinite(energy))) {
            ok = false;
            return;
        }
        total += gain;
        leptons::photon(m, zone, donor, energy, .5 * gain);
    }

    // Exact two-body recoil in the COM. cos2 is the squared cosine between
    // the lepton axis and the boost. Average the sin² dipole law over azimuth
    // (Petraki et al., arXiv:1611.01394, Eq. 3.6). Negative cos2 denotes an isotropic axis.
    __device__ __noinline__ void photon(Sample const &v, Angle const *angles, double boost,
        double momentum, double cos2, double rate) {
        double const b = state.level.defect, q = v.q, root = v.root;
        double const energy = (q * q + b * (1 - b / 4)) / root;
        if (momentum == 0) {
            add(energy, rate);
            return;
        }
        if (state.rel && cos2 >= 0) {
            // For a thermal pair the boost direction is independent of the
            // relative axis. Otherwise rotate about that axis before boosting.
            double const along = sqrt(cos2), across = sqrt(1 - cos2);
            for (int j = 0; j < 12; ++j) {
                double const mu = angles[j].mu, sine = angles[j].sine, w = angles[j].weight;
                constexpr double cosine[]{.9238795325112867, .3826834323650898,
                    -.3826834323650898, -.9238795325112867};
                if (across == 0) {
                    add(energy * (boost + momentum * mu), .5 * rate * w);
                    double const t = momentum * sine;
                    double const backward = (1 + t * t) / (boost + momentum * mu);
                    add(energy * backward, .5 * rate * w);
                    continue;
                }
                for (double cp : cosine) {
                    double const shift = momentum * (along * mu + across * sine * cp);
                    add(energy * (boost + shift), .125 * rate * w);
                    add(energy * (boost - shift), .125 * rate * w);
                }
            }
            return;
        }
        integrate(m.table->gauss4, -1., 1., [&](double mu, double w) {
            double const axial = cos2 < 0 ? 1. / 3 :
                cos2 * mu * mu + .5 * (1 - cos2) * (1 - mu * mu);
            add(energy * (boost + momentum * mu), polarWeight(state, q, root, axial) * w * rate);
        });
    }

    // For fixed incident Lorentz factors 1+a, 1+b, recover the COM boost
    // and its projection along the lepton axis. Use excess energies near rest.
    __device__ void fixed(Sample const &v, Angle const *angles, double a, double b, double rate) {
        double const q = v.q, root = v.root;
        double const k = .5 * (a + b);
        double const p = sqrt(fmax(0., (k * (2 + k) - q * q))) / root;
        double const cos = p > 0 ? fmin(1., fabs(a - b) / (2 * q * p)) : 0.;
        photon(v, angles, (1 + k) / root, p, cos * cos, rate);
    }

    // One or two Maxwell-Jüttner partners, or two discrete shells. Reuse
    // the angular sample across all bath nodes with the same momentum.
    __device__ __noinline__ void point(double ga, double gb, double q, double weight) {
        double const root = sqrt(1 + q * q);
        auto const v = sample(*m.ps, state, q, root);
        double const w = weight * v.total();
        double const theta = zone.theta, t = sqrt(theta);
        if (ga == 0 && gb == 0) {
            // Cannoni, arXiv:1311.4494, Eq. 10.
            double const y = q / t;
            double const base = 4 * root * root * y * (w / theta) *
                exp(-2 * y * y / (1 + root)) / (norm * norm * sqrt(2 * root));
            for (auto const &r : m.ps->radial) {
                double const u = theta * r[0] / (2 * root);
                photon(v, nullptr, 1 + u, sqrt(u * (2 + u)), -1., base * r[1] * sqrt(2 + u));
            }
            return;
        }
        Angle angles[12];
        if (state.rel) {
            continuumAngles(m, state, v, angles);
        }
        double const a = ga - 1;
        if (gb > 0) {
            double const b = gb - 1;
            if (a == 0 || b == 0) {
                fixed(v, angles, a, b, (1 + q * q) * v.total() / (q * ga * gb));
            } else {
                double const x = sqrt(a * (2 + b)), y = sqrt(b * (2 + a));
                fixed(v, angles, a, b, 2 * w * root * root / (ga * gb * x * y));
            }
            return;
        }
        double const p = sqrt(a * (2 + a));
        double const r = sqrt(.5 * a), h = sqrt(1 + .5 * a);
        double const d = r * root - h * q;
        double const low = 2 * d * d;
        double const base = 8 * root * root * root * (q / t) * (w / theta) *
            exp(-low / theta) / (ga * norm);
        double const span = 4 * p * q * root / theta;
        if (span == 0) {
            fixed(v, angles, a, low, base);
        } else {
            double const f = -expm1(-span);
            integrate(m.table->gauss6, 0., 1., [&](double u, double wt) {
                fixed(v, angles, a, low - theta * log1p(-u * f), wt * base * (f / span));
            });
        }
    }

    // Resolve both the narrow Coulomb peak at q ~ alpha/2 and the high-q tail.
    // Split once more at the minimum bath energy if it lies inside the interval.
    __device__ void panels(double ga, double gb, double low, double high, double peak) {
        low = fmax(0., low);
        if (!state.rel) {
            high = fmin(qMax, high);
        }
        if (low >= high) {
            return;
        }
        constexpr double scale = alpha / 2;
        if (!isfinite(high / scale)) {
            ok = false;
            return;
        }
        double a = asinh(low / scale);
        auto const panel = [&](double b) {
            if (b > a) {
                integrate(m.table->gauss12, a, b, [&](double y, double w) {
                    double const q = scale * sinh(y);
                    point(ga, gb, q, w * sqrt(q * q + scale * scale));
                });
                a = b;
            }
        };
        auto const interval = [&](double end) {
            double const b = asinh(end / scale);
            panel(fmin(b, 1.5));
            panel(fmin(b, 3.));
            while (b > a + 1.5) {
                panel(a + 1.5);
            }
            panel(b);
        };
        if (peak > low && peak < high) {
            interval(peak);
        }
        interval(high);
    }

    // Give a pair of cold delta functions the unresolved bath dispersion.
    __device__ void partner(double ga, double gb, double count) {
        population = count;
        double const theta = zone.theta;
        if (ga == 0 || gb == 0 || (ga == 1 && gb == 1)) {
            double const g = ga == 1 && gb == 1 ? 0. : fmax(ga, gb);
            if (g == 0) {
                double const t = sqrt(theta);
                double const high = 7 * t * (state.rel ? sqrt(1 + 12.25 * theta) : 1.);
                panels(0., 0., 0., high, t);
            } else {
                double const a = g - 1, r = sqrt(.5 * a), h = sqrt(1 + .5 * a);
                double const center = r * sqrt(1 + 20 * theta);
                double const width = h * sqrt(20 * theta);
                panels(g, 0., center - width, center + width, r);
            }
            return;
        }
        double const a = ga - 1, b = gb - 1;
        if (a == 0 || b == 0) {
            double const q = sqrt(.5 * (a + b));
            if (state.rel || q <= qMax) {
                point(ga, gb, q, 1.);
            }
            return;
        }
        double const x = sqrt(a * (2 + b)), y = sqrt(b * (2 + a));
        panels(ga, gb, fabs(a - b) / (x + y), .5 * (x + y), 0.);
    }
};

} // namespace grrad::gpu::collisions::ps
