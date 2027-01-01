#pragma once

#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "grrad_cuda_three_axis.cuh"

namespace grrad::gpu::collisions::three {

template <int N, class F>
__device__ inline void quadrature(RuleNode const (&points)[N], double lo, double hi, F f) {
    for (int i = 0; i < N; ++i) {
        RuleNode const q = map(points[i], lo, hi);
        f(q.x, q.w);
    }
}

// Energies are in m_e c². Each callback gives the Lorentz factor of either
// lepton and a weight. Weights sum to <v X / (abc)> for an ordered photon
// triple. The caller supplies pi alpha / 32, the reduced Compton volume
// and the densities. The spin average in the inverse process is half the
// forward one (8 incoming polarization states versus 4 incoming spins).
// See Prakapenia et al. (2020), Eqs. 2-9, for the reciprocal integral.
__device__ inline bool isotropic(Model const &m, double a, double b, double c, double *row) {
    double const cutoff = m.cutoff;
    if (!(a >= b && b >= c && c > 0 && isfinite(a + b + c))) {
        return false;
    }
    auto const add = [&](double gamma, double value) {
        if (m.gammas) {
            leptons::split(m.gammas, m.freeBins, gamma, [&](int l, double f) { row[l] += f * value; });
        } else {
            row[0] += value;
        }
    };
    bool ok = true;
    double const energy = (a + b) + c;
    if (energy <= 2) {
        return true;
    }

    // P = |k1+k2+k3|, p = |k1+k2|. The two relative cosines and the
    // azimuth of k3 about k1+k2 give the measure P dP dp dphi/(4abc pi)
    // with reflection symmetry restricting phi to [0,pi]. Each COM energy
    // fraction x_i lies in [cutoff, min(1, 2-2 cutoff)] and satisfies
    // x_i (energy-P) <= 2 E_i <= x_i (energy+P).
    double const xmax = fmin(1., 2 * (1 - cutoff));
    double const minP = fmax(0., fmax(2 * a / xmax - energy, energy - 2 * c / cutoff));
    double const span = (energy - minP) * (energy + minP) - 4;
    if (span <= 0) {
        return true;
    }
    double const inverse = 1 / (a * b * c);
    double const ab = a + b;
    // P² = minP² + span sin²(t) resolves both P=0 and the pair threshold.
    quadrature(m.table->gauss10, 0., pi / 2, [&](double t, double wt) {
        double const st = sin(t), ct = cos(t);
        double const P = sqrt(minP * minP + span * st * st);
        double const s = 1 + .25 * span * ct * ct;
        double const f = 2 * s;
        // q_ij = k_i dot k_j. The COM cutoff on x3 = 1-q12/f limits p.
        double const lo = fmax(fmax(a - b, fabs(P - c)),
            sqrt(fmax(0., ab * ab - 2 * f * (1 - cutoff))));
        double const hi = fmin(P + c,
            sqrt(fmax(0., ab * ab - 2 * f * (1 - xmax))));
        if (!(hi > lo)) {
            return;
        }
        Axis const axis(m, s);
        double average = 0;
        quadrature(m.table->gauss6, lo, hi, [&](double p, double wp) {
            double const q12 = .5 * (ab - p) * (ab + p);
            double const x3 = clamp(1 - q12 / f, cutoff, xmax);
            // mu and nu are cosines of k1 and k3 relative to k1+k2.
            double const mu = clamp((p * p + (a - b) * ab) / (2 * p * a), -1., 1.);
            double const nu = clamp(((P - p) * (P + p) - c * c) / (2 * p * c), -1., 1.);
            double const center = a * c * (1 - mu * nu);
            double const width = a * c * sqrt((1 - mu * mu) * (1 - nu * nu));
            // q13 = center - width cos(phi). Restrict the angular interval
            // before sampling to resolve the other two COM cutoffs.
            double const lower = fmax(0., f * cutoff - q12);
            double const upper = fmin(f - q12, f * (1 - cutoff));
            if (center + width < lower || center - width > upper) {
                return;
            }
            auto const angle = [&](double q) {
                return acos(clamp((center - q) / width, -1., 1.));
            };
            double const first = width > 0 ? angle(lower) : 0.;
            double const last = width > 0 ? angle(upper) : pi;
            if (last <= first) {
                return;
            }
            quadrature(m.table->gauss6, first, last, [&](double phi, double w) {
                double const x2 = clamp(1 - (center - width * cos(phi)) / f, cutoff, 1.);
                double const x1 = clamp(2 - x3 - x2, cutoff, 1.);
                average = fma(wp * w, axis.average({x1, x2, x3}), average);
            });
        });
        double const v = sqrt((s - 1) / s);
        double const weight =
            wt * st * ct * span * inverse * inverse * v * average / (4 * pi);
        if (
#ifndef NDEBUG
            !isfinite(weight) ||
#endif
            !(weight >= 0)) {
            ok = false;
            return;
        }
        if (weight == 0) {
            return;
        }
        // The same angle-averaged COM approximation as the forward kernel.
        // Symmetric boosting preserves mean energy even at low order.
        double const mean = .5 * energy;
        double const spread = fmin(mean - 1, .5 * P * v);
        quadrature(m.table->gauss6, 0., 1., [&](double u, double w) {
            double const offset = spread * u;
            double const contribution = .5 * weight * w;
            add(mean - offset, contribution);
            add(mean + offset, contribution);
        });
    });
    return ok;
}

// The tabulated quantity is x_min^2 X. Bounds and reaction thresholds
// are evaluated per event, outside the interpolation.
__host__ __device__ inline double coordinate(double logarithm) {
    double const value = 16 * logarithm;
    return value < 1 ? 8 * value : value + 8 - 1;
}

__device__ inline void order(double &a, double &b) {
    if (a > b) {
        double const t = a;
        a = b;
        b = t;
    }
}

__device__ inline double matrix(Model const &m, double s, Vector x) {
    ThreeData const &data = *m.three;
    order(x[0], x[1]);
    order(x[1], x[2]);
    order(x[0], x[1]);
    double const a = coordinate(log2(s));
    double const b = 16 * fmax(0., log2((2. / 3) / x[0]));
    double const c = clamp(24 * (1 - x[2]) / x[0], 0., 12.);
    std::size_t const i = std::size_t(a), j = std::size_t(b);
    int const k = c >= 12 ? 11 : int(c);
    if ((i + 2) * data.stride > data.entries || j + 1 >= data.width || c == 0) {
        return Axis(m, s).average(x);
    }
    auto const edge = [&](std::size_t l, std::size_t col) {
        double const *v = data.inverse + l * data.stride + col * 13 + k;
        return lerp(v[0], v[1], c - k);
    };
    auto const plane = [&](std::size_t l) {
        return lerp(edge(l, j), edge(l, j + 1), b - j);
    };
    return lerp(plane(i), plane(i + 1), a - i) / sqr(x[0]);
}

__device__ inline int nextKnot(Model const &m, double x) {
    int lo = 0, hi = m.freeBins;
    while (lo < hi) {
        int const mid = lo + (hi - lo) / 2;
        if (m.gammas[mid] <= x) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    return lo;
}

__device__ inline void distribute(Model const &m, double *row, double mean, double spread,
    double rate) {
    auto const sample = [&](double g, double weight) {
        leptons::split(m.gammas, m.freeBins, g, [&](int k, double f) { row[k] += weight * f; });
    };
    double low = fmax(1., mean - spread);
    double const high = mean + spread;
    if (!(high > low)) {
        sample(mean, rate);
        return;
    }
    double const width = high - low;
    int k = nextKnot(m, low);
    while (low < high) {
        double const end = k == m.freeBins ? high : fmin(high, m.gammas[k++]);
        sample(.5 * (low + end), rate * ((end - low) / width));
        low = end;
    }
}

// Resolve the spatial COM boost along the first photon, in the plane of
// the triangle and normal to it. Reflect the normal to a positive projection.
__device__ inline bool project(Model const &m, double *row, double s, Vector const &x,
    Vector const &e, Ray const &a, Ray const &b, Ray const &c, double rate, int channels) {
    double const mean = .5 * (e[0] + e[1] + e[2]), root = sqrt(s);
    double const h2 = fmax(0., mean * mean - s);
    double const along = e[0] / x[0] - mean;
    double const r2 = fmax(0., h2 - along * along);
    double const r = sqrt(r2);
    double const cosine = clamp(1 - 2 * (1 - x[2]) / (x[0] * x[1]), -1., 1.);
    double const sine = area(x) / (x[0] * x[1]);
    double across = sine > 0 ? clamp((e[1] / x[1] - mean - cosine * along) / sine, -r, r) : r;
    double normal = sqrt(fmax(0., r2 - across * across));
    // As in PairBoost, cancellation in a squared projection leaves
    // O(sqrt(epsilon)) noise. Complete the frame from the resolved axes.
    double const floor = 0x1p-23 * mean;
    if (fabs(across) < floor) across = 0.;
    if (normal < floor) normal = 0.;
    double h[3]{}, u[3]{}, v[3]{}, n[3]{};
    if (m.leptonTransport) {
        for (int d = 0; d < 3; ++d) {
            h[d] = .5 * (e[0] * a.lab[d] + e[1] * b.lab[d] + e[2] * c.lab[d]);
            auto const axis = [&](Ray const &ray, int i) {
                double const k = e[i] / x[i];
                return (k * ray.lab[d] - (k + root) * h[d] / (mean + root)) / root;
            };
            u[d] = axis(a, 0);
            v[d] = sine > 1e-10 ? (axis(b, 1) - cosine * u[d]) / sine :
                across != 0 ? (h[d] - along * u[d]) / across : 0.;
            n[d] = normal > 0 ?
                (h[d] - along * u[d] - across * v[d]) / normal : 0.;
        }
        leptons::completeFrame(u, v, n, sine <= 1e-10 && across == 0);
    }
    Axis const axis(m, s);
    double const norm = axis.integrate<true>(x, [&](Vector const &vel, double wt) {
        double const shift = vel[0] * along + vel[1] * across + vel[2] * normal;
        double const gamma = m.leptonTransport ? fmax(1., mean + shift) : mean + shift;
        double moments[24]{};
        if (m.leptonTransport) {
            double const p = leptons::momentum(gamma);
            double dir[3]{};
            if (p > 0) {
                for (int d = 0; d < 3; ++d) {
                    dir[d] = (h[d] * (1 + shift / (mean + root)) +
                        root * (vel[0] * u[d] + vel[1] * v[d] + vel[2] * n[d])) / p;
                }
            }
            leptons::deposit(moments, m.fields, dir, wt);
        }
        leptons::split(m.gammas, m.freeBins, gamma, [&](int k, double f) {
            row[k] += f * wt;
            if (m.leptonTransport) {
                for (int j = 0; j < m.fields - 1; ++j) {
                    row[m.freeBins + (m.fields - 1) * k + j] += f * moments[j];
                }
            }
        });
    });
    if (!(norm > 0 && isfinite(norm))) {
        return false;
    }
    for (int k = 0; k < channels; ++k) {
        row[k] *= rate / norm;
    }
    return true;
}

__device__ inline double chord(Ray const &a, Ray const &b) {
    return .5 * (sqr(a.lab[0] - b.lab[0]) + sqr(a.lab[1] - b.lab[1]) +
        sqr(a.lab[2] - b.lab[2]));
}

__device__ inline bool directional(Model const &m, Ray const &a, Ray const &b, Ray const &c,
    Vector const &e, double *row, int channels) {
    double const ab = e[0] * e[1], ac = e[0] * e[2], bc = e[1] * e[2];
    if (e[0] + e[1] + e[2] <= 2 || ab + ac + bc <= 1) {
        return true;
    }
    double const u = ab * chord(a, b), v = ac * chord(a, c), w = bc * chord(b, c);
    double const sum = u + v + w;
    if (!valid(sum)) {
        return false;
    }
    if (sum <= 2) {
        return true;
    }
    Vector const x{fmin(1., (u + v) / sum), fmin(1., (u + w) / sum), fmin(1., (v + w) / sum)};
    if (fmin(x[0], fmin(x[1], x[2])) < m.cutoff) {
        return true;
    }
    double const s = .5 * sum, speed = sqrt((s - 1) / s);
    double const rate = speed * matrix(m, s, x);
    if (!valid(rate)) {
        return false;
    }
    if (!m.gammas) {
        row[0] = rate;
    } else if (m.leptonTransport) {
        return project(m, row, s, x, e, a, b, c, rate, channels);
    } else {
        Vector const fluid{e[0] * a.doppler, e[1] * b.doppler, e[2] * c.doppler};
        double const mean = .5 * (fluid[0] + fluid[1] + fluid[2]);
        double const spread = speed * sqrt(fmax(0., mean * mean - s));
        if (m.anisotropicLeptons) {
            int const k = nextKnot(m, mean - spread);
            if (k < m.freeBins && m.gammas[k] < mean + spread) {
                return project(m, row, s, x, fluid, a, b, c, rate, channels);
            }
            leptons::split(m.gammas, m.freeBins, mean,
                [&](int l, double f) { row[l] += rate * f; });
        } else {
            distribute(m, row, mean, spread, rate);
        }
    }
    return true;
}

} // namespace grrad::gpu::collisions::three
