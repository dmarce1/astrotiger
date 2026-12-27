// gamma + gamma <-> e+ + e-. Photon energies in m_e c², rates per path.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>

#include "compton_quadrature.hpp"
#include "kinetic_angles.hpp"
#include "multigroup.hpp"
#include "three_photon.hpp"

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
inline double collision(Ray const& a, Ray const& b, double product, bool slab,
    auto const& inject) {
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
        double const rate = cross(half * center - 1) / half;
        inject(half * center, rate);
        return rate;
    }
    // Poutanen & Svensson (1996), A.5. Integrate only above threshold.
    // phi = pi - phi_max (1-u²) removes the root at the moving endpoint.
    double const limit = std::acos(std::clamp((1 / half - center) / transverse, -1., 1.));
    double sum = 0;
    kn::integrate<8>(0, 1, [&](double u, double wt) {
        double const q = center + transverse * std::cos(limit * (1 - u * u));
        double const rate = 2 * limit * wt * u * cross(q * half - 1) / (std::numbers::pi * half);
        inject(q * half, rate);
        sum += rate;
    });
    return sum;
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

// Linear particle splitting. Unresolved tails retain their counts and
// transfer the energy mismatch to the common material via four-momentum.
inline void split(std::span<double const> nodes, double x, auto const& add) {
    auto const hi = std::lower_bound(nodes.begin(), nodes.end(), x);
    if (hi == nodes.begin()) {
        add(0, 1.);
    } else if (hi == nodes.end()) {
        add(nodes.size() - 1, 1.);
    } else {
        auto const k = hi - nodes.begin();
        double const f = (x - nodes[k - 1]) / (nodes[k] - nodes[k - 1]);
        add(k - 1, 1 - f);
        add(k, f);
    }
}

// Cache only the orientation-averaged COM spectrum. Interpolation in x
// preserves both photon number and the two units of energy per event.
inline void continuum(auto& cache, double cutoff, double s, auto const& add) {
    double const pos = 8 * std::log2(s);
    if (!(pos >= 0 && std::isfinite(pos))) {
        throw std::domain_error("Invalid three-photon center-of-mass energy");
    }
    auto const lo = static_cast<std::size_t>(pos);
    if (cache.size() < lo + 2) {
        cache.resize(lo + 2);
    }
    auto const n = cache[lo].weight.size();
    for (auto j : {lo, lo + 1}) {
        auto& row = cache[j];
        if (!row.ready) {
            threePhoton(std::exp2(j / 8.), cutoff, [&](double x, double wt) {
                if (!(wt >= 0 && std::isfinite(wt))) {
                    throw std::domain_error("Invalid three-photon differential rate");
                }
                double const y = (n - 1) * (x - cutoff) / (1 - cutoff);
                auto const k = std::min(n - 2, static_cast<std::size_t>(std::max(0., y)));
                double const f = std::clamp(y - k, 0., 1.);
                row.weight[k] += wt * (1 - f);
                row.weight[k + 1] += wt * f;
            });
            row.ready = true;
        }
    }
    for (std::size_t j = 0; j < n; ++j) {
        double const wt = std::lerp(cache[lo].weight[j], cache[lo + 1].weight[j], pos - lo);
        add(cutoff + (1 - cutoff) * j / (n - 1), wt);
    }
}

// Maxwell-Jüttner radial nodes for the net electron bath and, in thermal
// mode, both partners of three-photon annihilation.
inline auto bath(double theta) {
    std::array<std::array<double, 2>, 12> nodes;
    int i = 0;
    double norm = 0;
    auto const point = [&](double u, double wt) {
        double const t = theta * sqr(u);
        double const w = wt * sqr(u) * (1 + t) * std::sqrt(2 + t) * std::exp(-sqr(u));
        nodes[i++] = {1 + t, w};
        norm += w;
    };
    kn::integrate<6>(0, 2.5, point);
    kn::integrate<6>(2.5, 7., point);
    for (auto& v : nodes) {
        v[1] /= norm;
    }
    return nodes;
}

inline void annihilate(auto& cache, auto const& bands, std::span<Ray const> rays,
    double rest, double theta, double scale, PairModel const& model) {
    auto const n = bands.size(), stride = n * (rays.size() / 2);
    auto const& z = cache.abundance;
    auto& emission = cache.annihilation;
    bool const kinetic = !model.gammas.empty();
    if (kinetic) {
        emission.assign(stride * z.size(), 0.);
    } else {
        line(theta, rest, .5 * scale * (1 + z[0]), rays, bands, emission);
    }
    cache.output.assign(n * z.size(), 0.);
    auto& knots = cache.knots;
    auto& spectrum = cache.spectrum;
    bool const resolved = kinetic || model.cutoff > 0;
    decltype(bath(theta)) thermal;
    if (resolved) {
        thermal = bath(theta);
        // Union of the ray-specific interpolation knots. A single
        // projection onto this grid is exact for every lab deposition.
        knots.clear();
        for (std::size_t j = 1; j < rays.size(); j += 2) {
            for (auto const& band : bands) {
                knots.push_back(rays[j].doppler * band.photon / rest);
            }
        }
        std::sort(knots.begin(), knots.end());
        knots.erase(std::unique(knots.begin(), knots.end()), knots.end());
    }
    for (std::size_t k = 0; k < z.size(); ++k) {
        auto& bin = cache.leptons[k];
        bin = {};
        if (resolved) {
            spectrum.assign(knots.size(), 0.);
            auto const photon = [&](double x, double wt) {
                split(knots, x, [&](std::size_t i, double f) { spectrum[i] += wt * f; });
            };
            auto const collide = [&](double ga, double gb, double population) {
                double const pa = std::sqrt((ga - 1) * (ga + 1));
                double const pb = std::sqrt((gb - 1) * (gb + 1));
                double const mean = .5 * (ga + gb);
                auto const at = [&](double mu, double weight) {
                    double const s = std::max(1., .5 * (1 + ga * gb - pa * pb * mu));
                    double const norm = scale * population * weight;
                    if (kinetic) {
                        double const rate = norm * annihilationRate(ga, gb, s);
                        twoPhoton(ga, gb, s, [&](double x, double f) { photon(x, rate * f); });
                    }
                    if (model.cutoff > 0) {
                        // Isotropic COM marginal for the three-body spectrum.
                        // The uniform Doppler interval maps each x to the
                        // fluid frame. Count variable represents two leptons.
                        double const spread = std::sqrt(std::max(0., mean * mean - s));
                        continuum(cache.triple, model.cutoff, s, [&](double x, double wt) {
                            double const gain = .5 * norm * wt / (ga * gb);
                            bin.extra += gain / 3;
                            kn::integrate<4>(-1., 1., [&](double u, double f) {
                                photon(x * (mean + spread * u), .5 * f * gain);
                            });
                        });
                    }
                };
                if (pa * pb == 0) {
                    at(0., 1.);
                } else {
                    kn::integrate<6>(-1., 1., [&](double u, double f) { at(u, .5 * f); });
                }
            };
            if (kinetic) {
                double const g = model.gammas[k];
                for (auto const& [gb, weight] : thermal) {
                    collide(g, gb, weight);
                }
                for (std::size_t j = 0; j < z.size(); ++j) {
                    if (z[j] > 0) {
                        collide(g, model.gammas[j], z[j]);
                    }
                }
            } else {
                for (std::size_t i = 0; i < thermal.size(); ++i) {
                    for (std::size_t j = 0; j <= i; ++j) {
                        collide(thermal[i][0], thermal[j][0], (i == j ? 1 : 2) *
                            thermal[i][1] * thermal[j][1] * (1 + z[0]));
                    }
                }
            }
            for (std::size_t j = 1; j < rays.size(); j += 2) {
                double const d = rays[j].doppler;
                double const omega = rays[j].weight * (1 + 1 / sqr(d));
                std::size_t receiver = 0;
                auto* row = emission.data() + k * stride + (j / 2) * n;
                for (std::size_t i = 0; i < knots.size(); ++i) {
                    deposit(row, bands, knots[i] * rest / d, omega * spectrum[i], receiver);
                }
            }
        }
        for (std::size_t i = 0; i < stride; ++i) {
            double const value = emission[k * stride + i];
            cache.output[k * n + i % n] += value;
            bin.decay += value;
        }
        bin.decay -= bin.extra;
    }
}

// The extra unknown 2 b z_k has the same count units as E_g / eps_g.
// Freeze collision partners, never the population being consumed.
inline void assemble(auto& cache, auto const& bands, auto& work, std::span<Ray const> rays,
    bool slab, double rest, double theta, double w, double chi, double ratio, double b,
    PairModel const& model) {
    auto const m = rays.size(), n = bands.size();
    annihilate(cache, bands, rays, rest, theta, ratio * chi / w, model);
    auto& injection = cache.injection;
    injection.assign(cache.abundance.size() * n, 0.);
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
                auto const& a = rays[i - g * m];
                for (std::size_t j = g == h ? i : h * m; j < (h + 1) * m; ++j) {
                    auto const& d = rays[j - h * m];
                    auto& left = cache.nodes[i];
                    auto& right = cache.nodes[j];
                    double const common = left.fraction * right.fraction;
                    auto const into = [&](std::size_t k, double f) {
                        injection[k * n + g] += common * bRate * f;
                        if (i != j) {
                            injection[k * n + h] += common * aRate * f;
                        }
                    };
                    double const rate = collision(a, d, eg * eh, slab, [&](double s, double r) {
                        if (model.gammas.empty() || common == 0 || (aRate == 0 && bRate == 0)) {
                            return;
                        }
                        products(eg * a.doppler, eh * d.doppler, s, [&](double gamma, double p) {
                            split(model.gammas, gamma,
                                [&](std::size_t k, double f) { into(k, r * p * f); });
                        });
                    });
                    if (model.gammas.empty()) {
                        into(0, rate);
                    }
                    left.loss += rate * bRate * right.fraction;
                    if (i != j) {
                        right.loss += rate * aRate * left.fraction;
                    }
                }
            }
        }
    }
}

}    // namespace radiation::angular::pairs
