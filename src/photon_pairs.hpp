// gamma + gamma <-> e+ + e-. Photon energies in m_e c², rates per path.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <tuple>
#include <type_traits>

#include "compton_gas.hpp"
#include "compton_quadrature.hpp"
#include "inverse_three.hpp"
#include "kinetic_angles.hpp"
#include "lepton_sources.hpp"
#include "multigroup.hpp"
#include "positronium.hpp"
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

// One radiative capture photon accompanies the transition of two free
// constituents into a bound atom. All spin and orbital populations are
// counted in the same units (two lepton counts per atom) as the free bins.
inline void boundStates(auto& cache, PairModel const& model, std::size_t k, double theta,
    double scale, double properTime, auto const& photon, Vector const& beta, double w) {
    auto const free = model.freeBins();
    auto& bin = cache.leptons[k];
    if (k < free) {
        if (scale == 0) {
            return;
        }
        auto const& z = cache.abundance;
        bool const kinetic = !model.gammas.empty();
        auto const incident = kinetic ? leptons::fluidShell(cache, model, k, beta, w) :
            leptons::FluidShell{0., 1.};
        scale *= incident.density;
        auto* row = cache.transitions.data() + k * z.size();
        std::size_t const stride = model.relativisticPositronium ? 1 : 2;
        for (std::size_t i = 0; i < model.boundBins(); i += stride) {
            auto const state = ps::channel(i, model.relativisticPositronium);
            double const spin = state.relativistic ? (state.ortho ? .75 : .25) : 1.;
            double rate = 0;
            auto const capture = [&](double gb, double population) {
                ps::capture(theta, incident.gamma, gb, [&](double x, double value) {
                    double const gain = scale * spin * population * value;
                    rate += gain;
                    photon(x, .5 * gain);
                }, state);
            };
            capture(0., kinetic ? 1. : 1 + z[0]);
            if (kinetic) {
                for (std::size_t j = 0; j < free; ++j) {
                    if (z[j] > 0) {
                        auto const target = leptons::fluidShell(cache, model, j, beta, w);
                        capture(target.gamma, z[j] * target.density);
                    }
                }
            }
            if (state.relativistic) {
                row[free + i] = rate;
            } else {
                row[free + i] = .25 * rate;
                row[free + i + 1] = .75 * rate;
            }
            bin.extra += .5 * rate;
        }
        return;
    }
    // Spin-conserving vacuum E1 rates in inverse seconds.
    auto const index = k - free;
    auto const state = ps::channel(index, model.relativisticPositronium);
    double const mass = 2 - ps::energyDefect(state);
    auto const cascade = [&](ps::Level daughter, double probability) {
        double const rate = properTime * (state.relativistic ?
            ps::radial::cascade(state.level, daughter) : probability);
        auto const dest = free + 2 * static_cast<std::size_t>(daughter) + index % 2;
        cache.transitions[k * cache.abundance.size() + dest] = rate;
        bin.extra += .5 * rate;
        double const gap = ps::energyDefect({daughter, state.relativistic}) - ps::energyDefect(state);
        photon(gap * (1 - gap / (2 * mass)), .5 * rate);
    };
    switch (state.level) {
    case ps::Level::twoP:
        cascade(ps::Level::ground, ps::decay_rates::twoPToGround);
        return;
    case ps::Level::threeP:
        cascade(ps::Level::ground, ps::decay_rates::threePToGround);
        cascade(ps::Level::twoS, ps::decay_rates::threePToTwoS);
        return;
    case ps::Level::threeD:
        cascade(ps::Level::twoP, ps::decay_rates::threeDToTwoP);
        return;
    case ps::Level::threeS:
        cascade(ps::Level::twoP, ps::decay_rates::threeSToTwoP);
        break;    // Competes with direct 3S annihilation.
    default: break;
    }
    int const n = ps::principal(state.level);
    // Ground-state lifetimes are measured. Only the relative S-state
    // contact probability changes when the bound spectrum is resolved.
    double scaleS = properTime / (n * n * n);
    if (state.relativistic && n > 1) {
        scaleS *= ps::projection::contactFactor(state.level) /
            ps::projection::contactFactor(ps::Level::ground);
    }
    if (index % 2 == 0) {
        photon(.5 * mass, scaleS / ps::paraSeconds);
    } else {
        // The finite Ore-Powell spectrum at threshold needs no free-pair
        // infrared cut. Normalize its single-photon marginal once.
        static auto const marginal = [] {
            std::array<double, 128> result{};
            double total = 0;
            threePhoton(1., 1e-6, [&](double x, double weight) {
                double const y = x * (result.size() - 1);
                auto const i = std::min(result.size() - 2, static_cast<std::size_t>(y));
                result[i] += (1 - (y - i)) * weight;
                result[i + 1] += (y - i) * weight;
                total += weight;
            });
            for (double& weight : result) {
                weight /= total;
            }
            return result;
        }();
        double const decay = scaleS / ps::orthoSeconds;
        bin.extra += .5 * decay;
        for (std::size_t i = 0; i < marginal.size(); ++i) {
            photon(.5 * mass * i / (marginal.size() - 1), 1.5 * decay * marginal[i]);
        }
    }
}

template <bool separate = false>
inline void annihilate(auto& cache, auto const& bands, std::span<Ray const> rays,
    double rest, double theta, double scale, double properTime, PairModel const& model,
    Vector const& beta, double w) {
    auto const n = bands.size(), stride = n * (rays.size() / 2);
    auto const& z = cache.abundance;
    auto& emission = cache.annihilation;
    bool const kinetic = !model.gammas.empty();
    if (kinetic || scale == 0) {
        emission.assign(stride * z.size(), 0.);
    } else {
        line(theta, rest, .5 * scale * (1 + z[0]), rays, bands, emission);
        emission.resize(stride * z.size(), 0.);
    }
    cache.output.assign(n * z.size(), 0.);
    auto& knots = cache.knots;
    auto& spectrum = cache.spectrum;
    bool const resolved = kinetic || model.cutoff > 0 || model.positronium;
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
            if (model.positronium) {
                boundStates(cache, model, k, theta, scale, properTime, photon, beta, w);
            }
            if (kinetic && (separate || k < model.freeBins())) {
                auto const free = model.freeBins();
                auto const other = separate && k < free ? free : 0;
                auto const incident = leptons::fluidShell<separate>(cache, model, k, beta, w);
                // Fixed neutral bath. A thermal target must be replaced by
                // an excess electron from the same shell. Apply the bath
                // rate to the matched population only, using the positron
                // distribution for both halves of the photon emissivity.
                auto bathIncident = incident;
                if constexpr (separate) {
                    auto const partner = k < free ? k + free : k - free;
                    if (k < free) {
                        bathIncident = leptons::fluidShell<true>(cache, model, partner, beta, w);
                    }
                    bathIncident.density *= z[k] > 0 ? std::min(z[k], z[partner]) / z[k] : 0.;
                }
                for (auto const &[gb, weight] : thermal) {
                    collide(bathIncident.gamma, gb, weight * bathIncident.density);
                }
                for (std::size_t j = other; j < other + free; ++j) {
                    if (z[j] > 0) {
                        auto const target = leptons::fluidShell<separate>(cache, model, j, beta, w);
                        collide(incident.gamma, target.gamma, z[j] * incident.density * target.density);
                    }
                }
            } else if (!kinetic && k == 0 && model.cutoff > 0) {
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
        bin.decay = std::max(0., bin.decay - bin.extra);
    }
}

// One photon is consumed, while two bound constituents move to the free
// bins. At convergence the two donor opacities use the same event count.
// Lab ray number times D is the number density seen by a comoving atom.
inline void photoionize(auto& cache, auto const& bands, auto& work, std::span<Ray const> rays,
    PairModel const& model, double rest, double chi, double b, Vector const& beta,
    double w, bool slab) {
    auto const free = model.freeBins(), size = model.counts();
    for (std::size_t g = 0; g < bands.size(); ++g) {
        double const x = bands[g].photon / rest;
        double const count = work[g].state[0] / (x * b);
        for (std::size_t j = 0; j < rays.size(); ++j) {
            auto& node = cache.nodes[g * rays.size() + j];
            double const d = rays[j].doppler;
            if (node.fraction == 0) {
                continue;
            }
            std::size_t const stride = model.relativisticPositronium ? 1 : 2;
            for (std::size_t k = free; k < size; k += stride) {
                auto const level = ps::channel(k - free, model.relativisticPositronium);
                double const rate = chi * d * ps::photoCrossSection(level, d * x);
                if (rate == 0) {
                    continue;
                }
                double const opacity = rate *
                    (cache.abundance[k] + (stride == 2 ? cache.abundance[k + 1] : 0.));
                node.loss += opacity;
                work[g].weight += node.fraction * opacity;
                double const events = rate * node.fraction * count;
                auto const add = [&](std::size_t l, double f) {
                    cache.transitions[k * size + l] += f * events;
                    if (stride == 2) {
                        cache.transitions[(k + 1) * size + l] += f * events;
                    }
                };
                if (model.gammas.empty()) {
                    add(0, 1.);
                } else if (model.leptonTransport) {
                    double const mass = 2 - ps::energyDefect(level);
                    double const q2 = .5 * mass * (d * x - ps::ionizationEdge(level));
                    double const q = std::sqrt(q2), root = std::sqrt(1 + q2);
                    Vector h;
                    for (int t = 0; t < 3; ++t) {
                        h[t] = .5 * (mass * w * beta[t] + x * rays[j].lab[t]);
                    }
                    leptons::PairBoost const frame(h, .5 * (w * mass + x), root, rays[j].lab,
                        x, .5 * mass * d * x / root, slab);
                    ps::dissociationAngles(level, q, root, [&](double mu, double sine, double wt) {
                        frame.azimuth(q / root, mu, sine, wt,
                            [&](double gamma, double p, Vector const& dir) {
                                split(model.gammas, gamma, [&](std::size_t l, double f) {
                                    add(l, p * f);
                                    for (std::size_t t = k; t < k + stride; ++t) {
                                        auto& gain = cache.photoFlux[(t - free) * free + l];
                                        leptons::deposit(gain, dir, p * f * events, slab);
                                    }
                                });
                            });
                    });
                } else {
                    ps::dissociate(level, d * x, [&](double gamma, double weight) {
                        split(model.gammas, gamma, [&](std::size_t l, double f) {
                            add(l, weight * f);
                        });
                    });
                }
            }
        }
    }
}

// The slab directions are rings. Integrate over both relative azimuths
// with a periodic rule, fixing the first azimuth and folding reflection.
// In 3D use the actual rays, including coincident and antiparallel beams.
inline void directionsThree(Ray const& a, Ray const& b, Ray const& c, bool slab,
    double ab, double ac, double bc, double cutoff, DirectionalMatrix& matrix, auto const& add) {
    auto const chord = [](Ray const& left, Ray const& right) {
        return .5 * (sqr(left.lab[0] - right.lab[0]) + sqr(left.lab[1] - right.lab[1]) +
            sqr(left.lab[2] - right.lab[2]));
    };
    double const u = ab * chord(a, b), v = ac * chord(a, c), w = bc * chord(b, c);
    if (!slab) {
        directionalThree(u, v, w, cutoff, matrix, add);
        return;
    }
    double const l = ab * a.lab[1] * b.lab[1];
    double const m = ac * a.lab[1] * c.lab[1];
    double const n = bc * b.lab[1] * c.lab[1];
    if ((u + v + w) + 2 * (l + m + n) <= 2) {
        return;
    }
    constexpr int count = 12;
    static auto const offset = [] {
        std::array<double, count> table{};
        for (int i = 1; i <= count / 2; ++i) {
            table[i] = table[count - i] = 1 - std::cos(2 * std::numbers::pi * i / count);
        }
        return table;
    }();
    int const outer = l == 0 && n == 0 ? 1 : count;
    int const inner = m == 0 && n == 0 ? 1 : count;
    for (int i = 0; i <= outer / 2; ++i) {
        double const factor = (i == 0 || 2 * i == outer ? 1. : 2.) / (outer * inner);
        for (int j = 0; j < inner; ++j) {
            directionalThree(u + l * offset[i], v + m * offset[j],
                w + n * offset[(count + i - j) % count], cutoff, matrix,
                [&](double s, double speed, double rate, auto const& x) {
                    add(s, speed, factor * rate, x);
                });
        }
    }
}

// Integrate the isotropic outgoing COM marginal exactly over the linear
// lepton basis. The energy distribution in the fluid frame is uniform.
inline void uniformLeptons(std::span<double const> gammas, double mean, double spread,
    double rate, auto const& add) {
    double low = std::max(1., mean - spread);
    double const high = mean + spread;
    if (!(high > low)) {
        split(gammas, mean, [&](std::size_t l, double f) { add(l, rate * f); });
        return;
    }
    double const width = high - low;
    auto it = std::upper_bound(gammas.begin(), gammas.end(), low);
    while (low < high) {
        double const end = it == gammas.end() ? high : std::min(high, *it++);
        double const weight = rate * ((end - low) / width);
        split(gammas, .5 * (low + end), [&](std::size_t l, double f) { add(l, weight * f); });
        low = end;
    }
}

// For a fixed photon triangle in its COM, H is the spatial boost to
// the fluid times sqrt(s). The Doppler shifts determine H projected on
// each photon axis: H.n_i = E_i/x_i - mean. Only the absolute value of
// the normal component is needed. Unfold reflection and charge conjugation
// so the two leptons have exactly opposite COM momenta at every sample.
inline auto projection(double s, Vector const& x, Vector const& energies, double mean) {
    double const h2 = std::max(0., mean * mean - s);
    double const along = energies[0] / x[0] - mean;
    double const r2 = std::max(0., h2 - along * along);
    double const r = std::sqrt(r2);
    double const cosine = std::clamp(1 - 2 * (1 - x[2]) / (x[0] * x[1]), -1., 1.);
    double const sine = three_detail::AxisRule::area(x) / (x[0] * x[1]);
    double across = sine > 0 ?
        std::clamp((energies[1] / x[1] - mean - cosine * along) / sine, -r, r) : r;
    double normal = std::sqrt(std::max(0., r2 - across * across));
    // As in PairBoost, cancellation in a squared projection leaves
    // O(sqrt(epsilon)) noise. Complete the frame from the resolved axes.
    double const floor = 0x1p-23 * mean;
    if (std::abs(across) < floor) across = 0.;
    if (normal < floor) normal = 0.;
    return std::array{along, across, normal, cosine, sine};
}

// Resolve the same COM axes as AxisRule, then boost momenta as well as
// energies. The third axis is reflected to have nonnegative H projection.
// Its sign has no effect on the unpolarized, reflection-symmetric rule.
template <std::size_t fields>
inline void transportThree(std::span<double const> gammas, std::span<double> row, double s,
    Vector const& x, Vector const& e, Ray const& a, Ray const& b, Ray const& c, bool slab, double rate) {
    double const r = std::sqrt(s), mean = .5 * (e[0] + e[1] + e[2]);
    auto const [along, across, normal, cosine, sine] = projection(s, x, e, mean);
    int const dims = slab ? 1 : 3;
    Vector h{}, u{}, v{}, n{};
    for (int d = 0; d < dims; ++d) {
        h[d] = .5 * (e[0] * a.lab[d] + e[1] * b.lab[d] + e[2] * c.lab[d]);
        auto const axis = [&](Ray const& ray, int i) {
            double const k = e[i] / x[i];
            return (k * ray.lab[d] - (k + r) * h[d] / (mean + r)) / r;
        };
        u[d] = axis(a, 0);
        v[d] = sine > 1e-10 ? (axis(b, 1) - cosine * u[d]) / sine :
            across != 0 ? (h[d] - along * u[d]) / across : 0.;
        n[d] = normal > 0 ?
            (h[d] - along * u[d] - across * v[d]) / normal : 0.;
    }
    leptons::completeFrame(u, v, n, slab, sine <= 1e-10 && across == 0);
    auto scratch = row.subspan(row.size() / 2);
    std::fill(scratch.begin(), scratch.end(), 0.);
    three_detail::AxisRule const rule(s);
    double const norm = rule.directions(s, x, [&](Vector const& vel, double wt) {
        double const shift = vel[0] * along + vel[1] * across + vel[2] * normal;
        double const gamma = std::max(1., mean + shift), p = leptons::momentum(gamma);
        Vector dir{};
        if (p > 0) {
            for (int d = 0; d < dims; ++d) {
                dir[d] = (h[d] * (1 + shift / (mean + r)) +
                    r * (vel[0] * u[d] + vel[1] * v[d] + vel[2] * n[d])) / p;
            }
        }
        std::array<double, fields> moments{};
        leptons::deposit(moments, dir, wt, slab);
        split(gammas, gamma, [&](std::size_t l, double f) {
            scratch[l] += f * wt;
            for (std::size_t j = 0; j < fields; ++j) {
                scratch[gammas.size() + fields * l + j] += f * moments[j];
            }
        });
    });
    if (!(norm > 0 && std::isfinite(norm))) {
        throw std::domain_error("Invalid three-photon lepton moments");
    }
    for (std::size_t l = 0; l < scratch.size(); ++l) {
        row[l] += (rate / norm) * scratch[l];
    }
}

inline double leptonDistribution(double s, std::array<double, 3> const& x,
    std::array<double, 3> const& energies, double mean, auto const& add) {
    auto const [along, across, normal, cosine, sine] = projection(s, x, energies, mean);
    three_detail::AxisRule const rule(s);
    return rule.directions(s, x, [&](auto const& velocity, double weight) {
        double const shift = velocity[0] * along + velocity[1] * across + velocity[2] * normal;
        add(mean + shift, weight);
    });
}

// The angular law changes the spectral projection only across a knot of
// the piecewise linear basis. Within one interval its mean is sufficient.
inline void directionalLeptons(std::span<double const> gammas, std::span<double> scratch,
    double mean, double spread, double s, std::array<double, 3> const& x,
    std::array<double, 3> const& energies, double rate, auto const& add) {
    auto const knot = std::upper_bound(gammas.begin(), gammas.end(), mean - spread);
    if (knot == gammas.end() || *knot >= mean + spread) {
        split(gammas, mean, [&](std::size_t l, double f) { add(l, rate * f); });
        return;
    }
    std::fill(scratch.begin(), scratch.end(), 0.);
    double const norm = leptonDistribution(s, x, energies, mean, [&](double gamma, double w) {
        split(gammas, gamma, [&](std::size_t l, double f) { scratch[l] += f * w; });
    });
    if (!(norm > 0 && std::isfinite(norm))) {
        throw std::domain_error("Invalid differential three-photon absorption rate");
    }
    for (std::size_t l = 0; l < scratch.size(); ++l) {
        add(l, (rate / norm) * scratch[l]);
    }
}

inline void absorbDirectional(auto& cache, auto const& bands, auto& work,
    std::span<Ray const> rays, PairModel const& model, bool slab, double rest, double scale) {
    auto const n = bands.size(), m = rays.size(), size = n * m, free = model.freeBins();
    DirectionalMatrix matrix(cache.inverseRates, model.cutoff, bands.back().photon / rest);
    auto& counts = cache.fluidCounts;
    auto& loss = cache.fluidLoss;
    counts.resize(size);
    constexpr auto fields = std::tuple_size_v<typename std::remove_cvref_t<decltype(cache)>::AngularGain>;
    auto const channels = model.leptonTransport ? (fields + 1) * free : free;
    loss.assign(size * channels, 0.);
    auto& row = cache.spectrum;
    row.resize(model.anisotropicLeptons ? 2 * channels : channels);
    for (std::size_t i = 0; i < size; ++i) {
        auto const g = i / m;
        counts[i] = cache.nodes[i].fraction * (work[g].state[0] / (bands[g].photon / rest));
    }
    for (std::size_t i = 0; i < size; ++i) {
        if (counts[i] == 0) {
            continue;
        }
        double const a = bands[i / m].photon / rest;
        auto const& ra = rays[i % m];
        for (std::size_t j = i; j < size; ++j) {
            if (counts[j] == 0) {
                continue;
            }
            double const b = bands[j / m].photon / rest;
            auto const& rb = rays[j % m];
            for (std::size_t k = j; k < size; ++k) {
                if (counts[k] == 0) {
                    continue;
                }
                double const c = bands[k / m].photon / rest;
                if (a + b + c <= 2 || a * b + a * c + b * c <= 1) {
                    continue;
                }
                auto const& rc = rays[k % m];
                double const mean = .5 * (a * ra.doppler + b * rb.doppler + c * rc.doppler);
                std::fill_n(row.begin(), channels, 0.);
                directionsThree(ra, rb, rc, slab, a * b, a * c, b * c, model.cutoff, matrix,
                    [&](double s, double speed, double rate, auto const& x) {
                        if (model.gammas.empty()) {
                            row[0] += rate;
                        } else if (model.leptonTransport) {
                            transportThree<fields>(model.gammas, row, s, x, {a, b, c}, ra, rb, rc, slab, rate);
                        } else {
                            double const spread = speed * std::sqrt(std::max(0., mean * mean - s));
                            auto const add = [&](std::size_t l, double wt) { row[l] += wt; };
                            if (model.anisotropicLeptons) {
                                directionalLeptons(model.gammas, std::span(row).subspan(free),
                                    mean, spread, s, x, {a * ra.doppler, b * rb.doppler, c * rc.doppler},
                                    rate, add);
                            } else {
                                uniformLeptons(model.gammas, mean, spread, rate, add);
                            }
                        }
                    });
                double const weight = scale * (i == k ? 1 : i == j || j == k ? 3 : 6) / (a * b * c);
                for (std::size_t l = 0; l < channels; ++l) {
                    double const r = weight * row[l];
                    loss[i * channels + l] += r * counts[j] * counts[k];
                    loss[j * channels + l] += r * counts[i] * counts[k];
                    loss[k * channels + l] += r * counts[i] * counts[j];
                }
            }
        }
    }
    // Only the two lepton counts enter the gain matrix. The remaining
    // third is an actual photon-count sink in the donor diagonal.
    for (std::size_t i = 0; i < size; ++i) {
        auto& donor = cache.nodes[i];
        double rate = 0;
        for (std::size_t l = 0; l < free; ++l) {
            double const r = loss[i * channels + l];
            cache.injection[l * n + i / m] += (2. / 3) * donor.fraction * r;
            if (model.leptonTransport) {
                for (std::size_t d = 0; d < fields; ++d) {
                    cache.photonFlux[l * n + i / m][d] += (2. / 3) * donor.fraction *
                        loss[i * channels + free + fields * l + d];
                }
            }
            rate += r;
        }
        donor.loss += rate;
        work[i / m].weight += donor.fraction * rate / 3;
    }
}

// Inverse 3γ. Approximate the three incident directions as independent
// isotropic samples in the fluid frame. Project the lab photon *numbers*
// with D = x_fluid/x_lab. Apply the transpose map to each donor's opacity
// so the lepton source accounts for exactly two of every three losses.
inline void absorbThree(auto& cache, auto const& bands, auto& work, std::span<Ray const> rays,
    PairModel const& model, double rest, double factor, double density) {
    auto const n = bands.size(), m = rays.size(), free = model.freeBins();
    auto& knots = cache.knots;
    knots.resize(n);
    auto& counts = cache.fluidCounts;
    counts.assign(n, 0.);
    auto& loss = cache.fluidLoss;
    loss.assign(n * free, 0.);
    for (std::size_t g = 0; g < n; ++g) {
        knots[g] = bands[g].photon / rest;
    }
    for (std::size_t g = 0; g < n; ++g) {
        double const number = work[g].state[0] / knots[g];
        for (std::size_t j = 0; j < m; ++j) {
            double const d = rays[j].doppler;
            double const weight = d * cache.nodes[g * m + j].fraction * number;
            split(knots, d * knots[g], [&](std::size_t h, double f) { counts[h] += f * weight; });
        }
    }

    // With X as in three_photon.hpp the inverse spin average is half the
    // forward one. dPhi2=v/(8 pi), incoming flux 1/(8abc), initial 1/3!.
    // The third density contributes n_gamma * (hbar/(m_e c))^3.
    double const scale = factor * density * (std::numbers::pi * fineStructure / 32);
    auto& table = cache.inverseRates;
    // Store only unordered triples. Stream one row when the table would
    // exceed four MiB, independently of the number of cells.
    constexpr std::size_t limit = 524288;
    bool const keep = n <= 146 && n * (n + 1) * (n + 2) / 6 <= limit / free;
    auto const size = keep ? n * (n + 1) * (n + 2) / 6 * free : free;
    if (table.empty()) {
        table.assign(size, -1.);
    }
    std::size_t index = 0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i; j < n; ++j) {
            for (std::size_t k = j; k < n; ++k) {
                auto* row = table.data() + index;
                if (keep) {
                    index += free;
                }
                if ((counts[i] == 0) + (counts[j] == 0) + (counts[k] == 0) >= 2) {
                    continue;
                }
                if (!keep || row[0] < 0) {
                    std::fill_n(row, free, 0.);
                    inverseThree(knots[i], knots[j], knots[k], model.cutoff,
                        [&](double gamma, double value) {
                            if (model.gammas.empty()) {
                                row[0] += value;
                            } else {
                                split(model.gammas, gamma, [&](std::size_t l, double f) {
                                    row[l] += f * value;
                                });
                            }
                        });
                }
                // Add all three incident legs, including repeated indices.
                double const weight = scale * (i == k ? 1 : i == j || j == k ? 3 : 6);
                for (std::size_t l = 0; l < free; ++l) {
                    double const rate = row[l] * weight;
                    loss[i * free + l] += rate * counts[j] * counts[k];
                    loss[j * free + l] += rate * counts[i] * counts[k];
                    loss[k * free + l] += rate * counts[i] * counts[j];
                }
            }
        }
    }
    for (std::size_t g = 0; g < n; ++g) {
        for (std::size_t j = 0; j < m; ++j) {
            auto& donor = cache.nodes[g * m + j];
            double const d = rays[j].doppler;
            split(knots, d * knots[g], [&](std::size_t h, double f) {
                double sum = 0;
                for (std::size_t l = 0; l < free; ++l) {
                    double const rate = d * f * loss[h * free + l];
                    cache.injection[l * n + g] += (2. / 3) * donor.fraction * rate;
                    sum += rate;
                }
                donor.loss += sum;
                work[g].weight += donor.fraction * sum / 3;
            });
        }
    }
}

// The extra unknown 2 b z_k has the same count units as E_g / eps_g.
// Freeze collision partners, never the population being consumed.
template <bool separate = false>
inline void assemble(auto& cache, auto const& bands, auto& work, std::span<Ray const> rays,
    bool slab, double rest, double theta, double w, double chi, double ratio, double b,
    PairModel const& model, double density, double properTime, Vector const& beta) {
    auto const m = rays.size(), n = bands.size();
    if (model.positronium || model.cooling) {
        cache.transitions.assign(model.counts() * model.counts(), 0.);
    }
    annihilate<separate>(cache, bands, rays, rest, theta, ratio * chi / w, properTime, model, beta, w);
    auto& injection = cache.injection;
    injection.assign((separate ? model.freeBins() : cache.abundance.size()) * n, 0.);
    if (model.leptonTransport) {
        cache.photonFlux.assign(model.freeBins() * n, {});
        if (model.photoionization) {
            cache.photoFlux.assign(model.freeBins() * model.boundBins(), {});
        }
    }
    if (chi == 0) {
        return;
    }
    double const factor = chi * w / (ratio * b);
    if (model.photoionization) {
        photoionize(cache, bands, work, rays, model, rest, chi, b, beta, w, slab);
    }
    if (model.anisotropicThreePhoton) {
        absorbDirectional(cache, bands, work, rays, model, slab, rest,
            factor * density * (std::numbers::pi * fineStructure / 32));
    } else if (model.inverseThreePhoton) {
        absorbThree(cache, bands, work, rays, model, rest, factor, density);
    }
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
                        if (model.leptonTransport) {
                            Vector momentum;
                            for (int t = 0; t < 3; ++t) {
                                momentum[t] = .5 * (eg * a.lab[t] + eh * d.lab[t]);
                            }
                            double const root = std::sqrt(s), v = std::sqrt((s - 1) / s);
                            leptons::PairBoost const frame(momentum, .5 * (eg + eh), root,
                                a.lab, eg, root, slab);
                            auto const sample = [&](double gamma, double p, Vector const& dir) {
                                split(model.gammas, gamma, [&](std::size_t k, double f) {
                                    double const wt = r * p * f;
                                    into(k, wt);
                                    leptons::deposit(cache.photonFlux[k * n + g], dir,
                                        common * bRate * wt, slab);
                                    if (i != j) {
                                        leptons::deposit(cache.photonFlux[k * n + h], dir,
                                            common * aRate * wt, slab);
                                    }
                                });
                            };
                            binaryAngles(s, v, [&](double mu, double sine, double wt) {
                                frame.azimuth(v, mu, sine, wt, sample);
                            });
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
    if constexpr (separate) {
        // A donor photon supplies half a particle of each sign. The
        // angular marginal is common and uses the original 2b unit.
        for (double &rate : injection) {
            rate *= .5;
        }
    }
}

}    // namespace radiation::angular::pairs
