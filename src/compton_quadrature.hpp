// Directional Klein-Nishina cross sections in lab photon variables.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>

#include "gray_closure.hpp"
#include "klein_nishina.hpp"
#include "moment_exchange.hpp"

namespace radiation::angular {

using moment_detail::dot;
using moment_detail::Vector;

struct Ray {
    Vector lab, fluid;
    double weight, doppler;    // Lab solid angle / 4 pi, nu_fluid / nu_lab.
};

// Integrate on both the lab and the aberrated fluid sphere. With respect to
// lab solid angle their sampling densities are 1 and 1/D². Partition unity
// with the balance weights to resolve both beamed gain and broad extinction.
template <int rank = 3>
inline auto directions(Vector const& beta, bool slab, Vector pole = {}) {
    double const w = 1 / std::sqrt(1 - dot(beta, beta));
    std::array<Ray, rank == 4 ? 76 : 52> rays{};
    // Rotate an antipodal pair of the lab quadrature onto a collimated
    // incident beam. Householder reflection preserves the angular rule.
    double const length = std::sqrt(dot(pole, pole));
    if (length > 0) {
        pole[0] += std::copysign(length, pole[0]);
    }
    double const reflect = length > 0 ? 2 / dot(pole, pole) : 0;
    int n = 0;
    auto const add = [&](Vector v, double weight) {
        if (reflect != 0) {
            double const shift = reflect * dot(pole, v);
            for (int d = 0; d < 3; ++d) {
                v[d] -= shift * pole[d];
            }
        }
        for (double s : {-1., 1.}) {
            double const b = s * dot(beta, v);
            double const factor = w * (1 + b);
            Vector other;
            for (int d = 0; d < 3; ++d) {
                other[d] = (v[d] + s * w * beta[d] * (1 + w / (w + 1) * b)) / factor;
            }
            double const D = s < 0 ? factor : 1 / factor;
            rays[n++] = {s < 0 ? v : other, s < 0 ? other : v, weight / (1 + sqr(1 / D)), D};
        }
    };
    if (slab) {
        using Rule = dg_detail::Rule<8, Quadrature::gaussLobatto>;
        for (int i = 0; i < 8; ++i) {
            double const x = Rule::nodes[i];
            add({x, std::sqrt(std::max(0., 1 - x * x)), 0}, Rule::weights[i] / 2);
        }
    } else if constexpr (rank == 4) {
        // Degree-nine Lebedev rule for the fourth-order Gram matrix.
        // Six axes, eight cube corners and 24 signed permutations of (a,b,0).
        double const a = std::sqrt((1 - 1 / std::sqrt(3.)) / 2);
        double const b = std::sqrt(1 - a * a);
        for (double x : {-1., 1.}) {
            for (int d = 0; d < 3; ++d) {
                Vector v{};
                v[d] = x;
                add(v, 1. / 105);
                for (double y : {-1., 1.}) {
                    v[d] = x * a;
                    v[(d + 1) % 3] = y * b;
                    add(v, 1. / 35);
                    v[d] = x * b;
                    v[(d + 1) % 3] = y * a;
                    add(v, 1. / 35);
                }
            }
            double const u = 1 / std::sqrt(3.);
            for (double y : {-u, u}) {
                for (double z : {-u, u}) {
                    add({x * u, y, z}, 9. / 280);
                }
            }
        }
    } else {
        // Degree-seven Lebedev rule. Its 26 nodes integrate the full
        // Gram matrix for moments through rank three at zero boost.
        for (int x = -1; x <= 1; ++x) {
            for (int y = -1; y <= 1; ++y) {
                for (int z = -1; z <= 1; ++z) {
                    int const r = x * x + y * y + z * z;
                    if (r) {
                        double const a = 1 / std::sqrt(double(r));
                        add({a * x, a * y, a * z}, r == 1 ? 1. / 21 : r == 2 ? 4. / 105 : 9. / 280);
                    }
                }
            }
        }
    }
    return rays;
}

// With the photon directions fixed, integrate the isotropic electron gas
// about the outgoing ray. mu* is its cosine in the electron rest frame.
// dmu* = dmu/d_out² absorbs the entire aberration Jacobian of the outgoing
// solid angle, resolving the forward peak even for relativistic electrons.
struct Electron {
    double weight, dOut, parallel, transverse;
};

// A shell is isotropic at one fluid-frame Lorentz factor. The same angular
// rule applies to either a Maxwell-Jüttner radial node or a kinetic bin.
inline void electronShell(double gamma, double p, double mass, auto const& add) {
    kn::integrate<8>(-1., 1., [&](double mu, double wm) {
        double const out = 1 / std::fma(p, mu, gamma);
        add(Electron{mass * wm * 0.5 / gamma, out, p * std::fma(gamma, mu, p) * out,
            p * std::sqrt(1 - mu * mu) * out});
    });
}

inline auto electrons(double theta) {
    std::array<Electron, 12 * 8> result;
    std::size_t i = 0;
    double norm = 0;
    auto const add = [&](double t, double wt) {
        double const kinetic = theta * t * t, gamma = 1 + kinetic;
        double const p = std::sqrt(kinetic * (2 + kinetic));
        double const mass = wt * t * t * gamma * std::sqrt(2 + kinetic) * std::exp(-t * t);
        norm += mass;
        electronShell(gamma, p, mass, [&](Electron e) { result[i++] = e; });
    };
    kn::integrate<6>(0., 2.5, add);
    kn::integrate<6>(2.5, 7., add);
    for (auto& e : result) {
        e.weight /= norm;
    }
    return result;
}

// Linear deposition conserves both photon count and scattered energy between
// representatives. The two outermost representatives collect the open tails.
inline void deposit(double* row, auto const& bands, double energy, double weight, std::size_t& i) {
    // At fixed angles E_out = A E_in / (1 + B E_in) increases monotonically.
    // Walk both sorted grids once for the entire spectrum.
    while (i < bands.size() && bands[i].photon < energy) {
        ++i;
    }
    if (i == 0) {
        row[0] += weight;
    } else if (i == bands.size()) {
        row[i - 1] += weight;
    } else {
        double const lo = bands[i - 1].photon;
        double const up = weight * std::max(0., energy - lo) / (bands[i].photon - lo);
        row[i - 1] += weight - up;
        row[i] += up;
    }
}

inline void scatter(double* out, auto const& bands, Ray const& a, Ray const& b, auto const& gas,
    double rest, double opacity, bool slab, auto const& recoil) {
    auto const n = bands.size();
    std::fill_n(out, n * n, 0.);
    // Uniform azimuths, paired under reflection.
    static auto const cosine = [] {
        std::array<double, 6> c;
        for (int i = 0; i < 6; ++i) {
            c[i] = std::cos((i + .5) * std::numbers::pi / 6);
        }
        return c;
    }();
    int const azimuths = slab && a.fluid[1] * b.fluid[1] != 0 ? 6 : 1;
    int const angles = gas.size() == 1 ? 1 : 6;
    double const norm =
        0.75 * opacity * a.doppler * b.weight / (sqr(b.doppler) * angles * azimuths);
    for (int k = 0; k < azimuths; ++k) {
        double const cosineFluid = slab ?
            a.fluid[0] * b.fluid[0] + a.fluid[1] * b.fluid[1] * cosine[k] :
            dot(a.fluid, b.fluid);
        double const q = std::clamp(1 - cosineFluid, 0., 2.);
        double const sine = std::sqrt(q * (2 - q));
        for (auto const& e : gas) {
            double const base = std::fma(e.parallel, q, e.dOut);
            for (int l = 0; l < angles; ++l) {
                double const transverse = e.transverse * sine * cosine[l];
                double const in = base - transverse;
                double const z = std::clamp(1 - q / (in * e.dOut), -1., 1.);
                double const sin2 = (1 - z) * (1 + z);
                double const weight = norm * e.weight * in;
                // Invariant k.k' fixes the rest-frame scattering cosine z.
                // Apply recoil there and transform the photon back to the lab.
                std::size_t receiver = 0;
                for (std::size_t g = 0; g < n; ++g) {
                    double const energy = a.doppler * bands[g].photon;
                    double const x = energy / rest;
                    double const inverse = 1 / (e.dOut + q * x);
                    double const r = e.dOut * inverse;
                    double const cross = weight * r * (1 + r * (r - sin2));
                    deposit(
                        out + g * n, bands, energy * (in * inverse) / b.doppler, cross, receiver);
                    // x - x_out in the fluid frame before projecting the
                    // photon. Avoid subtracting nearly equal photon energies.
                    recoil(g, x * ((x - e.parallel) * q + transverse) * inverse, cross);
                }
            }
        }
    }
}

inline void scatter(double* out, auto const& bands, Ray const& a, Ray const& b, auto const& gas,
    double rest, double opacity, bool slab) {
    scatter(out, bands, a, b, gas, rest, opacity, slab, [](std::size_t, double, double) {});
}

// Amortize axial quadrature over nearby cells and implicit stages. Tabulate
// only spontaneous probabilities. Detailed balance uses the actual gas state.
inline void integratePairs(auto& cache, auto const& bands, std::span<Ray const> rays,
    Vector const& beta, double theta, double rest, double opacity, bool slab, auto const& apply) {
    auto const m = rays.size(), block = bands.size() * bands.size();
    auto& buffer = cache.pair;
    buffer.resize(2 * block);
    bool const interpolate = slab && bands.size() <= 16;
    std::array<double, 4> weights;
    if (interpolate) {
        double const v = 64 * std::atanh(beta[0]), t = 64 * std::log2(theta);
        for (int k = 0; k < 4; ++k) {
            double const x = std::floor(v) + (k % 2), y = std::floor(t) + (k / 2);
            // Parity maps each point to a slot retained on a one-cell shift.
            int const slot = (static_cast<int>(x) & 1) + 2 * (static_cast<int>(y) & 1);
            weights[slot] = (1 - std::abs(v - x)) * (1 - std::abs(t - y));
            if (weights[slot] == 0) {
                continue;
            }
            auto& table = cache.slabs[slot];
            if (table.rates.empty() || table.rapidity != x || table.temperature != y) {
                table.rates.resize(m * m * block);
                auto const gas = electrons(std::exp2(y / 64));
                auto const grid = directions({std::tanh(x / 64), 0., 0.}, true);
                for (std::size_t i = 0; i < m; ++i) {
                    for (std::size_t j = 0; j < m; ++j) {
                        scatter(table.rates.data() + (i * m + j) * block, bands, grid[i], grid[j],
                            gas, rest, opacity, true);
                    }
                }
                table.rapidity = x;
                table.temperature = y;
            }
        }
    }
    std::array<Electron, 12 * 8> gas;
    if (!interpolate) {
        gas = electrons(theta);
    }
    auto const fill = [&](double* target, std::size_t i, std::size_t j) {
        if (!interpolate) {
            scatter(target, bands, rays[i], rays[j], gas, rest, opacity, slab);
            return;
        }
        std::fill_n(target, block, 0.);
        for (int k = 0; k < 4; ++k) {
            if (weights[k] == 0) {
                continue;
            }
            auto const* src = cache.slabs[k].rates.data() + (i * m + j) * block;
            for (std::size_t p = 0; p < block; ++p) {
                target[p] += weights[k] * src[p];
            }
        }
    };
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = i; j < m; ++j) {
            fill(buffer.data(), i, j);
            if (i != j) {
                fill(buffer.data() + block, j, i);
            }
            apply(i, j, buffer.data(), buffer.data() + (i == j ? 0 : block));
        }
    }
}

}    // namespace radiation::angular
