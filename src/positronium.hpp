// Radiative capture of free e+ e- into spin-resolved positronium through n=3.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>

#include "compton_gas.hpp"
#include "klein_nishina.hpp"
#include "ps_continuum.hpp"
#include "ps_matching.hpp"

namespace radiation::angular::pairs::ps {

inline constexpr double alpha = fineStructure;
inline constexpr double binding = alpha * alpha / 4;    // Reduced mass m_e/2, energies in m_e c².
// Vacuum lifetimes, Cooke et al. (2015), arXiv:1503.05755, p. 2.
inline constexpr double paraSeconds = 125.e-12;
inline constexpr double orthoSeconds = 142.05e-9;

// Hydrogenic dipole factors for positronium. Energies are in m_e c².
// Biondini et al., arXiv:2304.00113, (4.22), (A.19), (A.24)-(A.25).
// Average each orbital photoionization cross section over magnetic substates.
// For capture the inverse reaction sums over them (Milne relation).
enum class Level { ground, twoS, twoP, threeS, threeP, threeD };

struct Channel {
    Level level;
    bool relativistic, ortho;

    constexpr Channel(Level l, bool rel = false, bool triplet = false)
      : level(l), relativistic(rel), ortho(triplet) {}
};

inline constexpr Channel channel(std::size_t index, bool relativistic) {
    return {static_cast<Level>(index / 2), relativistic, index % 2 != 0};
}

inline constexpr int principal(Level level) {
    return level == Level::ground ? 1 : level < Level::threeS ? 2 : 3;
}

inline constexpr int multiplicity(Level level) {
    return level == Level::threeD ? 5 : level == Level::twoP || level == Level::threeP ? 3 : 1;
}

inline constexpr double cascadeSeconds = 3.19e-9;

inline constexpr double energyDefect(Level level) {
    int const n = principal(level);
    return binding / (n * n);
}

inline constexpr double ionizationEdge(Level level) {
    double const b = energyDefect(level);
    return b * (1 - b / 4) / (1 - b / 2);
}

namespace detail {
inline projection::Interpolation boundProjection(double q, Channel state) {
    return {q, principal(state.level), multiplicity(state.level) / 2, state.ortho,
        energyDefect(state.level)};
}

inline double dipole(Level level, double x) {
    double const n = principal(level);
    double const w = n * x;
    double const d = 1 / (1 + w * w);
    double const coulomb = x > 0 ?
        std::exp(-4 * std::atan(w) / x) / -std::expm1(-2 * std::numbers::pi / x) :
        std::exp(-4 * n);
    // Coulomb continuum against the bound radial Laguerre polynomial,
    // Biondini et al., Appendix A.1. d = 1/(1+n² x²).
    double factor = 1;
    switch (level) {
    case Level::ground: break;
    case Level::twoS: factor = 32 * (1 + 3 * d); break;
    case Level::twoP: factor = 32 * d * (1 + (8. / 3) * d); break;
    case Level::threeS: factor = 27 * (1 + 8 * d) * (3 + 4 * d) * (3 + 4 * d); break;
    case Level::threeP: factor = 216 * d * (3 + d * (26 + 28 * d)); break;
    case Level::threeD: factor = (432. / 5) * d * d * (1 + 8 * d) * (5 + 6 * d); break;
    }
    return d * d * coulomb * factor;
}

// q is the COM lepton momentum in m_e c. The Coulomb dipole approximation
// is nonrelativistic in q, even for an arbitrarily fast common boost.
inline constexpr double qMax = .1;

// Return q times the COM capture rate in c sigma_T. The product is regular
// at q=0. von Harling & Petraki (2014), Eqs. 2.4–2.5, with reduced mass
// m_e/2, v_rel=2q/sqrt(1+q²) and pi r_e²/sigma_T=3/8.
inline double weightedRate(double q, double root, Channel state = Level::ground) {
    double const n = principal(state.level);
    double const ratio = multiplicity(state.level) / (n * n * n * n);
    // Match each orbital's hard rate to its own Coulomb overlap at
    // fixed q. The caller supplies the initial spin weight 1/4 or 3/4.
    double const x = 2 * q / (alpha * (state.relativistic ? 1. : root));
    double const factor = state.relativistic ?
        continuumRatio(q, root, state.ortho, multiplicity(state.level) / 2) *
            boundProjection(q, state).total() : root;
    return 64 * std::numbers::pi * alpha * factor * ratio * dipole(state.level, x);
}

// Resolve both the narrow Coulomb peak at q ~ alpha/2 and the high-q tail.
// Split once more at the minimum bath energy if it lies inside the interval.
inline void integrate(Channel level, double low, double high, double peak, auto const& sample) {
    low = std::max(0., low);
    if (!level.relativistic) {
        high = std::min(qMax, high);
    }
    if (low >= high) {
        return;
    }
    if (!std::isfinite(high)) {
        throw std::domain_error("Nonfinite capture momentum");
    }
    constexpr double scale = alpha / 2;
    double a = std::asinh(low / scale);
    auto const panel = [&](double b) {
        if (b > a) {
            kn::integrate<12>(a, b, [&](double y, double w) {
                double const q = scale * std::sinh(y);
                double const root = std::sqrt(1 + q * q);
                sample(q, root, w * std::sqrt(q * q + scale * scale) * weightedRate(q, root, level));
            });
            a = b;
        }
    };
    auto const interval = [&](double end) {
        double const b = std::asinh(end / scale);
        panel(std::min(b, 1.5));
        panel(std::min(b, 3.));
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

// Dipole anisotropy for unpolarized light, azimuth averaged about the
// common boost. For 2P the outgoing s and d waves interfere. The Coulomb
// Cooper-Zare parameter is 16/(11+3w²), w=2v_rel/alpha.
inline double polarWeight(Channel state, double q, double root, double axial) {
    Level const level = state.level;
    double const w = 2 * principal(level) * q / (alpha * (state.relativistic ? 1. : root));
    double const d = 1 / (1 + w * w);
    // Cooper-Zare E1 asymmetry from the two Coulomb partial waves.
    double const beta = level == Level::twoP ? 16 / (11 + 3 * w * w) :
        level == Level::threeP ? 2 * d * (17 + 28 * d) / (3 + d * (26 + 28 * d)) :
        level == Level::threeD ? (1 + 12 * d) / (5 + 6 * d) : 2.;
    return .5 * (1 - .25 * beta * (3 * axial - 1));
}

// Match the angular law independently of the total rate. The overlap
// densities per dmu are 1/2 (P) and 3(7-mu²)/40 (D). The angular rule
// normalizes the result on the forward hemisphere for both reactions.
inline void continuumAngles(double q, double root, Channel state, auto const& add) {
    int const l = multiplicity(state.level) / 2;
    auto const projection = boundProjection(q, state);
    if (l == 0) {
        AngularDensity const density(q, root, state.ortho);
        normalizedAngles(q, root, [&](double t, int j) {
            return (density.z + density.x * t) * density(t) * projection.angular(j);
        }, add);
    } else {
        OrbitalDensity const density(q, root, state.ortho, l);
        normalizedAngles(q, root, [&](double t, int j) {
            double const overlap = l == 1 ? .5 : .075 * (6 + t);
            return density(t) * polarWeight(state, q, root, 1 - t) * projection.angular(j) / overlap;
        }, add);
    }
}

// Exact two-body recoil in the COM. cos2 is the squared cosine between
// the lepton axis and the boost. Average the sin² dipole law over azimuth
// (Petraki et al., arXiv:1611.01394, Eq. 3.6). Negative cos2 denotes an isotropic axis.
inline void photon(Channel level, double q, double root, double boost, double momentum, double cos2,
    double rate, auto const& add) {
    double const b = energyDefect(level.level);
    double const energy = (q * q + b * (1 - b / 4)) / root;
    if (momentum == 0) {
        add(energy, rate);
        return;
    }
    if (level.relativistic && cos2 >= 0) {
        // For a thermal pair the boost direction is independent of the
        // relative axis. Otherwise rotate about that axis before boosting.
        double const along = std::sqrt(cos2), across = std::sqrt(1 - cos2);
        continuumAngles(q, root, level, [&](double mu, double sine, double w) {
            constexpr std::array cosine{.9238795325112867, .3826834323650898,
                -.3826834323650898, -.9238795325112867};
            if (across == 0) {
                add(energy * (boost + momentum * mu), .5 * rate * w);
                double const t = momentum * sine;
                double const backward = (1 + t * t) / (boost + momentum * mu);
                add(energy * backward, .5 * rate * w);
                return;
            }
            for (double cp : cosine) {
                double const shift = momentum * (along * mu + across * sine * cp);
                add(energy * (boost + shift), .125 * rate * w);
                add(energy * (boost - shift), .125 * rate * w);
            }
        });
        return;
    }
    kn::integrate<4>(-1., 1., [&](double mu, double w) {
        double const axial = cos2 < 0 ? 1. / 3 :
            cos2 * mu * mu + .5 * (1 - cos2) * (1 - mu * mu);
        add(energy * (boost + momentum * mu), polarWeight(level, q, root, axial) * w * rate);
    });
}

// For fixed incident Lorentz factors 1+a, 1+b, recover the COM boost
// and its projection along the lepton axis. Use excess energies near rest.
inline void fixed(Channel level, double q, double root, double a, double b, double rate, auto const& add) {
    double const k = .5 * (a + b);
    double const p = std::sqrt(std::max(0., (k * (2 + k) - q * q))) / root;
    double const cos = p > 0 ? std::min(1., std::abs(a - b) / (2 * q * p)) : 0.;
    photon(level, q, root, (1 + k) / root, p, cos * cos, rate, add);
}

// 2 u² exp(-u²) du for the scaled K_1 and K_2 momentum integrals.
inline auto const& radial() {
    static auto const nodes = [] {
        std::array<std::array<double, 2>, 20> result;
        int i = 0;
        auto const point = [&](double u, double w) {
            result[i++] = {u * u, 2 * u * u * w * std::exp(-u * u)};
        };
        kn::integrate<10>(0., 2.5, point);
        kn::integrate<10>(2.5, 7., point);
        return result;
    }();
    return nodes;
}

// One or two Maxwell-Jüttner partners. Integrate q first to keep very
// slow relative motion resolved even inside a hot, relativistic bath.
inline void thermal(Channel level, double theta, double g, auto const& add) {
    double const t = std::sqrt(theta);
    double norm = 0;    // exp(1/theta) K_2(1/theta) / sqrt(theta)
    for (auto const& [u2, w] : radial()) {
        double const k = theta * u2;
        norm += w * (1 + k) * std::sqrt(2 + k);
    }
    if (g == 0) {
        // Cannoni, arXiv:1311.4494, Eq. 10 with invariant mass 2 sqrt(s).
        // Resolve K_1(2 sqrt(s)/theta) in the COM boost G=1+u² theta/(2 sqrt(s)).
        double const high = 7 * t * (level.relativistic ? std::sqrt(1 + 12.25 * theta) : 1.);
        integrate(level, 0., high, t, [&](double q, double root, double w) {
            double const y = q / t;
            double const base = 4 * root * root * y * (w / theta) *
                std::exp(-2 * y * y / (1 + root)) / (norm * norm * std::sqrt(2 * root));
            for (auto const& [u2, wt] : radial()) {
                double const k = theta * u2 / (2 * root);
                photon(level, q, root, 1 + k, std::sqrt(k * (2 + k)), -1.,
                    base * wt * std::sqrt(2 + k), add);
            }
        });
        return;
    }

    // One monoenergetic shell. At fixed q, the allowed bath kinetic
    // energies span 4 p q sqrt(s). The angular Jacobian and Møller factor
    // cancel the p_b gamma_b in its radial density. Sample the remaining
    // truncated exponential directly, retaining its exact normalization.
    double const a = g - 1, p = std::sqrt(a * (2 + a));
    double const r = std::sqrt(.5 * a), h = std::sqrt(1 + .5 * a);
    double const center = r * std::sqrt(1 + 20 * theta);
    double const width = h * std::sqrt(20 * theta);    // Minimum bath energy <= 40 kT.
    integrate(level, center - width, center + width, r, [&](double q, double root, double w) {
        double const d = r * root - h * q;
        double const low = 2 * d * d;
        double const base = 8 * root * root * root * (q / t) * (w / theta) *
            std::exp(-low / theta) / (g * norm);
        double const span = 4 * p * q * root / theta;
        if (span == 0) {
            fixed(level, q, root, a, low, base, add);
        } else {
            double const f = -std::expm1(-span);
            kn::integrate<6>(0., 1., [&](double u, double wt) {
                fixed(level, q, root, a, low - theta * std::log1p(-u * f), wt * base * (f / span), add);
            });
        }
    });
}

}    // namespace detail

// Photoionization in the rest frame of a cold atom. Enforce two-body
// recoil at the edge, using the same continuum prescription
// as for capture. The return value is sigma_ion / sigma_T.
inline double photoCrossSection(Channel state, double energy) {
    Level const level = state.level;
    double const excess = energy - ionizationEdge(level);
    if (excess < 0) {
        return 0;
    }
    double const q2 = (1 - .5 * energyDefect(level)) * excess;
    if (state.relativistic) {
        // Detailed balance per spin substate. The inverse degeneracy
        // cancels the capture spin weight. k is the exact COM photon energy.
        double const root = std::sqrt(1 + q2);
        double const k = (1 - .5 * energyDefect(level)) * energy / root;
        return detail::weightedRate(std::sqrt(q2), root, state) * root /
            (4 * multiplicity(level) * k * k);
    }
    if (q2 > detail::qMax * detail::qMax) {
        return 0;
    }
    double const x = 2 / alpha * std::sqrt(q2 / (1 + q2));
    double const w = principal(level) * x;
    double const d = 1 / (1 + w * w);
    return 256 * std::numbers::pi / (alpha * alpha * alpha) *
        d * d * detail::dipole(level, x);
}

inline void dissociationAngles(Channel level, double q, double root, auto const& add) {
    if (level.relativistic) {
        detail::continuumAngles(q, root, level, add);
    } else {
        kn::integrate<6>(0., 1., [&](double mu, double weight) {
            add(mu, std::sqrt(1 - mu * mu), 2 * weight * detail::polarWeight(level, q, root, mu * mu));
        });
    }
}

inline void dissociate(Channel level, double energy, auto const& add) {
    if (energy < ionizationEdge(level.level)) {
        return;
    }
    double const b = energyDefect(level.level);
    double const q = std::sqrt((1 - .5 * b) * (energy - ionizationEdge(level.level)));
    double const root = std::sqrt(1 + q * q);
    double const mean = 1 + .5 * (energy - b);
    double const spread = .5 * energy * q / root;
    dissociationAngles(level, q, root, [&](double mu, double, double w) {
        add(mean - spread * mu, .5 * w);
        add(mean + spread * mu, .5 * w);
    });
}

// Emit one photon per capture, add(fluid energy in m_e c², rate in c sigma_T).
// A zero gamma denotes a bath partner. Two delta functions exactly at rest
// have divergent Coulomb capture, so give that unresolved pair the bath
// velocity dispersion. Callers apply the initial spin multiplicity.
inline void capture(double theta, double ga, double gb, auto const& add, Channel level = Level::ground) {
    if (ga == 0 || gb == 0 || (ga == 1 && gb == 1)) {
        detail::thermal(level, theta, ga == 1 && gb == 1 ? 0. : std::max(ga, gb), add);
        return;
    }
    double const a = ga - 1, b = gb - 1;
    if (a == 0 || b == 0) {
        double const q = std::sqrt(.5 * (a + b));
        if (level.relativistic || q <= detail::qMax) {
            double const s = 1 + q * q;
            double const root = std::sqrt(s);
            detail::fixed(level, q, root, a, b, s * detail::weightedRate(q, root, level) / (q * ga * gb), add);
        }
        return;
    }
    // q_min,max = sinh(|eta_a +/- eta_b|/2). Rationalize the difference.
    // dmu/2 = 2q dq/(p_a p_b), and the COM flux transforms by s/(ga gb).
    double const x = std::sqrt(a * (2 + b)), y = std::sqrt(b * (2 + a));
    double const low = std::abs(a - b) / (x + y);
    detail::integrate(level, low, .5 * (x + y), 0., [&](double q, double root, double w) {
        detail::fixed(level, q, root, a, b, 2 * w * root * root / (ga * gb * x * y), add);
    });
}

}    // namespace radiation::angular::pairs::ps
