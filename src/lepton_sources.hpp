// Directional sources of the transported nonthermal lepton shells.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

#include "lepton_transport.hpp"

namespace radiation::leptons {

// Disjoint caller blocks, contiguous solver scratch. Keep the original
// span in shared mode so indexing and storage there are unchanged.
struct Joined {
    std::span<double> minus, plus;

    std::size_t size() const {
        return minus.size() + plus.size();
    }
    double &operator[](std::size_t i) const {
        return i < minus.size() ? minus[i] : plus[i - minus.size()];
    }
};

template <bool separate>
inline auto gather(std::vector<double> &dest, std::span<double> minus, std::span<double> plus) {
    if constexpr (separate) {
        dest.resize(minus.size() + plus.size());
        std::copy(plus.begin(), plus.end(), std::copy(minus.begin(), minus.end(), dest.begin()));
        return Joined{minus, plus};
    } else {
        dest.assign(minus.begin(), minus.end());
        return minus;
    }
}

// Split off the dense number solve. All higher moments obey the same
// implicit loss equation. Free-to-free transitions transfer the donor
// angular law. A particle kicked out of the rest bin starts isotropic.
template <bool positive = false>
inline bool updateFlux(auto& cache, PairModel const& model, std::span<double const> initial,
    std::size_t n, double countUnit, double step, double ratio, double& maxLoss) {
    auto const free = model.freeBins(), size = model.counts();
    auto const first = positive ? size : 0;
    auto const base = positive ? initial.size() : 0;
    double const scatter = ratio * model.leptonScattering;
    bool done = true;
    for (std::size_t k = 1; k < free; ++k) {
        double loss = cache.leptons[first + k].decay + scatter;
        auto gain = cache.photonFlux[k * n];
        gain.fill(0.);
        auto const add = [&](auto const& direction, double rate) {
            for (std::size_t j = 0; j < gain.size(); ++j) {
                gain[j] += rate * direction[j];
            }
        };
        for (std::size_t g = 0; g < n; ++g) {
            add(cache.photonFlux[k * n + g], cache.counts[g].energy / countUnit);
        }
        double isotropic = scatter * cache.trial[first + k];
        if (!cache.transitions.empty()) {
            for (std::size_t i = 0; i < size; ++i) {
                loss += cache.transitions[k * size + i];
                if (i == 0) {
                    isotropic += cache.trial[first] * cache.transitions[k];
                } else if (i < free) {
                    double const rate = cache.transitions[i * size + k];
                    for (std::size_t j = 0; j < gain.size(); ++j) {
                        gain[j] += rate * cache.flux[base + model.index(i, j + 1) - size];
                    }
                } else if (model.photoionization) {
                    add(cache.photoFlux[(i - free) * free + k], cache.trial[i]);
                }
            }
        }
        maxLoss = std::max(maxLoss, loss);
        double const denominator = 1 + step * loss;
        for (std::size_t j = 0; j < gain.size(); ++j) {
            auto const i = model.index(k, j + 1) - size;
            double const source = gain[j] + isotropic * initialMoment(j + 1, 0.);
            double const target = (initial[i] + step * source) / denominator;
            cache.trialFlux[base + i] = target;
            cache.fluxRate[base + i] = source - loss * target;
            done &= std::abs(target - cache.flux[base + i]) <= 3.e-13 * cache.trial[first + k];
        }
    }
    return done;
}

// In the thermal frame use the density N'^0 and mean energy T'^00/N'^0
// using the evolved lab pressure at M2 and higher. For a pencil this is the exact Doppler shift.
// For a broad shell retain its first two angular moments in the boost
// before using an angle-averaged collision kernel in the fluid frame.
struct FluidShell {
    double gamma;
    double density;    // n'_shell / (z * n'_background)
};

template <bool separate = false>
inline FluidShell fluidShell(auto const& cache, PairModel const& model, std::size_t k,
    Vector const& beta, double w) {
    auto const zIndex = k;
    std::size_t base = 0;
    if constexpr (separate) {
        if (k >= model.freeBins()) {
            k -= model.freeBins();
            base = model.bins() - model.counts();
        }
    }
    double const g = model.gammas[k];
    if (!model.leptonTransport) {
        return {g, 1.};
    }
    double const speed = momentum(g) / g, z = cache.abundance[zIndex];
    double f2 = 0., b2 = 0., bf = 0.;
    for (int d = 0; d < 3; ++d) {
        double const f = z > 0 ? cache.flux[base + 3 * k + d] / z : 0.;
        bf += beta[d] * f;
        f2 += f * f;
        b2 += beta[d] * beta[d];
    }
    double const root = std::sqrt(std::max(1., 4 - 3 * f2));
    double variance = (root - 1) * std::max(0., b2 / 3 - bf * bf / (2 + root));
    if (model.leptonOrder > 1 && z > 0 && k != 0) {
        auto const pressure = [&](int f) {
            return cache.flux[base + model.index(k, f) - model.counts()] / z;
        };
        auto const [x, y, t] = beta;
        double const xx = pressure(4), yy = pressure(7);
        double const second = x*x*xx + y*y*yy + t*t*(1 - xx - yy) +
            2 * (x*y*pressure(5) + x*t*pressure(6) + y*t*pressure(8));
        variance = std::max(0., std::fma(-bf, bf, second));
    }
    double const shift = std::max(std::fma(-speed, bf, 1.),
        .5 * (1 / (w * w) + b2 / (g * g)));
    return {std::max(1., w * g * (shift + speed * speed * variance / shift)), w * w * shift};
}

// Complete the orthonormal COM frame even when H lies in the reaction
// plane or along the incoming ray. The normal sign is immaterial at
// zero projection because the unpolarized kernel includes both signs.
inline void completeFrame(Vector const& u, Vector& v, Vector& n, bool slab, bool collinear) {
    if (slab) {
        if (collinear) {
            v[0] = std::sqrt(std::max(0., 1 - u[0]*u[0]));
            n[0] = 0.;
        } else if (n[0] == 0) {
            n[0] = std::sqrt(std::max(0., 1 - u[0]*u[0] - v[0]*v[0]));
        }
        return;
    }
    if (collinear) {
        v = std::abs(u[0]) < .8 ? Vector{0., u[2], -u[1]} : Vector{-u[2], 0., u[0]};
        double const length = norm(v);
        for (double& x : v) {
            x /= length;
        }
    }
    if (n == Vector{}) {
        n = {u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0]};
    }
}

// For a two-body reaction set H=P_lab/2, M=E_lab/2. The boost from
// the COM gives gamma=M+H.v and p=H+sqrt(s)v+H(H.v)/(M+sqrt(s)).
// Components perpendicular to the plane spanned by H and the incident
// axis cancel exactly between reflected samples. A slab only uses x.
struct PairBoost {
    Vector h, axis, across, normal{};
    double mean, root, along, transverse;
    bool slab;

    PairBoost(Vector const& halfMomentum, double energy, double r, Vector const& ray,
        double photon, double comPhoton, bool axial)
      : h(halfMomentum), mean(energy), root(r), slab(axial) {
        along = root * photon / comPhoton - mean;
        transverse = std::sqrt(std::max(0., (mean - root) * (mean + root) - along * along));
        if (transverse < 8 * std::sqrt(std::numeric_limits<double>::epsilon()) * mean) {
            transverse = 0;
        }
        for (int d = 0; d < 3; ++d) {
            axis[d] = (photon * ray[d] - (photon + comPhoton) * h[d] / (mean + root)) / comPhoton;
            across[d] = transverse > 0 ? (h[d] - along * axis[d]) / transverse : 0.;
        }
        completeFrame(axis, across, normal, slab, transverse == 0);
    }

    // The average over the azimuth must retain the variance normal to
    // the boost plane. In a slab only the projections on x are needed.
    void sample(double parallel, double side, double out, double w, auto const& add) const {
        double const shift = parallel * along + side * transverse;
        for (double sign : {-1., 1.}) {
            double const gamma = std::max(1., mean + sign * shift);
            double const p = momentum(gamma);
            Vector direction{};
            if (p > 0) {
                for (int d = 0; d < (slab ? 1 : 3); ++d) {
                    direction[d] = (h[d] * (1 + sign * shift / (mean + root)) +
                        sign * root * (parallel * axis[d] + side * across[d] + out * normal[d])) / p;
                }
            }
            add(gamma, .5 * w, direction);
        }
    }

    void azimuth(double speed, double mu, double sine, double w, auto const& add) const {
        if (transverse == 0 && slab && across[0] == 0) {
            sample(speed * mu, 0., 0., w, add);
            return;
        }
        constexpr std::array cosine{.9238795325112867, .3826834323650898,
            -.3826834323650898, -.9238795325112867};
        for (int i = 0; i < 4; ++i) {
            double const side = speed * sine * cosine[i];
            if (slab && normal[0] == 0) {
                sample(speed * mu, side, 0., .25 * w, add);
            } else {
                double const out = speed * sine * cosine[(i + 2) % 4];
                sample(speed * mu, side, out, .125 * w, add);
                sample(speed * mu, side, -out, .125 * w, add);
            }
        }
    }
};

// Deposit on the same trace-reduced basis as the photon fluxes. An
// axial ray represents an entire azimuthal ring, not its mean direction.
template <std::size_t size>
inline void deposit(std::array<double, size>& target, Vector const& direction, double gain, bool slab) {
    double x = direction[0], y = direction[1], z = direction[2];
    if (slab) {
        x = std::clamp(x, -1., 1.);
        y = z = 0.;
    } else {
        double const r2 = x*x + y*y + z*z;
        if (r2 > 0 && std::abs(r2 - 1) > 1.e-14) {
            double const scale = 1 / std::sqrt(r2);
            x *= scale;
            y *= scale;
            z *= scale;
        }
    }
    double const gx = gain * x;
    target[0] += gx;
    target[1] += gain * y;
    target[2] += gain * z;
    if constexpr (size >= 8) {
        double const yy = slab ? .5 * (1 - x*x) : y*y;
        target[3] += gx * x;
        target[4] += gx * y;
        target[5] += gx * z;
        target[6] += gain * yy;
        target[7] += gain * y*z;
        if constexpr (size >= 15) {
            double const gxx = gx * x;
            target[8] += gxx * x;
            target[9] += gxx * y;
            target[10] += gxx * z;
            target[11] += gx * yy;
            target[12] += gx * y*z;
            target[13] += gain * yy*y;
            target[14] += gain * yy*z;
            if constexpr (size == 24) {
                double const gxxx = gxx * x;
                target[15] += gxxx * x;
                target[16] += gxxx * y;
                target[17] += gxxx * z;
                target[18] += gxx * yy;
                target[19] += gxx * y*z;
                target[20] += gx * yy*y;
                target[21] += gx * yy*z;
                target[22] += gain * yy*yy * (slab ? 1.5 : 1.);
                target[23] += gain * yy*y*z;
            }
        }
    }
}

}    // namespace radiation::leptons
