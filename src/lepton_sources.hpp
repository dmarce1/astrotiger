// Directional sources of the transported nonthermal lepton shells.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>

#include "lepton_transport.hpp"

namespace radiation::leptons {

// The isotropic reaction rates supply the donor losses. Count and dipole
// receive the same particles and use the same backward Euler denominator.
// Energy-changing Compton transitions retain the incoming first moment,
// while pitch-angle scattering damps the dipole at fixed lab energy.
inline bool updateFlux(auto& cache, PairModel const& model, std::span<double const> initial,
    std::size_t n, double countUnit, double step, double ratio, double& maxLoss) {
    auto const free = model.freeBins(), size = model.counts();
    bool done = true;
    for (std::size_t k = 1; k < free; ++k) {
        double loss = cache.leptons[k].decay + ratio * model.leptonScattering;
        Vector gain{};
        auto const add = [&](auto const& direction, double rate) {
            for (int d = 0; d < 3; ++d) {
                gain[d] += rate * direction[d];
            }
        };
        for (std::size_t g = 0; g < n; ++g) {
            add(cache.photonFlux[k * n + g], cache.counts[g].energy / countUnit);
        }
        if (!cache.transitions.empty()) {
            for (std::size_t i = 0; i < size; ++i) {
                loss += cache.transitions[k * size + i];
                if (i < free) {
                    add(cache.flux.data() + 3 * i, cache.transitions[i * size + k]);
                } else if (model.photoionization) {
                    add(cache.photoFlux[(i - free) * free + k], cache.trial[i]);
                }
            }
        }
        maxLoss = std::max(maxLoss, loss);
        auto target = std::span(cache.trialFlux).subspan(3 * k, 3);
        for (int d = 0; d < 3; ++d) {
            target[d] = (initial[3 * k + d] + step * gain[d]) / (1 + step * loss);
        }
        double const magnitude = norm(target);
        double const scale = magnitude > cache.trial[k] ? cache.trial[k] / magnitude : 1.;
        for (int d = 0; d < 3; ++d) {
            target[d] *= scale;
            cache.fluxRate[3 * k + d] = gain[d] - loss * target[d];
            done &= std::abs(target[d] - cache.flux[3 * k + d]) <= 3.e-13 * cache.trial[k];
        }
    }
    return done;
}

// In the thermal frame use the density N'^0 and mean energy T'^00/N'^0
// from the lab M1 closure. For a pencil this is the exact Doppler shift.
// For a broad shell retain its first two angular moments in the boost
// before using an angle-averaged collision kernel in the fluid frame.
struct FluidShell {
    double gamma;
    double density;    // n'_shell / (z * n'_background)
};

inline FluidShell fluidShell(auto const& cache, PairModel const& model, std::size_t k,
    Vector const& beta, double w) {
    double const g = model.gammas[k];
    if (!model.leptonTransport) {
        return {g, 1.};
    }
    double const speed = momentum(g) / g, z = cache.abundance[k];
    double f2 = 0., b2 = 0., bf = 0.;
    for (int d = 0; d < 3; ++d) {
        double const f = z > 0 ? cache.flux[3 * k + d] / z : 0.;
        bf += beta[d] * f;
        f2 += f * f;
        b2 += beta[d] * beta[d];
    }
    double const root = std::sqrt(std::max(1., 4 - 3 * f2));
    double const variance = (root - 1) * std::max(0., b2 / 3 - bf * bf / (2 + root));
    double const shift = std::max(std::fma(-speed, bf, 1.),
        .5 * (1 / (w * w) + b2 / (g * g)));
    return {std::max(1., w * g * (shift + speed * speed * variance / shift)), w * w * shift};
}

// For a two-body reaction set H=P_lab/2, M=E_lab/2. The boost from
// the COM gives gamma=M+H.v and p=H+sqrt(s)v+H(H.v)/(M+sqrt(s)).
// Components perpendicular to the plane spanned by H and the incident
// axis cancel exactly between reflected samples. A slab only uses x.
struct PairBoost {
    Vector h, axis, across;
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
    }

    void sample(double parallel, double side, double w, auto const& add) const {
        double const shift = parallel * along + side * transverse;
        for (double sign : {-1., 1.}) {
            double const gamma = std::max(1., mean + sign * shift);
            double const p = momentum(gamma);
            Vector direction{};
            if (p > 0) {
                for (int d = 0; d < (slab ? 1 : 3); ++d) {
                    direction[d] = (h[d] * (1 + sign * shift / (mean + root)) +
                        sign * root * (parallel * axis[d] + side * across[d])) / p;
                }
            }
            add(gamma, .5 * w, direction);
        }
    }

    void azimuth(double speed, double mu, double sine, double w, auto const& add) const {
        if (transverse == 0) {
            sample(speed * mu, 0., w, add);
        } else {
            constexpr std::array cosine{.9238795325112867, .3826834323650898,
                -.3826834323650898, -.9238795325112867};
            for (double cp : cosine) {
                sample(speed * mu, speed * sine * cp, .25 * w, add);
            }
        }
    }
};

inline void deposit(Vector& target, Vector const& direction, double gain) {
    for (int d = 0; d < 3; ++d) {
        target[d] += gain * direction[d];
    }
}

}    // namespace radiation::leptons
