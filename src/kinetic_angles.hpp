// Unpolarized two-body pair reactions. Energies in m_e c², s = E_cm²/4.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "compton_quadrature.hpp"

namespace radiation::angular::pairs {

inline double cross(double excess);    // s sigma_BW / sigma_T in photon_pairs.hpp

// The reverse cross section is sigma_BW/(2 v²) for identical photons.
// Multiplying by the Møller flux 2 s v/(ga gb) gives a finite cold limit.
inline double annihilationRate(double ga, double gb, double s) {
    double const rate = s > 1 ? cross(s - 1) / std::sqrt((s - 1) / s) : .375;
    return rate / ga / gb;
}

inline void binaryAngles(double s, double v, auto const& add) {
    double const limit = std::asinh(std::sqrt(s - 1));
    double const inv = 1 / s;
    struct Node {
        double mu, sine, weight;
    };
    std::array<Node, 6> nodes;
    int i = 0;
    double norm = 0;
    // y = atanh(v mu) absorbs the forward peak. The constant Jacobian
    // factor cancels in the normalization. At v=0 the kernel is isotropic.
    kn::integrate<6>(0., 1., [&](double u, double w) {
        double const t = std::tanh(limit * u);
        double const mu = v > 0 ? std::min(t / v, 1.) : u;
        double const d = std::max(inv, (1 - t) * (1 + t));
        double const weight = w * (1 + t * t + 2 * inv * (1 - inv / d));
        nodes[i++] = {mu, std::sqrt((1 - mu) * (1 + mu)), weight};
        norm += weight;
    });

    for (auto const& node : nodes) {
        add(node.mu, node.sine, node.weight / norm);
    }
}

// At fixed initial four-momentum the final energies are mean +/- the
// projection of a vector of length width onto the outgoing COM direction.
// Resolve that vector along and across the incident COM axis. Both directions
// of the reaction have the same conditional distribution (Vurm & Poutanen
// 2009, Eq. 2-35). Normalize separately from the analytic total cross section.
inline void twoBodySpectrum(double mean, double width, double axial, double floor,
    double s, double v, auto const& add) {
    if (width == 0) {
        add(mean, 1.);
        return;
    }
    axial = std::min(std::abs(axial), width);
    double const transverse = std::sqrt((width - axial) * (width + axial));
    // cos((k+1/2) pi/4). Antipodes give one normalized marginal with
    // exact mean, even when the sampled azimuthal spread is unresolved.
    constexpr std::array cosine{.9238795325112867, .3826834323650898,
        -.3826834323650898, -.9238795325112867};
    int const count = transverse == 0 ? 1 : axial == 0 ? 2 : 4;
    binaryAngles(s, v, [&](double mu, double sine, double w) {
        double const parallel = axial * mu, side = transverse * sine;
        double const probability = .5 * w / count;
        for (int j = 0; j < count; ++j) {
            double const delta = std::abs(std::fma(side, cosine[j], parallel));
            double const low = std::max(floor, mean - delta);
            add(low, probability);
            add(2 * mean - low, probability);
        }
    });
}

// Fluid-frame Lorentz factor distribution for either created lepton.
inline void products(double x1, double x2, double s, auto const& add) {
    if (s < 1) {
        return;
    }
    double const mean = .5 * (x1 + x2);
    double const v = std::sqrt((s - 1) / s);
    double const width = v * std::sqrt(std::max(0., mean * mean - s));
    twoBodySpectrum(mean, width, .5 * v * (x1 - x2), 1., s, v, add);
}

// Fluid-frame energy distribution for either annihilation photon. At
// threshold the incident axis is arbitrary, so align it with the boost.
inline void twoPhoton(double ga, double gb, double s, auto const& add) {
    s = std::max(1., s);
    double const mean = .5 * (ga + gb);
    double const v = std::sqrt((s - 1) / s);
    double const width = std::sqrt(std::max(0., mean * mean - s));
    double const axial = v > 0 ? .5 * (ga - gb) / v : width;
    twoBodySpectrum(mean, width, axial, s / (mean + width), s, v, add);
}

}    // namespace radiation::angular::pairs
