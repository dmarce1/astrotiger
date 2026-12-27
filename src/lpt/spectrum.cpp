// Adapted from CosmicTiger src/cosmology/initialize.cpp and cosmology/linear_power.hpp.
// Copyright (C) 2021, 2026 Dominic C. Marcello. Distributed under BSL-1.0.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <hpx/parallel/algorithms/for_loop.hpp>
#include <hpx/threading_base/threading_base_fwd.hpp>

#include "boltzmann.hpp"
#include "spectrum.hpp"

namespace dark_matter::lpt {
namespace {
    // Four-point Lagrange interpolation. The production grid is uniform in
    // ln k, so all three columns can share their abscissae and stencil.
    double interpolate(double u, int count, auto const& sample) {
        int const i = std::clamp(int(u) - 1, 0, count - 4);
        double const x = u - i;
        return -sample(i) * (x - 1) * (x - 2) * (x - 3) / 6 +
            sample(i + 1) * x * (x - 2) * (x - 3) / 2 -
            sample(i + 2) * x * (x - 1) * (x - 3) / 2 +
            sample(i + 3) * x * (x - 1) * (x - 2) / 6;
    }
}    // namespace

Amplitude Spectrum::operator()(double k) const {
    double const u = (std::log(k) - logMin) / logStep;
    int const count = int(values.size());
    if (!(u >= -1.e-9 && u <= count - 1 + 1.e-9) || count < 4) {
        throw std::out_of_range("2LPT Fourier mode outside the EB spectrum");
    }
    return {interpolate(u, count, [&](int i) { return values[i].density; }),
        interpolate(u, count, [&](int i) { return values[i].derivative; })};
}

Spectrum linearSpectrum(cosmology::LptParameters const& parameters, double a, double length, int side) {
    auto const& p = parameters.background;
    double const fundamental = 2.0 * std::numbers::pi / length;
    double const corner = std::sqrt(3.0) * ((side + 1) / 2) * fundamental;
    double const lower = std::log(std::min(1.e-5 * p.hubble, 0.95 * fundamental));
    double const upper = std::log(std::max(25.271 * p.hubble, 1.05 * corner));
    double const span = upper - lower;
    if (!(span > 0 && std::isfinite(span))) {
        throw std::invalid_argument("Invalid 2LPT Fourier range");
    }
    int const count = std::max(1024, int(std::ceil(span / 0.015)) + 1);
    Spectrum spectrum{lower, span / (count - 1), std::vector<Amplitude>(count)};
    std::vector<double> logPower(count);
    {
        cosmology::BoltzmannBackground const background(p, std::max(1.1, 1.1 * a));
        std::vector<double> scales{std::min(a, 1.)};
        if (a != 1.)
            scales.push_back(std::max(a, 1.));
        double const fraction = p.omegaB / (p.omegaB + p.omegaC);
        double const conformalHubble = p.expansion(a).state(a).adot;
        auto const solve = [&](int i) {
            double const k = std::exp(lower + span * i / (count - 1));
            auto const modes = cosmology::solveBoltzmannTransfers(background, k, scales);
            auto const& today = modes[a < 1. ? 1 : 0];
            auto const& start = modes[a <= 1. ? 0 : 1];
            double const primordial = std::pow(k, 0.5 * (parameters.spectralIndex - 4.0));
            double const current = primordial * matterTransfer(today.deltaCdm, today.deltaBaryon, fraction);
            logPower[i] = 2.0 * std::log(std::abs(current));
            auto const density = primordial * matterTransfer(start.deltaCdm, start.deltaBaryon, fraction);
            auto const derivative = primordial * matterDerivative(
                start.hPrime, start.thetaBaryonOverK, k / conformalHubble, fraction);
            if (!std::isfinite(logPower[i]) || !std::isfinite(density) || !std::isfinite(derivative)) {
                throw std::runtime_error("Invalid signed 2LPT transfer");
            }
            spectrum.values[i] = {density, derivative};
        };
        // Reject an out-of-domain corner before dispatching the remaining modes.
        solve(count - 1);
        // The application can share work across its local HPX threads. Standalone
        // library callers and unit tests need no runtime or private worker pool.
        if (hpx::threads::get_self_ptr()) {
            hpx::experimental::for_loop(hpx::execution::par, 0, count - 1, solve);
        } else {
            for (int i = 0; i < count - 1; ++i) {
                solve(i);
            }
        }
    }
    double const variance = sigmaSquared(lower, upper, 8.0 / p.hubble, [&](double logK) {
        return std::exp(interpolate((logK - lower) / spectrum.logStep, count,
            [&](int i) { return logPower[i]; }));
    });
    double const amplitude = parameters.sigma8 / std::sqrt(variance);
    if (!(amplitude > 0) || !std::isfinite(amplitude)) {
        throw std::runtime_error("Invalid 2LPT sigma8 normalization");
    }
    for (auto& mode : spectrum.values) {
        mode.density *= amplitude;
        mode.derivative *= amplitude;
    }
    return spectrum;
}

}    // namespace dark_matter::lpt
