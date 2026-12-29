// Adapted from CosmicTiger src/cosmology/initialize.cpp.
// Copyright (C) 2021, 2026 Dominic C. Marcello. Distributed under BSL-1.0.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include "lattice.hpp"
#include "lpt.hpp"
#include "modes.hpp"
#include "spectrum.hpp"

namespace dark_matter {

#ifdef OCTOII_2LPT
std::vector<Particle> generate2Lpt(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant) {
    int const n = lpt::side(count, parameters.closePack);
    return lpt::generate({n, 0, n, nullptr}, parameters, a, length, count, gravityConstant);
}

ParticleBlock generate2LptBlock(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant) {
    int const n = lpt::side(count, parameters.closePack);
    return lpt::generate<ParticleBlock>({n, 0, n, nullptr}, parameters, a, length, count, gravityConstant);
}

int lpt::side(std::size_t count, bool closePack) {
    std::size_t const phases = closePack ? 2 : 1;
    if (count > std::vector<Particle>().max_size() || count < phases * 27) {
        throw std::invalid_argument("Invalid 2LPT particle count (N >= 3 required)");
    }
    int const n = int(std::round(std::cbrt(double(count / phases))));
    if (phases * n * n * n != count) {
        throw std::invalid_argument("2LPT requires N^3 particles (2 N^3 when close-packed)");
    }
    return n;
}

template <typename Rows>
Rows lpt::generate(Grid grid, cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant) {
    if (!(length > 0 && gravityConstant > 0 && parameters.sigma8 >= 0) ||
        !std::isfinite(parameters.sigma8) || !std::isfinite(parameters.spectralIndex)) {
        throw std::invalid_argument("Invalid 2LPT parameters");
    }
    int const n = grid.n;
    auto const scale = parameters.background.expansion(a);
    double const a2H = a * scale.state(a).adot;
    double const volume = length * length * length;
    double const omega = scale.omegaMatter;
    double const mass = 3. * scale.hubbleConstant * scale.hubbleConstant * omega * volume /
        (8. * std::numbers::pi * gravityConstant * count);
    if (!(mass > 0 && a2H > 0 && std::isfinite(mass) && std::isfinite(a2H))) {
        throw std::invalid_argument("Invalid 2LPT mass or expansion rate");
    }
    if (parameters.sigma8 == 0.) {
        return lpt::lattice<Rows>(grid, length, parameters.closePack, mass, a2H, 0., {});
    }

    // Cache the two signed amplitudes by |integer wavevector|^2, O(N^2).
    // Replaying the counter stream saves a full complex velocity mesh.
    auto const spectrum = lpt::linearSpectrum(parameters, a, length, grid);
    double const fundamental = 2. * std::numbers::pi / length;
    double const normalization = 1. / std::sqrt(volume);
    std::size_t const radius = (n - 1) / 2;
    std::vector<Amplitude> shells;
    grid.prepare([&] {
        if (!grid.rows)
            return;
        shells.resize(3 * radius * radius + 1);
        for (std::size_t i = 1; i < shells.size(); ++i) {
            auto const value = spectrum(fundamental * std::sqrt(double(i)));
            shells[i] = {value.density * normalization, value.derivative * normalization};
        }
    }, "Cannot prepare 2LPT spectral amplitudes");
    auto const fill = [&](std::span<lpt::Complex> modes, bool derivative) {
        auto const square = [n](int i) {
            std::size_t const k = std::min(i, n - i);
            return k * k;
        };
        grid.modes([&](std::size_t i, int x, int y, int z) {
            auto const draw = gaussianMode(x, y, z, n, parameters.seed);
            if (draw == Complex{}) {
                modes[i] = {};
                return;
            }
            auto const& factor = shells[square(x) + square(y) + square(z)];
            modes[i] = draw * (derivative ? factor.derivative : factor.density);
        });
    };
    // As in CosmicTiger, f2 uses the flat matter + Lambda growth approximation.
    double const f2 = 2. * std::pow(omega / (omega + a * a * a * (1. - omega)), 6. / 11.);
    return lpt::lattice<Rows>(grid, length, parameters.closePack, mass, a2H, f2, std::cref(fill));
}
template std::vector<Particle> lpt::generate<std::vector<Particle>>(lpt::Grid,
    cosmology::LptParameters const&, double, double, std::size_t, double);
template ParticleBlock lpt::generate<ParticleBlock>(lpt::Grid,
    cosmology::LptParameters const&, double, double, std::size_t, double);
#else
std::vector<Particle> generate2Lpt(cosmology::LptParameters const&, double, double, std::size_t, double) {
    throw std::runtime_error("Fresh 2LPT initial conditions require a build with FFTW3");
}
ParticleBlock generate2LptBlock(cosmology::LptParameters const&, double, double, std::size_t, double) {
    throw std::runtime_error("Fresh 2LPT initial conditions require a build with FFTW3");
}
#endif

}    // namespace dark_matter
