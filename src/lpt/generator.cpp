// Adapted from CosmicTiger src/cosmology/initialize.cpp.
// Copyright (C) 2021, 2026 Dominic C. Marcello. Distributed under BSL-1.0.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include "lattice.hpp"
#include "lpt.hpp"
#include "modes.hpp"
#include "spectrum.hpp"

namespace dark_matter {

#ifdef ASTROTIGER_2LPT
std::vector<Particle> generate2Lpt(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant) {
    std::size_t const phases = parameters.closePack ? 2 : 1;
    if (count > std::vector<Particle>().max_size() || count < phases * 27 ||
        !(length > 0 && gravityConstant > 0 && parameters.sigma8 >= 0) ||
        !std::isfinite(parameters.sigma8) || !std::isfinite(parameters.spectralIndex)) {
        throw std::invalid_argument("Invalid 2LPT parameters or particle count (N >= 3 required)");
    }
    int const n = int(std::round(std::cbrt(double(count / phases))));
    if (phases * n * n * n != count) {
        throw std::invalid_argument("2LPT requires N^3 particles (2 N^3 when close-packed)");
    }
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
        return lpt::lattice(n, length, parameters.closePack, mass, a2H, 0., {});
    }

    // Cache the two signed amplitudes by |integer wavevector|^2, O(N^2).
    // Replaying the counter stream saves a full complex velocity mesh.
    auto const spectrum = lpt::linearSpectrum(parameters, a, length, n);
    double const fundamental = 2. * std::numbers::pi / length;
    double const normalization = 1. / std::sqrt(volume);
    std::size_t const radius = (n - 1) / 2;
    std::vector<lpt::Amplitude> shells(3 * radius * radius + 1);
    for (std::size_t i = 1; i < shells.size(); ++i) {
        auto const value = spectrum(fundamental * std::sqrt(double(i)));
        shells[i] = {value.density * normalization, value.derivative * normalization};
    }
    auto const fill = [&](std::span<lpt::Complex> modes, bool derivative) {
        auto const square = [n](int i) {
            std::size_t const k = std::min(i, n - i);
            return k * k;
        };
        std::size_t index = 0;
        for (int x = 0; x < n; ++x) {
            for (int y = 0; y < n; ++y) {
                auto const xy = square(x) + square(y);
                for (int z = 0; z <= n / 2; ++z) {
                    auto const draw = lpt::gaussianMode(x, y, z, n, parameters.seed);
                    if (draw == lpt::Complex{}) {
                        modes[index++] = {};
                        continue;
                    }
                    auto const& factor = shells[xy + square(z)];
                    modes[index++] = draw * (derivative ? factor.derivative : factor.density);
                }
            }
        }
    };
    // As in CosmicTiger, f2 uses the flat matter + Lambda growth approximation.
    double const f2 = 2. * std::pow(omega / (omega + a * a * a * (1. - omega)), 6. / 11.);
    return lpt::lattice(n, length, parameters.closePack, mass, a2H, f2, fill);
}
#else
std::vector<Particle> generate2Lpt(cosmology::LptParameters const&, double, double, std::size_t, double) {
    throw std::runtime_error("Fresh 2LPT initial conditions require a build with FFTW3");
}
#endif

}    // namespace dark_matter
