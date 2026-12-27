// Adapted from CosmicTiger src/cosmology/initialize.cpp and cosmology/lpt.hpp.
// Copyright (C) 2021, 2026 Dominic C. Marcello. Distributed under BSL-1.0.

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <mutex>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <fftw3.h>

#include "lattice.hpp"
#include "modes.hpp"

namespace dark_matter::lpt {
namespace {
    using Plan = std::unique_ptr<fftw_plan_s, decltype(&fftw_destroy_plan)>;

    double offset(int phase, bool closePack) {
        return closePack ? 0.25 + 0.5 * phase : 0.;
    }

    // In-place real FFTW arrays have a padded last dimension, even for odd N.
    void cells(int n, auto const& apply) {
        std::size_t const stride = 2 * (n / 2 + 1);
        std::size_t cell = 0;
        for (int x = 0; x < n; ++x) {
            for (int y = 0; y < n; ++y) {
                std::size_t const row = cell / n * stride;
                for (int z = 0; z < n; ++z) {
                    apply(cell++, row + z, x, y, z);
                }
            }
        }
    }

    double wrap(double x, double length) {
        x = std::fmod(x, length);
        if (x < 0.)
            x += length;
        return x == length ? 0. : x;
    }
}    // namespace

std::vector<Particle> lattice(int n, double length, bool closePack, double mass,
    double a2H, double f2, Fill const& fill) {
    std::size_t const volume = std::size_t(n) * n * n;
    int const phases = closePack ? 2 : 1;
    std::vector<Particle> particles(volume * phases);
    double const spacing = length / n;
    cells(n, [&](std::size_t i, std::size_t, int x, int y, int z) {
        for (int phase = 0; phase < phases; ++phase) {
            double const s = offset(phase, closePack);
            particles[i * phases + phase] =
                {{(x + s) * spacing, (y + s) * spacing, (z + s) * spacing}, {}, mass};
        }
    });
    if (!fill)
        return particles;

    // Only two half-spectra. The first holds delta, S, then delta' in turn.
    // The second is destroyed by the in-place transforms. Serialize planner
    // access across concurrent calls to this local initializer.
    static std::mutex planner;
    std::lock_guard guard(planner);
    std::vector<Complex> modes(std::size_t(n) * n * (n / 2 + 1));
    std::vector<Complex> work(modes.size());
    auto* real = reinterpret_cast<double*>(work.data());
    auto* fourier = reinterpret_cast<fftw_complex*>(work.data());
    Plan inverse(fftw_plan_dft_c2r_3d(n, n, n, fourier, real, FFTW_ESTIMATE), fftw_destroy_plan);
    Plan forward(fftw_plan_dft_r2c_3d(n, n, n, real, fourier, FFTW_ESTIMATE), fftw_destroy_plan);
    if (!inverse || !forward)
        throw std::runtime_error("Cannot plan 2LPT Fourier transforms");

    auto const transform = [&](auto const& multiplier) {
        auto const wave = [n](int i) { return i <= n / 2 ? i : i - n; };
        std::size_t i = 0;
        for (int x = 0; x < n; ++x) {
            for (int y = 0; y < n; ++y) {
                bool const skip = isNyquist(x, n) || isNyquist(y, n);
                for (int z = 0; z <= n / 2; ++z, ++i) {
                    if (!i || skip || isNyquist(z, n)) {
                        work[i] = {};
                        continue;
                    }
                    Vector const k{double(wave(x)), double(wave(y)), double(z)};
                    double const norm = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
                    work[i] = modes[i] * multiplier(k, norm);
                }
            }
        }
        fftw_execute(inverse.get());
    };

    fill(modes, false);
    // S = sum_{i<j} (phi_ii phi_jj - phi_ij^2), laplacian(phi) = delta.
    // Use the as-yet empty momenta for Hxx, Hyy and S. This needs just six
    // transforms and no persistent Hessian or source mesh.
    for (auto [d, e] : {std::array{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}}) {
        transform([=](Vector const& k, double norm) { return k[d] * k[e] / norm; });
        cells(n, [&](std::size_t i, std::size_t j, int, int, int) {
            auto& h = particles[i * phases].momentum;
            double const value = real[j];
            if (d != e)
                h[2] -= value * value;
            else if (d == 2)
                h[2] = h[0] * h[1] + (h[0] + h[1]) * value;
            else
                h[d] = value;
        });
    }
    // +i k / k^2 is -grad inverse-Laplacian. Apply a lattice shift only
    // when sampling particles, never inside the quadratic mesh product.
    auto const gradient = [&](auto const& apply) {
        double const unit = 2. * std::numbers::pi / length;
        for (int phase = 0; phase < phases; ++phase) {
            std::vector<Complex> shift;
            int const center = 3 * (n / 2);
            if (closePack) {
                double const angle = 2. * std::numbers::pi * offset(phase, true) / n;
                for (int i = -center; i <= center; ++i)
                    shift.emplace_back(std::polar(1., i * angle));
            }
            for (int d = 0; d < 3; ++d) {
                transform([&](Vector const& k, double norm) {
                    Complex const factor(0., k[d] / (unit * norm));
                    return closePack ? factor * shift[center + int(k[0] + k[1] + k[2])] : factor;
                });
                cells(n, [&](std::size_t i, std::size_t j, int, int, int) {
                    apply(particles[i * phases + phase], d, real[j]);
                });
            }
        }
    };
    gradient([](Particle& p, int d, double psi) { p.position[d] += psi; });
    cells(n, [&](std::size_t i, std::size_t j, int, int, int) {
        real[j] = particles[i * phases].momentum[2];
    });
    fftw_execute(forward.get());
    // FFTW's forward/inverse pair contributes N^3. The linear field is
    // already at the initial epoch, so no extra growth factor belongs here.
    double const factor = 3. / (7. * volume);
    for (std::size_t i = 0; i < modes.size(); ++i)
        modes[i] = factor * work[i];
    gradient([&](Particle& p, int d, double psi) {
        p.position[d] = wrap(p.position[d] + psi, length);
        p.momentum[d] = a2H * f2 * psi;
    });
    fill(modes, true);
    gradient([&](Particle& p, int d, double psi) { p.momentum[d] += a2H * psi; });
    validate(particles, length);
    return particles;
}

}    // namespace dark_matter::lpt
