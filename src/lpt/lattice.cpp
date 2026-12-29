// Adapted from CosmicTiger src/cosmology/initialize.cpp and cosmology/lpt.hpp.
// Copyright (C) 2021, 2026 Dominic C. Marcello. Distributed under BSL-1.0.

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <mutex>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <fftw3.h>
#ifdef OCTOII_DISTRIBUTED_2LPT
#include <fftw3-hpx.h>
#endif

#include "lattice.hpp"
#include "modes.hpp"

namespace dark_matter::lpt {
namespace detail {
    using Plan = std::unique_ptr<fftw_plan_s, decltype(&fftw_destroy_plan)>;

    class Transforms {
        Plan inverse{nullptr, fftw_destroy_plan};
        Plan forward{nullptr, fftw_destroy_plan};
#ifdef OCTOII_DISTRIBUTED_2LPT
        using Remote = std::unique_ptr<fftw_hpx_plan_s, decltype(&fftw_hpx_destroy_plan)>;
        Remote toReal{nullptr, fftw_hpx_destroy_plan};
        Remote toComplex{nullptr, fftw_hpx_destroy_plan};
        Group* group;
#endif

    public:
        Transforms(Grid grid, double* real) {
            auto* fourier = reinterpret_cast<fftw_complex*>(real);
            int const n = grid.n;
#ifdef OCTOII_DISTRIBUTED_2LPT
            group = grid.group;
            if (group) {
                // hpxfft agrees on planning success across all sites. Keep
                // [y][x][kz] throughout the pointwise Fourier operations.
                toReal.reset(fftw_hpx_plan_dft_c2r_3d(n, n, n, fourier, real,
                    FFTW_ESTIMATE | FFTW_HPX_TRANSPOSED_IN));
                toComplex.reset(fftw_hpx_plan_dft_r2c_3d(n, n, n, real, fourier,
                    FFTW_ESTIMATE | FFTW_HPX_TRANSPOSED_OUT));
                if (!toReal || !toComplex)
                    throw std::runtime_error("Cannot plan distributed 2LPT transforms");
                return;
            }
#endif
            inverse.reset(fftw_plan_dft_c2r_3d(n, n, n, fourier, real, FFTW_ESTIMATE));
            forward.reset(fftw_plan_dft_r2c_3d(n, n, n, real, fourier, FFTW_ESTIMATE));
            if (!inverse || !forward)
                throw std::runtime_error("Cannot plan 2LPT Fourier transforms");
        }

        void execute(bool backward) {
#ifdef OCTOII_DISTRIBUTED_2LPT
            if (group) {
                int const status = fftw_hpx_execute(backward ? toReal.get() : toComplex.get());
                group->require(status == 0, "Distributed 2LPT transform failed");
                return;
            }
#endif
            fftw_execute(backward ? inverse.get() : forward.get());
        }
    };
}    // namespace detail

namespace {
    double offset(int phase, bool closePack) {
        return closePack ? 0.25 + 0.5 * phase : 0.;
    }

    // In-place real FFTW arrays have a padded last dimension, even for odd N.
    void cells(Grid grid, auto const& apply) {
        int const n = grid.n;
        std::size_t const stride = 2 * (n / 2 + 1);
        std::size_t cell = 0;
        for (int x = grid.first; x < grid.first + grid.rows; ++x) {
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

template <typename Rows>
Rows lattice(Grid grid, double length, bool closePack, double mass,
    double a2H, double f2, Fill const& fill) {
    int const n = grid.n;
    std::size_t const volume = std::size_t(n) * n * n;
    int const phases = closePack ? 2 : 1;
    Rows particles;
    std::vector<Complex> modes, work, shift;
    int const center = 3 * (n / 2);
    grid.prepare([&] {
        particles.resize(grid.cells() * phases);
        if (fill) {
            // Keep room for the FFTW plan even on an empty slab.
            modes.resize(grid.coefficients());
            work.resize(std::max(std::size_t{1}, modes.size()));
            if (closePack)
                shift.resize(2 * center + 1);
        }
    }, "Cannot allocate 2LPT slab");
    double const spacing = length / n;
    cells(grid, [&](std::size_t i, std::size_t, int x, int y, int z) {
        for (int phase = 0; phase < phases; ++phase) {
            double const s = offset(phase, closePack);
            Particle const body{{(x + s) * spacing, (y + s) * spacing, (z + s) * spacing}, {}, mass};
            if constexpr (std::is_same_v<Rows, ParticleBlock>)
                particles.put(i * phases + phase, body);
            else
                particles[i * phases + phase] = body;
        }
    });
    if (!fill)
        return particles;

    // Local FFTW planning is serialized. The distributed caller sequences
    // its collective plans without holding an OS mutex across HPX waits.
    static std::mutex planner;
    std::unique_lock lock(planner, std::defer_lock);
    if (!grid.group)
        lock.lock();
    auto* real = reinterpret_cast<double*>(work.data());
    detail::Transforms fft(grid, real);

    auto const transform = [&](auto const& multiplier) {
        auto const wave = [n](int i) { return i <= n / 2 ? i : i - n; };
        grid.modes([&](std::size_t i, int x, int y, int z) {
            if (!(x || y || z) || isNyquist(x, n) || isNyquist(y, n) || isNyquist(z, n)) {
                work[i] = {};
                return;
            }
            Vector const k{double(wave(x)), double(wave(y)), double(z)};
            double const norm = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
            work[i] = modes[i] * multiplier(k, norm);
        });
        fft.execute(true);
    };

    fill(modes, false);
    // S = sum_{i<j} (phi_ii phi_jj - phi_ij^2), laplacian(phi) = delta.
    // Use the as-yet empty momenta for Hxx, Hyy and S. This needs just six
    // transforms and no persistent Hessian or source mesh.
    for (auto [d, e] : {std::array{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}}) {
        transform([=](Vector const& k, double norm) { return k[d] * k[e] / norm; });
        cells(grid, [&](std::size_t i, std::size_t j, int, int, int) {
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
            if (closePack) {
                double const angle = 2. * std::numbers::pi * offset(phase, true) / n;
                for (int i = -center; i <= center; ++i)
                    shift[center + i] = std::polar(1., i * angle);
            }
            for (int d = 0; d < 3; ++d) {
                transform([&](Vector const& k, double norm) {
                    Complex const factor(0., k[d] / (unit * norm));
                    return closePack ? factor * shift[center + int(k[0] + k[1] + k[2])] : factor;
                });
                cells(grid, [&](std::size_t i, std::size_t j, int, int, int) {
                    apply(particles[i * phases + phase], d, real[j]);
                });
            }
        }
    };
    gradient([](auto&& p, int d, double psi) { p.position[d] += psi; });
    cells(grid, [&](std::size_t i, std::size_t j, int, int, int) {
        real[j] = particles[i * phases].momentum[2];
    });
    fft.execute(false);
    // FFTW's forward/inverse pair contributes N^3. The linear field is
    // already at the initial epoch, so no extra growth factor belongs here.
    double const factor = 3. / (7. * volume);
    for (std::size_t i = 0; i < modes.size(); ++i)
        modes[i] = factor * work[i];
    gradient([&](auto&& p, int d, double psi) {
        p.position[d] = wrap(p.position[d] + psi, length);
        p.momentum[d] = a2H * f2 * psi;
    });
    fill(modes, true);
    gradient([&](auto&& p, int d, double psi) {
        p.momentum[d] = std::fma(a2H, psi, p.momentum[d]);
    });
    grid.prepare([&] {
        if constexpr (std::is_same_v<Rows, ParticleBlock>)
            validateRows(particles.rows(), length);
        else
            validate(particles, length);
    }, "Invalid distributed 2LPT particle");
    return particles;
}

template std::vector<Particle> lattice<std::vector<Particle>>(
    Grid, double, bool, double, double, double, Fill const&);
template ParticleBlock lattice<ParticleBlock>(Grid, double, bool, double, double, double, Fill const&);

}    // namespace dark_matter::lpt
