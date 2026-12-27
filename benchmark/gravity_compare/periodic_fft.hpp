#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <new>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

#include <fftw3.h>

#include "problem.hpp"

namespace gravity_benchmark {

// Single-core uniform periodic comparison. FFT2/4 diagonalize MG2/4's discrete
// Laplacian. FFT uses the continuum symbol and the smooth FMM force stencil.
class PeriodicFft {
    using Plan = std::unique_ptr<fftw_plan_s, decltype(&fftw_destroy_plan)>;
    int const n, pitch;
    int const discrete;
    double const h;
    std::vector<double> symbol;
    std::unique_ptr<double[], decltype(&fftw_free)> field;
    Plan forward{nullptr, fftw_destroy_plan}, inverse{nullptr, fftw_destroy_plan};

    fftw_complex* spectrum() {
        return reinterpret_cast<fftw_complex*>(field.get());
    }

    std::size_t cell(int i, int j, int k) const {
        return (std::size_t(i) * n + j) * pitch + k;
    }

public:
    PeriodicFft(int width, int order)
      : n(width)
      , pitch(2 * (n / 2 + 1))
      , discrete(order)
      , h(length / n)
      , symbol(n)
      , field(fftw_alloc_real(std::size_t(n) * n * pitch), fftw_free) {
        if (!field)
            throw std::bad_alloc();
        forward.reset(fftw_plan_dft_r2c_3d(n, n, n, field.get(), spectrum(), FFTW_ESTIMATE));
        inverse.reset(fftw_plan_dft_c2r_3d(n, n, n, spectrum(), field.get(), FFTW_ESTIMATE));
        if (!forward || !inverse)
            throw std::runtime_error("FFTW planning failed");
        for (int i = 0; i < n; ++i) {
            double const a = std::numbers::pi * std::min(i, n - i) / n;
            double const s = std::sin(a);
            symbol[i] = discrete ? 4 * s * s * (discrete == 4 ? 1 + s * s / 3 : 1) : 4 * a * a;
        }
    }

    gravity::Result solve(std::span<double const> rho) {
        double const mean = double(std::accumulate(rho.begin(), rho.end(), 0.L) / rho.size());
        for (int r = 0; r < n * n; ++r)
            for (int k = 0; k < n; ++k)
                field[r * pitch + k] = rho[r * n + k] - mean;
        fftw_execute(forward.get());
        auto* modes = spectrum();
        double const factor = -4 * std::numbers::pi * G * h * h / rho.size();
        modes[0][0] = modes[0][1] = 0;
        std::size_t at = 1;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double const xy = symbol[i] + symbol[j];
                for (int k = (i == 0 && j == 0); k <= n / 2; ++k, ++at) {
                    double const weight = factor / (xy + symbol[k]);
                    modes[at][0] *= weight;
                    modes[at][1] *= weight;
                }
            }
        fftw_execute(inverse.get());
        return {};
    }

    double potential(int i, int j, int k) const {
        return field[cell(i, j, k)];
    }

    std::array<double, 3> acceleration(int i, int j, int k) const {
        std::array<double, 3> g;
        int const mask = n - 1;
        auto const* center = field.get() + cell(i, j, k);
        auto const component = [&](int x, int stride) {
            auto const delta = [&](int r) {
                return center[(((x - r) & mask) - x) * stride] -
                    center[(((x + r) & mask) - x) * stride];
            };
            if (discrete == 2)
                return delta(1) * (0.5 / h);
            if (discrete == 4)
                return (8 * delta(1) - delta(2)) / (12 * h);
            return (45 * delta(1) - 9 * delta(2) + delta(3)) / (60 * h);
        };
        g[0] = component(i, n * pitch);
        g[1] = component(j, pitch);
        g[2] = component(k, 1);
        return g;
    }
};

}    // namespace gravity_benchmark
