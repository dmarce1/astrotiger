// Periodic control only. Diagonalize the same 13-point operator as MG4.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <memory>
#include <new>
#include <numbers>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

#include <fftw3.h>

#include "problem.hpp"

namespace {
using namespace gravity_benchmark;

void check(int n, bool noise) {
    Problem p(n, true);
    if (noise) {
        std::mt19937 generator(417);
        for (auto& r : p.rho)
            r = 1. + double(generator()) / generator.max();
    }
    auto const size = p.rho.size();
    auto const modes = std::size_t(n) * n * (n / 2 + 1);
    double const h = length / n;
    constexpr double pi = std::numbers::pi;
    std::vector<double> phi(size), symbol(n);
    std::unique_ptr<fftw_complex[], decltype(&fftw_free)> spectrum(
        fftw_alloc_complex(modes), fftw_free);
    if (!spectrum)
        throw std::bad_alloc();
    using Plan = std::unique_ptr<fftw_plan_s, decltype(&fftw_destroy_plan)>;
    Plan forward(fftw_plan_dft_r2c_3d(n, n, n, phi.data(), spectrum.get(), FFTW_ESTIMATE),
        fftw_destroy_plan);
    Plan inverse(fftw_plan_dft_c2r_3d(n, n, n, spectrum.get(), phi.data(), FFTW_ESTIMATE),
        fftw_destroy_plan);
    if (!forward || !inverse)
        throw std::runtime_error("FFTW plan creation");
    double cost = 0;
    for (auto plan : {forward.get(), inverse.get()}) {
        double add, mul, fma;
        fftw_flops(plan, &add, &mul, &fma);
        cost += add + mul + 2 * fma;
    }
    for (int i = 0; i < n; ++i) {
        double const s = std::sin(pi * i / n);
        symbol[i] = 4 * s * s * (1 + s * s / 3);
    }
    double const mean = double(std::accumulate(p.rho.begin(), p.rho.end(), 0.L) / size);
    for (std::size_t i = 0; i < size; ++i)
        phi[i] = p.rho[i] - mean;
    fftw_execute(forward.get());
    std::size_t index = 0;
    for (double a : symbol)
        for (double b : symbol)
            for (int c = 0; c <= n / 2; ++c) {
                double const scale =
                    index == 0 ? 0. : -4 * pi * G * h * h / (size * (a + b + symbol[c]));
                spectrum[index][0] *= scale;
                spectrum[index++][1] *= scale;
            }
    fftw_execute(inverse.get());

    gravity::Solver mg(n, length,
        {.boundary = Boundary::periodic,
            .order = 4,
            .gravitationalConstant = G,
            .tolerance = 1.e-10});
    auto const stats = mg.solve(p.rho);
    Error potential, force, residual, wavePhi, waveG;
    p.each([&](int i, int j, int k) {
        auto const cell = (i * n + j) * n + k;
        auto const g = mg.acceleration(i, j, k);
        auto const exact = p.exact(i, j, k);
        potential.add(phi[cell], mg.potential(i, j, k));
        if (!noise)
            wavePhi.add(phi[cell], exact.potential);
        double laplace = 0;
        for (int d = 0; d < 3; ++d) {
            auto const at = [&](int shift) {
                std::array<int, 3> x{i, j, k};
                x[d] = (x[d] + n + shift) % n;
                return phi[(x[0] * n + x[1]) * n + x[2]];
            };
            double const a = (8 * (at(-1) - at(1)) - (at(-2) - at(2))) / (12 * h);
            force.add(a, g[d]);
            if (!noise)
                waveG.add(a, exact.acceleration[d]);
            laplace += 16 * (at(-1) + at(1)) - (at(-2) + at(2)) - 30 * phi[cell];
        }
        residual.add(laplace / (12 * h * h), 4 * pi * G * (p.rho[cell] - mean));
    });
    if (stats.final.relativeResidual > 1.e-10 || potential.relative() > 1.e-8 ||
        force.relative() > 1.e-8 || residual.relative() > 1.e-10)
        throw std::runtime_error("Discrete periodic control disagrees with MG4");
    std::printf("fft,%s,%d,%zu,%.0f,%.9g,%.9g,%.9g,%.9g,%.9g\n", noise ? "random" : "wave", n,
        modes, cost, residual.relative(), potential.relative(), force.relative(),
        noise ? 0 : wavePhi.relative(), noise ? 0 : waveG.relative());
}
}    // namespace

int main() {
    for (int n : {32, 64})
        for (bool noise : {false, true})
            check(n, noise);
}
