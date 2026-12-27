// Validate periodic symbols on broad spectra and a mixed-axis analytic mode.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <random>
#include <stdexcept>

#include "../periodic_fft.hpp"

int main() {
    using namespace gravity_benchmark;
    std::mt19937 gen(417);
    for (int n : {8, 16, 32, 64}) {
        Problem p(n, true);
        for (double& x : p.rho)
            x = 1. + double(gen()) / gen.max();
        for (int order : {2, 4}) {
            gravity::Solver mg(n, length,
                {.boundary = Boundary::periodic,
                    .order = order,
                    .gravitationalConstant = G,
                    .tolerance = 1.e-10});
            PeriodicFft fft(n, order);
            auto const stats = mg.solve(p.rho);
            fft.solve(p.rho);
            Error phi, g;
            p.each([&](int i, int j, int k) {
                phi.add(fft.potential(i, j, k), mg.potential(i, j, k));
                auto const a = fft.acceleration(i, j, k);
                auto const b = mg.acceleration(i, j, k);
                for (int d = 0; d < 3; ++d)
                    g.add(a[d], b[d]);
            });
            std::printf("N=%d FD%d phi=%g g=%g\n", n, order, phi.relative(), g.relative());
            if (stats.final.relativeResidual > 1.e-10 || phi.relative() > 1.e-8 ||
                g.relative() > 1.e-8)
                throw std::runtime_error("FFT disagrees with discrete multigrid");
        }
        PeriodicFft fft(n, 0);
        double const step = 2 * std::numbers::pi / n;
        double const wave = 2 * std::numbers::pi / length;
        double const scale = -4 * std::numbers::pi * G / (5 * wave * wave);
        auto const phase = [=](int i, int k) { return step * (2 * i - k); };
        p.each([&](int i, int j, int k) {
            p.rho[(i * n + j) * n + k] = 3 + std::cos(phase(i, k));
        });
        for (int repeat = 0; repeat < 2; ++repeat) {
            fft.solve(p.rho);
            p.each([&](int i, int j, int k) {
                double const exact = scale * std::cos(phase(i, k));
                if (std::abs(fft.potential(i, j, k) - exact) > 1.e-12)
                    throw std::runtime_error("Unexpected spectral potential");
                auto const accel = fft.acceleration(i, j, k);
                for (int d = 0; d < 3; ++d) {
                    double const x = (d == 0 ? 2 : d == 1 ? 0 : -1) * step;
                    double const symbol =
                        (45 * std::sin(x) - 9 * std::sin(2 * x) + std::sin(3 * x)) / 30;
                    double const g = scale * std::sin(phase(i, k)) * symbol * n / length;
                    if (std::abs(accel[d] - g) > 1.e-11)
                        throw std::runtime_error("Unexpected sixth-order acceleration");
                }
            });
            std::fill(p.rho.begin(), p.rho.end(), 7.);
            fft.solve(p.rho);
            p.each([&](int i, int j, int k) {
                if (fft.potential(i, j, k) != 0)
                    throw std::runtime_error("Nonzero uniform potential");
                p.rho[(i * n + j) * n + k] = 3 + std::cos(phase(i, k));
            });
        }
    }
}
