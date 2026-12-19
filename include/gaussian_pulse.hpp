#pragma once

#include <array>

namespace problems {

// Unit-periodic P1 pulse with c = 1 and zero initial flux.
struct GaussianPulse {
    static double energy(double x);
    static std::array<double, 2> exact(double x, double t);

    // Reuse the same Fourier amplitudes for all samples at time t.
    explicit GaussianPulse(double t, double dx = 0);
    // Return {E, F} at x, averaged over x ± dx/2 when dx > 0.
    std::array<double, 2> operator()(double x) const;

private:
    // The first omitted Gaussian coefficient is below 3e-19.
    static constexpr int kModes = 28;
    std::array<double, kModes> cosine_, sine_;
};

}    // namespace problems
