#pragma once

#include <array>
#include <complex>
#include <span>

namespace manufactured {

// Replace [point][field] samples at x = j/points on the unit circle with d/dx.
// Call serially from an HPX task, with no other active FFTW plans.
void differentiate(std::span<double> data, int points);
void checkDerivative();

// Normalized complex coefficients, in FFT order on the 3^3 sampling lattice.
std::array<std::complex<double>, 27> spectrum(std::array<double, 27> const& samples);

}    // namespace manufactured
