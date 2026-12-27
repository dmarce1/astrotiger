#pragma once

#include <span>

namespace manufactured {

// Replace [point][field] samples at x = j/points on the unit circle with d/dx.
// Call serially from an HPX task, with no other active FFTW plans.
void differentiate(std::span<double> data, int points);
void checkDerivative();

}    // namespace manufactured
