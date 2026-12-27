#pragma once

#include <cmath>

namespace fld::detail {

// D/(c_hat h) = lambda(R)/tau, tau = chi h. Evaluate the rational
// Levermore-Pomraning approximation with ratios <= 1. In particular,
// never divide by chi to form R in a transparent cell.
#ifdef __CUDACC__
__host__ __device__
#endif
inline double diffusivity(double energy, double jump, double tau) {
    double const optical = tau * energy;
    if (optical > 0 && jump <= optical) {
        double const r = jump / optical;
        return ((2 + r) / std::fma(r, 3 + r, 6.)) / tau;
    }
    if (jump > 0) {
        double const x = optical / jump;
        double const denominator = std::fma(x, std::fma(6., x, 3.), 1.);
        return (energy / jump) * (std::fma(2., x, 1.) / denominator);
    }
    // A dark face or a flat vacuum has no preferred flux direction.
    // h/2 is the largest free path safe for any new nonnegative pair.
    return tau > 2. / 3 ? (1. / 3) / tau : .5;
}

}    // namespace fld::detail
