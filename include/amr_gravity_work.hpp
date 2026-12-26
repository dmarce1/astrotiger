// Conservative gravitational work at synchronized endpoints.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace amr::gravity_work {

// The mean can donate this much energy without exhausting the thermal
// energy anywhere in the polynomial. Bound the fluctuations in the
// mean-velocity frame so a uniform boost does not consume the reserve.
// Each product of Legendre polynomials has absolute value at most one.
inline double reserve(auto const &u, size_t i) {
    double const rho = u[3][0][i];
    if (!(rho > 0)) {
        return 0;
    }
    std::array<double, 3> v, fluctuation{};
    double speed2 = 0;
    for (int d = 0; d < 3; ++d) {
        v[d] = u[d][0][i] / rho;
        speed2 += v[d] * v[d];
    }
    double lower = rho;
    double thermal = u[4][0][i] - 0.5 * rho * speed2;
    for (size_t m = 1; m < u[3].size(); ++m) {
        double const r = u[3][m][i];
        lower -= std::abs(r);
        double e = u[4][m][i] + 0.5 * speed2 * r;
        for (int d = 0; d < 3; ++d) {
            double const p = u[d][m][i];
            e -= v[d] * p;
            fluctuation[d] += std::abs(p - v[d] * r);
        }
        thermal -= std::abs(e);
    }
    if (!(lower > 0 && thermal > 0)) {
        return 0;
    }
    double kinetic = 0;
    for (double p : fluctuation) {
        kinetic += p * p;
    }
    // Leave room for cancellation when converting back to lab energy.
    return std::max(0., thermal - 0.5 * kinetic / lower -
        32 * std::numeric_limits<double>::epsilon() * u[4][0][i]);
}

// All terms use the physical box volume as denominator. At fixed layout
// -delta W = -<phi_mid, delta rho> for a reciprocal solve. Summation by
// parts gives the accepted mass flux times the potential drop, summed over
// faces, including every fine step and reflux. Use W itself so the identity
// also accounts for Poisson residuals, changed grids and particle clouds.
struct Budget {
    long double supplied = 0;
    long double available = 0;

    std::array<double, 2> pack() const {
        return {double(supplied), double(available)};
    }

    // Return the coefficients of the heat and mass weights. A cold flow
    // with no certified reserve can still absorb positive work.
    static std::array<double, 2> correction(double oldBinding, double newBinding,
        std::array<double, 2> sums, double meanDensity) {
        auto const [delivered, heat] = sums;
        double const missing = (oldBinding - newBinding) - delivered;
        if (missing == 0) {
            return {};
        }
        if (heat > 0 && missing > -heat) {
            return {missing / heat, 0};
        }
        if (missing > 0 && meanDensity > 0) {
            return {0, missing / meanDensity};
        }
        throw std::domain_error("Insufficient resolved heat for conservative gravitational work");
    }
};

}    // namespace amr::gravity_work
