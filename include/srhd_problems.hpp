// Relativistic initial conditions on the same periodic unit square as Euler.
#pragma once

#include <array>
#include <cmath>

#include "hydro_problems.hpp"
#include "srhd_state.hpp"

namespace problems {

using RelativisticGas = SRHDState<double, 2>;

inline RelativisticGas srhdSod(std::array<double, 2> const &x) {
    bool const high = x[0] < 0.25 || x[0] > 0.75;
    return RelativisticGas::fromPrimitive(high ? 1.0 : 0.125, {0, 0}, high ? 1.0 : 0.1);
}

inline RelativisticGas srhdSedov(std::array<double, 2> const &x, int width) {
    double const deposit = sedovCenter(x, width) ? 0.25 * width * width : 0.0;
    return RelativisticGas::fromPrimitive(1, {0, 0},
        1e-4 + (RelativisticGas::adiabaticIndex() - 1) * deposit);
}

inline RelativisticGas srhdKelvinHelmholtz(std::array<double, 2> const &x) {
    return kelvinHelmholtzProfile(x, [](double rho, double vx, double vy, double p) {
        return RelativisticGas::fromPrimitive(rho, {vx, vy}, p);
    });
}

inline RelativisticGas srhdGresho(std::array<double, 2> const &x) {
    // Newtonian Gresho peaks at light speed. Prescribe proper velocity
    // W v = sqrt(a) v_N instead, with a = (gamma-1)/gamma and rho = 1.
    // Then r p' = (1+p/a)|W v|^2 gives d log(p+a) = d p_N.
    return greshoProfile(x, [](double rho, double vx, double vy, double p) {
        double const gamma = RelativisticGas::adiabaticIndex();
        double const a = (gamma - 1) / gamma;
        double const scale = std::sqrt(a / (1 + a * (vx * vx + vy * vy)));
        double const pressure = 5 + (5 + a) * std::expm1(p - 5);
        return RelativisticGas::fromPrimitive(rho, {scale * vx, scale * vy}, pressure);
    });
}

}    // namespace problems
