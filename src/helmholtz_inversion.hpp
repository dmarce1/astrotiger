#pragma once

#include <algorithm>
#include <cmath>

#include <helmholtz/device.hpp>

#include "physical_constants.hpp"

namespace stellar_eos {

// A short Newton iteration suffices in the smooth, weakly coupled regime.
// The separate ideal-particle and photon estimates only seed the iteration.
// Keep the library's bracket, Coulomb branch search and noise handling for
// difficult states. The answer must never depend on the previous cell.
HELMHOLTZ_HD inline bool solve(helmholtz::TableView const& table, double rho, double target,
    helmholtz::Variable variable, double& t, helmholtz::Result& result,
    helmholtz::Composition plasma) {
    using namespace helmholtz;
    constexpr double gasConstant = PhysicalConstants::gasConstant<double>(), radiationConstant = PhysicalConstants::radiationConstant<double>();
    bool const energy = variable == Variable::energy;
    double const specific = energy ? target : target / rho;
    // mu = abar / (1 + zbar). Keep the fixed-composition operation order.
    double const ideal =
        specific * plasma.abar / ((energy ? 1.5 : 1.0) * gasConstant * (1 + plasma.zbar));
    double const radiation =
        std::sqrt(std::sqrt((energy ? rho * target : 3.0 * target) / radiationConstant));
    t = std::min(ideal, radiation);
    for (int i = 0; i < 8; ++i) {
        if (evaluate(table, {t, rho, plasma.abar, plasma.zbar}, result) != Status::success ||
            result.coulomb_suppressed || result.plasma_coupling >= 1) {
            break;
        }
        auto const& q = energy ? result.total.energy : result.total.pressure;
        if (!(q.d_temperature > 0)) {
            break;
        }
        double const residual = q.value - target;
        double const step = residual / q.d_temperature;
        if (std::abs(residual) <= 1e-13 * target && std::abs(step) <= 1e-12 * t) {
            return true;
        }
        t -= step;
    }
    return temperature(table, rho, target, {plasma.abar, plasma.zbar}, variable, Component::total, t) ==
        Status::success &&
        evaluate(table, {t, rho, plasma.abar, plasma.zbar}, result) == Status::success;
}

}    // namespace stellar_eos
