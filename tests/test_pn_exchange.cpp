#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "constants.hpp"
#include "dg/dg_matrices.hpp"
#include "pn_exchange.hpp"

namespace {

constexpr double gammaGas = 5. / 3, heat = .01, equilibrium = .001;

// Reconstruct the intensity from the *updated* moments and independently
// integrate Jiang (2021), eqs. 2-8. This checks the implicit stage residual,
// the conserved gas response, the P_N truncation and the boosted emission.
void checkStage(int n, double velocity, double dt, double ratio, Opacities opacity) {
    auto const c = getCodeConstants();
    constexpr double rho = 1.25;
    double const mu = std::pow(equilibrium / c.aR, .25) * c.kB / ((gammaGas - 1) * c.amu * heat);
    std::array<double, 4> gas{rho * velocity, 0, 0, rho * (heat + .5 * velocity * velocity)};
    std::vector<double> u(n + 1), rate(n + 1);
    u[0] = .002;
    for (int l = 1; l <= n; ++l) {
        u[l] = .1 * u[l - 1];
    }
    radiation::pnStageRate(u, rate, gas, rho, mu, opacity, gammaGas, dt, ratio);
    for (int l = 0; l <= n; ++l) {
        u[l] += dt * rate[l];
    }
    if (n > 0) {
        gas[0] -= ratio * dt * rate[1] / c.c;
    }
    gas[3] -= ratio * dt * rate[0];
    double const b = gas[0] / (rho * c.c);
    double const thermal = gas[3] / rho - .5 * b * b * c.c * c.c;
    if (!(thermal > 0 && u[0] > 0 && std::abs(b) < 1)) {
        throw std::runtime_error("Invalid P_N material stage");
    }
    double const B = equilibrium * std::pow(thermal / heat, 4);
    constexpr int count = 24;
    using Rule = dg_detail::Rule<count, Quadrature::gaussLegendre>;
    std::array<double, count> intensity{}, doppler{};
    double J = 0;
    for (int i = 0; i < count; ++i) {
        double const x = Rule::nodes[i];
        doppler[i] = (1 - x * b) / std::sqrt(1 - b * b);
        for (int l = 0; l <= n; ++l) {
            intensity[i] += (2 * l + 1) * u[l] * std::legendre(l, x);
        }
        J += .5 * Rule::weights[i] * doppler[i] * doppler[i] * intensity[i];
    }
    double const A = opacity.kappa * B + (opacity.chi - opacity.kappa) * J;
    for (int l = 0; l <= n; ++l) {
        double expected = 0;
        for (int i = 0; i < count; ++i) {
            double const d = doppler[i];
            double const source = A / (d * d * d) - opacity.chi * d * intensity[i];
            double const p = std::legendre(l, double(Rule::nodes[i]));
            expected += .5 * Rule::weights[i] * source * p;
        }
        if (!(std::abs(rate[l] * ratio / c.c - expected) < 3.e-14)) {
            std::fprintf(stderr,
                "P%d l=%d velocity=%g dt=%g R=%g got=%.17g expected=%.17g\n", n, l, velocity,
                dt, ratio, rate[l] * ratio / c.c, expected);
            throw std::runtime_error("P_N stage disagrees with directional gray exchange");
        }
    }
}

void checkScattering() {
    // The tiny shear is below an ulp of E. Stationary pure scattering
    // leaves E invariant and damps each nonzero mode independently.
    std::array<double, 5> const u{1.e-3, 0, 0x1p-80, -0x1p-90, 0x1p-70};
    std::array<double, 5> rate;
    double const c = getCodeConstants().c;
    for (double const chi : {0., 1., 1.e12}) {
        radiation::pnStageRate(u, rate, {0, 0, 0, heat}, 1, 1, {0, chi, chi}, gammaGas, 1, 4);
        double const expected = -c * chi / (4 + c * chi);
        if (rate[0] != 0 || rate[1] != 0) {
            throw std::runtime_error("P_N stationary scattering changed energy or momentum");
        }
        for (int l = 2; l <= 4; ++l) {
            if (!(std::abs(rate[l] / u[l] - expected) < 1.e-14)) {
                throw std::runtime_error("Incorrect P_N stiff scattering rate");
            }
        }
    }
}

}    // namespace

int main() {
    checkScattering();
    for (double const ratio : {1., 4.}) {
        for (double const dt : {0., 1.e-20, .25}) {
            checkStage(0, 0., dt, ratio, {3, 7, 4});
            checkStage(0, 0., dt, ratio, {0, 35, 35});
        }
    }
    std::array<double, 2> const u{.001, 0};
    std::array<double, 2> output{};
    try {
        radiation::pnStageRate(u, output, {0, .1, 0, heat}, 1, 1, {0, 1, 1}, gammaGas, 1, 1);
        throw std::runtime_error("P_N slab accepted transverse material velocity");
    } catch (std::invalid_argument const&) {
    }
    for (int const n : {1, 2, 3, 4, 12}) {
        for (double const ratio : {1., 4.}) {
            for (double const dt : {0., 1.e-20, .25}) {
                checkStage(n, .025, dt, ratio, {3, 7, 4});
                checkStage(n, -.35, dt, ratio, {0, 35, 35});
                checkStage(n, .1, dt, ratio, {7, 4, 0});
            }
        }
    }
}
