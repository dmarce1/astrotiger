// Offline checks of the reconstructed Q3 tilted Sod solution after every full step.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

#include "nodal_simd.hpp"
#include "nodal_sod.hpp"
#include "sod_shock_tube.hpp"

namespace {

constexpr int cells = 64;
constexpr int n = 4;
constexpr int samples = 12;
constexpr double endTime = 0.06;
using Solver = nodal::SimdHydro<2, n>;
using State = Solver::State;
using Gauss = DgNodal<double, 1, samples, Quadrature::gaussLegendre>;

constexpr auto basis = [] {
    constexpr auto x = Solver::DG::nodes;
    std::array<std::array<double, n>, samples> weights{};
    for (int j = 0; j < samples; ++j) {
        for (int i = 0; i < n; ++i) {
            double w = 1;
            for (int k = 0; k < n; ++k) {
                if (k != i) {
                    w *= (Gauss::nodes[j] - x[k]) / (x[i] - x[k]);
                }
            }
            weights[j][i] = w;
        }
    }
    return weights;
}();

struct Minima {
    double rho = std::numeric_limits<double>::infinity();
    double pressure = std::numeric_limits<double>::infinity();
    double tau = std::numeric_limits<double>::infinity();
    void include(Minima const &m) {
        rho = std::min(rho, m.rho);
        pressure = std::min(pressure, m.pressure);
        tau = std::min(tau, m.tau);
    }
};

struct Check {
    long double rhoError = 0, pressureError = 0;
    Minima initial, history, final;
    int firstFailure = -1;

    template <bool last>
    void sample(auto const &grid, int step) {
        static SodSolver const exact(1, 0, 1, 0.125, 0, 0.1, State::kGamma);
        Minima m;
        for (int a = 0; a < cells; ++a) {
            for (int b = 0; b < cells; ++b) {
                std::array<std::array<State, n>, n> values;
                for (int i = 0; i < n; ++i) {
                    for (int j = 0; j < n; ++j) {
                        values[i][j] = grid.state()[(a * n + i) * cells * n + b * n + j];
                    }
                }
                for (int i = 0; i < samples; ++i) {
                    std::array<State, n> row{};
                    for (int k = 0; k < n; ++k) {
                        for (int l = 0; l < n; ++l) {
                            row[l] += basis[i][k] * values[k][l];
                        }
                    }
                    for (int j = 0; j < samples; ++j) {
                        State u;
                        for (int k = 0; k < n; ++k) {
                            u += basis[j][k] * row[k];
                        }
                        double const rho = u.getDensity();
                        double const p = State::kGammaMinusOne * u.energyResidual(1 / rho);
                        double const tau = u.getTau();
                        if (!(std::isfinite(rho) && std::isfinite(p) && std::isfinite(tau))) {
                            throw std::domain_error("Nonfinite sample");
                        }
                        m.rho = std::min(m.rho, rho);
                        m.pressure = std::min(m.pressure, p);
                        m.tau = std::min(m.tau, tau);
                        if constexpr (last) {
                            double x =
                                (a + b + 1 + 0.5 * (Gauss::nodes[i] + Gauss::nodes[j])) / cells;
                            x -= std::floor(x);
                            auto const [r, v, pressure] =
                                exact((std::min(x, 1 - x) - 0.25) / std::sqrt(2.0), endTime);
                            double const w =
                                0.25 * Gauss::weights[i] * Gauss::weights[j] / (cells * cells);
                            rhoError += w * std::abs(rho - r);
                            pressureError += w * std::abs(p - pressure);
                        }
                    }
                }
            }
        }
        if (step == 0) {
            initial = m;
        } else {
            history.include(m);
            if (firstFailure == -1 && !(m.rho > 0 && m.pressure > 0 && m.tau > 0)) {
                firstFailure = step;
            }
        }
        if constexpr (last) {
            final = m;
        }
    }
};

template <RiemannSolver internal>
void run(char **argv) {
    double const cfl = std::stod(argv[2]);
    double const first = std::stod(argv[3]);
    nodal::SimdHydro<2, n, internal> grid(cells, RiemannSolver::hllc,
        std::string_view(argv[1]) == "ader" ? nodal::Integrator::ader :
                                              nodal::Integrator::ssprk104);
    auto const hi = initSodShockTube<double, 2>({0.0});
    auto const lo = initSodShockTube<double, 2>({0.5});
    grid.initialize([&](auto const &, size_t i) {
        return hi + nodal::lowFraction<2, n>(i, cells) * (lo - hi);
    });
    Check check;
    check.sample<false>(grid, 0);
    int steps = 0;
    double time = 0;
    while (time < endTime) {
        time += grid.advance(endTime - time, steps == 0 ? first : cfl);
        ++steps;
        if (time < endTime) {
            check.sample<false>(grid, steps);
        } else {
            check.sample<true>(grid, steps);
        }
    }
    std::cout
        << "integrator,cfl,first_cfl,steps,predictor_fallbacks,initial_rho,initial_p,initial_tau,"
           "min_rho,min_p,min_tau,final_min_rho,final_min_p,final_min_tau,first_nonpositive_step,"
           "gauss_rho_L1,gauss_p_L1\n"
        << std::setprecision(12) << argv[1] << ',' << cfl << ',' << first << ',' << steps << ','
        << grid.statistics().predictorFallbacks;
    for (auto const &m : {check.initial, check.history, check.final}) {
        std::cout << ',' << m.rho << ',' << m.pressure << ',' << m.tau;
    }
    std::cout << ',' << check.firstFailure << ',' << check.rhoError << ',' << check.pressureError
              << '\n';
}

}    // namespace

int main(int argc, char **argv) {
    std::string_view const name = argc == 4 ? argv[1] : "";
    if (name == "rk10_all_hllc") {
        run<RiemannSolver::hllc>(argv);
    } else if (name == "rk10" || name == "ader") {
        run<RiemannSolver::llf>(argv);
    } else {
        std::cerr << "Usage: nodal_ader_samples ader|rk10|rk10_all_hllc cfl first_cfl\n";
        return 1;
    }
}
