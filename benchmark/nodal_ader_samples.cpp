// Offline checks of the reconstructed Q3 tilted Sod solution after every full step.
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>

#include "nodal_samples.hpp"
#include "nodal_sod.hpp"

namespace {
template <RiemannSolver internal>
void run(char **argv) {
    using namespace nodal::samples;
    double const cfl = std::stod(argv[2]);
    double const first = std::stod(argv[3]);
    nodal::SimdHydro<2, n, nodal::DensityBounds::sensor, internal> grid(cells, RiemannSolver::hllc,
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
