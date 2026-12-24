// Full-step CFL probes, serial timings and independent interior positivity checks.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

#include "nodal_samples.hpp"
#include "nodal_sod.hpp"

namespace {

using nodal::DensityBounds;
using nodal::Integrator;
using namespace nodal::samples;

template <DensityBounds policy>
void run(double first, double target, Integrator integrator, int fvSubsteps, bool sample) {
    nodal::SimdHydro<2, n, policy> grid(cells, RiemannSolver::hllc, integrator, fvSubsteps);
    // advance() consumes an Euler substep CFL for RK10 and a full step CFL for ADER.
    double const divisor = integrator == Integrator::ader ? 1 : 6;
    auto const hi = initSodShockTube<double, 2>({0.0});
    auto const lo = initSodShockTube<double, 2>({0.5});
    grid.initialize([&](auto const &, size_t i) {
        return hi + nodal::lowFraction<2, n>(i, cells) * (lo - hi);
    });
    auto const initial = grid.integral();
    Check check;
    if (sample) {
        check.sample<false>(grid, 0);
    }
    int steps = 0;
    double time = 0;
    auto const start = std::chrono::steady_clock::now();
    while (time < endTime) {
        try {
            time += grid.advance(endTime - time, (steps == 0 ? first : target) / divisor);
        } catch (std::domain_error const &e) {
            std::cout << e.what() << ',' << steps << ',' << time << std::string(14, ',')
                      << grid.statistics().predictorFallbacks;
            if (sample) {
                std::cout << std::string(7, ',');
            }
            return;
        }
        ++steps;
        if (sample) {
            if (time < endTime) {
                check.sample<false>(grid, steps);
            } else {
                check.sample<true>(grid, steps);
            }
        }
    }
    double const seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    SodSolver const exact(1, 0, 1, 0.125, 0, 0.1, State::kGamma);
    double rhoL1 = 0, pL1 = 0, drift = 0, minP = 1, minRho = 1;
    grid.visit([&](size_t i, auto const &x, double w) {
        double phase = x[0] + x[1];
        phase -= std::floor(phase);
        auto const [rho, v, pressure] =
            exact((std::min(phase, 1 - phase) - 0.25) / std::sqrt(2.0), time);
        auto const u = grid.state()[i];
        double const p = State::kGammaMinusOne * u.energyResidual(1 / u.getDensity());
        rhoL1 += w * std::abs(u.getDensity() - rho);
        pL1 += w * std::abs(p - pressure);
        minP = std::min(minP, p);
        minRho = std::min(minRho, u.getDensity());
    });
    for (double const change : grid.integral() - initial) {
        drift = std::max(drift, std::abs(change));
    }
    auto const &s = grid.statistics();
    std::cout << "ok," << steps << ',' << time << ',';
    if (!sample) {
        std::cout << seconds;
    }
    std::cout << ',' << rhoL1 << ',' << pL1 << ',' << minRho << ',' << minP << ','
              << s.minPredictorPressure << ',' << s.minDensity << ',' << s.minPressure << ','
              << s.minTau << ',' << s.rescales << ',' << double(s.limited) / s.interfaces << ','
              << s.fvWeight / s.interfaces << ',' << drift << ',' << s.predictorFallbacks;
    if (sample) {
        std::cout << ',' << check.rhoError << ',' << check.pressureError << ',' << check.history.rho
                  << ',' << check.history.pressure << ',' << check.history.tau << ','
                  << check.final.pressure << ',' << check.firstFailure;
    }
}

}    // namespace

int main(int argc, char **argv) try {
    bool const sample = argc >= 5 && std::string_view(argv[argc - 1]) == "sample";
    int const args = argc - int(sample);
    if (args < 4 || args > 6) {
        throw std::invalid_argument(
            "Expected sensor|cubic first_full_cfl full_cfl [ader|rk10] [fv_substeps] [sample]");
    }
    std::string_view const method = args >= 5 ? argv[4] : "rk10";
    if (method != "ader" && method != "rk10") {
        throw std::invalid_argument("Expected ader or rk10");
    }
    int const fvSubsteps = args == 6 ? std::stoi(argv[5]) : 1;
    auto const integrator = method == "ader" ? Integrator::ader : Integrator::ssprk104;
    double const limit = method == "ader" ? 1 : 6;
    std::string_view const name(argv[1]);
    double const first = std::stod(argv[2]), target = std::stod(argv[3]);
    if (!(first > 0 && first <= limit && target > 0 && target <= limit)) {
        throw std::invalid_argument("Full CFL outside the integrator range");
    }
    std::cout << "integrator,bounds,fv_substeps,first_cfl,cfl,status,steps,time,seconds,rho_L1,p_"
                 "L1,final_min_rho,"
                 "final_min_p,min_fv_p,stage_min_rho,stage_min_p,stage_min_tau,rescales,"
                 "limited_fraction,fv_fraction,max_drift,predictor_fallbacks";
    if (sample) {
        std::cout << ",gauss_rho_L1,gauss_p_L1,gauss_min_rho,gauss_min_p,gauss_min_tau,"
                     "gauss_final_p,gauss_first_failure";
    }
    std::cout << '\n'
              << std::setprecision(17) << method << ',' << name << ',' << fvSubsteps << ',' << first
              << ',' << target << ',';
    if (name == "sensor") {
        run<DensityBounds::sensor>(first, target, integrator, fvSubsteps, sample);
    } else if (name == "cubic") {
        run<DensityBounds::cubic>(first, target, integrator, fvSubsteps, sample);
    } else {
        throw std::invalid_argument("Unknown density rule");
    }
    std::cout << '\n';
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
