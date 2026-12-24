// Compare density bounds with identical Q3 space and time discretizations.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <utility>

#include "nodal_simd.hpp"
#include "nodal_sod.hpp"
#include "sod_shock_tube.hpp"

namespace {

using nodal::DensityBounds;
using nodal::Integrator;
using nodal::SimdHydro;

template <typename Solver>
void report(Solver const &grid, typename Solver::State const &initial, auto exact,
    std::string_view problem, std::string_view bounds, int cells, double cfl, int steps) {
    double l1 = 0, linf = 0, pressure = 0, drift = 0;
    double minRho = grid.state().front().getDensity(), maxRho = minRho;
    double minP = grid.state().front().getPressure();
    grid.visit([&](size_t i, auto const &x, double w) {
        auto const [rho, p] = exact(x);
        auto const u = grid.state()[i];
        double const error = std::abs(u.getDensity() - rho);
        l1 += w * error;
        linf = std::max(linf, error);
        pressure += w * std::abs(u.getPressure() - p);
        minRho = std::min(minRho, u.getDensity());
        maxRho = std::max(maxRho, u.getDensity());
        minP = std::min(minP, u.getPressure());
    });
    for (double const change : grid.integral() - initial) {
        drift = std::max(drift, std::abs(change));
    }
    auto const &s = grid.statistics();
    std::cout << problem << ',' << bounds << ',' << cells << ',' << cfl << ',' << steps << ',' << l1
              << ',' << linf << ',' << pressure << ',' << minRho << ',' << maxRho << ',' << minP
              << ',' << drift << ',' << s.limited << ',' << s.interfaces << ','
              << s.fvWeight / s.interfaces << ',' << s.rescales << ',' << s.minDensity << ','
              << s.minPressure << ',' << s.minTau << ',' << s.minPredictorPressure << '\n';
}

template <DensityBounds policy>
void wave(int cells, std::string_view name, bool shifted, bool largeStep) {
    using Grid = SimdHydro<1, 4, policy>;
    using State = typename Grid::State;
    Grid grid(cells, RiemannSolver::hllc, Integrator::ssprk104);
    auto const exact = [shifted](auto const &x) {
        double const phase = x[0] - (shifted ? 0.137 : 0.0);
        return std::pair{1 + 0.2 * std::sin(2 * std::numbers::pi * phase), 1.0};
    };
    grid.initialize([&](auto const &x, size_t) {
        auto const [rho, p] = exact(x);
        State u;
        u.setDensity(rho);
        u.setMomentum(0, rho);
        double const internal = State::kInverseGammaMinusOne * p;
        u.setEnergy(internal + 0.5 * rho);
        u.setTau(State::entropyTracer(internal));
        return u;
    });
    auto const initial = grid.integral();
    // One full period. Fix dt/h across refinements and across limiters.
    double const dt = (largeStep ? 0.375 : 0.25) / cells;
    int steps = 0;
    for (double time = 0; time < 1; ++steps) {
        double const requested = std::min(dt, 1 - time);
        double const taken = grid.advance(requested, 1.2 / 6);
        if (taken != requested) {
            throw std::runtime_error("Wave step changed");
        }
        time += taken;
    }
    auto const problem =
        largeStep ? (shifted ? "large_shifted" : "large") : (shifted ? "shifted" : "wave");
    report(grid, initial, exact, problem, name, cells, 1.2, steps);
}

template <DensityBounds policy>
void tilted(int cells, std::string_view name, double cfl) {
    using Grid = SimdHydro<2, 4, policy>;
    Grid grid(cells, RiemannSolver::hllc, Integrator::ssprk104);
    auto const left = initSodShockTube<double, 2>({0.0});
    auto const right = initSodShockTube<double, 2>({0.5});
    grid.initialize([&](auto const &, size_t i) {
        return left + nodal::lowFraction<2, 4>(i, cells) * (right - left);
    });
    auto const initial = grid.integral();
    int steps = 0;
    double time = 0;
    while (time < 0.06) {
        time += grid.advance(0.06 - time, (steps == 0 ? 3.0 / 7 : cfl) / 6);
        ++steps;
    }
    SodSolver const exact(1, 0, 1, 0.125, 0, 0.1, Grid::State::kGamma);
    report(
        grid, initial,
        [&](auto const &x) {
            double phase = x[0] + x[1];
            phase -= std::floor(phase);
            auto const [rho, v, p] =
                exact((std::min(phase, 1 - phase) - 0.25) / std::sqrt(2.0), time);
            return std::pair{rho, p};
        },
        "sod", name, cells, cfl, steps);
}

template <DensityBounds policy>
void run(std::string_view name) {
    for (bool shifted : {false, true}) {
        for (int cells : {16, 32, 64, 128, 256}) {
            wave<policy>(cells, name, shifted, false);
            wave<policy>(cells, name, shifted, true);
        }
    }
    for (double cfl : {1.2, 6.0 / 7}) {
        tilted<policy>(64, name, cfl);
    }
}

}    // namespace

int main() {
    std::cout << std::setprecision(13)
              << "problem,bounds,cells,cfl_cap,steps,rho_L1,rho_Linf,p_L1,min_rho,max_rho,min_p,"
                 "max_drift,limited,interfaces,mean_fv_weight,rescales,stage_min_rho,"
                 "stage_min_raw_p,stage_min_tau,min_predictor_raw_p\n";
    run<DensityBounds::sensor>("sensor");
    run<DensityBounds::strict>("strict");
    run<DensityBounds::relaxed>("relaxed");
    run<DensityBounds::curvature>("curvature");
    run<DensityBounds::cubic>("cubic");
}
