// Periodic Sod tube, axis aligned in 1D or tilted by 45 degrees in 2D.
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <system_error>

#include "nodal_simd.hpp"
#include "nodal_sod.hpp"
#include "sod_shock_tube.hpp"

namespace {

template <typename T>
T number(std::string_view arg) {
    T value;
    auto const end = arg.data() + arg.size();
    auto const result = std::from_chars(arg.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end) {
        throw std::invalid_argument("Invalid numeric argument");
    }
    return value;
}

template <int D, int N, typename Solver>
void run(
    Solver &grid, int cells, std::string_view name, double finalTime, double cfl, double firstCfl) {
    using State = typename Solver::State;
    auto const left = initSodShockTube<double, D>({0.0});
    auto const right = initSodShockTube<double, D>({0.5});
    grid.initialize([&](auto const &, size_t i) {
        return left + nodal::lowFraction<D, N>(i, cells) * (right - left);
    });
    auto const initial = grid.integral();
    int steps = 0;
    double time = 0;
    auto const start = std::chrono::steady_clock::now();
    try {
        while (time < finalTime) {
            time += grid.advance(finalTime - time, steps == 0 ? firstCfl : cfl);
            ++steps;
        }
    } catch (std::exception const &) {
        std::cerr << name << " failed after " << steps << " accepted steps at t=" << time << ". ";
        throw;
    }
    double const seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    SodSolver const exact(1, 0, 1, 0.125, 0, 0.1, State::kGamma);
    double densityError = 0, pressureError = 0;
    double minPressure = grid.state().front().getPressure();
    double minDensity = grid.state().front().getDensity();
    grid.visit([&](size_t i, auto const &x, double weight) {
        double phase = 0;
        for (auto const coordinate : x) {
            phase += coordinate;
        }
        phase -= std::floor(phase);
        auto const [rho, velocity, p] =
            exact((std::min(phase, 1 - phase) - 0.25) / std::sqrt(double(D)), time);
        auto const &u = grid.state()[i];
        densityError += weight * std::abs(u.getDensity() - rho);
        pressureError += weight * std::abs(u.getPressure() - p);
        minPressure = std::min(minPressure, u.getPressure());
        minDensity = std::min(minDensity, u.getDensity());
    });
    double drift = 0;
    for (double const change : grid.integral() - initial) {
        drift = std::max(drift, std::abs(change));
    }
    auto const &stats = grid.statistics();
    double const blend = stats.interfaces ? stats.fvWeight / stats.interfaces : 0;
    std::cout << "dimensions,nodes,cells,method,time,cfl,steps,seconds,rho_L1,p_L1,min_rho,min_p,"
                 "max_drift,internal_faces,limited_faces,mean_fv_weight,"
                 "stage_min_rho,stage_min_raw_p,stage_min_tau,element_rescales,min_predictor_raw_p,"
                 "first_cfl,predictor_fallbacks\n"
              << std::setprecision(10) << D << ',' << N << ',' << cells << ',' << name << ','
              << time << ',' << cfl << ',' << steps << ',' << seconds << ',' << densityError << ','
              << pressureError << ',' << minDensity << ',' << minPressure << ',' << drift << ','
              << stats.interfaces << ',' << stats.limited << ',' << blend;
    if (name.starts_with("fct")) {
        std::cout << ',' << stats.minDensity << ',' << stats.minPressure << ',' << stats.minTau
                  << ',' << stats.rescales << ',' << stats.minPredictorPressure;
    } else {
        std::cout << ",,,,,";
    }
    std::cout << ',' << firstCfl << ',' << stats.predictorFallbacks << '\n';
}

}    // namespace

int main(int argc, char **argv) try {
    int const nodes = argc > 1 ? number<int>(argv[1]) : 4;
    int const cells = argc > 2 ? number<int>(argv[2]) : 32;
    std::string_view const name = argc > 3 ? argv[3] : "limited";
    int const dimensions = argc > 4 ? number<int>(argv[4]) : 2;
    double const time = argc > 5 ? number<double>(argv[5]) : 0.06;
    double const cfl = argc > 6 ? number<double>(argv[6]) :
        name.starts_with("fct") ? 0.5 / (2.0 * nodes - 1) :
                                  0.8;
    double const firstCfl = argc > 7 ? number<double>(argv[7]) : cfl;
    bool const simd = name == "fct_simd" || name == "fct_simd_hllc" || name == "fct_simd_rk10" ||
        name == "fct_simd_hllc_rk10" || name == "fct_simd_ader" || name == "fct_simd_hllc_ader" ||
        name == "fct_simd_all_hllc_rk10";
    if (argc > 8 || !(firstCfl > 0 && firstCfl <= 1) || nodes < 1 || nodes > 4 || dimensions < 1 ||
        dimensions > 2 || cells < 1 || !(time > 0 && time <= 0.08) || !(cfl > 0 && cfl <= 1) ||
        (name != "limited" && name != "sensor" && name != "dg" && name != "fv" && name != "fct" &&
            !simd)) {
        throw std::invalid_argument("Invalid parameters");
    }
    auto const method = name == "limited" ? nodal::Method::limited :
        name == "sensor"                  ? nodal::Method::sensor :
        name == "fct"                     ? nodal::Method::fct :
        name == "fv"                      ? nodal::Method::fv :
                                            nodal::Method::dg;
    auto const solve = [&]<int D, int N>() {
        if (simd) {
            auto const flux = name.contains("hllc") ? RiemannSolver::hllc : RiemannSolver::llf;
            auto const rk = name.ends_with("ader") ? nodal::Integrator::ader :
                name.ends_with("rk10")             ? nodal::Integrator::ssprk104 :
                                                     nodal::Integrator::ssprk3;
            if (name == "fct_simd_all_hllc_rk10") {
                nodal::SimdHydro<D, N, nodal::DensityBounds::sensor, RiemannSolver::hllc> grid(
                    cells, flux, rk);
                run<D, N>(grid, cells, name, time, cfl, firstCfl);
            } else {
                nodal::SimdHydro<D, N> grid(cells, flux, rk);
                run<D, N>(grid, cells, name, time, cfl, firstCfl);
            }
        } else {
            nodal::Hydro<D, N> grid(cells, method);
            run<D, N>(grid, cells, name, time, cfl, firstCfl);
        }
    };
    auto const dispatch = [&]<int N>() {
        if (dimensions == 1) {
            solve.template operator()<1, N>();
        } else {
            solve.template operator()<2, N>();
        }
    };
    switch (nodes) {
    case 1:
        dispatch.template operator()<1>();
        break;
    case 2:
        dispatch.template operator()<2>();
        break;
    case 3:
        dispatch.template operator()<3>();
        break;
    case 4:
        dispatch.template operator()<4>();
        break;
    }
    return 0;
} catch (std::invalid_argument const &error) {
    std::cerr << error.what()
              << "\nUsage: nodal_sod [nodes 1-4] [elements/axis] "
                 "[limited|sensor|fv|dg|fct|fct_simd[_hllc][_rk10|_ader]|fct_simd_all_hllc_rk10] "
                 "[dimensions 1-2] [time "
                 "(0,0.08]] [CFL (0,1]] "
                 "[first CFL (0,1]]\nFCT uses forward Euler element CFL (full step 6x for rk10). "
                 "Other methods use a subcell fraction.\n";
    return 1;
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
