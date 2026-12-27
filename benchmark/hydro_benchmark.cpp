// Time source-free Euler transport from the same initial state as the 3D MMS.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <hpx/hpx_init.hpp>

#include "ader.hpp"
#include "euler_state.hpp"
#include "hyper_subgrid.hpp"
#include "mms_problem.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"

namespace {

template <int order, typename Integrator>
void evolve(double finalTime, double cfl) {
    constexpr int width = 32;
    constexpr bool useAder = std::is_same_v<Integrator, Ader>;
    mms::Profile const profile;
    HyperSubgrid<double, 3, width, order, Integrator, EulerStateHLLC> gas;
    gas.initialize([&](auto const& x) {
        auto const sample = profile(x, 0);
        auto const u = mms::conserved(sample);
        using Euler = EulerStateHLLC<double, 3>;
        return Euler({u[0], u[1], u[2], u[3], u[4], Euler::entropyTracer(sample.value[4])});
    });
    gas.applyLimiter();
    auto const totals = [&]() {
        std::array<double, 5> sum;
        for (int f = 0; f < 5; ++f) {
            sum[f] = gas.state()[f][0].sum() / (width * width * width);
        }
        return sum;
    };
    auto const initial = totals();
    int steps = 0;
    double time = 0;
    auto const start = std::chrono::steady_clock::now();
    while (time < finalTime) {
        double const dt = std::min(finalTime - time, cfl * gas.beginStep());
        if (!(time + dt > time)) {
            throw std::runtime_error("Hydro time step stalled");
        }
        if constexpr (useAder) {
            gas.aderStep(dt);
        } else {
            for (int s = 0; s < Integrator::stageCount(); ++s) {
                gas.subStep(dt, s);
            }
            gas.endStep();
        }
        time += dt;
        ++steps;
    }
    std::chrono::duration<double> const elapsed = std::chrono::steady_clock::now() - start;
    auto const final = totals();
    double drift = 0;
    for (int f = 0; f < 5; ++f) {
        if (!std::isfinite(final[f])) {
            throw std::runtime_error("Nonfinite hydro total");
        }
        drift = std::max(drift, std::abs(final[f] - initial[f]));
    }
    std::puts("integrator,order,width,time,cfl,steps,evolution_seconds,max_absolute_drift");
    std::printf("%s,%d,%d,%.17g,%.17g,%d,%.9f,%.17g\n", useAder ? "ader" : "rk", order, width, time,
        cfl, steps, elapsed.count(), drift);
}

template <int order>
void benchmark(bool ader, double finalTime, double cfl) {
    if (ader) {
        evolve<order, Ader>(finalTime, cfl);
    } else {
        evolve<order, typename RungeKutta<double, order>::type>(finalTime, cfl);
    }
}

int run(hpx::program_options::variables_map& options) {
    globalOptions.hydro.reconstruction = options["reconstruction"].as<std::string>();
    globalOptions.hydro.checkReconstruction();
    auto const& method = options["integrator"].as<std::string>();
    int const order = options["order"].as<int>();
    double const time = options["final-time"].as<double>();
    double const cfl = options["cfl"].as<double>();
    if ((method != "rk" && method != "ader") || order < 1 || order > 4 || !std::isfinite(time) ||
        time <= 0 || !(cfl > 0 && cfl <= 1)) {
        std::fputs(
            "Expected integrator rk or ader, order 1-4, positive final-time and 0 < cfl <= 1\n",
            stderr);
        hpx::local::finalize();
        return 1;
    }
    constexpr std::array runs{benchmark<1>, benchmark<2>, benchmark<3>, benchmark<4>};
    runs[order - 1](method == "ader", time, cfl);
    return hpx::local::finalize();
}

}    // namespace

int main(int argc, char* argv[]) {
    using namespace hpx::program_options;
    options_description options("Unforced periodic Euler transport on 32^3 cells");
    options.add_options()
        ("reconstruction", value<std::string>()->default_value("modal"), "modal or weno")
        ("integrator", value<std::string>()->default_value("rk"), "rk or ader")
        ("order", value<int>()->default_value(3), "Spatial order 1-4")
        ("final-time", value<double>()->default_value(0.05), "End time")
        ("cfl", value<double>()->default_value(0.8), "Fraction of the integrator step bound");
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
