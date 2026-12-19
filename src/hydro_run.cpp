#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

#include "euler_state.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"

namespace problems {

void runHydro(Run const& run) {
    constexpr int width = kHydro.width;
    using RK = RungeKutta<double, kHydro.order>::type;
    HyperSubgrid<double, 2, width, kHydro.order, RK, EulerStateHLLC> grid;
    int step = 0;
    double time = 0;
    if (!run.restart.empty()) {
        auto const saved = grid.readCheckpoint(run.restart);
        time = saved.time;
        step = saved.cycle;
        if (time > run.finalTime) {
            throw std::invalid_argument("Checkpoint time exceeds requested final time");
        }
    } else {
        if (run.name == "sedov") {
            grid.initialize([](auto const& x) { return sedov(x, width); });
        } else if (run.name == "kelvin_helmholtz") {
            grid.initialize(kelvinHelmholtz);
        } else if (run.name == "gresho") {
            grid.initialize(gresho);
        } else {
            grid.initialize(initSodShockTube<double, 2>);
        }
        grid.applyLimiter();
    }
    auto const& state = grid.state();
    auto const totals = [&]() {
        return std::array{state.getDensity()[0].sum(), state.getEnergy()[0].sum()};
    };
    auto const initial = totals();
    std::string const base = run.name == "sod" ? "X" : run.name.data();
    if (run.output) {
        grid.output(base, step, time, !run.restart.empty());
    }
    while (time < run.finalTime) {
        double const dt = std::min(grid.beginStep(), run.finalTime - time);
        if (!(time + dt > time)) {
            throw std::runtime_error("Hydro time step stalled");
        }
        for (int stage = 0; stage < RK::stageCount(); ++stage) {
            grid.subStep(dt, stage);
        }
        grid.endStep();
        time += dt;
        ++step;
        if (run.output) {
            if (run.checkpointInterval > 0 &&
                (step % run.checkpointInterval == 0 || time >= run.finalTime)) {
                grid.writeCheckpoint(base + "." + std::to_string(step) + ".chk.h5", step, time);
            }
            if (time >= run.finalTime || (run.outputEvery && step % run.outputEvery == 0)) {
                grid.output(base, step, time);
            }
        }
    }
    auto const final = totals();
    for (int i = 0; i < 2; ++i) {
        if (!(std::abs(final[i] - initial[i]) <= 1e-10 * initial[i])) {
            throw std::runtime_error("Hydro mass or energy conservation failed");
        }
    }
    std::printf("steps=%d mass=%.15g energy=%.15g\n", step, final[0] / (width * width),
        final[1] / (width * width));
}

}    // namespace problems
