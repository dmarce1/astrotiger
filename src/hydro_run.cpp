#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <string>

#include "ader.hpp"
#include "amr_hydro.hpp"
#include "amr_io.hpp"
#include "euler_state.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"

namespace problems {
namespace {

    template <typename Grid>
    void evolve(Grid& grid, Run const& run) {
        constexpr bool adaptive = requires { grid.maxLevel(); };
        auto const& options = getOptions();
        int step = 0;
        int changes = 0;
        size_t fineSteps = 0;
        size_t updates = 0;
        double time = 0;
        if (!run.restart.empty()) {
            auto const saved = [&]() {
                if constexpr (adaptive) {
                    return amr::readCheckpoint(grid, run.restart);
                } else {
                    return grid.readCheckpoint(run.restart);
                }
            }();
            time = saved.time;
            step = saved.cycle;
            if (time > run.finalTime) {
                throw std::invalid_argument("Checkpoint time exceeds requested final time");
            }
        } else {
            if (run.name == "sedov") {
                grid.initialize([&](auto const& x) { return sedov(x, run.width); });
            } else if (run.name == "kelvin_helmholtz") {
                grid.initialize(kelvinHelmholtz);
            } else if (run.name == "gresho") {
                grid.initialize(gresho);
            } else {
                grid.initialize(initSodShockTube<double, 2>);
            }
            if constexpr (adaptive) {
                for (int level = 0; level < grid.maxLevel(); ++level) {
                    if (!grid.adapt(options.amrThreshold)) {
                        break;
                    }
                    ++changes;
                }
            } else {
                grid.applyLimiter();
            }
        }
        auto const totals = [&]() {
            if constexpr (adaptive) {
                auto const total = grid.totals();
                return std::array{total[2], total[3]};
            } else {
                auto const& state = grid.state();
                double const volume = 1.0 / (run.width * run.width);
                return std::array{
                    state.getDensity()[0].sum() * volume, state.getEnergy()[0].sum() * volume};
            }
        };
        auto const initial = totals();
        std::string const base = run.name == "sod" ? "X" : run.name.data();
        auto const output = [&](bool restart) {
            if constexpr (adaptive) {
                amr::output(grid, base, step, time, restart);
            } else {
                grid.output(base, step, time, restart);
            }
        };
        if (run.output) {
            output(!run.restart.empty());
        }
        while (time < run.finalTime) {
            if constexpr (adaptive) {
                time += grid.advance(time, run.finalTime,
                    options.amrSubcycle ? amr::TimeStepping::subcycle :
                                          amr::TimeStepping::synchronized);
                fineSteps += grid.lastFineSteps();
                updates += grid.lastCellUpdates();
            } else {
                time += grid.advanceHydro(time, run.finalTime);
            }
            ++step;
            if constexpr (adaptive) {
                if (options.regridInterval && step % options.regridInterval == 0) {
                    changes += grid.adapt(options.amrThreshold);
                }
            }
            if (run.output) {
                if (run.checkpointInterval > 0 &&
                    (step % run.checkpointInterval == 0 || time >= run.finalTime)) {
                    auto const path = base + "." + std::to_string(step) + ".chk.h5";
                    if constexpr (adaptive) {
                        amr::writeCheckpoint(grid, path, step, time);
                    } else {
                        grid.writeCheckpoint(path, step, time);
                    }
                }
                if (time >= run.finalTime || (run.outputEvery && step % run.outputEvery == 0)) {
                    output(false);
                }
            }
        }
        auto const final = totals();
        for (int i = 0; i < 2; ++i) {
            if (!(std::abs(final[i] - initial[i]) <= 1e-10 * initial[i])) {
                throw std::runtime_error("Hydro mass or energy conservation failed");
            }
        }
        if constexpr (adaptive) {
            int finest = 0;
            for (size_t p = 0; p < grid.size(); ++p) {
                finest = std::max(finest, grid.region(p).level);
            }
            std::printf("amr patches=%zu cells=%zu finest_level=%d layout_changes=%d "
                        "stepping=%s fine_steps=%zu cell_updates=%zu\n",
                grid.size(), grid.cells(), finest, changes,
                options.amrSubcycle ? "subcycle" : "synchronized", fineSteps, updates);
        }
        std::printf("steps=%d mass=%.15g energy=%.15g\n", step, final[0], final[1]);
    }

}    // namespace

void runHydro(Run const& run) {
    auto const integrate = [&]<typename Integrator>() {
        if (getOptions().amrLevels > 0) {
            amr::HydroImpl<Integrator> grid(run.width, getOptions().amrLevels);
            evolve(grid, run);
        } else {
            HyperSubgrid<double, 2, kHydro.width, kHydro.order, Integrator, EulerStateHLLC> grid;
            evolve(grid, run);
        }
    };
    if (run.integrator == "ader") {
        integrate.operator()<Ader>();
    } else {
        integrate.operator()<amr::Hydro::RK>();
    }
}

}    // namespace problems
