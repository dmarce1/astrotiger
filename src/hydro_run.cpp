#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

#include "euler_state.hpp"
#ifdef ASTROTIGER_HELMHOLTZ
#include "helmholtz_state.hpp"
#endif
#include "hydro_boundary.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"
#include "srhd_problems.hpp"
#include "srhd_state.hpp"

namespace problems {

template <template <typename, int> typename State, typename Limiter = void,
    typename Domain = PeriodicDomain>
static void evolveHydro(Run const &run, std::string const &base, auto initialize, Domain domain = {}) {
    constexpr int width = kHydro.width;
    using RK = RungeKutta<double, kHydro.order>::type;
    HyperSubgrid<double, 2, width, kHydro.order, RK, State, Degree::total, Limiter,
        TransverseShocks<2>, Domain> grid;
    grid.domain = domain;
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
        initialize(grid);
        grid.applyLimiter();
    }
    auto const& state = grid.state();
    auto const totals = [&]() {
        return std::array{state.getDensity()[0].sum(), state.getEnergy()[0].sum()};
    };
    auto expected = totals();
    if (run.name == "noh") {
        auto const inflow = nohInflow(time, run.finalTime);
        for (int i = 0; i < 2; ++i) {
            expected[i] += width * width * inflow[i];
        }
    }
    if (run.output) {
        grid.output(base, step, time, !run.restart.empty());
    }
    while (time < run.finalTime) {
        double const dt = grid.advanceHydro(time, run.finalTime);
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
    if constexpr (requires { grid.domain.work; }) {
        expected[1] += grid.domain.work;
    }
    auto const final = totals();
    for (int i = 0; i < 2; ++i) {
        if (!(std::abs(final[i] - expected[i]) <= 1e-10 * expected[i])) {
            throw std::runtime_error("Hydro mass or energy conservation failed");
        }
    }
    std::printf("steps=%d mass=%.15g energy=%.15g\n", step, final[0] / (width * width),
        final[1] / (width * width));
}

#ifdef ASTROTIGER_HELMHOLTZ
static void runHelmholtz(Run const &run) {
    using State = HelmholtzState<double, 2>;
    auto const &h = getOptions().hydro;
    std::printf("hydro.eos=helmholtz hydro.abar=%.12g hydro.zbar=%.12g "
                "hydro.densityUnit=%.12g hydro.velocityUnit=%.12g\n",
        h.abar, h.zbar, h.densityUnit, h.velocityUnit);
    auto const make = [](double rho, double vx, double vy, double p) {
        return State::fromPrimitive(rho, {vx, vy}, p);
    };
    evolveHydro<HelmholtzState>(run, "helmholtz_" + std::string(run.name), [&](auto &grid) {
        if (run.name == "sod") {
            auto const left = make(1, 0, 0, 1);
            auto const right = make(0.125, 0, 0, 0.1);
            grid.initialize([&](auto const &x) {
                return x[0] < 0.25 || x[0] > 0.75 ? left : right;
            });
        } else if (run.name == "sedov") {
            auto const ambient = make(1, 0, 0, 1e-4);
            auto blast = ambient;
            blast.back() += 0.25 * kHydro.width * kHydro.width;
            grid.initialize([&](auto const &x) {
                return sedovCenter(x, kHydro.width) ? blast : ambient;
            });
        } else if (run.name == "kelvin_helmholtz") {
            grid.initialize([&](auto const &x) { return kelvinHelmholtzProfile(x, make); });
        } else if (run.name == "gresho") {
            grid.initialize([&](auto const &x) { return greshoProfile(x, make); });
        } else {
            throw std::invalid_argument("No Helmholtz initial data for " + std::string(run.name));
        }
    });
}
#endif

void runHydro(Run const &run) {
#ifdef ASTROTIGER_HELMHOLTZ
    if (getOptions().hydro.eos == "helmholtz") {
        return runHelmholtz(run);
    }
#endif
    if (run.srhd) {
        auto const initialize = [&](auto &grid) {
            if (run.name == "sedov") {
                grid.initialize([](auto const &x) { return srhdSedov(x, kHydro.width); });
            } else if (run.name == "kelvin_helmholtz") {
                grid.initialize(srhdKelvinHelmholtz);
            } else if (run.name == "gresho") {
                grid.initialize(srhdGresho);
            } else if (run.name == "sod") {
                grid.initialize(srhdSod);
            } else {
                throw std::invalid_argument("No SRHD initial data for " + std::string(run.name));
            }
        };
        std::string const base = "srhd_" + std::string(run.name);
        if (run.srhdSolver == RiemannSolver::hllc) {
            evolveHydro<SRHDStateHLLC>(run, base, initialize);
        } else {
            evolveHydro<SRHDStateHLL>(run, base, initialize);
        }
        return;
    }
    if (run.name == "noh") {
        if (run.finalTime > 1.5) {
            throw std::invalid_argument("Noh shock reaches the inflow boundaries at t=1.5");
        }
        return evolveHydro<EulerStateHLLC, NohLimiter<kHydro.order>>(run, "noh",
            [](auto& grid) { grid.initialize([](auto const& x) { return noh(x); }); },
            HydroBoundary{.inflow = noh});
    }
    if (run.name == "rayleigh_taylor") {
        return evolveHydro<EulerStateHLLC>(run, "rayleigh_taylor",
            [](auto& grid) { grid.initialize([](auto const& x) { return rayleighTaylor(x); }); },
            HydroBoundary{.reflectY = true, .gravity = kRayleighTaylorGravity});
    }
    evolveHydro<EulerStateHLLC>(run, run.name == "sod" ? "X" : run.name.data(), [&](auto &grid) {
        if (run.name == "sedov") {
            grid.initialize([](auto const& x) { return sedov(x, kHydro.width); });
        } else if (run.name == "kelvin_helmholtz") {
            grid.initialize(kelvinHelmholtz);
        } else if (run.name == "gresho") {
            grid.initialize(gresho);
        } else {
            grid.initialize(initSodShockTube<double, 2>);
        }
    });
}

}    // namespace problems
