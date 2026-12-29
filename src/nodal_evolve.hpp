// Shared accepted-step schedule, CFL retries and conservation checks.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <string>

#include "checkpoint.hpp"
#include "hydro_problems.hpp"
#include "nodal_amr_policy.hpp"
#include "nodal_run.hpp"

namespace problems::nodal_driver {

void runAdaptive(Run const &run, std::string const &base,
    nodal::adaptive::Subcells policy = nodal::adaptive::Subcells::llf);

// Classify aligned jumps by the owning element, including duplicated endpoints.
class InitialData {
    using Gas = EulerState<double, 2>;
    std::size_t n_;
    bool blast_;
    decltype(&gresho) profile_;
    Gas outer_, inner_;

public:
    explicit InitialData(Run const &run)
      : n_(run.width)
      , blast_(run.name == "sedov")
      , profile_(run.name == "gresho" ? gresho :
              run.name == "kelvin_helmholtz" ? kelvinHelmholtz : nullptr) {
        if (!profile_) {
            outer_ = blast_ ? sedov({0., 0.}, run.width) : initSodShockTube<double, 2>({0., 0.});
            inner_ = blast_ ? sedov({0.5, 0.5}, run.width) : initSodShockTube<double, 2>({0.5, 0.5});
        }
    }

    Gas operator()(std::array<double, 2> const &p, std::size_t x, std::size_t y) const {
        if (profile_) return profile_(p);
        auto const central = [this](std::size_t k) { return k == n_ / 2 - 1 || k == n_ / 2; };
        bool const inside = blast_ ? central(x) && central(y) : x >= n_ / 4 && x < 3 * n_ / 4;
        return inside ? inner_ : outer_;
    }
};

// Each solver commits the solution and statistics only after the last stage.
// A failed FV predictor can therefore be retried without another state copy.
double advance(auto &grid, double remaining, double cfl, std::size_t &retries) {
    for (int attempt = 0;; ++attempt) {
        try {
            return grid.advance(remaining, cfl);
        } catch (std::domain_error const &) {
            if (attempt == 12) throw;
            ++retries;
            cfl *= 0.5;
            remaining *= 0.5;
        }
    }
}

template <class Grid>
void evolve(Grid &grid, Run const &run, std::string const &base, checkpoint::Step step,
    auto output, auto save, nodal::adaptive::Subcells policy = nodal::adaptive::Subcells::llf) {
    bool const ader = run.integrator == "ader";
    auto const initial = grid.integral();
    std::printf("hydro.reconstruction=nodal nodal_bounds=%s stages=%d surface=hllc subcell=%s\n",
        bounded(policy) ? "bounded_cubic" : "cubic", grid.stageCount(), usesHllc(policy) ? "hllc" : "llf");
    if (run.output) output(step, !run.restart.empty());
    std::size_t retries = 0;
    while (step.time < run.finalTime) {
        if constexpr (requires { grid.interval(run, step, retries); }) {
            grid.interval(run, step, retries);
        } else {
            int const cycle = checkpoint::nextCycle(step.cycle);
            double const remaining = run.finalTime - step.time;
            // advance takes the CFL per forward Euler update. SSPRK(10,4) has
            // SSP coefficient six, so the RK startup and target are 3/7 and 6/7.
            double const cfl = !ader && !step.cycle ? 0.5 / 7 : 1. / 7;
            double const dt = advance(grid, remaining, cfl, retries);
            double const end = dt == remaining ? run.finalTime : step.time + dt;
            if (!(end > step.time)) throw std::runtime_error("Nodal time step stalled");
            step = {cycle, end};
        }
        int const cycle = step.cycle;
        if (run.output) {
            bool const last = step.time == run.finalTime;
            if (run.checkpointInterval && (last || cycle % run.checkpointInterval == 0))
                save(base + "." + std::to_string(cycle) + ".chk.h5", step);
            if (last || (run.outputEvery && cycle % run.outputEvery == 0))
                output(step, false);
        }
    }
    auto const final = grid.integral();
    for (int f = 0; f < Grid::State::kFields; ++f)
        if (!(std::abs(final[f] - initial[f]) <= 1.e-10 * std::max(1., std::abs(initial[f]))))
            throw std::runtime_error("Nodal Euler conservation failed");
    auto const &s = grid.statistics();
    if (s.interfaces)
        std::printf("limited=%zu interfaces=%zu rescales=%zu fallbacks=%zu retries=%zu "
                    "min_density=%.15g min_pressure=%.15g min_tau=%.15g min_fv_pressure=%.15g\n",
            s.limited, s.interfaces, s.rescales, s.predictorFallbacks, retries, s.minDensity,
            s.minPressure, s.minTau, s.minPredictorPressure);
    if (bounded(policy))
        std::printf("bound_cuts=%zu bound_repairs=%zu bound_failures=%zu shortfall=%.15g\n",
            s.boundCuts, s.boundRepairs, s.boundFailures, s.maxBoundShortfall);
    std::printf("steps=%d mass=%.15g energy=%.15g\n", step.cycle, final.getDensity(), final.getEnergy());
}

}    // namespace problems::nodal_driver
