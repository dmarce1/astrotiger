#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "checkpoint.hpp"
#include "hyper_subgrid.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"

namespace problems {
namespace {

    template <int dimensions, Mesh mesh, bool smooth = false, typename Domain = PeriodicDomain>
    void evolveMHD(Run const &run, auto initial) {
        constexpr int width = mesh.width;
        constexpr bool periodic = std::is_same_v<Domain, PeriodicDomain>;
        using RK = RungeKutta<double, mesh.order>::type;
        using State = MHDState<double, dimensions>;
        HyperSubgrid<double, dimensions, width, mesh.order, RK, MHDState, Degree::total, void,
            TransverseShocks<dimensions>, Domain>
            grid;
        int step = 0;
        double time = 0;
        if (run.restart.empty()) {
            grid.initialize(initial);
            if constexpr (!smooth) {
                grid.applyLimiter();
            }
        } else {
            auto const saved = grid.readCheckpoint(run.restart, run.finalTime);
            time = saved.time;
            step = saved.cycle;
        }

        auto const &cells = grid.state();
        constexpr int count = Box<dimensions, int>(width).volume();
        auto const totals = [&] {
            std::array<double, State::kPsi> sum{};
            for (int f = 0; f < State::kPsi; ++f) {
                sum[f] = cells[f][0].sum() / count;
            }
            return sum;
        };
        auto const start = totals();
        std::string const base(run.name);
        if (run.output) {
            grid.output(base, step, time, !run.restart.empty());
        }
        while (time < run.finalTime) {
            step = checkpoint::nextCycle(step);
            double const dt = grid.template advanceHydro<!smooth>(time, run.finalTime);
            time = grid.stepEndTime(time, dt, run.finalTime);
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
        auto const end = totals();
        if constexpr (periodic) {
            for (int f = 0; f < State::kPsi; ++f) {
                if (!(std::abs(end[f] - start[f]) <= 1e-10 * std::max(1.0, std::abs(start[f])))) {
                    throw std::runtime_error(
                        "MHD conservation failed for " + State::getFieldNames()[f]);
                }
            }
        }

        // Centered divergence of cell means, with constant exterior data at outflow.
        double minRho = std::numeric_limits<double>::max(), minP = minRho;
        double div2 = 0, maxDiv = 0, b2 = 0;
        constexpr auto strides = Box<dimensions, int>(width).strides();
        for (int i = 0; i < count; ++i) {
            State u;
            for (int f = 0; f < State::fieldCount(); ++f) {
                u[f] = cells[f][0][i];
            }
            minRho = std::min(minRho, u.getDensity());
            minP = std::min(minP, u.getPressure());
            b2 += u.magneticSquared();
            double div = 0;
            for (int d = 0; d < dimensions; ++d) {
                int const stride = strides[d], j = i / stride % width;
                int const wrap = periodic ? (width - 1) * stride : 0;
                int const lo = j == 0 ? i + wrap : i - stride;
                int const hi = j == width - 1 ? i - wrap : i + stride;
                auto const &b = cells.getMagnetic(d)[0];
                div += (b[hi] - b[lo]) * (0.5 * width);
            }
            div2 += div * div;
            maxDiv = std::max(maxDiv, std::abs(div));
        }
        double const relative = b2 > 0 ? std::sqrt(div2 / b2) / width : 0;
        std::printf("steps=%d mass=%.15g energy=%.15g min_rho=%.10g min_p=%.10g "
                    "divB_rms=%.10g divB_max=%.10g divB_rel=%.10g divB_modal_max=%.10g\n",
            step, end[3], end[4], minRho, minP, std::sqrt(div2 / count), maxDiv, relative,
            grid.maxMagneticDivergence());
        if constexpr (smooth) {
            auto const error = mhd::alfvenError<width>(cells, time);
            std::printf("wave_l1=%.10g rho_l1=%.10g\n", error.wave, error.density);
        }
    }

}    // namespace

void runMHD(Run const &run) {
    double const gamma = getOptions().hydro.gamma;
    if (!(std::isfinite(gamma) && gamma > 1)) {
        throw std::invalid_argument("MHD requires finite hydro.gamma > 1");
    }
    std::printf("mode=mhd hydro.gamma=%.12g solver=%s cleaning=%s\n", gamma,
        getOptions().hydro.mhdSolver == RiemannSolver::hlld ? "hlld" : "hll",
        getOptions().hydro.mhdCleaning == MhdCleaning::ct ? "ct" : "glm");
    if (run.name == "brio_wu") {
        evolveMHD<1, kBrioWu, false, mhd::Outflow>(run, mhd::brioWu);
    } else if (run.name == "alfven_wave") {
        evolveMHD<2, kAlfven, true>(run, [](auto const &x) { return mhd::alfvenWave(x); });
    } else if (run.name == "orszag_tang") {
        evolveMHD<2, kOrszagTang>(run, mhd::orszagTang);
    } else {
        throw std::invalid_argument("No MHD initial data for " + std::string(run.name));
    }
}

}    // namespace problems
