#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_io.hpp"
#include "amr_mhd.hpp"
#include "checkpoint.hpp"
#include "hyper_subgrid.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"

namespace problems {
namespace {

    template <typename State>
    void checkConservation(auto const &start, auto const &end) {
        for (int f = 0; f < State::kPsi; ++f) {
            if (!(std::abs(end[f] - start[f]) <= 1e-10 * std::max(1.0, std::abs(start[f])))) {
                throw std::runtime_error("MHD conservation failed for " + State::getFieldNames()[f]);
            }
        }
    }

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
            checkConservation<State>(start, end);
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

    template <int D, int order, bool smooth>
    void evolvePatchMHD(Run const &run, auto initial, auto potential,
        std::array<double, D> const &background) {
        using State = MHDState<double, D>;
        auto const &options = getOptions().amr;
        auto const mode = options.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
        // A three-tile buffer on a tiny 3D base would cover the entire mesh.
        int const block = D == 3 && mode == amr::LayoutMode::patch && run.width < 16
            ? 2 : options.blockSize;
        amr::MHD<D, order> grid(run.width, options.levels, mode, block);
        auto const stepping = options.subcycle ? amr::TimeStepping::subcycle :
                                                 amr::TimeStepping::synchronized;
        int step = 0, changes = 0;
        std::size_t fineSteps = 0, updates = 0;
        double time = 0;
        // Density and total energy are constant for a circular wave. Follow
        // one crest along the x-axis to keep a localized moving fine patch.
        auto const adapt = [&] {
            if constexpr (!smooth) {
                return grid.adapt(options.threshold);
            }
            if (grid.maxLevel() == 0) {
                return false;
            }
            std::vector<std::vector<amr::PointD<D>>> tags(grid.maxLevel());
            double const x = std::fmod(std::sqrt(double(D)) * time, 1.);
            if (options.threshold <= 0.1) {
                for (int level = 0; level < grid.maxLevel(); ++level) {
                    amr::PointD<D> crest{};
                    crest[0] = int(x * (run.width << level));
                    tags[level].push_back(crest);
                }
            }
            return grid.regrid(amr::makeLayout<D>(run.width, std::move(tags), mode, block));
        };
        if (run.restart.empty()) {
            grid.initialize(initial, potential, background, !smooth);
            while (changes < grid.maxLevel() && adapt()) {
                ++changes;
            }
        } else {
            grid.setLimited(!smooth);
            auto const saved = amr::readCheckpoint(grid, run.restart, run.finalTime);
            time = saved.time;
            step = saved.cycle;
        }

        auto const start = grid.totals();
        std::string const base(run.name);
        if (run.output) {
            amr::output(grid, base, step, time, !run.restart.empty());
        }
        while (time < run.finalTime) {
            step = checkpoint::nextCycle(step);
            // One cycle ends when all levels reach a common endpoint.
            double const dt = grid.advance(time, run.finalTime, stepping);
            time = dt == run.finalTime - time ? run.finalTime : time + dt;
            fineSteps += grid.lastFineSteps();
            updates += grid.lastCellUpdates();
            if (options.regridInterval && step % options.regridInterval == 0) {
                changes += adapt();
            }
            if (run.output) {
                if (run.checkpointInterval > 0 &&
                    (step % run.checkpointInterval == 0 || time >= run.finalTime)) {
                    amr::writeCheckpoint(
                        grid, base + "." + std::to_string(step) + ".chk.h5", step, time);
                }
                if (time >= run.finalTime || (run.outputEvery && step % run.outputEvery == 0)) {
                    amr::output(grid, base, step, time);
                }
            }
        }
        auto const end = grid.totals();
        checkConservation<State>(start, end);

        int finest = 0;
        double minRho = std::numeric_limits<double>::max(), minP = minRho;
        mhd::AlfvenError error{};
        for (std::size_t p = 0; p < grid.size(); ++p) {
            auto const &region = grid.region(p);
            auto const &cells = grid.state(p);
            finest = std::max(finest, region.level);
            double const h = std::ldexp(1.0 / run.width, -region.level);
            double const volume = D == 2 ? h * h : h * h * h;
            forEach(region.box, [&](auto const &point) {
                auto const i = region.box.flatten(point);
                State u;
                for (int f = 0; f < State::fieldCount(); ++f) {
                    u[f] = cells[f][0][i];
                }
                minRho = std::min(minRho, u.getDensity());
                minP = std::min(minP, u.getPressure());
                if constexpr (smooth) {
                    std::array<double, D> x;
                    for (int d = 0; d < D; ++d) {
                        x[d] = (point[d] + 0.5) * h;
                    }
                    auto const local = mhd::alfvenCellError(u, x, h, time);
                    error.wave += volume * local.wave;
                    error.density += volume * local.density;
                }
            });
        }
        std::printf("amr dimensions=%d layout=%s patches=%zu cells=%zu finest_level=%d "
                    "layout_changes=%d stepping=%s coarse_fine_faces=%zu "
                    "fine_steps=%zu cell_updates=%zu\n",
            D, options.layout.c_str(), grid.size(), grid.cells(), finest, changes,
            options.subcycle ? "subcycle" : "synchronized", grid.coarseFineFaces(), fineSteps, updates);
        std::printf("steps=%d mass=%.15g energy=%.15g min_rho=%.10g min_p=%.10g "
                    "divB_modal_max=%.10g Bn_jump_max=%.10g\n",
            step, end[3], end[4], minRho, minP, grid.maxMagneticDivergence(), grid.maxNormalJump());
        if constexpr (smooth) {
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
    auto const &amr = getOptions().amr;
    bool const adaptive = amr.levels > 0 || amr.layout == "octree";
    auto const potential = [](auto const &x) { return mhd::alfvenPotential(x); };
    if (run.name == "brio_wu") {
        evolveMHD<1, kBrioWu, false, mhd::Outflow>(run, mhd::brioWu);
    } else if (run.name == "alfven_wave") {
        auto const initial = [](auto const &x) { return mhd::alfvenWave(x); };
        if (adaptive) {
            evolvePatchMHD<2, kAlfven.order, true>(run, initial, potential, mhd::alfvenBackground<2>);
        } else {
            evolveMHD<2, kAlfven, true>(run, initial);
        }
    } else if (run.name == "alfven_wave_3d") {
        evolvePatchMHD<3, kAlfven3D.order, true>(run,
            [](auto const &x) { return mhd::alfvenWave3D(x); }, potential, mhd::alfvenBackground<3>);
    } else if (run.name == "orszag_tang") {
        if (adaptive) {
            evolvePatchMHD<2, kOrszagTang.order, false>(
                run, mhd::orszagTang, mhd::orszagTangPotential, {});
        } else {
            evolveMHD<2, kOrszagTang>(run, mhd::orszagTang);
        }
    } else {
        throw std::invalid_argument("No MHD initial data for " + std::string(run.name));
    }
}

}    // namespace problems
