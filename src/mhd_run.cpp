#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_io.hpp"
#include "amr_mhd.hpp"
#include "amr_mhd_tube.hpp"
#include "amr_mhd_volume.hpp"
#include "amr_problem_options.hpp"
#include "amr_ratio.hpp"
#include "amr_regrid.hpp"
#include "amr_volume_mhd_tube.hpp"
#include "checkpoint.hpp"
#include "hyper_subgrid.hpp"
#include "mhd_measurements.hpp"
#include "mhd_problems.hpp"
#include "mhd_volume_run.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"

namespace problems {
namespace {

    namespace tests = mhd::literature;
    namespace volume = mhd::volume;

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
        auto start = totals();
        if constexpr (std::is_same_v<Domain, tests::Reservoir>) {
            // Both boundaries are still in the undisturbed far states.
            auto const low = Domain::state(-1).flux(0, 0);
            auto const high = Domain::state(1).flux(0, 0);
            for (int f = 0; f < State::kPsi; ++f)
                start[f] += (run.finalTime - time) * (low[f] - high[f]);
        }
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
        if constexpr (periodic || std::is_same_v<Domain, tests::Reservoir>) {
            checkConservation<State>(start, end);
        }
        if constexpr (std::is_same_v<Domain, tests::Reservoir>) {
            tests::reportTube(cells, width, time, run.output ? base + ".csv" : "");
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
            div2 = std::fma(div, div, div2);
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
    void evolvePatchMHD(Run const& run, auto initial, auto potential,
        std::array<double, D> const& background, std::optional<tests::Case> problem = {}) {
        using State = MHDState<double, D>;
        auto const& options = getOptions().amr;
        auto const mode =
            options.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
        // A three-tile buffer on a tiny 3D base would cover the entire mesh.
        int const block =
            D == 3 && mode == amr::LayoutMode::patch && run.width < 16 ? 2 : options.blockSize;
        // The mesh uses x/L and advances in t/L. Diffusivity scales as length.
        double const length = problem ? tests::length(*problem) : 1;
        double const eta = getOptions().hydro.magneticDiffusivity;
        if (eta && !(eta / length > 0))
            throw std::invalid_argument("Scaled magnetic diffusivity underflow");
        amr::MHD<D, order> grid(run.width, options.levels, mode, block, eta / length);
        auto const stepping =
            options.subcycle ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
        int step = 0, changes = 0, regridOffset = 0;
        // The weak loop is a passive advection test. Applying shock
        // limiting to every cell each stage erases the transported curl.
        // The optional P1 slope limiter is two-dimensional. DG3 uses
        // the existing positivity check on volume and mortar nodes.
        bool const limit = D == 2 && !smooth && problem != tests::Case::loop;
        std::size_t fineSteps = 0, updates = 0;
        amr::distributed::MagneticTraffic traffic;
        double time = 0;
        tests::RegridState before, after;
        double regridEnergyError = 0;
        // Density and total energy are constant for a circular wave. Follow
        // one crest along the x-axis to keep a localized moving fine patch.
        auto const adapt = [&] {
            if (problem) {
                if (!grid.maxLevel())
                    return false;
                auto const sample = [&]() {
                    if constexpr (D == 2) {
                        return tests::RegridState::sample(grid);
                    } else {
                        tests::RegridState state;
                        state.divergence = grid.maxMagneticDivergence();
                        state.normal = grid.maxNormalJump();
                        state.energy = grid.totals()[4];
                        for (std::size_t p = 0; p < grid.size(); ++p) {
                            auto const& fields = grid.state(p);
                            for (int i = 0; i < grid.region(p).box.volume(); ++i) {
                                State u;
                                for (int f = 0; f < State::fieldCount(); ++f)
                                    u[f] = fields[f][0][i];
                                state.minPressure = std::min(state.minPressure, u.getPressure());
                            }
                        }
                        return state;
                    }
                };
                tests::RegridState old;
                auto const beforeChange = [&] { old = sample(); };
                if constexpr (D == 2) {
                    if (!tests::refine(grid, *problem, time, options.threshold, beforeChange))
                        return false;
                } else if (!volume::refine(grid, *problem, time, beforeChange)) {
                    return false;
                }
                auto const next = sample();
                before.record(old);
                after.record(next);
                regridEnergyError =
                    std::max(regridEnergyError, std::abs(old.energy - next.energy));
                return true;
            }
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
                    crest[0] = int(x * (run.width * amr::refinementPower(level)));
                    tags[level].push_back(crest);
                }
            }
            return grid.regrid(amr::makeLayout<D>(run.width, std::move(tags), mode, block));
        };
        if (run.restart.empty()) {
            grid.initialize(initial, potential, background, limit);
            while (changes < grid.maxLevel() && adapt()) {
                ++changes;
            }
        } else {
            grid.setLimited(limit);
            auto const saved = amr::readCheckpoint(grid, run.restart, run.finalTime,
                std::nullopt, std::nullopt, &regridOffset);
            time = saved.time;
            step = saved.cycle;
        }

        amr::RegridSchedule regrid(options, grid, regridOffset);
        auto const start = grid.totals();
        std::string const base(run.name);
        double startMagnetic = 0;
        auto const report = [&](bool final) {
            if constexpr (D == 2) {
                if (problem) {
                    auto const measurement = tests::measure(
                        grid, *problem, time, final && run.output ? base + ".csv" : "");
                    if (!final && !startMagnetic) {
                        startMagnetic = measurement.magnetic;
                        if (*problem == tests::Case::loop && !(startMagnetic > 0))
                            throw std::invalid_argument("Unresolved magnetic loop");
                    }
                    tests::report(*problem, time, measurement, startMagnetic);
                }
            } else if (problem) {
                volume::reportPatch(grid, *problem, time, startMagnetic,
                    final && run.output ? base + ".csv" : "");
            }
        };
        report(false);
        if (run.output) {
            amr::output(grid, base, step, time, !run.restart.empty());
        }
        while (time < run.finalTime) {
            step = checkpoint::nextCycle(step);
            // One cycle ends when all levels reach a common endpoint.
            // Keep output and restart timestamps in the original physical units.
            double target = run.finalTime;
            if (problem == tests::Case::vortex && time < 5)
                target = std::min(target, 5.);
            if (problem == tests::Case::sheet && time < 10)
                target = std::min(target, std::floor(time) + 1);
            double const remaining = (target - time) / length;
            double const dt = problem ? grid.advance(0, remaining, stepping) :
                                        grid.advance(time, target, stepping);
            time = tests::stepEndTime(time, dt, target, length);
            fineSteps += grid.lastFineSteps();
            updates += grid.lastCellUpdates();
            auto const batch = grid.lastTraffic();
            traffic.bytes += batch.bytes;
            traffic.buffers += batch.buffers;
            traffic.cells += batch.cells;
            if (regrid.due(step) && adapt()) {
                ++changes;
                regrid = {options, grid, std::size_t(step)};
            }
            if (time == target && time < run.finalTime)
                report(false);
            if (run.output) {
                if (run.checkpointInterval > 0 &&
                    (step % run.checkpointInterval == 0 || time >= run.finalTime)) {
                    amr::writeCheckpoint(
                        grid, base + "." + std::to_string(step) + ".chk.h5", step, time,
                        std::nullopt, regrid.offset());
                }
                if (time >= run.finalTime || (run.outputEvery && step % run.outputEvery == 0)) {
                    amr::output(grid, base, step, time);
                }
            }
        }
        auto const end = grid.totals();
        checkConservation<State>(start, end);
        report(true);
        if (problem && changes) {
            std::printf("regrid_before_divB=%.10g regrid_after_divB=%.10g "
                        "regrid_before_Bn_jump=%.10g regrid_after_Bn_jump=%.10g "
                        "regrid_before_min_p=%.10g regrid_after_min_p=%.10g "
                        "regrid_energy_error_max=%.10g\n", before.divergence, after.divergence,
                before.normal, after.normal, before.minPressure, after.minPressure, regridEnergyError);
        }

        int finest = 0;
        double minRho = std::numeric_limits<double>::max(), minP = minRho;
        mhd::AlfvenError error{};
        for (std::size_t p = 0; p < grid.size(); ++p) {
            auto const &region = grid.region(p);
            auto const& cells = grid.state(p);
            finest = std::max(finest, region.level);
            double const h = 1.0 / (run.width * amr::refinementPower(region.level));
            double const volume = D == 2 ? h * h : h * h * h;
            std::optional<mhd::AlfvenCellReference<D>> wave;
            if (smooth && !problem)
                wave.emplace(h, time, eta);
            forEach(region.box, [&](auto const& point) {
                auto const i = region.box.flatten(point);
                State u;
                for (int f = 0; f < State::fieldCount(); ++f) {
                    u[f] = cells[f][0][i];
                }
                minRho = std::min(minRho, u.getDensity());
                minP = std::min(minP, u.getPressure());
                if (wave) {
                    std::array<double, D> x;
                    for (int d = 0; d < D; ++d) {
                        x[d] = (point[d] + 0.5) * h;
                    }
                    auto const local = (*wave)(u, x);
                    error.wave += volume * local.wave;
                    error.density += volume * local.density;
                }
            });
        }
        if (options.distributed) {
            std::printf("localities=%zu halo_bytes=0 halo_buffers=0 transfer_bytes=%zu "
                        "transfer_buffers=%zu remote_cells=%zu\n",
                amr::distributed::sites(), traffic.bytes, traffic.buffers, traffic.cells);
        }
        std::printf("amr dimensions=%d layout=%s patches=%zu cells=%zu finest_level=%d "
                    "layout_changes=%d stepping=%s coarse_fine_faces=%zu "
                    "fine_steps=%zu cell_updates=%zu\n",
            D, options.layout.c_str(), grid.size(), grid.cells(), finest, changes,
            options.subcycle ? "subcycle" : "synchronized", grid.coarseFineFaces(), fineSteps, updates);
        std::printf("steps=%d mass=%.15g energy=%.15g min_rho=%.10g min_p=%.10g "
                    "divB_modal_max=%.10g Bn_jump_max=%.10g\n",
            step, end[3], end[4], minRho, minP, grid.maxMagneticDivergence(), grid.maxNormalJump());
        if constexpr (smooth)
            if (!problem) std::printf("wave_l1=%.10g rho_l1=%.10g\n", error.wave, error.density);
    }

    void evolveVolumeFV(Run const& run, volume::Shock kind) {
        auto const& options = getOptions();
        if (run.order != 1 || options.hydro.mhdCleaning != MhdCleaning::ct ||
            options.hydro.integrator != "rk" || options.amr.levels || options.amr.distributed ||
            options.amr.layout != "patch" || options.amr.subcycle ||
            !run.restart.empty())
            throw std::invalid_argument("3D FV MHD requires uniform first-order RK and CT "
                                        "without AMR or checkpoints");
        if (kind == volume::Shock::ryu && run.finalTime * tests::tubeSpeed.back() >= .5)
            throw std::invalid_argument("Ryu-Jones shock reaches a prescribed reservoir");
        volume::ConstrainedGrid grid(kind, run.width);
        std::string const base(run.name);
        int step = 0;
        double time = 0;
        auto const report = [&](bool final) {
            std::string file;
            if (run.output && (final || run.outputEvery))
                file = base + (final ? "" : "." + std::to_string(step)) + ".csv";
            volume::reportFV(grid, kind, time, file);
        };
        report(false);
        while (time < run.finalTime) {
            step = checkpoint::nextCycle(step);
            double const target = kind == volume::Shock::sheet && time < 10 ?
                std::min(run.finalTime, std::floor(time) + 1) : run.finalTime;
            double const dt = grid.advance(target - time);
            if (!(time + dt > time))
                throw std::runtime_error("3D MHD time step stalled");
            time = dt == target - time ? target : time + dt;
            if (time == target || (run.output && run.outputEvery && step % run.outputEvery == 0))
                report(time == run.finalTime);
        }
        checkConservation<volume::State>(grid.expected(), grid.totals());
        std::printf("steps=%d dimensions=3 cells=%d\n", step, grid.size());
    }

    void runVolumeMHD(Run const& run, double gamma) {
        if (!getOptions().run.mode.empty() || getOptions().grid.boxLength != 1)
            throw std::invalid_argument("3D MHD benchmarks require the unit computational cube and default mode");
        auto const base = run.name.substr(0, run.name.size() - 3);
        double const expected = base == "mhd_rotor" ? 1.4 : base == "brio_wu" ? 2. : 5. / 3;
        if (std::abs(gamma - expected) > 1.e-12)
            throw std::invalid_argument("This 3D MHD benchmark requires its published hydro.gamma");
        if (base == "mhd_vortex" || base == "field_loop" || base == "fast_magnetosonic" ||
            base == "slow_magnetosonic") {
            if (run.width < 4 || run.order != 3)
                throw std::invalid_argument("3D MHD patches require width >= 4 and order 3");
            auto const kind = tests::identify(base);
            auto const state = [kind](volume::Point const& x) { return volume::smoothState(kind, x); };
            auto const potential = [kind](volume::Point const& x) { return volume::potential(kind, x); };
            evolvePatchMHD<3, 3, true>(run, state, potential, volume::background(kind), kind);
        } else if (getOptions().amr.levels || getOptions().amr.layout == "octree") {
            auto const &hydro = getOptions().hydro;
            if (run.name != "mhd_rotor_3d" || run.width < 4 || run.order != 3 ||
                hydro.gamma != 1.4 || hydro.eos != "ideal" || hydro.reconstruction != "modal" ||
                hydro.mhdSolver != RiemannSolver::hll || hydro.mhdCleaning != MhdCleaning::ct ||
                hydro.integrator != "rk" || getOptions().amr.subcycle)
                throw std::invalid_argument(
                    "3D rotor AMR requires width >= 4, ideal gas with gamma=1.4, "
                    "modal DG3, HLL, CT and synchronized RK");
            using Rotor = volume::PatchRotor;
            evolvePatchMHD<3, 3, false>(run, Rotor{}, Rotor::potential, Rotor::background());
        } else {
            evolveVolumeFV(run, volume::identify(run.name));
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
    double const eta = getOptions().hydro.magneticDiffusivity;
    if (eta) {
        if (catalog_detail::fixedMHD(run.name) || (!adaptive && run.name == "mhd_rotor_3d"))
            throw std::invalid_argument("Ohmic diffusion is unavailable for fixed-boundary or FV MHD");
        std::printf("hydro.magneticDiffusivity=%.12g resistive_backend=host\n", eta);
    }
    if (adaptive && (run.name == "brio_wu" || run.name == "ryu_jones_2a"))
        return runAmrMhdTube(run);
    if (adaptive && (run.name == "brio_wu_3d" || run.name == "ryu_jones_2a_3d" ||
        run.name == "orszag_tang_3d" || run.name == "mhd_blast_3d" ||
        run.name == "mhd_blast_axis_3d" || run.name == "current_sheet_3d"))
        return runAmrVolumeMhdTube(run);
    auto const potential = [](auto const &x) { return mhd::alfvenPotential(x); };
    if (run.name == "brio_wu") {
        evolveMHD<1, kBrioWu, false, mhd::Outflow>(run, mhd::brioWu);
    } else if (run.name == "alfven_wave") {
        auto const initial = [](auto const &x) { return mhd::alfvenWave(x); };
        if (adaptive || eta) {
            evolvePatchMHD<2, kAlfven.order, true>(run, initial, potential, mhd::alfvenBackground<2>);
        } else {
            evolveMHD<2, kAlfven, true>(run, initial);
        }
    } else if (run.name == "alfven_wave_3d") {
        evolvePatchMHD<3, kAlfven3D.order, true>(run,
            [](auto const &x) { return mhd::alfvenWave3D(x); }, potential, mhd::alfvenBackground<3>);
    } else if (run.name.ends_with("_3d")) {
        runVolumeMHD(run, gamma);
    } else if (run.name == "orszag_tang") {
        if (adaptive || eta) {
            evolvePatchMHD<2, kOrszagTang.order, false>(
                run, mhd::orszagTang, mhd::orszagTangPotential, {});
        } else {
            evolveMHD<2, kOrszagTang>(run, mhd::orszagTang);
        }
    } else {
        double const expected = run.name == "mhd_rotor" ? 1.4 : 5. / 3;
        if (std::abs(gamma - expected) > 1.e-12)
            throw std::invalid_argument("This MHD benchmark requires its published hydro.gamma");
        if (run.name == "ryu_jones_2a") {
            if (run.finalTime * tests::tubeSpeed.back() >= 0.5)
                throw std::invalid_argument("Ryu-Jones shock reaches a prescribed reservoir");
            evolveMHD<1, kBrioWu, false, tests::Reservoir>(run, tests::ryuJones);
            return;
        }
        auto const problem = tests::identify(run.name);
        if (run.width < 4 || (problem == tests::Case::sheet && run.width % 4))
            throw std::invalid_argument("MHD requires width >= 4 and a multiple of 4 for sheets");
        auto const state = [problem](tests::Point const& x) { return tests::initial(problem, x); };
        auto const az = [problem](tests::Point const& x) { return tests::potential(problem, x); };
        auto const b = tests::background(problem);
        if (tests::smooth(problem))
            evolvePatchMHD<2, 3, true>(run, state, az, b, problem);
        else
            evolvePatchMHD<2, 2, false>(run, state, az, b, problem);
    }
}

}    // namespace problems
