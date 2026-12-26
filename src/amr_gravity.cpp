// Periodic 3D Euler-Poisson driver using the patch hydro step and AMR restart.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>

#include "amr_gravity.hpp"
#include "amr_io.hpp"
#include "amr_launch.hpp"
#include "checkpoint.hpp"
#include "euler_state.hpp"
#include "hydro_problems.hpp"
#include "literature_gravity.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems {
namespace {

    using std::numbers::pi;

    struct PeriodicProblem {
        bool slab, unstable, wave;
        double length, constant;

        explicit PeriodicProblem(Run const &run)
          : slab(run.name == "gravitating_slab")
          , unstable(run.name == "jeans_unstable")
          , wave(slab || unstable || run.name == "jeans_stable")
          , length(slab ? 6 * pi : (wave ? 3 : 1))
          , constant(slab ? 1 / (4 * pi) : (wave ? pi * (unstable ? 2.25 : 0.25) : 1)) {}

        auto initial(self_gravity::Vec x) const {
            for (double &coordinate : x) {
                coordinate = length * (coordinate - 0.5);
            }
            auto const w = self_gravity::periodicGas(x, 0., slab, unstable);
            using Gas = EulerStateHLLC<double, 3>;
            double const heat = w.pressure * Gas::kInverseGammaMinusOne;
            return Gas({w.rho * w.velocity[0], w.rho * w.velocity[1], w.rho * w.velocity[2],
                w.rho, heat + 0.5 * w.rho * self_gravity::norm2(w.velocity), Gas::entropyTracer(heat)});
        }

        // Integrate each Fourier component on the actual leaf volume.
        double densityError(auto const &mesh, double time) const {
            double sum = 0;
            for (size_t p = 0; p < mesh.size(); ++p) {
                auto const &[level, box] = mesh.region(p);
                int const n = mesh.baseWidth() << level;
                auto const &rho = mesh.state(p).getDensity()[0];
                auto const average = [n](int harmonic) {
                    double const u = pi * harmonic / n;
                    double const b = std::sin(2 * u) / (2 * u);
                    return std::sin(u) / u * b * b;
                };
                double const a = average(1), b = average(2);
                double const amplitude = unstable ? 1.e-6 * std::exp(2 * pi * std::sqrt(1.25) * time) :
                                                    1.e-6;
                double error = 0;
                forEach(box, [&](auto x) {
                    double const phase = 2 * pi * ((x[0] + 2 * x[1] + 2 * x[2] + 2.5) / n - 2.5);
                    double const exact = slab ?
                        1 + 0.3 * a * std::cos(phase - 2 * time / 3) +
                            0.03 * b * std::cos(2 * phase - 4 * time / 3) :
                        1 + amplitude * a *
                            std::sin(phase + (unstable ? 0 : 2 * pi * std::sqrt(0.75) * time));
                    error += std::abs(rho[box.flatten(x)] - exact);
                });
                sum += error / (double(n) * n * n);
            }
            return sum;
        }
    };

    template <typename Mesh>
    void evolve(Run const &run, PeriodicProblem const &problem) {
        auto const &options = getOptions().amr;
        auto const mode = options.layout == "octree" ? amr::LayoutMode::octree :
                                                      amr::LayoutMode::patch;
        Mesh mesh(run.width, options.levels, mode, options.blockSize, getOptions().grid.omega);
        auto const stepping = options.subcycle ? amr::TimeStepping::subcycle :
                                                 amr::TimeStepping::synchronized;
        std::string const base = std::string(run.name) + "_gravity";
        amr::GravityCheckpoint const metadata{problem.length, problem.constant};
        int step = 0, changes = 0;
        size_t fineSteps = 0, updates = 0;
        double time = 0;
        if (!run.restart.empty()) {
            auto const saved = amr::readCheckpoint(mesh, run.restart, run.finalTime, metadata);
            time = saved.time;
            step = saved.cycle;
        } else {
            if (problem.wave) {
                mesh.initialize([&](auto x) { return problem.initial(x); });
            } else if (run.name == "sedov_3d") {
                mesh.initialize([&](auto const &x) { return sedov3D(x, run.width); });
            } else {
                mesh.initialize(initSodShockTube<double, 3>);
            }
            while (changes < mesh.maxLevel() && mesh.adapt(options.threshold)) {
                ++changes;
            }
        }
        std::optional<amr::PeriodicGravity<Mesh>> gravity;
        amr::distributed::Result report;
        if (!options.distributed || time >= run.finalTime) {
            gravity.emplace(mesh, problem.length, problem.constant);
            report.initialPotential = gravity->potentialEnergy();
        }
        auto const initial = mesh.totals();
        if (run.output) {
            amr::output(mesh, base, step, time, !run.restart.empty());
        }
        auto const advance = [&] {
            if (!options.distributed) {
                step = checkpoint::nextCycle(step);
                double const dt = gravity->advance(time, run.finalTime, stepping);
                time = Mesh::Grid::stepEndTime(time, dt, run.finalTime);
                fineSteps += mesh.lastFineSteps();
                updates += mesh.lastCellUpdates();
                return;
            }
            int const count = amr::distributed::batchLimit(step, options, run);
            auto const result = amr::distributed::advance(mesh, time, run.finalTime, count,
                stepping, problem.length, problem.constant);
            time = result.time;
            step += result.cycles;
            fineSteps += result.fineSteps;
            updates += result.updates;
            if (!report.poissonWidth) {
                report.initialPotential = result.initialPotential;
            }
            report.finalPotential = result.finalPotential;
            report.residual = result.residual;
            report.poissonWidth = result.poissonWidth;
            report.bytes += result.bytes;
            report.packets += result.packets;
            report.transferBytes += result.transferBytes;
            report.transferPackets += result.transferPackets;
            report.gravityBytes += result.gravityBytes;
            report.gravityPackets += result.gravityPackets;
        };
        while (time < run.finalTime) {
            advance();
            if (options.regridInterval && step % options.regridInterval == 0) {
                if (!options.distributed) {
                    changes += gravity->adapt(options.threshold);
                } else if (mesh.adapt(options.threshold)) {
                    ++changes;
                    // Normally the next interval solves on the new layout.
                    // A final remap also needs fresh energy diagnostics.
                    if (time >= run.finalTime) {
                        gravity.emplace(mesh, problem.length, problem.constant);
                    }
                }
            }
            if (run.output) {
                if (run.checkpointInterval &&
                    (step % run.checkpointInterval == 0 || time >= run.finalTime)) {
                    amr::writeCheckpoint(
                        mesh, base + "." + std::to_string(step) + ".chk.h5", step, time, metadata);
                }
                if (time >= run.finalTime || (run.outputEvery && step % run.outputEvery == 0)) {
                    amr::output(mesh, base, step, time);
                }
            }
        }
        if (gravity) {
            report.finalPotential = gravity->potentialEnergy();
            report.poissonWidth = gravity->width();
            report.residual = gravity->residual();
        }
        int finest = 0;
        for (size_t p = 0; p < mesh.size(); ++p) {
            finest = std::max(finest, mesh.region(p).level);
        }
        auto const final = mesh.totals();
        double const startingEnergy = initial[4] + report.initialPotential;
        double const energy = final[4] + report.finalPotential;
        for (int f = 0; f < 4; ++f) {
            if (!(std::abs(final[f] - initial[f]) <= 1.e-9 * std::max(1., std::abs(initial[f])))) {
                throw std::runtime_error("Periodic AMR gravity mass or momentum conservation failed");
            }
        }
        if (options.distributed) {
            std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                        "transfer_buffers=%zu gravity_bytes=%zu gravity_buffers=%zu\n",
                amr::distributed::sites(), report.bytes, report.packets, report.transferBytes,
                report.transferPackets, report.gravityBytes, report.gravityPackets);
        }
        std::printf("amr dimensions=3 layout=%s patches=%zu cells=%zu finest_level=%d "
                    "layout_changes=%d stepping=%s fine_steps=%zu cell_updates=%zu\n",
            options.layout.c_str(), mesh.size(), mesh.cells(), finest, changes,
            options.subcycle ? "subcycle" : "synchronized", fineSteps, updates);
        std::printf("gravity=periodic poisson_width=%d residual=%.9g steps=%d mass=%.15g "
                    "energy=%.15g potential_energy=%.15g total_energy_change=%.9g\n",
            report.poissonWidth, report.residual, step, final[3], final[4], report.finalPotential,
            energy - startingEnergy);
        if (problem.wave) {
            std::printf("density_l1=%.9g\n", problem.densityError(mesh, time));
        }
    }

}    // namespace

void runAmrGravity(Run const &run) {
    PeriodicProblem const problem(run);
    if (!problem.wave && run.name != "sod_3d" && run.name != "sedov_3d") {
        throw std::invalid_argument("AMR self-gravity requires a periodic 3D hydro problem");
    }
    if (run.order != kHydro.order || getOptions().grid.omega.rotating() ||
        getOptions().grid.boxLength != 1 || getOptions().hydro.eos != "ideal") {
        throw std::invalid_argument("AMR self-gravity requires stationary order-3 ideal gas hydro "
                                    "with the problem's original domain");
    }
    if (run.integrator == "ader") {
        evolve<amr::AderHydro3D>(run, problem);
    } else {
        evolve<amr::Hydro3D>(run, problem);
    }
}

}    // namespace problems
