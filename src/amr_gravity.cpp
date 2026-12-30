// Periodic 3D Euler-Poisson driver using the patch hydro step and AMR restart.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "amr_gas.hpp"
#include "amr_gravity.hpp"
#include "amr_io.hpp"
#include "amr_launch.hpp"
#include "amr_lpt.hpp"
#include "amr_regrid.hpp"
#include "amr_resident.hpp"
#include "amr_star_formation.hpp"
#include "amr_wave.hpp"
#include "constants.hpp"
#include "dark_matter_run.hpp"
#include "euler_state.hpp"
#include "hydro_problems.hpp"
#include "literature_gravity.hpp"
#include "options.hpp"
#include "pending_output.hpp"
#include "problems.hpp"
#include "rockstar.hpp"

namespace problems {
namespace {

    using std::numbers::pi;

    struct PeriodicProblem {
        bool slab, unstable, wave, cosmology;
        double length, constant;

        explicit PeriodicProblem(Run const &run)
          : slab(run.name == "gravitating_slab")
          , unstable(run.name == "jeans_unstable")
          , wave(slab || unstable || run.name == "jeans_stable")
          , cosmology(run.name == "cosmology_3d")
          , length(slab ? 6 * pi : (wave ? 3 : 1))
          , constant(slab ? 1 / (4 * pi) : (wave ? pi * (unstable ? 2.25 : 0.25) : 1)) {
            if (cosmology) {
                auto const &options = getOptions();
                length = options.lptEpoch * options.grid.boxLength;
                constant = getCodeConstants().g;
                if (!(options.lptEpoch > 0 && length > 0 && std::isfinite(length))) {
                    throw std::invalid_argument("Invalid 2LPT epoch or physical box length");
                }
            }
        }
    };

    void writeBirths(std::string const &base, int step, std::size_t first,
        std::span<star_formation::Birth const> births, ResidentSession *session) {
        std::string const path = base + "." + std::to_string(step) + ".stars.csv";
        output_detail::PendingOutput pending(path + ".tmp");
        std::ofstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(pending.path, std::ios::noreplace);
        pending.owned = true;
        out << std::setprecision(17) << "id,creation_time,dynamical_time,metallicity\n";
        auto const write = [&](std::span<star_formation::Birth const> block) {
            for (auto const &star : block)
                out << first++ << ',' << star.time << ',' << star.dynamicalTime << ',' << star.metallicity << '\n';
        };
        if (session) {
            std::vector<star_formation::Birth> buffer(std::min(session->blockSize(), session->starCount()));
            while (first < session->count()) {
                auto const block = std::span(buffer).first(std::min(buffer.size(), session->count() - first));
                session->fetchBirths(first, block);
                write(block);
            }
        } else {
            write(births);
        }
        out.close();
        pending.publish(path);
    }

    template <typename Mesh>
    void evolve(Run const &run, PeriodicProblem const &problem) {
        auto const &options = getOptions().amr;
        auto const mode = options.layout == "octree" ? amr::LayoutMode::octree :
                                                      amr::LayoutMode::patch;
        constexpr bool owned = requires { typename Mesh::Owner; };
        Mesh mesh(run.width, options.levels, mode, options.blockSize, getOptions().grid.omega);
        auto const stepping = options.subcycle ? amr::TimeStepping::subcycle :
                                                 amr::TimeStepping::synchronized;
        bool const mixed = getOptions().gravity.darkMatter;
        std::string const base = std::string(run.name) + (mixed ? "_gravity_dm" : "_gravity");
        std::vector<dark_matter::Particle> particles;
        auto const method = getOptions().gravity.solver;
        std::optional<ResidentSession> session;
        if constexpr (owned) {
            if (mixed) session.emplace();
        }
        auto const &formation = getOptions().starFormation;
        star_formation::Population stars;
        amr::GravityCheckpoint const metadata{problem.length, problem.constant,
            mixed && !session ? &particles : nullptr, method, session ? &*session : nullptr,
            formation.enabled ? &stars : nullptr};
        int step = 0, changes = 0, regridOffset = 0;
        size_t fineSteps = 0, updates = 0;
        double time = 0;
        int const species = getOptions().hydro.species;
        if (!run.restart.empty()) {
            auto const saved = amr::readCheckpoint(
                mesh, run.restart, run.finalTime, metadata, species, &regridOffset);
            time = saved.time;
            step = saved.cycle;
        } else {
            if (mixed && !problem.cosmology) {
                particles = initialParticles(getOptions(), problem.length);
            }
            if constexpr (owned) {
                mesh.create();
                if (problem.cosmology) {
                    auto const projection = gasProjection(mesh.baseWidth(), problem.length);
                    session->initialize(mesh.baseWidth(), problem.length, problem.constant,
                        projection.internal);
                } else if (mixed) {
                    session->beginRead(particles.size());
                    session->load(0, particles);
                    std::vector<dark_matter::Particle>().swap(particles);
                }
                mesh.initialize(problem.length);
            } else if (problem.cosmology) {
                particles = initialGasAndMatter(mesh, problem.length, problem.constant);
            } else if (problem.wave) {
                mesh.initialize([&](auto x) { return waveGas(x, problem.length, problem.slab, problem.unstable); });
            } else if (run.name == "sedov_3d") {
                mesh.initialize([&](auto const &x) { return sedov3D(x, run.width); });
            } else {
                mesh.initialize(initSodShockTube<double, 3>);
            }
            if constexpr (!owned) {
                if (species) mesh.initializeSpecies(species);
            }
            while (changes < mesh.maxLevel() && mesh.adapt(options.threshold)) {
                ++changes;
            }
        }
        amr::RegridSchedule regrid(options, mesh, regridOffset);
        using LocalMesh = std::conditional_t<owned, amr::Hydro3D, Mesh>;
        std::optional<amr::PeriodicGravity<LocalMesh>> gravity;
        amr::distributed::Result report;
        if constexpr (owned) {
            if (time >= run.finalTime)
                report = mesh.advance(time, time, 0, problem.length, problem.constant, false);
        } else {
            gravity.emplace(mesh, problem.length, problem.constant, particles, method);
            report.initialPotential = gravity->potentialEnergy();
        }
        auto const initial = mesh.totals();
        std::size_t const coldCount = session ? session->count() - session->starCount() :
                                                particles.size() - stars.births.size();
        double const volume = problem.length * problem.length * problem.length;
        // Reuse the exact ordered totals when CSV output already visits
        // the current state. Output-disabled runs exchange only diagnostics.
        std::optional<ParticleTotals> recorded;
        auto const totals = [&] {
            if (recorded) return *recorded;
            return session ? session->totals() : ParticleTotals(particles);
        };
        auto const &opts = getOptions();
        rockstar::Frame frame{opts.grid.boxLength, problem.constant, {}};
        if (problem.cosmology && opts.rockstar.enabled && run.output) {
            auto const &bg = opts.lpt.background;
            frame.background = bg.expansion(opts.lptEpoch);
            frame.coldFraction = bg.omegaC / (bg.omegaB + bg.omegaC);
            if (!(frame.coldFraction > 0))
                throw std::invalid_argument("ROCKSTAR requires cold matter");
        }
        rockstar::Series halos(opts.rockstar, frame);
        auto const snapshot = [&](bool restart) {
            amr::output(mesh, base, step, time, restart, mixed ? problem.length : 1.);
            if (session) {
                recorded = session->snapshot(base, {step, time, {1., 0.}}, halos);
            } else if (mixed) {
                particleSnapshot(base, {step, time, {1., 0.}}, particles);
                halos.write(base, {step, time, {1., 0.}}, std::span(particles).first(coldCount));
            }
            if (formation.enabled)
                writeBirths(base, step, coldCount, stars.births, session ? &*session : nullptr);
        };
        if (run.output && session) snapshot(!run.restart.empty());
        auto const initialDM = totals();
        std::optional<star_formation::Model> model;
        if (formation.enabled) {
            if (problem.cosmology && run.restart.empty())
                stars.referenceDensity = initial[3] + double(initialDM.mass / volume);
            model = star_formation::makeModel(opts, problem.constant, stars.referenceDensity, problem.cosmology);
        }
        if (run.output && !session) snapshot(!run.restart.empty());
        auto const accumulate = [&report](amr::distributed::Result const &result) {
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
            report.particleMigrations += result.particleMigrations;
            report.remoteParticleSteps += result.remoteParticleSteps;
            report.poissonCells += result.poissonCells;
            report.remotePoissonCells += result.remotePoissonCells;
            report.poissonCycles += result.poissonCycles;
            report.poissonBytes += result.poissonBytes;
            report.poissonPackets += result.poissonPackets;
            report.gpuPoissonCells += result.gpuPoissonCells;
        };
        auto const advance = [&] {
            recorded.reset();
            int const count = amr::distributed::batchLimit(step, options, run, regrid);
            amr::distributed::Result result;
            if constexpr (owned) {
                result = mesh.advance(time, run.finalTime, count, problem.length, problem.constant,
                    regrid.due(step + count), nullptr, stars.referenceDensity);
            } else {
                result = gravity->advanceBatch(time, run.finalTime, model ? 1 : count, stepping, bool(model));
                if (model) {
                    double const cooling = formation.coolingTime < 0 ?
                        std::numeric_limits<double>::infinity() : formation.coolingTime;
                    if (star_formation::form(mesh, problem.length, result.time, result.time - time,
                            *model, stars, particles, [&] { gravity.reset(); },
                            [cooling](auto, auto) { return cooling; }))
                        gravity.emplace(mesh, problem.length, problem.constant, particles, method);
                }
            }
            time = result.time;
            step += result.cycles;
            fineSteps += result.fineSteps;
            updates += result.updates;
            if (options.distributed) accumulate(result);
        };
        while (time < run.finalTime) {
            advance();
            if (regrid.due(step)) {
                int const before = changes;
                if constexpr (owned) {
                    amr::distributed::Result refreshed;
                    if (mesh.adapt(options.threshold, &refreshed, time, problem.length, problem.constant)) {
                        ++changes;
                        accumulate(refreshed);
                    }
                } else {
                    changes += gravity->adapt(options.threshold, false);
                }
                if (changes != before) regrid = {options, mesh, std::size_t(step)};
            }
            if (run.output) {
                if (run.checkpointInterval &&
                    (step % run.checkpointInterval == 0 || time >= run.finalTime)) {
                    if (gravity) gravity->publish();
                    amr::writeCheckpoint(
                        mesh, base + "." + std::to_string(step) + ".chk.h5", step, time,
                        metadata, regrid.offset());
                }
                if (time >= run.finalTime || (run.outputEvery && step % run.outputEvery == 0)) {
                    if (gravity) gravity->publish();
                    snapshot(false);
                }
            }
        }
        if (gravity) {
            gravity->publish();
            report.finalPotential = gravity->potentialEnergy();
            report.poissonWidth = gravity->width();
            report.residual = gravity->residual();
        }
        int finest = 0;
        for (size_t p = 0; p < mesh.size(); ++p) {
            finest = std::max(finest, mesh.region(p).level);
        }
        auto const final = mesh.totals();
        // Gas totals and potential energy are per physical volume. Momentum
        // can pass between species. Formation also transfers gas mass to stars.
        auto const finalDM = totals();
        if (!model && initialDM.mass != finalDM.mass) {
            throw std::runtime_error("Dark matter mass changed during AMR evolution");
        }
        double const startingEnergy = initial[4] + initialDM.kinetic / volume + report.initialPotential;
        double const energy = final[4] + finalDM.kinetic / volume + report.finalPotential;
        for (int f = 0; f < 4; ++f) {
            double const change = final[f] - initial[f] +
                (f < 3 ? (finalDM.momentum[f] - initialDM.momentum[f]) / volume :
                    double((finalDM.mass - initialDM.mass) / volume));
            if (!(std::abs(change) <= 1.e-9 * std::max(1., std::abs(initial[f])))) {
                throw std::runtime_error("Periodic AMR gravity mass or momentum conservation failed");
            }
        }
        if (options.distributed) {
            std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                        "transfer_buffers=%zu gravity_bytes=%zu gravity_buffers=%zu "
                        "poisson_cells=%zu remote_poisson_cells=%zu poisson_cycles=%zu "
                        "poisson_bytes=%zu poisson_buffers=%zu",
                amr::distributed::sites(), report.bytes, report.packets, report.transferBytes,
                report.transferPackets, report.gravityBytes, report.gravityPackets,
                report.poissonCells, report.remotePoissonCells, report.poissonCycles,
                report.poissonBytes, report.poissonPackets);
            if (report.gpuPoissonCells)
                std::printf(" gpu_poisson_cells=%zu", report.gpuPoissonCells);
            if (mixed) {
                std::printf(" particle_migrations=%zu remote_particle_steps=%zu",
                    report.particleMigrations, report.remoteParticleSteps);
            }
            std::putchar('\n');
        }
        std::printf("amr dimensions=3 layout=%s patches=%zu cells=%zu finest_level=%d "
                    "layout_changes=%d stepping=%s fine_steps=%zu cell_updates=%zu\n",
            options.layout.c_str(), mesh.size(), mesh.cells(), finest, changes,
            options.subcycle ? "subcycle" : "synchronized", fineSteps, updates);
        std::printf("gravity=periodic poisson_width=%d ", report.poissonWidth);
        if (method != gravity::Method::multigrid)
            std::printf("solver=%s ", gravity::methodName(method));
        else
            std::printf("residual=%.9g ", report.residual);
        std::printf("steps=%d mass=%.15g energy=%.15g potential_energy=%.15g "
                    "total_energy_change=%.9g\n",
            step, final[3], final[4], report.finalPotential, energy - startingEnergy);
        if (model) {
            long double mass = session ? session->stellarMass() : 0;
            if (!session)
                for (auto const &body : std::span(particles).subspan(coldCount)) mass += body.mass;
            std::printf("stars=%zu stellar_mass=%.15Lg dark_matter_particles=%zu\n",
                session ? session->starCount() : stars.births.size(), mass, coldCount);
        }
        if constexpr (owned) mesh.report();
        if (session) {
            std::printf("resident_particles=%zu console_owned_particles=%zu console_io_peak=%zu\n",
                session->count(), amr::distributed::resident->bodies.size(), session->peak());
        }
        if (mixed) {
            std::printf("particles=%zu particle_mass=%.15Lg particle_kinetic=%.15g "
                        "particle_px=%.15g particle_py=%.15g particle_pz=%.15g\n",
                session ? session->count() : particles.size(), finalDM.mass, finalDM.kinetic, finalDM.momentum[0],
                finalDM.momentum[1], finalDM.momentum[2]);
        } else if (problem.wave) {
            double error = 0;
            if constexpr (owned) {
                error = mesh.densityError(time);
            } else {
                for (std::size_t p = 0; p < mesh.size(); ++p)
                    error += waveError(mesh, p, time, problem.slab, problem.unstable);
            }
            std::printf("density_l1=%.9g\n", error);
        }
    }

}    // namespace

void runAmrGravity(Run const &run) {
    if (getOptions().amr.distributed)
        amr::distributed::PeriodicPoisson::checkMethod(gravity::meshMethod(getOptions().gravity.solver));
    PeriodicProblem const problem(run);
    if (!problem.wave && !problem.cosmology && run.name != "sod_3d" && run.name != "sedov_3d") {
        throw std::invalid_argument("AMR self-gravity requires a periodic 3D hydro problem");
    }
    if (run.order != kHydro.order || getOptions().grid.omega.rotating() ||
        (!problem.cosmology && getOptions().grid.boxLength != 1) || getOptions().hydro.eos != "ideal") {
        throw std::invalid_argument("AMR self-gravity requires stationary order-3 ideal gas hydro "
                                    "with the problem's original domain");
    }
    if (getOptions().amr.distributed) {
        if (run.integrator == "ader") evolve<ResidentMesh<amr::AderHydro3D>>(run, problem);
        else evolve<ResidentMesh<amr::Hydro3D>>(run, problem);
    } else if (run.integrator == "ader") {
        evolve<amr::AderHydro3D>(run, problem);
    } else {
        evolve<amr::Hydro3D>(run, problem);
    }
}

}    // namespace problems
