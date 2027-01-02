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

#include "abel_frame.hpp"
#include "amr_frame.hpp"
#include "amr_gas.hpp"
#include "amr_gravity.hpp"
#include "amr_io.hpp"
#include "amr_launch.hpp"
#include "amr_light_io.hpp"
#include "amr_lpt.hpp"
#include "amr_regrid.hpp"
#include "amr_resident.hpp"
#include "amr_star_formation.hpp"
#include "amr_stellar_light.hpp"
#include "amr_wave.hpp"
#include "constants.hpp"
#include "dark_matter_run.hpp"
#include "euler_state.hpp"
#include "hydro_initial.hpp"
#include "hydro_problems.hpp"
#include "literature_gravity.hpp"
#include "options.hpp"
#include "pending_output.hpp"
#include "problems.hpp"
#include "rockstar.hpp"

namespace problems {
namespace {

    using std::numbers::pi;

    // One radiation cell per active gas cell. Reuse the resident M1
    // remapper and bounded checkpoint stream with the gas patch table.
    struct StellarLight : amr::distributed::ResidentLight {
        using ResidentLight::ResidentLight;

        void follow(auto const &mesh) {
            Layout layout;
            layout.reserve(mesh.size());
            for (std::size_t p = 0; p < mesh.size(); ++p) layout.push_back(mesh.region(p));
            if (key()) regrid(layout);
            else initialize(&layout);
        }

        template <bool writing>
        void transfer(Layout const &layout, hsize_t total, auto const &dataset) {
            amr::detail::transferLight<writing>(*this, layout, total, dataset, "stellar_uv_moments");
        }
    };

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
#ifdef OCTOII_REACTIVE_HYDRO
            auto const &opts = getOptions();
            if (opts.burn.hydro) {
                // G has units of inverse density times inverse time squared.
                long double const seconds = opts.burn.timeUnit;
                long double const g = seconds * seconds * getCgsConstants().g * opts.hydro.densityUnit;
                if (!(g >= std::numeric_limits<double>::min() && g <= std::numeric_limits<double>::max()))
                    throw std::invalid_argument("Burn units give an unrepresentable gravity constant");
                constant = double(g);
            }
#endif
            if (getOptions().abel.hydro && !cosmology)
                constant = abel_frame::abelGravityConstant(getOptions());
            if (cosmology) {
                auto const &options = getOptions();
                length = options.grid.boxLength;
                if (!options.grid.scale.enabled()) length *= options.lptEpoch;
                constant = getCodeConstants().g;
                if (!(options.lptEpoch > 0 && length > 0 && std::isfinite(length))) {
                    throw std::invalid_argument("Invalid 2LPT epoch or box length");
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
        pending.open(out);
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
        constexpr bool helmholtz = requires { requires Mesh::State::kHelmholtz; };
        auto const &scale = getOptions().grid.scale;
        cosmology::State end{1., 0.};
        if (scale.enabled()) {
            // Check the requested endpoint before allocating the mesh or writing output.
            end = scale.at(run.finalTime);
            AmrFrame::supercomovingFactors(end.a);
        }
        Mesh mesh(run.width, options.levels, mode, options.blockSize, getOptions().grid.omega, scale);
        auto const stepping = options.subcycle ? amr::TimeStepping::subcycle :
                                                 amr::TimeStepping::synchronized;
        bool const mixed = getOptions().gravity.darkMatter;
        bool const isolated = getOptions().gravity.isolated;
        std::string const base = (helmholtz ? "helmholtz_" : "") + std::string(run.name) +
            (mixed ? "_gravity_dm" : isolated ? "_gravity_isolated" : "_gravity");
        std::vector<dark_matter::Particle> particles;
        auto const method = getOptions().gravity.solver;
        std::optional<ResidentSession> session;
        if constexpr (owned) {
            if (mixed) session.emplace();
        }
        auto const &formation = getOptions().starFormation;
        star_formation::Population stars;
        std::optional<StellarLight> light;
        if (formation.radiativeFeedback)
            light.emplace(run.width, options.levels, mode, options.blockSize, options.subcycle);
        auto *uv = light ? &*light : nullptr;
        amr::GravityCheckpoint const metadata{problem.length, problem.constant,
            mixed && !session ? &particles : nullptr, method, session ? &*session : nullptr,
            formation.enabled ? &stars : nullptr, isolated};
        int step = 0, changes = 0, regridOffset = 0;
        size_t fineSteps = 0, updates = 0;
        double time = 0;
        int const species = getOptions().hydro.species;
        if (!run.restart.empty()) {
            auto const saved = amr::readCheckpoint(
                mesh, run.restart, run.finalTime, metadata, species, &regridOffset, nullptr, uv);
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
            } else if constexpr (helmholtz) {
                initializePatchGas(mesh, run.name);
            } else if (problem.cosmology) {
                particles = initialGasAndMatter(mesh, problem.length, problem.constant);
            } else if (problem.wave) {
                mesh.initialize([&](auto x) { return waveGas(x, problem.length, problem.slab, problem.unstable); });
            } else if (run.name == "sedov_3d") {
                mesh.initialize([&](auto const &x) { return sedov3D(x, run.width); });
            } else {
                mesh.initialize(initSodShockTube<double, 3>);
            }
            if constexpr (!owned && !helmholtz) {
                initializeSpecies(mesh);
            }
            while (changes < mesh.maxLevel() && mesh.adapt(options.threshold)) {
                ++changes;
            }
            if (uv) uv->follow(mesh);
        }
        amr::RegridSchedule regrid(options, mesh, regridOffset);
        using LocalMesh = std::conditional_t<owned, amr::Hydro3D, Mesh>;
        std::optional<amr::PeriodicGravity<LocalMesh>> gravity;
        amr::distributed::Result report;
        if constexpr (owned) {
            if (time >= run.finalTime)
                report = mesh.advance(time, time, 0, problem.length, problem.constant, false);
        } else {
            gravity.emplace(mesh, problem.length, problem.constant, particles, method, isolated);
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
        double const startScale = scale.enabled() ? scale.at(time).a : 1.;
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
            auto const epoch = scale.enabled() ? scale.at(time) : cosmology::State{1., 0.};
            amr::output(mesh, base, step, time, restart, mixed ? problem.length : 1.);
            if (session) {
                recorded = session->snapshot(base, {step, time, epoch}, halos);
            } else if (mixed) {
                particleSnapshot(base, {step, time, epoch}, particles);
                halos.write(base, {step, time, epoch}, std::span(particles).first(coldCount));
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
        // Only a restart can have pre-existing UV momentum. The fresh
        // background and the normal-star emission are both isotropic.
        std::array<double, 5> initialUV{};
        if (formation.radiationPressure && !run.restart.empty())
            uv->addTotals(initialUV, opts.radiation.clightRsla, model->feedback.lightSpeed);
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
                if constexpr (helmholtz)
                    report.sourceHeat += result.sourceHeat;
            } else {
                result = gravity->advanceBatch(time, run.finalTime, model ? 1 : count, stepping, bool(model));
                if constexpr (helmholtz) {
                    report.sourceHeat += result.sourceHeat;
                } else if (model) {
                    double const cooling = formation.coolingTime < 0 ?
                        std::numeric_limits<double>::infinity() : formation.coolingTime;
                    double const dt = result.time - time;
                    auto *moments = uv ? &amr::distributed::lightMesh(uv->key()) : nullptr;
                    if (star_formation::form(mesh, problem.length, result.time, dt,
                            *model, stars, particles, [&] { gravity.reset(); },
                            [cooling](auto, auto) { return cooling; }, moments))
                        gravity.emplace(mesh, problem.length, problem.constant, particles, method);
                    if (uv) stellar::advanceUV(mesh, problem.length, dt, model->feedback, !stars.births.empty());
                }
            }
            if (opts.abel.hydro)
                report.sourceHeat += result.sourceHeat;
            if (scale.enabled())
                report.expansionWork += result.expansionWork;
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
                if (changes != before) {
                    if (uv) uv->follow(mesh);
                    regrid = {options, mesh, std::size_t(step)};
                }
            }
            if (run.output) {
                if (run.checkpointInterval &&
                    (step % run.checkpointInterval == 0 || time >= run.finalTime)) {
                    if (gravity) gravity->publish();
                    amr::writeCheckpoint(
                        mesh, base + "." + std::to_string(step) + ".chk.h5", step, time,
                        metadata, regrid.offset(), std::nullopt, uv);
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
        // Totals use the hydro frame. In scaled coordinates the binding term is a W. Momentum
        // can pass between species. Formation also transfers gas mass to stars.
        auto const finalDM = totals();
        if (!model && initialDM.mass != finalDM.mass) {
            throw std::runtime_error("Dark matter mass changed during AMR evolution");
        }
        std::array<double, 5> finalUV{};
        if (uv) uv->addTotals(finalUV, opts.radiation.clightRsla, model->feedback.lightSpeed);
        double const startingEnergy = initial[4] + initialDM.kinetic / volume + startScale * report.initialPotential;
        double const energy = final[4] + finalDM.kinetic / volume + end.a * report.finalPotential;
        for (int f = 0; f < 4; ++f) {
            double const radiation = formation.radiationPressure && f < 3 ? finalUV[f] - initialUV[f] : 0.;
            double const change = final[f] - initial[f] + radiation +
                (f < 3 ? (finalDM.momentum[f] - initialDM.momentum[f]) / volume :
                    double((finalDM.mass - initialDM.mass) / volume));
            if (!(std::abs(change) <= 1.e-9 * std::max(1., std::abs(initial[f])))) {
                throw std::runtime_error("AMR gravity mass or momentum conservation failed");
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
        std::printf("gravity=%s poisson_width=%d ",
            isolated ? "isolated boundary=james gas=periodic" : "periodic", report.poissonWidth);
        if (method != gravity::Method::multigrid)
            std::printf("solver=%s ", gravity::methodName(method));
        else
            std::printf("residual=%.9g ", report.residual);
        std::printf("steps=%d mass=%.15g energy=%.15g potential_energy=%.15g "
                    "total_energy_change=%.9g\n",
            step, final[3], final[4], end.a * report.finalPotential, energy - startingEnergy);
        if (uv) {
            double const ratio = opts.radiation.clightRsla;
            double const background = ratio * amr::distributed::darkEnergyFloor;
            std::printf("stellar_uv_energy=%.17g\n", volume * std::max(0., finalUV[4] - background));
        }
        if (opts.abel.hydro) {
            std::printf("abel_heat=%.17g gravity_constant=%.17g energy_balance_error=%.17g\n",
                report.sourceHeat, problem.constant, (energy - startingEnergy) - report.sourceHeat - report.expansionWork);
            if (problem.cosmology)
                std::printf("abel_redshift=%.17g\n",
                    scale.enabled() ? 1. / end.a - 1. : opts.abel.field.redshift);
        }
        if (scale.enabled())
            std::printf("scale_factor=%.17g adot=%.17g expansion_work=%.17g\n",
                end.a, end.adot, report.expansionWork);
        if constexpr (helmholtz) {
            double const error = (energy - startingEnergy) - report.sourceHeat;
            if (getOptions().reacting())
                std::printf("nuclear_heat=%.17g\n", report.sourceHeat);
            std::printf("gravity_constant=%.17g energy_balance_error=%.17g\n", problem.constant, error);
            if (!(std::abs(error) <= 1.e-10 * std::max({1., std::abs(initial[4]), std::abs(final[4]),
                    std::abs(report.initialPotential), std::abs(report.finalPotential)})))
                throw std::runtime_error("Helmholtz gas, gravity and source energy do not balance");
        }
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
    auto const &opts = getOptions();
    if (run.order != kHydro.order || opts.grid.omega.rotating() ||
        (!problem.cosmology && opts.grid.boxLength != 1)) {
        throw std::invalid_argument("AMR self-gravity requires nonrotating order-3 hydro "
                                    "with the problem's original domain");
    }
#ifdef OCTOII_HELMHOLTZ
    if (opts.hydro.eos == "helmholtz") {
        if (problem.wave || problem.cosmology || opts.gravity.darkMatter ||
            opts.starFormation.enabled || run.integrator != "rk" || run.srhd)
            throw std::invalid_argument("Helmholtz gravity requires Newtonian RK gas on sod_3d or sedov_3d");
        reportHelmholtz();
        using Gas = amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>;
        if (opts.amr.distributed)
            return evolve<ResidentMesh<Gas>>(run, problem);
        return evolve<Gas>(run, problem);
    }
#endif
    if (opts.hydro.eos != "ideal")
        throw std::invalid_argument("Unsupported EOS for AMR self-gravity");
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
