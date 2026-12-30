#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "ader.hpp"
#include "amr_gas.hpp"
#include "amr_hydro.hpp"
#include "amr_io.hpp"
#include "amr_launch.hpp"
#include "amr_regrid.hpp"
#include "amr_shadow.hpp"
#include "checkpoint.hpp"
#include "euler_state.hpp"
#ifdef OCTOII_HELMHOLTZ
#include "helmholtz_state.hpp"
#endif
#include "hydro_boundary.hpp"
#include "hydro_initial.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"
#include "nodal_run.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"
#include "species.hpp"
#include "srhd_problems.hpp"
#include "srhd_state.hpp"

namespace problems {

static void reportHeat(double heat) {
    std::printf("%s_heat=%.17g\n", getOptions().abel.hydro ? "abel" : "nuclear", heat);
}

template <template <typename, int> typename State, typename Limiter = void,
    typename Domain = PeriodicDomain, typename Integrator = RungeKutta<double, kHydro.order>::type>
static void evolveHydro(Run const &run, std::string const &base, auto initialize, Domain domain = {}) {
    constexpr int width = kHydro.width;
    HyperSubgrid<double, 2, width, kHydro.order, Integrator, State, Degree::total, Limiter,
        TransverseShocks<2>, Domain> grid;
    grid.domain = domain;
    int step = 0;
    double time = 0;
    int const species = getOptions().hydro.species;
    if (!run.restart.empty()) {
        auto const saved = grid.readCheckpoint(run.restart, run.finalTime, species);
        time = saved.time;
        step = saved.cycle;
    } else {
        initialize(grid);
        grid.applyLimiter();
        initializeSpecies(grid);
    }
    auto const& state = grid.state();
    auto const totals = [&]() {
        return std::array{state.getDensity()[0].sum(), state.getEnergy()[0].sum()};
    };
    auto expected = totals();
    double sourceHeat = 0;
    if (run.name == "noh") {
        auto const inflow = nohInflow(time, run.finalTime);
        for (int i = 0; i < 2; ++i) {
            expected[i] += width * width * inflow[i];
        }
    }
    if (run.output) {
        grid.output(base, step, time, !run.restart.empty());
    }
    auto advance = grid.hydroStepper();
    while (time < run.finalTime) {
        step = checkpoint::nextCycle(step);
        double const dt = advance(time, run.finalTime);
        if constexpr (requires { grid.lastSourceHeat(); })
            if (getOptions().reacting())
                sourceHeat += grid.lastSourceHeat();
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
    if constexpr (requires { grid.domain.work; }) {
        expected[1] += grid.domain.work;
    }
    if (getOptions().reacting()) {
        expected[1] += sourceHeat;
        reportHeat(sourceHeat / (width * width));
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

static amr::Advection advection(std::string_view name) {
    if (name.ends_with("_3d")) name.remove_suffix(3);
    if (name == "advected_square") return amr::Advection::fast;
    if (name == "advected_square_slow") return amr::Advection::slow;
    if (name == "isentropic_vortex") return amr::Advection::vortex;
    return amr::Advection::none;
}

template <typename Mesh>
static void evolveGas(Run const &run, std::string const &base) {
    constexpr bool owned = requires { typename Mesh::Owner; };
    auto const &options = getOptions().amr;
    // Catalog defaults also need a whole shadow base before initial output.
    if (options.shadow) amr::shadow::baseWidth(run.width);
    constexpr int D = Mesh::dimensions;
    auto const mode = options.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    auto const& omega = getOptions().grid.omega;
    auto const& scale = getOptions().grid.scale;
    // Reject runs that cross a singularity before writing any initial output.
    cosmology::State end{};
    if (scale.enabled()) {
        end = scale.at(run.finalTime);
        AmrFrame::supercomovingFactors(end.a);
    }
    // Two-cell clustering tiles keep the two buffered SRHD Sod fronts
    // separate even on the 32² base grid used for the convergence study.
    int const blockSize = Mesh::isSrhd && mode == amr::LayoutMode::patch ? 2 : options.blockSize;
    Mesh grid(run.width, options.levels, mode, blockSize, omega, scale);
    std::optional<amr::ProfileClock> profile;
    if (auto const kind = advection(run.name); kind != amr::Advection::none)
        profile.emplace(0, 0., kind);
    if (auto const direction = volumeWave(run.name)) profile.emplace(*direction);
    // The source-free Euler equations are unchanged under q=X/L, tau=t/L.
    // Keep the logical clock across all batches and clip physical output exactly.
    double const length = profile ? profile->boxLength() : 1.;
    double const stop = run.finalTime / length;
    if (profile && run.finalTime > 0 && stop == 0)
        throw std::runtime_error("AMR profile time step stalled");
    if (omega.rotating()) {
        std::printf("grid.omega=(%.12g,%.12g,%.12g) grid.omega.clock=%s\n", omega.x, omega.y,
            omega.z, omega.clock == RotationClock::physical ? "physical" : "supercomoving");
    }
    auto const stepping = options.patchTime ? amr::TimeStepping::patch :
        options.subcycle ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
    int step = 0, changes = 0, regridOffset = 0;
    size_t fineSteps = 0, updates = 0;
    double time = 0;
    int const species = getOptions().hydro.species;
    if (run.restart.empty()) {
        if constexpr (owned) {
            grid.create();
            grid.initialize(0.);
        } else {
            initializePatchGas(grid, run.name);
        }
        changes = amr::refineInitialMesh(grid, options);
    } else {
        auto const saved = amr::readCheckpoint(
            grid, run.restart, run.finalTime, std::nullopt, species, &regridOffset, profile ? &*profile : nullptr);
        time = saved.time;
        step = saved.cycle;
    }
    double clock = profile ? profile->tau : time;
    if (time < run.finalTime && !(clock < stop))
        throw std::runtime_error("AMR profile time step stalled");
    amr::RegridSchedule regrid(options, grid, regridOffset);
    auto const initial = grid.totals();
    double sourceHeat = 0;
    if (run.output) {
        amr::output(grid, base, step, time, !run.restart.empty(), length);
    }
    amr::distributed::Result traffic;
    auto plasma = [&] {
        if constexpr (requires { grid.hydroStepper(stepping); })
            return grid.hydroStepper(stepping);
        else
            return nullptr;
    }();
    bool regridded = false;
    auto const advance = [&](typename Mesh::Layout &candidate) {
        if constexpr (owned) {
            int const count = amr::distributed::batchLimit(step, options, run, regrid);
            bool const sample = options.shadow && count == regrid.until(step);
            auto const result = grid.advance(clock, stop, count, 0., 0., false,
                sample ? &candidate : nullptr);
            clock = result.time;
            step += result.cycles;
            fineSteps += result.fineSteps;
            updates += result.updates;
            sourceHeat += result.sourceHeat;
            traffic.bytes += result.bytes;
            traffic.packets += result.packets;
            traffic.transferBytes += result.transferBytes;
            traffic.transferPackets += result.transferPackets;
        } else {
            step = checkpoint::nextCycle(step);
            double const dt = [&] {
                if constexpr (Mesh::hasTracer) {
                    if (options.shadow && regrid.due(step)) {
                        auto const sample = amr::shadow::advance(grid, clock, stop, stepping,
                            blockSize, options.threshold);
                        std::vector<std::vector<amr::PointD<D>>> marks(options.levels);
                        amr::appendTiles<D>(marks, blockSize, sample.tiles);
                        candidate = amr::layoutFromTiles(grid, std::move(marks));
                        return sample.dt;
                    }
                }
                if constexpr (requires { grid.hydroStepper(stepping); })
                    return plasma(clock, stop, std::exchange(regridded, false));
                else
                    return grid.advance(clock, stop, stepping);
            }();
            if constexpr (requires { grid.lastSourceHeat(); })
                if (getOptions().reacting())
                    sourceHeat += grid.lastSourceHeat();
            clock = Mesh::Grid::stepEndTime(clock, dt, stop);
            fineSteps += grid.lastFineSteps();
            updates += grid.lastCellUpdates();
        }
    };
    while (time < run.finalTime) {
        typename Mesh::Layout candidate;
        advance(candidate);
        if (profile) profile->tau = clock;
        time = clock == stop ? run.finalTime : length * clock;
        if (regrid.due(step) && (options.shadow ? grid.applyTaggedLayout(std::move(candidate)) :
                                                   grid.adapt(options.threshold))) {
            ++changes;
            regridded = true;
            regrid = {options, grid, std::size_t(step)};
        }
        if (run.output) {
            if (run.checkpointInterval > 0 &&
                (step % run.checkpointInterval == 0 || time >= run.finalTime)) {
                amr::writeCheckpoint(grid, base + "." + std::to_string(step) + ".chk.h5", step, time,
                    std::nullopt, regrid.offset(), profile);
            }
            if (time >= run.finalTime || (run.outputEvery && step % run.outputEvery == 0)) {
                amr::output(grid, base, step, time, false, length);
            }
        }
    }
    if (getOptions().reacting()) {
        reportHeat(sourceHeat);
    }
    auto const final = grid.totals();
    // In the rotating basis only momentum along the axis is invariant.
    if constexpr (D == 3) {
        if (omega.rotating()) {
            double const norm = std::hypot(omega.x, omega.y, omega.z);
            auto const axial = [&](auto const& u) {
                return (omega.x / norm) * u[0] + (omega.y / norm) * u[1] + (omega.z / norm) * u[2];
            };
            if (!(std::abs(axial(final) - axial(initial)) <=
                    1e-10 * std::max(1.0, std::abs(axial(initial))))) {
                throw std::runtime_error("AMR axial momentum conservation failed");
            }
        }
    }
    for (size_t f = omega.rotating() ? D : 0; f < initial.size(); ++f) {
        double const expected = initial[f] + (f == D + 1 ? sourceHeat : 0.);
        if (!(std::abs(final[f] - expected) <= 1e-10 * std::max(1.0, std::abs(expected)))) {
            throw std::runtime_error("AMR momentum, mass or energy conservation failed");
        }
    }
    int finest = 0;
    for (size_t p = 0; p < grid.size(); ++p) {
        finest = std::max(finest, grid.region(p).level);
    }
    if constexpr (owned) {
        grid.report();
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu\n",
            amr::distributed::sites(), traffic.bytes, traffic.packets,
            traffic.transferBytes, traffic.transferPackets);
    }
    if (options.shadow) std::printf("amr.shadow=true\n");
    std::printf("amr dimensions=%d layout=%s patches=%zu cells=%zu finest_level=%d layout_changes=%d "
                "stepping=%s fine_steps=%zu cell_updates=%zu\n",
        D, options.layout.c_str(), grid.size(), grid.cells(), finest, changes,
        options.patchTime ? "patch" : options.subcycle ? "subcycle" : "synchronized", fineSteps, updates);
    if (scale.enabled()) {
        std::printf("steps=%d mass=%.15g supercomoving_energy=%.15g scale_factor=%.15g "
                    "adot=%.15g hubble=%.15g\n",
            step, final[D], final[D + 1], end.a, end.adot, end.hubble());
    } else {
        double const volume = D == 2 ? length * length : length * length * length;
        std::printf("steps=%d mass=%.15g energy=%.15g\n", step, volume * final[D], volume * final[D + 1]);
    }
}

template <typename Mesh>
static void evolvePatches(Run const &run, std::string const &base) {
    if (getOptions().amr.distributed)
        evolveGas<ResidentMesh<Mesh>>(run, base);
    else
        evolveGas<Mesh>(run, base);
}

#ifdef OCTOII_HELMHOLTZ
void reportHelmholtz() {
    auto const &h = getOptions().hydro;
    if (h.localPlasma()) {
        std::printf("hydro.eos=helmholtz composition=local hydro.densityUnit=%.12g "
                    "hydro.velocityUnit=%.12g\n", h.densityUnit, h.velocityUnit);
    } else {
        std::printf("hydro.eos=helmholtz hydro.abar=%.12g hydro.zbar=%.12g "
                    "hydro.densityUnit=%.12g hydro.velocityUnit=%.12g\n",
            h.abar, h.zbar, h.densityUnit, h.velocityUnit);
    }
    if (h.sahaH2)
        std::printf("hydro.sahaH2=true\n");
    if (h.sahaOxygenMolecules)
        std::printf("hydro.sahaOxygenMolecules=true\n");
    if (h.sahaOxygenIons)
        std::printf("hydro.sahaOxygenIons=true\n");
    if (h.sahaFormylIons)
        std::printf("hydro.sahaFormylIons=true\n");
    if (h.sahaMethylene)
        std::printf("hydro.sahaMethylene=true\n");
    if (h.sahaCarbonHydrides)
        std::printf("hydro.sahaCarbonHydrides=true\n");
    if (h.sahaIsoformylIons)
        std::printf("hydro.sahaIsoformylIons=true\n");
    if (h.sahaDeuteratedOxygenIons)
        std::printf("hydro.sahaDeuteratedOxygenIons=true\n");
    if (h.sahaDeuteratedOxygen)
        std::printf("hydro.sahaDeuteratedOxygen=true\n");
    if (h.sahaLithiumHydrides)
        std::printf("hydro.sahaLithiumHydrides=true\n");
    if (h.sahaHeliumHydrides)
        std::printf("hydro.sahaHeliumHydrides=true\n");
    if (h.sahaDeuteriumIons)
        std::printf("hydro.sahaDeuteriumIons=true\n");
    if (h.sahaHydrogenIons)
        std::printf("hydro.sahaHydrogenIons=true\n");
    if (h.sahaDeuterium)
        std::printf("hydro.sahaDeuterium=true\n");
    if (h.localSaha) {
        std::printf("hydro.sahaMixture=local\n");
    } else if (!h.sahaMixture.empty()) {
        std::printf("hydro.sahaMixture=");
        char const* separator = "";
        for (auto const& n : h.sahaMixture) {
            std::printf("%s%.17g:%.17g:%d", separator, n.fraction, n.mass, n.charge);
            separator = ",";
        }
        std::printf("\n");
    }
#ifdef OCTOII_REACTIVE_HYDRO
    auto const& burn = getOptions().burn;
    if (burn.hydro)
        std::printf("burn.network=%s burn.timeUnit=%.17g burn.maxEnergyFraction=%.17g\n",
            nuclear::hydroNetwork(), burn.timeUnit, burn.maxEnergyFraction);
#endif
}

static void runHelmholtz(Run const &run) {
    reportHelmholtz();
    std::string const base = "helmholtz_" + std::string(run.name);
    if (run.name == "sod_3d" || run.name == "sedov_3d") {
        return evolvePatches<amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>>(
            run, base);
    }
    if (getOptions().amr.levels || getOptions().amr.layout == "octree") {
        evolvePatches<amr::HydroImpl<amr::Hydro::RK, 2, HelmholtzState>>(run, base);
    } else {
        evolveHydro<HelmholtzState>(run, base,
            [&](auto &grid) { initializeHelmholtz<2>(grid, run.name, run.width); });
    }
}
#endif

void runHydro(Run const &run) {
#ifdef OCTOII_HELMHOLTZ
    if (getOptions().hydro.eos == "helmholtz") {
        return runHelmholtz(run);
    }
#endif
    if (run.srhd) {
        std::string const base = "srhd_" + std::string(run.name);
        auto const evolve = [&]<template <typename, int> class Model>() {
            if (run.name == "sod_3d" || run.name == "sedov_3d") {
                evolvePatches<amr::HydroImpl<amr::Hydro::RK, 3, Model>>(
                    run, base);
            } else if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
                evolvePatches<amr::HydroImpl<amr::Hydro::RK, 2, Model>>(run, base);
            } else {
                evolveHydro<Model>(run, base,
                    [&](auto &grid) { initializeSrhd(grid, run.name, run.width); });
            }
        };
        if (run.srhdSolver == RiemannSolver::hllc) {
            evolve.operator()<SRHDStateHLLC>();
        } else {
            evolve.operator()<SRHDStateHLL>();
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
    std::string const base = run.name == "sod" ? "X" : run.name.data();
    if (getOptions().hydro.nodal()) return runNodalHydro(run, base);
    if (advection(run.name) != amr::Advection::none) {
        if (run.integrator != "rk" || getOptions().hydro.gamma != 1.4)
            throw std::invalid_argument("Advected AMR profiles require RK and gamma=1.4");
        if (run.name.ends_with("_3d")) return evolvePatches<amr::AirHydro<3>>(run, base);
        return evolvePatches<amr::AirHydro<2>>(run, base);
    }
    auto const integrate = [&]<typename Integrator>() {
        if (run.name == "sod_3d" || run.name == "sedov_3d" ||
            run.name == "kelvin_helmholtz_3d" || run.name == "gresho_3d" || volumeWave(run.name)) {
            evolvePatches<amr::HydroImpl<Integrator, 3>>(run, base);
        } else if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
            evolvePatches<amr::HydroImpl<Integrator>>(run, base);
        } else {
            evolveHydro<EulerStateHLLC, void, PeriodicDomain, Integrator>(run, base,
                [&](auto &grid) { initializeEuler(grid, run.name, run.width); });
        }
    };
    if (run.integrator == "ader") {
        integrate.operator()<Ader>();
    } else {
        integrate.operator()<amr::Hydro::RK>();
    }
}

}    // namespace problems
