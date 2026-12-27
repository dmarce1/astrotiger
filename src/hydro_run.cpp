#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "ader.hpp"
#include "amr_hydro.hpp"
#include "amr_io.hpp"
#include "amr_launch.hpp"
#include "amr_regrid.hpp"
#include "checkpoint.hpp"
#include "euler_state.hpp"
#ifdef ASTROTIGER_HELMHOLTZ
#include "helmholtz_state.hpp"
#endif
#include "hydro_boundary.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"
#include "species.hpp"
#include "srhd_problems.hpp"
#include "srhd_state.hpp"

namespace problems {

static void initializeSpecies(auto& grid) {
    auto const& o = getOptions();
    if (o.abel.hydro) {
        grid.initializeSpecies(o.hydro.species, [&](auto const&, std::span<double> x) {
            std::ranges::copy(o.abel.initial, x.begin());
        });
    } else if (o.hydro.species && !o.hydro.localPlasma()) {
        grid.initializeSpecies(o.hydro.species);
    }
}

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
    while (time < run.finalTime) {
        step = checkpoint::nextCycle(step);
        double const dt = grid.advanceHydro(time, run.finalTime);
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

template <typename Mesh>
static void evolvePatches(Run const &run, std::string const &base, auto initialize) {
    auto const &options = getOptions().amr;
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
    if (omega.rotating()) {
        std::printf("grid.omega=(%.12g,%.12g,%.12g) grid.omega.clock=%s\n", omega.x, omega.y,
            omega.z, omega.clock == RotationClock::physical ? "physical" : "supercomoving");
    }
    auto const stepping = options.subcycle ? amr::TimeStepping::subcycle :
                                             amr::TimeStepping::synchronized;
    int step = 0, changes = 0, regridOffset = 0;
    size_t fineSteps = 0, updates = 0;
    double time = 0;
    int const species = getOptions().hydro.species;
    if (run.restart.empty()) {
        initialize(grid);
        initializeSpecies(grid);
        while (changes < grid.maxLevel() && grid.adapt(options.threshold)) {
            ++changes;
        }
    } else {
        auto const saved = amr::readCheckpoint(
            grid, run.restart, run.finalTime, std::nullopt, species, &regridOffset);
        time = saved.time;
        step = saved.cycle;
    }
    amr::RegridSchedule regrid(options, grid, regridOffset);
    auto const initial = grid.totals();
    double sourceHeat = 0;
    if (run.output) {
        amr::output(grid, base, step, time, !run.restart.empty());
    }
    amr::distributed::Result traffic;
    auto const advance = [&] {
        if (options.distributed) {
            int const count = amr::distributed::batchLimit(step, options, run, regrid);
            auto const result = amr::distributed::advance(grid, time, run.finalTime, count, stepping);
            time = result.time;
            step += result.cycles;
            fineSteps += result.fineSteps;
            updates += result.updates;
            sourceHeat += result.sourceHeat;
            traffic.bytes += result.bytes;
            traffic.packets += result.packets;
            traffic.transferBytes += result.transferBytes;
            traffic.transferPackets += result.transferPackets;
            return;
        }
        step = checkpoint::nextCycle(step);
        double const dt = grid.advance(time, run.finalTime, stepping);
        if constexpr (requires { grid.lastSourceHeat(); })
            if (getOptions().reacting())
                sourceHeat += grid.lastSourceHeat();
        time = Mesh::Grid::stepEndTime(time, dt, run.finalTime);
        fineSteps += grid.lastFineSteps();
        updates += grid.lastCellUpdates();
    };
    while (time < run.finalTime) {
        advance();
        if (regrid.due(step) && grid.adapt(options.threshold)) {
            ++changes;
            regrid = {options, grid, std::size_t(step)};
        }
        if (run.output) {
            if (run.checkpointInterval > 0 &&
                (step % run.checkpointInterval == 0 || time >= run.finalTime)) {
                amr::writeCheckpoint(grid, base + "." + std::to_string(step) + ".chk.h5", step, time,
                    std::nullopt, regrid.offset());
            }
            if (time >= run.finalTime || (run.outputEvery && step % run.outputEvery == 0)) {
                amr::output(grid, base, step, time);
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
    if (options.distributed) {
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu\n",
            amr::distributed::sites(), traffic.bytes, traffic.packets,
            traffic.transferBytes, traffic.transferPackets);
    }
    std::printf("amr dimensions=%d layout=%s patches=%zu cells=%zu finest_level=%d layout_changes=%d "
                "stepping=%s fine_steps=%zu cell_updates=%zu\n",
        D, options.layout.c_str(), grid.size(), grid.cells(), finest, changes,
        options.subcycle ? "subcycle" : "synchronized", fineSteps, updates);
    if (scale.enabled()) {
        std::printf("steps=%d mass=%.15g supercomoving_energy=%.15g scale_factor=%.15g "
                    "adot=%.15g hubble=%.15g\n",
            step, final[D], final[D + 1], end.a, end.adot, end.hubble());
    } else {
        std::printf("steps=%d mass=%.15g energy=%.15g\n", step, final[D], final[D + 1]);
    }
}

template <typename Mesh>
static void initializeVolume(Mesh &grid, Run const &run) {
    using State = typename Mesh::State;
    if (run.name == "sod_3d") {
        auto const left = State::fromPrimitive(1, {}, 1);
        auto const right = State::fromPrimitive(0.125, {}, 0.1);
        grid.initialize([&](auto const &x) { return x[0] < 0.25 || x[0] > 0.75 ? left : right; });
    } else {
        auto const ambient = State::fromPrimitive(1, {}, 1.e-4);
        auto hot = ambient;
        hot.back() += 0.125 * run.width * run.width * run.width;
        grid.initialize([&](auto const &x) {
            return std::ranges::all_of(x, [&](double r) {
                return std::abs(r - 0.5) * run.width < 1;
            }) ? hot : ambient;
        });
    }
}

#ifdef ASTROTIGER_HELMHOLTZ
static void runHelmholtz(Run const &run) {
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
#ifdef ASTROTIGER_REACTIVE_HYDRO
    auto const& burn = getOptions().burn;
    if (burn.hydro)
        std::printf("burn.network=%s burn.timeUnit=%.17g burn.maxEnergyFraction=%.17g\n",
            nuclear::hydroNetwork(), burn.timeUnit, burn.maxEnergyFraction);
#endif
    std::string const base = "helmholtz_" + std::string(run.name);
    // The initial tracers are exact band averages. A stripe can be narrower
    // than a cell. Use the same overlaps for the initial pressure inversion.
    auto const initialize = [&]<int D>(auto& grid) {
        using Fluid = HelmholtzState<double, D>;
        bool striped = h.localPlasma();
#ifdef ASTROTIGER_REACTIVE_HYDRO
        // A uniform fuel needs only one composition and pressure inversion
        // per primitive state, independent of the number of grid cells.
        striped = striped && !burn.hydro;
#endif
        int const count = striped ? run.width : 1;
        std::vector<stellar_eos::PlasmaSamples<double, 1>> samples(count);
        std::vector<double> x(h.localPlasma() ? h.species : 0);
        for (int i = 0; i < count; ++i) {
            if (h.localPlasma()) {
                std::ranges::fill(x, 0.);
#ifdef ASTROTIGER_REACTIVE_HYDRO
                nuclear::initializeMixture(i, count, x);
#else
                species::bands(i, count, x);
#endif
            }
            samples[i] = stellar_eos::projectPlasma<double, 1>(
                [&](int s) { return std::array{x[s]}; });
        }
        auto const plasma = [&](int i) { return samples[i][0]; };
        auto const stripe = [count](auto const& x) { return std::min(count - 1, int(x[0] * count)); };
        if (run.name == "sod" || run.name == "sod_3d") {
            std::vector<std::array<Fluid, 2>> states(count);
            for (int i = 0; i < count; ++i) {
                states[i] = {Fluid::fromPrimitive(1, {}, 1, plasma(i)),
                    Fluid::fromPrimitive(0.125, {}, 0.1, plasma(i))};
            }
            grid.initialize([&](auto const& x) {
                return states[stripe(x)][x[0] >= 0.25 && x[0] <= 0.75];
            });
        } else if (run.name == "sedov" || run.name == "sedov_3d") {
            std::vector<Fluid> ambient(count);
            for (int i = 0; i < count; ++i)
                ambient[i] = Fluid::fromPrimitive(1, {}, 1e-4, plasma(i));
            grid.initialize([&](auto const& x) {
                auto state = ambient[stripe(x)];
                if (std::ranges::all_of(x, [&](double r) { return std::abs(r - 0.5) * run.width < 1; }))
                    state.back() += D == 2 ? 0.25 * run.width * run.width :
                                            0.125 * run.width * run.width * run.width;
                return state;
            });
        } else if constexpr (D == 2) {
            grid.initialize([&](auto const& x) {
                auto const make = [&](double rho, double vx, double vy, double p) {
                    return Fluid::fromPrimitive(rho, {vx, vy}, p, plasma(stripe(x)));
                };
                if (run.name == "kelvin_helmholtz")
                    return kelvinHelmholtzProfile(x, make);
                if (run.name == "gresho")
                    return greshoProfile(x, make);
                throw std::invalid_argument("No Helmholtz initial data for " + std::string(run.name));
            });
        }
    };
    if (run.name == "sod_3d" || run.name == "sedov_3d") {
        return evolvePatches<amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>>(
            run, base, [&](auto &grid) { initialize.template operator()<3>(grid); });
    }
    auto const planar = [&](auto& grid) { initialize.template operator()<2>(grid); };
    if (getOptions().amr.levels || getOptions().amr.layout == "octree") {
        evolvePatches<amr::HydroImpl<amr::Hydro::RK, 2, HelmholtzState>>(run, base, planar);
    } else {
        evolveHydro<HelmholtzState>(run, base, planar);
    }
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
                grid.initialize([&](auto const &x) { return srhdSedov(x, run.width); });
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
        auto const evolve = [&]<template <typename, int> class Model>() {
            if (run.name == "sod_3d" || run.name == "sedov_3d") {
                evolvePatches<amr::HydroImpl<amr::Hydro::RK, 3, Model>>(
                    run, base, [&](auto &grid) { initializeVolume(grid, run); });
            } else if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
                evolvePatches<amr::HydroImpl<amr::Hydro::RK, 2, Model>>(run, base, initialize);
            } else {
                evolveHydro<Model>(run, base, initialize);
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
    auto const initialize = [&](auto &grid) {
        if (run.name == "sedov") {
            grid.initialize([&](auto const& x) { return sedov(x, run.width); });
        } else if (run.name == "kelvin_helmholtz") {
            grid.initialize(kelvinHelmholtz);
        } else if (run.name == "gresho") {
            grid.initialize(gresho);
        } else {
            grid.initialize(initSodShockTube<double, 2>);
        }
    };
    std::string const base = run.name == "sod" ? "X" : run.name.data();
    auto const integrate = [&]<typename Integrator>() {
        if (run.name == "sod_3d" || run.name == "sedov_3d") {
            evolvePatches<amr::HydroImpl<Integrator, 3>>(run, base, [&](auto& grid) {
                if (run.name == "sedov_3d") {
                    grid.initialize([&](auto const& x) { return sedov3D(x, run.width); });
                } else {
                    grid.initialize(initSodShockTube<double, 3>);
                }
            });
        } else if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
            evolvePatches<amr::HydroImpl<Integrator>>(run, base, initialize);
        } else {
            evolveHydro<EulerStateHLLC, void, PeriodicDomain, Integrator>(run, base, initialize);
        }
    };
    if (run.integrator == "ader") {
        integrate.operator()<Ader>();
    } else {
        integrate.operator()<amr::Hydro::RK>();
    }
}

}    // namespace problems
