#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

#include "amr_regrid.hpp"
#ifdef OCTOII_CUDA
#include "cuda_backend.hpp"
#endif
#include "distribution.hpp"
#include "mcfld/checkpoint.hpp"
#include "mcfld/core.hpp"
#include "pending_output.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems {
namespace {

    mcfld::Config configuration(Run const& run, Options const& options) {
        using namespace mcfld;
        if (options.radiation.clightRsla != 1) {
            throw std::invalid_argument("MCFLD requires radiation.clightRsla=1");
        }
        if (run.width > 128) {
            throw std::invalid_argument("MCFLD requires grid.cellsPerAxis <= 128");
        }
        if (!(options.hydro.gamma > 1 && std::isfinite(options.hydro.gamma))) {
            throw std::invalid_argument("MCFLD requires finite hydro.gamma > 1");
        }
        Config c;
        if (!options.run.mode.empty()) {
            c.problem = options.run.mode;
        }
        c.nx = c.ny = c.nz = run.width;
        c.length = make<Length>(options.grid.boxLength);
        c.gamma = options.hydro.gamma;
        double const mu = c.problem == "sphere" ? material_defaults::meanMolecularWeight : 1.;
        c.cv =
            physical_constants::boltzmann / ((c.gamma - 1.) * mu * physical_constants::atomicMass);
        if (c.problem == "sphere") {
            c.sphereLuminosity = make<Power>(1.e35);
        }
        auto const& mc = options.mcfld;
        c.packetsPerCell = mc.packetsPerCell;
        c.maxPackets = mc.maxPackets;
        c.cuda = mc.cuda;
        c.amrLevels = options.amr.levels;
        c.amrThreshold = options.amr.threshold;
        c.subcycle = options.amr.subcycle;
        c.maxCells = mc.maxCells;
        c.seed = mc.seed;
        c.diffusionThreshold = mc.diffusionThreshold;
        c.subcellInterface = mc.subcellInterface;
        c.p1Interface = mc.p1Interface;
        c.hydro = mc.hydro;
        c.initialVelocity[0] = make<Velocity>(mc.velocityX);
        if (mc.transport == "imc") {
            c.mode = RadiationMode::imc;
        } else if (mc.transport == "diffusion") {
            c.mode = RadiationMode::diffusion;
        } else if (mc.transport != "hybrid") {
            throw std::invalid_argument("Expected mcfld.transport=hybrid, imc or diffusion");
        }
        if (mc.boundary == "periodic") {
            c.boundary = Boundary::periodic;
        } else if (mc.boundary == "outflow") {
            c.boundary = Boundary::outflow;
        } else if (mc.boundary != "reflecting") {
            throw std::invalid_argument("Expected mcfld.boundary=reflecting, periodic or outflow");
        }
        return c;
    }

    void writeProfile(std::string const& path, mcfld::Grid const& grid, mcfld::Config const& c) {
        using namespace mcfld;
        std::ofstream file;
        file.exceptions(std::ios::badbit | std::ios::failbit);
        output_detail::PendingOutput pending(path + ".tmp");
        file.open(pending.path, std::ios::noreplace);
        pending.owned = true;
        file << std::setprecision(17)
             << "x,y,z,rho,vx,vy,vz,temperature,gas_energy,E0,radiation_energy,diffusion_fraction";
        if (grid.mesh)
            file << ",level,dx,volume";
        file << '\n';
        for (std::size_t i = 0; i < grid.size(); ++i) {
            for (auto coordinate : grid.center(i)) {
                file << coordinate.value() << ',';
            }
            auto const& gas = grid.gas[i];
            file << gas.density.value();
            for (auto momentum : gas.momentum) {
                file << ',' << (momentum / gas.density).value();
            }
            file << ',' << temperature(gas, c.cv).value() << ',' << gas.energy.value() << ','
                 << comovingRadiationAverage(grid, i).value() << ','
                 << radiationEnergyAverage(grid, i).value() << ',' << diffusionFraction(grid, i);
            if (grid.mesh) {
                file << ',' << grid.level(i) << ',' << grid.spacing(i)[0].value() << ','
                     << grid.cellVolume(i).value();
            }
            file << '\n';
        }
        file.close();
        pending.publish(path);
    }

}    // namespace

void runMcfld(Run const& run) {
    using namespace mcfld;
    auto const& options = getOptions();
    Config c = configuration(run, options);
    if (!(c.length > Length{} && units::isfinite(c.length))) {
        throw std::invalid_argument("MCFLD requires finite, positive grid.boxLength");
    }
    Time const crossing = c.length / c.lightSpeed;
    Time const end = run.finalTime * crossing;
    Time const limit = (c.problem == "sphere" ? .05 : .02) * crossing;
    if (!(end > Time{} && units::isfinite(end))) {
        throw std::invalid_argument("Invalid MCFLD duration");
    }
    bool const uniformHpx = options.amr.distributed && !c.amrLevels;
    if (uniformHpx || c.subcellInterface || c.p1Interface) {
        // Enforce explicit device requests even in builds without CUDA.
        auto const *value = std::getenv("OCTOII_CUDA");
        std::string_view const request = value ? value : "";
        if (c.p1Interface && (c.cuda || request == "1" || options.amr.distributed))
            throw std::invalid_argument("MCFLD P1 packet conversion requires local CPU transport");
        if (c.subcellInterface && !c.amrLevels && (c.cuda || request == "1"))
            throw std::invalid_argument("MCFLD cut-cell reconstruction requires CPU transport");
        if (uniformHpx && (c.cuda || request == "1"))
            throw std::invalid_argument("Distributed uniform MCFLD requires CPU transport");
#ifndef OCTOII_CUDA
        if (request == "1")
            throw std::invalid_argument("MCFLD CUDA requires a build with OCTOII_CUDA=ON");
#endif
        if (!request.empty() && request != "0" && request != "1" && request != "auto")
            throw std::invalid_argument("OCTOII_CUDA must be 0, 1 or auto");
    }
    Grid grid(c);
    if (run.restart.empty()) initializeProblem(grid, c);
#ifdef OCTOII_CUDA
    // Honor OctoII's common selection once per run. A regrid must
    // not change arithmetic backends partway through the trajectory.
    if (!uniformHpx && !c.p1Interface && !c.cuda && (!c.subcellInterface || c.amrLevels)) {
        c.cuda = astro_cuda::enabled(grid.size());
    }
#endif
    if (options.amr.distributed) {
        auto const policy = options.amr.partition;
        auto const partition = policy == AmrPartition::morton ? Partition::morton :
            policy == AmrPartition::domain ? Partition::domain : Partition::level;
        c.distribution = makeDistribution(partition, c.cuda);
    }
    Radiation radiation(c);
    Diagnostics diagnostics;
    CheckpointClock clock;
    clock.regridInterval = options.amr.regridInterval;
    clock.regridByFineStep = options.amr.regridByFineStep;
    if (run.restart.empty()) {
        radiation.initialize(grid, &diagnostics);
        validateState(grid, c);
        clock.initial = totalEnergy(grid);
    } else {
        Checkpoint::load(run.restart, grid, radiation, diagnostics, clock);
        if (end < clock.time)
            throw std::invalid_argument("MCFLD restart time exceeds run.finalTime");
    }
    auto& time = clock.time;
    auto& steps = clock.steps;
    auto const depth = [&] { return grid.mesh ? grid.mesh->deepestLevel() : 0; };
    amr::RegridSchedule schedule(options.amr, depth(), clock.origin);
    auto add = [](size_t& total, size_t delta) {
        if (delta > std::numeric_limits<size_t>::max() - total)
            throw std::overflow_error("MCFLD cumulative counter overflow");
        total += delta;
    };
    while (time < end) {
        if (grid.mesh && steps && schedule.due(steps) && radiation.regrid(grid, diagnostics)) {
            ++clock.regrids;
            clock.origin = steps;
            schedule = amr::RegridSchedule(options.amr, depth(), steps);
        }
        Time dt = std::min(limit, end - time);
        if (c.hydro) {
            dt = std::min(dt, hydroTimeStep(grid, c));
        }
        // Do not turn roundoff at the requested endpoint into another
        // volume-source emission and a spurious round of random draws.
        if (end - time - dt <= 8 * std::numeric_limits<double>::epsilon() * end) {
            dt = end - time;
        }
        if (!(time + dt > time)) {
            throw std::runtime_error("MCFLD step stalled");
        }
        advanceStep(grid, radiation, c, dt, diagnostics);
        time += dt;
        ++steps;
        add(clock.ticks, diagnostics.radiationSubsteps);
        add(clock.replays, diagnostics.couplingIterations);
        add(clock.retries, diagnostics.radiationRetries);
        clock.residual = std::max(clock.residual, diagnostics.linearResidual);
        if (run.output && run.checkpointInterval > 0 &&
            (steps % run.checkpointInterval == 0 || time >= end)) {
            auto const path = std::string(run.name) + "_checkpoint_" + std::to_string(steps) + ".bin";
            Checkpoint::save(path, grid, radiation, diagnostics, clock);
            std::printf("mcfld checkpoint=%s steps=%zu time_s=%.17g\n", path.c_str(), steps,
                time.value());
        }
    }

    Energy const accounted = totalEnergy(grid) + diagnostics.escapedGas +
        diagnostics.escapedRadiation + diagnostics.externalWork;
    Energy const supplied = clock.initial + diagnostics.injectedRadiation;
    double const error = (accounted - supplied) / supplied;
    if (!(std::abs(error) <= 1.e-8)) {
        throw std::runtime_error("MCFLD energy budget failed");
    }
    auto const thick = std::count(grid.diffusion.begin(), grid.diffusion.end(), 1);
    int const deepest = depth();
    unsigned const sites = c.distribution ? c.distribution->sites() : 1;
    std::printf(
        "mcfld mode=%s transport=%s hydro=%d steps=%zu time_s=%.12g diffusion_cells=%zu "
        "packets=%zu mc_to_diffusion=%.12g diffusion_to_mc=%.12g escaped=%.12g injected=%.12g "
        "external_work=%.12g passes=%zu retries=%zu linear_residual=%.12g "
        "relative_energy_error=%.12g backend=%s leaves=%zu level=%d regrids=%zu "
        "sites=%u active_sites=%zu migrations=%zu radiation_steps=%zu hydro_leaf_steps=%zu "
        "diffusion_leaf_steps=%zu ghost_values=%zu ghost_reads=%zu "
        "cuda_packet_sites=%u cuda_diffusion_sites=%u\n",
        c.problem.c_str(), options.mcfld.transport.c_str(), int(c.hydro), steps, end.value(),
        std::size_t(thick), radiation.packets().size(), diagnostics.mcToDiffusion.value(),
        diagnostics.diffusionToMc.value(),
        (diagnostics.escapedGas + diagnostics.escapedRadiation).value(),
        diagnostics.injectedRadiation.value(), diagnostics.externalWork.value(), clock.replays, clock.retries,
        clock.residual, error, c.cuda ? "cuda" : "cpu", grid.size(), deepest, clock.regrids,
        sites, std::min<size_t>(sites, grid.size()), diagnostics.migrations, clock.ticks,
        diagnostics.hydroLeafSteps, diagnostics.diffusionLeafSteps,
        diagnostics.diffusionGhostValues, diagnostics.diffusionGhostReads,
        c.distribution ? c.distribution->cudaPacketSites() : 0u,
        c.distribution ? c.distribution->cudaDiffusionSites() : 0u);
    if (run.output) {
        writeProfile(std::string(run.name) + ".csv", grid, c);
    }
}

}    // namespace problems
