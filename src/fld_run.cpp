#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "amr_collectives.hpp"
#include "constants.hpp"
#ifdef OCTOII_FLD_CUDA
#include "cuda_backend.hpp"
#endif
#include "fld.hpp"
#include "multigroup.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation_spectrum.hpp"
#include "util.hpp"

namespace problems {

void runFldAmr(Run const &run, bool cuda);
void runFldOwners(Run const &run);

void runFld(Run const &run) {
    auto const &options = getOptions();
#ifdef OCTOII_FLD_CUDA
    // Select once on the console. Dispatch the same backend on every owner,
    // including ranks with fewer cells than the automatic threshold.
    auto const *request = std::getenv("OCTOII_CUDA");
    bool const automatic = request && std::string_view(request) == "auto";
    bool const cpuOnly = options.radiation.fldPointwiseTarget || options.run.mode == "reflecting" ||
        !run.restart.empty() || (options.amr.distributed && amr::distributed::sites() < 2) ||
        (run.output && run.checkpointInterval && run.checkpointInterval != Options::Checkpoint{}.interval);
    bool const cuda = !(automatic && cpuOnly) &&
        astro_cuda::enabled(std::size_t(run.width) * run.width * run.width);
#else
    bool const cuda = false;
    auto const *request = std::getenv("OCTOII_CUDA");
    if (request && std::string_view(request) == "1")
        throw std::runtime_error("FLD CUDA requires a CUDA-enabled build");
#endif
    bool const grouped = !options.radiation.groupEdges.empty();
    bool const adaptive = options.amr.levels > 0;
    if (cuda && options.radiation.fldPointwiseTarget)
        throw std::invalid_argument("--radiation.fldPointwiseTarget requires the CPU solver. Set OCTOII_CUDA=0");
    if (options.run.mode == "reflecting" && (!adaptive || !grouped || cuda))
        throw std::invalid_argument("Reflecting FLD requires amr.levels > 0, radiation.groupEdges and OCTOII_CUDA=0");
    if (adaptive && (options.amr.distributed || grouped)) {
        if (!cuda) return runFldOwners(run);
        if (!run.restart.empty() || (options.amr.distributed && amr::distributed::sites() < 2))
            throw std::invalid_argument("CUDA FLD requires at least two distributed sites without restart. "
                "Set OCTOII_CUDA=0 for resident checkpoints");
        if (run.output && run.checkpointInterval)
            std::puts("fld_checkpoint=unavailable_on_cuda use OCTOII_CUDA=0 for resident checkpoints");
    }
    if (cuda || options.amr.distributed || options.amr.levels > 0 || options.amr.layout == "octree") {
        return runFldAmr(run, cuda);
    }
    double const length = options.grid.boxLength;
    double const ratio = options.radiation.clightRsla;
    fld::Solver solver(run.width, length);
    std::size_t const n = run.width, cells = n * n * n;
    double const dx = length / n;

    // Use the periodic exchange slab's gas and background in a stationary cube.
    constexpr double rho = 1, heat = .01, gamma = 5.0 / 3, background = 1.e-4;
    auto const c = getCodeConstants();
    double const reference = std::sqrt(std::sqrt(background / c.aR));
    double const mu = reference * c.kB * rho / ((gamma - 1) * c.amu * heat);
    Spectrum const spectrum(options.radiation, reference, background);
    auto const &bands = spectrum.bands;
    std::size_t const groups = bands.size();
    std::vector<double> energy;
    if (groups > energy.max_size() / cells) {
        throw std::length_error("Too many FLD groups for this mesh");
    }

    // Only absorption exchanges energy with static matter. Share the material
    // temperature and reuse a single cell of exchange scratch across the mesh.
    using Exchange = radiation::MultigroupExchange<1>;
    std::optional<Exchange> exchange;
    std::vector<Exchange::Moments> state;
    std::vector<double> gas;
    if (std::any_of(bands.begin(), bands.end(), [](auto const &g) { return g.absorption > 0; })) {
        exchange.emplace(bands, radiation::Redistribution::none);
        state.resize(groups);
        gas.assign(cells, heat);
    }
    std::vector<double> extinction(groups);
    for (std::size_t g = 0; g < groups; ++g) {
        extinction[g] = bands[g].extinction();
    }

    auto const forEachCell = [n](auto visit) {
        std::size_t p = 0;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t k = 0; k < n; ++k) {
                    visit(p++, i + .5, j + .5, k + .5);
                }
            }
        }
    };
    energy.resize(groups * cells);
    forEachCell([&](std::size_t p, double x, double y, double z) {
        double const r2 = sqr(x / n - .5) + sqr(y / n - .5) + sqr(z / n - .5);
        double const initial = background * (1 + std::exp(-50 * r2));
        for (std::size_t g = 0; g < groups; ++g) {
            energy[g * cells + p] = initial * spectrum.fractions[g];
        }
    });
    auto const budget = [&] {
        long double const thermal = gas.empty() ? cells * heat :
            std::accumulate(gas.begin(), gas.end(), 0.L);
        return thermal + ratio * std::accumulate(energy.begin(), energy.end(), 0.L);
    };
    long double const initial = budget();
    std::size_t steps = 0, cycles = 0;
    double residual = 0;
    double const maxStep = std::min<long double>(run.finalTime, .5L * dx * ratio / c.c);
    for (double time = 0; time < run.finalTime; ++steps) {
        double const dt = std::min(run.finalTime - time, maxStep);
        if (!(time + dt > time)) {
            throw std::runtime_error("FLD time step stalled");
        }
        auto const result = solver.advance(energy, extinction, c.c * dt / ratio);
        cycles += result.cycles;
        residual = std::max(residual, result.relativeResidual);
        if (exchange) {
            radiation::MultigroupStep const step(rho, mu, gamma, dt, ratio);
            for (std::size_t p = 0; p < cells; ++p) {
                for (std::size_t g = 0; g < groups; ++g) {
                    state[g] = {energy[g * cells + p], 0, 0, 0};
                }
                Exchange::Gas material{0, 0, 0, gas[p]};
                exchange->solve(state, material, step);
                gas[p] = material[3];
                for (std::size_t g = 0; g < groups; ++g) {
                    energy[g * cells + p] = state[g][0];
                }
            }
        }
        time += dt;
    }

    long double const final = budget();
    long double const error = std::abs((final - initial) / initial);
    if (!(error <= 1.e-10L)) {
        throw std::runtime_error("FLD gas plus radiation energy budget failed");
    }
    std::printf("radiation_groups=%zu steps=%zu radiation.clightRsla=%g mg_cycles=%zu "
                "residual=%.12g mean_energy=%.15Lg energy_error=%.12Lg\n",
        groups, steps, ratio, cycles, residual, final / cells, error);
    if (run.output) {
        std::ofstream file;
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(std::string(run.name) + ".csv");
        file << "x,y,z,E,gas_energy";
        for (std::size_t g = 0; g < groups; ++g) {
            file << ",E_g" << g;
        }
        file << '\n' << std::setprecision(17);
        forEachCell([&](std::size_t p, double x, double y, double z) {
            double total = 0;
            for (std::size_t g = 0; g < groups; ++g) {
                total += energy[g * cells + p];
            }
            file << x * dx << ',' << y * dx << ',' << z * dx << ',' << total << ','
                 << (gas.empty() ? heat : gas[p]);
            for (std::size_t g = 0; g < groups; ++g) {
                file << ',' << energy[g * cells + p];
            }
            file << '\n';
        });
        file.close();
    }
}

}    // namespace problems
