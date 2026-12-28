#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "amr_coupling_initial.hpp"
#include "amr_coupling_workers.hpp"
#include "amr_radiation_hydro.hpp"
#include "amr_ratio.hpp"
#include "amr_regrid.hpp"
#include "constants.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems {
namespace {

    using Point = amr::PointD<3>;

    template <class Gas>
    auto totals(Gas const& gas, amr::M1Mesh const& light, int width, double ratio) {
        auto sum = gas.totals();
        double const c = getCodeConstants().c;
        for (size_t p = 0; p < light.size(); ++p) {
            double const h = 1. / (width * amr::refinementPower(light.region(p).level));
            double const weight = ratio * h * h * h;
            std::array<long double, 4> patch{};
            for (auto const& u : light.state(p)) {
                for (int f = 0; f < 4; ++f) {
                    patch[f] += u[f];
                }
            }
            for (int f = 0; f < 4; ++f) {
                sum[f == 3 ? 4 : f] += weight * patch[f] / (f == 3 ? 1 : c);
            }
        }
        return sum;
    }

    void writeLeaves(auto const& mesh, int width, std::string const& name, char const* columns,
        auto const &patch) {
        std::ofstream file;
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open("radiation_hydro_3d_" + name + ".csv");
        file << std::setprecision(17) << "x,y,z,dx,level,patch," << columns << '\n';
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& [level, box] = mesh.region(p);
            double const h = 1. / (width * amr::refinementPower(level));
            auto const fields = patch(p);
            forEach(box, [&](Point x) {
                for (int j : x) {
                    file << (j + .5) * h << ',';
                }
                file << h << ',' << level << ',' << p;
                for (double value : fields(box.flatten(x))) {
                    file << ',' << value;
                }
                file << '\n';
            });
        }
        file.close();
    }

    void report(auto const &gas, auto const &light, std::size_t cells,
        amr::CoupledStep const &state, std::array<double, 5> const &final) {
        auto const &initial = state.initial;
        double const energyError = std::abs(final[4] - initial[4]);
        double const momentumError =
            std::hypot(final[0] - initial[0], final[1] - initial[1], final[2] - initial[2]);
        double const massError = std::abs(final[3] - initial[3]);
        std::printf(
            "steps=%zu radiation_cycles=%zu time=%.17g hydro_cells=%zu radiation_cells=%zu "
            "hydro_patches=%zu radiation_patches=%zu hydro_regrids=%zu radiation_regrids=%zu "
            "mass_error=%.12g momentum_error=%.12g energy_error=%.12g\n",
            state.steps, state.cycles, state.time, gas.cells(), cells, gas.size(), light.size(),
            state.gasChanges, state.lightChanges, massError, momentumError, energyError);
        if (!(massError <= 1.e-10 * initial[3] && energyError <= 1.e-10 * initial[4] &&
                momentumError <= 1.e-10 * initial[4])) {
            throw std::runtime_error("Coupled AMR conservation check failed");
        }
    }

    void writeGas(auto const &gas, int width) {
        writeLeaves(gas, width, "gas", "rho,mx,my,mz,Eg,tau", [&](size_t p) {
            return [&u = gas.state(p)](size_t i) {
                return std::array{
                    u[3][0][i], u[0][0][i], u[1][0][i], u[2][0][i], u[4][0][i], u[5][0][i]};
            };
        });
    }

    void writeLight(coupled::d::ResidentLight const &light, int width) {
        using Light = coupled::d::ResidentLight;
        std::vector<double> slab;
        writeLeaves(light, width, "radiation", "Hx,Hy,Hz,Er", [&](size_t p) {
            std::size_t const n = light.region(p).box.volume();
            return [&, n, p](std::size_t i) {
                auto const offset = i % Light::maxCells;
                if (!offset) {
                    slab.resize(Light::fields * std::min(n - i, Light::maxCells));
                    light.fetchLight(p, i, slab);
                }
                return std::span<double const>(slab).subspan(Light::fields * offset, Light::fields);
            };
        });
    }

    template <class Gas>
    void evolveResident(Run const &run, amr::LayoutMode mode, int width, int levels,
        double threshold, double ratio) {
        using coupled::Phase;
        auto const &opt = getOptions().amr;
        constexpr bool ader = std::is_same_v<Gas, amr::AderHydro3D>;
        ResidentMesh<Gas> gas(run.width, opt.levels, mode, opt.blockSize, {});
        coupled::d::ResidentLight light(width, levels, mode, opt.blockSize, opt.subcycle);
        coupled::Workers workers;
        amr::CoupledStep state;
        auto const budget = [&] {
            auto sum = gas.totals();
            light.addTotals(sum, ratio, getCodeConstants().c);
            return sum;
        };
        if (run.restart.empty()) {
            gas.create();
            workers.dispatch({Phase::initialize, ader, gas.key()});
            light.initialize();
            state.initial = budget();
            for (int l = 0; l < opt.levels && gas.adapt(opt.threshold); ++l) {
            }
            for (int l = 0; l < levels && light.adapt(threshold); ++l) {
            }
        } else {
            state = amr::readCoupledCheckpoint(gas, light, run.restart, run.finalTime);
        }

        auto schedule = amr::RegridSchedule::coupled(opt, gas, light, state.offset);
        auto const adapt = [&] {
            bool const gasChanged = gas.adapt(opt.threshold);
            bool const lightChanged = light.adapt(threshold);
            state.gasChanges += gasChanged;
            state.lightChanges += lightChanged;
            if (gasChanged || lightChanged) {
                schedule = amr::RegridSchedule::coupled(opt, gas, light, state.steps);
                state.offset = schedule.offset();
            }
            state.pendingRegrid = false;
        };
        // A terminal snapshot is pre-regrid. Only a continuation consumes
        // that pending boundary. Ordinary interval checkpoints are post-regrid.
        if (state.pendingRegrid && state.time < run.finalTime) adapt();
        int const interval = run.output ? run.checkpointInterval : 0;
        while (state.time < run.finalTime) {
            int limit = schedule.until(state.steps);
            if (interval > 0)
                limit = std::min(limit, interval - int(state.steps % interval));
            gas.invalidateCache();
            auto const result = workers.dispatch({Phase::evolve, ader, gas.key(), light.key(),
                gas.stamp(), light.stamp(), state.time, run.finalTime, limit});
            state.steps += result.steps;
            state.cycles += result.cycles;
            state.time = result.time;
            if (schedule.due(state.steps)) {
                if (state.time < run.finalTime) adapt();
                else state.pendingRegrid = true;
            }
            if (interval > 0 && (!(state.steps % interval) || state.time >= run.finalTime)) {
                auto const path = "radiation_hydro_3d." + std::to_string(state.steps) + ".chk.h5";
                amr::writeCoupledCheckpoint(gas, light, path, state);
            }
        }
        workers.close();
        auto const &w = workers.work;
        std::printf("case=radiation_hydro_3d localities=%zu gas_owners=%zu light_owners=%zu "
                    "remote_gas_updates=%zu remote_light_updates=%zu remote_gas_finer=%zu "
                    "remote_light_finer=%zu exchange_bytes=%zu exchange_packets=%zu\n",
            coupled::d::sites(), workers.owners(1), workers.owners(2), w.gas, w.light,
            w.gasFiner, w.lightFiner, w.bytes, w.packets);
        report(gas, light, light.cells(), state, budget());
        if (run.output) {
            writeGas(gas, run.width);
            writeLight(light, width);
        }
    }

    template <class Gas>
    void evolve(Run const& run) {
        auto const& opt = getOptions().amr;
        auto const mode = opt.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
        int const width = opt.radiationCellsPerAxis ? opt.radiationCellsPerAxis : run.width;
        int const levels = opt.radiationLevels < 0 ? opt.levels : opt.radiationLevels;
        double const threshold = opt.radiationThreshold ? opt.radiationThreshold : opt.threshold;
        double const ratio = getOptions().radiation.clightRsla;
        if (opt.distributed)
            return evolveResident<Gas>(run, mode, width, levels, threshold, ratio);
        // As for the existing Cartesian exchange test, set a_R T^4 = 1e-4
        // at specific thermal energy 0.01.
        auto const c = getCodeConstants();
        double const temp = std::sqrt(std::sqrt(1.e-4 / c.aR));
        double const mu = temp * c.kB / ((Gas::State::kGamma - 1) * c.amu * 0.01);

        Gas gas(run.width, opt.levels, mode, opt.blockSize);
        amr::M1Mesh light(width, levels, mode, opt.blockSize);
        gas.initialize(amr::coupling::material);
        light.initialize([width](auto x) { return amr::coupling::pulse(x, width); });
        amr::RadiationHydro coupled(gas, light, mu, Opacities{5, 8, 3}, ratio);
        auto const initial = totals(gas, light, width, ratio);
        for (int l = 0; l < opt.levels && gas.adapt(opt.threshold); ++l) {
        }
        for (int l = 0; l < levels && light.adapt(threshold); ++l) {
        }

        auto const method =
            opt.subcycle ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
        auto regrid = amr::RegridSchedule::coupled(opt, gas, light);
        size_t steps = 0, cycles = 0, gasChanges = 0, lightChanges = 0;
        double time = 0;
        while (time < run.finalTime) {
            time += coupled.advance(time, run.finalTime, method);
            ++steps;
            cycles += coupled.lastRadiationCycles();
            if (time < run.finalTime && regrid.due(steps)) {
                bool const gasChanged = gas.adapt(opt.threshold);
                bool const lightChanged = light.adapt(threshold);
                gasChanges += gasChanged;
                lightChanges += lightChanged;
                if (gasChanged || lightChanged)
                    regrid = amr::RegridSchedule::coupled(opt, gas, light, steps);
            }
        }
        size_t cells = 0;
        for (auto const& patch : light.layout()) {
            cells += patch.box.volume();
        }
        auto const final = totals(gas, light, width, ratio);
        report(gas, light, cells, {steps, cycles, gasChanges, lightChanges, time, 0, initial}, final);
        if (run.output) {
            writeGas(gas, run.width);
            writeLeaves(light, width, "radiation", "Hx,Hy,Hz,Er", [&](size_t p) {
                return [&u = light.state(p)](size_t i) { return u[i]; };
            });
        }
    }

}    // namespace

void runRadiationHydro(Run const& run) {
    if (run.integrator == "ader") {
        evolve<amr::AderHydro3D>(run);
    } else {
        evolve<amr::Hydro3D>(run);
    }
}

}    // namespace problems
