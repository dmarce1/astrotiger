// One accepted gas and M1 endpoint. Patch ownership is rebuilt on restart.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "amr_apex.hpp"
#include "amr_io.hpp"
#include "amr_light_io.hpp"
#include "amr_regrid.hpp"
#include "constants.hpp"
#include "opacities.hpp"
#include "options.hpp"

namespace amr {

struct CoupledStep {
    std::size_t steps = 0, cycles = 0, gasChanges = 0, lightChanges = 0;
    double time = 0;
    int offset = 0;
    std::array<double, 5> initial{};    // px, py, pz, mass, energy
    bool pendingRegrid = false;
};

inline constexpr Opacities coupledOpacity{5, 8, 3};

inline double coupledMu(double gamma) {
    auto const c = getCodeConstants();
    double const temp = std::sqrt(std::sqrt(1.e-4 / c.aR));
    return temp * c.kB / ((gamma - 1) * c.amu * 0.01);
}

namespace detail {

    inline int coupledCount(std::size_t n) {
        if (n > std::size_t(std::numeric_limits<int>::max()))
            throw std::overflow_error("AMR coupled checkpoint count exceeds integer range");
        return int(n);
    }

    void validateCoupledPhase(auto const &gas, auto const &light, CoupledStep const &state) {
        auto const schedule = RegridSchedule::coupled(getOptions().amr, gas, light, state.offset);
        if (state.offset < 0 || schedule.offset() != state.offset ||
            (state.pendingRegrid && (!state.steps || !schedule.due(state.steps))))
            throw std::runtime_error("Invalid coupled AMR regrid phase");
    }

    template <bool writing, class Gas, class Light>
    CoupledStep coupledTransfer(Gas &gas, Light &light, std::string const &path,
        CoupledStep state, std::optional<double> finalTime) {
        auto const &options = getOptions();
        auto const &opt = options.amr;
        auto const &hydro = options.hydro;
        if (hydro.integrator != "rk" && hydro.integrator != "ader")
            throw std::invalid_argument("Unsupported coupled AMR integrator");
        if constexpr (writing) {
            validateCoupledPhase(gas, light, state);
            if (speciesCount(gas)) throw std::invalid_argument("Unexpected coupled gas species");
        }
        auto const transfer = [&](checkpoint::Step step, int phase, auto const &attribute,
                                  auto const &require, auto const &dataset) {
            state.steps = step.cycle;
            state.time = step.time;
            state.offset = phase;
            require("radiation_width", light.baseWidth());
            require("radiation_max_level", light.maxLevel());
            require("radiation_layout_mode", int(light.layoutMode()));
            require("radiation_block_size", light.blockSize());
            require("radiation_threshold", opt.radiationThreshold ? opt.radiationThreshold :
                opt.threshold);
            require("regrid_by_fine_step", int(opt.regridByFineStep));
            require("subcycle", int(opt.subcycle));
            require("ader", int(hydro.integrator == "ader"));
            require("weno", int(hydro.weno()));
            auto const constants = getCodeConstants();
            require("clight_rsla", options.radiation.clightRsla);
            require("speed_of_light", constants.c);
            require("radiation_constant", constants.aR);
            require("mean_molecular_weight", coupledMu(Gas::State::kGamma));
            require("opacity_kappa", coupledOpacity.kappa);
            require("opacity_chi", coupledOpacity.chi);
            require("opacity_scattering", coupledOpacity.scattering);
            auto const counter = [&](char const *key, std::size_t n) {
                int const value = attribute(key, coupledCount(n));
                if (value < 0) throw std::runtime_error("Negative coupled cycle count in " + path);
                return std::size_t(value);
            };
            state.cycles = counter("radiation_cycles", state.cycles);
            state.gasChanges = counter("hydro_regrids", state.gasChanges);
            state.lightChanges = counter("radiation_regrids", state.lightChanges);
            int const pending = attribute("pending_regrid", int(state.pendingRegrid));
            if (state.cycles < state.steps || state.gasChanges > state.steps ||
                state.lightChanges > state.steps || pending < 0 || pending > 1)
                throw std::runtime_error("Invalid coupled AMR clock in " + path);
            state.pendingRegrid = pending;
            constexpr char const *keys[]{"initial_px", "initial_py", "initial_pz",
                "initial_mass", "initial_energy"};
            for (std::size_t i = 0; i < state.initial.size(); ++i) {
                double &x = state.initial[i];
                x = attribute(keys[i], x);
                if (!std::isfinite(x) || (i >= 3 && x <= 0))
                    throw std::runtime_error("Invalid coupled AMR initial totals in " + path);
            }
            int const count = attribute("radiation_patch_count", coupledCount(light.size()));
            int const span = light.layoutMode() == LayoutMode::octree ? light.blockSize() : 1;
            hsize_t const width =
                hsize_t(light.baseWidth()) * refinementPower(light.maxLevel()) / span;
            if (count <= 0 || hsize_t(count) > width * width * width)
                throw std::runtime_error("Invalid M1 patch count in " + path);
            std::vector<PatchBox<3>> layout;
            auto const total = transferPatchTable<writing, 3>(
                light, layout, count, span, "radiation_patches", path, dataset);
            transferLight<writing>(light, layout, total, dataset);
        };
        checkpointTransfer<writing>(gas, path, {coupledCount(state.steps), state.time},
            finalTime, std::nullopt, 0, &state.offset, transfer);
        return state;
    }

}    // namespace detail

template <class Gas, class Light>
void writeCoupledCheckpoint(Gas const &gas, Light const &light, std::string const &path,
    CoupledStep const &state) {
    OCTOII_APEX_SCOPE(writeTime, "io.coupled.write");
    detail::coupledTransfer<true>(gas, light, path, state, std::nullopt);
}

template <class Gas, class Light>
CoupledStep readCoupledCheckpoint(Gas &gas, Light &light, std::string const &path, double finalTime) {
    OCTOII_APEX_SCOPE(readTime, "io.coupled.read");
    static_assert(noexcept(gas.cancelGasRead()) && noexcept(light.cancelLightRead()));
    if (gas.size() || light.size())
        throw std::logic_error("Active coupled AMR restart destination");
    std::exception_ptr failure;
    try {
        auto const state = detail::coupledTransfer<false>(gas, light, path, {}, finalTime);
        detail::validateCoupledPhase(gas, light, state);
        return state;
    } catch (...) {
        failure = std::current_exception();
    }
    // Owner cancellation can suspend and resume on a different HPX worker.
    light.cancelLightRead();
    gas.cancelGasRead();
    std::rethrow_exception(failure);
}

}    // namespace amr
