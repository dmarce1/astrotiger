// Common time integration and model selection for HPX gas owners.
#pragma once

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <type_traits>

#include "amr_hydro.hpp"
#include "amr_launch.hpp"
#include "srhd_state.hpp"

namespace amr::distributed {

enum class Model : std::uint8_t { euler, ader, srhdHll, srhdHllc, helmholtz, air };

template <class Mesh>
constexpr Model hydroModel() {
    constexpr int D = Mesh::dimensions;
    constexpr bool ader = std::is_same_v<typename Mesh::Grid::RungeKutta, Ader>;
    if constexpr (Mesh::isSrhd) {
        return std::is_same_v<typename Mesh::State, SRHDStateHLL<double, D>> ?
            Model::srhdHll : Model::srhdHllc;
    } else if constexpr (Mesh::isHelmholtz) {
        return Model::helmholtz;
    } else if constexpr (Mesh::isAir) {
        static_assert(!ader);
        return Model::air;
    } else {
        return ader ? Model::ader : Model::euler;
    }
}

template <class Mesh>
Result advanceHydro(Mesh &grid, double time, double end, int maxCycles, TimeStepping stepping) {
    Result result{time};
    while (result.time < end && result.cycles < maxCycles) {
        double const dt = grid.advance(result.time, end, stepping);
        if (
#ifndef NDEBUG
            !std::isfinite(dt) ||
#endif
            !(dt > 0 && dt <= end - result.time)) {
            throw std::runtime_error("Invalid distributed AMR CFL step");
        }
        double const next = Mesh::Grid::stepEndTime(result.time, dt, end);
        if (next <= result.time) {
            throw std::runtime_error("Distributed AMR time step stalled");
        }
        result.time = next;
        ++result.cycles;
        result.fineSteps += grid.lastFineSteps();
        result.updates += grid.lastCellUpdates();
        if constexpr (requires { grid.lastSourceHeat(); })
            if (Mesh::reacting())
                result.sourceHeat += grid.lastSourceHeat();
    }
    result.bytes = grid.payloadBytes();
    result.packets = grid.packets();
    return result;
}

}    // namespace amr::distributed
