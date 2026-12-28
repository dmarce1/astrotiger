// Isolated, fixed-density source on a synchronized resident gas hierarchy.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_gas.hpp"
#include "amr_workers.hpp"
#include "helmholtz_state.hpp"
#include "nuclear.hpp"
#include "nuclear_dg.hpp"
#include "options.hpp"

namespace amr::burn {

using Gas = HydroImpl<Hydro::RK, 2, HelmholtzState>;

// All owners enter once, even those without selected patches. The caller
// invalidates the console read cache before dispatch and waits for all
// replies. The selection is evaluated locally on the current geometry.
// Return integrated energy and changes of partial mass in transport order.
inline distributed::WorkerReply apply(distributed::MeshToken key, double dt, auto const &selected) {
    using Energy = Gas::Fields::value_type;
    struct Saved {
        Energy &live;
        species::Field &material;
        Energy energy;
        species::Field original;
    };
    struct Transaction {
        std::vector<Saved> patches;
        bool accepted = false;

        ~Transaction() {
            if (accepted)
                return;
            for (auto &p : patches) {
                p.live.swap(p.energy);
                std::swap(p.material, p.original);
            }
        }
    } transaction;

    distributed::WorkerReply result{};
    std::exception_ptr error;
    try {
        auto &mesh = problems::gasMesh<Gas>(key);
        auto const &options = getOptions().burn;
        if (!options.hydro || mesh.speciesCount() != int(nuclear::count) ||
            options.slot.size() != nuclear::count || !(dt > 0 && std::isfinite(dt)))
            throw std::invalid_argument("Invalid AMR burn configuration");
        std::array<bool, nuclear::count> used{};
        for (auto const s : options.slot) {
            if (s >= used.size() || used[s])
                throw std::invalid_argument("Invalid AMR burn transport slots");
            used[s] = true;
        }

        long double heat = 0;
        std::array<long double, nuclear::count> change{};
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p) || !selected(mesh.region(p)))
                continue;
            auto &gas = mesh.state(p);
            auto &live = mesh.speciesField(p);
            auto const cells = std::size_t(mesh.region(p).box.volume());
            if (live.cells != cells || live.density.size() != nuclear::count * cells ||
                live.higher.size() != live.density.size() * (gas[0].size() - 1))
                throw std::logic_error("Incomplete AMR species field");

            // Only energy and partial densities can change. The original
            // species vectors become the rollback copy without repacking.
            species::Block trial;
            trial.count = mesh.speciesCount();
            static_cast<species::Field &>(trial) = live;
            auto &saved = transaction.patches.emplace_back(Saved{gas.back(), live, gas.back(), {}});
            std::swap(saved.original, live);
            long double const n = mesh.baseWidth() * refinementPower(mesh.region(p).level);
            long double const volume = 1 / (n * n);
            heat += volume * nuclear::react<2, Gas::order, Degree::total, Gas::Grid::InvalidMean>(
                gas, trial, dt, true);
            for (std::size_t s = 0; s < change.size(); ++s) {
                long double delta = 0;
                for (std::size_t i = s * cells; i < (s + 1) * cells; ++i)
                    delta += static_cast<long double>(trial.density[i]) - saved.original.density[i];
                change[s] += volume * delta;
            }
            live = std::move(static_cast<species::Field &>(trial));
            result.result.updates += cells;
        }
        mesh.checkOwnedRestart(true);
        result.result.sourceHeat = double(heat);
        result.values.assign(change.begin(), change.end());
        if (!std::isfinite(result.result.sourceHeat))
            throw std::overflow_error("Nonfinite AMR heat budget");
        for (double delta : result.values)
            if (!std::isfinite(delta))
                throw std::overflow_error("Nonfinite AMR species budget");
    } catch (...) {
        error = std::current_exception();
    }
    double const interval = error ? 0 : dt;
    auto const vote = distributed::maximum({double(bool(error)), interval, -interval, 0.});
    if (error)
        std::rethrow_exception(error);
    if (vote[0] || vote[1] != -vote[2])
        throw std::runtime_error("Rejected AMR burn on another owner or inconsistent interval");
    transaction.accepted = true;
    return result;
}

}    // namespace amr::burn
