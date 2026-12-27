// HPX patch owners exchange only boundary strips. Each locality performs
// the DG kicks, accepted face work and thermal exchanges on its own GPU.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <iterator>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include "amr_gpu_vote.hpp"
#include "amr_exchange.hpp"
#include "cuda_owner_gravity.hpp"

namespace amr::gravity_work {

using PatchField = std::vector<std::vector<double>>;

inline void ownerKick(auto &u, double const *g, double dt, std::vector<double> &work,
    std::vector<double> *heat, double *previous, double const *current) {
    using State = astro_cuda::hydro::Modes<3, false>;
    int const count = int(work.size());
    std::vector<State> packed(count);
    for (int f = 0; f < 5; ++f)
        for (int m = 0; m < astro_cuda::hydro::Basis<3>::modes; ++m)
            for (int i = 0; i < count; ++i)
                packed[i].value[f][m] = u[f][m][i];
    if (heat) heat->resize(count);
    astro_cuda::hydro::kickOwnerGravity(count, packed.data(), g, dt, work.data(),
        heat ? heat->data() : nullptr, previous, current);
    for (int f : {0, 1, 2, 4})
        for (int m = 0; m < astro_cuda::hydro::Basis<3>::modes; ++m)
            for (int i = 0; i < count; ++i)
                u[f][m][i] = packed[i].value[f][m];
}

inline void ownerSettle(auto &mesh, PatchField &mid, PatchField &heat, PatchField &work) {
    std::optional<astro_cuda::hydro::OwnerWork> device;
    std::vector<int> start;
    int cells = 0, total = 0;
    std::vector<double> values;
    auto const flatten = [&](auto const &field) {
        for (std::size_t p = 0; p < mesh.size(); ++p)
            std::copy(field[p].begin(), field[p].end(), values.begin() + start[p]);
    };
    int flags = ownerPhase([&] {
        device.emplace();
        start.resize(mesh.size());
        for (bool owned : {true, false}) {
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                if (mesh.owns(p) != owned) continue;
                if (mid[p].size() > std::size_t(std::numeric_limits<int>::max() - total))
                    throw std::length_error("CUDA gravity strip exceeds index range");
                start[p] = total;
                total += int(mid[p].size());
            }
            if (owned) cells = total;
        }
        if (cells > std::numeric_limits<int>::max() / 24)
            throw std::length_error("CUDA gravity face list exceeds index range");
        values.resize(total);
        if (!cells) return 0;
        std::vector<int> row(std::size_t(cells) + 1);
        auto const index = [&](Cell c) { return start[c.patch] + c.index; };
        // Interior callbacks of different patches may run concurrently.
        // Each writes only its own rows. Interfaces follow in plan order.
        mesh.visitMassFluxes([&](Cell l, Cell r, double, double) {
            if (mesh.owns(l.patch)) ++row[index(l) + 1];
            if (mesh.owns(r.patch)) ++row[index(r) + 1];
        });
        for (int i = 0; i < cells; ++i) row[i + 1] += row[i];
        std::vector<int> other(row.back());
        std::vector<double> transfer(row.back());
        {
            auto cursor = row;
            auto const put = [&](Cell a, Cell b, double flux) {
                if (!mesh.owns(a.patch)) return;
                int const k = cursor[index(a)]++;
                other[k] = index(b);
                transfer[k] = flux;
            };
            mesh.visitMassFluxes([&](Cell l, Cell r, double dl, double dr) {
                put(l, r, dl);
                put(r, l, -dr);
            });
        }
        std::vector<double> energy(cells), reserve(cells), debit(cells);
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const &u = mesh.state(p)[4][0];
            std::copy(std::begin(u), std::end(u), energy.begin() + start[p]);
            std::copy(heat[p].begin(), heat[p].end(), reserve.begin() + start[p]);
            std::copy(work[p].begin(), work[p].end(), debit.begin() + start[p]);
        }
        flatten(mid);
        return device->start(cells, total, row.data(), other.data(), transfer.data(),
            values.data(), energy.data(), reserve.data(), debit.data());
    });
    mesh.clearMassFluxes();
    heat.clear();
    work.clear();
    // Reuse the midpoint strips for balances, then for shares. Both are
    // extensive so coarse-fine and remote budgets use the same units.
    auto const exchange = [&] {
        for (std::size_t p = 0; p < mesh.size(); ++p)
            if (mesh.owns(p))
                std::copy_n(values.data() + start[p], mid[p].size(), mid[p].begin());
        mesh.exchangeGravityPotential(mid);
        flatten(mid);
    };
    std::vector<int> levels;
    for (int sweep = 0; flags & 1; ++sweep) {
        if (sweep == 24 || (sweep && !(flags & 4)))
            throw std::domain_error("Insufficient neighboring heat for gravitational work");
        ownerPhase([&] {
            if (!sweep) {
                levels.resize(cells);
                for (std::size_t p = 0; p < mesh.size(); ++p)
                    if (mesh.owns(p))
                        std::fill_n(levels.data() + start[p], mid[p].size(), mesh.region(p).level);
            }
            device->balance(levels.data(), values.data());
            return 0;
        });
        exchange();
        ownerPhase([&] {
            device->offers(values.data(), values.data());
            return 0;
        });
        exchange();
        flags = ownerPhase([&] { return device->sweep(values.data()); });
    }
    ownerPhase([&] {
        device->commit(values.data());
        return 0;
    });
    for (std::size_t p = 0; p < mesh.size(); ++p)
        if (mesh.owns(p))
            std::copy_n(values.data() + start[p], mid[p].size(), std::begin(mesh.state(p)[4][0]));
}

}    // namespace amr::gravity_work
