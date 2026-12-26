// Deterministic reductions across the complete leaf layout.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"

namespace amr::distributed {

// Each owner packs in layout order. Two owners exchange directly. For
// larger jobs, gather once on rank zero and return only the combined row.
// Sites is explicitly one for console-only operations in an HPX process.
template <typename Accumulator, std::size_t N>
std::array<double, N> sumPatches(auto const &mesh, std::size_t sites,
    auto const &row, auto const &account) {
    using Buffers = std::vector<std::vector<double>>;
    std::array<double, N> total{};
    auto const exchangeRows = [&](Buffers buffers) {
        for (auto const &buffer : buffers) {
            if (!buffer.empty()) {
                account(buffer.size() * sizeof(double));
            }
        }
        return exchange(std::move(buffers));
    };
    std::size_t const me = sites == 1 ? 0 : rank();
    Buffers incoming;
    if (sites > 1) {
        Buffers outgoing(sites);
        if (me || sites == 2) {
            auto &out = outgoing[sites == 2 ? 1 - me : 0];
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                if (mesh.owns(p)) {
                    auto const &sums = row(p);
                    out.insert(out.end(), sums.begin(), sums.end());
                }
            }
        }
        incoming = exchangeRows(std::move(outgoing));
    }
    if (!me || sites == 2) {
        std::array<Accumulator, N> sums{};
        std::vector<std::size_t> offset(incoming.size());
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (mesh.owns(p)) {
                auto const &local = row(p);
                for (std::size_t i = 0; i < N; ++i) {
                    sums[i] += local[i];
                }
            } else {
                auto const owner = mesh.owner(p);
                for (auto &x : sums) {
                    x += incoming[owner].at(offset[owner]++);
                }
            }
        }
        std::copy(sums.begin(), sums.end(), total.begin());
    }
    if (sites > 2) {
        Buffers replies(sites);
        if (!me) {
            for (std::size_t peer = 1; peer < sites; ++peer) {
                replies[peer].assign(total.begin(), total.end());
            }
        }
        auto const result = exchangeRows(std::move(replies));
        if (me) {
            std::copy_n(result[0].begin(), N, total.begin());
        }
    }
    return total;
}

}    // namespace amr::distributed
