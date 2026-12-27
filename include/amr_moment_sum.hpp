// Deterministic reductions across the complete leaf layout.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <exception>
#include <functional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"

namespace amr::distributed {

// Each owner packs in layout order. Two owners exchange directly. For
// larger jobs, gather once on rank zero and return only the combined row.
// A nontrivial finish runs only on the root, even with two owners, so its
// result can include ordered particle moments. Return that result
// in place of the reduced row. Console-only operations specify one site.
template <typename Accumulator, std::size_t N, typename Total = double, typename Finish = std::identity,
    typename Prepare = std::nullptr_t>
auto sumPatches(auto const &mesh, std::size_t sites,
    auto const &row, auto const &account, Finish finish = {}, Prepare prepare = nullptr) {
    using Buffers = std::vector<std::vector<double>>;
    std::array<Total, N> total{};
    bool const direct = sites == 2 && std::is_same_v<Finish, std::identity>;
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
        if (me || direct) {
            auto &out = outgoing[direct ? 1 - me : 0];
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                if (mesh.owns(p)) {
                    auto const &sums = row(p);
                    out.insert(out.end(), sums.begin(), sums.end());
                }
            }
        }
        incoming = exchangeRows(std::move(outgoing));
    }
    if (!me || direct) {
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
    // A distributed particle fold starts from the console gas sum.
    // All owners enter it before waiting for the correction broadcast.
    if constexpr (!std::is_same_v<Prepare, std::nullptr_t>) prepare(total);
    if (sites == 1 || direct) {
        return finish(total);
    }
    Buffers replies(sites);
    std::decay_t<decltype(finish(total))> result{};
    std::exception_ptr failure;
    if (!me) {
        try {
            result = finish(total);
        } catch (...) {
            // Send empty replies so peers leave the collective on failure.
            failure = std::current_exception();
        }
        if (!failure) {
            for (std::size_t peer = 1; peer < sites; ++peer) {
                replies[peer].assign(result.begin(), result.end());
            }
        }
    }
    auto const received = exchangeRows(std::move(replies));
    if (failure) {
        std::rethrow_exception(failure);
    }
    if (me) {
        if (received[0].size() != result.size()) {
            throw std::runtime_error("Invalid AMR moment reduction reply");
        }
        std::copy_n(received[0].begin(), result.size(), result.begin());
    }
    return result;
}

}    // namespace amr::distributed
