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
#include "amr_console.hpp"

namespace amr::distributed {

// Each owner packs in layout order. Two owners exchange directly. For
// larger jobs, gather once on rank zero and return only the combined row.
// A nontrivial finish runs only on the root, even with two owners, so its
// result can include ordered particle moments. Return that result
// in place of the reduced row. Console-only operations specify one site.
template <typename Accumulator, std::size_t N, typename Total, typename Finish, typename Prepare>
auto sumRows(auto const &mesh, std::size_t sites, auto const &row, auto const &pack,
    auto const &account, Finish finish, Prepare prepare) {
    using Buffers = std::vector<std::vector<double>>;
    std::array<Total, N> total{};
    bool const direct = sites == 2 && std::is_same_v<Finish, std::identity>;
    std::size_t const me = sites == 1 ? 0 : rank();
    Buffers incoming;
    if (sites > 1) {
        auto local = me || direct ? pack() : std::vector<double>{};
        if (!local.empty()) account(local.size() * sizeof(double));
        if (direct) {
            Buffers outgoing(2);
            outgoing[1 - me] = std::move(local);
            incoming = exchange(std::move(outgoing));
        } else {
            incoming = gatherRows(std::move(local));
        }
    }
    if (!me || direct) {
        std::array<Accumulator, N> sums{};
        std::vector<std::size_t> offset(incoming.size());
        std::size_t owned = 0;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (mesh.owns(p)) {
                auto const &local = row(p, owned++);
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
    std::vector<double> reply;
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
            reply.assign(result.begin(), result.end());
            for (std::size_t peer = 1; peer < sites; ++peer)
                account(reply.size() * sizeof(double));
        }
    }
    auto const received = broadcastRows(std::move(reply));
    if (failure) {
        std::rethrow_exception(failure);
    }
    if (me) {
        if (received.size() != result.size()) {
            throw std::runtime_error("Invalid AMR moment reduction reply");
        }
        std::copy_n(received.begin(), result.size(), result.begin());
    }
    return result;
}

template <typename Accumulator, std::size_t N, typename Total = double, typename Finish = std::identity,
    typename Prepare = std::nullptr_t>
auto sumPatches(auto const &mesh, std::size_t sites,
    auto const &row, auto const &account, Finish finish = {}, Prepare prepare = nullptr) {
    auto const pack = [&] {
        std::vector<double> out;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (mesh.owns(p)) {
                auto const &sums = row(p);
                out.insert(out.end(), sums.begin(), sums.end());
            }
        }
        return out;
    };
    return sumRows<Accumulator, N, Total>(mesh, sites,
        [&](std::size_t p, std::size_t) -> decltype(auto) { return row(p); },
        pack, account, std::move(finish), std::move(prepare));
}

// Gravity writes directly into the wire buffer. With a nontrivial finish
// only the root reads local rows, so the other owners can transfer theirs.
template <std::size_t N>
auto sumGravityPatches(auto const &mesh, std::size_t sites, std::vector<double> rows,
    auto const &account, auto finish, auto prepare) {
    static_assert(!std::is_same_v<decltype(finish), std::identity>);
    auto const row = [&](std::size_t, std::size_t j) { return rows.data() + N * j; };
    return sumRows<long double, N, long double>(mesh, sites, row,
        [&] { return std::move(rows); }, account, std::move(finish), std::move(prepare));
}

}    // namespace amr::distributed
