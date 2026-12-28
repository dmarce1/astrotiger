// Sparse per-destination HPX actions for one collective owner phase.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <map>
#include <span>
#include <utility>
#include <vector>

#include <hpx/modules/futures.hpp>

namespace mcfld::mail {

// One action per touched destination may be outstanding while the next
// batch is filled. Keep its future in the route before posting elsewhere.
// Waiting for a previous batch to the same destination does not drain
// other routes. The receiver sorts packet IDs before resuming histories.
template <class Batch, class Reply = void>
struct Route {
    Batch batch;
    hpx::future<Reply> pending;

    void post(auto const &submit) {
        if (!batch.size()) return;
        if (pending.valid()) pending.get();
        pending = submit(std::exchange(batch, {}));
    }
};

// Keep every source valid through the final reply, including when a
// different peer has already failed. Never suspend in a catch block.
void drain(auto &routes, std::exception_ptr &failure) {
    for (auto &[peer, route] : routes) {
        if (!route.pending.valid()) continue;
        try {
            route.pending.get();
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
}

// Request the first chunk from every neighbor before consuming any reply.
// Each completed reply frees its one slot for the next bounded request.
void pullFaces(auto const &remote, std::size_t limit, auto const &request, auto const &consume) {
    using Indices = std::vector<std::uint32_t>;
    std::map<unsigned, Route<Indices, std::vector<double>>> routes;
    for (std::uint32_t g = 0; g < remote.size(); ++g) routes[remote[g].owner].batch.push_back(g);
    std::exception_ptr failure;
    try {
        auto post = [&](unsigned peer, auto &route, std::size_t start) {
            auto const n = std::min(limit, route.batch.size() - start);
            Indices ids;
            ids.reserve(n);
            for (std::size_t j = start; j < start + n; ++j)
                ids.push_back(remote[route.batch[j]].cell);
            route.pending = request(peer, std::move(ids));
        };
        for (auto &[peer, route] : routes) post(peer, route, 0);
        for (std::size_t start = 0; !routes.empty(); start += limit) {
            for (auto it = routes.begin(); it != routes.end();) {
                auto &[peer, route] = *it;
                auto const n = std::min(limit, route.batch.size() - start);
                consume(std::span(route.batch).subspan(start, n), route.pending.get());
                if (start + n == route.batch.size()) {
                    it = routes.erase(it);
                } else {
                    post(peer, route, start + n);
                    ++it;
                }
            }
        }
    } catch (...) {
        failure = std::current_exception();
    }
    if (failure) {
        drain(routes, failure);
        std::rethrow_exception(failure);
    }
}

} // namespace mcfld::mail
