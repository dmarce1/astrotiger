#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace amr::distributed {

std::size_t rank();
std::size_t sites();

// One driver per locality enters these collectives in the same order, even
// when it owns no patches. Outside HPX both operations use a single site.
// Supply one buffer per destination, including empty ones. The returned
// buffers are indexed by source and preserve each sender's order.
std::vector<std::vector<double>> exchange(std::vector<std::vector<double>> &&outgoing);

// Each peer derives its halo lengths from the common exchange plan. The
// direct path can post exact receives without sending a count first.
std::vector<std::vector<double>> exchangeHalos(std::vector<std::vector<double>> &&outgoing,
    std::span<std::size_t const> lengths);

// Componentwise maxima in one collective, including any solver failure flag.
std::array<double, 4> maximum(std::array<double, 4> local);

}    // namespace amr::distributed
