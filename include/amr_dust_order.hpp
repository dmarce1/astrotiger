// Shared packet slots identify physical grains, independently of where
// each locality stores them. Equal definitions match by occurrence.
#pragma once

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <utility>
#include <vector>

#include "dust_drag.hpp"

namespace dust::grain_order {

// Positive finite doubles sort by their bit patterns. Keep the comparison
// total even on malformed inputs until all owners reach the validation vote.
inline auto indices(std::size_t count, auto const &key) {
    auto const bits = [&](auto k) {
        auto const [r, density] = key(k);
        return std::pair{std::bit_cast<std::uint64_t>(r), std::bit_cast<std::uint64_t>(density)};
    };
    auto const before = [&](auto a, auto b) {
        auto const x = bits(a), y = bits(b);
        return x == y ? a < b : x > y;
    };
    std::vector<std::size_t> slots(count);
    std::iota(slots.begin(), slots.end(), std::size_t{0});
    std::sort(slots.begin(), slots.end(), before);
    return slots;
}

class Slots {
    std::vector<std::size_t> local_;

public:
    Slots() = default;

    explicit Slots(std::span<Grain const> grains) {
        auto const key = [&](std::size_t k) {
            return std::pair{grains[k].radius, grains[k].materialDensity};
        };
        for (std::size_t i = 1; i < grains.size(); ++i)
            if (key(i - 1) < key(i)) {
                local_ = indices(grains.size(), key);
                break;
            }
    }

    std::size_t operator[](std::size_t wire) const {
        return local_.empty() ? wire : local_[wire];
    }

    drag_detail::Rates rates(std::span<Grain const> grains) const {
        if (local_.empty()) return drag_detail::Rates(grains);
        std::vector<Grain> sorted;
        sorted.reserve(local_.size());
        for (auto k : local_) sorted.push_back(grains[k]);
        return drag_detail::Rates(sorted);
    }
};

} // namespace dust::grain_order
