// One packed OR per regrid. No per-cell state or global list of tagged
// leaves. Like amr_collectives.cpp, sequence one driver per locality.
#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"

namespace amr::moments {

using TagWords = std::vector<std::uint64_t>;

inline constexpr int tileSize = 4;
inline constexpr int tileCount(int width) { return (width + tileSize - 1) / tileSize; }
inline constexpr std::size_t wordCount(int width) { return (tileCount(width) + 63) / 64; }

inline bool taggedTile(TagWords const& mask, int i) {
    return (mask[i / 64] >> (i % 64)) & 1;
}

inline bool validTags(TagWords const& mask, int width) {
    int const bits = tileCount(width) % 64;
    return mask.size() == wordCount(width) && (!bits || !(mask.back() >> bits));
}

// Expand the original flags once. Carry bits between words and across
// the actual periodic seam, which can fall inside the final word.
inline void bufferTags(TagWords& mask, int width) {
    int const last = tileCount(width) - 1;
    bool left = taggedTile(mask, last), right = taggedTile(mask, 0);
    bool const cross = width % tileSize && last > 0;
    if (cross) {
        // A short final tile cannot absorb a full four-cell halo.
        // The halo from either neighbor reaches the other one.
        left |= taggedTile(mask, last - 1);
    }
    for (std::size_t i = 0; i < mask.size(); ++i) {
        auto const bits = mask[i];
        auto const high = i + 1 < mask.size() ? mask[i + 1] << 63 : std::uint64_t(right) << (last % 64);
        mask[i] = bits | (bits << 1) | (bits >> 1) | high | std::uint64_t(left);
        left = bits >> 63;
    }
    if (cross && right) mask[(last - 1) / 64] |= std::uint64_t{1} << ((last - 1) % 64);
    mask.back() &= ~std::uint64_t{0} >> (63 - last % 64);
}

struct Union {
    TagWords operator()(TagWords a, TagWords const& b) const {
        for (std::size_t i = 0; i < a.size(); ++i) a[i] |= b[i];
        return a;
    }

    template <typename Archive>
    void serialize(Archive&, unsigned) {}
};

inline TagWords unionTags(TagWords local) {
    namespace c = hpx::collectives;
    struct Sequence {
        c::communicator comm = c::create_communicator("/octoII/amr/m1_tags/",
            c::num_sites_arg{distributed::sites()}, c::this_site_arg{distributed::rank()});
        std::size_t generation = 0;
    };
    static Sequence* active = nullptr;
    if (!active) {
        auto sequence = std::make_unique<Sequence>();
        auto* ptr = sequence.get();
        hpx::register_pre_shutdown_function([owner = std::move(sequence)]() mutable {
            active = nullptr;
            owner.reset();
        });
        active = ptr;
    }
    return c::all_reduce(active->comm, std::move(local), Union{},
        c::this_site_arg{distributed::rank()}, c::generation_arg{++active->generation}).get();
}

}    // namespace amr::moments
