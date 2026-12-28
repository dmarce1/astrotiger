// One uint64_t OR per regrid. No per-cell state or global list of tagged
// leaves. Like amr_collectives.cpp, sequence one driver per locality.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <utility>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/modules/runtime_local.hpp>

#include "amr_collectives.hpp"

namespace amr::moments {

inline std::uint64_t unionTags(std::uint64_t local) {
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
    return c::all_reduce(active->comm, std::move(local), std::bit_or<std::uint64_t>{},
        c::this_site_arg{distributed::rank()}, c::generation_arg{++active->generation}).get();
}

}    // namespace amr::moments
