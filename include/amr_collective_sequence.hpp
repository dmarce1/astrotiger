#pragma once

#include <cstddef>
#include <memory>
#include <utility>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/modules/runtime_local.hpp>

#include "amr_collectives.hpp"

namespace amr::distributed {

// One driver per locality. Keep the state across simulations, but release
// its communicators before HPX shuts down, including on a runtime restart.
template <class State>
State &driverCollective() {
    static State *active = nullptr;
    if (!active) {
        auto state = std::make_unique<State>();
        auto *const ptr = state.get();
        hpx::register_pre_shutdown_function([owner = std::move(state)]() mutable {
            active = nullptr;
            owner.reset();
        });
        active = ptr;
    }
    return *active;
}

// The reducer identifies the protocol. Several payload types can share
// one sequence (multigroup setup, intervals and evolution requests).
template <class Op>
auto &reductionSequence() {
    namespace c = hpx::collectives;
    struct Sequence {
        c::communicator comm = c::create_communicator(Op::name,
            c::num_sites_arg{sites()}, c::this_site_arg{rank()});
        std::size_t generation = 0;
    };
    return driverCollective<Sequence>();
}

template <class Op, class T>
auto reduceOwners(T &&local) {
    namespace c = hpx::collectives;
    auto &s = reductionSequence<Op>();
    return c::all_reduce(s.comm, std::forward<T>(local), Op{}, c::this_site_arg{rank()},
        c::generation_arg{++s.generation}).get();
}

}    // namespace amr::distributed
