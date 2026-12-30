#include <algorithm>
#include <array>
#include <cstddef>
#include <exception>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/all_to_all.hpp>
#include <hpx/collectives/broadcast.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/collectives/gather.hpp>
#include <hpx/collectives/scatter.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/modules/threading_base.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "amr_console.hpp"
#include "amr_profile.hpp"

namespace amr::distributed {

namespace c = hpx::collectives;

std::size_t rank() {
    return hpx::threads::get_self_ptr() ? hpx::get_locality_id() : 0;
}

std::size_t sites() {
    return hpx::threads::get_self_ptr() ? hpx::get_initial_num_localities() : 1;
}

namespace {

struct Sequence {
    explicit Sequence(char const *name)
        : comm(c::create_communicator(name, c::num_sites_arg{sites()}, c::this_site_arg{rank()})) {}

    c::communicator comm;
    std::size_t generation = 0;
};

struct Collectives {
    Sequence buffers{"/octoII/amr/exchange/"};
    Sequence limits{"/octoII/amr/maximum/"};
};

Collectives &collectives() {
    // The driver reuses the communicators and positive sequence numbers
    // across simulations. Release both while the HPX runtime is still alive.
    static Collectives *active = nullptr;
    if (!active) {
        auto state = std::make_unique<Collectives>();
        auto *const ptr = state.get();
        hpx::register_pre_shutdown_function([owner = std::move(state)]() mutable {
            active = nullptr;
            owner.reset();
        });
        active = ptr;
    }
    return *active;
}

}    // namespace

struct ComponentMaximum {
    std::array<double, 4> operator()(std::array<double, 4> a, std::array<double, 4> const &b) const {
        for (std::size_t i = 0; i < a.size(); ++i) {
            a[i] = std::max(a[i], b[i]);
        }
        return a;
    }

    template <typename Archive>
    void serialize(Archive &, unsigned) {}
};

template <class T, class Work>
static std::vector<std::vector<T>> transfer(std::vector<std::vector<T>> &&outgoing, Work work) {
    std::size_t const count = sites();
    if (outgoing.size() != count) {
        throw std::invalid_argument("AMR exchange requires one buffer per locality");
    }
    if (count == 1) {
        work();
        return std::move(outgoing);
    }
    std::size_t const me = rank();
    profile::Measure measure{profile::buffers};
    auto &seq = collectives().buffers;
    // Self traffic must never pass through the communicator's root.
    std::vector<T> local;
    local.swap(outgoing[me]);
    OCTOII_APEX_PHASE(transferTime, "exchange.post");
    auto pending = c::all_to_all(seq.comm, std::move(outgoing), c::this_site_arg{me},
        c::generation_arg{++seq.generation});
    if constexpr (std::is_same_v<Work, InteriorWork>) {
        OCTOII_APEX_NEXT(transferTime, "exchange.interior");
        auto const begin = profile::now();
        std::exception_ptr failure;
        try {
            work();
        } catch (...) {
            failure = std::current_exception();
        }
        // Count only posting and exposed wait as communication, not work
        // done by this driver before the get.
        if (profile::enabled) {
            measure.start += profile::now() - begin;
        }
        if (failure) {
            // Finish this generation before voting. An HPX suspension can
            // migrate this task, so never wait inside an active catch.
            OCTOII_APEX_NEXT(transferTime, "exchange.wait");
            pending.wait();
            std::rethrow_exception(failure);
        }
    }
    OCTOII_APEX_NEXT(transferTime, "exchange.wait");
    auto incoming = pending.get();
    incoming[me].swap(local);
    return incoming;
}

std::vector<std::vector<double>> exchange(std::vector<std::vector<double>> &&outgoing) {
    return transfer(std::move(outgoing), [] {});
}

Words exchangeWords(Words &&outgoing) {
    return transfer(std::move(outgoing), [] {});
}

// The driver finishes each operation before starting the next one, including
// when switching between console transfers and ordinary peer exchanges.
static auto consoleTransfer(auto post) {
    profile::Measure measure{profile::buffers};
    auto &seq = collectives().buffers;
    OCTOII_APEX_PHASE(transferTime, "exchange.post");
    auto pending = post(seq.comm, c::this_site_arg{rank()}, c::generation_arg{++seq.generation});
    OCTOII_APEX_NEXT(transferTime, "exchange.wait");
    return pending.get();
}

std::vector<std::vector<double>> gatherRows(std::vector<double> &&local) {
    if (sites() == 1) {
        std::vector<std::vector<double>> rows(1);
        rows[0] = std::move(local);
        return rows;
    }
    if (!rank()) {
        return consoleTransfer([&](auto &comm, auto site, auto gen) {
            return c::gather_here(comm, std::move(local), site, gen);
        });
    }
    consoleTransfer([&](auto &comm, auto site, auto gen) {
        return c::gather_there(comm, std::move(local), site, gen);
    });
    return {};
}

std::vector<double> scatterRows(std::vector<std::vector<double>> &&rows) {
    if (sites() == 1) return std::move(rows.at(0));
    return consoleTransfer([&](auto &comm, auto site, auto gen) {
        if (!site) return c::scatter_to(comm, std::move(rows), site, gen);
        return c::scatter_from<std::vector<double>>(comm, site, gen);
    });
}

template <class T>
static std::vector<T> broadcastRow(std::vector<T> &&row) {
    if (sites() == 1) return std::move(row);
    return consoleTransfer([&](auto &comm, auto site, auto gen) {
        if (!site) return c::broadcast_to(comm, std::move(row), site, gen);
        return c::broadcast_from<std::vector<T>>(comm, site, gen);
    });
}

std::vector<double> broadcastRows(std::vector<double> &&row) {
    return broadcastRow(std::move(row));
}

std::vector<std::uint32_t> broadcastRows(std::vector<std::uint32_t> &&row) {
    return broadcastRow(std::move(row));
}

std::vector<std::vector<double>> exchangeDuring(
    std::vector<std::vector<double>> &&outgoing, InteriorWork work) {
    return transfer(std::move(outgoing), work);
}

std::array<double, 4> maximum(std::array<double, 4> local) {
    if (sites() == 1) {
        return local;
    }
    profile::Measure measure{profile::limits};
    auto &seq = collectives().limits;
    OCTOII_APEX_PHASE(reduceTime, "maximum");
    return c::all_reduce(seq.comm, std::move(local), ComponentMaximum{}, c::this_site_arg{rank()},
        c::generation_arg{++seq.generation}).get();
}

}    // namespace amr::distributed
