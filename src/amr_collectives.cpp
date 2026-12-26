#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/all_to_all.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/modules/threading.hpp>
#include <hpx/modules/threading_base.hpp>
#if defined(ASTROTIGER_HPX_MPI) && defined(HPX_HAVE_PARCELPORT_MPI) && \
    __has_include(<hpx/mpi_base/mpi_environment.hpp>)
#include <hpx/mpi_base/mpi_environment.hpp>
#if MPI_VERSION >= 3
#define ASTROTIGER_AMR_MPI
#endif
#endif
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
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

#ifdef ASTROTIGER_AMR_MPI
void checkMpi(int result) {
    if (result != MPI_SUCCESS) {
        char text[MPI_MAX_ERROR_STRING];
        int length;
        MPI_Error_string(result, text, &length);
        // A failed MPI request can leave other requests in flight. Never
        // let an exception release their buffers or enter the RK retry.
        std::fprintf(stderr, "AMR MPI transport failed: %.*s\n", length, text);
        MPI_Abort(hpx::util::mpi_environment::communicator(), result);
        std::abort();
    }
}

// The caller has joined all local patch tasks. Yield while MPI progresses
// so one-worker sites can continue servicing HPX parcels and callbacks.
void complete(MPI_Request *requests, int count = 1) {
    int done = 0;
    while (!done) {
        checkMpi(MPI_Testall(count, requests, &done, MPI_STATUSES_IGNORE));
        if (!done) {
            hpx::this_thread::yield();
        }
    }
}

// One communicator for AMR. Never use the parcelport's message tags for
// application traffic. The HPX fallback is also used for non-MPI launches.
struct Direct {
    MPI_Comm comm = MPI_COMM_NULL;

    Direct() {
        using Env = hpx::util::mpi_environment;
        // Decide collectively even if a rank has a different environment.
        bool const local = Env::enabled() && Env::multi_threaded() &&
            Env::communicator() != MPI_COMM_NULL &&
            Env::size() == int(sites()) && Env::rank() == int(rank()) &&
            !std::getenv("ASTROTIGER_AMR_HPX_COLLECTIVES");
        if (!c::all_reduce("/astrotiger/amr/direct/", int(local), std::bit_and<int>{},
                c::num_sites_arg{sites()}, c::this_site_arg{rank()}).get()) {
            return;
        }
        MPI_Request request;
        checkMpi(MPI_Comm_idup(Env::communicator(), &comm, &request));
        complete(&request);
        if (profile::enabled && rank() == 0) {
            std::fprintf(stderr, "amr_transport direct_mpi=1\n");
        }
    }

    ~Direct() {
        if (comm != MPI_COMM_NULL) {
            MPI_Comm_free(&comm);
        }
    }

    void transfer(std::vector<std::vector<double>> const &outgoing,
        std::vector<std::vector<double>> &incoming) const {
        // Partition has derived both sizes from the same donor order.
        // No count handshake, root relay or message for an empty peer.
        constexpr size_t chunk = std::numeric_limits<int>::max();
        size_t count = 0;
        for (size_t peer = 0; peer < incoming.size(); ++peer) {
            count += (incoming[peer].size() + chunk - 1) / chunk;
            count += (outgoing[peer].size() + chunk - 1) / chunk;
        }
        std::vector<MPI_Request> requests;
        requests.reserve(count);
        auto const post = [&](auto &buffers, auto operation) {
            for (size_t peer = 0; peer < buffers.size(); ++peer) {
                auto &v = buffers[peer];
                for (size_t i = 0; i < v.size(); i += chunk) {
                    auto const n = int(std::min(chunk, v.size() - i));
                    checkMpi(operation(v.data() + i, n, MPI_DOUBLE, int(peer), 0, comm,
                        &requests.emplace_back()));
                }
            }
        };
        post(incoming, MPI_Irecv);
        post(outgoing, MPI_Isend);
        if (!requests.empty()) {
            complete(requests.data(), int(requests.size()));
        }
    }
};
#endif

struct Collectives {
#ifdef ASTROTIGER_AMR_MPI
    Direct direct;
#endif
    Sequence buffers{"/astrotiger/amr/exchange/"};
    Sequence limits{"/astrotiger/amr/maximum/"};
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

std::vector<std::vector<double>> exchange(std::vector<std::vector<double>> &&outgoing) {
    std::size_t const count = sites();
    if (outgoing.size() != count) {
        throw std::invalid_argument("AMR exchange requires one buffer per locality");
    }
    if (count == 1) {
        return std::move(outgoing);
    }
    std::size_t const me = rank();
    profile::Measure measure{profile::buffers};
    auto &seq = collectives().buffers;
    // Self traffic must never pass through the communicator's root.
    std::vector<double> local;
    local.swap(outgoing[me]);
    auto incoming = c::all_to_all(seq.comm, std::move(outgoing), c::this_site_arg{me},
        c::generation_arg{++seq.generation}).get();
    incoming[me].swap(local);
    return incoming;
}

std::vector<std::vector<double>> exchangeHalos(std::vector<std::vector<double>> &&outgoing,
    std::span<std::size_t const> lengths) {
    if (outgoing.size() != sites() || lengths.size() != sites()) {
        throw std::invalid_argument("AMR halo peer count mismatch");
    }
#ifdef ASTROTIGER_AMR_MPI
    if (sites() > 1 && collectives().direct.comm != MPI_COMM_NULL) {
        profile::Measure measure{profile::buffers};
        std::vector<std::vector<double>> incoming(lengths.size());
        for (size_t i = 0; i < lengths.size(); ++i) {
            incoming[i].resize(lengths[i]);
        }
        collectives().direct.transfer(outgoing, incoming);
        return incoming;
    }
#endif
    return exchange(std::move(outgoing));
}

std::array<double, 4> maximum(std::array<double, 4> local) {
    if (sites() == 1) {
        return local;
    }
    profile::Measure measure{profile::limits};
#ifdef ASTROTIGER_AMR_MPI
    if (auto comm = collectives().direct.comm; comm != MPI_COMM_NULL) {
        MPI_Request request;
        checkMpi(MPI_Iallreduce(MPI_IN_PLACE, local.data(), int(local.size()), MPI_DOUBLE, MPI_MAX,
            comm, &request));
        complete(&request);
        return local;
    }
#endif
    auto &seq = collectives().limits;
    return c::all_reduce(seq.comm, std::move(local), ComponentMaximum{}, c::this_site_arg{rank()},
        c::generation_arg{++seq.generation}).get();
}

}    // namespace amr::distributed
