#include <array>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/create_communicator.hpp>
#ifdef OCTOII_FLD_CUDA
#include <hpx/include/actions.hpp>
#include <hpx/lcos_local/receive_buffer.hpp>
#include <hpx/naming_base/id_type.hpp>
#include <hpx/serialization/vector.hpp>
#endif
#include <hpx/modules/runtime_local.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_collectives.hpp"
#include "amr_profile.hpp"

namespace fld::detail {
namespace c = hpx::collectives;
using Pair = std::array<double, 2>;

struct Sum {
    Pair operator()(Pair a, Pair const &b) const {
        return {a[0] + b[0], a[1] + b[1]};
    }

    template <typename Archive>
    void serialize(Archive &, unsigned) {}
};

// One driver per locality, like the AMR halo and maximum collectives.
Pair globalSum(Pair local) {
    struct Sequence {
        c::communicator comm = c::create_communicator("/octoII/fld/sum/",
            c::num_sites_arg{amr::distributed::sites()}, c::this_site_arg{amr::distributed::rank()});
        std::size_t generation = 0;
    };
    static Sequence *active = nullptr;
    if (!active) {
        auto sequence = std::make_unique<Sequence>();
        auto *ptr = sequence.get();
        hpx::register_pre_shutdown_function([owner = std::move(sequence)]() mutable {
            active = nullptr;
            owner.reset();
        });
        active = ptr;
    }
    return c::all_reduce(active->comm, std::move(local), Sum{},
        c::this_site_arg{amr::distributed::rank()}, c::generation_arg{++active->generation}).get();
}

}    // namespace fld::detail

#ifdef OCTOII_FLD_CUDA

namespace fld::detail {

using Halo = std::vector<double>;

// A peer can post before this owner arrives or while it is still consuming
// the preceding message. Keep tags across batches, just like globalSum.
template <typename T>
auto &inbox() {
    static hpx::lcos::local::receive_buffer<T> messages;
    return messages;
}

void receiveDots(std::size_t tag, Pair values) {
    inbox<Pair>().store_received(tag, std::move(values));
}

void receiveHalo(std::size_t tag, Halo values) {
    inbox<Halo>().store_received(tag, std::move(values));
}

}    // namespace fld::detail

HPX_PLAIN_ACTION(fld::detail::receiveDots, fldReceiveDots_action);
HPX_PLAIN_ACTION(fld::detail::receiveHalo, fldReceiveHalo_action);

namespace fld::detail {

// Exactly two owners, one driver on each. Both post their input in the
// same round, so neither waits for a gather followed by a return trip.
template <class Action, class T>
T swapWithPeer(std::size_t other, T data) {
    static std::size_t generation = 0;
    auto const tag = ++generation;
    auto incoming = inbox<T>().receive(tag);
    hpx::post<Action>(hpx::naming::get_id_from_locality_id(other), tag, std::move(data));
    return incoming.get();
}

Pair peerSum(Pair local) {
    auto const me = amr::distributed::rank();
    auto const peer = swapWithPeer<fldReceiveDots_action>(1 - me, local);
    return me ? Sum{}(peer, local) : Sum{}(local, peer);
}

std::vector<Halo> peerExchange(std::vector<Halo> outgoing) {
    namespace profile = amr::distributed::profile;
    profile::Measure timer{profile::buffers};
    auto const other = 1 - amr::distributed::rank();
    outgoing[other] = swapWithPeer<fldReceiveHalo_action>(other, std::move(outgoing[other]));
    return outgoing;
}

}    // namespace fld::detail

#endif
