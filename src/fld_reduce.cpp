#include <array>
#include <cstddef>
#include <memory>
#include <utility>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_collectives.hpp"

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
        c::communicator comm = c::create_communicator("/astrotiger/fld/sum/",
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
