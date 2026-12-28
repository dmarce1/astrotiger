// Sparse, ordered HPX streams for dust. Peers derive lengths and order
// from replicated patch geometry, so packets need no cell identifiers.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/collectives/all_gather.hpp>
#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"

namespace dust {

struct Traffic {
    std::size_t bytes = 0, packets = 0;
};

class Links {
    using Packet = std::vector<double>;
    std::optional<hpx::collectives::channel_communicator> channel_;
    mutable std::optional<hpx::collectives::communicator> tiles_;
    mutable std::size_t generation_ = 0;

public:
    std::size_t const me = amr::distributed::rank(), sites = amr::distributed::sites();

    Links() {
        namespace c = hpx::collectives;
        if (sites > 1)
            channel_.emplace(c::create_channel_communicator("/octoII/dust/leaves/",
                c::num_sites_arg{sites}, c::this_site_arg{me}).get());
    }

    // Only the sparse block marks are replicated. Retry uses a fresh
    // collective generation even though the mesh revision has not moved.
    template <class Tile>
    auto gatherTiles(std::vector<Tile> local) const {
        namespace c = hpx::collectives;
        if (!tiles_)
            tiles_.emplace(c::create_communicator("/octoII/dust/tiles/",
                c::num_sites_arg{sites}, c::this_site_arg{me}));
        return c::all_gather(*tiles_, std::move(local), c::this_site_arg{me},
            c::generation_arg{++generation_}).get();
    }

    // Agree before the zero-step shortcut too. A mismatched owner must
    // not strand a peer in the next channel receive.
    static void checkInterval(double dt) {
        bool const invalid = !(dt >= 0 && std::isfinite(dt));
        auto const result = amr::distributed::maximum(
            {double(invalid), invalid ? 0. : dt, invalid ? 0. : -dt, 0.});
        if (result[0] || result[1] != -result[2])
            throw std::invalid_argument("Invalid or inconsistent dust interval");
    }

    // The owner veto covers validation and numerical errors. Allocation
    // failures and HPX communication failures are outside this protocol.
    static void checked(auto const &work) {
        std::exception_ptr error;
        try {
            work();
        } catch (...) {
            error = std::current_exception();
        }
        if (amr::distributed::maximum({double(bool(error)), 0., 0., 0.})[0]) {
            if (error) std::rethrow_exception(error);
            throw std::runtime_error("Dust step rejected by another owner");
        }
    }

    struct Peer {
        Packet data;
        std::size_t expected = 0, cursor = 0;

        std::span<double> append(std::size_t n) {
            auto const offset = data.size();
            data.resize(offset + n);
            return std::span(data).subspan(offset, n);
        }

        std::span<double const> take(std::size_t n) {
            auto const offset = cursor;
            cursor += n;
            return std::span(data).subspan(offset, n);
        }
    };

    // Once all sends are posted, collect the expected replies and wait on
    // the send futures. A failed send can leave a peer without a packet.
    void exchange(std::vector<Peer> &peers, std::size_t tag, Traffic &traffic) const {
        namespace c = hpx::collectives;
        if (!channel_) return;
        std::vector<hpx::future<void>> sent;
        sent.reserve(sites - 1);
        for (std::size_t p = 0; p < sites; ++p) {
            auto &packet = peers[p].data;
            if (packet.empty()) continue;
            traffic.bytes += packet.size() * sizeof(double);
            ++traffic.packets;
            sent.push_back(c::set(*channel_, c::that_site_arg{p}, std::move(packet),
                c::tag_arg{tag}));
        }
        std::exception_ptr error;
        for (std::size_t p = 0; p < sites; ++p) {
            auto &peer = peers[p];
            if (!peer.expected) continue;
            try {
                peer.data = c::get<Packet>(*channel_, c::that_site_arg{p}, c::tag_arg{tag}).get();
                if (peer.data.size() != peer.expected)
                    throw std::runtime_error("Wrong dust packet length");
            } catch (...) {
                if (!error) error = std::current_exception();
            }
        }
        for (auto &f : sent) {
            try {
                f.get();
            } catch (...) {
                if (!error) error = std::current_exception();
            }
        }
        if (error) std::rethrow_exception(error);
    }
};

}    // namespace dust
