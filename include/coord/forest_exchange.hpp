// One ordered AMR driver per locality. The setup handshake validates the
// shared ordering once. Time steps carry only trace and common flux rows.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collective_sequence.hpp"
#include "amr_collectives.hpp"
#include "coord/forest.hpp"

namespace coord::forest {

namespace detail {

namespace dist = amr::distributed;
namespace channels = hpx::collectives;

struct Stream {
    channels::channel_communicator channel =
        channels::create_channel_communicator("/octoII/coord/forest/",
            channels::num_sites_arg{dist::sites()}, channels::this_site_arg{dist::rank()}).get();
};

}    // namespace detail

struct Traffic {
    std::size_t packets = 0, bytes = 0;    // Sent payload only, excludes setup.
};

template <int D, std::size_t Traces, std::size_t Fluxes>
class Exchange {
    static_assert(Traces > 0 && Fluxes > 0);
    static_assert(std::in_range<Index>(Traces) && std::in_range<Index>(Fluxes));
    using Tile = Mortar<D>;
    using Packet = std::vector<double>;
    using Row = std::array<double, Traces>;
    using Result = std::array<double, Fluxes>;

    struct Entry {
        Tile tile;
        Index site;
    };
    struct Peer {
        std::size_t solve = 0, supply = 0, cursor = 0;
        Packet trace, flux;
    };

    std::size_t const me_ = amr::distributed::rank();
    std::vector<Peer> peers_ = std::vector<Peer>(amr::distributed::sites());
    std::vector<Entry> solve_, supply_;
    detail::Stream *stream_ = nullptr;

    // A flat leaf index already identifies the root in this generation.
    static std::array<Index, 3> identity(Tile const &m) {
        Index code = m.ownerFace | (m.peerFace << 3) | ((m.tile + 1) << 6) | (m.rootSeam << 9);
        for (int i = 0; i < D - 1; ++i) code |= (m.orientation.axis[i] + 2) << (10 + 3 * i);
        return {m.owner, m.peer, code};
    }

    void transfer(Packet Peer::*field, std::size_t Peer::*expected,
        std::size_t width, std::size_t tag, Traffic &traffic) {
        if (!stream_) return;
        namespace c = hpx::collectives;
        std::vector<hpx::future<void>> pending;
        for (std::size_t p = 0; p < peers_.size(); ++p) {
            auto &out = peers_[p].*field;
            peers_[p].cursor = 0;
            if (out.empty()) continue;
            ++traffic.packets;
            traffic.bytes += out.size() * sizeof(double);
            pending.push_back(c::set(stream_->channel, c::that_site_arg{p},
                std::move(out), c::tag_arg{tag}));
        }
        std::exception_ptr failure;
        for (std::size_t p = 0; p < peers_.size(); ++p) {
            auto const n = peers_[p].*expected;
            if (!n) continue;
            try {
                auto &in = peers_[p].*field;
                in = c::get<Packet>(stream_->channel, c::that_site_arg{p}, c::tag_arg{tag}).get();
                if (in.size() != n * width)
                    throw std::runtime_error("Incorrect forest packet length");
            } catch (...) {
                if (!failure) failure = std::current_exception();
            }
        }
        for (auto &send : pending) {
            try {
                send.get();
            } catch (...) {
                if (!failure) failure = std::current_exception();
            }
        }
        if (failure) std::rethrow_exception(failure);
    }

public:
    // All ranks supply the same immutable layout and patch owners. Rebuild
    // after migration. Physical boundaries stay with their incident leaf.
    Exchange(Connectivity<D> const &mesh, std::span<Leaf<D> const> leaves,
        std::span<std::size_t const> owners, auto const &boundary) {
        namespace dist = amr::distributed;
        dist::Words ids(peers_.size());
        std::exception_ptr failure;
        try {
            if (owners.size() != leaves.size())
                throw std::invalid_argument("Missing forest owners");
            for (auto p : owners)
                if (p >= peers_.size() || !std::in_range<Index>(p))
                    throw std::invalid_argument("Invalid forest owner");
            plan(mesh, leaves, [&](Tile const &m) {
                auto const a = Index(owners[m.owner]), b = Index(owners[m.peer]);
                if (a == me_) {
                    solve_.push_back({m, b});
                    if (b == me_) return;
                    if (!peers_[b].solve++) ids[b] = {Index(Traces), Index(Fluxes)};
                    auto const words = identity(m);
                    ids[b].insert(ids[b].end(), words.begin(), words.end());
                } else if (b == me_) {
                    supply_.push_back({m, a});
                    ++peers_[a].supply;
                }
            }, [&](Index leaf, RootFace face) {
                if (owners[leaf] == me_) boundary(leaf, face);
            });
        } catch (...) {
            failure = std::current_exception();
        }
        if (peers_.size() > 1) {
            // Every site enters setup even when it found an invalid owner.
            // This avoids waiting on a nonexistent point-to-point peer.
            auto const incoming = dist::exchangeWords(std::move(ids));
            bool invalid = bool(failure);
            for (auto const &[tile, p] : supply_) {
                auto &cursor = peers_[p].cursor;
                if (!cursor) {
                    if (incoming[p].size() < 2 || incoming[p][0] != Traces || incoming[p][1] != Fluxes)
                        invalid = true;
                    cursor = 2;
                }
                for (auto word : identity(tile)) {
                    if (cursor >= incoming[p].size() || incoming[p][cursor] != word) invalid = true;
                    ++cursor;
                }
            }
            for (std::size_t p = 0; p < peers_.size(); ++p)
                if (peers_[p].cursor != incoming[p].size()) invalid = true;
            if (dist::maximum({double(invalid), 0., 0., 0.})[0]) {
                if (failure) std::rethrow_exception(failure);
                throw std::invalid_argument("Inconsistent forest interface plans");
            }
            stream_ = &dist::driverCollective<detail::Stream>();
        }
        if (failure) std::rethrow_exception(failure);
    }

    // Supply the peer trace in canonical node order. The owner reads its
    // own trace in solve. Both lifts consume the same unmodified flux row.
    // Callbacks write scratch and report numerical failure to their driver.
    Traffic exchange(auto const &trace, auto const &solve, auto const &lift) {
        using Input = std::span<double const, Traces>;
        using Output = std::span<double const, Fluxes>;
        static_assert(std::is_nothrow_invocable_v<decltype(trace), Tile const &, std::span<double, Traces>>);
        static_assert(std::is_nothrow_invocable_v<decltype(solve), Tile const &, Input, std::span<double, Fluxes>>);
        static_assert(std::is_nothrow_invocable_v<decltype(lift), Tile const &, int, Output>);
        Traffic traffic;
        for (auto &peer : peers_) {
            peer.cursor = 0;
            peer.trace.resize(peer.supply * Traces);
            peer.flux.clear();
        }
        for (auto const &[tile, p] : supply_) {
            auto &peer = peers_[p];
            trace(tile, std::span<double, Traces>(peer.trace.data() + peer.cursor, Traces));
            peer.cursor += Traces;
        }
        transfer(&Peer::trace, &Peer::solve, Traces, 0, traffic);
        for (auto &peer : peers_) peer.flux.resize(peer.solve * Fluxes);
        for (auto const &[tile, p] : solve_) {
            if (p == me_) {
                Row input;
                Result result;
                trace(tile, std::span<double, Traces>(input));
                solve(tile, Input(input), std::span<double, Fluxes>(result));
                lift(tile, 1, Output(result));
                lift(tile, -1, Output(result));
            } else {
                auto &peer = peers_[p];
                auto const i = peer.cursor++;
                auto result = std::span<double, Fluxes>(peer.flux.data() + i * Fluxes, Fluxes);
                solve(tile, Input(peer.trace.data() + i * Traces, Traces), result);
                lift(tile, 1, Output(result));
            }
        }
        transfer(&Peer::flux, &Peer::supply, Fluxes, 1, traffic);
        for (auto const &[tile, p] : supply_) {
            auto &peer = peers_[p];
            lift(tile, -1, Output(peer.flux.data() + peer.cursor, Fluxes));
            peer.cursor += Fluxes;
        }
        return traffic;
    }
};

}    // namespace coord::forest
