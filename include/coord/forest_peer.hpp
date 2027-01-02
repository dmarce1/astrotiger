// Private mapped v1 transport. Setup agreement and global votes belong to the driver.
#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <exception>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/future.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "coord/forest_packets.hpp"

namespace coord::forest::disk {

struct PhaseTraffic {
    std::size_t sent = 0, received = 0;
    std::size_t sentPayloadBytes = 0, receivedPayloadBytes = 0;
    std::size_t sentEnvelopeBytes = 0, receivedEnvelopeBytes = 0;
};

struct PeerTimeout : std::runtime_error {
    using std::runtime_error::runtime_error;
};

namespace peer_detail {

namespace channels = hpx::collectives;
using Clock = std::chrono::steady_clock;

// One unanimous vote follows each drained phase. Extrema detect disagreement
// even if every rank is idle and there is no packet envelope to check.
using Ballot = std::array<Word, 15>;

struct MergeBallots {
    Ballot operator()(Ballot a, Ballot const &b) const noexcept {
        for (std::size_t i = 0; i < 14; i += 2) {
            a[i] = std::min(a[i], b[i]);
            a[i + 1] = std::max(a[i + 1], b[i + 1]);
        }
        a.back() = std::max(a.back(), b.back());
        return a;
    }
};

inline Ballot ballot(Trial t, Operation op, Word status) {
    Ballot vote{};
    std::array const ids{t.run, t.generation, t.step, t.attempt, t.stage,
        t.prospective, Word(op)};
    for (std::size_t i = 0; i < ids.size(); ++i)
        vote[2 * i] = vote[2 * i + 1] = ids[i];
    vote.back() = status;
    return vote;
}

struct WirePacket {
    Packet packet;

    template <class Archive>
    void serialize(Archive &archive, unsigned) {
        archive & packet.header & packet.values;
    }
};

inline void wait(auto &future, Clock::time_point deadline) {
    if (future.wait_until(deadline) != hpx::future_status::ready)
        throw PeerTimeout("Mapped peer phase deadline expired");
}

}    // namespace peer_detail

// One per agreed run on each locality. The caller supplies a common, fresh HPX
// basename for every run and a common sequence of phase calls, including idle
// ranks. Peers can change between calls after setup reaches agreement.
class PeerStream {
    using Clock = peer_detail::Clock;
    using Channel = peer_detail::channels::channel_communicator;

    Index me_, sites_;
    std::optional<Channel> channel_;
    std::optional<peer_detail::channels::communicator> admission_;
    std::size_t nextTag_ = 0, voteGeneration_ = 0;
    bool poisoned_ = false;

public:
    using Duration = Clock::duration;

    struct Result {
        Inbox inbox;
        PhaseTraffic traffic;
        bool accepted;
    };

    PeerStream(Index me, Index sites, std::string const &basename, Duration timeout)
      : me_(me), sites_(sites) {
        if (!sites || me >= sites || basename.empty() || timeout <= Duration::zero())
            throw std::invalid_argument("Invalid mapped peer stream");
        if (sites == 1) return;
        namespace c = peer_detail::channels;
        auto const deadline = Clock::now() + timeout;
        auto pending = c::create_channel_communicator(basename.c_str(),
            c::num_sites_arg{sites}, c::this_site_arg{me});
        peer_detail::wait(pending, deadline);
        channel_.emplace(pending.get());
        auto const voteName = basename + "/admission/";
        admission_.emplace(c::create_communicator(voteName.c_str(),
            c::num_sites_arg{sites}, c::this_site_arg{me}));
    }

    PeerStream(PeerStream const &) = delete;
    PeerStream &operator=(PeerStream const &) = delete;

    bool poisoned() const noexcept { return poisoned_; }

    struct Admitted {
        std::optional<Inbox> inbox;    // Populated only after unanimous admission.
        PhaseTraffic traffic;
    };

    // The phase deadline covers the transport and decision together. A local
    // numerical veto still packs/drains its prescribed messages. Keep outgoing
    // weighted rows in caller-owned scratch until ordered lifting is complete.
    Admitted exchangeAdmitted(std::span<Peer const> peers, Trial trial, Operation operation,
        Duration timeout, bool localVeto, auto const &pack) {
        if (poisoned_) throw std::logic_error("Mapped peer stream is poisoned");
        if (timeout <= Duration::zero()) throw std::invalid_argument("Invalid phase timeout");
        if (voteGeneration_ >= std::numeric_limits<std::size_t>::max() - 1) {
            poisoned_ = true;
            throw std::overflow_error("Mapped peer admission generations exhausted");
        }
        auto const deadline = Clock::now() + timeout;
        std::optional<Result> received;
        std::exception_ptr localError;
        try {
            received.emplace(exchange(peers, trial, operation, timeout, pack));
        } catch (...) {
            localError = std::current_exception();
        }
        Word const status = localError ? 2 : (localVeto || !received->accepted ? 1 : 0);
        auto decision = peer_detail::ballot(trial, operation, status);
        try {
            if (admission_) {
                namespace c = peer_detail::channels;
                auto pending = c::all_reduce(*admission_, std::move(decision),
                    peer_detail::MergeBallots{}, c::this_site_arg{me_},
                    c::generation_arg{++voteGeneration_});
                peer_detail::wait(pending, deadline);
                decision = pending.get();
            }
            for (std::size_t i = 0; i < 14; i += 2)
                if (decision[i] != decision[i + 1])
                    throw std::invalid_argument("Mapped peers disagree on phase identity");
            if (decision.back() == 2) {
                if (localError) std::rethrow_exception(localError);
                throw std::invalid_argument("Mapped peer rejected protocol");
            }
            if (decision.back() == 1) return {std::nullopt, received->traffic};
            return {std::move(received->inbox), received->traffic};
        } catch (...) {
            poisoned_ = true;
            throw;
        }
    }

    // Peers must outlive the result's Inbox. Pack writes only into Outbox
    // according to the agreed offsets. The return value is this locality's
    // contribution to the driver's numerical vote.
    Result exchange(std::span<Peer const> peers, Trial trial, Operation operation,
        Duration timeout, auto const &pack) {
        if (poisoned_) throw std::logic_error("Mapped peer stream is poisoned");
        if (peers.size() != sites_ || timeout <= Duration::zero() ||
            peers[me_].incoming.records || peers[me_].outgoing.records)
            throw std::invalid_argument("Invalid mapped peer phase");
        if (nextTag_ == std::numeric_limits<std::size_t>::max()) {
            poisoned_ = true;
            throw std::overflow_error("Mapped peer tags exhausted");
        }
        namespace c = peer_detail::channels;
        auto const deadline = Clock::now() + timeout;
        auto const tag = c::tag_arg{nextTag_++};
        Inbox inbox(me_, peers, trial, operation);
        Outbox outbox(me_, peers, trial, operation);
        PhaseTraffic traffic;
        std::vector<hpx::future<void>> sends;
        struct Receive {
            Index source;
            hpx::future<peer_detail::WirePacket> future;
        };
        std::vector<Receive> receives;
        std::exception_ptr failure;
        bool good = false;
        auto const attempt = [&](auto const &work) {
            try {
                work();
            } catch (...) {
                if (!failure) failure = std::current_exception();
            }
        };
        attempt([&] {
            pack(outbox);
            good = std::move(outbox).send([&](Index peer, Packet &&packet) {
                sends.push_back(c::set(*channel_, c::that_site_arg{peer},
                    peer_detail::WirePacket{std::move(packet)}, tag));
                auto const extent = detail::batch(peers[peer], operation, true);
                ++traffic.sent;
                traffic.sentPayloadBytes += detail::values(extent.nodes, operation) * sizeof(double);
                traffic.sentEnvelopeBytes += sizeof(packet.header);
            });
        });
        // Still post matching receives on a local packing failure. Complete
        // all available work under one deadline, independent of peer count.
        for (Index peer = 0; peer < sites_; ++peer) {
            if (!detail::batch(peers[peer], operation, false).records) continue;
            attempt([&] {
                // HPX indexes a local receive by the sending communicator site.
                // Inbox also compares the sender in the packet against that site.
                receives.push_back({peer, c::get<peer_detail::WirePacket>(
                    *channel_, c::that_site_arg{peer}, tag)});
            });
        }
        for (auto &incoming : receives) {
            attempt([&] {
                peer_detail::wait(incoming.future, deadline);
                auto wire = incoming.future.get();
                auto const bytes = wire.packet.values.size() * sizeof(double);
                inbox.accept(incoming.source, std::move(wire.packet));
                ++traffic.received;
                traffic.receivedPayloadBytes += bytes;
                traffic.receivedEnvelopeBytes += sizeof(wire.packet.header);
            });
        }
        for (auto &sent : sends) {
            attempt([&] {
                peer_detail::wait(sent, deadline);
                sent.get();
            });
        }
        if (failure) {
            poisoned_ = true;
            std::rethrow_exception(failure);
        }
        try {
            bool const accepted = inbox.finish();
            return {std::move(inbox), traffic, accepted && good};
        } catch (...) {
            poisoned_ = true;
            throw;
        }
    }
};

}    // namespace coord::forest::disk
