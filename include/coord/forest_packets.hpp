// Transport-independent v1 packet checks. Only validated rows reach a lift or remap.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "coord/forest_routes.hpp"

namespace coord::forest::disk {

using Word = std::uint64_t;
enum class Operation : Word { trace = 1, flux, migration };

struct Trial {
    Word run, generation, step, attempt, stage, prospective;
};

struct Packet {
    // Encode individual words, never the in-memory layout of a C++ struct.
    // Last word is a numerical rejection (zero or one), not a protocol error.
    std::array<Word, 13> header{};
    std::vector<double> values;
};

namespace detail {

    inline std::size_t values(std::size_t n, Operation op) {
        static_assert(sizeof(double) == 8);
        std::size_t const width = op == Operation::migration ? 15 : 5;
        if (n > std::numeric_limits<std::size_t>::max() / sizeof(double) / width)
            throw std::overflow_error("Disk payload size overflow");
        return n * width;
    }

    inline auto header(Trial t, Operation op, Index src, Index dst, Extent size, bool rejected) {
        if (src == dst || !size.records || size.records > size.nodes ||
            (op == Operation::migration && size.records != size.nodes))
            throw std::invalid_argument("Invalid disk batch");
        if (op == Operation::migration) {
            if (t.generation == std::numeric_limits<Word>::max() ||
                t.prospective != t.generation + 1)
                throw std::invalid_argument("Invalid migration generation");
        } else if ((op != Operation::trace && op != Operation::flux) ||
            t.prospective != t.generation || t.stage >= 3) {
            throw std::invalid_argument("Invalid disk stage");
        }
        return std::array<Word, 13>{t.run, t.generation, t.step, t.attempt, t.stage,
            t.prospective, Word(op), src, dst, size.records, size.nodes,
            values(size.nodes, op) * sizeof(double), Word(rejected)};
    }

    inline Extent batch(Peer const &peer, Operation op, bool send) {
        return send != (op == Operation::flux) ? peer.outgoing : peer.incoming;
    }

}    // namespace detail

// Allocate exactly one row stream per active destination. Only the plan
// chooses positions. An incomplete pack is never eligible for posting.
class Outbox {
    struct Writer {
        Packet packet;
        Extent written;
    };
    std::vector<Writer> writers_;
    Operation op_;
    bool rejected_ = false;

public:
    Outbox(Index me, std::span<Peer const> peers, Trial t, Operation op)
      : writers_(peers.size()), op_(op) {
        for (Index p = 0; p < peers.size(); ++p) {
            auto const size = detail::batch(peers[p], op, true);
            if (!size.records) continue;
            auto &packet = writers_[p].packet;
            packet.header = detail::header(t, op, me, p, size, false);
            packet.values.resize(detail::values(size.nodes, op));
        }
    }

    void append(Index p, std::size_t offset, std::size_t nodes, auto const &fill) {
        auto &writer = writers_.at(p);
        auto &data = writer.packet.values;
        if (offset != writer.written.nodes || offset > writer.packet.header[10] ||
            nodes > writer.packet.header[10] - offset)
            throw std::invalid_argument("Misordered or invalid disk row");
        writer.written.append(nodes);
        auto row = std::span<double>(data).subspan(detail::values(offset, op_),
            detail::values(nodes, op_));
        static_assert(noexcept(fill(row)));
        if (!rejected_ && !fill(row)) rejected_ = true;
    }

    // Always finish the agreed traffic on numerical rejection. A driver
    // vote also covers ranks with no destinations and failures on local tiles.
    bool send(auto const &post) && {
        for (auto const &w : writers_) {
            if (w.written.records != w.packet.header[9] || w.written.nodes != w.packet.header[10])
                throw std::invalid_argument("Missing disk row");
        }
        for (Index p = 0; p < writers_.size(); ++p) {
            auto &packet = writers_[p].packet;
            if (packet.values.empty()) continue;
            packet.header.back() = Word(rejected_);
            post(p, std::move(packet));
        }
        return !rejected_;
    }
};

// One inbox per operation and attempt. A transport adapter supplies the
// actual sender and closes the phase after drainage or a bounded failure.
// A failed inbox cannot be reopened, even with a corrected packet.
class Inbox {
    enum class State { collecting, ready, failed };
    State state_ = State::collecting;
    Index me_;
    std::span<Peer const> peers_;
    Trial trial_;
    Operation op_;
    std::vector<std::vector<double>> received_;
    bool rejected_ = false;

    [[noreturn]] void fail() {
        state_ = State::failed;
        throw std::invalid_argument("Invalid or incomplete disk packet stream");
    }

public:
    Inbox(Index me, std::span<Peer const> peers, Trial t, Operation op)
      : me_(me), peers_(peers), trial_(t), op_(op), received_(peers.size()) {}

    void accept(Index sender, Packet &&packet) {
        if (state_ != State::collecting || sender >= peers_.size() || sender == me_ ||
            !received_[sender].empty()) fail();
        auto const size = detail::batch(peers_[sender], op_, false);
        bool const rejected = packet.header.back() != 0;
        if (!size.records || packet.values.size() != detail::values(size.nodes, op_) ||
            packet.header != detail::header(trial_, op_, sender, me_, size, rejected)) fail();
        received_[sender] = std::move(packet.values);
        rejected_ |= rejected;
    }

    bool finish() {
        if (state_ != State::collecting) fail();
        for (Index p = 0; p < peers_.size(); ++p)
            if (detail::batch(peers_[p], op_, false).records && received_[p].empty()) fail();
        state_ = rejected_ ? State::failed : State::ready;
        return !rejected_;
    }

    std::span<double const> row(Index p, std::size_t offset, std::size_t nodes) const {
        if (state_ != State::ready) throw std::logic_error("Disk phase not accepted");
        auto const &data = received_.at(p);
        auto const start = detail::values(offset, op_), n = detail::values(nodes, op_);
        if (!n || start > data.size() || n > data.size() - start)
            throw std::out_of_range("Invalid disk receive span");
        return std::span<double const>(data).subspan(start, n);
    }
};

}    // namespace coord::forest::disk
