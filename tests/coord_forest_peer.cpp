#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx_init.hpp>
#include <hpx/modules/futures.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/serialization/input_archive.hpp>
#include <hpx/serialization/output_archive.hpp>

#include "coord/forest_peer.hpp"

namespace {

namespace disk = coord::forest::disk;
using namespace std::chrono_literals;

void require(bool valid) {
    if (!valid) throw std::runtime_error("Mapped peer fixture failed");
}

void wireChecks() {
    disk::Trial const trial{1, 0, 0, 1, 0, 0};
    std::array<disk::Peer, 2> source{}, destination{};
    source[1].outgoing = destination[0].incoming = {1, 2};
    auto const packet = [&](bool good) {
        disk::Outbox out(0, source, trial, disk::Operation::trace);
        out.append(1, 0, 2, [&](auto row) noexcept {
            row[0] = -0.;
            row[9] = 9.;
            return good;
        });
        disk::peer_detail::WirePacket received;
        require(std::move(out).send([&](auto site, disk::Packet &&data) {
            require(site == 1);
            std::vector<char> bytes;
            {
                hpx::serialization::output_archive archive(bytes);
                archive << disk::peer_detail::WirePacket{std::move(data)};
            }
            hpx::serialization::input_archive archive(bytes, bytes.size());
            archive >> received;
        }) == good);
        return std::move(received.packet);
    };
    auto const open = [&] { return disk::Inbox(1, destination, trial, disk::Operation::trace); };
    auto valid = open();
    valid.accept(0, packet(true));
    require(valid.finish());
    auto const row = valid.row(0, 0, 2);
    require(row.back() == 9. && std::bit_cast<disk::Word>(row.front()) ==
        std::bit_cast<disk::Word>(-0.));
    auto numerical = open();
    numerical.accept(0, packet(false));
    require(!numerical.finish());
    auto stalePacket = packet(true);
    ++stalePacket.header[3];
    auto stale = open();
    try {
        stale.accept(0, std::move(stalePacket));
        require(false);
    } catch (std::invalid_argument const &) {}
    hpx::promise<void> missing;
    auto future = missing.get_future();
    try {
        disk::peer_detail::wait(future, disk::peer_detail::Clock::now() + 5ms);
        require(false);
    } catch (disk::PeerTimeout const &) {}
    missing.set_value();
    future.get();
}

int check() {
    int result = 0;
    try {
        require(hpx::get_initial_num_localities() == 1);
        wireChecks();
        disk::PeerStream stream(0, 1, "/octoII/coord/forest/peer_fixture/", 2s);
        std::array<disk::Peer, 1> const peers{};
        for (disk::Word stage = 0; stage < 3; ++stage) {
            disk::Trial const trial{1, 0, 0, 1, stage, 0};
            for (auto op : {disk::Operation::trace, disk::Operation::flux}) {
                auto const phase = stream.exchange(peers, trial, op, 2s, [](disk::Outbox &) {});
                require(phase.accepted && !phase.traffic.sent && !phase.traffic.received &&
                    !phase.traffic.sentPayloadBytes && !phase.traffic.receivedPayloadBytes &&
                    !phase.traffic.sentEnvelopeBytes && !phase.traffic.receivedEnvelopeBytes);
            }
        }
        disk::Trial const migration{1, 0, 1, 2, 0, 1};
        require(stream.exchange(peers, migration, disk::Operation::migration, 2s,
            [](disk::Outbox &) {}).accepted);
        // A local packing failure is a protocol failure, even on an idle site.
        try {
            (void)stream.exchange(peers, migration, disk::Operation::migration, 2s,
                [](disk::Outbox &) { throw std::invalid_argument("fixture fault"); });
            require(false);
        } catch (std::invalid_argument const &) {}
        require(stream.poisoned());
        try {
            (void)stream.exchange(peers, migration, disk::Operation::migration, 2s,
                [](disk::Outbox &) {});
            require(false);
        } catch (std::logic_error const &) {}
        std::puts("H1 mapped peer wire, deadline, idle phases and protocol poison passed");
    } catch (std::exception const &err) {
        std::fprintf(stderr, "%s\n", err.what());
        result = 1;
    }
    hpx::finalize();
    return result;
}

}    // namespace

int main(int argc, char **argv) {
    return hpx::init([](hpx::program_options::variables_map &) { return check(); }, argc, argv);
}
