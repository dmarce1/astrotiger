// In-process transport fixture. No HPX launch or solver evolution.
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "coord/forest_packets.hpp"

namespace {

namespace forest = coord::forest;
namespace disk = forest::disk;
using forest::Index;
using disk::Operation;
using disk::Packet;
using disk::Trial;

constexpr Trial stage{31, 7, 15, 24, 2, 7};
constexpr Trial change{31, 7, 15, 24, 2, 8};

void check(bool ok) {
    if (!ok) throw std::runtime_error("Forest packet fixture mismatch");
}

void reject(auto const &work) {
    try {
        work();
    } catch (std::logic_error const &) {
        return;
    } catch (std::overflow_error const &) {
        return;
    }
    throw std::runtime_error("Invalid forest packet accepted");
}

struct Disk {
    forest::Connectivity<2> mesh = forest::coreWedges<2>();
    std::vector<coord::Root<2>> roots;
    std::vector<forest::Leaf<2>> leaves;
    std::array<std::size_t, 8> owners;

    Disk(std::array<int, 5> levels, std::array<std::size_t, 8> placement)
      : leaves(forest::uniform<2>(levels)), owners(placement) {
        for (Index i = 0; i < 5; ++i) roots.push_back(coord::Root<2>::disk(i, .5, 2.));
    }

    disk::Layout layout() const { return {mesh, roots, leaves, owners, 2}; }
};

Disk original() {
    return {{0, 0, 0, 1, 0}, {0, 1, 1, 1, 1, 1, 1, 1}};
}

Disk adapted() {
    return {{0, 1, 0, 0, 0}, {1, 1, 0, 1, 0, 1, 0, 1}};
}

void canonical(disk::FacePlan const &core) {
    constexpr int peer[]{2, 1, 7, 5, 3};
    constexpr int face[]{0, 1, 2, 3, 3};
    constexpr int tile[]{-1, -1, -1, 0, 1};
    constexpr int sign[]{-1, 1, 1, -1, -1};
    constexpr std::size_t offset[]{0, 24, 48, 72, 87, 102};
    check(core.incident.size() == 5 && core.exterior.empty());
    check(core.peers[1 - core.me].incoming == disk::Extent{5, 102});
    for (Index k = 0; k < 5; ++k) {
        auto const &r = core.incident[k];
        auto const &m = r.tile;
        check(r.role == disk::Role::solve && r.site == 1 - core.me);
        check(m.owner == 0 && r.ownerSlot == 0 && m.peer == Index(peer[k]));
        check(r.peerSlot == m.peer - 1 && m.ownerFace == face[k] && m.peerFace == 0);
        check(m.rootSeam && m.tile == tile[k] && m.orientation.axis[0] == sign[k]);
        check(r.offset == offset[k] && r.q == offset[k + 1] - offset[k]);
    }
}

// Encode the peer, node and field independently of packet positions.
double trace(disk::Face const &r, std::size_t value) {
    return 1000. * r.tile.peer + 10. * (value / 5) + value % 5;
}

void exchange(Disk const &data, bool reversed, bool idle, bool mixed = false) {
    auto const layout = data.layout();
    std::array<disk::FacePlan, 2> plans{disk::FacePlan(layout, 0), disk::FacePlan(layout, 1)};
    disk::match(plans[0], plans[1]);
    if (idle) check(plans[1].incident.empty() && plans[1].exterior.empty());
    else if (!mixed) canonical(plans[reversed]);
    std::array<std::size_t, 2> expected{};
    if (mixed) {
        // Site 0 solves one wedge tile. Site 1 solves the core/+Y tile,
        // two internal radial faces and two more cross-wedge tiles.
        expected = {24, 24 + 2 * 15 + 2 * 24};
    } else if (!idle) {
        expected[reversed] = 102;
    }

    for (auto const &p : plans) {
        auto const &peer = p.peers[1 - p.me];
        check(peer.incoming.nodes == expected[p.me] && peer.outgoing.nodes == expected[1 - p.me]);
    }
    std::size_t bytes = 0, packets = 0, solves = 0;
    auto const deliver = [&](auto &out, auto &in, Index sender) {
        check(std::move(out).send([&](Index destination, Packet &&packet) {
            ++packets;
            bytes += packet.values.size() * sizeof(double);
            check(sender != destination && (mixed || packet.values.size() == 510));
            in[destination].accept(sender, std::move(packet));
        }));
    };
    auto const inboxes = [&](Operation operation) {
        return std::array{disk::Inbox(0, plans[0].peers, stage, operation),
            disk::Inbox(1, plans[1].peers, stage, operation)};
    };
    auto traces = inboxes(Operation::trace);
    auto fluxes = inboxes(Operation::flux);
    for (auto const &p : plans) {
        disk::Outbox out(p.me, p.peers, stage, Operation::trace);
        for (auto const &r : p.incident) {
            if (r.role != disk::Role::supply) continue;
            out.append(r.site, r.offset, r.q, [&](auto row) noexcept {
                for (std::size_t k = 0; k < row.size(); ++k) row[k] = trace(r, k);
                return true;
            });
        }
        deliver(out, traces, p.me);
    }
    for (auto &in : traces) check(in.finish());
    for (auto const &p : plans) {
        disk::Outbox out(p.me, p.peers, stage, Operation::flux);
        for (auto const &r : p.incident) {
            if (r.role != disk::Role::solve) continue;
            auto const row = traces[p.me].row(r.site, r.offset, r.q);
            check(row.size() == 5u * r.q);
            for (std::size_t k = 0; k < row.size(); ++k) check(row[k] == trace(r, k));
            solves += r.q;
            out.append(r.site, r.offset, r.q, [&](auto result) noexcept {
                for (std::size_t k = 0; k < row.size(); ++k) result[k] = 2. * row[k];
                return true;
            });
        }
        deliver(out, fluxes, p.me);
    }
    for (auto &in : fluxes) check(in.finish());
    // Serial order is the oracle. A peer lift must stay in its original
    // position even when the rest of this site's tiles are both local.
    std::array<std::size_t, 2> cursor{}, exterior{};
    forest::plan(data.mesh, data.leaves, [&](forest::Mortar<2> const &m) {
        for (auto const &p : plans) {
            if (data.owners[m.owner] != p.me && data.owners[m.peer] != p.me) continue;
            auto const &r = p.incident.at(cursor[p.me]++);
            check(r.tile.owner == m.owner && r.tile.peer == m.peer &&
                r.tile.ownerFace == m.ownerFace && r.tile.tile == m.tile);
            if (r.role == disk::Role::local) continue;
            auto const &in = r.role == disk::Role::supply ? fluxes[p.me] : traces[p.me];
            auto const row = in.row(r.site, r.offset, r.q);
            int const exchangeSign = r.role == disk::Role::supply ? -1 : 1;
            check((exchangeSign == 1) == (data.owners[m.owner] == p.me));
            for (std::size_t k = 0; k < row.size(); ++k) {
                double const f = exchangeSign > 0 ? 2. * row[k] : row[k];
                check(-exchangeSign * f == (p.me == data.owners[m.owner] ? -2. : 2.) * trace(r, k));
            }
        }
    }, [&](Index i, forest::RootFace f) {
        auto const site = data.owners[i];
        auto const &b = plans[site].exterior.at(exterior[site]++);
        check(b.leaf == i && b.face == f && b.slot == layout.slots[i]);
    });
    for (auto const &p : plans)
        check(cursor[p.me] == p.incident.size() && exterior[p.me] == p.exterior.size());
    check(solves == expected[0] + expected[1] && bytes == 80 * solves &&
        packets == (idle ? 0u : mixed ? 4u : 2u));
}

double coefficient(disk::Move const &m, std::size_t k) {
    if (k == 0) return -0.;
    return 10000. * m.family.i + 100. * m.member + k;
}

void migrate(Disk const &from, Disk const &to, bool reverse) {
    auto const a = from.layout(), b = to.layout();
    auto const plans = std::array{disk::Migration(a, b, 0), disk::Migration(a, b, 1)};
    disk::match(plans[0], plans[1]);
    auto const &moves = plans[0].moves;
    check(moves.size() == 7 && moves[0].family == disk::Family{0, 1, 0, 1});
    for (Index k = 0; k < moves.size(); ++k) {
        auto const &m = moves[k];
        auto const &f = m.family;
        check(m.source == Index((k != 0) != reverse) && m.destination == 1 - m.source);
        check(m.offset == (k ? k - 1 : 0));
        if (k == 1 || k == 2) {
            check(m.member == 2 * k - 1);
            check(f == (reverse ? disk::Family{1, 4, 1, 1} : disk::Family{1, 1, 1, 4}));
        } else if (k >= 3) {
            check(m.member == k - 3);
            check(f == (reverse ? disk::Family{6, 1, 3, 4} : disk::Family{3, 4, 6, 1}));
        }
        check(m.sourceSlot == a.slots[f.i + (f.take == 1 ? 0 : m.member)]);
        check(m.destinationSlot == b.slots[f.j + (f.put == 1 ? 0 : m.member)]);
    }
    for (Index src = 0; src < 2; ++src) {
        Index const dst = 1 - src;
        disk::Outbox out(src, plans[src].peers, change, Operation::migration);
        disk::Inbox in(dst, plans[dst].peers, change, Operation::migration);
        for (auto const &m : plans[src].moves) {
            if (m.source != src) continue;
            out.append(dst, m.offset, 1, [&](auto row) noexcept {
                for (std::size_t k = 0; k < row.size(); ++k) row[k] = coefficient(m, k);
                return true;
            });
        }
        check(std::move(out).send([&](Index site, Packet &&packet) {
            check(site == dst && packet.values.size() * 8 == (src == reverse ? 120u : 720u));
            in.accept(src, std::move(packet));
        }));
        check(in.finish());
        for (auto const &m : plans[dst].moves) {
            if (m.destination != dst) continue;
            auto const row = in.row(src, m.offset, 1);
            check(row.size() == 15);
            for (std::size_t k = 0; k < row.size(); ++k)
                check(std::bit_cast<disk::Word>(row[k]) ==
                    std::bit_cast<disk::Word>(coefficient(m, k)));
        }
    }
}

void invalidPlans() {
    auto const data = original();
    auto const layout = data.layout();
    disk::FacePlan const a(layout, 0), b(layout, 1);
    auto bad = a;
    std::swap(bad.incident[0], bad.incident[1]);    // Equal widths, wrong order.
    reject([&] { disk::match(bad, b); });
    bad = a;
    bad.incident[1] = bad.incident[0];
    reject([&] { disk::match(bad, b); });
    bad = a;
    std::swap(bad.incident.front().q, bad.incident.back().q);    // Same total.
    reject([&] { disk::match(bad, b); });
    bad = a;
    bad.incident.back().tile.orientation.axis[0] = 1;
    reject([&] { disk::match(bad, b); });
    bad = a;
    bad.incident.pop_back();
    reject([&] { disk::match(bad, b); });
    auto other = original();
    other.owners[2] = 2;
    reject([&] { other.layout(); });
    other.owners.fill(0);
    auto local = other;
    local.roots[4] = coord::Root<2>::disk(4, .5, 2.5);
    reject([&] { other.layout().match(local.layout()); });
    local = other;
    local.mesh = forest::Connectivity<2>(5);
    reject([&] { other.layout().match(local.layout()); });
    local = other;
    local.leaves[3] = local.leaves[4];
    reject([&] { other.layout().match(local.layout()); });
    auto next = adapted();
    disk::Migration const source(layout, next.layout(), 1);
    disk::Migration target(layout, next.layout(), 0);
    target.moves.pop_back();
    reject([&] { disk::match(source, target); });
    next.leaves.erase(next.leaves.begin() + 2);
    reject([&] {
        auto const truncated = disk::Layout(next.mesh, next.roots, next.leaves,
            std::span(next.owners).first(7), 2);
        disk::Migration incomplete(layout, truncated, 0);
    });
}

void invalidPackets() {
    auto const data = original();
    auto const layout = data.layout();
    disk::FacePlan const a(layout, 0), b(layout, 1);
    auto const make = [&](bool good) {
        Packet packet;
        disk::Outbox out(1, b.peers, stage, Operation::trace);
        for (auto const &r : b.incident)
            if (r.role == disk::Role::supply)
                out.append(0, r.offset, r.q, [&](auto) noexcept { return good; });
        check(std::move(out).send([&](Index, Packet &&p) { packet = std::move(p); }) == good);
        return packet;
    };
    auto const receive = [&] { return disk::Inbox(0, a.peers, stage, Operation::trace); };
    auto const valid = make(true);
    for (std::size_t field = 0; field < valid.header.size(); ++field) {
        auto bad = valid;
        bad.header[field] += 2;    // Includes wrong run, generation, attempt, op and size.
        auto in = receive();
        reject([&] { in.accept(1, std::move(bad)); });
        reject([&] { in.accept(1, Packet(valid)); });
    }
    auto truncated = valid;
    truncated.values.pop_back();
    reject([&] { receive().accept(1, std::move(truncated)); });
    reject([&] { receive().accept(0, Packet(valid)); });
    auto duplicate = receive();
    duplicate.accept(1, Packet(valid));
    reject([&] { duplicate.accept(1, Packet(valid)); });
    reject([&] { duplicate.finish(); });
    auto missing = receive();
    reject([&] { missing.finish(); });
    reject([&] { missing.accept(1, Packet(valid)); });
    auto numerical = receive();
    numerical.accept(1, make(false));
    check(!numerical.finish());
    reject([&] { numerical.row(1, 0, 24); });
    auto const fill = [](auto) noexcept { return true; };
    disk::Outbox partial(1, b.peers, stage, Operation::trace);
    partial.append(0, 0, 24, fill);
    reject([&] { partial.append(0, 0, 24, fill); });
    reject([&] { std::move(partial).send([](Index, Packet &&) { check(false); }); });
    auto const next = adapted();
    disk::Migration const moves(layout, next.layout(), 1);
    disk::Outbox last(1, moves.peers, change, Operation::migration);
    disk::Migration const target(layout, next.layout(), 0);
    disk::Inbox candidate(0, target.peers, change, Operation::migration);
    for (auto const &m : moves.moves) {
        if (m.source != 1) continue;
        last.append(0, m.offset, 1, [&](auto) noexcept { return m.offset != 5; });
    }
    check(!std::move(last).send([&](Index, Packet &&packet) {
        check(packet.values.size() == 90);
        candidate.accept(1, std::move(packet));
    }));
    check(!candidate.finish());
    reject([&] { candidate.row(1, 0, 1); });    // No earlier row can escape rejection.
    auto overflow = change;
    overflow.generation = std::numeric_limits<disk::Word>::max();
    overflow.prospective = 0;
    reject([&] { disk::Outbox invalid(1, moves.peers, overflow, Operation::migration); });
    disk::Extent extent{1, std::numeric_limits<std::size_t>::max()};
    reject([&] { extent.append(1); });
    reject([&] { disk::detail::values(extent.nodes, Operation::trace); });
}

}    // namespace

int main() {
    auto data = original();
    exchange(data, false, false);
    for (auto &owner : data.owners) owner = 1 - owner;
    exchange(data, true, false);
    data.owners.fill(0);
    exchange(data, false, true);
    exchange(adapted(), false, false, true);
    migrate(original(), adapted(), false);
    migrate(adapted(), original(), true);
    invalidPlans();
    invalidPackets();
}
