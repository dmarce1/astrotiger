// Private MCFLD owner proof. Each locality generates its own small serial
// reference. Only counts and energy totals return to the console.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_collectives.hpp"
#include "packet_owners.hpp"

namespace {

using namespace mcfld;
namespace d = amr::distributed;
using Rays = std::vector<flight::Ray>;
using Medium = PacketPatch::Medium;

struct Checks {
    int errors = 0;

    void require(bool good, char const *message) {
        if (!good && ++errors <= 8)
            std::fprintf(stderr, "MCFLD site %zu failed %s\n", d::rank(), message);
    }

    void rejects(auto const &work, char const *message) {
        try {
            work();
            require(false, message);
        } catch (std::exception const &) {}
    }
};

bool same(flight::Ray const &a, flight::Ray const &b) {
    return a.index == b.index && a.cell == b.cell && a.events == b.events &&
        a.energy == b.energy && a.remaining == b.remaining && a.position == b.position &&
        a.direction == b.direction && a.random == b.random;
}

// Continue a migrated end-of-step packet in a separate uniform CPU cell
// covering the destination. MCFLD does not support cuts on adaptive grids.
void planar(Checks &checks, flight::Ray const &ray) {
    Config c;
    c.nx = c.ny = c.nz = 1;
    c.length = make<Length>(.5);
    c.lightSpeed = make<Velocity>(1.);
    c.subcellInterface = true;
    c.materialOpacity.model = OpacityModel::kramers;
    Grid grid(c);
    grid.lower[0] = make<Length>(2.);
    grid.absorptionExtinction.resize(1);
    grid.scatteringExtinction.resize(1);
    auto &opacity = grid.absorptionExtinction[0];
    opacity.mean = make<Extinction>(6.);
    opacity.slope[0] = make<Extinction>(2.);
    grid.diffusionRegion[0] = reconstructDiffusionRegion(grid, c, 0);
    auto const faces = buildDiffusionFaces(grid, c);
    checks.require(grid.diffusionRegion[0].cut &&
        std::abs(diffusionFraction(grid, 0) - .5) < 1.e-14, "half-cell plane");
    auto run = [&]() {
        auto packet = flight::unpack(ray, 0);
        auto const dt = packet.remaining = make<Time>(.25);
        std::vector<Packet> packets{packet};
        std::vector<Ticket> tickets{{ray.index, 0}};
        auto const tally = tracePackets(grid, c, faces, packets, dt, {1.},
            {VelocityVector{}}, 1, &tickets);
        // For sigma(x) = 6 + 4 (x - 2.25), the optical depth to the
        // plane is 1.375. Between x = 2.25 and the diffusion centroid
        // x = 2.375, the exact mean is sigma(2.3125) = 6.25.
        double const k = 2. / (3 * 2 * .125 * 6.25);
        double const absorbed = ray.energy * (1 - std::exp(-1.375));
        double const converted = (ray.energy - absorbed) * 2 * k / (k + .5);
        auto const &p = packets.at(0);
        checks.require(packets.size() == 1 && tickets.at(0).index == ray.index &&
            p.direction[0] < 0 && !containsDiffusion(grid, 0, p.position), "reflected cut ID");
        checks.require(std::abs(tally.converted.value() - converted) < 2.e-14 &&
            tally.converted == tally.incoming[0] &&
            std::abs((p.energy + tally.materialEnergy[0] + tally.converted).value() -
                ray.energy) < 2.e-14, "planar conversion and energy");
        return flight::pack(p, tickets.at(0), ray.cell);
    };
    auto const first = run();
    checks.require(same(first, run()), "planar replay");
    std::printf("MCFLD planar site=%zu id=%u reflected=%.17g\n", d::rank(), ray.index, first.energy);
}

struct Totals {
    std::uint64_t start = 0, end = 0, sent = 0, received = 0, terminal = 0, resumed = 0, batches = 0;
    double initial = 0, final = 0;

    void serialize(auto &ar, unsigned) {
        ar & start & end & sent & received & terminal & resumed & batches & initial & final;
    }

    void add(Totals const &other) {
        start += other.start;
        end += other.end;
        sent += other.sent;
        received += other.received;
        terminal += other.terminal;
        resumed += other.resumed;
        batches += other.batches;
        initial += other.initial;
        final += other.final;
    }
};

struct Report {
    int errors = 0;
    std::array<Totals, 3> cases;

    void serialize(auto &ar, unsigned) { ar & errors & cases; }
};

Totals exercise(Checks &checks, bool collisions, bool emptyPeer) {
    Config c;
    c.nx = c.ny = c.nz = 4;
    c.length = make<Length>(4.);
    c.lightSpeed = make<Velocity>(1.);
    c.boundary = Boundary::periodic;
    c.amrLevels = 1;
    c.mode = RadiationMode::imc;
    auto cells = uniformlyRooted(c.nx);
    cells.erase(cells.begin() + 2);
    for (int i = 0; i < 8; ++i)
        cells.push_back({{4 + (i & 1), (i >> 1) & 1, i >> 2}, 1});
    auto const mesh = LeafMesh::build(4, true, std::move(cells), c.maxCells);
    std::vector<unsigned> owners;
    bool const split = !emptyPeer && d::sites() > 1;
    for (auto const &leaf : mesh->leaves)
        owners.push_back(split && (leaf.index[0] >> leaf.level) >= 2);
    PacketPatch patch(c, *mesh, owners);
    auto const owned = patch.leaves();
    if (split)
        checks.require(owned.size() < owners.size() && (owned.empty() || patch.ghosts() > 0),
            "compact owned patch");
    if (emptyPeer && d::rank()) checks.require(owned.empty(), "idle owner");

    auto medium = [=](std::size_t i) {
        Medium m;
        if (collisions) {
            m.absorption = make<Extinction>(.06 + .01 * (i % 5));
            m.scattering = make<Extinction>(.7 + .1 * (i % 3));
            m.fleck = .8;
            m.frame[1] = make<Velocity>(.02);
        }
        return m;
    };
    std::vector<Medium> local;
    for (auto cell : owned) local.push_back(medium(cell));

    Rays input, full;
    auto add = [&](double x, double y, double z, double dx, double time) {
        auto const cell = std::uint32_t(mesh->locate({int(2*x), int(2*y), int(2*z)}, 1));
        std::uint32_t const id = 4000000000u + 17 * full.size();
        full.push_back({{x, y, z}, {dx, 0., 0.}, 1. + .125 * full.size(), time,
            0xade0789e83a12b7dULL + id, cell, id, 0});
        if (owners[cell] == d::rank()) input.push_back(full.back());
    };
    add(1.75, .25, .25, 1., .25);   // Exactly at census on a split face.
    for (double y : {.25, .75})
        for (double z : {.25, .75})
            add(1.5, y, z, 1., 5.);
    add(2.25, .75, .75, -1., 3.);
    add(3.875, 2.25, .25, 1., .125); // Exact periodic end crossing.
    add(.125, .25, .25, -1., 7.);
    add(3.25, 1.5, 1.5, 1., 0.);
    auto const dt = make<Time>(7.);
    auto const first = patch.stream(local, input, dt);
    std::reverse(input.begin(), input.end());
    if (!collisions && !emptyPeer) {
        auto bad = input;
        if (!d::rank()) bad.front().energy = -1.;
        checks.rejects([&] { patch.stream(local, bad, dt); }, "peer rejection");
        bad = input;
        if (!d::rank()) bad.push_back(bad.front());
        checks.rejects([&] { patch.stream(local, bad, dt); }, "duplicate ID");
        if (split) {
            checks.rejects([&] {
                patch.stream(local, input, d::rank() ? dt : .5 * dt);
            }, "disagreeing interval");
        }
        auto badOpacity = local;
        if (!d::rank()) badOpacity[0].fleck = -1.;
        checks.rejects([&] { patch.stream(badOpacity, input, dt); }, "peer opacity rejection");
        auto wrong = c;
        wrong.subcellInterface = true;
        checks.rejects([&] { PacketPatch rejected(wrong, *mesh, owners); }, "adaptive cut gate");
    }
    auto const replay = patch.stream(local, input, dt);
    checks.require(std::ranges::equal(first.census, replay.census, same) &&
        first.tally.materialEnergy == replay.tally.materialEnergy &&
        first.tally.materialMomentum == replay.tally.materialMomentum &&
        first.tally.crossings == replay.tally.crossings &&
        first.sent == replay.sent && first.received == replay.received, "exact replay");

    // Serial trace in ID order, generated locally only for this oracle.
    Grid reference(c, mesh);
    std::vector<VelocityVector> frame(owners.size());
    std::vector<double> fleck(owners.size());
    for (std::size_t i = 0; i < owners.size(); ++i) {
        auto const m = medium(i);
        reference.gas[i].density = make<Density>(1.);
        reference.kappaAbsorption[i] = make<MassOpacity>(m.absorption.value());
        reference.kappaScattering[i] = make<MassOpacity>(m.scattering.value());
        frame[i] = m.frame;
        fleck[i] = m.fleck;
    }
    std::vector<Packet> packets;
    std::vector<Ticket> tickets;
    double energy = 0.;
    for (auto const &ray : full) {
        packets.push_back(flight::unpack(ray, ray.cell));
        tickets.push_back({ray.index, 0});
        energy += ray.energy;
    }
    auto const tally = tracePackets(reference, c, {}, packets, dt, fleck, frame, owners.size(), &tickets);
    Rays expected;
    bool changed = false;
    for (std::size_t i = 0; i < packets.size(); ++i) {
        auto const &p = packets[i];
        energy -= p.energy.value();
        changed |= p.randomState != full[i].random;
        if (owners[p.cell] == d::rank())
            expected.push_back(flight::pack(p, tickets[i], std::uint32_t(p.cell)));
    }
    checks.require(full.size() == packets.size() && std::ranges::equal(first.census, expected, same),
        "serial IDs, leaf, energy, direction, time, random state and event budget");
    checks.require(!collisions || changed, "random stream exercised");
    for (auto const &e : tally.materialEnergy) energy -= e.value();
    checks.require(std::abs(energy) < 1.e-13 && first.tally.escaped == Energy{}, "energy ledger");
    for (std::size_t i = 0; i < owned.size(); ++i) {
        checks.require(std::abs((tally.materialEnergy[owned[i]] -
            first.tally.materialEnergy[i]).value()) < 1.e-13, "local absorption");
        for (int a = 0; a < 3; ++a)
            checks.require(std::abs((tally.materialMomentum[owned[i]][a] -
                first.tally.materialMomentum[i][a]).value()) < 1.e-13, "local recoil");
    }
    if (split && !collisions && d::rank() < 2)
        checks.require(first.sent > first.terminal && first.terminal > 0 &&
            first.received > 0 && first.resumed > 0 && first.batches < first.sent, "remote work");
    if (!split) checks.require(!first.sent && !first.received, "local-only flight");
    if (!collisions && !emptyPeer && d::rank() == std::size_t(split)) {
        try {
            planar(checks, first.census.at(0));
        } catch (std::exception const &e) {
            checks.require(false, e.what());
        }
    }
    std::printf("MCFLD site=%zu medium=%d idle_case=%d owned=%zu ghosts=%zu ids=%zu "
        "sent=%zu terminal=%zu received=%zu resumed=%zu batches=%zu\n",
        d::rank(), int(collisions), int(emptyPeer), owned.size(), patch.ghosts(), first.census.size(),
        first.sent, first.terminal, first.received, first.resumed, first.batches);
    Totals total{input.size(), first.census.size(), first.sent, first.received,
        first.terminal, first.resumed, first.batches};
    for (auto const &ray : input) total.initial += ray.energy;
    for (auto const &ray : first.census) total.final += ray.energy;
    for (auto const &e : first.tally.materialEnergy) total.final += e.value();
    total.final += first.tally.escaped.value();
    return total;
}

} // namespace

Report checkPacketOwners() {
    Checks checks;
    Report report;
    report.cases[0] = exercise(checks, false, false);
    report.cases[1] = exercise(checks, true, false);
    report.cases[2] = exercise(checks, false, true);
    report.errors = checks.errors;
    return report;
}

HPX_PLAIN_ACTION(checkPacketOwners, checkPacketOwnersAction);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    return hpx::init([](int, char **) {
        std::vector<hpx::future<Report>> workers;
        for (auto const &site : hpx::find_remote_localities())
            workers.push_back(hpx::async<checkPacketOwnersAction>(site));
        auto report = checkPacketOwners();
        for (auto &worker : workers) {
            auto const peer = worker.get();
            report.errors += peer.errors;
            for (std::size_t i = 0; i < report.cases.size(); ++i)
                report.cases[i].add(peer.cases[i]);
        }
        Checks checks{report.errors};
        for (auto const &t : report.cases) {
            checks.require(t.start == 9 && t.end == t.start && t.sent == t.received &&
                t.terminal + t.resumed == t.received, "every history accounted for");
            checks.require(std::abs(t.initial - t.final) < 1.e-13, "distributed energy");
            std::printf("MCFLD sites=%zu packets=%zu transfers=%zu batches=%zu "
                "energy=%.17g residual=%.17g\n", d::sites(), std::size_t(t.end),
                std::size_t(t.sent), std::size_t(t.batches), t.initial, t.final - t.initial);
        }
        hpx::finalize();
        return int(checks.errors != 0);
    }, argc, argv, params);
}
