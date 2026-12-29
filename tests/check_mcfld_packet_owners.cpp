// Private MCFLD owner proof. Each locality generates its own small serial
// reference. Only counts and energy totals return to the console.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include <boost/crc.hpp>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/string.hpp>
#if defined(__linux__)
#include <sched.h>
#endif

#include "amr_collectives.hpp"
#include "distribution.hpp"
#include "mcfld/checkpoint.hpp"
#include "mcfld/radiation_frame.hpp"
#include "packet_owners.hpp"
#include "packet_owners_checkpoint.hpp"
#include "radiation_detail.hpp"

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

using State = PacketPatch::Result;

bool sameMedium(Medium const &a, Medium const &b) {
    return a.density == b.density && a.absorption == b.absorption && a.scattering == b.scattering &&
        a.fleck == b.fleck && a.frame == b.frame;
}

bool sameState(State const &a, State const &b) {
    return a.injected == b.injected && std::ranges::equal(a.census, b.census, same) &&
        a.tally.materialEnergy == b.tally.materialEnergy &&
        a.tally.materialMomentum == b.tally.materialMomentum &&
        a.tally.escaped == b.tally.escaped && a.tally.crossings == b.tally.crossings &&
        a.sent == b.sent && a.received == b.received && a.batches == b.batches &&
        a.terminal == b.terminal && a.resumed == b.resumed && a.largestBatch == b.largestBatch &&
        a.peakPeers == b.peakPeers && a.handoffRounds == b.handoffRounds;
}

// Generate the complete reference locally for this small fixture only. Use
// native serial flight without a patch, an owner directory or peer transfers.
struct Serial {
    Grid grid;
    std::vector<Medium> medium;
    State state;

    Serial(Config const &c, std::shared_ptr<LeafMesh const> mesh)
      : grid(c, std::move(mesh)), medium(grid.size()), state(grid.size()) {}

    void step(Config const &c, Time dt) {
        std::vector<VelocityVector> frame(grid.size());
        std::vector<double> fleck(grid.size());
        for (std::size_t i = 0; i < grid.size(); ++i) {
            auto const &m = medium[i];
            grid.gas[i].density = make<Density>(1.);
            grid.kappaAbsorption[i] = make<MassOpacity>(m.absorption.value());
            grid.kappaScattering[i] = make<MassOpacity>(m.scattering.value());
            frame[i] = m.frame;
            fleck[i] = m.fleck;
        }
        std::vector<Packet> packets;
        std::vector<Ticket> tickets;
        for (auto const &ray : state.census) {
            packets.push_back(flight::unpack(ray, ray.cell));
            packets.back().remaining = dt;
            tickets.push_back({ray.index, 0});
        }
        auto const t = tracePackets(grid, c, {}, packets, dt, fleck, frame, grid.size(), &tickets);
        state.tally.escaped += t.escaped;
        state.tally.crossings += t.crossings;
        for (std::size_t i = 0; i < grid.size(); ++i) {
            grid.gas[i].density = medium[i].density;
            for (int axis = 0; axis < 3; ++axis)
                grid.gas[i].momentum[axis] = grid.gas[i].density * medium[i].frame[axis];
            state.tally.materialEnergy[i] += t.materialEnergy[i];
            for (int a = 0; a < 3; ++a)
                state.tally.materialMomentum[i][a] += t.materialMomentum[i][a];
        }
        state.census.clear();
        std::ranges::fill(grid.radiation, EnergyDensity{});
        for (std::size_t i = 0; i < packets.size(); ++i) {
            auto const &p = packets[i];
            state.census.push_back(flight::pack(p, tickets[i], p.cell));
            grid.radiation[p.cell] += radiation_frame::comovingCensusEnergy(p, grid.gas[p.cell],
                c.lightSpeed) / grid.cellVolume(p.cell);
        }
    }

    // Integrate on a uniform level-one overlay, independently of the
    // owner's sender-side copy, split and sibling restriction logic.
    void project(Serial const &old) {
        for (auto &m : medium) {
            m.density = Density{};
            m.fleck = 0.;
        }
        for (int z = 0; z < 8; ++z)
            for (int y = 0; y < 8; ++y)
                for (int x = 0; x < 8; ++x) {
                    auto const src = old.grid.mesh->locate({x, y, z}, 1);
                    auto const dst = grid.mesh->locate({x, y, z}, 1);
                    double const sourceShare = old.grid.level(src) ? 1. : .125;
                    double const targetShare = grid.level(dst) ? 1. : .125;
                    auto const &s = old.medium[src];
                    auto &m = medium[dst];
                    m.density += targetShare * s.density;
                    m.absorption += targetShare * s.absorption;
                    m.scattering += targetShare * s.scattering;
                    m.fleck += targetShare * s.fleck * s.absorption.value();
                    state.tally.materialEnergy[dst] +=
                        sourceShare * old.state.tally.materialEnergy[src];
                    for (int a = 0; a < 3; ++a) {
                        m.frame[a] += (targetShare * s.density.value()) * s.frame[a];
                        state.tally.materialMomentum[dst][a] +=
                            sourceShare * old.state.tally.materialMomentum[src][a];
                    }
                }
        for (auto &m : medium) {
            m.fleck /= m.absorption.value();
            for (auto &v : m.frame) v /= m.density.value();
        }
        state.tally.crossings = old.state.tally.crossings;
        state.tally.escaped = old.state.tally.escaped;
        for (auto ray : old.state.census) {
            auto const &p = ray.position;
            ray.cell = grid.mesh->locate({int(2*p[0]), int(2*p[1]), int(2*p[2])}, 1);
            state.census.push_back(ray);
        }
    }

    void compare(Checks &checks, PacketPatch const &patch, std::vector<Medium> const &local,
        State const &result, std::vector<unsigned> const &owners) const {
        Rays expected;
        for (auto const &ray : state.census)
            if (owners[ray.cell] == d::rank()) expected.push_back(ray);
        checks.require(std::ranges::equal(expected, result.census, same),
            "adaptive serial packet IDs, trajectories and random streams");
        checks.require(result.tally.escaped == Energy{}, "periodic loss");
        for (std::size_t i = 0; i < patch.leaves().size(); ++i) {
            auto const cell = patch.leaves()[i];
            checks.require(sameMedium(local[i], medium[cell]), "serial frozen material");
            checks.require(std::abs((state.tally.materialEnergy[cell] -
                result.tally.materialEnergy[i]).value()) < 1.e-12, "adaptive serial energy tally");
            for (int a = 0; a < 3; ++a)
                checks.require(std::abs((state.tally.materialMomentum[cell][a] -
                    result.tally.materialMomentum[i][a]).value()) < 1.e-12, "adaptive serial recoil");
        }
    }
};

struct Budget {
    std::uint64_t packets = 0, crossings = 0;
    double energy = 0.;
    Vec3 momentum{};

    void serialize(auto &ar, unsigned) { ar & packets & crossings & energy & momentum; }

    void add(Budget const &b) {
        packets += b.packets;
        crossings += b.crossings;
        energy += b.energy;
        for (int a = 0; a < 3; ++a) momentum[a] += b.momentum[a];
    }

    // The fixture uses c = 1, so photon momentum is energy times direction.
    void sum(State const &s) {
        packets = s.census.size();
        energy = s.tally.escaped.value();
        crossings = s.tally.crossings;
        for (auto const &ray : s.census) {
            energy += ray.energy;
            for (int a = 0; a < 3; ++a) momentum[a] += ray.energy * ray.direction[a];
        }
        for (std::size_t i = 0; i < s.tally.materialEnergy.size(); ++i) {
            energy += s.tally.materialEnergy[i].value();
            for (int a = 0; a < 3; ++a)
                momentum[a] += s.tally.materialMomentum[i][a].value();
        }
    }
};

struct MigrationReport {
    std::array<Budget, 3> stages;
    std::uint64_t fields = 0, receivedFields = 0, rays = 0, receivedRays = 0, batches = 0;
    std::uint64_t first = 0, second = 0, resumed = 0, expectedCrossings = 0;
    double initial = 0.;

    void serialize(auto &ar, unsigned) {
        ar & stages & fields & receivedFields & rays & receivedRays & batches;
        ar & first & second & resumed & expectedCrossings & initial;
    }

    void add(MigrationReport const &p) {
        for (std::size_t i = 0; i < stages.size(); ++i) stages[i].add(p.stages[i]);
        fields += p.fields;
        receivedFields += p.receivedFields;
        rays += p.rays;
        receivedRays += p.receivedRays;
        batches += p.batches;
        first += p.first;
        second += p.second;
        resumed += p.resumed;
    }

    void verify(Checks &checks) const {
        for (auto const &b : stages) {
            checks.require(b.packets == 72 && std::abs(b.energy - initial) < 3.e-12,
                "complete adaptive packet and energy ledger");
            for (int a = 0; a < 3; ++a)
                checks.require(std::abs(b.momentum[a] - (a == 0 ? initial : 0.)) < 3.e-12,
                    "complete adaptive momentum ledger");
        }
        checks.require(stages[0].crossings == stages[1].crossings &&
            stages[2].crossings == expectedCrossings, "cumulative crossings");
        checks.require(fields == receivedFields && rays == receivedRays, "balanced migration");
        if (d::sites() > 1)
            // Each of the 63 old coarse leaves has one remote destination
            // owner, even for splits. Four old siblings migrate to the parent.
            checks.require(fields == 67 && rays > 0 && batches == 2 && first > 0 &&
                second > 0 && resumed > 0, "owner changes and remote continuation");
        else
            checks.require(!(fields || rays || batches || first || second), "single-site migration");
        std::printf("MCFLD adapt sites=%zu packets=%zu fields=%zu rays=%zu batches=%zu "
            "first=%zu second=%zu resumed=%zu energy=%.17g residuals=%.4g,%.4g,%.4g\n",
            d::sites(), std::size_t(stages[2].packets), std::size_t(fields), std::size_t(rays),
            std::size_t(batches), std::size_t(first), std::size_t(second), std::size_t(resumed),
            initial, stages[0].energy - initial, stages[1].energy - initial, stages[2].energy - initial);
    }
};

// Compare raw pre-balance decisions against full-grid face jumps. The
// production candidate and owner cut must already exist before this call.
void checkMarks(Checks &checks, Config const &c, Grid const &grid, PacketPatch const &patch,
    PacketPatch::Adaptation const &plan, bool initial = false) {
    double rho = 0., peak = 0.;
    for (std::size_t i = 0; i < grid.size(); ++i) {
        rho = std::max(rho, grid.gas[i].density.value());
        peak = std::max(peak, grid.radiation[i].value());
    }
    using Mark = PacketPatch::Mark;
    checks.require(plan.local.size() == patch.leaves().size(), "one marker per owned leaf");
    for (std::size_t k = 0; k < patch.leaves().size(); ++k) {
        auto const i = patch.leaves()[k];
        double jump = 0.;
        for (int axis = 0; axis < 3; ++axis)
            for (int side : {-1, 1})
                for (int j : grid.adjacent(i, axis, side)) {
                    if (j < 0) continue;
                    jump = std::max(jump,
                        std::abs((grid.gas[i].density - grid.gas[j].density).value()) / rho);
                    if (peak > 0.) jump = std::max(jump,
                        std::abs((grid.radiation[i] - grid.radiation[j]).value()) / peak);
                }
        Mark const expected = jump > c.amrThreshold && grid.level(i) < c.amrLevels ?
            Mark::refine : !initial && grid.level(i) && jump < .25 * c.amrThreshold ?
            Mark::eligible : Mark::keep;
        checks.require(plan.local.at(k) == expected, "serial raw marker");
    }
    auto const serial = adaptMesh(grid, c, initial);
    checks.require(plan.mesh->leaves == serial->leaves &&
        (plan.mesh == grid.mesh) == (serial == grid.mesh), "serial balanced leaf order and no-op");
}

#include "check_mcfld_packet_owners_checkpoint.ipp"
#include "check_mcfld_packet_owners_three.ipp"
#include "check_mcfld_packet_owners_run.ipp"
#include "check_mcfld_packet_owners_thermal.ipp"
#include "check_mcfld_packet_owners_retry.ipp"
#include "check_mcfld_packet_owners_source.ipp"
#include "check_mcfld_packet_owners_hydro.ipp"
#include "check_mcfld_packet_owners_diffusion.ipp"
#include "check_mcfld_packet_owners_adaptive.ipp"
#include "check_mcfld_packet_owners_hybrid.ipp"
#include "check_mcfld_packet_owners_production.ipp"

MigrationReport adaptive(Checks &checks, bool reverse, std::string_view checkpoint = {}) {
    Config c;
    c.nx = c.ny = c.nz = 4;
    c.amrLevels = 1;
    c.length = make<Length>(4.);
    c.lightSpeed = make<Velocity>(1.);
    c.mode = RadiationMode::imc;
    c.boundary = Boundary::periodic;
    std::optional<PacketRestart> restart;
    if (checkpoint == "one" || checkpoint == "two")
        restart.emplace(restoreAccepted(checks, c, checkpoint == "two"));
    auto cells = uniformlyRooted(4);
    cells.erase(cells.begin());
    for (int i = 0; i < 8; ++i)
        cells.push_back({{i & 1, (i >> 1) & 1, i >> 2}, 1});
    auto const mesh = LeafMesh::build(4, true, std::move(cells), c.maxCells);
    Serial old(c, mesh);
    std::vector<unsigned> owners;
    auto const dt = make<Time>(.125);
    auto const later = make<Time>(1.375);
    MigrationReport report;
    auto add = [&](std::uint32_t cell, Vec3 position, double energy) {
        std::uint32_t const id = 4000000000u + 17 * old.state.census.size();
        old.state.census.push_back({position, {1., 0., 0.}, energy, dt.value(),
            0xade0789e83a12b7dULL + id, cell, id, 0});
        report.initial += energy;
    };
    for (std::size_t i = 0; i < mesh->leaves.size(); ++i) {
        auto const &leaf = mesh->leaves[i];
        owners.push_back(d::sites() > 1 && (bool(leaf.index[0] & 1) != reverse));
        bool const pulse = leaf == Leaf{{2, 2, 2}, 0};
        auto &m = old.medium[i];
        if (reverse) m.density = make<Density>(1. + (i % 4) / 256.);
        m.absorption = make<Extinction>((1 + i % 4) / 32.);
        m.scattering = make<Extinction>(pulse ? 0. : (1 + i % 3) / 4.);
        m.fleck = pulse ? 1. : (4 + i % 4) / 8.;
        m.frame[1] = make<Velocity>((i % 3) / 64.);
        auto const center = old.grid.center(i);
        // The bright packet lands exactly on all three subdivision planes.
        add(i, {center[0].value() - (pulse ? .125 : 0.), center[1].value(),
            center[2].value()}, pulse ? 512. : .5 + (i % 4) / 8.);
    }
    add(mesh->locate({0, 3, 3}, 0), {.9375, 3.25, 3.25}, .625);
    PacketPatch patch(c, *mesh, owners);
    std::vector<Medium> material;
    for (auto cell : patch.leaves()) material.push_back(old.medium[cell]);
    Rays input;
    for (auto const &r : old.state.census)
        if (owners[r.cell] == d::rank()) input.push_back(r);
    auto const first = patch.stream(material, input, dt);
    // Decide and repartition from the live owner census before even
    // advancing the independent serial reference.
    auto const plan = patch.adapt(mesh, owners, material, first);
    auto const &mesh2 = plan.mesh;
    std::vector<unsigned> moved;
    for (auto const &leaf : mesh2->leaves)
        moved.push_back(d::sites() > 1 && (bool(leaf.index[0] & 1) == reverse));
    checks.require(plan.faceSamples == patch.ghosts() &&
        plan.faceBytes == patch.ghosts() * (reverse ? 20 : 12) &&
        plan.faceBuffers == std::size_t(patch.ghosts() != 0) &&
        plan.tagBytes == ((material.size() + 3) / 4) * (d::sites() - 1),
        "deduplicated ghost samples, constant density elision and packed tags");
    std::printf("MCFLD mark site=%zu reverse=%d owned=%zu ghosts=%zu buffers=%zu "
        "face_bytes=%zu tag_buffers=%zu tag_bytes=%zu leaves=%zu\n",
        d::rank(), int(reverse), material.size(), plan.faceSamples, plan.faceBuffers,
        plan.faceBytes, plan.tagBuffers, plan.tagBytes, mesh2->leaves.size());
    old.step(c, dt);
    old.compare(checks, patch, material, first, owners);
    checkMarks(checks, c, old.grid, patch, plan);
    checks.require(mesh2->leaves.size() == 113 &&
        mesh2->leaves[mesh2->locate({0, 0, 0}, 0)].level == 0 &&
        mesh2->leaves[mesh2->locate({2, 2, 2}, 0)].level == 1, "native split and collapse");
    Serial next(c, adaptMesh(old.grid, c, false));
    next.project(old);
    auto const original = first;
    auto const savedMaterial = material;
    auto transfer = patch.regrid(*mesh2, moved, material, first);
    if (checkpoint == "write") saveAccepted(checks, *mesh2, moved, transfer);
    if (restart) {
        checks.require(restart->mesh->leaves == mesh2->leaves, "restored topology");
        for (std::size_t i = 0; i < moved.size(); ++i)
            checks.require(restart->owners[i] == (d::sites() > 1 ? 1 - moved[i] : 0),
                "changed restart partition");
        next.compare(checks, *restart->data.patch, restart->data.material, restart->data.state,
            restart->owners);
    }
    next.compare(checks, *transfer.patch, transfer.material, transfer.state, moved);
    auto const second = transfer.patch->resume(transfer.material, transfer.state, later);
    auto const before = next.state.census;
    next.step(c, later);
    if (restart) restoredStep(checks, c, *restart, next, second);
    next.compare(checks, *transfer.patch, transfer.material, second, moved);
    checks.require(next.state.census.size() == before.size() &&
        !std::ranges::equal(next.state.census, before, {}, &flight::Ray::random, &flight::Ray::random),
        "continued scattering histories");

    // A real late arithmetic failure on the receiving owner, only after
    // remote siblings and their packets have arrived. Inputs stay reusable.
    auto bad = first;
    for (std::size_t i = 0; i < patch.leaves().size(); ++i)
        if (mesh->leaves[patch.leaves()[i]].level)
            bad.tally.materialEnergy[i] = make<Energy>(std::numeric_limits<double>::max());
    auto const damaged = bad;
    bool rejected = false;
    try {
        patch.regrid(*mesh2, moved, material, bad);
    } catch (std::exception const &e) {
        bool const receiver = moved[mesh2->locate({0, 0, 0}, 0)] == d::rank();
        rejected = std::string_view(e.what()) == (receiver ? "Nonfinite MCFLD deposit" :
            "MCFLD peer rejected remap destination");
    }
    checks.require(rejected && sameState(damaged, bad),
        "collective rejection after sibling aggregation");

    // Two distinct old sibling owners each carry a valid, locally unique
    // history. The collision is visible only at the new shared parent.
    auto duplicate = first;
    for (auto &ray : duplicate.census)
        if (mesh->leaves[ray.cell].level && mesh->leaves[ray.cell].index[1] == 0 &&
            mesh->leaves[ray.cell].index[2] == 0)
            ray.index = 42;
    bool duplicateRejected = false;
    try {
        patch.regrid(*mesh2, moved, material, duplicate);
    } catch (std::exception const &e) {
        bool const destination = moved[mesh2->locate({0, 0, 0}, 0)] == d::rank();
        duplicateRejected = std::string_view(e.what()) == (destination ?
            "Duplicate MCFLD packet ID" : "MCFLD peer rejected remap destination");
    }
    checks.require(duplicateRejected, "colliding IDs at the new owner");
    auto const receiver = d::sites() > 1 ? 1u : 0u;
    auto stale = moved;
    if (d::rank() == receiver) stale.front() = d::sites() > 1 ? 1 - stale.front() : 1;
    checks.rejects([&] { patch.regrid(*mesh2, stale, material, first); }, "stale directory");
    auto incomplete = first;
    if (d::rank() == receiver) incomplete.census.at(0).remaining = .125;
    checks.rejects([&] { patch.regrid(*mesh2, moved, material, incomplete); }, "unfinished history");
    auto invalid = transfer.material;
    if (d::rank() == receiver) invalid.at(0).fleck = -1.;
    checks.rejects([&] { transfer.patch->resume(invalid, transfer.state, later); }, "resume veto");
    checks.require(sameState(first, original) &&
        std::ranges::equal(material, savedMaterial, sameMedium), "retained accepted state");

    std::reverse(input.begin(), input.end());
    auto repeat = patch.stream(material, input, dt);
    checks.require(sameState(first, repeat), "reversed first interval");
    std::reverse(repeat.census.begin(), repeat.census.end());
    auto const retryPlan = patch.adapt(mesh, owners, material, repeat);
    checks.require(retryPlan.mesh->leaves == mesh2->leaves && retryPlan.local == plan.local,
        "reversed census reproduces owner marks and layout");
    auto const retry = patch.regrid(*retryPlan.mesh, moved, material, repeat);
    checks.require(transfer.bytes == transfer.fieldsSent * 96 + transfer.raysSent * 84 &&
        transfer.bytes == retry.bytes && sameState(transfer.state, retry.state) &&
        std::ranges::equal(transfer.material, retry.material, sameMedium) &&
        transfer.fieldsSent == retry.fieldsSent && transfer.raysSent == retry.raysSent &&
        transfer.batches == retry.batches, "regrid after veto and reversed census");
    auto const replay = retry.patch->resume(retry.material, retry.state, later);
    auto const resumed = transfer.patch->resume(transfer.material, transfer.state, later);
    checks.require(sameState(second, resumed), "resume after veto on the same patch");
    checks.require(sameState(second, replay), "identical continued replay");
    report.stages[0].sum(first);
    report.stages[1].sum(transfer.state);
    report.stages[2].sum(second);
    report.fields = transfer.fieldsSent;
    report.receivedFields = transfer.fieldsReceived;
    report.rays = transfer.raysSent;
    report.receivedRays = transfer.raysReceived;
    report.batches = transfer.batches;
    report.first = first.sent;
    report.second = second.sent;
    report.resumed = second.resumed;
    report.expectedCrossings = next.state.tally.crossings;
    return report;
}

void markerControls(Checks &checks) {
    Config c;
    c.nx = c.ny = c.nz = 13;
    c.length = make<Length>(13.);
    c.lightSpeed = make<Velocity>(1.);
    c.amrLevels = 1;
    c.mode = RadiationMode::imc;
    c.amrThreshold = .5;
    auto const mesh = LeafMesh::build(13, false, uniformlyRooted(13), c.maxCells);
    std::vector<unsigned> owners;
    for (std::size_t i = 0; i < mesh->leaves.size(); ++i)
        owners.push_back(d::sites() > 1 && (i & 1));
    PacketPatch patch(c, *mesh, owners);
    State empty(patch.leaves().size());
    std::vector<Medium> medium(patch.leaves().size());
    auto const uniform = patch.adapt(mesh, owners, medium, empty);
    checks.require(uniform.mesh == mesh && !uniform.faceBytes && !uniform.faceBuffers &&
        !uniform.tagBytes && !uniform.tagBuffers,
        "uniform dark grid needs no remote fields");

    if (d::sites() > 1) {
        // Each individual patch is valid and the leaf keys are identical.
        // Only the agreement check can detect the different physical boxes.
        for (int mismatch = 0; mismatch < 3; ++mismatch) {
            auto other = c;
            if (d::rank() == 1) {
                if (mismatch == 0) other.boundary = Boundary::periodic;
                if (mismatch == 1) other.boundary = Boundary::outflow;
                if (mismatch == 2) {
                    other.problem = "sphere";
                    other.sphereLuminosity = Power{}; // Geometry-only prescribed control.
                    other.materialOpacity.model = OpacityModel::prescribed;
                }
            }
            auto const topology = other.boundary == Boundary::periodic ?
                LeafMesh::build(13, true, mesh->leaves, other.maxCells) : mesh;
            PacketPatch inconsistent(other, *topology, owners);
            checks.rejects([&] { inconsistent.adapt(topology, owners, medium, empty); },
                "collective seam, wall or origin mismatch");
            checks.rejects([&] { inconsistent.regrid(*topology, owners, medium, empty); },
                "regrid with inconsistent box");
            auto const consistent = patch.adapt(mesh, owners, medium, empty);
            checks.require(consistent.mesh == mesh && consistent.local == uniform.local,
                "successful marker retry after geometry mismatch");
        }
    }

    auto const center = mesh->locate({6, 6, 6}, 0);
    auto setPeak = [&](double rho) {
        for (std::size_t i = 0; i < medium.size(); ++i)
            if (patch.leaves()[i] == center) medium[i].density = make<Density>(rho);
    };
    setPeak(2.);
    auto const tie = patch.adapt(mesh, owners, medium, empty);
    checks.require(tie.mesh == mesh, "strict refinement threshold");
    setPeak(std::nextafter(2., 3.));
    auto const sharp = patch.adapt(mesh, owners, medium, empty);
    Grid serial(c, mesh);
    for (auto &gas : serial.gas) gas.density = make<Density>(1.);
    serial.gas[center].density = make<Density>(std::nextafter(2., 3.));
    checkMarks(checks, c, serial, patch, sharp);
    checks.require(sharp.mesh->leaves.size() == 2197 + 7 * 7 &&
        sharp.faceSamples == patch.ghosts() && sharp.faceBytes == 12 * patch.ghosts() &&
        sharp.faceBuffers == (patch.ghosts() + 1023) / 1024, "bounded density-only replies");
    if (d::sites() == 2) checks.require(sharp.faceBuffers == 2, "split large request");
    std::printf("MCFLD mark density site=%zu ghosts=%zu buffers=%zu face_bytes=%zu "
        "tag_buffers=%zu tag_bytes=%zu leaves=%zu\n", d::rank(), sharp.faceSamples,
        sharp.faceBuffers, sharp.faceBytes, sharp.tagBuffers, sharp.tagBytes,
        sharp.mesh->leaves.size());

    // Only the last owner runs out of leaf storage, after remote reads and
    // tag sharing. The same instance can accept a later no-op and reject
    // bad local material without stranding a peer in a face request.
    auto limited = c;
    if (d::rank() + 1 == d::sites()) limited.maxCells = owners.size();
    PacketPatch constrained(limited, *mesh, owners);
    bool failed = false;
    try {
        constrained.adapt(mesh, owners, medium, empty);
    } catch (std::exception const &e) {
        failed = std::string_view(e.what()) == (d::rank() + 1 == d::sites() ?
            "MCFLD adaptation exceeds leaf limit" : "MCFLD peer rejected adapted mesh");
    }
    checks.require(failed, "collective veto after tag exchange");
    setPeak(std::numeric_limits<double>::quiet_NaN());
    checks.rejects([&] { constrained.adapt(mesh, owners, medium, empty); }, "one invalid density");
    setPeak(2.);
    auto const retry = constrained.adapt(mesh, owners, medium, empty);
    checks.require(retry.mesh == mesh && retry.local == tie.local && retry.faceBytes == tie.faceBytes,
        "same marker retry after cap and invalid material");

    // Lab radiation is constant. The comoving dip is solely due to both
    // Doppler factors in the census. A single factor would miss this jump.
    setPeak(1.);
    State light(medium.size());
    for (std::size_t i = 0; i < medium.size(); ++i) {
        auto const id = patch.leaves()[i];
        auto const p = serial.center(id);
        if (id == center) medium[i].frame[0] = make<Velocity>(.5);
        light.census.push_back({{p[0].value(), p[1].value(), p[2].value()},
            {1., 0., 0.}, 1., 0., 17 + id, id, id, 0});
    }
    auto const moving = patch.adapt(mesh, owners, medium, light);
    serial.gas[center].density = make<Density>(1.);
    std::ranges::fill(serial.radiation, make<EnergyDensity>(1.));
    serial.radiation[center] = make<EnergyDensity>(1. / 3.);
    checkMarks(checks, c, serial, patch, moving);
    checks.require(moving.mesh->leaves == sharp.mesh->leaves, "two-factor Doppler mark");

    // Reverse all parent owners. Each source sends one record per leaf,
    // even when that record supplies eight children on the destination.
    std::vector<unsigned> moved;
    for (auto const &leaf : moving.mesh->leaves)
        moved.push_back(d::sites() > 1 && !owners[mesh->locate(leaf.index, leaf.level)]);
    auto bad = light;
    if (d::rank() == 0) bad.census.back().remaining = .25;
    checks.rejects([&] { patch.regrid(*moving.mesh, moved, medium, bad); },
        "late source rejection after full buffers");
    auto const migrated = patch.regrid(*moving.mesh, moved, medium, light);
    std::size_t const sent = d::sites() == 2 ? medium.size() : 0;
    if (d::sites() <= 2) {
        checks.require(migrated.fieldsSent == sent && migrated.raysSent == sent &&
            migrated.bytes == sent * (96 + 84) && migrated.batches == (2 * sent + 1023) / 1024 &&
            migrated.largestBatch == std::min<std::size_t>(1024, 2 * sent),
            "bounded field and live packet traffic");
        std::size_t const expected = d::sites() == 1 ? owners.size() : owners.size() - sent;
        checks.require(migrated.state.census.size() == expected, "all bounded histories received");
        for (auto const &ray : migrated.state.census) {
            auto const &leaf = moving.mesh->leaves.at(ray.cell);
            auto const old = mesh->locate(leaf.index, leaf.level);
            checks.require(ray.index == old && ray.random == old + 17 && ray.energy == 1. &&
                moved[ray.cell] == d::rank(), "bounded remap ID and owner");
        }
    }
    std::printf("MCFLD remap site=%zu fields=%zu rays=%zu bytes=%zu batches=%zu max=%zu\n",
        d::rank(), migrated.fieldsSent, migrated.raysSent, migrated.bytes, migrated.batches,
        migrated.largestBatch);
}

void balancedMarker(Checks &checks) {
    Config c;
    c.nx = c.ny = c.nz = 4;
    c.amrLevels = 2;
    c.mode = RadiationMode::imc;
    c.boundary = Boundary::periodic;
    auto cells = uniformlyRooted(4);
    cells.erase(cells.begin());
    for (int i = 7; i >= 0; --i)
        cells.push_back({{i & 1, (i >> 1) & 1, i >> 2}, 1});
    auto const mesh = LeafMesh::build(4, true, std::move(cells), c.maxCells);
    std::vector<unsigned> owners;
    for (auto const &leaf : mesh->leaves)
        owners.push_back(d::sites() > 1 && (leaf.index[1] >> leaf.level) >= 2);
    PacketPatch patch(c, *mesh, owners);
    std::vector<Medium> material(patch.leaves().size());
    State dark(material.size());
    Grid serial(c, mesh);
    for (auto &gas : serial.gas) gas.density = make<Density>(1.);
    auto const initial = patch.adapt(mesh, owners, material, dark, true);
    checkMarks(checks, c, serial, patch, initial, true);
    auto const flat = patch.adapt(mesh, owners, material, dark);
    checkMarks(checks, c, serial, patch, flat);
    checks.require(initial.mesh == mesh && flat.mesh->leaves.size() == 64,
        "initial mode suppresses sibling collapse");
    auto const peak = mesh->locate({0, 0, 0}, 1);
    for (std::size_t i = 0; i < material.size(); ++i)
        if (patch.leaves()[i] == peak) material[i].density = make<Density>(3.);
    auto const balanced = patch.adapt(mesh, owners, material, dark);
    serial.gas[peak].density = make<Density>(3.);
    checkMarks(checks, c, serial, patch, balanced);
    checks.require(balanced.mesh->deepestLevel() == 2 && balanced.mesh->leaves.size() > 71 + 7 * 7,
        "periodic face balancing adds untagged splits");
    if (d::sites() == 2) checks.require(balanced.faceSamples && balanced.faceSamples < 71,
        "partial remote face stencil");
}

struct Report {
    int errors = 0;
    std::array<Totals, 3> cases;
    MigrationReport migration, reversed;

    void serialize(auto &ar, unsigned) { ar & errors & cases & migration & reversed; }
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

Report checkPacketOwners(std::string const &checkpoint) {
    Checks checks;
    Report report{};
#if defined(__linux__)
    if (std::getenv("OCTOII_MCFLD_CHECK_AFFINITY")) {
        cpu_set_t mask{};
        int const cpu = sched_getcpu();
        checks.require(sched_getaffinity(0, sizeof(mask), &mask) == 0 &&
            CPU_COUNT(&mask) == 1 && cpu >= 0 && CPU_ISSET(cpu, &mask), "HPX worker affinity");
        std::printf("MCFLD HPX site=%zu cpu=%d width=%d\n", d::rank(), cpu, CPU_COUNT(&mask));
    }
#endif
    if (checkpoint.starts_with("run_")) {
        if (checkpoint.starts_with("run_diffusion_") || checkpoint.starts_with("run_adaptive_") ||
            checkpoint.starts_with("run_hybrid_") || checkpoint.starts_with("run_production_")) {
            try {
                if (checkpoint.starts_with("run_production_"))
                    production_restart::exercise(checks, checkpoint);
                else if (checkpoint.starts_with("run_hybrid_"))
                    hybrid_restart::exercise(checks, checkpoint);
                else if (checkpoint.starts_with("run_adaptive_"))
                    adaptive_diffusion::exercise(checks, checkpoint);
                else
                    distributed_diffusion::exercise(checks, checkpoint);
            } catch (std::exception const &e) {
                checks.require(false, e.what());
            }
        } else if (checkpoint.starts_with("run_hydro_")) {
            thermal::hydro(checks, checkpoint);
        } else if (checkpoint.starts_with("run_source_")) {
            thermal::source(checks, checkpoint);
        } else if (checkpoint.starts_with("run_retry_")) {
            thermal::retry(checks, checkpoint);
        } else if (checkpoint.starts_with("run_thermal_")) {
            thermal::exercise(checks, checkpoint);
        } else if (checkpoint == "run_routes") {
            if (d::sites() == 3) three::routes(checks);
            else checks.require(false, "expected three physical localities");
        } else {
            sustained::exercise(checks, checkpoint);
        }
        report.errors = checks.errors;
        return report;
    }
    report.cases[0] = exercise(checks, false, false);
    report.cases[1] = exercise(checks, true, false);
    report.cases[2] = exercise(checks, false, true);
    report.migration = adaptive(checks, false);
    report.reversed = adaptive(checks, true, checkpoint);
    markerControls(checks);
    balancedMarker(checks);
    report.errors = checks.errors;
    return report;
}

HPX_PLAIN_ACTION(checkPacketOwners, checkPacketOwnersAction);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    return hpx::init([](int, char **) {
        auto const *mode = std::getenv("OCTOII_MCFLD_CHECKPOINT");
        std::string const checkpoint = mode ? mode : "";
        std::vector<hpx::future<Report>> workers;
        for (auto const &site : hpx::find_remote_localities())
            workers.push_back(hpx::async<checkPacketOwnersAction>(site, checkpoint));
        auto report = checkPacketOwners(checkpoint);
        for (auto &worker : workers) {
            auto const peer = worker.get();
            report.errors += peer.errors;
            report.migration.add(peer.migration);
            report.reversed.add(peer.reversed);
            for (std::size_t i = 0; i < report.cases.size(); ++i)
                report.cases[i].add(peer.cases[i]);
        }
        if (checkpoint.starts_with("run_")) {
            hpx::finalize();
            return int(report.errors != 0);
        }
        Checks checks{report.errors};
        report.migration.verify(checks);
        report.reversed.verify(checks);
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
