// Exercise the live owner protocol, including an empty locality. The
// reference mesh belongs only to this small test, never to the driver.
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_distribution.hpp"
#include "amr_partition.hpp"
#include "euler_state.hpp"
#include "../src/amr_owner_transfer.hpp"

namespace {

namespace d = amr::distributed;
namespace gas = problems::gas;
using Mesh = amr::Hydro3D;
constexpr int width = 8;

struct Checks {
    int errors = 0;

    void require(bool ok, char const *what) {
        if (ok) return;
        std::fprintf(stderr, "owner %zu failed %s\n", d::rank(), what);
        ++errors;
    }

    void rejects(auto const &work, char const *what) {
        try {
            work();
            require(false, what);
        } catch (std::logic_error const &) {}
    }
};

struct Store : d::ParticleStore {
    d::GravityBuffers transfer(d::GravityBuffers out) const override {
        return d::exchange(std::move(out));
    }
    void fold(gravity::KickMoments, d::Result &) override {
        throw std::logic_error("Unexpected particle fold");
    }
};

// An independent scalar mesh on a different layout. Only the stencil
// is shared with the gas. This tests ownership, not radiation physics.
struct Line {
    using Layout = std::vector<amr::PatchBox<1>>;
    Layout layout{{0, amr::Region<1>(0, 4)}, {0, amr::Region<1>(4, 8)}};
    amr::ExchangePlanD<1> plan{layout, width};
    d::Partition<1> partition;
    std::vector<std::vector<double>> fields;

    explicit Line(bool flip)
      : partition(layout, plan, owners(flip), true), fields(layout.size()) {
        for (std::size_t p = 0; p < layout.size(); ++p) {
            if (!partition.owns(p)) fields[p].resize(partition.ghostCount(p));
            else {
                for (int i = 0; i < 4; ++i) fields[p].push_back(10 * p + i + 1);
            }
        }
    }

    auto owners(bool flip) const -> std::vector<std::size_t> {
        auto result = d::partition<1>(layout, 0, d::sites(), false);
        if (flip) std::reverse(result.begin(), result.end());
        return result;
    }

    void exchange(bool fail) {
        auto const work = [fail] {
            if (fail && !d::rank()) throw std::runtime_error("failed during halo exchange");
        };
        d::InteriorWork const during(work);
        gas::checked([&] {
            partition.halos<d::HaloStencil::interfaces>(0, layout, 1, 0,
                [&](amr::Cell c, bool, auto const &transfer) {
                    transfer(fields[c.patch][c.index]);
                }, &during);
        });
    }

    void check(Checks &checks) const {
        auto const cell = [&](amr::Cell c) {
            auto const i = partition.owns(c.patch) ? c.index : partition.donorIndex(c);
            checks.require(fields[c.patch][c.index] == 10 * c.patch + i + 1, "line donor");
        };
        for (auto const &face : plan.interfaces) {
            if (!partition.owns(face.left.patch) && !partition.owns(face.right.patch)) continue;
            cell(face.left);
            cell(face.right);
        }
    }
};

d::Body body(Mesh const &mesh, std::size_t p) {
    auto const &[level, box] = mesh.region(p);
    dark_matter::Vector x;
    for (int k = 0; k < 3; ++k)
        x[k] = (box.lowerBound(k) + 0.5) / (width * amr::refinementPower(level));
    return {p, {x, {1., double(p), -1.}, 0.5}};
}

void compare(Checks &checks, Mesh const &mesh, Mesh const &reference, Store const &store) {
    std::size_t i = 0;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto const &a = mesh.state(p);
        auto const &b = reference.state(p);
        for (std::size_t f = 0; f < a.size(); ++f)
            for (std::size_t m = 0; m < a[f].size(); ++m)
                checks.require(a[f][m].size() == b[f][m].size() &&
                    !std::memcmp(&a[f][m][0], &b[f][m][0], a[f][m].size() * sizeof(double)),
                    "gas mode");
        auto const expected = body(mesh, p);
        checks.require(i < store.bodies.size() && store.bodies[i].id == p &&
            store.bodies[i].particle.mass == expected.particle.mass &&
            store.bodies[i].particle.position == expected.particle.position &&
            store.bodies[i].particle.momentum == expected.particle.momentum, "ordered particle");
        ++i;
    }
    checks.require(store.bodies.size() == i, "unique ownership");
    checks.require(bool(i) == (d::rank() < 2), "idle owner");
}

void exercise(Checks &checks) {
    constexpr auto mode = amr::LayoutMode::octree;
    Mesh reference(width, 1, mode, 2);
    reference.initialize(initSodShockTube<double, 3>);
    auto const layout = amr::makeLayout<3>(width, {{{3, 3, 3}}}, mode, 2);
    reference.regrid(layout);
    auto const make = [&](bool flip) {
        std::vector<std::size_t> owners(layout.size());
        if (d::sites() > 1)
            for (std::size_t p = 0; p < owners.size(); ++p) owners[p] = (p % 2) ^ flip;
        return std::make_unique<Mesh>(width, 1, layout, std::move(owners),
            Options::Grid::Omega{}, cosmology::ScaleFactor{}, true);
    };

    d::OwnerSlot<Mesh> gasSlot;
    d::OwnerSlot<Line> light;
    gasSlot.open(1, make(false));
    light.open(2, std::make_unique<Line>(false));
    checks.rejects([&] { gasSlot.get(light.key()); }, "wrong mesh");
    Store store;
    store.count = layout.size();
    store.repartition = false;
    store.binding = {3.};
    store.samples.push_back({{}, {}, 2., 5.});
    auto &original = gasSlot.get(1);
    for (std::size_t p = 0; p < original.size(); ++p) {
        if (!original.owns(p)) continue;
        original.state(p) = reference.state(p);
        store.bodies.push_back(body(original, p));
    }
    d::resident = &store;
    d::Result traffic;
    auto stage = [&](bool veto) {
        auto gasChange = gasSlot.prepare(1, veto ? 3 : 5);
        auto lineChange = light.prepare(2, veto ? 4 : 6);
        gasChange.candidate = make(true);
        lineChange.candidate = std::make_unique<Line>(true);
        gas::ProjectionGuard guard(original);
        gas::ParticleChange particles;
        auto &next = *gasChange.candidate;
        gas::Field work;
        checks.require(gas::project(original, next, {}, 0., work, traffic), "project");
        gas::distributeBodies(next, 1., &particles, traffic);
        compare(checks, next, reference, store);
        store.binding[0] = -2.;
        store.samples.clear();
        store.potential = -5.;
        bool failed = false;
        try {
            lineChange.candidate->exchange(veto);
        } catch (std::runtime_error const &) {
            failed = true;
        }
        checks.require(failed == veto, "halo failure propagated");
        if (!failed) lineChange.candidate->check(checks);
        // Only one voter rejects, including the idle owner on three sites.
        bool const accept = !failed || d::rank() + 1 != d::sites();
        bool const committed = d::commitOwners(accept, gasChange, lineChange);
        checks.require(committed != veto, "joint commit");
        if (committed) {
            guard.accept();
            particles.accept();
        } else {
            checks.require(!d::commitOwners(true, gasChange, lineChange), "late acceptance");
        }
    };

    stage(true);
    checks.require(gasSlot.stamp() == d::MeshStamp{1, 0} &&
        light.stamp() == d::MeshStamp{2, 0}, "veto changed revision");
    checks.require(store.samples.size() == 1 && store.samples[0].mass == 2. &&
        store.binding[0] == 3. && !store.potential && !store.comparing, "particle rollback");
    compare(checks, gasSlot.get(1), reference, store);
    checks.rejects([&] { gasSlot.prepare(1, 3); }, "replay");
    light.get(2).exchange(false);
    light.get(2).check(checks);

    stage(false);
    checks.require(gasSlot.stamp() == d::MeshStamp{1, 1} &&
        light.stamp() == d::MeshStamp{2, 1}, "committed revision");
    checks.rejects([&] { gasSlot.get(1); }, "stale reply");
    checks.rejects([&] { light.close(2); }, "stale close");
    checks.require(store.binding[0] == -2. && store.potential == -5. && !store.comparing,
        "particle commit");
    auto &worker = gasSlot.get(5);
    compare(checks, worker, reference, store);

    auto lineOnly = light.prepare(6, 7);
    lineOnly.candidate = std::make_unique<Line>(false);
    checks.require(d::commitOwners(true, lineOnly) && light.stamp() == d::MeshStamp{2, 2} &&
        gasSlot.stamp() == d::MeshStamp{1, 1}, "independent revision");
    light.get(7).exchange(false);
    light.get(7).check(checks);

    constexpr double dt = 1.e-6;
    Mesh::Kick const stop{[](std::size_t p, auto &state, double) {
        state[3][0][0] = -1.;
        if (!p) throw std::domain_error("failed kick");
    }};
    bool rejected = false;
    try {
        worker.advance(0, dt, amr::TimeStepping::synchronized, stop);
    } catch (std::domain_error const &) {
        rejected = true;
    } catch (std::runtime_error const &) {
        rejected = true;
    }
    checks.require(rejected && !worker.lastFineSteps() && !worker.lastCellUpdates(),
        "failed step");
    compare(checks, worker, reference, store);
    auto const actual = worker.advance(0, dt);
    auto const expected = reference.advance(0, dt);
    checks.require(actual == expected && actual == dt, "step after rollback");
    compare(checks, worker, reference, store);

    std::size_t seams = 0;
    worker.visitNeighbors([&](auto a, auto b) {
        if (worker.owner(a.patch) != worker.owner(b.patch) &&
            worker.region(a.patch).level != worker.region(b.patch).level) ++seams;
    });
    bool const communicating = d::sites() > 1 && d::rank() < 2;
    checks.require(bool(seams) == communicating, "remote coarse-fine interface");
    checks.require(bool(worker.packets()) == communicating, "gas packets");
    checks.require(bool(traffic.gravityPackets) == communicating, "migration packets");
    auto const &line = light.get(7).partition;
    checks.require(line.packets == std::size_t(communicating), "one line packet per peer");
    std::printf("owner=%zu particles=%zu seams=%zu gas=%zu/%zu migration=%zu/%zu line=%zu/%zu\n",
        d::rank(), store.bodies.size(), seams, worker.payloadBytes(), worker.packets(),
        traffic.gravityBytes, traffic.gravityPackets, line.bytes, line.packets);
    d::resident = nullptr;
    light.close(7);
    gasSlot.close(5);
}

}    // namespace

int checkOwnership() {
    Checks checks;
    exercise(checks);
    return checks.errors;
}

HPX_PLAIN_ACTION(checkOwnership, checkOwnership_action);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        std::vector<hpx::future<int>> pending;
        for (auto const &peer : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkOwnership_action>(peer));
        int errors = checkOwnership();
        for (auto &result : pending) errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
