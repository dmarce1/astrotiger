// Match each incidence of a shared edge to its serial counterpart. A
// matching cell mean alone cannot establish flux or EMF agreement.
// Stone et al. (2020), Fig. 4, https://doi.org/10.3847/1538-4365/ab929b
// Miniati & Martin (2011), https://arxiv.org/abs/1103.1878
#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <future>
#include <optional>
#include <stdexcept>
#include <vector>

#include "amr_volume_mhd_tube_mesh.hpp"

namespace amr::volume_mhd_tube {

struct FaceAudit {
    Grid& local;
    Grid& serial;
    // Maps for halo cells and edges only. Owned cells already have global IDs.
    std::vector<int> ghost, edge;
    int subfaces = 0, seams = 0, split = 0;
    int poison = -1, field = -1;

    FaceAudit(Grid& grid, Grid& reference) : local(grid), serial(reference) {}

    static void expect(bool ok, char const* what) {
        if (!ok) throw std::runtime_error(what);
    }

    // Finish local checks before voting, including exceptions from the
    // serial solve. No owner may start another halo after a failed check.
    static void vote(Shock kind, char const* stage, auto const& check, int step = 0) {
        bool failed = false;
        try {
            check();
        } catch (std::exception const& e) {
            std::fprintf(stderr, "CT kind=%d rank=%zu stage=%s step=%d: %s\n",
                int(kind), distributed::rank(), stage, step, e.what());
            failed = true;
        }
        if (distributed::maximum({0, 0, 0, double(failed)})[3])
            throw std::runtime_error("Staggered CT regression failed");
    }

    // amr_collectives.hpp specifies one site outside HPX. The caller waits
    // for this local reference, which never participates in owner traffic.
    static void offline(auto const& run) {
        std::async(std::launch::async, [&] {
            expect(distributed::sites() == 1, "reference is not serial");
            run();
        }).get();
    }

    static void equal(double actual, double expected, char const* quantity, int id, int slot) {
        if (std::isfinite(actual) && std::bit_cast<std::uint64_t>(actual) ==
                std::bit_cast<std::uint64_t>(expected)) return;
        std::fprintf(stderr, "First CT difference %s global=%d slot=%d got=%a expected=%a\n",
            quantity, id, slot, actual, expected);
        throw std::runtime_error("bitwise mismatch");
    }

    static void bind(int& id, int reference) {
        if (id < 0) id = reference;
        expect(id == reference, "inconsistent global CT index");
    }

    void cell(int p, int id) {
        if (p < 0 || id < 0) expect(p == id, "physical boundary mismatch");
        else if (p < local.owned) expect(local.local[p] == id, "wrong incident cell");
        else bind(ghost.at(p - local.owned), id);
    }

    // Filter the globally sorted serial faces to either incident owner.
    // Even a coarse-only owner must see the four distinct fine faces and
    // the two fine segments of each split transverse edge.
    void map() {
        int const rank = int(distributed::rank());
        bool const one = distributed::sites() == 1;
        auto const mine = [&](int p) {
            return p >= 0 && local.owner.at(p) == rank;
        };
        ghost.assign(local.cells.size() - local.owned, -1);
        edge.assign(local.electric.size(), -1);
        expect(serial.owned == int(local.owner.size()), "wrong serial partition");
        int const w = local.width;
        int const jumps = local.kind == Shock::sheet ? 4 : 2; // W12 B2
        // Per positive jump, four fine faces replace each coarse face.
        // Each x-plane carries two transverse edges per normal face.
        int const planes = (ref::tube(local.kind) ? 1 : 0) + 3 * jumps / 2;
        int const faces = 3 * serial.owned + planes * w * w;
        expect(int(serial.curl.size()) == faces, "incomplete serial face set");
        expect(int(serial.electric.size()) == faces + planes * w * w, "incomplete serial edges");
        auto it = local.order.begin();
        auto const incident = [&] {
            while (it != local.order.end() && *it >= int(local.curl.size())) ++it;
            return it != local.order.end();
        };
        for (int id : serial.order) {
            auto const& b = serial.faces[id];
            if (b.jump) {
                ++subfaces;
                if (poison < 0 && (one || local.owner[b.left] != local.owner[b.right])) {
                    poison = b.donor();
                    field = b.field;
                }
            }
            if (!b.axis && b.left >= 0 && b.right >= 0 && b.left > b.right) ++seams;
            auto const& t = serial.curl[id];
            split += (t[4] >= 0) + (t[5] >= 0);
            if (!mine(b.left) && !mine(b.right)) continue;
            expect(incident(), "missing incident face");
            int const f = *it++;
            auto const& a = local.faces[f];
            expect(a.axis == b.axis && a.field == b.field && a.jump == b.jump, "wrong face");
            cell(a.left, b.left);
            cell(a.right, b.right);
            for (int j = 0; j < 6; ++j) {
                int const e = local.curl[f][j];
                if (e < 0 || t[j] < 0) expect(e == t[j] && j >= 4, "missing edge segment");
                else {
                    expect(local.edges.at(e).axis == serial.edges.at(t[j]).axis, "wrong edge axis");
                    bind(edge.at(e), t[j]);
                }
            }
        }
        expect(!incident() && std::find(edge.begin(), edge.end(), -1) == edge.end(), "extra face or edge");
        expect(subfaces == 4 * jumps * w * w && split == 2 * jumps * w * w, "incomplete split interface");
        expect(seams == (ref::tube(local.kind) ? 0 : w * w), "missing periodic seam");
        expect(poison >= 0, "no shared coarse/fine face for rejection");
    }

    // After advance(), halo faces still contain the inputs to its
    // flux solve. Compare them before the matching serial step. Do not
    // refresh them and accidentally mask a stale or misrouted trace.
    void inputs() const {
        for (std::size_t id = 0; id < local.curl.size(); ++id) {
            auto const& f = local.faces[id];
            int const p = f.donor();
            if (p < local.owned) continue;
            int const q = ghost.at(p - local.owned);
            equal(local.cells[p].b[f.field], serial.cells.at(q).b[f.field], "halo B", q, f.field);
        }
    }

    void fields(bool includeEdges = true) const {
        for (int p = 0; p < local.owned; ++p) {
            int const id = local.local[p];
            auto const& c = local.cells[p];
            auto const& r = serial.cells[id];
            auto const q = local.coords[p];
            int const i = q[0];
            auto const& layer = local.layers[i];
            bool const low = i ? layer.n > local.layers[i - 1].n : ref::tube(local.kind);
            for (int d = 0; d < 3 + int(low); ++d) equal(c.b[d], r.b[d], "B", id, d);
            for (int k = 0; k < 9; ++k) equal(c.u[k], r.u[k], "U", id, k);
        }
        equal(local.divMax, serial.divMax, "divB", -1, -1);
        if (!includeEdges) return;
        for (std::size_t e = 0; e < edge.size(); ++e)
            equal(local.electric[e], serial.electric.at(edge[e]), "EMF", edge[e], local.edges[e].axis);
    }

    // Slot 0 on the coarse side of a positive jump stores the area mean.
    // Slot 3 on each fine neighbour is the authoritative low face. The
    // opposite jump stores only the four high faces on the fine side.
    void restriction() const {
        for (int p = 0; p < local.owned; ++p) {
            auto const q = local.coords[p];
            int const i = q[0];
            if (i + 1 == int(local.layers.size())) continue;
            auto const& next = local.layers[i + 1];
            if (next.n <= local.layers[i].n) continue;
            double mean = 0;
            for (int j = 0; j < 2; ++j)
                for (int k = 0; k < 2; ++k)
                    mean += .25 * serial.cells[next.id(2 * q[1] + j, 2 * q[2] + k)].b[3];
            equal(local.cells[p].b[0], mean, "restricted B", local.local[p], 0);
        }
    }

    // Make a single fine subface inadmissible on one owner. Neither
    // volume means nor the other subfaces are modified by the injection.
    void reject(Grid& g, int p) const {
        if (p >= 0) g.cells[p].b[field] = 100.;
        bool rejected = false;
        try {
            g.advance(1.e-9);
        } catch (std::runtime_error const&) {
            rejected = true;
        }
        expect(rejected && g.retries == 12, "missing collective CT rejection");
    }

    void veto() {
        auto const it = std::lower_bound(local.local.begin(), local.local.end(), poison);
        int const p = it != local.local.end() && *it == poison ? int(it - local.local.begin()) : -1;
        double const saved = serial.cells[poison].b[field];
        vote(local.kind, "veto", [&] {
            reject(local, p);
            offline([&] { reject(serial, poison); });
            inputs();
            fields();
            equal(serial.cells[poison].b[field], 100., "veto B", poison, field);
            if (p >= 0) local.cells[p].b[field] = saved;
            // Rebuild a clean serial reference. A shared rollback bug in
            // both runs must not escape detection on the repaired step.
            serial.releaseScratch();
            offline([&] { serial = Grid(local.kind, local.width, true); });
            fields(false);
        });
        double const dt = local.advance(1.e-4);
        vote(local.kind, "repair", [&] {
            inputs();
            offline([&] { equal(dt, serial.advance(1.e-4), "retry dt", -1, -1); });
            expect(dt == 1.e-4 && local.retries == 12, "retry after repair");
            fields();
            restriction();
        });
    }

    int endpoint(double end) const {
        int step = 0;
        double t = 0;
        while (t < end) {
            double const stop = local.kind == Shock::sheet ? std::min(end, std::floor(t) + 1.) : end;
            double const remaining = stop - t;
            double const dt = local.advance(remaining);
            ++step;
            vote(local.kind, "accepted", [&] {
                expect(t + dt > t, "CT step stalled");
                inputs();
                offline([&] { equal(dt, serial.advance(remaining), "dt", step, -1); });
                expect(!local.retries && !serial.retries, "unexpected CT retry");
                fields();
                restriction();
            }, step);
            t = dt == remaining ? stop : t + dt;
        }
        return step;
    }

    static void run(Shock kind, double end) {
        Grid g(kind, 12, true);
        std::optional<Grid> reference;
        vote(kind, "serial", [&] {
            offline([&] { reference.emplace(kind, g.width, true); });
        });
        FaceAudit audit(g, *reference);
        vote(kind, "initial", [&] {
            audit.map();
            audit.fields();
            audit.restriction();
        });
        int const steps = end == 0 ? 0 : audit.endpoint(end);
        if (end == 0) audit.veto();
        if (!distributed::rank())
            std::printf("PASS staggered kind=%d t=%g steps=%d faces=%zu CF=%d seam=%d edges=%zu split=%d "
                "owner0_halo_bytes=%zu owner0_halo_buffers=%zu\n",
                int(kind), end, steps, reference->curl.size(), audit.subfaces, audit.seams,
                reference->electric.size(), audit.split, g.bytes, g.packets);
    }
};

}    // namespace amr::volume_mhd_tube
