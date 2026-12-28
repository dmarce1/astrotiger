// Private, synchronized W8 sheet census. All levels participate in every
// RHS. A shared interface is solved once by the left patch's owner.
#pragma once

#include <array>
#include <cstddef>
#include <cstdio>
#include <stdexcept>

#include "amr_mhd_stage.hpp"

namespace sheet_stage {

struct Share {
    size_t cells = 0, interior = 0, faces = 0, edges = 0, mixed = 0, crossMixed = 0;
};

struct Work {
    std::array<Share, 2> share{};
    amr::distributed::MagneticTraffic before{};

    void plan(Grid const &grid, auto const &owners, auto const &interfaces, auto const &edges) {
        if (owners.size() != grid.size())
            throw std::runtime_error("incomplete sheet owner map");
        for (size_t p = 0; p < grid.size(); ++p) {
            auto const &box = grid.region(p).box;
            auto &part = share.at(owners[p]);
            part.cells += box.volume();
            for (int d = 0; d < 3; ++d)
                part.interior += box.volume() - box.volume() / box.span(d);
        }
        for (auto const &f : interfaces)
            ++share[owners[f.left.patch]].faces;
        // Count a split line once. Use the first coarsest quadrant, just
        // as synchronizeElectric does when every level is active.
        for (size_t end = 0; end < edges.size();) {
            auto const patch = edges[end].cell.patch;
            auto const origin = owners[patch];
            auto peer = origin;
            int const level = grid.region(patch).level;
            int lowest = level;
            bool mixed = false, cross = false;
            for (int q = 0; q < 4;) {
                auto const &e = edges.at(end++);
                int const p = e.cell.patch, l = grid.region(p).level;
                mixed |= l != level;
                cross |= owners[p] != origin;
                if (l < lowest) {
                    lowest = l;
                    peer = owners[p];
                }
                q += e.completesQuadrant();
            }
            auto &part = share[peer];
            ++part.edges;
            part.mixed += mixed;
            part.crossMixed += mixed && cross;
        }
        for (size_t id = 0; id < share.size(); ++id) {
            auto const &s = share[id];
            std::fprintf(stderr, "Share site=%zu cells=%zu interior=%zu faces=%zu edges=%zu "
                "mixed=%zu cross=%zu\n", id, s.cells, s.interior, s.faces, s.edges,
                s.mixed, s.crossMixed);
        }
    }

    // Report deltas from the actual solver counters, including failed
    // attempts. An early veto can leave an incomplete RHS. Never charge
    // such a stage the full cost simply because it was attempted.
    void record(char event, amr::distributed::MagneticTraffic const &now) {
        auto const &peer = share[1];
        bool const complete = now.cells - before.cells == peer.cells &&
            now.faces - before.faces == peer.faces &&
            (now.interiorEdges - before.interiorEdges) +
                (now.boundaryEdges - before.boundaryEdges) == peer.edges &&
            now.mixedEdges - before.mixedEdges == peer.mixed &&
            now.crossMixedEdges - before.crossMixedEdges == peer.crossMixed &&
            now.buffers - before.buffers == 4 && now.edgeBuffers - before.edgeBuffers == 2;
        std::fprintf(stderr, "Work stage=%c complete=%d bytes=%zu buffers=%zu edge_bytes=%zu "
            "edge_buffers=%zu cells=%zu faces=%zu donors=%zu plans=%zu fused=%zu "
            "boundary=%zu mixed=%zu cross=%zu\n", event, int(complete),
            now.bytes - before.bytes, now.buffers - before.buffers,
            now.edgeBytes - before.edgeBytes, now.edgeBuffers - before.edgeBuffers,
            now.cells - before.cells, now.faces - before.faces, now.donors - before.donors,
            now.plans - before.plans, now.interiorEdges - before.interiorEdges,
            now.boundaryEdges - before.boundaryEdges, now.mixedEdges - before.mixedEdges,
            now.crossMixedEdges - before.crossMixedEdges);
        before = now;
    }
};

}    // namespace sheet_stage
