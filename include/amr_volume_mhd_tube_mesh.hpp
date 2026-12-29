// Fixed x slabs of an octree. The face normal belongs to the finer cell
// at a level change. A transverse face touching a refined slab uses both
// fine segments of its bounding edge (Balsara 2001, section V,
// https://arxiv.org/abs/astro-ph/0112150). No extra time interpolation.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_partition.hpp"
#include "mhd_volume.hpp"

namespace amr::volume_mhd_tube {

namespace ref = mhd::volume;
using ref::Shock;
using ref::State;
using Integral = std::array<double, 8>;
using Index = std::array<int, 3>;

struct Zone {
    State u{};
    // Positive faces. Slot 3 holds a fine low x-face adjacent to a
    // coarser left cell, or the prescribed low boundary field.
    std::array<double, 4> b{};
};

struct Layer {
    int x, n, start;
    int id(int j, int k) const { return start + (j % n) * n + k % n; }
};

struct Face {
    int left, right, axis, field;
    // Positive when the right cell is finer, negative when left is finer.
    int jump;
    double leftWeight() const { return jump > 0 ? .25 : 1.; }
    double rightWeight() const { return jump < 0 ? .25 : 1.; }
    int donor() const { return field == 3 ? right : left; }
};

struct Edge {
    int axis;
    // Positive indices refer to cell electric fields. Negative entries
    // encode one of the two tangential fluxes. An x cut needs just two.
    std::array<int, 8> terms{};
    int count = 0;
    void append(int id) { terms[count++] = id; }
    void flux(int f, int side) { append(-1 - 2 * f - side); }
};

struct Grid {
    int width, owned = 0;
    Shock kind;
    std::vector<Layer> layers;
    std::vector<int> owner, local;
    std::vector<Zone> cells;
    std::vector<Index> coords;
    std::vector<Integral> boundary, trialBoundary;
    std::vector<Index> tiles;
    int wall(Index q, bool high) const {
        int const b = getOptions().amr.blockSize;
        int const n = layers[q[0]].n / b;
        return (int(high) * n + q[1] / b) * n + q[2] / b;
    }
    std::size_t seams = 0, remoteSeams = 0;
    std::vector<Integral> initial;
    std::size_t remote = 0, mixed = 0, transverse = 0, retries = 0;
    std::size_t bytes = 0, packets = 0, planBytes = 0, planPackets = 0;
    double divMax = 0;

    explicit Grid(Shock kind, int width, bool refine);
    double advance(double remaining);
    ref::Point center(Index q) const {
        auto const& l = layers[q[0]];
        double const h = 1. / l.n;
        return {(l.x + .5) * h, (q[1] + .5) * h, (q[2] + .5) * h};
    }
    void releaseScratch();

private:
    friend struct Builder;
    friend struct FaceAudit;
    using Words = distributed::Words;
    Words send, receive;
    std::vector<Face> faces;
    std::vector<int> order;
    std::vector<Edge> edges;
    // Edges at high/low a, high/low b and optional second x-plane segments.
    std::vector<std::array<int, 6>> curl;
    std::vector<Zone> next;
    std::vector<std::array<double, 5>> change;
    std::vector<std::array<double, 2>> emf;
    std::vector<double> electric, divergence;
    void exchange();
    double fluxes();
    bool trial(double dt, double& div);
};

// The temporary index is geometric only. No remote solution is replicated.
// Build just the faces, surrounding edges and corner donors used on this site.
struct Builder {
    Grid& g;
    std::vector<int> plane, edgeId, faceId, slot;
    std::vector<unsigned> masks;
    std::vector<Index> location;
    int volume, surfaces;
    bool const periodic;

    // The x slabs are symmetric. Both ends have identical resolution.
    // Use the upper end as the unique seam, matching native face order.
    void wrap(Index& p, bool planeIndex) const {
        if (!periodic) return;
        if (planeIndex && !p[0]) p[0] = int(g.layers.size());
        if (!planeIndex && p[0] == int(g.layers.size())) p[0] = 0;
    }

    int side(int i) const {
        int const last = int(g.layers.size()) - 1;
        return std::max(g.layers[std::max(0, i - 1)].n, g.layers[std::min(i, last)].n);
    }
    int jump(int i) const {
        if (!i || i == int(g.layers.size())) return 0;
        return (g.layers[i].n - g.layers[i - 1].n) / g.width;
    }
    int planeId(Index p) const {
        int const n = side(p[0]);
        return plane[p[0]] + p[1] % n * n + p[2] % n;
    }
    int cell(Index p) const {
        wrap(p, false);
        return g.layers[p[0]].id(p[1], p[2]);
    }
    int index(int id) {
        if (slot[id] < 0) slot[id] = int(g.cells.size()), g.cells.emplace_back();
        return slot[id];
    }
    int face(int d, Index p) {
        wrap(p, !d);
        int& id = faceId[d ? surfaces + 2 * cell(p) + d - 1 : planeId(p)];
        if (id >= 0) return id;
        Index a = p, b = p;
        if (d) ++b[d];
        else --a[0];
        int const delta = d ? 0 : jump(p[0]);
        if (delta) {
            auto& coarse = delta > 0 ? a : b;
            coarse[1] /= 2;
            coarse[2] /= 2;
        }
        int const l = a[0] < 0 ? -1 : cell(a);
        int const r = !periodic && b[0] == int(g.layers.size()) ? -1 : cell(b);
        int const field = l < 0 || delta > 0 ? 3 : d;
        masks[field == 3 ? r : l] |= 1u << field;
        id = int(g.faces.size());
        g.faces.push_back({l < 0 ? -1 : index(l), r < 0 ? -1 : index(r), d, field, delta});
        location.push_back(p);
        return id;
    }

    // Gather the four cells and four faces in native scatter order,
    // including wraps. Gardiner & Stone (2005), eq. 49, alpha = 0,
    // https://arxiv.org/abs/astro-ph/0501557. At a resolution change
    // use the two neighboring fine x-fluxes on the planar interface.
    int edge(int e, Index p) {
        wrap(p, e != 0);
        int& id = edgeId[e ? volume + 2 * planeId(p) + e - 1 : cell(p)];
        if (id >= 0) return id;
        id = int(g.edges.size());
        Edge& out = g.edges.emplace_back();
        out.axis = e;
        if (e && ((!periodic && (!p[0] || p[0] == int(g.layers.size()))) || jump(p[0]))) {
            // Include the transverse corrections of Gardiner & Stone
            // (2005), eq. 40, on both sides of a sheet interface.
            // Inside a piecewise constant coarse cell they cancel.
            if (g.kind == Shock::sheet) {
                int const d = 3 - e;
                for (int side = 0; side < 2; ++side) {
                    auto q = p;
                    q[0] -= side;
                    if (g.layers[q[0]].n == g.width) {
                        if (!(q[d] % 2)) continue;
                        q[1] /= 2;
                        q[2] /= 2;
                    }
                    out.flux(face(d, q), 2 - e);
                    out.append(index(cell(q)));
                    ++q[d];
                    out.append(index(cell(q)));
                }
            }
            out.flux(face(0, p), e - 1);
            if (jump(p[0])) ++p[3 - e];
            out.flux(face(0, p), e - 1);
            return id;
        }
        if (e) --p[0];
        int const a = (e + 1) % 3, b = (e + 2) % 3;
        std::array<std::pair<int, int>, 4> sorted;
        for (int bits = 0; bits < 4; ++bits) {
            auto q = p;
            q[a] += bits & 1;
            q[b] += bits >> 1;
            sorted[bits] = {cell(q), bits};
        }
        std::sort(sorted.begin(), sorted.end());
        for (auto const& [global, bits] : sorted) {
            out.append(index(global));
            auto q = p;
            q[a] += bits & 1;
            q[b] += bits >> 1;
            for (int d = 0; d < 3; ++d) {
                if ((d == a && !(bits & 1)) || (d == b && !(bits & 2))) {
                    auto f = q;
                    if (!d) ++f[0];
                    out.flux(face(d, f), d == a);
                }
            }
        }
        return id;
    }

    void attach(Index p) {
        for (int d = 0; d < 3; ++d) {
            for (int high = 0; high < 2; ++high) {
                auto q = p;
                if (d) {
                    int const n = g.layers[p[0]].n;
                    q[d] = (q[d] + high + n - 1) % n;
                } else q[0] += high;
                if (!d && side(q[0]) != g.layers[p[0]].n) {
                    for (int j = 0; j < 2; ++j)
                        for (int k = 0; k < 2; ++k)
                            face(0, {q[0], 2 * q[1] + j, 2 * q[2] + k});
                } else face(d, q);
            }
        }
    }

    void stencil(int f) {
        int const d = g.faces[f].axis;
        auto const p = location[f];
        auto& t = g.curl[f];
        t[4] = t[5] = -1;
        for (int m = 0; m < 4; ++m) {
            int const shift = (d + 1 + m / 2) % 3;
            int const e = 3 - shift - d;
            auto q = p;
            if (shift == 0) {
                q[0] += 1 - m % 2;
                if (side(q[0]) != g.layers[p[0]].n) {
                    q[d] = 2 * q[d] + 1;
                    q[e] *= 2;
                    t[m] = edge(e, q);
                    ++q[e];
                    t[4 + m % 2] = edge(e, q);
                    continue;
                }
            } else if (m % 2) {
                int const n = d ? g.layers[p[0]].n : side(p[0]);
                q[shift] = (q[shift] + n - 1) % n;
            }
            t[m] = edge(e, q);
        }
    }

    explicit Builder(Grid& grid, bool refine) : g(grid), periodic(!ref::tube(grid.kind)) {
        int const w = g.width, block = getOptions().amr.blockSize;
        if (w < 4 || w > 32 || block < 2 || block % 2 || w % block || g.kind == Shock::rotor ||
            (g.kind == Shock::sheet && w % 4) || getOptions().amr.ratio != 2)
            throw std::invalid_argument("Invalid 3D MHD hierarchy");
        auto const split = [&](int x) {
            int const lo = x / block * block;
            auto const touches = [&](int cut) { return lo <= cut && cut <= lo + block; };
            return g.kind == Shock::sheet ? touches(w / 4) || touches(3 * w / 4) : touches(w / 2);
        };
        std::vector<std::vector<PointD<3>>> tags(refine);
        if (refine) {
            for (int i = 0; i < w; i += block) {
                if (!split(i)) continue;
                for (int j = 0; j < w; j += block)
                    for (int k = 0; k < w; k += block)
                        tags[0].push_back({i, j, k});
            }
        }
        auto const boxes = makeLayout<3>(w, std::move(tags), LayoutMode::octree, block,
            Topology<3>{{!periodic, false, false}});
        auto const owners = distributed::partition(boxes, int(refine), distributed::sites(), false);
        std::array<std::vector<int>, 2> column;
        for (int l = 0; l < 2; ++l) column[l].resize(w << l, -1);
        volume = 0;
        for (int x = 0; x < w; ++x) {
            int const l = refine && split(x);
            for (int j = x << l; j < ((x + 1) << l); ++j) {
                column[l][j] = int(g.layers.size());
                g.layers.push_back({j, w << l, volume});
                volume += (w << l) * (w << l);
            }
        }
        g.owner.resize(volume, -1);
        for (int p = 0; p < int(boxes.size()); ++p) {
            auto const& [level, box] = boxes[p];
            g.tiles.push_back({column[level][box.lowerBound(0)], box.lowerBound(1), box.lowerBound(2)});
            forEach(box, [&](auto const& q) {
                int const i = column[level][q[0]];
                if (i < 0) throw std::logic_error("MHD tube slab mismatch");
                g.owner[g.layers[i].id(q[1], q[2])] = int(owners[p]);
            });
        }
        surfaces = 0;
        for (int i = 0; i <= int(g.layers.size()); ++i) {
            plane.push_back(surfaces);
            surfaces += side(i) * side(i);
        }
        edgeId.resize(volume + 2 * surfaces, -1);
        faceId.resize(surfaces + 2 * volume, -1);
        slot.resize(volume, -1);
        masks.resize(volume);
        for (int i = 0; i < int(g.layers.size()); ++i) {
            auto const& l = g.layers[i];
            for (int j = 0; j < l.n; ++j)
                for (int k = 0; k < l.n; ++k) {
                    int const id = l.id(j, k);
                    if (g.owner[id] < 0) throw std::logic_error("MHD tube hole");
                    if (g.owner[id] != int(distributed::rank())) continue;
                    slot[id] = g.owned++;
                    g.local.push_back(id);
                    g.coords.push_back({i, j, k});
                }
        }
        int const ends = periodic ? 0 : g.layers.front().n / block;
        g.boundary.resize(2 * ends * ends);
        g.trialBoundary.resize(g.boundary.size());
        g.cells.resize(g.owned);
        for (auto const& p : g.coords) attach(p);
        g.curl.resize(g.faces.size());
        for (int f = 0; f < int(g.curl.size()); ++f) {
            auto const face = g.faces[f];
            bool const seam = periodic && !face.axis && location[f][0] == int(g.layers.size());
            if (seam && face.left < g.owned) ++g.seams;
            if (face.left >= 0 && face.left < g.owned && face.right >= g.owned) {
                g.remoteSeams += seam;
                ++g.remote;
                g.mixed += face.jump != 0;
                g.transverse += face.axis != 0;
            }
            stencil(f);
        }
        // Cell ID, then lower inlet before x, y, z. Subface order follows
        // the fine grid, independent of the owning locality.
        auto const key = [&](int id) {
            auto const& f = g.faces[id];
            auto p = location[id];
            if (!f.axis && p[0]) {
                --p[0];
                if (f.jump > 0) p[1] /= 2, p[2] /= 2;
            }
            return std::pair{4 * cell(p) + (f.left < 0 ? 0 : f.axis + 1), location[id]};
        };
        for (int f = 0; f < int(g.faces.size()); ++f) g.order.push_back(f);
        std::sort(g.order.begin(), g.order.end(), [&](int x, int y) { return key(x) < key(y); });
        g.receive.resize(distributed::sites());
        for (int id = 0; id < volume; ++id)
            if (slot[id] >= g.owned)
                g.receive[g.owner[id]].push_back((id << 4) | masks[id]);
    }

    // Only exchange the stencil once. Transfer the eight conserved
    // components and just the staggered components used by each peer.
    void requests() {
        for (auto const& row : g.receive) {
            g.planBytes += row.size() * sizeof(std::uint32_t);
            g.planPackets += !row.empty();
        }
        g.send = distributed::exchangeWords(std::move(g.receive));
        g.receive.clear();
        g.receive.resize(distributed::sites());
        for (int id = 0; id < volume; ++id)
            if (slot[id] >= g.owned)
                g.receive[g.owner[id]].push_back((slot[id] << 4) | masks[id]);
        for (auto& row : g.send) {
            for (auto& word : row) {
                int const p = slot.at(word >> 4);
                if (p < 0 || p >= g.owned) throw std::logic_error("Wrong MHD donor");
                word = (p << 4) | (word & 15);
            }
        }
    }
};

}    // namespace amr::volume_mhd_tube
