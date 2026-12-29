// Test-only, same-host cold restart at an accepted, synchronized CT step.
// As in AMReX's restart tutorial, separate global mesh keys from ownership.
// https://amrex-codes.github.io/amrex/tutorials_html/GuidedTutorials.html
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_volume_mhd_faces.hpp"

namespace amr::volume_mhd_tube::restart {

using Word = std::uint64_t;
using Header = std::array<Word, 16>;
using Cell = std::array<Word, 14>;
using Wall = std::array<Word, 9>;
using Path = std::filesystem::path;
static_assert(sizeof(double) == sizeof(Word));

inline constexpr int firstCut = 3, secondCut = 9;

struct Clock {
    double time = 0;
    int steps = 0;
};

inline Word bits(double value) { return std::bit_cast<Word>(value); }
inline double real(Word value) { return std::bit_cast<double>(value); }

// A record check for accidental damage, including a record at the wrong
// mesh index. The last word holds the check itself.
inline Word check(auto const& record, Word seed) {
    for (std::size_t i = 0; i + 1 < record.size(); ++i)
        seed = (seed ^ record[i]) * 1099511628211ULL;
    return seed;
}

inline Header header(Grid const& g, Clock clock, double end) {
    Header h{0x4f43544354303031ULL, 1, Word(g.kind), Word(g.width), 2, 2, 2,
        g.owner.size(), g.boundary.size(), bits(getOptions().hydro.gamma),
        bits(clock.time), Word(clock.steps), g.retries, bits(g.divMax), bits(end)};
    h.back() = check(h, 0);
    return h;
}

inline std::size_t wallOffset(Grid const& g) {
    return sizeof(Header) + g.owner.size() * sizeof(Cell);
}

inline std::size_t length(Grid const& g) {
    return wallOffset(g) + g.boundary.size() * sizeof(Wall);
}

// One writer for each open boundary tile. The other owners also have
// these slots in their local vectors, but only the tile owner's is active.
inline void walls(Grid const& g, auto const& fn) {
    if (g.boundary.empty()) return;
    for (auto const& q : g.tiles) {
        auto const& layer = g.layers[q[0]];
        if (layer.x != 0 && layer.x + getOptions().amr.blockSize != layer.n) continue;
        if (g.owner[layer.id(q[1], q[2])] == int(distributed::rank()))
            fn(g.wall(q, layer.x != 0));
    }
}

// Keep adjacent global IDs in the same buffered run. No rank gathers
// the mesh, and the file contains neither ghost cells nor transient EMFs.
inline void write(Grid const& g, Clock clock, double end, Path const& path) {
    Path const temp = path.string() + ".part";
    auto const h = header(g, clock, end);
    FaceAudit::vote(g.kind, "header", [&] {
        if (distributed::rank()) return;
        std::ofstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(temp, std::ios::binary | std::ios::trunc);
        out.write(reinterpret_cast<char const*>(h.data()), sizeof(h));
        out.close();
    });
    FaceAudit::vote(g.kind, "payload", [&] {
        std::fstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(temp, std::ios::in | std::ios::out | std::ios::binary);
        for (int p = 0; p < g.owned; ++p) {
            int const id = g.local[p];
            if (!p || id != g.local[p - 1] + 1) out.seekp(sizeof(h) + id * sizeof(Cell));
            Cell row{};
            for (int f = 0; f < 9; ++f) row[f] = bits(g.cells[p].u[f]);
            for (int f = 0; f < 4; ++f) row[9 + f] = bits(g.cells[p].b[f]);
            row.back() = check(row, h.back() ^ id);
            out.write(reinterpret_cast<char const*>(row.data()), sizeof(row));
        }
        walls(g, [&](int i) {
            Wall row{};
            for (int f = 0; f < 8; ++f) row[f] = bits(g.boundary[i][f]);
            row.back() = check(row, h.back() ^ ~Word(i));
            out.seekp(wallOffset(g) + i * sizeof(row));
            out.write(reinterpret_cast<char const*>(row.data()), sizeof(row));
        });
        out.close();
    });
    FaceAudit::vote(g.kind, "publish", [&] {
        if (distributed::rank()) return;
        FaceAudit::expect(std::filesystem::file_size(temp) == length(g), "checkpoint length");
        std::filesystem::rename(temp, path);
    });
}

// Decode into owned-only staging. A failed read on any one locality must
// leave the live grid, accumulated wall integrals and clock untouched.
inline bool restore(Grid& g, Clock& clock, double end, Path const& path,
    int cut, int damage = -1, int slot = 0, int* detector = nullptr, bool* failedHere = nullptr) {
    std::vector<Zone> cells;
    std::vector<Integral> boundary;
    Header h{};
    bool invalid = false;
    try {
        std::ifstream in;
        in.exceptions(std::ios::badbit | std::ios::failbit);
        in.open(path, std::ios::binary);
        in.read(reinterpret_cast<char*>(h.data()), sizeof(h));
        auto const expected = header(g, {}, end);
        invalid = !std::equal(h.begin(), h.begin() + 10, expected.begin()) ||
            h[14] != expected[14] || h.back() != check(h, 0) ||
            !(real(h[10]) > 0 && real(h[10]) < end) || h[11] != Word(cut) || h[12] != 0 ||
            !(real(h[13]) >= 0 && real(h[13]) < 1.e-9 * g.width) ||
            std::filesystem::file_size(path) != length(g);
        if (!invalid) {
            cells.resize(g.owned);
            boundary.resize(g.boundary.size());
            for (int p = 0; p < g.owned; ++p) {
                int const id = g.local[p];
                if (!p || id != g.local[p - 1] + 1) in.seekg(sizeof(h) + id * sizeof(Cell));
                Cell row{};
                in.read(reinterpret_cast<char*>(row.data()), sizeof(row));
                // Exercise a single-owner read fault before the vote.
                if (id == damage) row[9 + slot] ^= 1;
                auto& c = cells[p];
                for (int f = 0; f < 9; ++f) c.u[f] = real(row[f]);
                for (int f = 0; f < 4; ++f) c.b[f] = real(row[9 + f]);
                invalid |= row.back() != check(row, h.back() ^ id) || c.u[8] != 0 ||
                    !std::all_of(row.begin(), row.end() - 1, [](Word x) { return std::isfinite(real(x)); }) ||
                    !c.u.sanityCheck();
            }
            walls(g, [&](int i) {
                Wall row{};
                in.seekg(wallOffset(g) + i * sizeof(row));
                in.read(reinterpret_cast<char*>(row.data()), sizeof(row));
                invalid |= row.back() != check(row, h.back() ^ ~Word(i));
                for (int f = 0; f < 8; ++f) {
                    boundary[i][f] = real(row[f]);
                    invalid |= !std::isfinite(boundary[i][f]);
                }
            });
        }
    } catch (std::exception const&) {
        invalid = true;
    }
    // A global identity or length mismatch must be visible to each
    // reader. An owned record fault is visible only on its own site.
    if (failedHere) *failedHere = invalid;
    // Use spare lanes of the existing vote to identify a single failing
    // reader. A header failure on every site must not pass as a face fault.
    auto const rank = distributed::rank();
    auto const sites = distributed::sites();
    auto const bad = distributed::maximum({invalid ? double(rank + 1) : 0.,
        invalid ? double(sites - rank) : 0., 0, 0});
    if (bad[0]) {
        if (detector && bad[0] + bad[1] == double(sites + 1)) *detector = int(bad[0]) - 1;
        return false;
    }
    std::copy(cells.begin(), cells.end(), g.cells.begin());
    g.boundary.swap(boundary);
    clock = {real(h[10]), int(h[11])};
    g.retries = h[12];
    g.divMax = real(h[13]);
    return true;
}

}    // namespace amr::volume_mhd_tube::restart
