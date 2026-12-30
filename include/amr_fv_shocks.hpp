// FV shock flags for compact interface halos and coarse-fine subfaces.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "amr_distribution.hpp"
#include "fv_shocks.hpp"

namespace amr {

template <int D>
class PatchShocks : public FVShocks {
public:
    // The block interiors need only local means, independent of halo arrival.
    void interiors(std::size_t count, std::vector<PatchBox<D>> const &layout,
        distributed::Partition<D> const *part, auto const &key, auto const &read) {
        reset(count);
        for (int p = 0; p < int(layout.size()); ++p) {
            if (part && !part->owns(p)) continue;
            auto const &box = layout[p].box;
            auto const stride = box.strides();
            for (int d = 0; d < D; ++d)
                scan(key(Cell{p, 0}), box.volume(), d, box.span(d), stride[d], false,
                    [&](std::size_t i) -> decltype(auto) { return read(Cell{p, int(i)}); });
        }
    }

    // A coarse mean sees every touching fine mean, before the slope
    // stencil averages or limits any of them. A compact remote halo
    // lacks the other faces of its donor. Send the missing transverse
    // bits in common plan order, with zero tails omitted. All owners,
    // including empty and rejected ones, join the same HPX collective.
    void interfaces(std::vector<Interface> const &faces, distributed::Partition<D> *part,
        auto const &key, auto const &read, bool rejected = false, bool skipEqual = false) {
        if (!rejected) {
            for (auto const &[a, b, axis, half] : faces) {
                if (strongTransverseShock(read(a), read(b), axis)) {
                    mark(key(a), 1u << axis);
                    mark(key(b), 1u << axis);
                }
            }
        }
        if (!part || distributed::sites() == 1) return;

        std::size_t constexpr perWord = 32 / D;
        std::uint32_t constexpr mask = (1u << D) - 1;
        distributed::Words send(distributed::sites());
        std::vector<std::size_t> cursor(send.size());
        auto const remote = [&](auto const &visit) {
            for (auto const &[a, b, axis, half] : faces) {
                bool const local = part->owns(a.patch);
                if (local == part->owns(b.patch)) continue;
                auto const other = local ? b : a;
                auto const peer = part->owner(other.patch);
                auto const k = cursor[peer]++;
                visit(local ? a : b, other, axis, peer, k / perWord, D * (k % perWord));
            }
        };
        if (!rejected) {
            remote([&](Cell own, Cell ghost, int axis, std::size_t peer, std::size_t word, int shift) {
                unsigned const bits = normals(key(own)) & ~(1u << axis);
                if (!bits || (skipEqual && read(own) == read(ghost))) return;
                auto &packet = send[peer];
                if (word >= packet.size()) packet.resize(word + 1);
                packet[word] |= bits << shift;
            });
        }
        for (auto const &packet : send) {
            part->packets += !packet.empty();
            part->bytes += packet.size() * sizeof(std::uint32_t);
        }
        auto const incoming = distributed::exchangeWords(std::move(send));
        if (rejected) return;
        std::fill(cursor.begin(), cursor.end(), 0);
        remote([&](Cell, Cell ghost, int, std::size_t peer, std::size_t word, int shift) {
            auto const &packet = incoming[peer];
            if (word >= packet.size()) return;
            unsigned const bits = (packet[word] >> shift) & mask;
            if (bits) mark(key(ghost), bits);
        });
    }
};

// The planar and corner drivers keep separate vectors per patch.
template <int D>
class FieldShocks : public PatchShocks<D> {
    std::vector<std::size_t> offset_;
    std::size_t index(Cell c) const { return offset_[c.patch] + c.index; }

public:
    void detect(auto &mesh, auto const &field) {
        offset_.resize(field.size());
        std::size_t count = 0;
        for (std::size_t p = 0; p < field.size(); ++p) {
            offset_[p] = count;
            count += field[p].size();
        }
        auto const key = [&](Cell c) { return index(c); };
        auto const read = [&](Cell c) -> auto const & { return field[c.patch][c.index]; };
        this->interiors(count, mesh.layout, &mesh.part, key, read);
        this->interfaces(mesh.plan.interfaces, &mesh.part, key, read);
    }

    bool face(Cell a, Cell b, int axis) const {
        return !offset_.empty() && PatchShocks<D>::face(index(a), index(b), axis);
    }
};

}    // namespace amr
