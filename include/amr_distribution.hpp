// Patch ownership and sparse boundary storage for one interval between
// synchronization events. The console owns regridding and checkpoint I/O.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_exchange.hpp"
#include "amr_profile.hpp"

namespace amr::distributed {

template <int D>
class Partition {
    using Layout = std::vector<PatchBox<D>>;
    using Key = std::uint64_t;
    static Key key(Cell cell) {
        // Padded cell indices fit in signed int. Keep the low bit for
        // whether this donor is used by a coarse/fine prediction.
        return (Key(cell.patch) << 32) | (unsigned(cell.index) << 1);
    }
    static Cell decode(Key k) {
        return {int(k >> 32), int((k >> 1) & 0x7fffffffu)};
    }

    size_t rank_;
    std::vector<size_t> owner_;
    std::vector<int> ghosts_;
    // Only rotating meshes need the original flattened index for face motion.
    std::vector<size_t> offsets_;
    std::vector<int> indices_;
    struct Donor {
        Cell cell;
        bool mixed;
    };
    std::vector<std::vector<Donor>> exports_, imports_;

public:
    size_t bytes = 0;
    size_t packets = 0;

    size_t owner(size_t p) const {
        return owner_[p];
    }

    bool owns(size_t p) const {
        return owner_[p] == rank_;
    }

    int ghostCount(size_t p) const {
        return ghosts_[p];
    }

    // A device batch deduplicates these across peers before fetching traces.
    void forEachExport(auto const &visit) const {
        for (auto const &peer : exports_)
            for (auto const &donor : peer)
                visit(donor.cell);
    }

    int donorIndex(Cell c) const {
        return indices_[offsets_[c.patch] + c.index];
    }

    Partition(Layout const &layout, ExchangePlanD<D> &plan, std::vector<size_t> owners,
        bool keepCoordinates = false)
      : rank_(rank()), owner_(std::move(owners)), ghosts_(layout.size()),
        exports_(sites()), imports_(sites()) {
        profile::ownership(layout, owner_, rank_);
        // Each rank derives the same peer ordering from the exchange plan.
        // Deduplicate repeated edges and corner donors before assigning
        // compact slots. Cell coordinates never travel with stage messages.
        std::vector<std::vector<Key>> send(sites()), receive(sites());
        if (keepCoordinates) {
            offsets_.resize(layout.size());
        }
        auto const need = [&](size_t dest, Cell src) {
            Key const donor = key(src) | (layout[dest].level != layout[src.patch].level);
            if (owns(dest) && !owns(src.patch)) {
                receive[owner_[src.patch]].push_back(donor);
            } else if (!owns(dest) && owns(src.patch)) {
                send[owner_[dest]].push_back(donor);
            }
        };
        auto visitGhosts = [&](auto const &visit) {
            for (size_t p = 0; p < plan.halos.size(); ++p) {
                auto group = [&](auto &list) {
                    for (auto &g : list) {
                        for (int i = 0; i < g.count; ++i) {
                            visit(p, g.donors[i]);
                        }
                    }
                };
                for (auto &side : plan.halos[p].faces) {
                    group(side);
                }
                group(plan.halos[p].corners);
            }
        };
        visitGhosts(need);
        std::erase_if(plan.interfaces, [&](Interface const &face) {
            return !owns(face.left.patch) && !owns(face.right.patch);
        });
        for (auto const &face : plan.interfaces) {
            need(face.left.patch, face.right);
            need(face.right.patch, face.left);
        }
        auto unique = [](auto &keys) {
            std::sort(keys.begin(), keys.end());
            // Keep the flagged copy when a peer needs both types of trace.
            size_t count = 0;
            for (auto k : keys) {
                if (count && keys[count - 1] / 2 == k / 2) {
                    --count;
                }
                keys[count++] = k;
            }
            keys.resize(count);
        };
        for (size_t peer = 0; peer < send.size(); ++peer) {
            unique(send[peer]);
            unique(receive[peer]);
            for (auto k : send[peer]) {
                exports_[peer].push_back({decode(k), bool(k & 1)});
            }
            for (auto k : receive[peer]) {
                auto const [p, index] = decode(k);
                if (keepCoordinates) {
                    // Sorted by patch, then index. Exactly one peer owns p.
                    if (!ghosts_[p]) {
                        offsets_[p] = indices_.size();
                    }
                    indices_.push_back(index);
                }
                imports_[peer].push_back({{p, ghosts_[p]++}, bool(k & 1)});
            }
        }
        auto const remap = [&](size_t dest, Cell &src) {
            if (owns(dest) && !owns(src.patch)) {
                size_t const peer = owner_[src.patch];
                auto const &keys = receive[peer];
                size_t const pos = std::lower_bound(keys.begin(), keys.end(), key(src)) - keys.begin();
                src = imports_[peer][pos].cell;
            }
        };
        visitGhosts(remap);
        for (auto &face : plan.interfaces) {
            remap(face.left.patch, face.right);
            remap(face.right.patch, face.left);
        }
        for (size_t p = 0; p < plan.halos.size(); ++p) {
            if (!owns(p)) {
                plan.halos[p] = {};
            }
        }
    }

    template <typename Visit>
    void halos(int start, Layout const &layout, size_t modes, size_t increments, Visit const &visit,
        InteriorWork const *during = nullptr, int lastLevel = -1) {
        std::vector<std::vector<double>> data(exports_.size());
        // A reconstructed parent supplies only the immediately finer stencil.
        auto const active = [&](Cell c) {
            int const level = layout[c.patch].level;
            return level >= start && (lastLevel < 0 || level <= lastLevel);
        };
        auto const length = [&](auto const &donors) {
            if (start <= 0 && lastLevel < 0 && !increments) {
                return modes * donors.size();
            }
            size_t count = 0;
            for (auto const &[c, mixed] : donors) {
                if (active(c)) {
                    count += modes + (mixed ? increments : 0);
                }
            }
            return count;
        };
        for (size_t peer = 0; peer < data.size(); ++peer) {
            auto &out = data[peer];
            out.reserve(length(exports_[peer]));
            for (auto const &[c, mixed] : exports_[peer]) {
                if (active(c)) {
                    visit(c, mixed, [&](double &value) { out.push_back(value); });
                }
            }
            assert(out.size() == length(exports_[peer]));
            packets += !out.empty();
            bytes += out.size() * sizeof(double);
        }
        auto const incoming = during ? exchangeDuring(std::move(data), *during) : exchange(std::move(data));
        for (size_t peer = 0; peer < incoming.size(); ++peer) {
            size_t pos = 0;
            for (auto const &[c, mixed] : imports_[peer]) {
                if (active(c)) {
                    visit(c, mixed, [&](double &value) { value = incoming[peer].at(pos++); });
                }
            }
            if (pos != incoming[peer].size()) {
                throw std::runtime_error("AMR halo size mismatch");
            }
        }
    }
};

}    // namespace amr::distributed
