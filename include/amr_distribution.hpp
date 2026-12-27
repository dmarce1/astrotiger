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

enum class HaloStencil { full, interfaces };

template <int D>
class Partition {
    using Layout = std::vector<PatchBox<D>>;
    using Key = std::uint64_t;
    static Key key(Cell cell) {
        // Patch and cell are nonnegative signed ints. The remaining two
        // bits record independent uses of this cell by a particular peer.
        return (Key(cell.patch) << 33) | (Key(cell.index) << 2);
    }
    static Cell decode(Key k) {
        return {int(k >> 33), int((k >> 2) & 0x7fffffffu)};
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
        bool onInterface;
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
        auto const need = [&](size_t dest, Cell src, bool onInterface = false) {
            bool const mixed = layout[dest].level != layout[src.patch].level;
            Key const donor = key(src) | (Key(onInterface) << 1) | mixed;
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
            need(face.left.patch, face.right, true);
            need(face.right.patch, face.left, true);
        }
        auto unique = [](auto &keys) {
            std::sort(keys.begin(), keys.end());
            // A same-level interface cell can also supply a mixed-level ghost.
            size_t count = 0;
            for (auto k : keys) {
                if (count && (keys[count - 1] >> 2) == (k >> 2)) {
                    keys[count - 1] |= k;
                } else {
                    keys[count++] = k;
                }
            }
            keys.resize(count);
        };
        for (size_t peer = 0; peer < send.size(); ++peer) {
            unique(send[peer]);
            unique(receive[peer]);
            for (auto k : send[peer]) {
                exports_[peer].push_back({decode(k), bool(k & 1), bool(k & 2)});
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
                imports_[peer].push_back({{p, ghosts_[p]++}, bool(k & 1), bool(k & 2)});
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

    template <HaloStencil stencil = HaloStencil::full, typename Visit>
    void halos(int start, Layout const &layout, size_t modes, size_t increments, Visit const &visit,
        InteriorWork const *during = nullptr) {
        std::vector<std::vector<double>> data(exports_.size());
        auto const active = [&](Donor const &d) {
            if constexpr (stencil == HaloStencil::interfaces) {
                return d.onInterface && (start <= 0 || layout[d.cell.patch].level >= start);
            }
            return layout[d.cell.patch].level >= start;
        };
        auto const length = [&](auto const &donors) {
            if (stencil == HaloStencil::full && start <= 0 && !increments) {
                return modes * donors.size();
            }
            size_t count = 0;
            for (auto const &d : donors) {
                if (active(d)) {
                    count += modes + (d.mixed ? increments : 0);
                }
            }
            return count;
        };
        for (size_t peer = 0; peer < data.size(); ++peer) {
            auto &out = data[peer];
            out.reserve(length(exports_[peer]));
            for (auto const &d : exports_[peer]) {
                if (active(d)) {
                    visit(d.cell, d.mixed, [&](double &value) { out.push_back(value); });
                }
            }
            assert(out.size() == length(exports_[peer]));
            packets += !out.empty();
            bytes += out.size() * sizeof(double);
        }
        auto const incoming = during ? exchangeDuring(std::move(data), *during) : exchange(std::move(data));
        for (size_t peer = 0; peer < incoming.size(); ++peer) {
            size_t pos = 0;
            for (auto const &d : imports_[peer]) {
                if (active(d)) {
                    visit(d.cell, d.mixed, [&](double &value) { value = incoming[peer].at(pos++); });
                }
            }
            if (pos != incoming[peer].size()) {
                throw std::runtime_error("AMR halo size mismatch");
            }
        }
    }
};

}    // namespace amr::distributed
