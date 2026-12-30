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

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "amr_exchange.hpp"
#include "amr_profile.hpp"

namespace amr::distributed {

enum class HaloStencil { full, interfaces };

// A donor can serve several stencils on one peer. Track the receiving
// levels separately so a waiting parent does not enlarge the fine halo.
struct HaloUse {
    static constexpr unsigned same = 1, finer = 2, coarser = 4;
    unsigned char interface = 0, volume = 0, corner = 0;
    bool mixed() const {
        return (interface | volume | corner) & (finer | coarser);
    }
    void merge(HaloUse u) {
        interface |= u.interface;
        volume |= u.volume;
        corner |= u.corner;
    }
};

template <int D>
class Partition {
    using Layout = std::vector<PatchBox<D>>;
    struct Counts {
        int interfaces = 0, volumes = 0, total = 0;
    };
    size_t rank_;
    std::vector<std::uint32_t> owner_;
    std::vector<Counts> ghosts_;
    // Only rotating meshes need the original flattened index for face motion.
    std::vector<size_t> offsets_;
    std::vector<int> indices_;
    struct Donor {
        Cell cell;
        HaloUse use;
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
        return ghosts_[p].total;
    }
    int interfaceCount(size_t p) const {
        return ghosts_[p].interfaces;
    }
    int volumeCount(size_t p) const {
        return ghosts_[p].volumes;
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
      : rank_(rank()), ghosts_(layout.size()),
        exports_(sites()), imports_(sites()) {
        if (owners.size() != layout.size())
            throw std::invalid_argument("Missing AMR patch owners");
        owner_.reserve(owners.size());
        for (size_t const owner : owners) {
            if (owner >= exports_.size() || !std::in_range<std::uint32_t>(owner))
                throw std::invalid_argument("Invalid AMR patch owner");
            owner_.push_back(std::uint32_t(owner));
        }
        std::vector<size_t>().swap(owners);
        profile::ownership(layout, owner_, rank_);
        // Each rank derives the same peer ordering from the exchange plan.
        // Deduplicate repeated edges and corner donors before assigning
        // compact slots. Cell coordinates never travel with stage messages.
        std::vector<std::vector<Donor>> receive(sites());
        if (keepCoordinates) {
            offsets_.resize(layout.size());
        }
        auto const need = [&](size_t dest, Cell src, unsigned char HaloUse::*stencil) {
            if (owns(dest) == owns(src.patch)) return;
            int const delta = layout[dest].level - layout[src.patch].level;
            HaloUse use;
            use.*stencil = delta > 0 ? HaloUse::finer : delta < 0 ? HaloUse::coarser : HaloUse::same;
            auto &peer = owns(dest) ? receive[owner_[src.patch]] : exports_[owner_[dest]];
            peer.push_back({src, use});
        };
        auto visitGhosts = [&](auto const &visit) {
            for (size_t p = 0; p < plan.halos.size(); ++p) {
                auto group = [&](auto &list, auto stencil) {
                    for (auto &g : list) {
                        for (int i = 0; i < g.count; ++i) {
                            visit(p, plan.halos[p].donor(g, i), stencil);
                        }
                    }
                };
                for (auto &side : plan.halos[p].faces) {
                    group(side, &HaloUse::volume);
                }
                group(plan.halos[p].corners, &HaloUse::corner);
            }
        };
        visitGhosts(need);
        std::erase_if(plan.interfaces, [&](Interface const &face) {
            return !owns(face.left.patch) && !owns(face.right.patch);
        });
        for (auto const &face : plan.interfaces) {
            need(face.left.patch, face.right, &HaloUse::interface);
            need(face.right.patch, face.left, &HaloUse::interface);
        }
        auto const less = [](Cell a, Cell b) {
            return a.patch != b.patch ? a.patch < b.patch : a.index < b.index;
        };
        auto const unique = [&](auto &requests) {
            std::sort(requests.begin(), requests.end(),
                [&](auto const &a, auto const &b) { return less(a.cell, b.cell); });
            size_t count = 0;
            for (auto const d : requests) {
                if (count && !less(requests[count - 1].cell, d.cell))
                    requests[count - 1].use.merge(d.use);
                else
                    requests[count++] = d;
            }
            requests.resize(count);
        };
        for (size_t peer = 0; peer < receive.size(); ++peer) {
            unique(exports_[peer]);
            exports_[peer].shrink_to_fit();
            auto &requests = receive[peer];
            unique(requests);
            for (auto const &[c, use] : requests) {
                auto &sizes = ghosts_[c.patch];
                sizes.interfaces += use.interface != 0;
                sizes.volumes += (use.interface || use.volume);
                ++sizes.total;
            }
            // Leave wire order unchanged. Give interface cells the first
            // slots, followed by extra restriction and entropy donors.
            int patch = -1, face = 0, volume = 0, corner = 0;
            imports_[peer].reserve(requests.size());
            for (auto const &[c, use] : requests) {
                if (c.patch != patch) {
                    patch = c.patch;
                    face = 0;
                    volume = ghosts_[patch].interfaces;
                    corner = ghosts_[patch].volumes;
                    if (keepCoordinates) {
                        offsets_[patch] = indices_.size();
                        indices_.resize(indices_.size() + ghosts_[patch].total);
                    }
                }
                int const slot = use.interface ? face++ : use.volume ? volume++ : corner++;
                if (keepCoordinates)
                    indices_[offsets_[patch] + slot] = c.index;
                imports_[peer].push_back({{patch, slot}, use});
            }
        }
        auto const remap = [&](size_t dest, Cell &src, auto...) {
            if (owns(dest) && !owns(src.patch)) {
                size_t const peer = owner_[src.patch];
                auto const &r = receive[peer];
                auto const it = std::lower_bound(r.begin(), r.end(), src,
                    [&](Donor const &d, Cell c) { return less(d.cell, c); });
                assert(it != r.end() && !less(src, it->cell));
                src = imports_[peer][it - r.begin()].cell;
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
        auto const length = [&](Cell c, HaloUse use) -> size_t {
            if constexpr (stencil == HaloStencil::interfaces)
                if (!use.interface) return 0;
            return layout[c.patch].level < start ? 0 : modes + (use.mixed() ? increments : 0);
        };
        selectedHalos(length, [&](Cell c, HaloUse use, auto const &transfer) {
            visit(c, use.mixed(), transfer);
        }, during, stencil == HaloStencil::full && start <= 0 && !increments ? modes : 0);
    }

    // Select fields within one existing peer packet, including when a
    // peer only supplies the energy at a diagonal cell.
    void selectedHalos(auto const &length, auto const &visit, InteriorWork const *during,
        size_t uniform = 0) {
        OCTOII_APEX_PHASE(haloTime, "halo.pack");
        std::vector<std::vector<double>> data(exports_.size());
        for (size_t peer = 0; peer < data.size(); ++peer) {
            auto &out = data[peer];
            size_t count = uniform * exports_[peer].size();
            if (!uniform)
                for (auto const &[c, use] : exports_[peer])
                    count += length(c, use);
            out.reserve(count);
            for (auto const &[c, use] : exports_[peer]) {
                if (uniform || length(c, use))
                    visit(c, use, [&](double &value) { out.push_back(value); });
            }
            assert(out.size() == count);
            packets += !out.empty();
            bytes += out.size() * sizeof(double);
        }
        OCTOII_APEX_NEXT(haloTime, "halo.transfer");
        auto const incoming = during ? exchangeDuring(std::move(data), *during) : exchange(std::move(data));
        OCTOII_APEX_NEXT(haloTime, "halo.unpack");
        for (size_t peer = 0; peer < incoming.size(); ++peer) {
            size_t pos = 0;
            for (auto const &[c, use] : imports_[peer]) {
                if (uniform || length(c, use))
                    visit(c, use, [&](double &value) { value = incoming[peer].at(pos++); });
            }
            if (pos != incoming[peer].size()) {
                throw std::runtime_error("AMR halo size mismatch");
            }
        }
    }
};

}    // namespace amr::distributed
