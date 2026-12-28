// Owner-local gas adaptation for the synchronized gas and dust pilot.
// Follow the production gas tagger and use Hydro3D's DG projection and
// moment repair. No gravity, species or finite-volume reconstruction.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_dust_remap.hpp"
#include "amr_hydro.hpp"

namespace dust {

struct GasRegrid : RegridReport {
    Traffic halos, repair;
    std::size_t sendRows = 0, receiveRows = 0;
};

struct JointRegrid {
    GasRegrid gas;
    RegridReport dust;
    bool changed() const { return gas.changed || dust.changed; }
};

namespace remap_detail {

using Gas = amr::Hydro3D;

// A fixed-size octree leaf belongs to one block and one parent block.
// Record at most two bits per patch even when every face is marked.
inline Layout gasLayout(Links const &links, Gas &gas, int block, double threshold,
    GasRegrid &report) {
    if (!gas.maxLevel()) return {};
    auto const bytes = gas.payloadBytes(), packets = gas.packets();
    gas.exchangeTagFields();
    report.halos = {gas.payloadBytes() - bytes, gas.packets() - packets};
    std::vector<Mark> marks;
    Links::checked([&] {
        std::vector<std::uint8_t> hit(gas.size());
        gas.visitNeighbors([&](amr::Cell a, amr::Cell b) {
            auto const jump = [&](int f) {
                double const x = gas.state(a.patch)[f][0][a.index];
                double const y = gas.state(b.patch)[f][0][b.index];
                return std::abs(x - y) / std::max(x, y);
            };
            double const indicator = std::max(jump(3), jump(4));
            if (indicator < .5 * threshold) return;
            for (auto c : {a, b})
                if (gas.owns(c.patch)) hit[c.patch] |= indicator >= threshold ? 3 : 1;
        });
        for (std::size_t p = 0; p < hit.size(); ++p) {
            if (!gas.owns(p)) continue;
            auto const &[level, box] = gas.region(p);
            Mark tile{std::uint16_t(level)};
            for (int d = 0; d < 3; ++d) {
                if (box.span(d) != block || box.lowerBound(d) % block)
                    throw std::invalid_argument("Gas adaptation requires aligned cubic blocks");
                tile[d + 1] = std::uint16_t(box.lowerBound(d) / block);
            }
            if (hit[p] == 3 && level < gas.maxLevel()) marks.push_back(tile);
            if (hit[p] && level) {
                --tile[0];
                for (int d = 1; d <= 3; ++d) tile[d] /= amr::refinementRatio();
                marks.push_back(tile);
            }
        }
        std::sort(marks.begin(), marks.end());
        marks.erase(std::unique(marks.begin(), marks.end()), marks.end());
    });
    return layout(links, gas, block, std::move(marks), report);
}

// The projection callback needs individual fine modes, including every
// child of a split parent. A coarse donor is sent just once per peer.
// No keys, requests, or reconstructed children travel over the wire.
inline void projectGas(Links const &links, Gas &old, Gas &next, GasRegrid &report) {
    constexpr Stamp from{1, 0}, to{2, 0};
    constexpr auto stride = Gas::State::fieldCount() * kModeSize<3, Gas::order>;
    using Key = std::pair<int, int>;
    std::vector<std::vector<Key>> receive(links.sites);
    std::vector<Links::Peer> peers(links.sites);
    old.prepareProjection();
    Links::checked([&] {
        Plan plan(old, from, next, to);
        std::vector<std::vector<Key>> send(links.sites);
        amr::Cell refined{-1, -1}, parent{-1, -1};
        std::size_t first = 0;
        bool split = false;
        plan.visit(old, from, next, to, [&](Tile const &t, auto coarse, auto fine) {
            if (t.gasCoarse) {
                if (coarse == links.me && !same(refined, t.coarse)) {
                    ++report.refined;
                    refined = t.coarse;
                }
                if (coarse == fine) return;
                auto &rows = coarse == links.me ? send[fine] : receive[coarse];
                Key const key{t.coarse.patch, t.coarse.index};
                if (rows.empty() || rows.back() != key) rows.push_back(key);
                return;
            }
            if (coarse == links.me) {
                if (!(t.depth || t.levels)) report.migrated += coarse != fine;
                else if (!same(parent, t.coarse)) {
                    ++report.coarsened;
                    parent = t.coarse;
                    first = fine;
                    split = false;
                } else if (!split && fine != first) {
                    ++report.splitParents;
                    split = true;
                }
            }
            if (coarse == fine) return;
            auto &rows = fine == links.me ? send[coarse] : receive[fine];
            auto const &box = old.region(t.finePatch).box;
            forEach(t.leaves(), [&](Point const &x) {
                rows.emplace_back(t.finePatch, int(box.flatten(x)));
            });
        });
        for (std::size_t p = 0; p < links.sites; ++p) {
            std::sort(send[p].begin(), send[p].end());
            std::sort(receive[p].begin(), receive[p].end());
            report.sendRows += send[p].size();
            report.receiveRows += receive[p].size();
            auto &peer = peers[p];
            peer.expected = stride * receive[p].size();
            peer.data.reserve(stride * send[p].size());
            for (auto const &[patch, i] : send[p])
                for (auto const &field : std::as_const(old).state(patch))
                    for (auto const &mode : field) peer.data.push_back(mode[i]);
        }
    });
    Links::checked([&] { links.exchange(peers, 5, report.transfer); });
    Gas::Donor const donor = [&](std::size_t p, std::size_t i) {
        auto const src = old.owner(p);
        auto const &keys = receive[src];
        Key const key{int(p), int(i)};
        auto const it = std::lower_bound(keys.begin(), keys.end(), key);
        if (it == keys.end() || *it != key)
            throw std::logic_error("Missing gas regrid donor");
        return peers[src].data.data() + stride * (it - keys.begin());
    };
    if (!old.projectOwners(next, donor))
        throw std::domain_error("Rejected gas regrid moment correction");
    report.repair = {next.payloadBytes(), next.packets()};
    Links::checked([&] { next.checkOwnedRestart(true); });
}

}    // namespace remap_detail

}    // namespace dust
