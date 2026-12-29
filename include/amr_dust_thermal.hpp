// Implicit, multigroup photon and grain exchange on independently owned leaves.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <vector>

#include "amr_coupling.hpp"
#include "amr_dust_links.hpp"
#include "amr_dust_mesh.hpp"
#include "amr_radiation_hydro.hpp"
#include "dust_thermal.hpp"

namespace dust {

namespace owner_thermal {

using Stamp = amr::distributed::MeshStamp;
using Tile = amr::distributed::CouplingTile;
using Plan = amr::distributed::CouplingPlan;
using Light = RadiationPressure::Light;

// The schedule and payload widths must agree even on empty owners. As
// for gray pressure, compare two exact 32-bit halves in one reduction.
inline bool agree(ThermalModel const &model, Stamp s, Stamp r) {
    std::uint64_t hash = 14695981039346656037ull;
    auto const add = [&](std::uint64_t word) {
        for (unsigned i = 0; i != 64; i += 8)
            hash = (hash ^ ((word >> i) & 255u)) * 1099511628211ull;
    };
    auto const real = [&](double x) { add(std::bit_cast<std::uint64_t>(x)); };
    add(s.id);
    add(s.revision);
    add(r.id);
    add(r.revision);
    add(model.bins());
    add(model.groups());
    real(model.ratio());
    real(model.c());
    real(model.aR());
    for (std::size_t g = 0; g < model.groups(); ++g) real(model.upper(g));
    bool const active = model.active();
    for (std::size_t k = 0; k < model.bins(); ++k) {
        real(model.grains()[k].radius);
        real(model.grains()[k].materialDensity);
        auto const knots = model.laws()[k].knots();
        add(knots.size());
        for (auto const &knot : knots) {
            real(knot.temperature);
            real(knot.cv);
        }
        // Hash the raw triples. Two tables with equal pressure at both
        // endpoints can still differ inside a temperature interval.
        auto const rows = model.table(k);
        add(rows.size());
        for (auto const &o : rows) {
            real(o.absorption);
            real(o.scattering);
            real(o.asymmetry);
        }
        if (rows.empty()) {
            for (std::size_t g = 0; g < model.groups(); ++g) {
                real(model.absorption(k, g));
                real(model.pressure(k, g));
            }
        }
    }
    double const a = std::uint32_t(hash);
    double const b = (hash >> 32) + (std::uint64_t(active) << 32);
    auto const bounds = amr::distributed::maximum({a, -a, b, -b});
    if (bounds[0] != -bounds[1] || bounds[2] != -bounds[3])
        throw std::invalid_argument("Inconsistent multigroup grain model");
    return active;
}

// A coarse leaf and all of its intersecting fine leaves form a closed
// system. The coarse owner solves it in plan order, so no Newton iterate
// crosses a locality boundary. Only one such system is live at a time.
class Exchange {
    LeafMesh &dust_;
    std::span<amr::M1Mesh> light_;
    ThermalSystem system_;
    // A reply carries four updated quantities per bin or group. Dust
    // density never changes, so omit it from staging and return traffic.
    using Row = std::array<double, 4>;
    std::vector<std::vector<Row>> grains_, photons_;

    void prepare(Links const &links, ThermalModel const &model, bool active) {
        if (dust_.bins() != model.bins() || light_.empty() || light_.size() != model.groups())
            throw std::invalid_argument("Incorrect thermal bin or group count");
        auto const &first = light_.front();
        for (auto const &band : light_) {
            if (band.baseWidth() != first.baseWidth() || band.maxLevel() != first.maxLevel() ||
                band.size() != first.size())
                throw std::invalid_argument("Radiation groups need a shared hierarchy");
            for (std::size_t p = 0; p < first.size(); ++p) {
                auto const &[level, box] = band.region(p);
                if (level != first.region(p).level || box != first.region(p).box ||
                    band.owner(p) != first.owner(p) || band.owns(p) != (band.owner(p) == links.me) ||
                    (band.owns(p) && band.state(p).size() != std::size_t(box.volume())))
                    throw std::invalid_argument("Inconsistent resident radiation group");
            }
        }
        if (!active) return;
        grains_.resize(dust_.size());
        photons_.resize(first.size());
        for (std::size_t p = 0; p < dust_.size(); ++p)
            if (dust_.owns(p)) grains_[p].resize(dust_.state(p).size());
        for (std::size_t p = 0; p < first.size(); ++p)
            if (first.owns(p)) photons_[p].resize(first.state(p).size() * light_.size());
    }

    void fineCells(Tile const &t, auto const &fn) const {
        int const p = t.finePatch;
        auto const &box = t.gasCoarse ? light_.front().region(p).box : dust_.region(p).box;
        forEach(t.leaves(), [&](auto const &x) { fn(p, box.flatten(x)); });
    }

    void send(bool photon, int p, std::size_t i, Links::Peer &peer) const {
        if (photon) {
            for (auto const &band : light_) {
                auto const &u = band.state(p)[i];
                std::copy(u.begin(), u.end(), peer.append(4).begin());
            }
        } else {
            for (auto const &u : dust_.cell(p, i)) {
                auto const row = peer.append(5);
                row[0] = u.rho;
                std::copy_n(u.momentum.begin(), 3, row.begin() + 1);
                row[4] = u.thermal;
            }
        }
    }

    void load(bool photon, int p, std::size_t i, Links::Peer *remote) {
        if (photon) {
            for (auto const &band : light_) {
                if (!remote) system_.light.push_back(band.state(p)[i]);
                else {
                    auto const row = remote->take(4);
                    system_.light.emplace_back(Row{row[0], row[1], row[2], row[3]});
                }
            }
        } else if (remote) {
            for (std::size_t k = 0; k < dust_.bins(); ++k) {
                auto const row = remote->take(5);
                system_.dust.push_back({row[0], {row[1], row[2], row[3]}, row[4]});
            }
        } else {
            auto const bins = dust_.cell(p, i);
            system_.dust.insert(system_.dust.end(), bins.begin(), bins.end());
        }
    }

    std::span<Row> stage(bool photon, int p, std::size_t i) {
        auto &rows = photon ? photons_[p] : grains_[p];
        auto const n = photon ? light_.size() : dust_.bins();
        return std::span(rows).subspan(i * n, n);
    }

    void store(bool photon, int p, std::size_t i, std::size_t cell, Links::Peer *remote) {
        auto const n = photon ? light_.size() : dust_.bins();
        auto const target = remote ? std::span<Row>{} : stage(photon, p, i);
        for (std::size_t j = 0; j < n; ++j) {
            auto const index = cell * n + j;
            auto const row = remote ? remote->append(4) : std::span<double>(target[j]);
            if (photon) {
                auto const &u = system_.light[index];
                std::copy(u.begin(), u.end(), row.begin());
            } else {
                auto const &u = system_.dust[index];
                std::copy_n(u.momentum.begin(), 3, row.begin());
                row[3] = u.thermal;
            }
        }
    }

    void publish() noexcept {
        for (std::size_t p = 0; p < grains_.size(); ++p)
            for (std::size_t i = 0; i < grains_[p].size(); ++i) {
                auto const &row = grains_[p][i];
                auto &u = dust_.state(p)[i];
                std::copy_n(row.begin(), 3, u.momentum.begin());
                u.thermal = row[3];
            }
        for (std::size_t p = 0; p < photons_.size(); ++p)
            if (!photons_[p].empty())
                for (std::size_t g = 0; g < light_.size(); ++g) {
                    auto &states = light_[g].state(p);
                    for (std::size_t i = 0; i < states.size(); ++i)
                        states[i] = Light(photons_[p][i * light_.size() + g]);
                }
    }

public:
    Exchange(LeafMesh &dust, std::span<amr::M1Mesh> light, ThermalModel const &model)
      : dust_(dust), light_(light), system_(model) {}

    Traffic run(Links const &links, Plan const &plan, Stamp s, Stamp r,
        ThermalModel const &model, double dt) {
        bool const active = links.sites > 1 ? agree(model, s, r) : model.active();
        Traffic traffic;
        std::vector<Links::Peer> input(links.sites), output(links.sites);
        auto const visit = [&](auto const &fn) { plan.visit(dust_, s, light_.front(), r, fn); };
        Links::checked([&] {
            if (!plan.matches(s, r)) throw std::invalid_argument("Stale thermal overlap plan");
            prepare(links, model, active);
            if (!active) return;
            visit([&](Tile const &t, auto coarse, auto fine) {
                if (coarse == fine) return;
                auto const n = std::size_t(t.leaves().volume()) *
                    (t.gasCoarse ? light_.size() : dust_.bins());
                if (fine == links.me) {
                    fineCells(t, [&](int p, std::size_t i) { send(t.gasCoarse, p, i, input[coarse]); });
                    output[coarse].expected += 4 * n;
                } else input[fine].expected += (t.gasCoarse ? 4 : 5) * n;
            });
        });
        if (!active) return {};
        Links::checked([&] {
            links.exchange(input, 8, traffic);
            std::vector<Tile> pieces;
            auto const finish = [&] {
                if (pieces.empty()) return;
                auto const [p, i] = pieces.front().coarse;
                bool const coarseLight = !pieces.front().gasCoarse;
                system_.clear();
                load(coarseLight, p, i, nullptr);
                auto const traverse = [&](auto const &fn) {
                    std::size_t cell = 0;
                    for (auto const &t : pieces) {
                        auto const fine = coarseLight ? dust_.owner(t.finePatch) :
                                                        light_.front().owner(t.finePatch);
                        double const n = amr::refinementPower(t.depth + t.levels);
                        double const share = 1. / (n * n * n);
                        fineCells(t, [&](int q, std::size_t j) { fn(q, j, fine, cell++, share); });
                    }
                };
                traverse([&](auto q, auto j, auto fine, auto cell, double share) {
                    load(!coarseLight, q, j, fine == links.me ? nullptr : &input[fine]);
                    if (coarseLight) system_.overlaps.push_back({cell, 0, 1., share});
                    else system_.overlaps.push_back({0, cell, share, 1.});
                });
                system_.solve(dt);
                store(coarseLight, p, i, 0, nullptr);
                traverse([&](auto q, auto j, auto fine, auto cell, double) {
                    store(!coarseLight, q, j, cell, fine == links.me ? nullptr : &output[fine]);
                });
                pieces.clear();
            };
            visit([&](Tile const &t, auto coarse, auto) {
                if (coarse != links.me) return;
                if (!pieces.empty() && pieces.front().donor() != t.donor()) finish();
                pieces.push_back(t);
                if (!t.depth) finish();
            });
            finish();
        });
        input.clear();
        Links::checked([&] {
            links.exchange(output, 9, traffic);
            visit([&](Tile const &t, auto coarse, auto fine) {
                if (fine != links.me || coarse == fine) return;
                fineCells(t, [&](int p, std::size_t i) {
                    for (auto &row : stage(t.gasCoarse, p, i)) {
                        auto const src = output[coarse].take(4);
                        std::copy(src.begin(), src.end(), row.begin());
                    }
                });
            });
        });
        publish();
        return traffic;
    }
};

}    // namespace owner_thermal

inline Traffic exchangeThermal(Links const &links, amr::distributed::CouplingPlan const &plan,
    LeafMesh &dust, amr::distributed::MeshStamp s, std::span<amr::M1Mesh> light,
    amr::distributed::MeshStamp r, ThermalModel const &model, double dt) {
    Links::checkInterval(dt);
    if (!dt) return {};
    return owner_thermal::Exchange(dust, light, model).run(links, plan, s, r, model, dt);
}

}    // namespace dust
