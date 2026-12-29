// Conservative gray pressure exchange between two independently owned leaf meshes.
// The gas joins through the subsequent implicit Epstein step.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <vector>

#include "amr_coupling.hpp"
#include "amr_dust_links.hpp"
#include "amr_dust_mesh.hpp"
#include "amr_radiation_hydro.hpp"
#include "dust_radiation_pressure.hpp"

namespace dust {

namespace owner_radiation {

using Stamp = amr::distributed::MeshStamp;
using Tile = amr::distributed::CouplingTile;
using Plan = amr::distributed::CouplingPlan;
using Light = RadiationPressure::Light;
using Moments = RadiationPressure::Moments;

// The two extrema of each 32-bit half fit exactly in the existing HPX
// reduction. Check the ordered opacity list, including on empty owners,
// without exchanging one value per bin on every light substep.
inline void agree(RadiationPressure const &pressure, Stamp s, Stamp r) {
    std::uint64_t hash = 14695981039346656037ull;
    auto const add = [&](std::uint64_t word) {
        for (unsigned i = 0; i != 64; i += 8)
            hash = (hash ^ ((word >> i) & 255u)) * 1099511628211ull;
    };
    add(s.id);
    add(s.revision);
    add(r.id);
    add(r.revision);
    add(pressure.bins());
    add(std::bit_cast<std::uint64_t>(pressure.ratio()));
    for (std::size_t k = 0; k < pressure.bins(); ++k)
        add(std::bit_cast<std::uint64_t>(pressure.opacity(k)));
    double const a = std::uint32_t(hash);
    // Include the shortcut decision explicitly, independent of the fingerprint.
    double const b = (hash >> 32) + (std::uint64_t(pressure.active()) << 32);
    auto const bounds = amr::distributed::maximum({a, -a, b, -b});
    if (bounds[0] != -bounds[1] || bounds[2] != -bounds[3])
        throw std::invalid_argument("Inconsistent dust radiation source configuration");
}

// Dust occupies the first ("gas") slot in CouplingPlan. Either mesh can
// supply the coarse cell. The coarse owner always solves once per cell.
class Exchange {
    LeafMesh &dust_;
    amr::M1Mesh &light_;
    RadiationPressure const &pressure_;
    std::vector<std::vector<Vector>> impulse_;
    std::vector<std::vector<Light>> next_;

    static std::size_t request(Tile const &t) { return t.gasCoarse ? 3 : 5; }
    static std::size_t reply(Tile const &t) { return t.gasCoarse ? 4 : 3; }

    void fineCells(Tile const &t, auto const &fn) const {
        int const p = t.finePatch;
        auto const &box = t.gasCoarse ? light_.region(p).box : dust_.region(p).box;
        forEach(t.leaves(), [&](auto const &x) { fn(p, box.flatten(x)); });
    }

    // Normalize with respect to the entire coarse cell, even when the
    // fine patch covers only a fraction of it. A tile carries H or the
    // five dust sums needed for momentum and midpoint work.
    Moments restrictFine(Tile const &t) const {
        double const n = amr::refinementPower(t.depth + t.levels);
        double const weight = 1. / (n * n * n);
        Moments result{};
        fineCells(t, [&](int p, std::size_t i) {
            if (t.gasCoarse) {
                auto const &u = light_.state(p)[i];
                for (int d = 0; d < 3; ++d)
                    result[d] = std::fma(weight, u[d], result[d]);
            } else {
                auto const m = pressure_.moments(dust_.cell(p, i));
                for (std::size_t d = 0; d < m.size(); ++d)
                    result[d] = std::fma(weight, m[d], result[d]);
            }
        });
        return result;
    }

    // Save one impulse per cell, regardless of bin count. All resulting
    // velocities are validated before the vote. For a single bin keep
    // the actual result so publication needs no recomputation.
    void stageDust(int p, std::size_t i, Vector const &impulse) {
        auto const bins = dust_.cell(p, i);
        if (bins.size() == 1) {
            impulse_[p][i] = pressure_.momentum(bins[0], 0, impulse);
            return;
        }
        for (std::size_t k = 0; k < bins.size(); ++k)
            (void)pressure_.momentum(bins[k], k, impulse);
        impulse_[p][i] = impulse;
    }

    void stageLight(int p, std::size_t i, double damping, Vector const &work) {
        next_[p][i] = pressure_.radiation(light_.state(p)[i], damping, work);
    }

    std::array<double, 4> solve(Tile const &t, Moments const &sum, double dt) {
        auto const [p, i] = t.coarse;
        if (t.gasCoarse) {
            auto const m = pressure_.moments(dust_.cell(p, i));
            auto const kick = pressure_.solve(m, {sum[0], sum[1], sum[2]}, dt);
            stageDust(p, i, kick.impulse);
            return {kick.work[0], kick.work[1], kick.work[2], kick.damping};
        }
        auto const &u = light_.state(p)[i];
        auto const kick = pressure_.solve(sum, {u[0], u[1], u[2]}, dt);
        stageLight(p, i, kick.damping, kick.work);
        return {kick.impulse[0], kick.impulse[1], kick.impulse[2], 0.};
    }

    void stageFine(Tile const &t, std::span<double const> answer) {
        Vector const v{answer[0], answer[1], answer[2]};
        fineCells(t, [&](int p, std::size_t i) {
            if (t.gasCoarse) stageLight(p, i, answer[3], v);
            else stageDust(p, i, v);
        });
    }

    void publish() noexcept {
        for (std::size_t p = 0; p < impulse_.size(); ++p)
            for (std::size_t i = 0; i < impulse_[p].size(); ++i) {
                auto const bins = dust_.cell(p, i);
                auto const &v = impulse_[p][i];
                if (bins.size() == 1) bins[0].momentum = v;
                else
                    for (std::size_t k = 0; k < bins.size(); ++k)
                        bins[k].momentum = pressure_.momentum(bins[k], k, v);
            }
        for (std::size_t p = 0; p < next_.size(); ++p)
            if (!next_[p].empty()) light_.state(p).swap(next_[p]);
    }

public:
    Exchange(LeafMesh &dust, amr::M1Mesh &light, RadiationPressure const &pressure)
      : dust_(dust), light_(light), pressure_(pressure),
        impulse_(dust.size()), next_(light.size()) {}

    Traffic run(Links const &links, Plan const &plan, Stamp s, Stamp r, double dt) {
        Traffic traffic;
        std::vector<Links::Peer> input(links.sites), output(links.sites);
        auto const visit = [&](auto const &fn) { plan.visit(dust_, s, light_, r, fn); };

        Links::checked([&] {
            if (!plan.matches(s, r))
                throw std::invalid_argument("Stale dust-radiation overlap plan");
            if (dust_.bins() != pressure_.bins())
                throw std::invalid_argument("Expected one opacity per dust bin");
            if (!pressure_.active()) return;
            for (std::size_t p = 0; p < dust_.size(); ++p)
                if (dust_.owns(p)) impulse_[p].resize(dust_.region(p).box.volume());
            for (std::size_t p = 0; p < light_.size(); ++p) {
                if (!light_.owns(p)) continue;
                if (light_.owner(p) != links.me ||
                    light_.state(p).size() != std::size_t(light_.region(p).box.volume()))
                    throw std::invalid_argument("Expected resident M1 radiation leaves");
                next_[p].resize(light_.state(p).size());
            }
            visit([&](Tile const &t, auto coarse, auto fine) {
                if (coarse == fine) return;
                if (fine == links.me) {
                    auto const part = restrictFine(t);
                    auto const row = input[coarse].append(request(t));
                    std::copy_n(part.begin(), row.size(), row.begin());
                    output[coarse].expected += reply(t);
                } else {
                    input[fine].expected += request(t);
                }
            });
        });
        if (!pressure_.active()) return {};

        Links::checked([&] {
            links.exchange(input, 6, traffic);
            auto const respond = [&](Tile const &t, std::size_t fine, auto const &answer) {
                if (fine == links.me) stageFine(t, answer);
                else {
                    auto const row = output[fine].append(reply(t));
                    std::copy_n(answer.begin(), row.size(), row.begin());
                }
            };
            // Only pieces of the current split cell need to be remembered.
            // Their order is determined by the plan, never by arrival time.
            std::vector<Tile> pieces;
            Moments sum{};
            auto const finish = [&] {
                if (pieces.empty()) return;
                auto const answer = solve(pieces.front(), sum, dt);
                for (auto const &t : pieces) {
                    auto const fine = t.gasCoarse ? light_.owner(t.finePatch) :
                                                   dust_.owner(t.finePatch);
                    respond(t, fine, answer);
                }
                pieces.clear();
                sum = {};
            };
            visit([&](Tile const &t, auto coarse, auto fine) {
                if (coarse != links.me) return;
                if (!pieces.empty() && pieces.front().donor() != t.donor()) finish();
                Moments part{};
                if (fine == links.me) part = restrictFine(t);
                else {
                    auto const row = input[fine].take(request(t));
                    std::copy(row.begin(), row.end(), part.begin());
                }
                if (!t.depth) {
                    respond(t, fine, solve(t, part, dt));
                    return;
                }
                for (std::size_t d = 0; d < request(t); ++d) sum[d] += part[d];
                pieces.push_back(t);
            });
            finish();
        });
        input.clear();
        Links::checked([&] {
            links.exchange(output, 7, traffic);
            visit([&](Tile const &t, auto coarse, auto fine) {
                if (fine == links.me && coarse != fine)
                    stageFine(t, output[coarse].take(reply(t)));
            });
        });
        publish();
        return traffic;
    }
};

}    // namespace owner_radiation

inline Traffic exchangeRadiation(Links const &links, amr::distributed::CouplingPlan const &plan,
    LeafMesh &dust, amr::distributed::MeshStamp s, amr::M1Mesh &light,
    amr::distributed::MeshStamp r, RadiationPressure const &pressure, double dt) {
    Links::checkInterval(dt);
    if (!dt) return {};
    if (links.sites > 1) owner_radiation::agree(pressure, s, r);
    return owner_radiation::Exchange(dust, light, pressure).run(links, plan, s, r, dt);
}

}    // namespace dust
