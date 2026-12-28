// Source-only adapter for the two resident hierarchies at a common time.
// Lifetime is one exchange. Only the intersection plan and HPX links persist.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "amr_coupling_transfer.hpp"
#include "amr_radiation_hydro.hpp"
#include "amr_transfer.hpp"
#include "simd.hpp"

namespace amr {

template <class Gas>
class RadiationHydro<Gas>::OwnerSource {
    friend class distributed::CouplingLinks;
    using Tile = distributed::CouplingTile;
    using Values = std::span<double const>;
    using Row = std::span<double>;
    static constexpr int order = Gas::order;
    static constexpr std::size_t modes = kModeSize<3, order>;

    RadiationHydro source_;
    double dt_;

    void prepare() {
        auto &light = source_.light_;
        for (std::size_t p = 0; p < light.size(); ++p)
            if (light.owns(p)) light.pending_[p].resize(light.state(p).size());
    }

    void read(Tile const &tile, Row out) const {
        auto const [p, i] = tile.coarse;
        if (tile.gasCoarse) {
            auto const &state = source_.gas_.state(p);
            for (int f = 0; f < 6; ++f) {
                auto const a = cell_simd::load<double>(state[f], i);
                std::copy_n(a.begin(), modes, out.begin() + f * modes);
            }
        } else {
            auto const &rad = source_.light_.state(p)[i];
            for (int f = 0; f < 4; ++f) out[f] = rad[f];
        }
    }

    // Each subtree has a single fine owner. visit() sees the coarse
    // polynomial or constant moment as already resolved, so it reads and
    // writes only local fine leaves. A split gas cell needs exactly the
    // prolongations from its own level down to the start of this subtree.
    void solve(Tile const &tile, Values in, Row out) {
        if (tile.gasCoarse) {
            Polynomial gas;
            for (int f = 0; f < 6; ++f)
                std::copy_n(in.begin() + f * modes, modes, gas[f].begin());
            for (int level = tile.depth - 1; level >= 0; --level) {
                auto x = tile.node;
                int const scale = refinementPower(level);
                for (int &i : x) i /= scale;
                int const c = childIndex(x);
                for (auto &field : gas) field = prolong<3, order>(field, c);
            }
            int const level = source_.light_.region(tile.finePatch).level +
                source_.lightOffset_ - tile.levels;
            auto const part = source_.visit(level, tile.node, &gas, nullptr, dt_);
            for (int f = 0; f < 5; ++f)
                std::copy_n(part.gas[f].begin(), modes, out.begin() + f * modes);
        } else {
            Light const light({in[0], in[1], in[2], in[3]});
            int const level = source_.gas_.region(tile.finePatch).level +
                source_.gasOffset_ - tile.levels;
            auto const part = source_.visit(level, tile.node, nullptr, &light, dt_);
            std::copy_n(part.light.begin(), 4, out.begin());
        }
    }

    // Restore the missing levels of visit() above a cut. Never sum in
    // arrival order or replace successive averages by a flat average.
    static void restrictChild(bool gas, int c, Values part, Row sum) {
        if (gas) {
            for (int f = 0; f < 5; ++f) {
                Modes u;
                std::copy_n(part.begin() + f * modes, modes, u.begin());
                auto const contribution = amr::restrictChild<3, order>(u, c);
                for (std::size_t m = 0; m < modes; ++m)
                    sum[f * modes + m] += contribution[m];
            }
        } else {
            double const weight = 1. / refinementPower(3);
            for (int f = 0; f < 4; ++f) sum[f] += weight * part[f];
        }
    }

    void store(Tile const &tile, Values values) {
        if (tile.gasCoarse) {
            std::array<Modes, 5> gas;
            for (int f = 0; f < 5; ++f)
                std::copy_n(values.begin() + f * modes, modes, gas[f].begin());
            source_.storeGas(tile.coarse, gas);
        } else {
            source_.storeLight(tile.coarse, {values[0], values[1], values[2], values[3]});
        }
    }

    // storeGas and storeLight already checked each proposed cell.
    void publish() noexcept {
        auto &gas = source_.gas_;
        auto &light = source_.light_;
        for (std::size_t p = 0; p < gas.size(); ++p) {
            if (!gas.owns(p)) continue;
            auto &scratch = gas.sourceScratch(p);
            for (int f : {0, 1, 2, 4, 5}) gas.state(p)[f].swap(scratch[f]);
        }
        for (std::size_t p = 0; p < light.size(); ++p)
            if (light.owns(p)) light.state(p).swap(light.pending_[p]);
    }

public:
    OwnerSource(Gas &gas, M1Mesh &light, double mu, Opacities opacity, double ratio)
      : source_(gas, light, mu, opacity, ratio, true) {}

    distributed::CouplingTraffic exchange(distributed::CouplingLinks const &links,
        distributed::CouplingPlan const &plan, distributed::MeshStamp g,
        distributed::MeshStamp l, double dt) {
        if (!(dt >= 0 && std::isfinite(dt)))
            throw std::invalid_argument("Invalid radiation exchange interval");
        if (!dt || (!source_.opacity_.kappa && !source_.opacity_.chi)) return {};
        dt_ = dt;
        return links.exchange<modes>(plan, source_.gas_, g, source_.light_, l, *this);
    }
};

}    // namespace amr
