// Physical x faces of the pressure tube and the two planar shocks.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "amr_volume_exchange.hpp"
#include "amr_volume_marshak.hpp"

namespace problems::volume::adaptive_m1 {

// Signed time integrals per unit code area, positive into the domain.
// Store gas energy, radiation energy and mass in that order.
using HydroTransfers = std::array<std::array<double, 3>, 2>;

template <class U>
class HydroFaces {
    struct Reservoir {
        Gas gas{};
        U moments{}, flux{};
    };
    std::array<std::array<Reservoir, 2>, 2> ends_{};
    bool const reflect_;
    std::array<bool, 2> seen_{};
    bool planar_ = true, same_ = true;
    HydroTransfers rate_{};
    std::array<std::array<long double, 3>, 2> total_{};

public:
    HydroFaces(Setup const& base, Setup const& fine)
      : reflect_(base.boundary(0, -1) == Boundary::reflect) {
        for (int level : {0, 1}) {
            auto const& setup = level ? fine : base;
            for (int side : {0, 1}) {
                if (!side && reflect_) continue;
                auto const state = setup.initial(side ? setup.width : -1, 0, 0);
                auto& e = ends_[level][side];
                e.gas = fluid(state);
                std::copy_n(state.radiation.begin(), e.moments.size(), e.moments.begin());
                e.flux = fluxes(e.moments, true)[0];
            }
        }
    }

    void begin() {
        seen_ = {};
        same_ = true;
    }

    void apply(int patch, int level, auto const& box, MovingGas<U>& gas,
        std::vector<U> const& old, std::vector<U>& next, auto& closure, double dt, double lambda) {
        int const n = gas.setup.width << level;
        double const step = dt / (gas.setup.length / n);
        for (int side : {0, 1}) {
            if (side ? box.upperBound(0) != n : box.lowerBound(0) != 0) continue;
            int const sign = side ? 1 : -1;
            int const edge = side ? n - 1 : 0;
            auto const& end = ends_[level][side];
            forEach(box.slice(0, edge), [&](Index const& x) {
                auto const i = box.flatten(x);
                auto const& u = old[i];
                auto const f = closure.flux(u, 0, level * gas.setup.width + edge);
                auto const& g = gas.at(patch, i);
                U outward;
                Gas ghost;
                if (!side && reflect_) {
                    outward = WallMaterial::reflectedFace(u, f, sign);
                    ghost = g;
                    ghost[0] = -ghost[0];
                } else {
                    // Native fixed half-state. The interior thick donor
                    // correction does not apply at a physical boundary.
                    outward = u;
                    add(outward, sign, f);
                    add(outward, -1, end.moments);
                    add(outward, sign, end.flux);
                    for (double& value : outward) value *= .5;
                    ghost = end.gas;
                }
                for (std::size_t k = 0; k < u.size(); ++k)
                    next[i][k] += lambda * (sign * f[k] - outward[k]);
                auto const flux = side ? solveRiemannProblem(g, ghost, 0) : solveRiemannProblem(ghost, g, 0);
                gas.boundary(patch, i, sign * step, flux);

                // The shifted increments above cancel the local physical
                // flux. Only the unshifted numerical flux enters the budget.
                std::array<double, 3> const rate{-sign * flux[4], -outward[0], -sign * flux[3]};
                if (seen_[side]) same_ &= rate == rate_[side];
                else rate_[side] = rate;
                seen_[side] = true;
            });
        }
    }

    // Only planar reports are supported. Validate every local rate
    // before retaining one transverse copy per side. The final report
    // checks copies across localities before multiplying by plane area.
    void commit(double dt) {
        planar_ &= same_;
        for (int s : {0, 1})
            if (seen_[s])
                for (int k = 0; k < 3; ++k)
                    total_[s][k] += static_cast<long double>(dt) * rate_[s][k];
    }

    bool planar() const { return planar_; }

    HydroTransfers integrals() const {
        HydroTransfers result{};
        for (int s : {0, 1})
            for (int k = 0; k < 3; ++k) result[s][k] = double(total_[s][k]);
        return result;
    }
};

}    // namespace problems::volume::adaptive_m1
