// Stationary, equal-capacity gray material in the Marshak volume test.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include "volume_radiation.hpp"

namespace problems::volume {

// Native backward Euler solve for E_eq = heat, followed by the angular
// update. The conserved combination is heat + (c / c_hat) E.
template <class U>
inline void linearExchange(U& u, double& heat, Opacities opacity, double dt, double ratio) {
    double const z = dt * opacity.kappa / ratio;
    double const before = u[0];
    double const delta = z * (before - heat) / (1 + (1 + ratio) * z);
    heat += ratio * delta;
    double const energy = before - delta;
    plane::scatter(u, dt * opacity.chi / ratio);
    isotropic(u, energy - before);
    u[0] = energy;
}

namespace adaptive_m1 {

// Material is stationary. Only one thermal scalar per owned cell needs
// advancing, without any extra halo data or per-step reductions.
class Marshak {
    std::vector<std::size_t> offsets_;
    std::vector<double> heat_, next_;
    Opacities opacity_;
    std::array<double, 2> bath_;
    std::array<long double, 2> energy_{}, trial_{};

public:
    explicit Marshak(Setup const& base, auto const& mesh, auto const& owns)
      : offsets_(mesh.size())
      , opacity_(base.opacity(0))
      , bath_{base.bath(-1), base.bath(1)} {
        std::size_t count = 0;
        for (int p = 0; p < int(mesh.size()); ++p) {
            offsets_[p] = count;
            if (owns(p)) count += mesh[p].box.volume();
        }
        heat_.resize(count);
        next_.resize(count);
    }

    bool initialize(int p, std::size_t i, double value) {
        next_[offsets_[p] + i] = value;
        return value >= 0 && std::isfinite(value);
    }

    double sample(int p, std::size_t i) const { return heat_[offsets_[p] + i]; }
    auto const& energy() const { return energy_; }
    void begin() { trial_ = energy_; }

    // The interior stencil has subtracted the cell's physical flux on
    // every face. Complete that subtraction on the outward boundary too.
    template <class U>
    void faces(auto const& box, int n, std::vector<U> const& old, std::vector<U>& next,
        double dt, double lambda, auto& closure, int offset) {
        for (int sign : {-1, 1}) {
            bool const high = sign > 0;
            if (high ? box.upperBound(0) != n : box.lowerBound(0) != 0) continue;
            int const edge = high ? n - 1 : 0;
            long double sum = 0;
            forEach(box.slice(0, edge), [&](Index const& x) {
                auto const i = box.flatten(x);
                auto const& u = old[i];
                auto const outward = marshakFace(u, sign, bath_[high]);
                auto const f = closure.flux(u, 0, offset + edge);
                for (std::size_t k = 0; k < u.size(); ++k)
                    next[i][k] += lambda * (sign * f[k] - outward[k]);
                sum += outward[0];
            });
            // Integrate the actual half-range flux over physical area.
            trial_[high] -= dt * sum / (n * n);
        }
    }

    bool exchange(int p, std::size_t i, auto& u, double dt, double ratio) {
        auto& value = next_[offsets_[p] + i];
        value = sample(p, i);
        linearExchange(u, value, opacity_, dt, ratio);
        return value >= 0 && std::isfinite(value);
    }

    void commit() {
        heat_.swap(next_);
        energy_ = trial_;
    }
};

}    // namespace adaptive_m1
}    // namespace problems::volume
