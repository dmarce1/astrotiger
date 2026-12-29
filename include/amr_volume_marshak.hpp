// Stationary, equal-capacity gray material for the Marshak and Su-Olson volume tests.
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
class WallMaterial {
    std::vector<std::size_t> offsets_;
    std::vector<double> heat_, next_;
    Opacities opacity_;
    bool const reflect_;
    std::array<double, 2> bath_{}, volume_{};
    std::array<std::vector<double>, 2> source_;
    double const length_, cutoff_;
    double duration_ = 0;
    long double injected_ = 0, trialInjected_ = 0;
    std::array<long double, 2> energy_{}, trial_{};

public:
    WallMaterial(Setup const& base, Setup const& fine, auto const& mesh, auto const& owns)
      : offsets_(mesh.size())
      , opacity_(base.opacity(0))
      , reflect_(base.boundary(0, -1) == Boundary::reflect)
      , length_(base.length)
      , cutoff_(base.sourceEnd) {
        if (reflect_) {
            // The source is a contiguous slab at x=0. Cache only the
            // illuminated columns, including any partially covered cell.
            for (int l : {0, 1}) {
                auto const& setup = l ? fine : base;
                double const h = length_ / setup.width;
                volume_[l] = h * h * h;
                for (int i = 0; i < setup.width; ++i) {
                    double const power = setup.initial(i, 0, 0).source;
                    if (power == 0) break;
                    source_[l].push_back(power);
                }
            }
        } else {
            bath_ = {base.bath(-1), base.bath(1)};
        }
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
    long double injected() const { return injected_; }

    void begin(double time = 0, double dt = 0) {
        trial_ = energy_;
        trialInjected_ = injected_;
        duration_ = reflect_ ? std::clamp(cutoff_ - time, 0., dt) : 0.;
    }

    // After transport and before exchange. Integrate the applied source
    // over the actual leaf volumes. No additional halo or step vote.
    void deposit(auto const& box, int level, auto& next, double ratio) {
        if (!duration_) return;
        int const upper = std::min(box.upperBound(0), int(source_[level].size()));
        for (int i = box.lowerBound(0); i < upper; ++i) {
            auto const plane = box.slice(0, i);
            double const dose = source_[level][i] * duration_;
            double const energy = dose / ratio;
            forEach(plane, [&](Index const& x) { isotropic(next[box.flatten(x)], energy); });
            trialInjected_ += static_cast<long double>(dose) * volume_[level] * plane.volume();
        }
    }

    // Native reflected GLF half-state, including the mixed moments.
    template <class U>
    static U reflectedFace(U packet, U const& f, int sign) {
        add(packet, sign, f);
        auto const reverse = mirror(packet, 0);
        add(packet, -1, reverse);
        for (double& v : packet) v *= .5;
        return packet;
    }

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
                auto const f = closure.flux(u, 0, offset + edge);
                auto const outward = reflect_ ? reflectedFace(u, f, sign) : marshakFace(u, sign, bath_[high]);
                for (std::size_t k = 0; k < u.size(); ++k)
                    next[i][k] += lambda * (sign * f[k] - outward[k]);
                sum += outward[0];
            });
            // Integrate the actual half-range flux over physical area.
            trial_[high] -= dt * sum * length_ * length_ / (n * n);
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
        injected_ = trialInjected_;
    }
};

}    // namespace adaptive_m1
}    // namespace problems::volume
