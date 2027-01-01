// Optional static exterior for a fixed-metric, near-equilibrium star.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "grmhd_coupled.hpp"

namespace tov {

// Keep the reaction on the prescribed gas separate from ordinary floors.
// These are signed changes to the evolved grid, in geometrized units.
struct SurfaceExchange {
    double exteriorMass{}, exteriorTau{}, exteriorJ{}, transferJ{};
    std::size_t rejected{};
};

namespace surface_detail {

inline grmhd::Conserved rest(grmhd::State const &node, grmhd::Parameters const &p) {
    auto u = node.fluid;
    // Build a candidate with the current B and cleaning scalar. The existing
    // atmosphere routine supplies the EOS, magnetization cap and energy.
    if (!std::isfinite(u[grmhd::mass])) {
        throw std::domain_error("Invalid mass in a prescribed exterior cell");
    }
    u[grmhd::mass] = 0;
    valencia::applyAtmosphere(node.geometry, u, p.eos(), p.atmosphere);
    return u;
}

// 2 x 2 x 2 Lobatto points have equal quadrature weights. The high bits
// select x and y. In a mixed element keep all five matter integrals by
// sharing the exterior change in proportion to the interior mass.
inline bool redistribute(auto &element, unsigned mask, grmhd::Parameters const &p,
    double width, double volume, SurfaceExchange &exchange) {
    auto const eos = p.eos();
    if (mask == 0 || mask >= 255) {
        throw std::invalid_argument("Redistribution requires a mixed stellar element");
    }
    double sum = 0;
    std::array<double, grmhd::magnetic> excess{};
    std::array<grmhd::Conserved, 8> trial;
    for (int i = 0; i < 8; ++i) {
        auto const &node = element[i];
        auto const &v = node.fluid;
        if (mask & (1u << i)) {
            trial[i] = rest(node, p);
            for (int f = 0; f < grmhd::magnetic; ++f) {
                excess[f] += v[f] - trial[i][f];
            }
        } else {
            if (!(v[grmhd::mass] > 0) || !valencia::admissible(node.geometry, v, eos)) {
                return false;
            }
            sum += v[grmhd::mass];
            trial[i] = v;
        }
    }
    double torque = 0;
    for (int i = 0; i < 8; ++i) {
        auto const &v = element[i].fluid;
        auto &u = trial[i];
        if (!(mask & (1u << i))) {
            double const weight = v[grmhd::mass] / sum;
            for (int f = 0; f < grmhd::magnetic; ++f) {
                u[f] += weight * excess[f];
            }
            if (!(u[grmhd::mass] > 0) || !valencia::admissible(element[i].geometry, u, eos)) {
                return false;
            }
        }
        // A common translation cancels by momentum conservation.
        torque += (i / 4) * (u[1] - v[1]) - (i / 2 % 2) * (u[0] - v[0]);
    }
    exchange.transferJ += width * volume * torque;
    for (int i = 0; i < 8; ++i) {
        element[i].fluid = trial[i];
    }
    return true;
}

template <int D, int N>
class SurfaceLimiter : public valencia::detail::Limiter<D, N, grmhd::Conserved> {
    static_assert(D == 3 && N == 2);
    using Base = valencia::detail::Limiter<D, N, grmhd::Conserved>;
    std::vector<unsigned char> outside_;

    void classify(auto const &elements, grmhd::Parameters const &p) {
        outside_.assign(elements.size(), 0);
        for (std::size_t c = 0; c < elements.size(); ++c) {
            for (int i = 0; i < 8; ++i) {
                auto const &v = elements[c][i];
                if (v.fluid[0] == 0 && v.fluid[1] == 0 && v.fluid[2] == 0 &&
                    v.fluid == rest(v, p)) {
                    outside_[c] |= 1u << i;
                }
            }
        }
    }

    void constrain(auto &elements, auto const &p, int cells, double length) const {
        double const h = length / cells;
        double const volume = h * h * h / 8;
        auto &exchange = *p.exchange;
        for (std::size_t c = 0; c < elements.size(); ++c) {
            auto const mask = outside_[c];
            if (!mask) continue;
            auto &u = elements[c];
            if (mask != 255) {
                if (!redistribute(u, mask, p, h, volume, exchange)) {
                    // Leave the entire element to the ordinary limiter.
                    ++exchange.rejected;
                }
                continue;
            }
            // No stellar recipients. Account for the prescribed exterior
            // separately, even if a reset changes only tau or momentum.
            double const x = double(c / cells / cells) - .5 * cells;
            double const y = double(c / cells % cells) - .5 * cells;
            for (int i = 0; i < 8; ++i) {
                auto &v = u[i].fluid;
                auto const next = rest(u[i], p);
                exchange.exteriorMass += volume * (next[grmhd::mass] - v[grmhd::mass]);
                exchange.exteriorTau += volume * (next[grmhd::tau] - v[grmhd::tau]);
                exchange.exteriorJ += volume * h * ((y + i / 2 % 2) * v[0] - (x + i / 4) * v[1]);
                v = next;
            }
        }
    }

public:
    void finish(auto &elements, auto &scratch, int cells, auto const &p, bool initial,
        fo_ccz4::Box box) {
        if (p.exchange && !initial) {
            constrain(elements, p, cells, box.length);
        }
        Base::finish(elements, scratch, cells, p, initial, box);
        if (p.exchange && initial) {
            *p.exchange = {};
            classify(elements, p);
        }
    }
};

} // namespace surface_detail

struct StellarSystem : grmhd::Coupled {
    template <int D, int N>
    using Limiter = surface_detail::SurfaceLimiter<D, N>;

    struct Parameters : grmhd::Parameters {
        SurfaceExchange *exchange = nullptr;

        void validate() const {
            grmhd::Parameters::validate();
            if (exchange && (!fixedMetric || !limiter || !atmosphere.enabled())) {
                throw std::invalid_argument("Static exterior requires fixed geometry, limiter and atmosphere");
            }
        }
    };
};

} // namespace tov
