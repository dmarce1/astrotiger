// Periodic free streaming of lab-frame lepton moments on one speed shell.
#pragma once

#include <algorithm>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "lepton_transport.hpp"
#include "m2_closure.hpp"
#include "m3_closure.hpp"
#include "m4_closure.hpp"
#include "multigroup.hpp"

namespace radiation::leptons {

// The angular variable is the unit momentum direction. The shell speed
// c p/gamma is already in courant, so the unit-speed radiation moment
// fluxes apply unchanged. Input and output buffers must be disjoint.
template <int dimensions, int rank>
inline void streamRank(std::span<typename MultigroupExchange<rank>::Moments const> initial,
    std::span<typename MultigroupExchange<rank>::Moments> next, std::size_t width, double courant) {
    static_assert(dimensions >= 1 && dimensions <= 3);
    if (width == 0 || initial.size() != next.size() || initial.data() == next.data() ||
        !(courant >= 0 && dimensions * courant <= 1 + 1e-13)) {
        throw std::invalid_argument("Invalid lepton transport grid or time step");
    }
    std::size_t count = 1;
    for (int d = 0; d < dimensions; ++d) {
        if (count > initial.size() / width) {
            throw std::invalid_argument("Expected a Cartesian lepton grid");
        }
        count *= width;
    }
    if (count != initial.size()) {
        throw std::invalid_argument("Expected a Cartesian lepton grid");
    }
    if (width == 1 || courant == 0) {
        std::copy(initial.begin(), initial.end(), next.begin());
        return;
    }
    if constexpr (rank == 1) {
        stream<dimensions>(initial, next, width, courant);
    } else {
        double const center = std::max(0., 1 - dimensions * courant);
        double const side = .5 * courant;
        for (std::size_t i = 0; i < count; ++i) {
            for (std::size_t f = 0; f < initial[i].size(); ++f) {
                next[i][f] = center * initial[i][f];
            }
        }
        // Close once per donor, then send the moments of (1 +/- n_d) f
        // to its neighbors. Both split distributions are nonnegative.
        for (std::size_t i = 0; i < count; ++i) {
            auto const& u = initial[i];
            auto const closure = [&] {
                if constexpr (rank == 2) {
                    return dimensions == 1 ? closeM2Slab(u) : closeM2(u);
                } else if constexpr (rank == 3) {
                    return dimensions == 1 ? closeM3Slab(u) : closeM3(u);
                } else {
                    return dimensions == 1 ? closeM4Slab(u) : closeM4(u);
                }
            }();
            // Box::flatten uses the last coordinate as the fastest index.
            std::size_t stride = 1;
            for (int d = dimensions - 1; d >= 0; --d) {
                auto const x = i / stride % width;
                auto& lo = next[x ? i - stride : i + (width - 1) * stride];
                auto& hi = next[x + 1 < width ? i + stride : i - (width - 1) * stride];
                auto const flux = [&] {
                    if constexpr (rank == 2) {
                        return m2Flux(u, closure, d);
                    } else if constexpr (rank == 3) {
                        return m3Flux(u, closure, d);
                    } else {
                        return m4Flux(u, closure, d);
                    }
                }();
                for (std::size_t f = 0; f < u.size(); ++f) {
                    lo[f] += side * (u[f] - flux[f]);
                    hi[f] += side * (u[f] + flux[f]);
                }
                stride *= width;
            }
        }
    }
}

}    // namespace radiation::leptons
