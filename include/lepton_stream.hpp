// Periodic free streaming of lab-frame lepton moments on one speed shell.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "lepton_faces.hpp"
#include "lepton_transport.hpp"
#include "m2_closure.hpp"
#include "m3_closure.hpp"
#include "m4_closure.hpp"
#include "multigroup.hpp"

namespace radiation::leptons {

// One entropy solve per direction distribution, including the analytic
// Levermore pressure for rank one. The same closure serves all spatial axes.
template <int dimensions, int rank>
inline auto closeShell(typename MultigroupExchange<rank>::Moments const& u) {
    if constexpr (rank == 1) {
        if (u[0] == 0) {
            return 2.;
        }
        double const x = u[1] / u[0], y = u[2] / u[0], z = u[3] / u[0];
        return std::sqrt(std::max(1., 4 - 3 * (x * x + y * y + z * z)));
    } else if constexpr (rank == 2) {
        return dimensions == 1 ? closeM2Slab(u) : closeM2(u);
    } else if constexpr (rank == 3) {
        return dimensions == 1 ? closeM3Slab(u) : closeM3(u);
    } else {
        return dimensions == 1 ? closeM4Slab(u) : closeM4(u);
    }
}

template <int rank>
inline auto shellFlux(typename MultigroupExchange<rank>::Moments const& u,
    auto const& closure, int d) {
    if constexpr (rank == 1) {
        State flux{u[1 + d]};
        if (u[0] > 0) {
            double const scale = (3 / (2 + closure)) * (u[1 + d] / u[0]);
            for (int j = 1; j < 4; ++j) {
                flux[j] = scale * u[j];
            }
            flux[1 + d] += u[0] * ((closure - 1) / 3);
        }
        return flux;
    } else if constexpr (rank == 2) {
        return m2Flux(u, closure, d);
    } else if constexpr (rank == 3) {
        return m3Flux(u, closure, d);
    } else {
        return m4Flux(u, closure, d);
    }
}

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
        for (std::size_t i = 0; i < count; ++i) {
            for (std::size_t f = 0; f < initial[i].size(); ++f) {
                next[i][f] = center * initial[i][f];
            }
        }
        // Close once per donor, then send the moments of (1 +/- n_d) f
        // to its neighbors. Both split distributions are nonnegative.
        for (std::size_t i = 0; i < count; ++i) {
            auto const& u = initial[i];
            auto const closure = closeShell<dimensions, rank>(u);
            // Box::flatten uses the last coordinate as the fastest index.
            std::size_t stride = 1;
            for (int d = dimensions - 1; d >= 0; --d) {
                auto const x = i / stride % width;
                auto& lo = next[x ? i - stride : i + (width - 1) * stride];
                auto& hi = next[x + 1 < width ? i + stride : i - (width - 1) * stride];
                auto const flux = shellFlux<rank>(u, closure, d);
                for (std::size_t f = 0; f < u.size(); ++f) {
                    // Evaluate both faces from the same donor before either store.
                    // The two destinations coincide on a two-cell periodic axis.
                    double const low = weightedFace(u[f], -flux[f], courant);
                    double const high = weightedFace(u[f], flux[f], courant);
                    lo[f] += low;
                    hi[f] += high;
                }
                stride *= width;
            }
        }
    }
}

}    // namespace radiation::leptons
