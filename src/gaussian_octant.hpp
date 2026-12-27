// Reflected finite-volume transport for the nonnegative Gaussian octant.
// A face image is needed only while evaluating the corresponding flux.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "gray_scattering.hpp"
#include "periodic_radiation.hpp"
#include "transport_simd.hpp"
#include "volume_radiation.hpp"

namespace problems::periodic {

inline void octantM1(std::vector<radiation::detail::M1Cell> const &u,
    std::vector<radiation::detail::M1Cell> &next, int h, int mirror, double courant,
    double damping, double depth) {
    next = u;
    for (int d = 0, stride = 1; d < 3; ++d, stride *= h) {
        int const slab = h * stride;
        for (int i = 0; i < h * h * h; i += slab) {
            // For each cell the lower face must contribute before the upper face.
            for (int j = i; j < i + stride; ++j) {
                auto image = u[j + mirror * stride];
                image[d] *= -1;
                auto const low = solveRiemannProblem(image, u[j], d, depth);
                for (int f = 0; f < 4; ++f)
                    next[j][f] += courant * low[f];
            }
            if (h > 1)
                radiation::detail::m1Faces(u.data(), next.data(), i, i + stride,
                    slab - stride, d, courant, depth);
            for (int j = i + slab - stride; j < i + slab; ++j) {
                auto image = u[j];
                image[d] *= -1;
                auto const high = solveRiemannProblem(u[j], image, d, depth);
                for (int f = 0; f < 4; ++f)
                    next[j][f] -= courant * high[f];
            }
        }
    }
    for (auto &cell : next)
        for (int d = 0; d < 3; ++d)
            cell[d] *= damping;
}

template <class State>
void octantGray(std::vector<State> const &u, std::vector<State> &next, int h, int mirror,
    double courant, radiation::ScatteringFactors factors) {
    double const center = 1 - 3 * courant;
    if (!(center >= 0))
        throw std::invalid_argument("Gray transport exceeds the multidimensional CFL limit");
    for (std::size_t i = 0; i < u.size(); ++i)
        for (std::size_t f = 0; f < u[i].size(); ++f)
            next[i][f] = center * u[i][f];

    // Traverse sources in the same x-fastest order as the padded transport.
    // Evaluate each face image with its original closure. Reflecting the
    // inner cell's flux instead could change the closure's roundoff.
    std::array<int, 3> const stride{1, h, h * h};
    auto const boundary = [&](int start, int d, bool high) {
        for (int i = start; i < start + stride[d]; ++i) {
            auto image = u[i + (high ? 0 : mirror * stride[d])];
            reflectTensor(image, d);
            auto const flux = [&] {
                if constexpr (std::is_same_v<State, radiation::M4>)
                    return radiation::m4Flux(image, d);
                else if constexpr (std::is_same_v<State, radiation::M3>)
                    return radiation::m3Flux(image, d);
                else
                    return radiation::m2Flux(image, d);
            }();
            State unused{};
            radiation::detail::addSplit(high ? next[i] : unused, high ? unused : next[i],
                image, flux, courant);
        }
    };
    if (courant > 0) {
        boundary(0, 2, false);
        for (int z = 0; z < h; ++z) {
            int const plane = z * h * h;
            boundary(plane, 1, false);
            for (int y = 0; y < h; ++y) {
                int const row = plane + y * h;
                boundary(row, 0, false);
                for (int x = 0; x < h; ++x) {
                    int const i = row + x;
                    auto const flux = volume::fluxes(u[i], false);
                    std::array<int, 3> const pos{x, y, z};
                    State unused{};
                    for (int d = 0; d < 3; ++d) {
                        auto &low = pos[d] ? next[i - stride[d]] : unused;
                        auto &high = pos[d] + 1 < h ? next[i + stride[d]] : unused;
                        radiation::detail::addSplit(low, high, u[i], flux[d], courant);
                    }
                }
                boundary(row + h - 1, 0, true);
            }
            boundary(plane + (h - 1) * h, 1, true);
        }
        boundary((h - 1) * h * h, 2, true);
    }
    for (auto &cell : next) {
        for (std::size_t f = 1; f < cell.size(); ++f)
            cell[f] *= factors.damping;
        double const scattered = factors.fraction * cell[0];
        double const isotropic = scattered / 3;
        cell[4] += isotropic;
        cell[7] += isotropic;
        if constexpr (std::is_same_v<State, radiation::M4>)
            radiation::addIsotropicFourth(cell, scattered);
    }
}

}    // namespace problems::periodic
