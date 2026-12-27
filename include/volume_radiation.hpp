// Cartesian gray finite-volume transport. Moments are ordered (E, H, P, Q, R).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "gray_state.hpp"
#include "radiation_plane.hpp"
#include "radiation_problems.hpp"
#include "volume_radiation_setup.hpp"

namespace problems::volume {

using Index = std::array<int, 3>;
using plane::add;
using plane::M1;
using radiation::M2;
using radiation::M3;
using radiation::M4;

struct Box {
    Index n;
    Point h;
    Index stride;

    Box(Index count, Point length)
      : n(count)
      , stride{1, n[0], n[0] * n[1]} {
        for (int d = 0; d < 3; ++d) {
            h[d] = length[d] / n[d];
        }
    }

    int size() const {
        return stride[2] * n[2];
    }
    Index index(int i) const {
        return {i % n[0], i / n[0] % n[1], i / stride[2]};
    }
    double step() const {
        return .8 / (1 / h[0] + 1 / h[1] + 1 / h[2]);
    }
};

template <class U>
void isotropic(U& u, double e) {
    u[0] += e;
    if constexpr (std::tuple_size_v<U> > 4) {
        u[4] += e / 3;
        u[7] += e / 3;
    }
    if constexpr (std::is_same_v<U, M4>) {
        radiation::addIsotropicFourth(u, e);
    }
}

template <class U>
std::array<U, 3> fluxes(U const& u, bool slab) {
    if (u[0] == 0) {
        return {};
    }
    std::array<U, 3> f;
    if constexpr (std::is_same_v<U, M1>) {
        RadiationState<double, 3> const state({u[1], u[2], u[3], u[0]});
        for (int d = 0; d < 3; ++d) {
            auto const v = state.flux(d);
            f[d] = {v[3], v[0], v[1], v[2]};
        }
    } else if constexpr (std::is_same_v<U, M2>) {
        auto const q = slab ? radiation::closeM2Slab(u) : radiation::closeM2(u);
        for (int d = 0; d < 3; ++d) {
            f[d] = radiation::m2Flux(u, q, d);
        }
    } else if constexpr (std::is_same_v<U, M4>) {
        auto const s = slab ? radiation::closeM4Slab(u) : radiation::closeM4(u);
        for (int d = 0; d < 3; ++d) {
            f[d] = radiation::m4Flux(u, s, d);
        }
    } else {
        auto const r = slab ? radiation::closeM3Slab(u) : radiation::closeM3(u);
        for (int d = 0; d < 3; ++d) {
            f[d] = radiation::m3Flux(u, r, d);
        }
    }
    return f;
}

// Reflect the entire angular distribution, including mixed moments.
template <class U>
U mirror(U u, int d) {
    constexpr int odd[] = {0, 1, 2, 4, 0, 3, 5, 0, 6, 1, 2, 4, 1, 7, 2, 4,
        0, 3, 5, 0, 6, 3, 5, 0, 6};
    for (std::size_t k = 1; k < u.size(); ++k) {
        if (odd[k] & (1 << d)) {
            u[k] = -u[k];
        }
    }
    return u;
}

// Marshak data are axially symmetric about x. Reconstruct the transverse
// traces of the half-range flux, then orient it along the outward normal.
template <class U>
U marshakFace(U const& u, int sign, double bath) {
    U f{};
    if constexpr (std::is_same_v<U, M1>) {
        auto const v = marshakFlux(Moments({u[1], u[0]}), sign, bath);
        f[0] = v[1];
        f[1] = v[0];
    } else {
        auto const v = [&] {
            if constexpr (std::is_same_v<U, M3>) {
                return radiation::outgoingM3Slab(u[0], u[1], u[4], u[9], sign);
            } else {
                return radiation::outgoingM2Slab(u[0], u[1], u[4], sign);
            }
        }();
        f[0] = v[0] - sign * bath / 4;
        f[1] = v[1] + bath / 6;
        f[4] = v[2] - sign * bath / 8;
        f[7] = (f[0] - f[4]) / 2;
        if constexpr (std::is_same_v<U, M3>) {
            f[9] = v[3] + bath / 10;
            f[12] = (f[1] - f[9]) / 2;
        }
    }
    for (double& component : f) {
        component *= sign;
    }
    return f;
}

template <class U>
bool admissible(U const& u, bool slab) {
    if constexpr (std::is_same_v<U, M1>) {
        return u[0] >= std::hypot(u[1], u[2], u[3]) * (1 - radiation::kMomentRoundoff<double>);
    } else if constexpr (std::is_same_v<U, M2>) {
        return GrayState<double, 3, 2>(u).realizable();
    } else if constexpr (std::is_same_v<U, M4>) {
        return radiation::m4Realizable(u, slab);
    } else {
        return radiation::m3Realizable(u, slab);
    }
}

// Unsplit GLF. One inversion supplies all six faces. The boundary callback
// returns a numerical flux pointing out of the box. Its integral is counted
// in the same units as gas energy + (c/chat) E.
template <class U, class BoundaryFlux>
long double transport(Box const& box, std::vector<U> const& old, std::vector<U>& next,
    std::vector<double> const& chi, std::array<bool, 3> periodic, double dt, double ratio,
    bool slab, BoundaryFlux const& face) {
    Point const lambda{dt / (ratio * box.h[0]), dt / (ratio * box.h[1]), dt / (ratio * box.h[2])};
    // Cancel equal transverse face pairs exactly for planar data. The
    // check is repeated at each stage, so any perturbation takes the
    // full three-direction path.
    int const n = box.n[0];
    bool const uniform = slab && periodic[1] && periodic[2] &&
        std::equal(old.begin() + n, old.end(), old.begin()) &&
        (chi.empty() || std::equal(chi.begin() + n, chi.end(), chi.begin()));
    double const center = uniform ? 1 - lambda[0] : 1 - lambda[0] - lambda[1] - lambda[2];
    if (!(center >= 0)) {
        throw std::runtime_error("Volume radiation CFL exceeded");
    }
    for (int i = 0; i < box.size(); ++i) {
        for (std::size_t k = 0; k < old[i].size(); ++k) {
            next[i][k] = center * old[i][k];
        }
    }
    // Reuse an identical inversion across transverse copies of a planar
    // state. The stencil still visits every cell.
    std::vector<std::array<U, 3>> cache(slab ? box.n[0] : 0);
    long double net = 0;
    for (int i = 0; i < box.size(); ++i) {
        auto const pos = box.index(i);
        auto const& u = old[i];
        auto const f = slab && i >= box.n[0] && u == old[pos[0]] ?
            cache[pos[0]] : fluxes(u, slab);
        if (slab && i < box.n[0]) {
            cache[i] = f;
        }
        for (int d = 0; d < (uniform ? 1 : 3); ++d) {
            for (int sign : {-1, 1}) {
                int const step = sign * box.stride[d];
                bool const edge = pos[d] == (sign > 0 ? box.n[d] - 1 : 0);
                int const j = i + step - (edge ? step * box.n[d] : 0);
                if (edge && !periodic[d]) {
                    auto const outward = face(i, pos, d, sign, u, f[d]);
                    add(next[i], .5 * lambda[d], u);
                    add(next[i], .5 * sign * lambda[d], f[d]);
                    add(next[i], -lambda[d], outward);
                    net -= dt / box.h[d] * outward[0];
                } else {
                    add(next[j], .5 * lambda[d], u);
                    add(next[j], .5 * sign * lambda[d], f[d]);
                    if (!chi.empty() && u[0] > old[j][0]) {
                        // Reduce just the isotropic energy jump in thick
                        // cells, provided the donating half-state admits it.
                        double const tau = box.h[d] * std::min(chi[i], chi[j]);
                        if (tau > 1) {
                            double const loss = (u[0] - old[j][0]) * (1 - 1 / (tau * tau));
                            U donor = u;
                            add(donor, sign, f[d]);
                            isotropic(donor, -loss);
                            if (admissible(donor, slab)) {
                                isotropic(next[j], -.5 * lambda[d] * loss);
                                isotropic(next[i], .5 * lambda[d] * loss);
                            }
                        }
                    }
                }
            }
        }
    }
    return net;
}

}    // namespace problems::volume
