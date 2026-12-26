#pragma once

#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <numeric>
#include <tuple>

#include "box.hpp"
#include "radiation_state.hpp"
#include "simd.hpp"

namespace radiation::detail {

using M1Cell = RadiationState<double, 3>;

// The two ranges contain consecutive left and right states. They may overlap
// each other, but the input and output grids are distinct. Only the Riemann
// solves are independent. Scatter in face order even across a periodic seam.
inline void m1Faces(M1Cell const* u, M1Cell* next, int left, int right, int count, int axis,
    double courant, double tau) {
    forEachSimd<double>(Box<1, int>(count), [&]<typename V>(auto const& index) {
        int const a = left + index[0], b = right + index[0];
        if constexpr (std::experimental::is_simd_v<V>) {
            auto const gather = [&](int start) {
                RadiationState<V, 3> state;
                for (int f = 0; f < M1Cell::kFields; ++f) {
                    state[f] = V([&](auto lane) { return u[start + lane][f]; });
                }
                return state;
            };
            auto const flux = solveRiemannProblem(gather(a), gather(b), axis, V(tau));
            for (int f = 0; f < M1Cell::kFields; ++f) {
                V const change = courant * flux[f];
                for (std::size_t lane = 0; lane < V::size(); ++lane) {
                    next[a + lane][f] -= change[lane];
                    next[b + lane][f] += change[lane];
                }
            }
        } else {
            auto const flux = solveRiemannProblem(u[a], u[b], axis, tau);
            for (int f = 0; f < M1Cell::kFields; ++f) {
                next[a][f] -= courant * flux[f];
                next[b][f] += courant * flux[f];
            }
        }
    });
}

// A streaming beam can have flux = +/- u near the largest finite double.
// Keep std::midpoint's overflow and underflow behavior in exceptional packs.
template <typename State>
inline void addSplit(State& minus, State& plus, State const& u, State const& flux, double courant) {
    using cell_simd::load;
    using cell_simd::store;
    cell_simd::forEachPack<double, std::tuple_size_v<State>>([&]<typename V>(std::size_t f) {
        if constexpr (std::experimental::is_simd_v<V>) {
            V const x = load<V>(u.data() + f), y = load<V>(flux.data() + f);
            constexpr double halfMax = std::numeric_limits<double>::max() / 2;
            if (std::experimental::all_of(abs(x) <= halfMax && abs(y) <= halfMax)) {
                // On a two-cell axis plus and minus refer to the same cell.
                store(minus.data() + f, load<V>(minus.data() + f) + courant * ((x - y) * .5));
                store(plus.data() + f, load<V>(plus.data() + f) + courant * ((x + y) * .5));
                return;
            }
        }
        auto const scalar = [&](std::size_t i) {
            minus[i] += courant * std::midpoint(u[i], -flux[i]);
            plus[i] += courant * std::midpoint(u[i], flux[i]);
        };
        if constexpr (std::experimental::is_simd_v<V>) {
            for (std::size_t lane = 0; lane < V::size(); ++lane) {
                scalar(f + lane);
            }
        } else {
            scalar(f);
        }
    });
}

}    // namespace radiation::detail
