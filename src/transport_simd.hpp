#pragma once

#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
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
                double const change = courant * flux[f];
                next[a][f] -= change;
                next[b][f] += change;
            }
        }
    });
}

// A streaming beam can have flux = +/- u near the largest finite double.
// Use std::midpoint's scaling rule before the add/subtract. An auto-vectorized
// scalar fallback can speculatively form both sums and trip overflow traps.
template <typename State>
inline void addSplit(State& minus, State& plus, State const& u, State const& flux, double courant) {
    using cell_simd::load;
    using cell_simd::store;
    cell_simd::forEachPack<double, std::tuple_size_v<State>>([&]<typename V>(std::size_t f) {
        using std::abs;
        using std::experimental::where;
        V x = load<V>(u.data() + f), y = load<V>(flux.data() + f);
        constexpr double high = std::numeric_limits<double>::max() / 2;
        constexpr double low = std::numeric_limits<double>::min() * 2;
        auto const large = abs(x) > high || abs(y) > high;
        V scale(.5);
        if (std::experimental::any_of(large)) {
            where(large && abs(x) >= low, x) *= .5;
            where(large && abs(y) >= low, y) *= .5;
            where(large, scale) = 1.;
        }
        // On a two-cell axis plus and minus refer to the same cell.
        store(minus.data() + f, load<V>(minus.data() + f) + courant * ((x - y) * scale));
        store(plus.data() + f, load<V>(plus.data() + f) + courant * ((x + y) * scale));
    });
}

}    // namespace radiation::detail
