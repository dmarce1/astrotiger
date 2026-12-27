// Physical boundaries and uniform vertical gravity for the two-dimensional Euler grid.
#pragma once

#include <array>
#include <cstddef>

#include "euler_state.hpp"

struct HydroBoundary {
    using State = EulerStateHLLC<double, 2>;
    using Inflow = EulerState<double, 2> (*)(std::array<double, 2> const&, double);

    Inflow inflow = nullptr;    // Supersonic inflow on all four sides.
    bool reflectY = false;      // Periodic x with slip walls at both y boundaries.
    double gravity = 0;
    double time = 0;
    double work = 0;            // Accumulated change in the sum of cell-average gas energies.

    bool physical(int dim) const {
        return inflow || (dim == 1 && reflectY);
    }

    // A wall mirrors each ghost layer. A stencil wider than the domain
    // may cross both walls. Inflow still uses the nearest interior mean.
    int ghostIndex(int x, int width) const {
        if (inflow)
            return x < 0 ? 0 : width - 1;
        while (x < 0 || x >= width)
            x = x < 0 ? -1 - x : width - 1 - (x - width);
        return x;
    }

    State flux(State const& inside, std::array<double, 2> const& x, int dim, int side) const {
        if (inflow) {
            // All characteristics enter the domain, so the exterior state fixes the flux.
            return inflow(x, time).flux(dim);
        }
        auto outside = inside;
        outside[dim] = -inside[dim];
        return side < 0 ? solveRiemannProblem(outside, inside, dim) :
                          solveRiemannProblem(inside, outside, dim);
    }

    // Use one-sided limiter data at inflow, independent of the face flux.
    // At a wall reverse the normal momentum in the neighboring data and continue
    // dp/dy = rho g across a wall so minmod retains the equilibrium slope.
    void ghost(auto& edge, int dim, int offset, double dx, int modes, auto powers) const {
        if (inflow) {
            return;
        }
        // Each reflection changes the cell index by an odd distance.
        bool const reflected = offset % 2 != 0;
        for (int m = 0; m < modes; ++m) {
            auto const p = powers(m);
            // Reflection reverses the normal coordinate of the polynomial
            // as well as the normal component of the momentum.
            bool const odd = p[dim] % 2 != 0;
            for (int f = 0; f < State::fieldCount(); ++f) {
                if (reflected && odd != (f == dim)) {
                    edge[f][m] *= -1.0;
                }
            }
            // The equilibrium pressure gradient continues through the wall.
            // The mean correction spans the full donor-to-ghost distance.
            if (gravity != 0 && p[1 - dim] == 0 && p[dim] <= 1) {
                double const factor = (p[dim] == 0 ? offset : int(reflected)) * dx * gravity;
                edge[3][m] += (factor * State::kInverseGammaMinusOne) * edge.getDensity()[0];
            }
        }
    }

    double addSource(auto& increment, auto const& state, double dt) const {
        if (gravity == 0) {
            return 0;
        }
        // Constant acceleration acts diagonally on every DG mode. Adiabatic
        // acceleration does no heating and leaves the entropy tracer alone.
        double const dv = dt * gravity;
        for (std::size_t m = 0; m < state[1].size(); ++m) {
            increment[1][m] += dv * state.getDensity()[m];
            increment[3][m] += dv * state[1][m];
        }
        return dv * state[1][0].sum();
    }
};
