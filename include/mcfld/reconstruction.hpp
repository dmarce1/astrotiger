#pragma once

#include <limits>

#include "mcfld/core.hpp"

namespace mcfld {

// Primitive slopes are full-cell changes, not derivatives per unit length.
// Keeping their dimensions equal to the fields makes the polynomial naturally
// use dimensionless local coordinates xi=(x-center)/h in [-1/2,1/2].
struct HydroPrimitive {
    Density density{};
    VelocityVector velocity{};
    Pressure pressure{};
    EnergyDensity radiation{};
    // Pressure-root primitive q=P_ref*(P/P_ref)^(1/gamma). Its advected
    // specific value q/rho is an entropy power. Fixed pressure normalization
    // keeps q in energy density and constant across an isobaric contact.
    EnergyDensity pressureRoot{};
};
using HydroSlopes = std::array<HydroPrimitive, 3>;

inline HydroPrimitive makeHydroPrimitive(
    Conserved const& gas, double gamma, EnergyDensity radiation = {}) {
    return {gas.density,
        {gas.momentum[0] / gas.density, gas.momentum[1] / gas.density,
            gas.momentum[2] / gas.density},
        pressure(gas, gamma), radiation,
        make<Pressure>(1.0) *
            std::pow(static_cast<double>(pressure(gas, gamma) / make<Pressure>(1.0)), 1.0 / gamma)};
}

namespace detail {

    template <class Quantity>
    Quantity minmod(Quantity a, Quantity b, Quantity c) {
        if (a > Quantity{} && b > Quantity{} && c > Quantity{}) {
            return std::min({a, b, c});
        }
        if (a < Quantity{} && b < Quantity{} && c < Quantity{}) {
            return std::max({a, b, c});
        }
        return {};
    }

    template <class Operation>
    HydroPrimitive combinePrimitives(
        HydroPrimitive const& left, HydroPrimitive const& right, Operation operation) {
        HydroPrimitive result;
        result.density = operation(left.density, right.density);
        for (size_t axis = 0; axis < 3; ++axis) {
            result.velocity[axis] = operation(left.velocity[axis], right.velocity[axis]);
        }
        result.pressure = operation(left.pressure, right.pressure);
        result.radiation = operation(left.radiation, right.radiation);
        result.pressureRoot = operation(left.pressureRoot, right.pressureRoot);
        return result;
    }

    inline HydroPrimitive primitiveOffset(
        HydroPrimitive const& center, HydroPrimitive const& slope, double offset) {
        return combinePrimitives(
            center, slope, [offset](auto value, auto change) { return value + offset * change; });
    }

}    // namespace detail

struct HydroReconstruction {
    std::vector<HydroPrimitive> states;
    std::vector<HydroSlopes> slopes;

    // Evaluate the linear polynomial at local dimensionless cell coordinates.
    // The original hydro limiter guarantees physical axis-face states, but a
    // multidimensional corner may still be nonphysical. Derived material
    // polynomials must enforce their own positivity over the entire cell.
    HydroPrimitive evaluate(size_t cell, Vec3 const& normalizedOffset) const {
        HydroPrimitive result = states[cell];
        for (size_t axis = 0; axis < 3; ++axis) {
            result = detail::primitiveOffset(result, slopes[cell][axis], normalizedOffset[axis]);
        }
        return result;
    }

    HydroPrimitive face(size_t cell, int axis, double side) const {
        return detail::primitiveOffset(states[cell], slopes[cell][axis], 0.5 * side);
    }
};

// The same monotonized-central primitive reconstruction drives gas fluxes and
// material-opacity polynomials. Radiation slopes vanish across MC interfaces;
// reflective ghosts reverse normal velocity, while outflow ghosts copy it.
inline HydroReconstruction reconstructHydro(Grid const& grid, Config const& config,
    std::vector<Conserved> const& gas, std::vector<EnergyDensity> const& radiation,
    bool secondOrder = true) {
    HydroReconstruction result{
        std::vector<HydroPrimitive>(grid.size()), std::vector<HydroSlopes>(grid.size())};
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        result.states[cell] = makeHydroPrimitive(
            gas[cell], config.gamma, grid.diffusion[cell] ? radiation[cell] : EnergyDensity{});
    }
    if (secondOrder && !grid.mesh) {
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            for (int axis = 0; axis < 3; ++axis) {
                int const low = grid.neighbor(cell, axis, -1, config.boundary);
                int const high = grid.neighbor(cell, axis, 1, config.boundary);
                HydroPrimitive left =
                    low < 0 ? result.states[cell] : result.states[static_cast<size_t>(low)];
                HydroPrimitive right =
                    high < 0 ? result.states[cell] : result.states[static_cast<size_t>(high)];
                if (config.boundary == Boundary::reflecting) {
                    if (low < 0) {
                        left.velocity[axis] = -left.velocity[axis];
                    }
                    if (high < 0) {
                        right.velocity[axis] = -right.velocity[axis];
                    }
                }
                HydroPrimitive const backward = detail::combinePrimitives(
                    result.states[cell], left, [](auto a, auto b) { return a - b; });
                HydroPrimitive const forward = detail::combinePrimitives(
                    right, result.states[cell], [](auto a, auto b) { return a - b; });
                result.slopes[cell][axis] =
                    detail::combinePrimitives(backward, forward, [](auto back, auto front) {
                        return detail::minmod(2.0 * back, 0.5 * (back + front), 2.0 * front);
                    });
                // Separate density and pressure limiting can make P/rho
                // vanish at a cold, fast-moving surface even though every
                // stencil cell has a finite temperature. Limit these two
                // primitive slopes together to retain the stencil's bounds
                // on specific pressure at both faces.
                auto const& center = result.states[cell];
                SpecificEnergy const minimum = std::min({left.pressure / left.density,
                    center.pressure / center.density, right.pressure / right.density});
                SpecificEnergy const maximum = std::max({left.pressure / left.density,
                    center.pressure / center.density, right.pressure / right.density});
                auto& slope = result.slopes[cell][axis];
                Pressure const lowExcursion = 0.5 * abs(slope.pressure - minimum * slope.density);
                Pressure const highExcursion = 0.5 * abs(maximum * slope.density - slope.pressure);
                // At constant P/rho the differences below cancel exactly
                // in arithmetic, but independent reconstructed quantities
                // can differ by a few rounding errors. Keep these affine
                // isothermal slopes rather than treating that residual as
                // a physical violation of a zero-width ratio interval.
                Pressure const lowRoundoff = 16.0 * std::numeric_limits<double>::epsilon() *
                    std::max(abs(center.pressure), abs(minimum * center.density));
                Pressure const highRoundoff = 16.0 * std::numeric_limits<double>::epsilon() *
                    std::max(abs(center.pressure), abs(maximum * center.density));
                Pressure const lowAllowance =
                    std::max(Pressure{}, center.pressure - minimum * center.density) + lowRoundoff;
                Pressure const highAllowance =
                    std::max(Pressure{}, maximum * center.density - center.pressure) + highRoundoff;
                double ratioScale = 1.0;
                if (lowExcursion > lowAllowance) {
                    ratioScale =
                        std::min(ratioScale, static_cast<double>(lowAllowance / lowExcursion));
                }
                if (highExcursion > highAllowance) {
                    ratioScale =
                        std::min(ratioScale, static_cast<double>(highAllowance / highExcursion));
                }
                slope.density *= ratioScale;
                slope.pressure *= ratioScale;
                // Applying the same homogeneous limiter to q preserves
                // q/rho when it is constant across an isentropic stencil.
                slope.pressureRoot *= ratioScale;
                // Streaming census energy is not an isotropic pressure.
                if (!grid.diffusion[cell] ||
                    (low >= 0 && !grid.diffusion[static_cast<size_t>(low)]) ||
                    (high >= 0 && !grid.diffusion[static_cast<size_t>(high)])) {
                    result.slopes[cell][axis].radiation = EnergyDensity{};
                }
                // Preserve hydro's original first-order fallback on either
                // nonphysical axis face; do not modify neighboring slopes.
                HydroPrimitive const minus = result.face(cell, axis, -1.0);
                HydroPrimitive const plus = result.face(cell, axis, 1.0);
                if (!(minus.density > Density{} && minus.pressure > Pressure{} &&
                        minus.radiation >= EnergyDensity{} &&
                        minus.pressureRoot > EnergyDensity{} && plus.density > Density{} &&
                        plus.pressure > Pressure{} && plus.radiation >= EnergyDensity{} &&
                        plus.pressureRoot > EnergyDensity{})) {
                    result.slopes[cell][axis] = {};
                }
            }
        }
    }
    return result;
}

inline HydroReconstruction reconstructHydro(
    Grid const& grid, Config const& config, bool secondOrder = true) {
    return reconstructHydro(grid, config, grid.gas, grid.radiation, secondOrder);
}

}    // namespace mcfld
