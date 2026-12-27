// Conservative, split M1 exchange on independent periodic Euler and radiation leaves.
#pragma once

#include <array>
#include <cstddef>

#include "amr_hydro.hpp"
#include "amr_radiation.hpp"
#include "opacities.hpp"

namespace amr {

using M1Mesh = Radiation<RadiationState<double, 3>>;

// Both meshes cover the unit cube. Either may regrid between calls. The ratio
// of their base widths must be a power of the common refinement ratio, so
// every overlap is a whole finer cell.
template <class Gas>
class RadiationHydro {
public:
    RadiationHydro(Gas& gas, M1Mesh& light, double mu, Opacities opacity, double ratio = 1);

    // The distributed adapter shares the local source and limiter below.
    class OwnerSource;

    // Apply only the implicit source, committing both fields together.
    void exchange(double dt);
    // One accepted hydro cycle, with as many transport/source steps as needed.
    double advance(double time, double finalTime, TimeStepping method = TimeStepping::synchronized);
    size_t lastRadiationCycles() const {
        return cycles_;
    }

private:
    using Modes = std::array<double, kModeSize<3, Gas::order>>;
    using Polynomial = std::array<Modes, 6>;
    using Light = RadiationState<double>;
    struct Result {
        std::array<Modes, 5> gas{};    // Momentum, total energy and tracer
        std::array<double, 4> light{};
    };

    Gas& gas_;
    M1Mesh& light_;
    double mu_;
    Opacities opacity_;
    double ratio_;
    int base_, gasOffset_, lightOffset_;
    size_t cycles_ = 0;

    RadiationHydro(Gas& gas, M1Mesh& light, double mu, Opacities opacity,
        double ratio, bool distributed);
    void storeGas(Cell g, std::array<Modes, 5>& fields);
    void storeLight(Cell r, std::array<double, 4> const& values);
    Result solve(Polynomial const& gas, Light const& light, double dt) const;
    Result visit(int level, PointD<3> x, Polynomial const* gas, Light const* light, double dt);
};

extern template class RadiationHydro<Hydro3D>;
extern template class RadiationHydro<AderHydro3D>;

}    // namespace amr
