// Cell-local ADER transport of a passive partial density.
#pragma once

#include <array>
#include <cstddef>
#include <type_traits>

#include "ader.hpp"

namespace species {

// The gas predictor supplies the velocity at every space-time node. Reuse
// those velocities across species and the same time and space operators
// as the gas continuity equation in ader::Predictor.
template <typename V, int D, int Order, Degree degree, template <typename> class State>
struct AderCell {
    using Gas = ader::Predictor<V, D, Order, degree, State>;
    using Volume = typename Gas::Volume;
    using Spatial = typename Gas::Spatial;
    using Kernels = DgKernels<V, D + 1, Order, kSolverQuadrature, degree>;
    using Nodes = typename Kernels::Nodes;
    using Modes = std::array<V, kModeSize<D, Order, degree>>;
    using Polynomial = std::array<V, Volume::kModes>;

    template <typename Motion>
    AderCell(typename Gas::Polynomial const& gas, double dtOverDx, Motion const& motion)
      : dtOverDx_(dtOverDx) {
        if constexpr (Order > 1) {
            Nodes rho;
            Kernels::synthesize(gas.getDensity(), rho);
            for (int d = 0; d < D; ++d)
                Kernels::synthesize(gas.getMomentum(d), velocity_[d]);
            for (int i = 0; i < Gas::kNodes; ++i) {
                V const inverse = V(1) / rho[i];
                for (int d = 0; d < D; ++d) {
                    if constexpr (!std::is_same_v<Motion, std::nullptr_t>)
                        velocity_[d][i] -= motion.template speed<false>(d, i) * rho[i];
                    velocity_[d][i] *= inverse;
                }
            }
        }
    }

    V velocity(int d, int i) const {
        return velocity_[d][i];
    }

    // Retain the predicted space-time modes for the face solve and add
    // just the time-averaged weak volume term to the spatial coefficients.
    Polynomial predict(Modes& update) const {
        Polynomial base{};
        for (std::size_t m = 0; m < update.size(); ++m)
            base[Volume::average[m]] = update[m];
        auto q = base;
        if constexpr (Order > 1) {
            for (int sweep = 1; sweep < Order; ++sweep) {
                Polynomial divergence{};
                fluxes(q, [&](int d, Nodes& flux) {
                    dgAnalyzeInPlace<V, D + 1, Order, kSolverQuadrature, degree>(flux);
                    Gas::addDerivative(divergence, flux, d);
                });
                q = base;
                Gas::integrate(q, divergence, -dtOverDx_);
            }
            fluxes(q, [&](int d, Nodes& flux) {
                dgAnalyzeDerivativeInPlace<V, D + 1, Order, kSolverQuadrature, degree>(d + 1, flux);
                for (int j = 0; j < kDerivativeSize<D, Order, degree>; ++j) {
                    int const index = degree == Degree::tensor ? j : Volume::average[j];
                    update[Spatial::pairs[d][j].high] += (2 * dtOverDx_) * flux[index];
                }
            });
        }
        return q;
    }

private:
    void fluxes(Polynomial const& q, auto const& consume) const {
        Nodes partial, flux;
        Kernels::synthesize(q, partial);
        for (int d = 0; d < D; ++d) {
            for (int i = 0; i < Gas::kNodes; ++i)
                flux[i] = velocity_[d][i] * partial[i];
            consume(d, flux);
        }
    }

    std::array<Nodes, Order == 1 ? 0 : D> velocity_;
    double dtOverDx_;
};

}    // namespace species
