// The production angular kernel uses runtime degree. This adapter supplies
// the fixed-size state needed by the experimental cell predictor.
#pragma once

#include <array>

#include "pn_slab.hpp"

namespace experiment {

template <int degree>
struct Moments : std::array<double, degree + 1> {
    static constexpr int kEnergyIndex = 0;
    static constexpr int fieldCount() {
        return degree + 1;
    }

    static radiation::PnSlab const& angular() {
        static radiation::PnSlab const solver(degree);
        return solver;
    }

    Moments flux(int) const {
        Moments out;
        angular().flux(*this, out);
        return out;
    }

    friend Moments solveRiemannProblem(Moments const& a, Moments const& b, int) {
        Moments out;
        angular().upwind(a, b, out);
        return out;
    }
};

}    // namespace experiment
