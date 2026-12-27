// Backward Euler relaxation toward an isotropic distribution at fixed E.
#pragma once

namespace radiation {

struct ScatteringFactors {
    double damping;
    double fraction;
};

// Keep the small term in each limit. The reciprocal can round to one
// in thin cells. In thick cells the subtraction is well conditioned
// and also handles an infinite optical depth without multiplying by zero.
inline ScatteringFactors scatteringFactors(double depth) {
    double const damping = 1 / (1 + depth);
    return {damping, depth < 1 ? depth * damping : 1 - damping};
}

}    // namespace radiation
