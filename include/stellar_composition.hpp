// Project the transported partial densities to ion and electron numbers.
#pragma once

#include <array>
#include <cstddef>
#include <experimental/simd>

#include "options.hpp"

namespace stellar_eos {

template <typename T = double>
chemistry::Plasma<T> fixedPlasma() {
    auto const& h = getOptions().hydro;
    return {T(h.abar), T(h.zbar)};
}

// Sample one species at a time. Storage scales with the quadrature rule,
// independent of the number of advected fields. The caller supplies the same
// reconstruction and time prediction as for the corresponding gas states.
template <typename V, std::size_t Q>
auto projectPlasma(auto const& sample) {
    std::array<chemistry::Plasma<V>, Q> result{};
    auto const& h = getOptions().hydro;
    if (!h.localPlasma()) {
        result.fill(fixedPlasma<V>());
        return result;
    }
    auto const& c = h.composition;
    if (c.size() == 1) {
        auto const& w = c.abundances(0);
        result.fill({V(1 / w.nuclei), V(w.protons / w.nuclei)});
        return result;
    }
    std::array<V, Q> mass{}, ions{}, electrons{};
    for (std::size_t s = 0; s < c.size(); ++s) {
        auto const& w = c.abundances(s);
        auto values = sample(s);
        for (std::size_t q = 0; q < Q; ++q) {
            // A predictor at a hanging face can overshoot before reflux.
            // Do not modify the conservative transport fields.
            V x = values[q];
            std::experimental::where(x < 0, x) = V(0);
            mass[q] += x;
            ions[q] += x * w.nuclei;
            electrons[q] += x * w.protons;
        }
    }
    for (std::size_t q = 0; q < Q; ++q) {
        // Never divide by a failed reconstruction. A zero composition makes
        // the ordinary Helmholtz admissibility test reject that lane.
        V divisor = ions[q];
        std::experimental::where(!(divisor > 0), divisor) = V(1);
        result[q] = {mass[q] / divisor, electrons[q] / divisor};
    }
    return result;
}

}    // namespace stellar_eos
