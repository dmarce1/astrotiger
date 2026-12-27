// Integrate the local source on the same spatial polynomial as the hydro state.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "nuclear_hydro.hpp"
#include "options.hpp"
#include "species.hpp"

namespace nuclear {

inline void initializeMixture(int i, int width, std::span<double> x) {
    auto const& b = getOptions().burn;
    if (b.hydro) {
        if (x.size() != b.initial.size())
            throw std::invalid_argument("Missing initial nuclear composition");
        std::ranges::copy(b.initial, x.begin());
    } else {
        species::bands(i, width, x);
    }
}

// Advance each quadrature point at fixed density and momentum. Only the
// species and the heat increment are projected back onto the modal basis.
template <int D, int P, Degree G, typename Reject>
double react(auto& gas, species::Block& species, double dt, bool before) {
    // Sample only the points covered by the hydro realizability check.
    constexpr auto rule = kSolverQuadrature;
    constexpr int M = kModeSize<D, P, G>;
    constexpr int Q = kNodeSize<D, P, rule>;
    auto const& b = getOptions().burn;
    auto const n = b.slot.size();
    if (!n || n != std::size_t(species.count) || species.cells != gas[D][0].size())
        throw std::invalid_argument("Inconsistent hydro burn fields");
    std::vector<double> nodes(n * Q);
    double heat = 0;
    for (std::size_t i = 0; i < species.cells; ++i) {
        auto const evaluate = [&](int f) {
            return dgSynthesize<double, D, P, rule, G>(cell_simd::load<double>(gas[f], i));
        };
        auto const rho = evaluate(D);
        auto internal = evaluate(D + 1);
        for (int q = 0; q < Q; ++q) {
            if (!(rho[q] > 0))
                throw Reject();
        }
        for (int d = 0; d < D; ++d) {
            auto const momentum = evaluate(d);
            for (int q = 0; q < Q; ++q)
                internal[q] -= 0.5 * momentum[q] * (momentum[q] / rho[q]);
        }
        for (std::size_t s = 0; s < n; ++s) {
            auto const x = dgSynthesize<double, D, P, rule, G>(
                species.load<double, M>(b.slot[s], i));
            for (int q = 0; q < Q; ++q)
                nodes[q * n + s] = x[q];
        }
        std::array<double, Q> delta;
        for (int q = 0; q < Q; ++q) {
            try {
                delta[q] = burnNode(rho[q], internal[q], dt, std::span(nodes).subspan(q * n, n));
            } catch (std::runtime_error const& error) {
                throw Reject(error.what());
            } catch (std::out_of_range const& error) {
                // A trial drift can cross a table edge. The initial state
                // itself cannot be repaired by shrinking the hydro step.
                if (before)
                    throw;
                throw Reject(error.what());
            } catch (std::domain_error const& error) {
                throw Reject(error.what());
            }
            if (std::abs(delta[q]) > 0.5 * b.maxEnergyFraction * internal[q])
                throw Reject("Nuclear heat exceeds burn.maxEnergyFraction");
        }
        auto const change = dgAnalyze<double, D, P, rule, G>(delta);
        for (int m = 0; m < M; ++m)
            gas[D + 1][m][i] += change[m];
        heat += change[0];
        for (std::size_t s = 0; s < n; ++s) {
            std::array<double, Q> x;
            for (int q = 0; q < Q; ++q)
                x[q] = nodes[q * n + s];
            species.store(b.slot[s], i, dgAnalyze<double, D, P, rule, G>(x));
        }
    }
    species.limit<D, P, G>(species.count, gas.getDensity());
    return heat;
}

}    // namespace nuclear
