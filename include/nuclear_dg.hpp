// Integrate the local source on the same spatial polynomial as the hydro state.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#ifdef OCTOII_NUCLEAR_CUDA
#include "cuda_backend.hpp"
#include "nuclear_gpu.hpp"
#endif
#include "detonation.hpp"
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
template <int D, int P, Degree G, typename Reject, bool ScreenCold = true>
double react(auto& gas, species::Block& species, double dt, bool before,
    detonation::Patch guard = {}) {
    // Sample only the points covered by the hydro realizability check.
    constexpr auto rule = kSolverQuadrature;
    constexpr int M = kModeSize<D, P, G>;
    constexpr int Q = kNodeSize<D, P, rule>;
    auto const& b = getOptions().burn;
    auto const n = b.slot.size();
    if (!n || n != std::size_t(species.count) || species.cells != gas[D][0].size())
        throw std::invalid_argument("Inconsistent hydro burn fields");
    bool const guarded = !guard.rates.empty();
    if (guarded && guard.rates.size() != species.cells)
        throw std::invalid_argument("Inconsistent detonation field");

    // On the CPU keep a single cell in point-major order. On CUDA pack
    // several cells in field-major order for coalesced device accesses.
    std::size_t capacity = 1;
#ifdef OCTOII_NUCLEAR_CUDA
    bool const device = astro_cuda::enabled(species.cells * Q);
    if (guarded && device)
        throw std::invalid_argument("Detonation guards require CPU burning");
    if (device) {
        static_assert(Q <= gpu::batchSize);
        capacity = std::min<std::size_t>(species.cells, gpu::batchSize / Q);
    }
#else
    constexpr bool device = false;
#endif
    if (!species.cells) return 0;
    HydroBurnStep const step = [&] {
        try {
            return HydroBurnStep(dt);
        } catch (std::out_of_range const& error) {
            if (before) throw;
            throw Reject(error.what());
        } catch (std::domain_error const& error) {
            throw Reject(error.what());
        }
    }();
    std::vector<double> buffer((n + 2) * Q * capacity + (guarded ? n : 0));
    double heat = 0;
    for (std::size_t start = 0; start < species.cells; start += capacity) {
        // A guarded sweep is one whole CPU cell per batch. Leave even the
        // higher modes untouched in a numerically broadened shock.
        if (guarded && guard.rates[start] == 0)
            continue;
        auto const end = start + std::min(capacity, species.cells - start);
        auto const points = (end - start) * Q;
        auto const fieldStride = device ? points : 1;
        auto const pointStride = device ? 1 : n + 2;
        auto const field = [&](std::size_t f, std::size_t p) -> double& {
            return buffer[f * fieldStride + p * pointStride];
        };
        for (std::size_t i = start; i < end; ++i) {
            auto const first = (i - start) * Q;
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
            for (int q = 0; q < Q; ++q) {
                field(0, first + q) = rho[q];
                field(1, first + q) = internal[q];
            }
            for (std::size_t s = 0; s < n; ++s) {
                auto const x = dgSynthesize<double, D, P, rule, G>(
                    species.load<double, M>(b.slot[s], i));
                for (int q = 0; q < Q; ++q)
                    field(s + 2, first + q) = x[q];
            }
        }
        try {
#ifdef OCTOII_NUCLEAR_CUDA
            if (device) {
                auto const& h = getOptions().hydro;
                gpu::solve(std::span(buffer).first((n + 2) * points), points, step.seconds,
                    gpu::Input::conserved, {h.densityUnit, h.velocityUnit * h.velocityUnit,
                        0.5 * b.maxEnergyFraction});
            } else
#endif
            {
                // Screen only the first solve, well inside BOTH active limits.
                // A shorter retry always runs the full network.
                double const crossings = guarded ? dt * guard.rates[start] : 0;
                double const maxHeat = 0.5 * b.maxEnergyFraction;
                double const limit = !ScreenCold ? 0 : guarded ?
                    std::min(maxHeat, guard.fraction * std::min(1., crossings)) : maxHeat;
                for (std::size_t q = 0; q < points; ++q) {
                    auto const rho = field(0, q), internal = field(1, q);
                    std::span<double> const values{&field(2, q), n};
                    auto const delta = guarded ?
                        detonation::burn(dt, crossings, guard.fraction, false, rho,
                            internal, values, std::span(buffer).last(n),
                            [&](double duration, auto x) {
                                if (duration == dt)
                                    return step.burn(rho, internal, x, limit);
                                return burnNode(rho, internal, duration, x);
                            }).heat :
                        step.burn(rho, internal, values, limit);
                    if (std::abs(delta) > maxHeat * field(1, q))
                        throw Reject("Nuclear heat exceeds burn.maxEnergyFraction");
                    field(1, q) = delta;
                }
            }
        } catch (std::out_of_range const& error) {
            // A trial drift can cross a table edge. The initial state
            // itself cannot be repaired by shrinking the hydro step.
            if (before)
                throw;
            throw Reject(error.what());
        } catch (std::domain_error const& error) {
            throw Reject(error.what());
#ifdef OCTOII_NUCLEAR_CUDA
        } catch (gpu::Rejected const& error) {
            throw Reject(error.what());
#endif
        } catch (std::runtime_error const& error) {
            if (device)
                throw;
            throw Reject(error.what());
        }
        for (std::size_t i = start; i < end; ++i) {
            auto const project = [&](std::size_t f) {
                std::array<double, Q> values;
                for (int q = 0; q < Q; ++q)
                    values[q] = field(f, (i - start) * Q + q);
                return dgAnalyze<double, D, P, rule, G>(values);
            };
            auto const change = project(1);
            for (int m = 0; m < M; ++m)
                gas[D + 1][m][i] += change[m];
            heat += change[0];
            for (std::size_t s = 0; s < n; ++s)
                species.store(b.slot[s], i, project(s + 2));
        }
        if (guarded)
            species.limitCells<D, P, G>(species.count, gas.getDensity(), start, end);
    }
    if (!guarded)
        species.limit<D, P, G>(species.count, gas.getDensity());
    return heat;
}

}    // namespace nuclear
