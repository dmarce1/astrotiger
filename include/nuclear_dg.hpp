// Integrate the local source on the same spatial polynomial as the hydro state.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <string_view>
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
    if (guarded && device && std::string_view(hydroNetwork()) != "aprox13")
        throw std::invalid_argument("Guarded CUDA burning requires aprox13");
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
    // CPU scratch holds the original composition. CUDA appends one bound per
    // active cell to the existing upload, independent of the number of nodes.
    std::vector<double> buffer((n + 2) * Q * capacity + (guarded ? (device ? capacity : n) : 0));
    double heat = 0;
    for (std::size_t start = 0; start < species.cells; start += capacity) {
        auto const cells = std::min(capacity, species.cells - start);
        auto const skipped = guarded ? std::ranges::count(guard.rates.subspan(start, cells), 0.) : 0;
        auto const active = cells - skipped;
        if (!active)
            continue;
        // Apply the same compaction in both directions without an index map.
        // Vetoed cells never reach the network or the composition limiter.
        auto const each = [&](auto &&visit) {
            std::size_t slot = 0;
            for (auto i = start; i < start + cells; ++i)
                if (!skipped || guard.rates[i] != 0)
                    visit(i, slot++);
        };
        auto const points = active * Q;
        auto const fieldStride = device ? points : 1;
        auto const pointStride = device ? 1 : n + 2;
        auto const field = [&](std::size_t f, std::size_t p) -> double& {
            return buffer[f * fieldStride + p * pointStride];
        };
        each([&](std::size_t i, std::size_t slot) {
            auto const first = slot * Q;
            if (device && guarded)
                buffer[(n + 2) * points + slot] =
                    detonation::burnBound(dt * guard.rates[i], guard.fraction);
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
        });
        try {
#ifdef OCTOII_NUCLEAR_CUDA
            if (device) {
                auto const &h = getOptions().hydro;
                auto const size = (n + 2) * points + (guarded ? active : 0);
                gpu::solve(std::span(buffer).first(size), points, step.seconds,
                    gpu::Input::conserved, {h.densityUnit, h.velocityUnit * h.velocityUnit,
                        0.5 * b.maxEnergyFraction, ScreenCold}, {guarded ? Q : 0, dt, b.timeUnit});
            } else
#endif
            {
                // Screen only the first solve, well inside BOTH active limits.
                // A shorter retry always runs the full network.
                double const crossings = guarded ? dt * guard.rates[start] : 0;
                double const maxHeat = 0.5 * b.maxEnergyFraction;
                double const limit = !ScreenCold ? 0 : guarded ?
                    std::min(maxHeat, detonation::burnBound(crossings, guard.fraction)) : maxHeat;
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
        each([&](std::size_t i, std::size_t slot) {
            auto const project = [&](std::size_t f) {
                std::array<double, Q> values;
                for (int q = 0; q < Q; ++q)
                    values[q] = field(f, slot * Q + q);
                return dgAnalyze<double, D, P, rule, G>(values);
            };
            auto const change = project(1);
            for (int m = 0; m < M; ++m)
                gas[D + 1][m][i] += change[m];
            heat += change[0];
            for (std::size_t s = 0; s < n; ++s)
                species.store(b.slot[s], i, project(s + 2));
            if (guarded)
                species.limitCells<D, P, G>(species.count, gas.getDensity(), i, i + 1);
        });
    }
    if (!guarded)
        species.limit<D, P, G>(species.count, gas.getDensity());
    return heat;
}

}    // namespace nuclear
