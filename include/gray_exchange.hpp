// A radiation subcycle with local gas exchange and no hydrodynamic flux.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <valarray>

#include "amr_apex.hpp"
#include "constants.hpp"
#include "dg/dg_transforms.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "m4_transport.hpp"
#include "simd.hpp"
#include "util.hpp"

namespace problems {

template <int order, int dimensions, int rank>
struct GrayExchange {
    static_assert(rank >= 2 && rank <= 4);
    static constexpr int fields = (rank + 1) * (rank + 1);
    using Moments = std::array<double, fields>;
    using RK = ImexTransport<order>;
    static constexpr int modes = kModeSize<dimensions, order>;
    using Field = std::array<std::valarray<double>, modes>;
    using Material = std::array<Field, 4>;
    Material gas;    // mx, my, mz, Eg

    void initialize(std::size_t cells, std::array<double, 4> const& uniformGas) {
        for (int f = 0; f < 4; ++f) {
            for (int m = 0; m < modes; ++m) {
                gas[f][m].resize(cells, m == 0 ? uniformGas[f] : 0.);
            }
        }
        for (auto& stage : source) {
            for (auto& field : stage) {
                for (auto& row : field) {
                    row.resize(cells);
                }
            }
        }
    }

    void advance(auto& grid, double dt, double rho, double mu, Opacities opacity, double gamma,
        double ratio, double faceDepth = 0) {
        OCTOII_APEX_SCOPE(grayTime, "radiation.gray");
        using State = std::remove_cvref_t<decltype(grid.state())>;
        using Grid = std::remove_cvref_t<decltype(grid)>;
        static_assert(State::kMomentOrder == rank);
        static_assert(Grid::kDimensionCount == dimensions && Grid::kModeCount == order);
        static_assert(std::is_same_v<typename Grid::RungeKutta, RK>);
        static_assert(std::tuple_size_v<typename State::value_type> == modes);
        if (!(dt >= 0 && std::isfinite(dt) && ratio >= 1 && std::isfinite(ratio) &&
                rho > 0 && std::isfinite(rho))) {
            throw std::invalid_argument("Invalid gray exchange time step, light speed ratio or density");
        }
        if (gas[0][0].size() != grid.state()[0][0].size()) {
            throw std::invalid_argument("Gray gas and radiation grids must match");
        }
        double const c = getCodeConstants().c;
        double time = 0;
        while (time < dt) {
            double const step = std::min(dt - time, grid.beginStep() * ratio / c);
            time += grid.advanceRadiation(time, step, [&](double h) {
                if constexpr (order == 1) {
                    // ARS(1,1,1) transports first, then applies backward Euler.
                    grid.stageDerivative(c * h / ratio, 0, faceDepth);
                    Material next = gas;
                    grid.template endStep<false>([&](auto& u) {
                        for (std::size_t i = 0; i < gas[0][0].size(); ++i) {
                            Moments state;
                            std::array<double, 4> material;
                            for (int f = 0; f < fields; ++f) {
                                state[f] = u[f][0][i];
                            }
                            for (int f = 0; f < 4; ++f) {
                                material[f] = gas[f][0][i];
                            }
                            if constexpr (rank == 4) {
                                radiation::solveImplicitM4(state, material, rho, mu, opacity, gamma,
                                    h, nullptr, ratio, dimensions == 1);
                            } else if constexpr (rank == 3) {
                                radiation::solveImplicitM3(state, material, rho, mu, opacity, gamma,
                                    h, nullptr, ratio, dimensions == 1);
                            } else {
                                radiation::solveImplicitM2(state, material, rho, mu, opacity, gamma,
                                    h, nullptr, ratio, dimensions == 1);
                            }
                            for (int f = 0; f < fields; ++f) {
                                u[f][0][i] = state[f];
                            }
                            for (int f = 0; f < 4; ++f) {
                                next[f][0][i] = material[f];
                            }
                        }
                    });
                    gas.swap(next);
                } else {
                    update(grid, h, rho, mu, opacity, gamma, ratio, c, faceDepth);
                }
            });
        }
    }

private:
    // Store only the radiation increments. Conservation fixes all four gas
    // increments from the same projected E and H, including at reduced c.
    std::array<std::array<Field, fields>, order == 1 ? 0 : RK::stageCount()> source;
    static constexpr int radiationField(int f) {
        return (f + 1) % 4;
    }

    void update(auto& grid, double dt, double rho, double mu, Opacities opacity, double gamma,
        double ratio, double c, double faceDepth) {
        // Compare 2 rho E to |m|^2 without losing a nearly cold gas's
        // positive margin. Scale by a power of two so that even for very
        // dilute gas, scaled E stays within the range of E/rho.
        int exponent;
        std::frexp(rho, &exponent);
        double const scale = std::ldexp(1., std::clamp(-1 - exponent, -1022, 1023));
        double const twiceDensity = 2 * (scale * rho);
        auto const factor = [&](int f) { return f == 3 ? -ratio : -ratio / c; };
        for (int s = 0; s < RK::stageCount(); ++s) {
            auto& u = grid.prepareStage(s);
            // prepareStage combined T + S with the explicit tableau.
            for (int j = 0; j < s; ++j) {
                double const correction = RK::implicitA(s, j) - RK::a(s, j);
                for (int f = 0; f < fields; ++f) {
                    for (int m = 0; m < modes; ++m) {
                        u[f][m] += correction * source[j][f][m];
                    }
                }
            }
            grid.enforceRealizability();
            double const diagonal = RK::implicitA(s, s);
            using Nodes = std::array<double, kNodeSize<dimensions, order, kSolverQuadrature>>;
            for (std::size_t i = 0; i < gas[0][0].size(); ++i) {
                std::array<Nodes, fields> radiationNodes;
                std::array<Nodes, 4> gasNodes;
                for (int f = 0; f < fields; ++f) {
                    radiationNodes[f] = dgSynthesize<double, dimensions, order, kSolverQuadrature>(
                        cell_simd::load<double>(u[f], i));
                }
                for (int f = 0; f < 4; ++f) {
                    auto predicted = cell_simd::load<double>(gas[f], i);
                    for (int j = 0; j < s; ++j) {
                        auto const& field = source[j][radiationField(f)];
                        double const weight = factor(f) * RK::implicitA(s, j);
                        for (int m = 0; m < modes; ++m) {
                            predicted[m] += weight * field[m][i];
                        }
                    }
                    gasNodes[f] =
                        dgSynthesize<double, dimensions, order, kSolverQuadrature>(predicted);
                }
                for (std::size_t q = 0; q < radiationNodes[0].size(); ++q) {
                    Moments state;
                    std::array<double, 4> material;
                    for (int f = 0; f < fields; ++f) {
                        state[f] = radiationNodes[f][q];
                    }
                    for (int f = 0; f < 4; ++f) {
                        material[f] = gasNodes[f][q];
                    }
                    // A stiff explicit predictor can exhaust the gas heat
                    // before the diagonal solve. Retry from the saved state.
                    // Initial data errors still propagate from stage zero.
                    if (s > 0 && !(twiceDensity * (scale * material[3]) >
                                    sqr(scale * material[0]) + sqr(scale * material[1]) +
                                        sqr(scale * material[2]))) {
                        using Grid = std::remove_cvref_t<decltype(grid)>;
                        throw typename Grid::InvalidMean();
                    }
                    auto const rate = [&] {
                        if constexpr (rank == 4) {
                            return radiation::m4StageRate(state, material, rho, mu, opacity, gamma,
                                dt * diagonal, ratio, dimensions == 1);
                        } else if constexpr (rank == 3) {
                            return radiation::m3StageRate(state, material, rho, mu, opacity, gamma,
                                dt * diagonal, ratio, dimensions == 1);
                        } else {
                            return radiation::m2StageRate(state, material, rho, mu, opacity, gamma,
                                dt * diagonal, ratio, dimensions == 1);
                        }
                    }();
                    for (int f = 0; f < fields; ++f) {
                        radiationNodes[f][q] = dt * rate[f];
                    }
                }
                for (int f = 0; f < fields; ++f) {
                    auto const increment =
                        dgAnalyze<double, dimensions, order, kSolverQuadrature>(radiationNodes[f]);
                    cell_simd::store(source[s][f], i, increment);
                    for (int m = 0; m < modes; ++m) {
                        u[f][m][i] += diagonal * increment[m];
                    }
                }
            }
            auto& delta = grid.stageDerivative(dt * c / ratio, s, faceDepth);
            for (int f = 0; f < fields; ++f) {
                for (int m = 0; m < modes; ++m) {
                    delta[f][m] += source[s][f][m];
                }
            }
        }
        grid.template endStep<false>();
        // Commit material only after the radiation step has been accepted.
        for (int f = 0; f < 4; ++f) {
            for (int j = 0; j < RK::stageCount(); ++j) {
                double const weight = factor(f) * RK::b(j);
                for (int m = 0; m < modes; ++m) {
                    gas[f][m] += weight * source[j][radiationField(f)][m];
                }
            }
        }
    }
};
}    // namespace problems
