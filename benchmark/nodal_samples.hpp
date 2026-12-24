// Reconstruct the tilted Sod solution at interior Gauss points after a full step.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "nodal_simd.hpp"
#include "sod_shock_tube.hpp"

namespace nodal::samples {

constexpr int cells = 64;
constexpr int n = 4;
constexpr int points = 12;
constexpr double endTime = 0.06;
using Solver = nodal::SimdHydro<2, n>;
using State = Solver::State;

template <int order>
inline constexpr auto gaussBasis = [] {
    using Gauss = DgNodal<double, 1, order, Quadrature::gaussLegendre>;
    constexpr auto x = Solver::DG::nodes;
    std::array<std::array<double, n>, order> weights{};
    for (int j = 0; j < order; ++j) {
        for (int i = 0; i < n; ++i) {
            double w = 1;
            for (int k = 0; k < n; ++k) {
                if (k != i) {
                    w *= (Gauss::nodes[j] - x[k]) / (x[i] - x[k]);
                }
            }
            weights[j][i] = w;
        }
    }
    return weights;
}();

struct Minima {
    double rho = std::numeric_limits<double>::infinity();
    double pressure = std::numeric_limits<double>::infinity();
    double tau = std::numeric_limits<double>::infinity();
    void include(Minima const &m) {
        rho = std::min(rho, m.rho);
        pressure = std::min(pressure, m.pressure);
        tau = std::min(tau, m.tau);
    }
};

struct Check {
    long double rhoError = 0, pressureError = 0;
    Minima initial, history, final;
    int firstFailure = -1;

    template <bool last, int order = points>
    void sample(auto const &grid, int step, int elements = cells) {
        using Gauss = DgNodal<double, 1, order, Quadrature::gaussLegendre>;
        auto constexpr &basis = gaussBasis<order>;
        static SodSolver const exact(1, 0, 1, 0.125, 0, 0.1, State::kGamma);
        Minima m;
        for (int a = 0; a < elements; ++a) {
            for (int b = 0; b < elements; ++b) {
                std::array<std::array<State, n>, n> values;
                for (int i = 0; i < n; ++i) {
                    for (int j = 0; j < n; ++j) {
                        values[i][j] = grid.state()[(a * n + i) * elements * n + b * n + j];
                    }
                }
                for (int i = 0; i < order; ++i) {
                    std::array<State, n> row{};
                    for (int k = 0; k < n; ++k) {
                        for (int l = 0; l < n; ++l) {
                            row[l] += basis[i][k] * values[k][l];
                        }
                    }
                    for (int j = 0; j < order; ++j) {
                        State u;
                        for (int k = 0; k < n; ++k) {
                            u += basis[j][k] * row[k];
                        }
                        double const rho = u.getDensity();
                        double const p = State::kGammaMinusOne * u.energyResidual(1 / rho);
                        double const tau = u.getTau();
                        if (!(std::isfinite(rho) && std::isfinite(p) && std::isfinite(tau))) {
                            throw std::domain_error("Nonfinite sample");
                        }
                        m.rho = std::min(m.rho, rho);
                        m.pressure = std::min(m.pressure, p);
                        m.tau = std::min(m.tau, tau);
                        if constexpr (last) {
                            double x =
                                (a + b + 1 + 0.5 * (Gauss::nodes[i] + Gauss::nodes[j])) / elements;
                            x -= std::floor(x);
                            auto const [r, v, pressure] =
                                exact((std::min(x, 1 - x) - 0.25) / std::sqrt(2.0), endTime);
                            double const w = 0.25 * Gauss::weights[i] * Gauss::weights[j] /
                                (elements * elements);
                            rhoError += w * std::abs(rho - r);
                            pressureError += w * std::abs(p - pressure);
                        }
                    }
                }
            }
        }
        if (step == 0) {
            initial = m;
        } else {
            history.include(m);
            if (firstFailure == -1 && !(m.rho > 0 && m.pressure > 0 && m.tau > 0)) {
                firstFailure = step;
            }
        }
        if constexpr (last) {
            final = m;
        }
    }
};

}    // namespace nodal::samples
